# -*- coding: utf-8 -*-
"""地球中心 J2000 高精度轨道预报（DOP853 数值积分）。

用途
----
为 `candidate_target_analysis.py` 提供目标轨道 24 h 预报：
给定同一目标轨道上不同起始位置（相位）的状态，逐个向前预报 24 h，
用于评估观测卫星在其原始 24 h 弧段各时刻看向不同潜在目标的探测收益。

动力学模型（地心 J2000/ICRF 惯性系，单位 km、km/s、s）
----------------------------------------------------
* 地球中心引力：μ_Earth = 398600.4418 km³/s²；
* 地球带谐项 J2、J3、J4（由引力势梯度解析求得）；
* 太阳、月球第三体点质量引力（含地球非惯性系间接项）；
* 太阳光压（球面模型，1 AU 处太阳辐射压 P0=4.56e-6 N/m²，含简单地影判断）。
默认 SRP 参数取 A=20 m²、Cr=1.0、等效质量 500 kg（Cr·A/m=0.04 m²/kg），
与 STK 导出的目标 24 h 弧段校验：24 h 最大位置误差约 0.3 km（相对 7e-6，
GEO 视角约 1.5 arcsec），速度误差远小于 1 mm/s。该误差量级对后续 FOV 可见性、
像面 ω/α 拟合与星等（相角）计算影响很小。

太阳/月球星历
-------------
在 CSV 时间覆盖范围内（0–24 h）优先使用 CSV 的 sun_x/y/z、moon_x/y/z 列；
对超出 CSV 覆盖的时间（例如 18 h 起始目标预报到 42 h）使用 Astropy 内置
太阳系星历（builtin，离线可用；第三体引力只依赖方向/距离，内置星历误差对
轨道预报影响为米级以下）。若未安装 Astropy 且需要外推，会给出明确错误。
"""
from __future__ import annotations

import warnings
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

# --- 地球/天体物理常量 ---
MU_EARTH_KM3_S2 = 398600.4418
R_EARTH_KM = 6378.137
J2 = 1.08262668e-3
J3 = -2.53215306e-6
J4 = -1.6198976e-6
MU_SUN_KM3_S2 = 1.32712440018e11
MU_MOON_KM3_S2 = 4902.800066
AU_KM = 149597870.7
SOLAR_PRESSURE_1AU_N_M2 = 4.56e-6

# 目标卫星 SRP 等效参数（与 code_stk/SDA_Scen/GEO.sa 中 SRPArea=20 m²、Cr=1、
# 等效质量 500 kg 对应；A/m=0.04 m²/kg）。按 STK 原始 24 h 目标弧段校验误差最小。
DEFAULT_SRP_AREA_M2 = 20.0
DEFAULT_SRP_CR = 1.0
DEFAULT_SRP_EFFECTIVE_MASS_KG = 500.0
DEFAULT_SRP_COEFF_1AU_KM_S2 = (
    SOLAR_PRESSURE_1AU_N_M2 * DEFAULT_SRP_AREA_M2 * DEFAULT_SRP_CR
    / DEFAULT_SRP_EFFECTIVE_MASS_KG * 1.0e-3  # m/s² → km/s²
)

PROPAGATION_MODEL_DESC = (
    "Earth central gravity + J2/J3/J4 + Sun/Moon third-body point masses + "
    "cannonball SRP (P0=4.56e-6 N/m^2 at 1 AU, Cr*A/m=0.04 m^2/kg, cylindrical shadow)"
)


class Ephemeris:
    """太阳/月球地心 J2000 位置的三次样条星历（km），支持标量/数组查询。"""

    def __init__(self, t_grid_s: np.ndarray, sun_pos_km: np.ndarray,
                 moon_pos_km: np.ndarray, source: str = "") -> None:
        self.t_grid_s = np.asarray(t_grid_s, dtype=float).reshape(-1)
        self.sun_pos_km = np.asarray(sun_pos_km, dtype=float)
        self.moon_pos_km = np.asarray(moon_pos_km, dtype=float)
        if self.sun_pos_km.shape != (len(self.t_grid_s), 3):
            raise ValueError("太阳星历形状应为 (N,3)。")
        if self.moon_pos_km.shape != (len(self.t_grid_s), 3):
            raise ValueError("月球星历形状应为 (N,3)。")
        self.source = source
        self._sun = CubicSpline(self.t_grid_s, self.sun_pos_km, axis=0)
        self._moon = CubicSpline(self.t_grid_s, self.moon_pos_km, axis=0)

    def sun(self, t_abs_s):
        """地心 J2000 太阳位置（km）；t_abs_s 为相对 CSV 首历元的绝对秒数（标量/数组）。"""
        return self._sun(t_abs_s)

    def moon(self, t_abs_s):
        """地心 J2000 月球位置（km）；t_abs_s 为相对 CSV 首历元的绝对秒数（标量/数组）。"""
        return self._moon(t_abs_s)


def _astropy_builtin_positions(epoch_jd: float, t_abs_s: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """用 Astropy 内置星历计算地心太阳/月球 J2000 位置（km）。"""
    try:
        from astropy.time import Time
        from astropy.coordinates import get_body, solar_system_ephemeris
        import astropy.units as u
    except Exception as exc:  # pragma: no cover - 取决于运行环境
        raise RuntimeError(
            "太阳/月球星历需要外推到 CSV 覆盖范围之外，但当前环境无法 import astropy；"
            "请安装 astropy 或提供足够的太阳/月球位置。"
        ) from exc
    jd = float(epoch_jd) + np.asarray(t_abs_s, dtype=float) / 86400.0
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        times = Time(jd, format="jd", scale="utc")
        with solar_system_ephemeris.set("builtin"):
            sun = get_body("sun", times, ephemeris="builtin").cartesian.xyz.to(u.km).value.T
            moon = get_body("moon", times, ephemeris="builtin").cartesian.xyz.to(u.km).value.T
    sun = np.atleast_2d(np.asarray(sun, dtype=float))
    moon = np.atleast_2d(np.asarray(moon, dtype=float))
    if sun.shape != (len(jd), 3) or moon.shape != (len(jd), 3):
        raise RuntimeError("Astropy 星历返回形状异常。")
    return sun, moon


def _interp_vec(time_s: np.ndarray, values: np.ndarray, t_query: np.ndarray) -> np.ndarray:
    """对 (N,3) 状态随时间做逐分量线性插值。"""
    t_query = np.asarray(t_query, dtype=float)
    out = np.empty((t_query.size, 3), dtype=float)
    for d in range(3):
        out[:, d] = np.interp(t_query, time_s, values[:, d])
    return out


def build_ephemeris(epoch_jd: float | None,
                    csv_time_s: np.ndarray | None,
                    sun_pos_csv: np.ndarray | None,
                    moon_pos_csv: np.ndarray | None,
                    t_max_abs_s: float,
                    step_s: float = 300.0) -> Ephemeris:
    """构建覆盖 [0, t_max_abs_s] 的太阳/月球星历（相对 CSV 首历元的秒数）。

    参数：
      epoch_jd      : CSV 首点儒略日（来自 meta.json）；需要外推时使用；
      csv_time_s    : CSV 时间轴（相对首点，s）；无 CSV 星历可为 None；
      sun_pos_csv   : (N,3) CSV 太阳地心 J2000 位置 km；可为 None；
      moon_pos_csv  : (N,3) CSV 月球地心 J2000 位置 km；可为 None；
      t_max_abs_s   : 需要覆盖的最大绝对时间（s），例如 18h+24h=42h；
      step_s        : 样条采样间隔（s），默认 300 s（太阳/月球运动平滑，足够）。
    返回：Ephemeris 对象。
    说明：
      * 在 CSV 覆盖范围内用 CSV 精确位置（线性插值到采样网格）；
      * 超出范围用 Astropy builtin 星历，并在 CSV 末尾与 Astropy 的差值处做
        常向量对齐，避免区间边界出现不连续；
      * 若没有 CSV 星历，则全部使用 Astropy builtin（需要 epoch_jd）。
    """
    t_max = float(t_max_abs_s)
    if not np.isfinite(t_max) or t_max < 0:
        raise ValueError("t_max_abs_s 必须为非负有限数。")
    n_grid = int(np.ceil(t_max / float(step_s))) + 1
    grid = np.linspace(0.0, t_max, max(2, n_grid))

    have_csv = (csv_time_s is not None and sun_pos_csv is not None and moon_pos_csv is not None)
    if have_csv:
        tc = np.asarray(csv_time_s, dtype=float).reshape(-1)
        sun_c = np.asarray(sun_pos_csv, dtype=float)
        moon_c = np.asarray(moon_pos_csv, dtype=float)
        if sun_c.shape != (len(tc), 3) or moon_c.shape != (len(tc), 3):
            raise ValueError("CSV 太阳/月球星历形状应为 (N,3)。")
        if not (np.isfinite(sun_c).all() and np.isfinite(moon_c).all()):
            raise ValueError("CSV 太阳/月球星历含 NaN/inf。")
        tc_max = float(tc[-1])
    else:
        tc = sun_c = moon_c = None
        tc_max = -np.inf

    sun_out = np.empty((len(grid), 3), dtype=float)
    moon_out = np.empty((len(grid), 3), dtype=float)
    in_csv = grid <= tc_max + 1e-9

    if have_csv and in_csv.any():
        sun_out[in_csv] = _interp_vec(tc, sun_c, grid[in_csv])
        moon_out[in_csv] = _interp_vec(tc, moon_c, grid[in_csv])

    need_astropy = (~in_csv).any() or not have_csv
    sources = []
    if in_csv.any() and have_csv:
        sources.append("CSV sun/moon")
    if need_astropy:
        if epoch_jd is None or not np.isfinite(float(epoch_jd)):
            raise ValueError("需要外推太阳/月球星历，但缺少有效的 epoch_jd。")
        if have_csv and (~in_csv).any():
            # 把 Astropy 在 CSV 末端的偏差作为常向量修正，保证拼接连续
            t_ref = tc_max
            sun_ast_ref, moon_ast_ref = _astropy_builtin_positions(epoch_jd, np.array([t_ref]))
            sun_csv_ref = _interp_vec(tc, sun_c, np.array([t_ref]))[0]
            moon_csv_ref = _interp_vec(tc, moon_c, np.array([t_ref]))[0]
            sun_shift = sun_csv_ref - sun_ast_ref[0]
            moon_shift = moon_csv_ref - moon_ast_ref[0]
            t_extra = grid[~in_csv]
            sun_ast, moon_ast = _astropy_builtin_positions(epoch_jd, t_extra)
            sun_out[~in_csv] = sun_ast + sun_shift
            moon_out[~in_csv] = moon_ast + moon_shift
        else:
            sun_ast, moon_ast = _astropy_builtin_positions(epoch_jd, grid)
            sun_out[:] = sun_ast
            moon_out[:] = moon_ast
        sources.append("astropy builtin")
    return Ephemeris(grid, sun_out, moon_out, source=" + ".join(dict.fromkeys(sources)))


def _legendre_pn_dpn(n: int, s: float) -> tuple[float, float]:
    """返回勒让德多项式 P_n(s) 及其导数 P_n'(s)（n≥0）。"""
    if n == 0:
        return 1.0, 0.0
    if n == 1:
        return s, 1.0
    p_nm2, p_nm1 = 1.0, s
    dp_nm2, dp_nm1 = 0.0, 1.0
    for k in range(2, n + 1):
        p_n = ((2 * k - 1) * s * p_nm1 - (k - 1) * p_nm2) / k
        dp_n = k * p_nm1 + s * dp_nm1
        p_nm2, p_nm1 = p_nm1, p_n
        dp_nm2, dp_nm1 = dp_nm1, dp_n
    return p_nm1, dp_nm1


def _zonal_acceleration(r: np.ndarray) -> np.ndarray:
    """地球带谐项 J2/J3/J4 产生的加速度（km/s²）。"""
    rn = float(np.linalg.norm(r))
    s = float(r[2] / rn)
    acc = np.zeros(3, dtype=float)
    for n, jn in ((2, J2), (3, J3), (4, J4)):
        pn, dpn = _legendre_pn_dpn(n, s)
        c = MU_EARTH_KM3_S2 * jn * (R_EARTH_KM ** n)
        r_pow = rn ** (-(n + 3))
        fac_xy = c * r_pow * ((n + 1) * pn + dpn * s)
        fac_z = c * r_pow * ((n + 1) * pn * s + dpn * (1.0 - s * s))
        acc[0] += fac_xy * r[0]
        acc[1] += fac_xy * r[1]
        acc[2] += fac_z * r[2]
    return acc


def _srp_shadow_factor(r: np.ndarray, sun_pos: np.ndarray) -> float:
    """圆柱地影近似：目标位于地球背日侧且到日地连线距离小于地球半径时无光压。"""
    rs = float(np.linalg.norm(sun_pos))
    if rs <= 0:
        return 1.0
    s_hat = sun_pos / rs
    proj = float(np.dot(r, s_hat))
    if proj >= 0.0:
        return 1.0
    perp = r - proj * s_hat
    return 0.0 if float(np.linalg.norm(perp)) < R_EARTH_KM else 1.0


def _acceleration(t_abs_s: float, y: np.ndarray, eph: Ephemeris,
                  srp_coeff_1au_km_s2: float) -> np.ndarray:
    """计算地心 J2000 惯性系加速度（km/s²），y=[r(3), v(3)]。"""
    r = y[:3]
    rn = float(np.linalg.norm(r))
    if rn <= 0:
        raise ValueError("位置模长为 0。")
    a = -MU_EARTH_KM3_S2 * r / (rn ** 3)
    a = a + _zonal_acceleration(r)

    # 太阳/月球第三体引力（含地球非惯性系间接项）
    sun_pos = np.asarray(eph.sun(t_abs_s), dtype=float).reshape(3)
    moon_pos = np.asarray(eph.moon(t_abs_s), dtype=float).reshape(3)
    for body_pos, mu_b in ((sun_pos, MU_SUN_KM3_S2), (moon_pos, MU_MOON_KM3_S2)):
        d = body_pos - r
        dn = float(np.linalg.norm(d))
        bn = float(np.linalg.norm(body_pos))
        a = a + mu_b * (d / (dn ** 3) - body_pos / (bn ** 3))

    if srp_coeff_1au_km_s2:
        d = r - sun_pos
        dn = float(np.linalg.norm(d))
        shadow = _srp_shadow_factor(r, sun_pos)
        if shadow and dn > 0:
            a = a + (srp_coeff_1au_km_s2
                     * (AU_KM / float(np.linalg.norm(sun_pos))) ** 2
                     * shadow * d / dn)
    return a


def propagate_orbit(y0: np.ndarray, t_start_abs_s: float, duration_s: float,
                    t_eval_abs_s: np.ndarray, eph: Ephemeris,
                    srp_coeff_1au_km_s2: float = DEFAULT_SRP_COEFF_1AU_KM_S2,
                    rtol: float = 1e-12, atol: float = 1e-12,
                    max_step_s: float = 600.0) -> dict[str, Any]:
    """用 DOP853 从 y0=[r,v] 积分 duration_s，并在 t_eval_abs_s 输出状态。

    参数：
      y0                  : (6,) 初始 J2000 位置 km + 速度 km/s；
      t_start_abs_s       : 初始状态对应的绝对时间（相对 CSV 首历元，s）；
      duration_s          : 预报时长（s），如 24 h=86400 s；
      t_eval_abs_s        : (N,) 需输出的绝对时间（s），必须在
                            [t_start_abs_s, t_start_abs_s+duration_s] 内；
      eph                 : build_ephemeris 返回的星历；
      srp_coeff_1au_km_s2 : 1 AU 处 SRP 加速度（km/s²）；0 表示关闭光压；
      rtol, atol          : DOP853 相对/绝对容差（默认 1e-12，高精度）；
      max_step_s          : 最大积分步长（s），默认 600，避免跨过快速变化项。
    返回字典：t_abs_s, target_pos (N,3) km, target_vel (N,3) km/s,
             nfev, success, model=PROPAGATION_MODEL_DESC。
    """
    y0 = np.asarray(y0, dtype=float).reshape(6)
    t_eval = np.asarray(t_eval_abs_s, dtype=float).reshape(-1)
    if len(t_eval) == 0 or not np.isfinite(t_eval).all() or np.any(np.diff(t_eval) < -1e-9):
        raise ValueError("t_eval_abs_s 必须是非空、有限、单调不减的时间序列。")
    t_end = float(t_start_abs_s) + float(duration_s)
    if t_eval[0] < t_start_abs_s - 1e-6 or t_eval[-1] > t_end + 1e-6:
        raise ValueError("t_eval_abs_s 超出预报时间区间。")

    def rhs(tt: float, yy: np.ndarray) -> np.ndarray:
        return np.concatenate([yy[3:], _acceleration(tt, yy, eph, srp_coeff_1au_km_s2)])

    sol = solve_ivp(rhs, (float(t_start_abs_s), t_end), y0, method="DOP853",
                    rtol=float(rtol), atol=float(atol), t_eval=t_eval,
                    max_step=float(max_step_s))
    if not sol.success:
        raise RuntimeError(f"DOP853 轨道积分失败：{sol.message}")
    pos = sol.y[:3].T.copy()
    vel = sol.y[3:].T.copy()
    if pos.shape != (len(t_eval), 3) or not (np.isfinite(pos).all() and np.isfinite(vel).all()):
        raise RuntimeError("轨道积分输出形状异常或含非有限值。")
    return dict(t_abs_s=t_eval, target_pos=pos, target_vel=vel,
                nfev=int(sol.nfev), success=bool(sol.success),
                model=PROPAGATION_MODEL_DESC)


def interpolate_state(time_s: np.ndarray, pos: np.ndarray, vel: np.ndarray,
                      t_query_s: float) -> tuple[np.ndarray, np.ndarray]:
    """在已知密集状态序列上线性插值得到 t_query_s 时刻的 [r,v]（km、km/s）。"""
    t = np.asarray(time_s, dtype=float)
    tq = float(t_query_s)
    if tq < float(t[0]) - 1e-6 or tq > float(t[-1]) + 1e-6:
        raise ValueError(f"目标状态时间 {tq:.3f}s 超出 CSV 范围 [{t[0]:.3f}, {t[-1]:.3f}]s。")
    r = np.array([np.interp(tq, t, np.asarray(pos, float)[:, d]) for d in range(3)])
    v = np.array([np.interp(tq, t, np.asarray(vel, float)[:, d]) for d in range(3)])
    return r, v


def propagate_target_from_offset(
        csv_time_s: np.ndarray, target_pos_csv: np.ndarray, target_vel_csv: np.ndarray,
        offset_s: float, duration_s: float, local_time_s: np.ndarray,
        eph: Ephemeris,
        srp_coeff_1au_km_s2: float = DEFAULT_SRP_COEFF_1AU_KM_S2,
        rtol: float = 1e-12, atol: float = 1e-12) -> dict[str, Any]:
    """从 CSV 目标弧段 offset_s 位置的状态出发，预报 duration_s（默认 24 h）。

    方案 A 语义：候选目标轨迹 r_target(t_local) = r_base(offset_s + t_local)，
    即从原目标弧段 offset_s 处的状态开始，以其绝对时间 t_abs=offset_s+t_local
    的太阳/月球星历向前积分 duration_s；输出在 local_time_s（观测卫星本地时间，
    0 起，与观测者 CSV 同一时间轴）上的目标位置/速度。
    返回字典：target_pos, target_vel（与 local_time_s 等长）, initial_pos_km,
             initial_vel_km_s, offset_s, duration_s, nfev, model。
    """
    r0, v0 = interpolate_state(csv_time_s, target_pos_csv, target_vel_csv, float(offset_s))
    local_t = np.asarray(local_time_s, dtype=float).reshape(-1)
    if local_t[0] < -1e-9 or local_t[-1] > float(duration_s) + 1e-6:
        raise ValueError(
            f"观测时间轴 [{local_t[0]:.3f}, {local_t[-1]:.3f}]s 超出预报时长 {duration_s:.3f}s。"
        )
    t_eval_abs = float(offset_s) + local_t
    out = propagate_orbit(np.r_[r0, v0], float(offset_s), float(duration_s),
                          t_eval_abs, eph, srp_coeff_1au_km_s2=srp_coeff_1au_km_s2,
                          rtol=rtol, atol=atol)
    out.update(initial_pos_km=r0, initial_vel_km_s=v0,
               offset_s=float(offset_s), duration_s=float(duration_s))
    return out


def validate_against_reference(csv_time_s: np.ndarray, target_pos_csv: np.ndarray,
                               target_vel_csv: np.ndarray, offset_s: float,
                               local_time_s: np.ndarray, prop_pos: np.ndarray,
                               prop_vel: np.ndarray) -> dict[str, Any]:
    """在方案 A 重叠区间（offset+local_t ≤ CSV 末端）内与 STK 原始目标状态对比误差。"""
    t = np.asarray(csv_time_s, dtype=float)
    t_abs = float(offset_s) + np.asarray(local_time_s, dtype=float)
    mask = t_abs <= float(t[-1]) + 1e-6
    if not mask.any():
        return dict(overlap_hours=0.0, n_compare=0,
                    max_pos_err_km=float("nan"), rms_pos_err_km=float("nan"),
                    max_vel_err_km_s=float("nan"), rms_vel_err_km_s=float("nan"))
    # 用原始密集 CSV 目标状态在 t_abs 线性插值作为参考
    ref_r = _interp_vec(t, np.asarray(target_pos_csv, float), t_abs[mask])
    ref_v = _interp_vec(t, np.asarray(target_vel_csv, float), t_abs[mask])
    dr = np.linalg.norm(np.asarray(prop_pos, float)[mask] - ref_r, axis=1)
    dv = np.linalg.norm(np.asarray(prop_vel, float)[mask] - ref_v, axis=1)
    return dict(
        overlap_hours=float((t_abs[mask][-1] - t_abs[mask][0]) / 3600.0),
        n_compare=int(mask.sum()),
        max_pos_err_km=float(dr.max()), rms_pos_err_km=float(np.sqrt(np.mean(dr ** 2))),
        max_vel_err_km_s=float(dv.max()), rms_vel_err_km_s=float(np.sqrt(np.mean(dv ** 2))),
    )
