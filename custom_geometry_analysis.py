# -*- coding: utf-8 -*-
"""多时刻 J2000 位置/速度 → CF-IPSA 最优积累时间与探测能力二次分析（独立脚本）。

适用场景
--------
只有观测者和目标在多个时刻的 J2000 位置、速度（没有显式加速度），希望直接得到：
  * 中心时刻的相对位置 r、相对速度 v、相对加速度 a；
  * 像面角速度 ω、角加速度 α；
  * 以初始时刻观测者→目标连线为**固定惯性指向**的弧段像面投影、出视场时刻/可见时间段；
  * 在可见时间段内优化单帧曝光时间 t_exp、总帧数 N、最佳积累时间 T_peak、最佳 SNR；
  * 按观测者-目标-太阳几何逐采样计算目标视星等，并在每个历元多帧积累优化后按论文式(27)
    （SNR 阈值 7.68）计算极限星等；
  * 输出五张共用横轴（观测起始历元）的演化图：
    1) fig_brightness_and_limiting_mag_vs_epoch.png：同一星等纵轴上同时画出目标视星等
       与多帧积累后极限星等；
    2) fig_exposure_vs_epoch.png：最优单帧曝光时间随历元变化；
    3) fig_frame_count_vs_epoch.png：对应帧数随历元变化；
    4) fig_angular_velocity_vs_epoch.png：像面角速度模长 |ω| 随历元变化；
    5) fig_angular_acceleration_vs_epoch.png：像面角加速度模长 |α| 随历元变化；
  * 兼容保留：固定 10 s 曝光的 CF-IPSA 预算选窗与极限星等（cfipsa 字段）。

核心思路（详见《中文注释与二次分析指南.md》路线 B2/情况一）
------------------------------------------------------------
1. 相对运动：r_rel(t)=r_t(t)-r_o(t)，v_rel(t)=v_t(t)-v_o(t)；
   观测者与目标只要在同一 J2000 参考系/同一原点/同一历元，相减后共同原点平移自动抵消。
2. 以分析时刻 t_c 为中心令 τ=t-t_c，在所选时间窗口内做局部最小二乘：
     * 位置二次拟合：r_rel(τ) = c0 + c1·τ + c2·τ²  → c0 为 r0（也可取 c1 作速度交叉检查）；
     * 速度一次拟合：v_rel(τ) = d0 + d1·τ        → d0 为 v0，d1 为相对加速度 a0。
   用已有速度拟合加速度比对位置拟合二次导数更稳健（实测 ω 误差可小两个量级）。
3. 调用 `orbit_fourier_validation.image_plane_motion`（论文式 2、3）把相对状态
   (r0, v0, a0) 投影到中心时刻视线切平面，得到 ω、α（rad 制，再转 arcsec 制）。
4. 固定惯性指向像面投影（论文式 1）：u0=r_rel(0)/|r_rel(0)|，B 为与 u0 正交的像面基，
   q(t)=Bᵀu_los(t)/(u0ᵀu_los(t))，直到 |q| 超过半视场 FOV 即脱离视场；得到可见段 [0,t_exit]。
5. 调用 `observation_model.peak_observation`（rad 制）与同一 CF-IPSA 闭式模型，在可见时长
   约束内优化单帧曝光 t_exp、帧周期 Δ、帧数 N、T_peak、最佳 SNR，并生成 SNR(T) 曲线；
   受可见时长限制时自动在 [min_exposure, min(max_exposure,t_exit)] 内重新搜索曝光。
6. 沿 CSV 逐历元扫描：每个起点用各自观测几何算视星等、优化可见窗口内曝光与帧数，
   再按 m_lim = 18 + 2.5 log10(SNR_best / 7.68) 算多帧积累后的极限星等；
   输出三张共用横轴的演化图：亮度/极限星等合并图、曝光时间图、帧数图。

输出文件（--out-dir）
---------------------
  summary.json                 标量结果、拟合、投影/可见窗口摘要、优化观测参数、逐历元统计
  fig_brightness_and_limiting_mag_vs_epoch.png
                               合并演化图（双曲线共用 mag 纵轴）：目标视星等 m_app 与
                               多帧积累后极限星等 m_lim 随起始历元演化（SNR 阈值 7.68）
  fig_exposure_vs_epoch.png    单帧曝光时间演化图（单纵轴、一条曲线），横轴与前一张图相同
  fig_frame_count_vs_epoch.png 帧数演化图（单纵轴、一条曲线），横轴与前一张图相同
  fig_angular_velocity_vs_epoch.png
                               像面角速度模长 |ω| 演化图（arcsec/s，单纵轴、一条曲线）
  fig_angular_acceleration_vs_epoch.png
                               像面角加速度模长 |α| 演化图（arcsec/s²，单纵轴、一条曲线）
  epoch_scan.csv               逐历元扫描明细（含 app_mag、snr_best_v18、m_lim 等）
  snr_curve.csv                选定起点的积累时间 T(s) 与对应优化 SNR 曲线
  image_plane_projection.csv   逐采样时刻像面坐标 θx/θy(arcsec)、距离、可见标记、sun_phase_deg、app_mag

输入 CSV 格式（UTF-8，首行表头，逗号分隔；单位 s、km、km/s）
-----------------------------------------------------------
time_s,
target_x,target_y,target_z,target_vx,target_vy,target_vz,
observer_x,observer_y,observer_z,observer_vx,observer_vy,observer_vz
  * time_s    : 相对时间（秒），至少 3 个不同时刻，建议 5~15 个、近似对称分布在分析时刻两侧；
  * target_*  : 目标地心（或质心）J2000 位置 km、速度 km/s；
  * observer_*: 观测者同一参考系 J2000 位置 km、速度 km/s。
所有列名区分大小写；多余列会被忽略。

时间轴与 --at-time / --window-s 约定
-----------------------------------
  * CSV 的 time_s 是原始时间轴；--at-time T 表示把 CSV 中时刻 T 的状态选为观测起点，
    该时刻重设为新的横轴 0 时刻；初始惯性指向 u0=r_rel(T)/|r_rel(T)| 随之改变；
    像面投影与“直至脱离视场”的可见窗口只使用 T 之后的弧段（slice_arc_from_start）。
  * --window-s 是以 T 为中心、在 CSV 全弧段上取局部样本的半宽（|t-T|≤window-s），
    用于拟合 T 时刻的 ω、α；默认 300 s。若 T 不在采样点上，弧段起点状态线性插值。
  * 视线/可见时长只由 T 时刻初始指向与 FOV 决定；增大 T 会改变目标和观测者位置、
    初始指向和剩余弧长，因此不同 T 可能有不同的可见时长与最优曝光/SNR。

运行方式
--------
  # 1) 自检（无需输入文件，生成合成示例并分析）
  python -B custom_geometry_analysis.py --demo --out-dir custom_out

  # 2) 分析自己的数据
  python -B custom_geometry_analysis.py my_states.csv --out-dir custom_out

  # 3) 指定分析时刻、窗口半宽、预算与论文表 3 的 PSF/抖动配置
  python -B custom_geometry_analysis.py my_states.csv --at-time 0 --window-s 300 \
      --budgets 600 1800 3600 --cap-s 3600 --psf-fwhm 13.751 --jitter 0.20

  # 4) 作为 Python 库调用
  from custom_geometry_analysis import analyze_states
  result = analyze_states(time_s, target_pos, target_vel, observer_pos, observer_vel)

重要注意
--------
  * --psf-fwhm / --jitter 必须在首次 import application/model.py 之前修改
    sensor_config.SENSOR_CONFIG；脚本仅在 CLI 首次运行或 --demo 时生效。论文定稿
    表 3 用 --psf-fwhm 13.751 --jitter 0.20（默认保留 sensor_config.py 的旧 4″/0.2″）。
  * 拟合窗口长度 `--window-s`（半宽，秒）需要按你的数据做收敛检查：对同一数据分别
    用不同半宽/拟合点数运行，观察 ω、α 是否稳定；残差比与两套加速度差异会在输出中给出。
  * 位置/速度需为同一参考系、同一原点、同一历元（如都是地心 J2000）；脚本不做坐标系转换。
  * 本脚本只使用“多时刻序列拟合”求加速度，不依赖外部 FITS/STK/MATLAB 数据；需要项目内
    code_py/ 与 application/ 的源码，不修改项目任何输出目录（除非指定 --out-dir）。
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from pathlib import Path
from typing import Any

# 在首次 import numpy 之前限制 BLAS 线程数（与 application/model.py 一致），
# 避免小矩阵/向量矩阵乘时多线程同步开销（实测可把逐历元扫描提速数十倍）。
for _key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_key, "1")

import numpy as np
import pandas as pd

import target_brightness as tb

ROOT = Path(__file__).resolve().parent
ARCSEC_TO_RAD = np.pi / (180.0 * 3600.0)

POS_COLS = ("target_x", "target_y", "target_z")
VEL_COLS = ("target_vx", "target_vy", "target_vz")
OBS_POS_COLS = ("observer_x", "observer_y", "observer_z")
OBS_VEL_COLS = ("observer_vx", "observer_vy", "observer_vz")
SUN_COLS = ("sun_x", "sun_y", "sun_z")
MOON_COLS = ("moon_x", "moon_y", "moon_z")
REQUIRED_COLS = ("time_s", *POS_COLS, *VEL_COLS, *OBS_POS_COLS, *OBS_VEL_COLS)

# 论文式(27) / application/model.py 的极限星等换算：m_lim = M + 2.5 log10(SNR/THRESH)
# 按用户要求，SNR 阈值固定取 7.68（model.py 的未舍入值约为 7.6779，差异可忽略）。
LIMITING_SNR_THRESHOLD = 7.68


def limiting_magnitude(snr, threshold: float = LIMITING_SNR_THRESHOLD,
                       reference_mag: float = 18.0):
    """由匹配滤波 SNR 换算极限星等（论文式 27 / application/model.py:mag）。

    参数：
      snr           : 参考星等 reference_mag（默认 V=18）下的匹配滤波 SNR，标量或数组；
      threshold     : SNR 阈值，默认 7.68；
      reference_mag : SNR 对应的参考星等，默认 18。
    返回：
      m_lim = reference_mag + 2.5·log10(snr / threshold)，单位 mag；标量输入返回 float。
    说明：若 snr 是目标实际星等 m_app 下的 SNR，则调用时传 reference_mag=m_app，
          结果与“先换算到 V=18 参考 SNR 再套公式”完全等价。
    """
    arr = np.asarray(snr, dtype=float)
    with np.errstate(divide="ignore", invalid="ignore"):
        out = float(reference_mag) + 2.5 * np.log10(arr / float(threshold))
    return float(out) if out.ndim == 0 else out


# ---------------------------------------------------------------------------
# 模型载入与传感器覆盖
# ---------------------------------------------------------------------------
def load_model(psf_fwhm: float | None = None, jitter: float | None = None):
    """导入 application/model.py；可选在 import 前覆盖 PSF FWHM 与抖动。

    参数：
      psf_fwhm : 光学 Gaussian 等效 PSF FWHM（arcsec，主轴=次轴）；None 保留 sensor_config.py 默认值。
      jitter   : 指向抖动每轴标准差（arcsec，x=y）；None 保留默认值。
    返回：
      M : application/model.py 模块对象（含 params/times/counts/score/mag 等）。
    说明：model.py 在 import 时计算 V/FWHM/RATE/VAR 等模块常量，因此覆盖必须在
      首次 import model 之前设置 sensor_config.SENSOR_CONFIG 字典；重复调用时若 model
      已在 sys.modules 中，则返回既有模块（覆盖参数不生效）。
    """
    code_dir = ROOT / "code_py"
    app_dir = ROOT / "application"
    for p in (code_dir, app_dir):
        if str(p) not in sys.path:
            sys.path.insert(0, str(p))
    import sensor_config  # noqa: WPS433（故意延迟导入，便于先改配置再 import model）

    if psf_fwhm is not None:
        sensor_config.SENSOR_CONFIG["optics"]["psf_fwhm_major_arcsec"] = float(psf_fwhm)
        sensor_config.SENSOR_CONFIG["optics"]["psf_fwhm_minor_arcsec"] = float(psf_fwhm)
    if jitter is not None:
        sensor_config.SENSOR_CONFIG["pointing"]["jitter_sigma_x_arcsec"] = float(jitter)
        sensor_config.SENSOR_CONFIG["pointing"]["jitter_sigma_y_arcsec"] = float(jitter)
    import model as M  # noqa: WPS433

    return M


# ---------------------------------------------------------------------------
# 数据读取与校验
# ---------------------------------------------------------------------------
def read_states_csv(path: str | Path) -> dict[str, np.ndarray]:
    """读取并校验多时刻 J2000 状态 CSV（列名见模块 docstring）。

    参数：path CSV 文件路径。
    返回：字典，键为 time_s / target_pos / target_vel / observer_pos / observer_vel
          （time_s 形状 (N,)，位置速度形状 (N,3)；位置 km、速度 km/s）。
    校验：必需列齐全；N≥3；时间严格递增（若未排序则自动按时间排序）；
          数值全部有限。
    """
    frame = pd.read_csv(path)
    missing = [c for c in REQUIRED_COLS if c not in frame.columns]
    if missing:
        raise ValueError(f"CSV 缺少必需列：{missing}\n需要的列：{list(REQUIRED_COLS)}")
    order = np.argsort(frame["time_s"].to_numpy(float), kind="stable")
    frame = frame.iloc[order].reset_index(drop=True)
    time_s = frame["time_s"].to_numpy(float)
    if len(time_s) < 3:
        raise ValueError("至少需要 3 个不同时刻才能拟合相对加速度（建议 5~15 个）。")
    if np.any(np.diff(time_s) <= 0):
        raise ValueError("time_s 必须互不相同（严格递增）。")
    target_pos = frame[list(POS_COLS)].to_numpy(float)
    target_vel = frame[list(VEL_COLS)].to_numpy(float)
    observer_pos = frame[list(OBS_POS_COLS)].to_numpy(float)
    observer_vel = frame[list(OBS_VEL_COLS)].to_numpy(float)
    arrays = dict(time_s=time_s, target_pos=target_pos, target_vel=target_vel,
                  observer_pos=observer_pos, observer_vel=observer_vel)
    # 可选：太阳/月球 J2000 位置列（单位 km；新版 main_detection.m 导出）
    if all(c in frame.columns for c in SUN_COLS):
        arrays["sun_pos"] = frame[list(SUN_COLS)].to_numpy(float)
    if all(c in frame.columns for c in MOON_COLS):
        arrays["moon_pos"] = frame[list(MOON_COLS)].to_numpy(float)
    for name, arr in arrays.items():
        if not np.isfinite(arr).all():
            raise ValueError(f"列数据 {name} 含 NaN/inf。")
    return arrays


def load_sun_csv(path: str | Path, time_s: np.ndarray) -> np.ndarray:
    """读取独立太阳位置 CSV（列 sun_x,sun_y,sun_z，单位 km，J2000）并对齐到时间轴。

    参数：path 太阳位置 CSV；time_s (N,) CSV 主文件的时间轴（s）。
    兼容两类文件：
      * 含 time_s 列：按主时间轴线性插值到各时刻；
      * 与主 CSV 行数相同且无 time_s 列：直接逐行对应；否则报错。
    返回：(N,3) km。
    """
    df = pd.read_csv(path)
    missing = [c for c in SUN_COLS if c not in df.columns]
    if missing:
        raise ValueError(f"太阳位置 CSV 缺少列 {missing}，需要 {list(SUN_COLS)}。")
    sun = df[list(SUN_COLS)].to_numpy(float)
    if "time_s" in df.columns:
        ts = df["time_s"].to_numpy(float)
        if len(ts) == len(time_s) and np.allclose(ts, time_s, atol=1e-6):
            out = sun
        else:
            out = np.column_stack([np.interp(time_s, ts, sun[:, d]) for d in range(3)])
    elif len(sun) == len(time_s):
        out = sun
    else:
        raise ValueError(f"太阳位置 CSV 行数 {len(sun)} 与主 CSV 时间点数 {len(time_s)} 不一致，"
                         f"且没有 time_s 列可用于插值。")
    if not np.isfinite(out).all():
        raise ValueError("太阳位置数据含 NaN/inf。")
    return out


def resolve_sun_positions(arrays: dict[str, Any], csv_path: str | Path | None,
                          sun_csv: str | Path | None = None,
                          allow_approx: bool = True) -> tuple[np.ndarray, str]:
    """确定每个时刻的太阳 J2000 位置 (km)：优先 CSV 列 / --sun-csv / 解析近似兜底。

    返回：(sun_pos (N,3), source)，source ∈ {'csv_columns','sun_csv','analytic_approx'}。
    """
    t = np.asarray(arrays["time_s"], float)
    if "sun_pos" in arrays and arrays["sun_pos"] is not None:
        sun = np.asarray(arrays["sun_pos"], float)
        if sun.shape != (len(t), 3) or not np.isfinite(sun).all():
            raise ValueError("CSV 的 sun_pos 形状或数值无效。")
        return sun, "csv_columns"
    if sun_csv is not None:
        return load_sun_csv(sun_csv, t), "sun_csv"
    if allow_approx and csv_path is not None:
        epoch_jd = tb.read_epoch_jd_from_meta(csv_path)
        if epoch_jd is not None:
            return tb.solar_position_j2000_approx(t, epoch_jd), "analytic_approx"
    raise ValueError(
        "未找到太阳 J2000 位置：请重新运行更新后的 code_stk/main_detection.m 使 CSV 含 "
        "sun_x,sun_y,sun_z 列，或用 --sun-csv 提供太阳位置 CSV（列 sun_x,sun_y,sun_z），"
        "或提供含 epoch_jd_first 的 *_meta.json 以启用解析太阳位置近似兜底。"
    )


def brightness_from_arrays(arrays: dict[str, Any], sun_pos: np.ndarray,
                           arhou: float = tb.ARHOU_DEFAULT,
                           aspec: float = tb.ASPEC_DEFAULT,
                           adiff: float = tb.ADIFF_DEFAULT) -> dict[str, Any]:
    """对 arrays 中的 target_pos/observer_pos 与 sun_pos 计算亮度序列（见 target_brightness）。"""
    return tb.brightness_series(arrays["observer_pos"], arrays["target_pos"], sun_pos,
                                arhou=arhou, aspec=aspec, adiff=adiff)


def _validate_inputs(time_s, target_pos, target_vel, observer_pos, observer_vel):
    """把 Python 库接口的数组输入统一为 float ndarray 并做形状/有限性校验。"""
    t = np.asarray(time_s, dtype=float).reshape(-1)
    r_t = np.asarray(target_pos, dtype=float)
    v_t = np.asarray(target_vel, dtype=float)
    r_o = np.asarray(observer_pos, dtype=float)
    v_o = np.asarray(observer_vel, dtype=float)
    n = len(t)
    for name, arr in (("target_pos", r_t), ("target_vel", v_t),
                      ("observer_pos", r_o), ("observer_vel", v_o)):
        if arr.shape != (n, 3):
            raise ValueError(f"{name} 形状应为 ({n}, 3)，实际为 {arr.shape}。")
        if not np.isfinite(arr).all():
            raise ValueError(f"{name} 含 NaN/inf。")
    if n < 3:
        raise ValueError("至少需要 3 个不同时刻。")
    if not np.isfinite(t).all() or np.any(np.diff(t) <= 0):
        raise ValueError("time_s 必须严格递增且有限。")
    return t, r_t, v_t, r_o, v_o


# ---------------------------------------------------------------------------
# 相对运动局部拟合与像面运动
# ---------------------------------------------------------------------------
def fit_relative_motion(time_s, target_pos, target_vel, observer_pos, observer_vel,
                        at_time_s: float | None = None, window_s: float | None = None,
                        position_degree: int = 2) -> dict[str, Any]:
    """在分析时刻附近拟合相对位置、速度与加速度。

    参数：
      time_s : (N,) 时间（s），严格递增；
      target_pos/observer_pos : (N,3) J2000 位置（km，同一参考系/原点）；
      target_vel/observer_vel : (N,3) J2000 速度（km/s）；
      at_time_s : 分析中心时刻（s）；None 时取时间范围中点；
      window_s  : 只使用 |t-at_time_s|≤window_s 的样本；None 使用全部样本；
      position_degree : 相对位置拟合阶数（默认 2；可设 3 做交叉检查）。
    返回字典：
      t_c, n_used, t_span_s,
      r_rel0_km, v_rel0_km_s, a_rel_km_s2（速度线性拟合给出的中心值）,
      a_rel_from_pos_km_s2（位置拟合二阶导给出的 a，用于交叉检查）,
      r_fit_rms_km, v_fit_rms_km_s（拟合残差 RMS），
      velocity_fit_degree=1, position_fit_degree=position_degree。
    """
    t, r_t, v_t, r_o, v_o = _validate_inputs(time_s, target_pos, target_vel, observer_pos, observer_vel)
    if position_degree not in (2, 3):
        raise ValueError("position_degree 仅支持 2 或 3。")
    if at_time_s is None:
        t_c = float(0.5 * (t[0] + t[-1]))
    else:
        t_c = float(at_time_s)
        if not (t[0] - 1e-9 <= t_c <= t[-1] + 1e-9):
            raise ValueError(f"at_time_s={t_c} 超出数据时间范围 [{t[0]}, {t[-1]}]。")
    mask = np.ones(len(t), dtype=bool) if window_s is None else (np.abs(t - t_c) <= float(window_s) + 1e-12)
    n_used = int(mask.sum())
    if n_used < 3:
        raise ValueError(f"窗口 {window_s}s 内只有 {n_used} 个样本（至少 3 个，建议 ≥5 个）。")
    if n_used <= 1 + position_degree + 1:
        raise ValueError("样本数相对拟合阶数过少，请增加窗口内点数或降低阶数。")

    r_rel = r_t[mask] - r_o[mask]
    v_rel = v_t[mask] - v_o[mask]
    tau = t[mask] - t_c

    # 位置拟合：r_rel(τ)=Σ c_k τ^k；c0 为零时刻相对位置，2·c2 为位置导数的加速度（deg=2）
    coef_r = np.polynomial.polynomial.polyfit(tau, r_rel, position_degree)
    r0 = coef_r[0]
    a_from_pos = (2.0 * coef_r[2]) if position_degree >= 2 else np.full(3, np.nan)
    # 手动按幂次计算拟合值与残差（coef_r 形状 (阶数+1, 3)；tau 为 (N,)）
    r_hat = coef_r[0] + np.outer(tau, coef_r[1]) + np.outer(tau ** 2, coef_r[2])
    if position_degree == 3:
        r_hat = r_hat + np.outer(tau ** 3, coef_r[3])
    r_rms = float(np.sqrt(np.mean((r_rel - r_hat) ** 2)))

    # 速度线性拟合：v_rel(τ)=d0+d1·τ；d0 为零时刻相对速度，d1 为相对加速度
    coef_v = np.polynomial.polynomial.polyfit(tau, v_rel, 1)
    v0 = coef_v[0]
    a0 = coef_v[1]
    v_hat = coef_v[0] + np.outer(tau, coef_v[1])
    v_rms = float(np.sqrt(np.mean((v_rel - v_hat) ** 2)))

    return dict(t_c=t_c, n_used=n_used, t_span_s=float(t[mask][-1] - t[mask][0]),
                r_rel0_km=r0, v_rel0_km_s=v0, a_rel_km_s2=a0,
                a_rel_from_pos_km_s2=a_from_pos,
                r_fit_rms_km=r_rms, v_fit_rms_km_s=v_rms,
                velocity_fit_degree=1, position_fit_degree=position_degree)


def compute_image_motion(fit: dict[str, Any]) -> dict[str, Any]:
    """由拟合得到的相对状态 (r0, v0, a0) 计算像面角速度与角加速度（论文式 2、3）。

    参数：fit 为 fit_relative_motion 返回字典。
    返回字典：
      distance_km : 中心时刻目标相对观测者距离；
      omega_arcsec_s (2,), alpha_arcsec_s2 (2,) : 切平面（局部像面）角速度/角加速度；
      omega_rad_s (2,), alpha_rad_s2 (2,)       : 同上，rad 制；
      motion_arcsec (4,) = [ωx, ωy, αx, αy]（arcsec/s、arcsec/s²）。
    关键：image_plane_motion 输出为 rad 制，这里除以 ARCSEC_TO_RAD 转为 arcsec 制。
    """
    from orbit_fourier_validation import image_plane_motion  # 延迟导入避免循环

    r0 = np.asarray(fit["r_rel0_km"], float)[None, :]
    v0 = np.asarray(fit["v_rel0_km_s"], float)[None, :]
    a0 = np.asarray(fit["a_rel_km_s2"], float)[None, :]
    zero = np.zeros_like(r0)
    distance_km, motion_rad = image_plane_motion((r0, v0, a0), (zero, zero, zero))
    motion_arcsec = motion_rad[0] / ARCSEC_TO_RAD
    return dict(distance_km=float(distance_km[0]),
                omega_rad_s=motion_rad[0, :2].copy(),
                alpha_rad_s2=motion_rad[0, 2:].copy(),
                omega_arcsec_s=motion_arcsec[:2].copy(),
                alpha_arcsec_s2=motion_arcsec[2:].copy(),
                motion_arcsec=motion_arcsec.copy())


# ---------------------------------------------------------------------------
# 选择观测弧段起始时刻（--at-time 语义：该时刻作为新的 t=0 / 初始指向）
# ---------------------------------------------------------------------------
def slice_arc_from_start(time_s, target_pos, target_vel, observer_pos, observer_vel,
                         start_time_s: float | None = None) -> dict[str, Any]:
    """把 CSV 中 start_time_s 时刻作为新的观测起点 t=0，返回其后的弧段（时间重设为 0 起）。

    参数：
      time_s : (N,) CSV 原始时间轴（s），严格递增；
      target_pos/observer_pos : (N,3) km；target_vel/observer_vel : (N,3) km/s；
      start_time_s : 观测起始时刻（CSV 原始时间轴，s）；None 表示取 CSV 第一个时刻。
    返回字典：
      start_time_s   : 选定的起始时刻（原始时间轴，s）；
      time_s         : (M,) 相对时间（s），首点 0，严格递增；
      target_pos/target_vel/observer_pos/observer_vel : 相应对齐后的数组（M 行）；
    实现：若 start_time_s 恰好等于某采样时刻则直接切片；否则在前后相邻采样间做线性插值
      得到起始状态（首点 t=0），再接上之后的所有原始采样点。
    说明：此函数只切片弧段用于“固定惯性指向投影 + 可见窗口”；局部 ω/α 拟合仍可在 CSV
      全弧段上以 start_time_s 为中心取窗口（--window-s），不受切片影响。
    """
    t, r_t, v_t, r_o, v_o = _validate_inputs(time_s, target_pos, target_vel, observer_pos, observer_vel)
    start = float(t[0]) if start_time_s is None else float(start_time_s)
    if start < t[0] - 1e-9 or start > t[-1] + 1e-9:
        raise ValueError(f"at_time={start} 超出 CSV 时间范围 [{t[0]}, {t[-1]}]。")
    tol = 1e-9 * max(1.0, abs(start))
    exact = np.flatnonzero(np.abs(t - start) <= tol)
    if len(exact) > 0:
        i0 = int(exact[0])
        tt = t[i0:] - start
        out = (r_t[i0:], v_t[i0:], r_o[i0:], v_o[i0:])
    else:
        def interp(arr):
            return np.array([np.interp(start, t, arr[:, d]) for d in range(3)], dtype=float)
        idx = int(np.searchsorted(t, start, side="right"))
        tt = np.r_[0.0, t[idx:] - start]
        out = (np.vstack([interp(r_t), r_t[idx:]]), np.vstack([interp(v_t), v_t[idx:]]),
               np.vstack([interp(r_o), r_o[idx:]]), np.vstack([interp(v_o), v_o[idx:]]))
    if len(tt) < 2 or tt[-1] <= 0:
        raise ValueError(f"起始时刻 {start} 之后的弧段过短（至少需要 2 个采样点）。")
    return dict(start_time_s=start, time_s=tt, target_pos=out[0], target_vel=out[1],
                observer_pos=out[2], observer_vel=out[3],
                n_arc=int(len(tt)), duration_s=float(tt[-1] - tt[0]))


# ---------------------------------------------------------------------------
# 固定惯性指向的弧段像面投影与视场可见窗口
# ---------------------------------------------------------------------------
def project_arc_fixed_pointing(time_s, target_pos, observer_pos, M,
                               fov_arcsec: float | None = None,
                               fov_deg: float | None = None) -> dict[str, Any]:
    """以初始时刻观测者→目标连线作为固定惯性指向，对整段弧做像面投影并判断何时出视场。

    参数：
      time_s      : (N,) 时间（s）；内部平移为从 0 开始的相对时间 time_s - time_s[0]；
      target_pos  : (N,3) 目标 J2000 位置（km）；
      observer_pos: (N,3) 观测者 J2000 位置（km，同一参考系/原点）；
      M           : load_model() 返回的 model 模块（提供 basis 与默认半视场 FOV）；
      fov_arcsec  : 方形视场半角（arcsec），None 时用 M.FOV=(width_pixels/2-16)*P；
      fov_deg     : 视场半角（deg），给出时优先于 fov_arcsec（换算 ×3600）。
    返回字典：
      time_s            : (N,) 相对时间（s，首点为 0）；
      q_arcsec          : (N,2) 像面投影坐标 [θx, θy]（arcsec），固定惯性基 B；
      visible_mask      : (N,) bool，t∈[0, t_exit] 的可见段掩码；
      t_exit_s          : 目标首次越过视场边界的时刻（s；若数据内未出视场则为末时刻）；
      exit_reason       : 'fov_exit'（脱离视场）或 'data_end'（数据结束时仍未出视场）；
      t_exit_abs_s      : 对应的原始时间轴时刻；
      fov_arcsec / fov_deg : 使用的视场半角；
      basis_2x3, u0     : 固定像面基（两行 [u,v]）与初始视线单位向量；
      initial_range_km, min_range_km, max_range_km : 可见段内观测者-目标距离；
      visible_samples, q_max_abs_arcsec, q_exit_arcsec : 诊断量。

    投影公式（论文式 1，gnomonic 投影）：
      u_los(t)=r_rel(t)/|r_rel(t)|，u0=u_los(0) 为固定惯性指向；
      B 的两行为与 u0 正交的基向量 u、v（按 M.basis 的约定：u∝参考轴×u0, v=u0×u）；
      q(t) = Bᵀu_los(t) / (u0ᵀu_los(t))（rad），再转 arcsec；
      可见条件：u0ᵀu_los(t)>0 且 max(|q_x|,|q_y|) ≤ FOV 半角。
    出视场时刻：对首次超界的相邻采样点做二分插值，返回亚采样精度的 t_exit。
    关键语法：with np.errstate(...) 抑制分母为 0 的警告；np.flatnonzero(~inside)[0]
      找首次出界索引；60 次对分把越界时刻细化到 ~1e-18 相对精度。
    """
    t_raw = np.asarray(time_s, float).reshape(-1)
    t = t_raw - t_raw[0]
    r_t = np.asarray(target_pos, float)
    r_o = np.asarray(observer_pos, float)
    r_rel = r_t - r_o
    dist = np.linalg.norm(r_rel, axis=1)
    if np.any(dist <= 0) or not np.isfinite(dist).all():
        raise ValueError("目标与观测者距离必须为正且有限。")
    u_los = r_rel / dist[:, None]
    u0 = u_los[0].copy()
    # 与 model.basis 相同约定：返回 [u; v; d] 三行，取前两行为像面 x/y 基
    basis = M.basis(u0[None, :])[0]
    B2 = basis[:2, :].copy()
    denom = u_los @ u0
    numer = u_los @ B2.T                       # (N,2) = Bᵀ u_los
    q_arcsec = np.full_like(numer, np.nan)
    good_denom = denom > 0
    q_arcsec[good_denom] = numer[good_denom] / denom[good_denom, None] / ARCSEC_TO_RAD

    if fov_deg is not None:
        fov_arcsec = float(fov_deg) * 3600.0
    elif fov_arcsec is None:
        fov_arcsec = float(M.FOV)             # model.py 中 FOV 为半视场角（arcsec）
    fov_arcsec = float(fov_arcsec)
    if not np.isfinite(fov_arcsec) or fov_arcsec <= 0:
        raise ValueError("FOV 半角必须为正（arcsec 或 deg）。")

    inside = (good_denom & np.isfinite(q_arcsec).all(axis=1)
              & (np.max(np.abs(q_arcsec), axis=1) <= fov_arcsec))
    if not inside[0]:
        raise ValueError("初始时刻目标不在视场内，请检查输入状态或 FOV 设置。")

    bad = np.flatnonzero(~inside)
    if len(bad) == 0:
        exit_index = len(t)
        t_exit = float(t[-1])
        exit_reason = "data_end"
        q_exit = q_arcsec[-1].copy()
        t_exit_abs = float(t_raw[-1])
    else:
        j = int(bad[0])
        q0, q1 = q_arcsec[j - 1], q_arcsec[j]
        d0, d1 = float(denom[j - 1]), float(denom[j])

        def outside_metric(frac: float) -> float:
            """线性插值到 frac∈[0,1]，返回 max(|q|)-FOV（分母≤0 时直接判为出界）。"""
            qf = (1.0 - frac) * q0 + frac * q1
            df = (1.0 - frac) * d0 + frac * d1
            if not np.isfinite(qf).all() or df <= 0:
                return 1.0
            return float(np.max(np.abs(qf)) - fov_arcsec)

        lo, hi = 0.0, 1.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            if outside_metric(mid) <= 0.0:
                lo = mid
            else:
                hi = mid
        frac = 0.5 * (lo + hi)
        t_exit = float(t[j - 1] + frac * (t[j] - t[j - 1]))
        t_exit_abs = float(t_raw[j - 1] + frac * (t_raw[j] - t_raw[j - 1]))
        exit_index = j
        exit_reason = "fov_exit"
        q_exit = ((1.0 - frac) * q0 + frac * q1).copy()

    visible = t <= t_exit + 1e-12 * max(1.0, abs(t_exit))
    if not visible.any():                       # 仅第一个点可见的极端情况
        visible[0] = True
    q_vis = q_arcsec[visible]
    return dict(
        time_s=t, time_s_abs=t_raw, q_arcsec=q_arcsec, visible_mask=visible,
        t_exit_s=t_exit, t_exit_abs_s=t_exit_abs, exit_reason=exit_reason,
        exit_index=exit_index, fov_arcsec=fov_arcsec, fov_deg=fov_arcsec / 3600.0,
        basis_2x3=B2, u0=u0,
        initial_range_km=float(dist[0]), min_range_km=float(dist[visible].min()),
        max_range_km=float(dist[visible].max()), visible_samples=int(visible.sum()),
        q_max_abs_arcsec=float(np.max(np.abs(q_vis))) if len(q_vis) else 0.0,
        q_exit_arcsec=q_exit, distance_km=dist,
    )


# ---------------------------------------------------------------------------
# 优化单帧曝光时间与 SNR 演化曲线（复用 code_py/observation_model.py 的模型）
# ---------------------------------------------------------------------------
def _observation_context(motion: dict[str, Any], mag: float = 18.0,
                         background_e_per_s_pixel: float | None = None) -> dict[str, Any]:
    """准备 observation_model 所需的传感器/目标电子率上下文（全部 SI-弧度制）。

    参数：motion 为 compute_image_motion 返回字典（含 omega_rad_s、alpha_rad_s2）；
          mag 为目标 V 视星等（默认 18，用 snr_inputs 的 V=18 电子率按
          10^(-0.4(mag-18)) 缩放）；
          background_e_per_s_pixel 为可选的总背景电子率（黄道光/天空+暗电流，
          e-/s/px，单值）；None 时使用 sensor_config 的固定背景+暗电流。
    返回字典：om（observation_model 模块）、rate（目标电子率 e-/s）、rate_v18、
      pixel_rad（像元角尺度 rad）、angular（1×4 [ωx,ωy,αx,αy] rad 制）、
      static_cov（2×2 静态协方差 rad²，含像元积分）、omega、alpha、
      background（背景+暗电流 e-/s/px）、read_variance（读出噪声方差 e-²）、
      readout（读出死区 s）、min_period（1/max_fps s）、measured_period、
      min_exposure_s、max_exposure_s。
    注意：调用前需已通过 load_model(--psf-fwhm/--jitter) 设置传感器配置。
    """
    import observation_model as om
    import sensor_config as sc
    import observation_atlas_config as oc

    zero_rate, rate_v18, pixel_rad = om.snr_inputs()
    rate = float(rate_v18 * 10.0 ** (-0.4 * (float(mag) - 18.0)))
    angular_rad = np.array([[
        motion["omega_rad_s"][0], motion["omega_rad_s"][1],
        motion["alpha_rad_s2"][0], motion["alpha_rad_s2"][1],
    ]], dtype=float)
    static_cov, omega, alpha = om._image_parameters(angular_rad, pixel_rad)
    det = sc.SENSOR_CONFIG["detector"]
    tim = sc.SENSOR_CONFIG["timing"]
    if background_e_per_s_pixel is None:
        background = (sc.SENSOR_CONFIG["background"]["electron_rate_per_s_pixel"]
                      + float(det["dark_current_e_per_s_pixel"]))
    else:
        background = float(background_e_per_s_pixel)
        if not np.isfinite(background) or background < 0:
            raise ValueError("background_e_per_s_pixel 必须为非负有限数。")
    read_variance = float(det["read_noise_e"]) ** 2
    readout = float(oc.OBSERVATION_CONFIG["readout_dead_time_s"])
    measured_period = tim["frame_period_s"]
    return dict(
        om=om, rate=rate, zero_rate=float(zero_rate), rate_v18=float(rate_v18),
        pixel_rad=float(pixel_rad), angular_rad=angular_rad,
        static_cov=np.asarray(static_cov, float), omega=np.asarray(omega[0], float),
        alpha=np.asarray(alpha[0], float), background=float(background),
        read_variance=float(read_variance), readout=readout,
        measured_period=None if measured_period is None else float(measured_period),
        min_period=float(1.0 / float(tim["max_frame_rate_fps"])),
        min_exposure_s=float(tim["min_exposure_s"]),
        max_exposure_s=float(tim["max_exposure_s"]), mag=float(mag),
    )


def _exposure_terms(ctx: dict[str, Any], exposure_s: float) -> dict[str, float]:
    """给定单帧曝光 t，返回 Σ(t)、κ、ρ1、取整损失、帧周期 Δ 等模型量（均 rad 制）。

    公式与 observation_model.peak_observation 完全一致：
      Σ(t)=Σ_static+(t²/12)·ωωᵀ；detΣ、trΣ⁻¹；κ=αᵀΣ⁻¹α；
      noise=B·t+σ_rn²；ρ1=rate·t·p/sqrt(4π·noise·sqrt(detΣ))；
      取整损失因子 loss_px=p²·trΣ⁻¹/48（N≥2 时乘在 SNR 上）；
      Δ=max(t+readout, 1/max_fps) 或实测 frame_period_s。
    """
    t = float(exposure_s)
    trail = np.outer(ctx["omega"], ctx["omega"])
    cov = ctx["static_cov"] + (t * t / 12.0) * trail
    inv = np.linalg.inv(cov)
    det = float(np.linalg.det(cov))
    kappa = float(ctx["alpha"] @ inv @ ctx["alpha"])
    trace_inv = float(np.trace(inv))
    noise = ctx["background"] * t + ctx["read_variance"]
    rho1 = float(ctx["rate"] * t * ctx["pixel_rad"]
                 / np.sqrt(4.0 * np.pi * noise * np.sqrt(det)))
    loss_round = float(ctx["pixel_rad"] ** 2 * trace_inv / 48.0)
    if ctx["measured_period"] is not None:
        cadence = float(ctx["measured_period"])
    else:
        cadence = float(max(t + ctx["readout"], ctx["min_period"]))
    return dict(exposure_s=t, covariance_rad2=cov, kappa_per_s4=kappa,
                rho1=rho1, loss_round=loss_round, cadence_s=cadence,
                noise_variance_e2=float(noise), trace_inv=trace_inv, det_cov=det)


def _log_snr_frames(terms: dict[str, float], n_frames: int) -> float:
    """给定曝光参数与帧数 N，返回 ln SNR（N=1 不加取整损失；N≥2 按论文式 26）。"""
    n = int(n_frames)
    if n < 1:
        return -np.inf
    span = (n - 1) * terms["cadence_s"]
    value = (np.log(terms["rho1"]) + 0.5 * np.log(n)
             - terms["kappa_per_s4"] * span ** 4 / 2880.0)
    if n > 1:
        value -= terms["loss_round"]
    return float(value)


def _best_frames_for_exposure(ctx: dict[str, Any], terms: dict[str, float],
                              visible_duration_s: float,
                              max_frames: int | None = None) -> tuple[int, float, int]:
    """在可见时长与可选最大帧数上限内为给定曝光选择最优总帧数 N。

    参数：ctx 上下文；terms _exposure_terms 结果；visible_duration_s 可见总时长（s）；
          max_frames：最大帧数上限（正整数；None 表示除可见窗口外不额外限制）。
    返回：(N_best, lnSNR_best, N_max_visible)。
    约束：从 t=0 开始观测，N 帧占用到末帧曝光结束的总时长
          (N-1)·Δ + t_exp ≤ visible_duration_s ⇒ N ≤ floor((t_vis-t_exp)/Δ)+1，
          且若设置 max_frames，则 N ≤ max_frames。
    候选：N=1、N_max、以及解析峰值 T_peak=(360/κ)^(1/4) 附近 floor(T_peak/Δ)+{-2..3}。
    """
    t = terms["exposure_s"]
    cad = terms["cadence_s"]
    if visible_duration_s < t - 1e-12:
        return 0, -np.inf, 0
    n_max_vis = int(np.floor((visible_duration_s - t) / cad + 1e-9)) + 1
    n_max_vis = max(1, n_max_vis)
    n_max = n_max_vis
    if max_frames is not None:
        if isinstance(max_frames, bool) or int(max_frames) < 1 or float(max_frames) != int(max_frames):
            raise ValueError("max_frames 必须为正整数或 None。")
        n_max = min(n_max, int(max_frames))
    candidates = {1, n_max}
    kappa = terms["kappa_per_s4"]
    if kappa > 0:
        t_peak = (360.0 / kappa) ** 0.25
        base = int(np.floor(t_peak / cad))
        for off in (-2, -1, 0, 1, 2, 3):
            n = base + off
            if 1 <= n <= n_max:
                candidates.add(n)
    best_n, best_log = 1, -np.inf
    for n in sorted(candidates):
        val = _log_snr_frames(terms, n)
        if val > best_log:
            best_n, best_log = n, val
    return best_n, best_log, n_max_vis


def optimize_arc_observation(motion: dict[str, Any], M, visible_duration_s: float,
                             mag: float = 18.0,
                             max_frames: int | None = None,
                             background_e_per_s_pixel: float | None = None) -> dict[str, Any]:
    """在可见时间段内优化单帧曝光时间，并生成 SNR 随积累时间的演化曲线。

    参数：
      motion            : compute_image_motion 返回字典（拟合的 ω、α，rad/arcsec 两套都有）；
      M                 : load_model() 返回的 model 模块；
      visible_duration_s: 固定惯性指向下的可见总时长（s），即 project_arc_fixed_pointing 的 t_exit_s；
      mag               : 目标 V 星等（默认 18；只缩放电子率 rate，不影响最优曝光/帧数/曲线形状）；
      max_frames        : 可选最大帧数上限（正整数；None 表示不额外限制，仅受可见时长约束）。
                          设置后 N ≤ max_frames；若该上限比无约束最优帧数更紧，会在
                          N ≤ min(可见窗口允许帧数, max_frames) 内重新联合优化曝光与帧数。
      background_e_per_s_pixel : 可选总背景电子率（黄道光/天空+暗电流，e-/s/px，单值）；
                          None 时使用 sensor_config 的固定背景+暗电流。
    返回字典（最常用键）：
      exposure_s      : 优化后的单帧曝光时间 t_exp（s）；
      frame_period_s  : 对应帧周期 Δ（s，含读出死区或受最高帧率约束）；
      frame_count     : 可见窗口内选定的总帧数 N（已受 max_frames 约束）；
      max_frames      : 本次采用的帧数上限（None 表示不限）；
      frame_limited   : True 表示最终选定帧数达到 max_frames 上限（最大帧数限制生效）；
      T_peak_s        : 解析最佳积累时间 T_peak=(360/κ)^(1/4)（s；用于图中虚线）；
      T_best_s        : 选定 N 对应的实际积累跨度 (N-1)Δ（s；受约束时可能小于 T_peak）；
      elapsed_s       : 总占用时间 (N-1)Δ + t_exp（s，末帧曝光结束）；
      best_snr        : 选定窗口的最佳 SNR（目标实际星等 mag 下）；
      snr_best_v18    : 同一曝光/帧数配置换算到 V=18 参考目标的 SNR；
      m_lim           : 多帧积累后的极限星等（SNR 阈值 7.68，论文式(27)/model.py:mag）；
      visibility_limited: True 表示无约束最优窗口超出可见时长约束（与最大帧数约束分开标记）；
      exposure_method : 'observation_model.peak_observation'（无约束可行时）或
                        'constrained_exposure_search'（受可见时长或最大帧数约束时重新搜索曝光）；
      n_max_visible   : 该曝光下仅由可见窗口允许的最大帧数（不考虑 max_frames）；
      kappa_per_s4, rho1, rounding_loss, rate_e_s, pixel_rad, mag, ... 模型量；
      curve_T_s, curve_snr : 连续积累时间 T∈[0, min(t_vis - t_exp, (N_cap-1)Δ)] 上的 SNR 演化曲线。

    实现要点：
      1) 先调用项目 observation_model.peak_observation 得到无约束最优曝光/帧数/T_peak/SNR；
      2) 若它同时满足可见时长与 max_frames 约束，则直接采用（与项目接口一致）；
      3) 否则在可见时长和 max_frames 约束内重新联合优化：枚举可行帧数 N
         （N ≤ min(N_vis, max_frames)），对每个 N 取满足占用时间 ≤ t_vis 的最大曝光，
         用论文式(26)评分选全局最优；避免非单峰搜索在平坦脊上随机跳动；
      4) 固定最终曝光参数，按论文式(14)/(26) 连续化 N=1+T/Δ 生成 SNR(T) 曲线。
    """
    t_vis = float(visible_duration_s)
    if not np.isfinite(t_vis) or t_vis <= 0:
        raise ValueError("可见时长必须为正。")
    if max_frames is not None:
        if isinstance(max_frames, bool):
            raise ValueError("max_frames 必须为正整数或 None。")
        try:
            mf = int(max_frames)
        except (TypeError, ValueError) as exc:
            raise ValueError("max_frames 必须为正整数或 None。") from exc
        if mf < 1 or float(max_frames) != float(mf):
            raise ValueError("max_frames 必须为正整数或 None。")
        max_frames = mf
    ctx = _observation_context(motion, mag=mag,
                               background_e_per_s_pixel=background_e_per_s_pixel)
    om = ctx["om"]

    # 1) 项目 observation_model 的无约束曝光—积累联合优化
    peak = om.peak_observation(ctx["angular_rad"], ctx["rate"], ctx["pixel_rad"],
                               background_e_per_s_pixel=ctx["background"])
    t0 = float(peak.exposure_s[0])
    n0 = int(peak.frame_count[0])
    period0 = float(peak.frame_period_s[0])
    t_peak0 = float(peak.t_peak_s[0])
    log_snr0 = float(peak.log_snr[0])
    terms0 = _exposure_terms(ctx, t0)
    elapsed0 = (n0 - 1) * period0 + t0
    vis_limited0 = (t0 > t_vis + 1e-12) or (elapsed0 > t_vis + 1e-9)
    cap_limited0 = (max_frames is not None) and (n0 > max_frames)

    if (not vis_limited0) and (not cap_limited0):
        # 无约束最优解同时满足可见窗口与最大帧数约束 → 直接采用
        constrained = False
        method = "observation_model.peak_observation"
        t_opt, n_sel, period, t_peak_analytic = t0, n0, period0, t_peak0
        terms = terms0
        log_snr = _log_snr_frames(terms, n_sel)
    else:
        # 受可见时长或 max_frames 约束 → 在约束内重新优化曝光与帧数
        constrained = True
        method = "constrained_exposure_search"
        lower = ctx["min_exposure_s"]
        upper = min(ctx["max_exposure_s"], t_vis)
        if ctx["measured_period"] is not None:
            upper = min(upper, ctx["measured_period"])
        if upper < lower:
            raise ValueError(f"可见时长 {t_vis:.3f}s 小于最短曝光 {lower:.3f}s，无法安排一帧。")

        readout = float(ctx["readout"])
        min_period = float(ctx["min_period"])
        measured_period = ctx["measured_period"]

        def exposure_cap_for_frames(n_frames: int) -> float:
            """给定帧数 N，返回满足占用时间 ≤ t_vis 的最大曝光时间。"""
            if measured_period is not None:
                t_cap = t_vis - (n_frames - 1) * float(measured_period)
            else:
                t_switch = min_period - readout
                t_lin = (t_vis - (n_frames - 1) * readout) / float(n_frames)
                if t_lin >= t_switch:
                    t_cap = t_lin
                else:
                    t_cap = t_vis - (n_frames - 1) * min_period
            return min(upper, float(t_cap))

        cadence_low = (float(measured_period) if measured_period is not None
                       else max(lower + readout, min_period))
        n_hi = max(1, int(np.floor((t_vis - lower) / cadence_low + 1e-9)) + 1)
        if max_frames is not None:
            n_hi = min(n_hi, int(max_frames))

        def evaluate_frames(n_frames: int):
            """给定 N 与边界最大曝光，返回 (lnSNR, terms)；不可行返回 (-inf, None)。"""
            t_cap = exposure_cap_for_frames(int(n_frames))
            if t_cap < lower - 1e-12:
                return -np.inf, None
            tr = _exposure_terms(ctx, float(t_cap))
            if (int(n_frames) - 1) * tr["cadence_s"] + t_cap > t_vis + 1e-7:
                return -np.inf, None
            return float(_log_snr_frames(tr, int(n_frames))), tr

        # 粗网格同时覆盖小 N（线性/几何加密）与大 N 尾部，再用局部整数细化找全局最优。
        coarse_n = sorted(set(
            int(round(x)) for x in np.concatenate([
                np.linspace(1.0, float(n_hi), min(n_hi, 81)),
                np.geomspace(1.0, float(n_hi), min(n_hi, 81)),
            ]) if 1 <= int(round(x)) <= n_hi
        ))
        coarse_best_n = max(coarse_n, key=lambda n: evaluate_frames(n)[0])
        refine_lo = max(1, int(coarse_best_n) - 64)
        refine_hi = min(int(n_hi), int(coarse_best_n) + 64)
        candidate_n = sorted(set(coarse_n) | set(range(refine_lo, refine_hi + 1)))
        best_n, best_log, best_terms = 1, -np.inf, None
        for n_cand in candidate_n:
            log_val, tr = evaluate_frames(int(n_cand))
            if tr is not None and log_val > best_log:
                best_n, best_log, best_terms = int(n_cand), log_val, tr
        if best_terms is None:
            raise ValueError(f"可见时长 {t_vis:.3f}s 内没有可行的曝光/帧数组合。")
        n_sel = int(best_n)
        t_opt = float(exposure_cap_for_frames(n_sel))
        terms = _exposure_terms(ctx, t_opt)
        log_snr = float(_log_snr_frames(terms, n_sel))
        period = float(terms["cadence_s"])
        kappa_now = float(terms["kappa_per_s4"])
        t_peak_analytic = float((360.0 / kappa_now) ** 0.25) if kappa_now > 0 else float("inf")
        n_sel = max(1, int(n_sel))

    kappa = float(terms["kappa_per_s4"])
    t_peak_s = float(t_peak_analytic) if np.isfinite(t_peak_analytic) else float("inf")
    T_best_s = float((n_sel - 1) * period)
    elapsed_s = float(T_best_s + t_opt)
    best_snr = float(np.exp(log_snr))
    # 多帧积累后的极限星等（同一曝光/帧数配置，SNR 阈值 7.68，公式见论文式(27)/model.py:mag）：
    # 先把实际星等 mag 下的 best_snr 换算为 V=18 参考目标的 SNR，再换算极限星等。
    flux_ratio = float(ctx["rate"] / ctx["rate_v18"])
    snr_v18 = float(best_snr / flux_ratio) if flux_ratio > 0 else float("nan")
    m_lim = float(limiting_magnitude(snr_v18, threshold=LIMITING_SNR_THRESHOLD,
                                     reference_mag=float(M.M)))

    # 仅由可见窗口允许的最大帧数（供输出/核对；不考虑 max_frames）
    n_max_visible = (int(np.floor((t_vis - t_opt) / period + 1e-9)) + 1
                     if t_vis >= t_opt else 0)
    frame_limited = bool(max_frames is not None and int(n_sel) >= int(max_frames))
    visibility_limited = bool(vis_limited0)

    # 2) 固定曝光后的 SNR 演化曲线：积累时间 T 从 0 到可见上限 / 最大帧数上限
    t_max_curve = max(0.0, t_vis - t_opt)
    if max_frames is not None:
        t_max_curve = min(t_max_curve, (int(max_frames) - 1) * period)
    if t_max_curve > 0:
        T_grid = np.linspace(0.0, t_max_curve, 1201)
    else:
        T_grid = np.array([0.0])
    n_cont = 1.0 + T_grid / period
    snr_curve = terms["rho1"] * np.sqrt(n_cont) * np.exp(
        -kappa * T_grid ** 4 / 2880.0 - terms["loss_round"] * (T_grid > 0))
    snr_curve[0] = terms["rho1"]

    return dict(
        exposure_s=float(t_opt), frame_period_s=float(period), frame_count=int(n_sel),
        max_frames=None if max_frames is None else int(max_frames),
        frame_limited=frame_limited,
        T_peak_s=t_peak_s, T_best_s=T_best_s, elapsed_s=elapsed_s,
        best_snr=best_snr, log_snr=float(log_snr),
        snr_best_v18=snr_v18, m_lim=m_lim,
        limiting_snr_threshold=float(LIMITING_SNR_THRESHOLD),
        visibility_limited=visibility_limited, exposure_method=method,
        n_max_visible=int(max(0, n_max_visible)), visible_limit_s=t_vis,
        kappa_per_s4=kappa, rho1=float(terms["rho1"]),
        background_e_per_s_pixel=float(ctx["background"]),
        rounding_loss=float(terms["loss_round"]),
        rate_e_s=float(ctx["rate"]), rate_v18_e_s=float(ctx["rate_v18"]),
        flux_ratio_vs_18=flux_ratio, mag=float(mag), pixel_rad=float(ctx["pixel_rad"]),
        min_exposure_s=float(ctx["min_exposure_s"]),
        max_exposure_s=float(ctx["max_exposure_s"]),
        readout_s=float(ctx["readout"]), max_frame_rate_fps=float(1.0 / ctx["min_period"]),
        unconstrained=dict(exposure_s=t0, frame_count=n0, frame_period_s=period0,
                           T_peak_s=t_peak0, best_snr=float(np.exp(log_snr0)),
                           elapsed_s=float(elapsed0)),
        curve_T_s=T_grid, curve_snr=snr_curve,
    )


# ---------------------------------------------------------------------------
# 分析结果可视化（像面投影 + 像面偏移时间曲线 + 优化后 SNR 演化曲线）
# ---------------------------------------------------------------------------
def plot_analysis_results(out_path: str | Path, M, fit: dict[str, Any],
                          motion: dict[str, Any], projection: dict[str, Any],
                          optimized: dict[str, Any],
                          at_time_abs_s: float | None = None,
                          window_s: float | None = None) -> Path:
    """绘制三项分析结果并保存图片。

    参数：
      out_path    : 输出图片路径（.png 等）；
      M / fit / motion : 与前面一致的模型和拟合结果；
      projection  : project_arc_fixed_pointing 返回字典（含完整弧段像面投影）；
      optimized   : optimize_arc_observation 返回字典（含 SNR 曲线）；
      at_time_abs_s : 分析中心时刻（原始时间轴，s）；给出时在图上标出局部拟合窗口；
      window_s    : 拟合窗口半宽（s）。
    面板：
      (a) 像面投影轨迹 θy-θx（arcsec）：可见段按时间着色，标出 t=0 与脱离视场点/视场边界；
      (b) 像面偏移 θx(t)、θy(t) 随时间（s，从 0 起直到目标脱离视场）；
      (c) 优化单帧曝光后的 SNR 演化曲线 vs 积累时间 T（s），红色虚线标出 T_peak。
    返回：保存的 Path。
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.patches import Rectangle

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)

    t = np.asarray(projection["time_s"], float)             # 相对弧段起点 0 的秒数
    q = np.asarray(projection["q_arcsec"], float)
    vis = np.asarray(projection["visible_mask"], bool)
    t_exit = float(projection["t_exit_s"])
    fov = float(projection["fov_arcsec"])
    T_grid = np.asarray(optimized["curve_T_s"], float)
    snr = np.asarray(optimized["curve_snr"], float)
    t_peak = float(optimized["T_peak_s"])
    t_best = float(optimized["T_best_s"])
    snr_best = float(optimized["best_snr"])
    t_exp = float(optimized["exposure_s"])

    fig = plt.figure(figsize=(15.2, 4.7))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.0, 1.05], wspace=0.30)

    # ---------------- (a) 像面投影轨迹 ----------------
    ax1 = fig.add_subplot(gs[0, 0])
    ax1.plot(q[:, 0], q[:, 1], "-", color="#C9C9D4", lw=0.8, zorder=1, label="Full arc")
    # 可见段按时间着色（LineCollection）
    qv = q[vis]
    tv = t[vis]
    if len(qv) >= 2:
        segs = np.stack([qv[:-1], qv[1:]], axis=1)
        lc = LineCollection(segs, cmap="viridis", linewidth=2.0, zorder=2)
        mid_t = 0.5 * (tv[:-1] + tv[1:])
        norm = plt.Normalize(vmin=float(tv[0]), vmax=float(max(tv[-1], tv[0] + 1e-9)))
        lc.set_array(mid_t)
        lc.set_norm(norm)
        ax1.add_collection(lc)
        cb = fig.colorbar(lc, ax=ax1, pad=0.015, fraction=0.046)
        cb.set_label("Time since arc start [s]", fontsize=8)
        cb.ax.tick_params(labelsize=7)
    ax1.scatter(qv[0, 0], qv[0, 1], marker="o", s=46, facecolor="#1B9E77",
                edgecolor="k", zorder=5, label=f"Start (t=0)")
    # 脱离视场点（若在数据内出视场）
    if projection["exit_reason"] == "fov_exit":
        qe = np.asarray(projection["q_exit_arcsec"], float)
        ax1.scatter(qe[0], qe[1], marker="X", s=58, facecolor="#D95F02",
                    edgecolor="k", zorder=5, label=f"FOV exit ({t_exit:.1f} s)")
    # 视场边界（半角 ±fov 的方形视场；仅当 FOV 与轨迹尺度可比时画出）
    lim = max(1.08 * float(np.max(np.abs(qv))), 1e-6)
    if fov <= 2.5 * lim:
        ax1.add_patch(Rectangle((-fov, -fov), 2 * fov, 2 * fov, fill=False,
                                ls="--", lw=0.9, color="#888888", zorder=0))
        ax1.set_xlim(-fov * 1.05, fov * 1.05)
        ax1.set_ylim(-fov * 1.05, fov * 1.05)
    else:
        ax1.set_xlim(-lim, lim)
        ax1.set_ylim(-lim, lim)
    ax1.set_aspect("equal", adjustable="box")
    ax1.set_xlabel(r"Image-plane $\theta_x$ [arcsec]")
    ax1.set_ylabel(r"Image-plane $\theta_y$ [arcsec]")
    ax1.set_title("(a) Arc projected on image plane", loc="left", fontweight="bold")
    ax1.grid(True, alpha=0.25)
    ax1.legend(loc="best", fontsize=7.2, frameon=True)
    ax1.text(0.02, 0.02, f"FOV half-angle = {projection['fov_deg']:.4f} deg",
             transform=ax1.transAxes, fontsize=7.4, color="#444444")

    # ---------------- (b) 像面偏移随时间 ----------------
    ax2 = fig.add_subplot(gs[0, 1])
    ax2.plot(t[vis], q[vis, 0], "-", color="#0D73D9", lw=1.5, label=r"$\theta_x(t)$")
    ax2.plot(t[vis], q[vis, 1], "-", color="#D91A1A", lw=1.5, label=r"$\theta_y(t)$")
    ax2.axvline(t_exit, color="#333333", ls="--", lw=1.0,
                label=("FOV exit" if projection["exit_reason"] == "fov_exit" else "Data end"))
    ax2.axhline(fov, color="#888888", ls=":", lw=0.8)
    ax2.axhline(-fov, color="#888888", ls=":", lw=0.8)
    if at_time_abs_s is not None:
        tc_rel = float(at_time_abs_s - float(projection["time_s_abs"][0]))
        if window_s is not None:
            ax2.axvspan(max(0.0, tc_rel - float(window_s)), min(t_exit, tc_rel + float(window_s)),
                        color="#D9D4F6", alpha=0.75, lw=0, label="Fit window")
        ax2.axvline(tc_rel, color="#333333", ls="-.", lw=1.0, label=f"Analysis time ({tc_rel:g} s)")
    ax2.set_xlim(0.0, t_exit)
    ax2.set_xlabel("Time since arc start [s]")
    ax2.set_ylabel("Image-plane offset [arcsec]")
    ax2.set_title("(b) Image-plane offsets until leaving FOV", loc="left", fontweight="bold")
    ax2.grid(True, alpha=0.25)
    ax2.legend(loc="best", fontsize=7.2, frameon=True)

    # ---------------- (c) 优化后的 SNR 演化曲线 ----------------
    ax3 = fig.add_subplot(gs[0, 2])
    t_curve_max = float(T_grid[-1]) if len(T_grid) else 0.0
    ax3.plot(T_grid, snr, "-", color="#3C26A8", lw=1.9, label="SNR at optimized exposure")
    if np.isfinite(t_peak):
        ax3.axvline(t_peak, color="#D62728", ls="--", lw=1.2,
                    label=f"$T_{{peak}}$ = {t_peak:.2f} s")
    ax3.scatter([t_best], [snr_best], marker="*", s=120, facecolor="#FCFA16",
                edgecolor="k", linewidths=0.7, zorder=5,
                label=f"Best: N={optimized['frame_count']}, SNR={snr_best:.2f}")
    if t_peak > t_curve_max:
        ax3.axvline(t_curve_max, color="#666666", ls=":", lw=1.0, label="Visible end")
    xmax = max(t_curve_max, t_peak if np.isfinite(t_peak) else t_curve_max)
    if xmax <= 0:
        xmax = 1.0
    ax3.set_xlim(0.0, xmax * 1.05)
    ax3.set_ylim(bottom=0.0)
    ax3.set_xlabel(r"Accumulation time $T$ [s] (from 0; limited by FOV exit)")
    ax3.set_ylabel(r"SNR $\rho$")
    ax3.set_title("(c) Optimized SNR evolution", loc="left", fontweight="bold")
    ax3.grid(True, alpha=0.25)
    ax3.legend(loc="best", fontsize=7.0, frameon=True)
    ax3.text(0.03, 0.96,
             f"$t_{{exp}}$={t_exp:.3f} s, $\\Delta$={optimized['frame_period_s']:.3f} s\n"
             f"visible span={optimized['visible_limit_s']:.1f} s",
             transform=ax3.transAxes, fontsize=7.4, va="top", color="#333333")

    fig.suptitle(
        f"Analysis results: fitted $\\omega$=({motion['omega_arcsec_s'][0]:.4f}, "
        f"{motion['omega_arcsec_s'][1]:.4f}) arcsec/s, "
        f"$\\alpha$=({motion['alpha_arcsec_s2'][0]:.3e}, {motion['alpha_arcsec_s2'][1]:.3e}) arcsec/s$^2$",
        fontsize=10.0, fontweight="bold")
    fig.subplots_adjust(top=0.86, bottom=0.15, left=0.05, right=0.985)
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return out_path


# ---------------------------------------------------------------------------
# 逐历元扫描（每个起点用其自己的初始惯性指向）与两张演化图
# ---------------------------------------------------------------------------
def _fast_projection_from_index(t: np.ndarray, u_los: np.ndarray, i: int, M,
                                fov_arcsec: float) -> tuple[float, str]:
    """从样本索引 i 出发，用 u_los[i] 作为固定初始指向快速求可见时长（扫描用）。

    返回 (t_exit_rel_s, exit_reason)：时间相对 t[i]；与 project_arc_fixed_pointing
    完全相同的判定（方形视场 max|q|≤FOV，分母>0），但分块计算避免一次性处理整段
    大数组，并按线性插值求首次越界时刻（最终选定历元仍用 project_arc_fixed_pointing
    的二分精度重算）。关键语法：分块时带 1 个重叠点（js=j-1）以便在块内取到越界前一点。
    """
    n = len(t)
    u0 = u_los[i]
    B2 = M.basis(u0[None, :])[0][:2, :]
    j = i
    chunk = 512
    while j < n:
        js = i if j == i else j - 1
        end = min(j + chunk, n)
        uu = u_los[js:end]
        den = uu @ u0
        num = uu @ B2.T
        q = np.full_like(num, np.nan)
        ok = den > 0
        q[ok] = num[ok] / den[ok, None] / ARCSEC_TO_RAD
        inside = ok & np.isfinite(q).all(axis=1) & (np.max(np.abs(q), axis=1) <= fov_arcsec)
        bad = np.flatnonzero(~inside)
        if len(bad):
            k = int(bad[0])
            if js + k == i:
                return 0.0, "fov_exit"
            f0 = float(np.max(np.abs(q[k - 1])) - fov_arcsec)
            f1 = float(np.max(np.abs(q[k])) - fov_arcsec)
            frac = -f0 / (f1 - f0) if f1 != f0 else 1.0
            frac = float(np.clip(frac, 0.0, 1.0))
            gj = js + k
            t_exit = float((t[gj - 1] - t[i]) + frac * (t[gj] - t[gj - 1]))
            return max(0.0, t_exit), "fov_exit"
        j = end
    return float(t[-1] - t[i]), "data_end"


def scan_epochs(time_s, target_pos, target_vel, observer_pos, observer_vel, M,
                fov_arcsec: float | None = None, fov_deg: float | None = None,
                window_s: float = 300.0, mag: float | None = None,
                sun_pos: np.ndarray | None = None,
                arhou: float = tb.ARHOU_DEFAULT, aspec: float = tb.ASPEC_DEFAULT,
                adiff: float = tb.ADIFF_DEFAULT,
                epoch_step_s: float = 60.0,
                position_degree: int = 2, skip_data_end: bool = True,
                max_frames: int | None = None) -> pd.DataFrame:
    """沿 CSV 逐个起点历元扫描：每个起点取自己的状态与初始惯性指向，计算可达最佳 SNR。

    参数：
      time_s / target_pos / target_vel / observer_pos / observer_vel : 原始 CSV 全弧段状态；
      M : load_model() 结果；
      fov_arcsec / fov_deg : 视场覆盖值（None 用 M.FOV）；
      window_s : 局部 ω/α 拟合窗口半宽（s，以每个起点为中心在 CSV 全弧段上取样本）；
      mag : 统一的固定 V 星等（覆盖用）；默认 None 表示按每个起点采样时刻的观测几何
            （观测者、目标、太阳位置）+ 卫星参数 arhou/aspec/adiff 计算该起点的实际视星等；
      sun_pos : (N,3) 太阳 J2000 位置 km（与 time_s 对齐）；当 mag 为 None 时必须给出；
      arhou/aspec/adiff : 卫星亮度参数（与 targetAppMag.m 同义，默认 π/4, 0.2, 0.8）；
      epoch_step_s : 起点扫描步长（s，默认 60=1 min）；起点按 t[0]+k·step 对齐到最近 CSV 采样点，
                     CSV 的细采样间隔（如 0.1 s）只用于 --window-s 内更准确地拟合 ω、α；
                     扫描范围限制为 t[0]+window_s ≤ epoch ≤ t[-1]-window_s（保证拟合窗口完整
                     落在 CSV 范围，最后一个扫描历元不超过 t[-1]-window_s）；
      position_degree : 位置拟合阶数（2 或 3）；
      skip_data_end : 默认 True——若 CSV 末尾起点剩余数据不足以等到目标出视场
                      （exit_reason='data_end'），该起点的可见窗口被人为截断、SNR 会骤降，
                      画图时剔除这些边界点；若全部起点都是 data_end（如短弧/大视场，
                      目标始终未出视场），则自动保留全部行；
      max_frames : 可选最大帧数上限（正整数；None 表示不限）；每个历元均满足
                   frame_count ≤ max_frames，若生效则在约束内重新优化曝光与帧数。
    返回 DataFrame，每个扫描起点一行，列：
      epoch_time_s（CSV 原始时间轴，s）, epoch_h（相对 CSV 首点，h）,
      t_exit_s（该起点固定指向下到出视场的可见时长，s）, exit_reason,
      omega_x/y_arcsec_s, alpha_x/y_arcsec_s2,
      exposure_s, frame_period_s, frame_count, T_peak_s, T_best_s, elapsed_s,
      best_snr（可见窗口内实际可达最佳 SNR）, visibility_limited, frame_limited,
      exposure_method, t_exp_unconstrained_s, T_peak_unconstrained_s,
      sun_phase_deg（该起点太阳相角）, range_km（该起点观测者-目标距离）,
      app_mag（该起点采用的实际视星等）, flux_ratio_vs_18,
      snr_best_v18（同一多帧配置下 V=18 参考目标 SNR）,
      m_lim（多帧积累后极限星等，SNR 阈值 7.68，论文式(27)/model.py:mag）。
    流程（每个起点 i）：
      1. 以 t[i] 为中心在 CSV 上取 |t-t[i]|≤window_s 的样本拟合 r0,v0,a0 → 像面 ω、α；
      2. 以 u_los[i]=r_rel(t[i])/|r_rel(t[i])| 作为该起点的固定惯性指向，快速扫描 i 之后
         的弧段得到 t_exit（该起点自己的可见时长）；
      3. 调用 optimize_arc_observation（可见时长内优化单帧曝光/帧数）得实际最佳 SNR、
         曝光、帧数、T_peak、T_best 等。
    说明：这是后续 fig2“各历元实际最佳 SNR vs 起始历元”的数据来源。
    """
    t, r_t, v_t, r_o, v_o = _validate_inputs(time_s, target_pos, target_vel, observer_pos, observer_vel)
    r_rel = r_t - r_o
    dist = np.linalg.norm(r_rel, axis=1)
    u_los = r_rel / dist[:, None]
    if mag is None:
        if sun_pos is None:
            raise ValueError("scan_epochs：mag 为 None 时必须提供 sun_pos 以按观测几何计算视星等。")
        sun_arr = np.asarray(sun_pos, float)
        if sun_arr.shape != (len(t), 3) or not np.isfinite(sun_arr).all():
            raise ValueError("sun_pos 形状应为 (N,3) 且数值有限。")
        bright_all = tb.brightness_series(r_o, r_t, sun_arr, arhou=arhou, aspec=aspec, adiff=adiff)
        app_mags = np.asarray(bright_all["apparent_mag"], float)
        phase_all = np.asarray(bright_all["phase_deg"], float)
        range_all = np.asarray(bright_all["range_km"], float)
    else:
        app_mags = np.full(len(t), float(mag))
        phase_all = np.full(len(t), np.nan)
        range_all = dist.copy()
    if fov_deg is not None:
        fov = float(fov_deg) * 3600.0
    elif fov_arcsec is not None:
        fov = float(fov_arcsec)
    else:
        fov = float(M.FOV)
    if epoch_step_s <= 0:
        raise ValueError("epoch_step_s 必须为正。")
    # 起点按时间等间隔 epoch_step_s 选取（默认每 60 s=1 min 一个），并对齐到最近 CSV 采样点；
    # 避免用“中位 dt×整数步”导致的时间漂移。
    epoch_times = np.arange(t[0], t[-1] + 1e-9, float(epoch_step_s))
    # 扫描范围限制：--window-s 的拟合窗口 [epoch-window_s, epoch+window_s] 必须完整落在
    # CSV 时间范围内，因此只保留满足 t[0]+window_s ≤ epoch ≤ t[-1]-window_s 的历元；
    # 最后一个可扫描历元即不超过 t[-1]-window_s 的最后一个步长点。
    if window_s is not None and float(window_s) > 0:
        wsec = float(window_s)
        t_tol = 1e-9 * max(1.0, abs(float(t[-1])))
        epoch_times = epoch_times[(epoch_times >= t[0] + wsec - t_tol)
                                  & (epoch_times <= t[-1] - wsec + t_tol)]
    right = np.clip(np.searchsorted(t, epoch_times, side="left"), 0, len(t) - 1)
    left = np.clip(right - 1, 0, len(t) - 1)
    nearest = np.where(np.abs(t[left] - epoch_times) <= np.abs(t[right] - epoch_times), left, right)
    indices = np.unique(nearest[nearest < len(t) - 1]).astype(int)   # 至少留 1 个后续采样点
    if len(indices) == 0:
        raise ValueError("按 --window-s 与 --epoch-step 限制后没有可扫描的起始历元；"
                         "请减小 --window-s 或 --epoch-step，或延长 CSV 弧段。")
    rows = []
    for i in indices:
        s0 = float(t[i])
        try:
            fit = fit_relative_motion(t, r_t, v_t, r_o, v_o, at_time_s=s0,
                                      window_s=window_s, position_degree=position_degree)
            motion = compute_image_motion(fit)
            t_exit, reason = _fast_projection_from_index(t, u_los, int(i), M, fov)
            if t_exit <= 0:
                continue
            mag_i = float(app_mags[i])
            if not np.isfinite(mag_i):
                continue
            opt = optimize_arc_observation(motion, M, t_exit, mag=mag_i,
                                           max_frames=max_frames)
            flux_ratio = float(10.0 ** (-0.4 * (mag_i - 18.0)))
            # 多帧积累后的极限星等：先把实际星等 mag_i 下的最佳 SNR 换算到 V=18 参考目标，
            # 再用论文式(27) m_lim = M + 2.5 log10(SNR/THRESH)，阈值取 7.68。
            snr_v18 = float(opt["best_snr"] / flux_ratio)
            m_lim = float(limiting_magnitude(snr_v18, threshold=LIMITING_SNR_THRESHOLD,
                                             reference_mag=float(M.M)))
            rows.append(dict(
                epoch_time_s=s0, epoch_h=(s0 - t[0]) / 3600.0,
                t_exit_s=float(t_exit), exit_reason=reason,
                omega_x_arcsec_s=float(motion["omega_arcsec_s"][0]),
                omega_y_arcsec_s=float(motion["omega_arcsec_s"][1]),
                alpha_x_arcsec_s2=float(motion["alpha_arcsec_s2"][0]),
                alpha_y_arcsec_s2=float(motion["alpha_arcsec_s2"][1]),
                exposure_s=opt["exposure_s"], frame_period_s=opt["frame_period_s"],
                frame_count=opt["frame_count"], T_peak_s=opt["T_peak_s"],
                T_best_s=opt["T_best_s"], elapsed_s=opt["elapsed_s"],
                best_snr=opt["best_snr"], visibility_limited=opt["visibility_limited"],
                frame_limited=bool(opt.get("frame_limited", False)),
                exposure_method=opt["exposure_method"],
                t_exp_unconstrained_s=opt["unconstrained"]["exposure_s"],
                T_peak_unconstrained_s=opt["unconstrained"]["T_peak_s"],
                sun_phase_deg=float(phase_all[i]), range_km=float(range_all[i]),
                app_mag=mag_i, flux_ratio_vs_18=flux_ratio,
                snr_best_v18=snr_v18, m_lim=m_lim,
            ))
        except ValueError:
            # 起点太靠近 CSV 末尾/采样不足/弧段过短时跳过
            continue
    df = pd.DataFrame(rows)
    if not df.empty and skip_data_end:
        fov_rows = df["exit_reason"] == "fov_exit"
        if fov_rows.any():
            # 剔除“数据先结束”的末尾边界点：这些点的可见时长由剩余 CSV 长度决定而非视场决定，
            # 会在图 2 最右端形成 SNR 骤降的竖直线段（如最后 1800/1200/600 s）。
            df = df.loc[fov_rows].reset_index(drop=True)
    return df


def plot_single_epoch_snr(out_path: str | Path, motion: dict[str, Any],
                          projection: dict[str, Any], optimized: dict[str, Any],
                          start_time_s: float | None = None) -> Path:
    """图 1：单个起点历元下，固定惯性指向、优化单帧曝光后的 SNR 随积累时间演化。

    横轴：积累时间 T（s，从 0 开始，到可见窗口允许的最大值 t_exit - t_exp）；
    纵轴：该曝光下按 CF-IPSA 闭式模型得到的 SNR；
    红色虚线：解析最佳积累时间 T_peak；星标：可见窗口内实际选定窗（N 帧）的最佳点；
    若 T_peak 超出可见窗口，额外用灰色点线标出可见窗口终点（FOV exit）。
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    T = np.asarray(optimized["curve_T_s"], float)
    snr = np.asarray(optimized["curve_snr"], float)
    t_peak = float(optimized["T_peak_s"])
    t_best = float(optimized["T_best_s"])
    snr_best = float(optimized["best_snr"])
    t_curve_max = float(T[-1]) if len(T) else 0.0
    fig, ax = plt.subplots(figsize=(8.2, 4.6))
    ax.plot(T, snr, "-", color="#3C26A8", lw=2.0, label="SNR at optimized exposure")
    if np.isfinite(t_peak):
        ax.axvline(t_peak, color="#D62728", ls="--", lw=1.4,
                   label=f"$T_{{peak}}$ = {t_peak:.2f} s ({t_peak / 60:.2f} min)")
    ax.scatter([t_best], [snr_best], marker="*", s=170, facecolor="#FCFA16",
               edgecolor="k", linewidths=0.8, zorder=5,
               label=f"Best in visible window: N={int(optimized['frame_count'])}, SNR={snr_best:.2f}")
    if t_peak > t_curve_max:
        ax.axvline(t_curve_max, color="#666666", ls=":", lw=1.1,
                   label=f"Visible end: {t_curve_max:.2f} s")
    xmax = max(t_curve_max, t_peak if np.isfinite(t_peak) else t_curve_max, 1.0)
    ax.set_xlim(0.0, xmax * 1.05)
    ax.set_ylim(bottom=0.0)
    ax.set_xlabel(r"Accumulation time $T$ [s] (from 0)")
    ax.set_ylabel(r"SNR $\rho$")
    ttl = "Single-epoch SNR evolution under fixed inertial pointing"
    if start_time_s is not None:
        ttl += f" (start epoch t = {start_time_s:g} s)"
    ax.set_title(ttl, loc="left", fontweight="bold")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=8.2, frameon=True)
    ax.text(0.03, 0.95,
            f"$t_{{exp}}$={optimized['exposure_s']:.3f} s, "
            f"$\\Delta$={optimized['frame_period_s']:.3f} s, "
            f"visible span={optimized['visible_limit_s']:.1f} s\n"
            f"$m_{{app}}$={optimized.get('mag', float('nan')):.2f} mag, "
            f"SNR$_{{best}}$={snr_best:.2f}\n"
            f"$\\omega$=({motion['omega_arcsec_s'][0]:.4f}, {motion['omega_arcsec_s'][1]:.4f}) arcsec/s\n"
            f"$\\alpha$=({motion['alpha_arcsec_s2'][0]:.3e}, {motion['alpha_arcsec_s2'][1]:.3e}) arcsec/s$^2$",
            transform=ax.transAxes, fontsize=8.0, va="top", color="#333333")
    fig.tight_layout()
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return out_path


def plot_best_snr_vs_epoch(out_path: str | Path, scan: pd.DataFrame) -> tuple[Path, dict[str, Any]]:
    """图 2：各起点历元采用各自惯性指向时的实际最佳 SNR 随历元变化。

    横轴：起点历元时间（从 CSV 首点算起的小时数，小时；等价的秒数见 epoch_scan.csv）；
    纵轴：该起点在可见窗口内优化单帧曝光/帧数后的实际最佳 SNR；
    圆点区分是否受可见时长限制（visibility_limited=False 表示无约束最优窗口可落在可见
    时间段内、达到解析 T_peak）；星标标出全弧段最佳 SNR 及其起始历元。
    返回：(保存的 Path, 最佳历元行字典)。
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if scan.empty:
        raise ValueError("逐历元扫描结果为空，无法绘制图 2。")
    x = scan["epoch_time_s"].to_numpy(float) / 3600.0
    y = scan["best_snr"].to_numpy(float)
    lim = scan["visibility_limited"].to_numpy(bool)
    fig, ax = plt.subplots(figsize=(8.6, 4.6))
    ax.plot(x, y, "-", color="#3C26A8", lw=1.5, zorder=2, label="Actual best achievable SNR")
    if lim.any():
        ax.scatter(x[lim], y[lim], s=12, facecolors="none", edgecolors="#D95F02",
                   linewidths=0.7, zorder=3, label="Limited by visible window")
    if (~lim).any():
        ax.scatter(x[~lim], y[~lim], s=18, color="#1B9E77", zorder=4, label="Reaches $T_{peak}$")
    idx = int(scan["best_snr"].idxmax())
    best = scan.loc[idx].to_dict()
    ax.scatter([best["epoch_time_s"] / 3600.0], [best["best_snr"]], marker="*", s=180,
               facecolor="#FCFA16", edgecolor="k", linewidths=0.8, zorder=6,
               label=(f"Best epoch: t={best['epoch_time_s']:.0f} s, "
                      f"SNR={best['best_snr']:.2f}"))
    mag_text = f", m_app = {best['app_mag']:.2f} mag" if "app_mag" in best and np.isfinite(best["app_mag"]) else ""
    ax.annotate(f"best epoch = {best['epoch_time_s']:.0f} s ({best['epoch_h']:.3f} h)\n"
                f"SNR = {best['best_snr']:.2f}{mag_text}\n"
                f"visible = {best['t_exit_s']:.0f} s, "
                f"{'limited' if best['visibility_limited'] else 'reaches T_peak'}",
                xy=(best["epoch_time_s"] / 3600.0, best["best_snr"]),
                xytext=(10, -42), textcoords="offset points", fontsize=7.8,
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#B9B8C8", lw=0.6),
                arrowprops=dict(arrowstyle="->", lw=0.8, color="#444444"))
    ax.set_xlabel("Observation start epoch (hours from CSV start)")
    ax.set_ylabel(r"Actual best SNR $\rho_{\mathrm{best}}$")
    ax.set_title("Best achievable SNR at each start epoch (each with its own fixed inertial pointing)",
                 loc="left", fontweight="bold")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="best", fontsize=7.8, frameon=True)
    fig.tight_layout()
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    return out_path, best


def plot_target_brightness_vs_epoch(out_path: str | Path, scan: pd.DataFrame,
                                    brightness_info: dict[str, Any] | None = None
                                    ) -> tuple[Path, dict[str, Any]]:
    """图 1：目标视星等随起始历元的演化。

    横轴：观测起始历元（相对 CSV 首点的小时数）；
    纵轴：由该历元观测者-目标-太阳几何与卫星参数计算的目标视星等 m_app（越小越亮，轴已反转，
          上方表示更亮）；曲线取逐历元扫描的各个起点（步长见 --epoch-step）。
    返回：(图片路径, 统计摘要字典)。
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if scan.empty or "app_mag" not in scan.columns:
        raise ValueError("逐历元扫描结果为空或缺少 app_mag 列，无法绘制目标亮度图。")
    x_all = scan["epoch_time_s"].to_numpy(float) / 3600.0
    y_all = scan["app_mag"].to_numpy(float)
    ok = np.isfinite(x_all) & np.isfinite(y_all)
    if not ok.any():
        raise ValueError("逐历元扫描结果中没有有效的 app_mag 数据。")
    x, y = x_all[ok], y_all[ok]
    t_all = scan["epoch_time_s"].to_numpy(float)[ok]
    i_min = int(np.argmin(y))   # 最亮（星等最小）
    i_max = int(np.argmax(y))   # 最暗（星等最大）

    fig, ax = plt.subplots(figsize=(8.6, 4.8))
    ax.plot(x, y, "-", color="#1F4E9C", lw=1.8, label=r"Target $m_{app}$")
    ax.scatter([x[i_min]], [y[i_min]], marker="*", s=170, facecolor="#FCFA16",
               edgecolor="k", linewidths=0.8, zorder=5,
               label=f"Brightest: m_app={y[i_min]:.3f} mag")
    ax.scatter([x[i_max]], [y[i_max]], marker="v", s=55, color="#D62728", zorder=5,
               label=f"Faintest: m_app={y[i_max]:.3f} mag")
    for idx, name, offset in ((i_min, "Brightest", (12, 22)), (i_max, "Faintest", (12, -28))):
        ax.annotate(f"{name}: t={x[idx]:.3f} h ({t_all[idx]:.0f} s)\nm_app={y[idx]:.3f} mag",
                    xy=(x[idx], y[idx]), xytext=offset, textcoords="offset points",
                    fontsize=7.8,
                    bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#B9B8C8", lw=0.6),
                    arrowprops=dict(arrowstyle="->", lw=0.8, color="#444444"))
    info = brightness_info or {}
    if "arhou" in info:
        source_map = {"csv_columns": "CSV sun_x/y/z", "sun_csv": "--sun-csv",
                      "analytic_approx": "analytic sun approx"}
        source = source_map.get(str(info.get("sun_source", "")), str(info.get("sun_source", "N/A")))
        ax.text(0.02, 0.04,
                f"Arhou={info.get('arhou', float('nan')):.4f}, "
                f"aspec={info.get('aspec', float('nan')):.3f}, "
                f"adiff={info.get('adiff', float('nan')):.3f}\n"
                f"Sun source: {source}",
                transform=ax.transAxes, fontsize=7.8, va="bottom", ha="left", color="#333333",
                bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CCCCCC", lw=0.6, alpha=0.9))
    # 天文学星等：数值越小越亮，反转纵轴使“更亮”朝上
    ax.invert_yaxis()
    ax.margins(y=0.18)
    ax.set_xlabel("Observation start epoch (hours from CSV start)")
    ax.set_ylabel(r"Apparent magnitude $m_{app}$ [mag]  (brighter $\uparrow$)")
    ax.set_title("Target apparent magnitude evolution with epoch",
                 loc="left", fontweight="bold")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=7.8, frameon=True)
    fig.tight_layout()
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    stats = dict(n_epochs=int(len(x)),
                 min_app_mag=float(y[i_min]), brightest_epoch_s=float(t_all[i_min]),
                 max_app_mag=float(y[i_max]), faintest_epoch_s=float(t_all[i_max]))
    return out_path, stats


def plot_limiting_mag_vs_epoch(out_path: str | Path, scan: pd.DataFrame,
                               threshold: float = LIMITING_SNR_THRESHOLD
                               ) -> tuple[Path, dict[str, Any]]:
    """图 2：多帧积累后的极限星等随起始历元的演化。

    每个历元起点独立优化曝光时间与帧数（受可见时长约束），用该配置下的最佳多帧积累 SNR
    按论文式(27) m_lim = M + 2.5 log10(SNR/THRESH) 计算极限星等；M=18，THRESH=7.68。
    横轴：观测起始历元（小时）；纵轴：极限星等 m_lim（越大表示可探测更暗的目标）。
    返回：(图片路径, 统计摘要字典)。
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if scan.empty or "m_lim" not in scan.columns:
        raise ValueError("逐历元扫描结果为空或缺少 m_lim 列，无法绘制极限星等图。")
    x_all = scan["epoch_time_s"].to_numpy(float) / 3600.0
    y_all = scan["m_lim"].to_numpy(float)
    ok = np.isfinite(x_all) & np.isfinite(y_all)
    if not ok.any():
        raise ValueError("逐历元扫描结果中没有有效的 m_lim 数据。")
    x, y = x_all[ok], y_all[ok]
    sub = scan.loc[ok].reset_index(drop=True)
    t_all = sub["epoch_time_s"].to_numpy(float)
    i_best = int(np.argmax(y))   # 极限星等最大 = 能探测最暗

    fig, ax = plt.subplots(figsize=(8.8, 4.9))
    ax.plot(x, y, "-", color="#B22222", lw=1.8,
            label=rf"Multi-frame limiting magnitude ($\mathrm{{SNR}}_{{th}}={threshold:.2f}$)")
    ax.scatter([x[i_best]], [y[i_best]], marker="*", s=170, facecolor="#FCFA16",
               edgecolor="k", linewidths=0.8, zorder=5,
               label=f"Deepest epoch: t={x[i_best]:.3f} h, m_lim={y[i_best]:.3f} mag")
    ax.text(0.98, 0.04,
            f"Best epoch: t={x[i_best]:.3f} h ({t_all[i_best]:.0f} s)\n"
            f"m_lim={y[i_best]:.3f} mag, m_app={sub['app_mag'].iloc[i_best]:.3f} mag, "
            f"N={int(sub['frame_count'].iloc[i_best])}, "
            f"t_exp={sub['exposure_s'].iloc[i_best]:.3f} s\n"
            + rf"$m_{{lim}}=18+2.5\log_{{10}}(\mathrm{{SNR}}_{{best}}/{threshold:.2f})$"
            + "\nExposure & frame count optimized within each visible window",
            transform=ax.transAxes, fontsize=7.8, va="bottom", ha="right", color="#333333",
            bbox=dict(boxstyle="round,pad=0.3", fc="white", ec="#CCCCCC", lw=0.6, alpha=0.9))
    ax.set_xlabel("Observation start epoch (hours from CSV start)")
    ax.set_ylabel(r"Limiting magnitude $m_{lim}$ [mag]  (deeper $\uparrow$)")
    ax.set_title(f"Multi-frame limiting magnitude evolution with epoch (SNR threshold = {threshold:.2f})",
                 loc="left", fontweight="bold")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper left", fontsize=7.8, frameon=True)
    ax.margins(x=0.03, y=0.08)
    fig.tight_layout()
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    best_row = sub.iloc[i_best].to_dict()
    stats = dict(threshold=float(threshold), n_epochs=int(len(x)),
                 min_m_lim=float(y.min()), max_m_lim=float(y.max()),
                 best_limiting_mag_epoch=best_row)
    return out_path, stats


def plot_brightness_and_limiting_mag_vs_epoch(
        out_path: str | Path, scan: pd.DataFrame,
        brightness_info: dict[str, Any] | None = None,
        threshold: float = LIMITING_SNR_THRESHOLD,
        sun_avoid_deg: float = 0.0,
        earth_avoid_deg: float = 0.0,
        moon_avoid_deg: float = 0.0,
        show_legend: bool = True,
        dark_theme: bool = False) -> tuple[Path, dict[str, Any]]:
    """把“目标视星等 m_app”与“多帧积累极限星等 m_lim”画在同一张图中（共用 mag 纵轴）。

    图中保留：
      * 蓝色连续曲线：目标视星等 m_app（无约束完整曲线）；
      * 红色连续曲线：多帧积累极限星等 m_lim（无约束完整曲线）；
      * 对启用的天体规避角（>0），在 m_lim 曲线上叠加不同颜色的虚线和半透明填充，
        标出该天体约束不满足的历元区间（不删除历元、不中断原曲线）；
      * 放大的坐标轴标签/刻度字号，以及包含规避区条目的图例。
    横轴：观测起始历元（相对 CSV 首点的小时数）。
    返回：(图片路径, 统计摘要字典)。摘要最优值仅从满足全部约束的有效历元中选取。
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "Microsoft YaHei UI", "SimHei", "DejaVu Sans"]
    plt.rcParams["font.weight"] = "bold"
    plt.rcParams["axes.labelweight"] = "bold"
    plt.rcParams["axes.titleweight"] = "bold"

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    if scan.empty or "app_mag" not in scan.columns or "m_lim" not in scan.columns:
        raise ValueError("逐历元扫描结果为空或缺少 app_mag/m_lim 列，无法绘制合并演化图。")
    x_time_all = scan["epoch_time_s"].to_numpy(float)
    x = x_time_all / 3600.0
    y_app = scan["app_mag"].to_numpy(float)
    y_lim = scan["m_lim"].to_numpy(float)
    ok = np.isfinite(x_time_all) & np.isfinite(y_app) & np.isfinite(y_lim)
    if not ok.any():
        raise ValueError("逐历元扫描结果中没有同时有效的 app_mag/m_lim 数据。")
    if "geometry_valid" in scan.columns:
        valid = ok & scan["geometry_valid"].fillna(True).astype(bool).to_numpy()
    else:
        valid = ok.copy()
    if not valid.any():
        raise ValueError("逐历元扫描结果中没有满足规避角约束的有效观测历元。")
    y_app_valid = np.where(valid, y_app, np.nan)
    y_lim_valid = np.where(valid, y_lim, np.nan)
    i_bright = int(np.nanargmin(y_app_valid))   # 有效历元中目标最亮（m_app 最小）
    i_deep = int(np.nanargmax(y_lim_valid))     # 有效历元中极限星等最大（能探测最暗）

    if dark_theme:
        fig_bg = "#0b1628"
        ax_bg = "#0d1b2e"
        text_color = "#e6f1ff"
        tick_color = "#cbd5e1"
        grid_color = "#1e3a5f"
        spine_color = "#3b5a7a"
        app_color = "#38bdf8"
        lim_color = "#f87171"
        legend_bg = "#0f2038"
        legend_edge = "#274766"
        overlay_colors = {"sun": "#fbbf24", "earth": "#34d399", "moon": "#a78bfa"}
        overlay_alpha = 0.20
    else:
        fig_bg = "#ffffff"
        ax_bg = "#ffffff"
        text_color = "#000000"
        tick_color = "#000000"
        grid_color = "#b0b0b0"
        spine_color = "#000000"
        app_color = "#1F4E9C"
        lim_color = "#B22222"
        legend_bg = "#ffffff"
        legend_edge = "#cccccc"
        overlay_colors = {"sun": "#F59E0B", "earth": "#10B981", "moon": "#8B5CF6"}
        overlay_alpha = 0.16

    fig, ax = plt.subplots(figsize=(9.0, 5.2))
    fig.patch.set_facecolor(fig_bg)
    ax.set_facecolor(ax_bg)
    # 无约束完整曲线：始终连续，不做 NaN 挖空
    ax.plot(x, y_app, "-", color=app_color, lw=2.2, zorder=2,
            label="目标视星等 m_app")
    ax.plot(x, y_lim, "-", color=lim_color, lw=2.2, zorder=2,
            label=f"极限星等 m_lim (SNR={threshold:.2f})")
    ax.set_xlabel("观测起始历元 (h)", fontsize=17, fontweight="bold", color=text_color)
    ax.set_ylabel("星等 [mag]", fontsize=17, fontweight="bold", color=text_color)
    ax.tick_params(axis="both", which="major", labelsize=14, colors=tick_color)
    for tick_label in ax.get_xticklabels() + ax.get_yticklabels():
        tick_label.set_fontweight("bold")
        tick_label.set_color(tick_color)
    for spine in ax.spines.values():
        spine.set_color(spine_color)
    ax.grid(True, color=grid_color, alpha=0.45 if dark_theme else 0.25)
    x_finite = x[np.isfinite(x)]
    if len(x_finite):
        xmin, xmax = float(x_finite.min()), float(x_finite.max())
        xspan = xmax - xmin
        if xspan > 0:
            ax.set_xlim(xmin - 0.03 * xspan, xmax + 0.03 * xspan)
    ax.margins(x=0.03, y=0.08)
    # 先确定纵轴范围并固定，供“虚线下方的颜色填充”一直填到图底
    y_lo, y_hi = ax.get_ylim()
    ax.set_ylim(y_lo, y_hi)
    y_bottom = float(y_lo)

    # 仅在 m_lim 曲线上叠加各天体规避区的虚线与半透明填充
    body_defs = [
        ("sun", "太阳", float(sun_avoid_deg), overlay_colors["sun"]),
        ("earth", "地球", float(earth_avoid_deg), overlay_colors["earth"]),
        ("moon", "月球", float(moon_avoid_deg), overlay_colors["moon"]),
    ]
    for key, label_en, avoid_deg, color in body_defs:
        if avoid_deg <= 0:
            continue
        if f"{key}_ok" in scan.columns:
            ok_mask = scan[f"{key}_ok"].fillna(True).astype(bool).to_numpy()
            violated = ok & (~ok_mask)
        elif "avoid_violation" in scan.columns:
            violated = ok & np.array([key in str(s or "").split(",") for s in scan["avoid_violation"].fillna("")])
        else:
            violated = np.zeros(len(scan), dtype=bool)
        if not violated.any():
            continue
        y_masked = np.where(violated, y_lim, np.nan)
        ax.fill_between(x, y_masked, y_bottom, where=violated, color=color,
                        alpha=overlay_alpha, linewidth=0, zorder=1)
        ax.plot(x, y_masked, linestyle="--", color=color, lw=2.0, zorder=4,
                label=f"{label_en}规避区 (≤{avoid_deg:g}°)")
    if show_legend:
        ax.legend(loc="upper left", frameon=True, framealpha=0.95,
                  facecolor=legend_bg, edgecolor=legend_edge, labelcolor=text_color,
                  prop={"weight": "bold", "size": 12})
    fig.tight_layout()
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    stats = dict(n_epochs=int(valid.sum()),
                 n_epochs_total=int(len(scan)),
                 n_epochs_excluded=int(len(scan) - int(valid.sum())),
                 min_app_mag=float(y_app_valid[i_bright]), brightest_epoch_s=float(x_time_all[i_bright]),
                 max_app_mag=float(np.nanmax(y_app_valid)),
                 faintest_epoch_s=float(x_time_all[int(np.nanargmax(y_app_valid))]),
                 min_m_lim=float(np.nanmin(y_lim_valid)), max_m_lim=float(y_lim_valid[i_deep]),
                 deepest_epoch_s=float(x_time_all[i_deep]),
                 best_limiting_mag_epoch=scan.iloc[i_deep].to_dict(),
                 threshold=float(threshold))
    return out_path, stats


def _plot_single_metric_vs_epoch(
        out_path: str | Path, scan: pd.DataFrame, column: str, ylabel: str,
        legend_label: str, color: str,
        legend_loc: str = "upper left") -> tuple[Path, dict[str, Any]]:
    """通用单曲线历元演化图（横轴同亮度/极限星等图，单纵轴）。

    参数：
      out_path    : 输出 PNG 路径；
      scan        : 逐历元扫描 DataFrame；
      column      : 读取的指标列名（如 exposure_s 或 frame_count）；
      ylabel      : 纵轴标签；
      legend_label: 图例标签；
      color       : 曲线颜色。
    返回：(图片路径, 统计摘要字典)。图中不放标题、信息框或逐点文字标注。
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    needed = ("epoch_time_s", column)
    if scan.empty or any(c not in scan.columns for c in needed):
        raise ValueError(f"逐历元扫描结果为空或缺少 {'/'.join(needed)} 列，"
                         f"无法绘制 {column} 演化图。")
    x_all = scan["epoch_time_s"].to_numpy(float)
    y_all = scan[column].to_numpy(float)
    ok = np.isfinite(x_all) & np.isfinite(y_all)
    if column == "frame_count":
        ok &= (y_all > 0)
    if not ok.any():
        raise ValueError(f"逐历元扫描结果中没有有效的 {column} 数据。")
    sub = scan.loc[ok].reset_index(drop=True)
    t_all = sub["epoch_time_s"].to_numpy(float)
    x = t_all / 3600.0
    y = sub[column].to_numpy(float)
    i_min = int(np.argmin(y))
    i_max = int(np.argmax(y))

    fig, ax = plt.subplots(figsize=(9.0, 5.2))
    ax.plot(x, y, "-", color=color, lw=2.0, zorder=2, label=legend_label)
    ax.set_xlabel("Observation start epoch (hours)", fontsize=17)
    ax.set_ylabel(ylabel, fontsize=17)
    ax.tick_params(axis="both", which="major", labelsize=14)
    ax.grid(True, alpha=0.25)
    ax.margins(x=0.03, y=0.08)
    ax.legend(loc=legend_loc, fontsize=14, frameon=True, framealpha=0.95)
    fig.tight_layout()
    fig.savefig(out_path, dpi=220, bbox_inches="tight")
    plt.close(fig)
    stats = dict(n_epochs=int(len(x)), column=column,
                 min_value=float(y[i_min]), min_epoch_s=float(t_all[i_min]),
                 max_value=float(y[i_max]), max_epoch_s=float(t_all[i_max]))
    if column == "frame_count":
        stats["min_value"] = int(round(stats["min_value"]))
        stats["max_value"] = int(round(stats["max_value"]))
    return out_path, stats


def plot_exposure_vs_epoch(
        out_path: str | Path, scan: pd.DataFrame) -> tuple[Path, dict[str, Any]]:
    """画每个观测起始历元的最优单帧曝光时间（单纵轴、一条蓝色曲线）。"""
    return _plot_single_metric_vs_epoch(
        out_path, scan, "exposure_s", "Exposure time [s]", "Exposure time", "#1F4E9C")


def plot_frame_count_vs_epoch(
        out_path: str | Path, scan: pd.DataFrame) -> tuple[Path, dict[str, Any]]:
    """画每个观测起始历元对应的帧数（单纵轴、一条红色曲线）。"""
    return _plot_single_metric_vs_epoch(
        out_path, scan, "frame_count", "Frame count", "Frame count", "#B22222")


def plot_angular_velocity_vs_epoch(
        out_path: str | Path, scan: pd.DataFrame) -> tuple[Path, dict[str, Any]]:
    """画像面角速度模长 |ω| 随观测起始历元的变化（arcsec/s，单纵轴、一条蓝色曲线）。"""
    needed = ("omega_x_arcsec_s", "omega_y_arcsec_s")
    if scan.empty or any(c not in scan.columns for c in needed):
        raise ValueError("逐历元扫描结果缺少 omega_x_arcsec_s/omega_y_arcsec_s 列，"
                         "无法绘制角速度演化图。")
    sub = scan.copy()
    sub["_omega_arcsec_s"] = np.hypot(sub["omega_x_arcsec_s"].to_numpy(float),
                                      sub["omega_y_arcsec_s"].to_numpy(float))
    out_path, stats = _plot_single_metric_vs_epoch(
        out_path, sub, "_omega_arcsec_s", "Angular velocity [arcsec/s]",
        r"Angular velocity $|\omega|$", "#1F4E9C", legend_loc="best")
    stats["column"] = "omega_arcsec_s"
    return out_path, stats


def plot_angular_acceleration_vs_epoch(
        out_path: str | Path, scan: pd.DataFrame) -> tuple[Path, dict[str, Any]]:
    """画像面角加速度模长 |α| 随观测起始历元的变化（arcsec/s²，单纵轴、一条红色曲线）。"""
    needed = ("alpha_x_arcsec_s2", "alpha_y_arcsec_s2")
    if scan.empty or any(c not in scan.columns for c in needed):
        raise ValueError("逐历元扫描结果缺少 alpha_x_arcsec_s2/alpha_y_arcsec_s2 列，"
                         "无法绘制角加速度演化图。")
    sub = scan.copy()
    sub["_alpha_arcsec_s2"] = np.hypot(sub["alpha_x_arcsec_s2"].to_numpy(float),
                                       sub["alpha_y_arcsec_s2"].to_numpy(float))
    out_path, stats = _plot_single_metric_vs_epoch(
        out_path, sub, "_alpha_arcsec_s2", r"Angular acceleration [arcsec/s$^2$]",
        r"Angular acceleration $|\alpha|$", "#B22222", legend_loc="best")
    stats["column"] = "alpha_arcsec_s2"
    return out_path, stats


# ---------------------------------------------------------------------------
# CF-IPSA 闭式模型预测
# ---------------------------------------------------------------------------
def predict_cfipsa(motion: dict[str, Any], M, budgets=(600.0, 1800.0, 3600.0),
                   cap_s: float = 3600.0, mag: float = 18.0,
                   max_frames: int | None = None) -> dict[str, Any]:
    """用 application/model.py 的闭式模型计算 T_peak、T_Li、预算选窗与极限星等。

    参数：
      motion  : compute_image_motion 的返回字典；
      M       : load_model() 返回的 model 模块；
      budgets : 允许占用时间预算列表（秒）；
      cap_s   : 该相位连续可见时间上限（秒），无遮挡/视场数据时默认 3600（与项目 ±1800s 窗口一致）；
      mag     : 目标 V 视星等（默认 18）；模型 M.score 基于 V=18 电子率，实际 SNR 按
                10^(-0.4*(mag-18)) 缩放；极限星等由几何/传感器/阈值决定，不随目标星等变化；
      max_frames : 可选最大帧数上限（正整数；None 不限）；各策略帧数均限制在 ≤ max_frames。
    返回字典：
      params: {kappa_per_s4, single_frame_snr, rounding_loss}
      T_peak_s, T_Li_s, T_static_s（静态PSF近似时长 s）
      trail_fwhm: |w|·E/FWHM（拖尾长度/静态FWHM）
      coupling: 1-(T_static/T_peak)^4（拖尾-曲率耦合强度，0=无拖尾影响，1=拖尾主导）
      budgets: 列表，每项含预算、帧数与预测指标。
    说明：w（arcsec/s）、a（arcsec/s²）与 model.params 的单位约定一致；
      model.total 占用时间 elapsed = N·DT - DEAD（最后一帧无后续读出死区）。
    """
    if max_frames is not None:
        if isinstance(max_frames, bool):
            raise ValueError("max_frames 必须为正整数或 None。")
        try:
            mf = int(max_frames)
        except (TypeError, ValueError) as exc:
            raise ValueError("max_frames 必须为正整数或 None。") from exc
        if mf < 1 or float(max_frames) != float(mf):
            raise ValueError("max_frames 必须为正整数或 None。")
        max_frames = mf
    w = np.asarray(motion["omega_arcsec_s"], float).reshape(1, 2)
    a = np.asarray(motion["alpha_arcsec_s2"], float).reshape(1, 2)
    par = M.params(w, a)
    flux_ratio = float(10.0 ** (-0.4 * (float(mag) - 18.0)))   # 相对 V=18 等目标的流量/电子率比
    kappa = float(par[0][0])
    finite_peak = np.isfinite(kappa) and kappa > 0
    if finite_peak:
        T_peak, T_Li = M.times(w, a)
        T_peak_s, T_Li_s = float(T_peak[0]), float(T_Li[0])
        # 静态 PSF（把 w 置零）对应的式(22) 时长：与 model.counts 的 static 消融一致
        T_static = float((360.0 * M.V / np.dot(a[0], a[0])) ** 0.25)
        coupling = float(1.0 - (T_static / T_peak_s) ** 4)
    else:
        # α=0（纯匀速直线像面运动）：闭式模型无有限峰值，最优窗口一直增长到可用上限
        T_peak_s = float("inf")
        T_Li_s = float("inf") if np.linalg.norm(a[0]) == 0 else float(M.times(w, a)[1][0])
        T_static = float("inf")
        coupling = 0.0
    trail_fwhm = float(np.linalg.norm(w[0]) * M.E / M.FWHM)

    def _select(limit_value: float, apply_cap: bool = True):
        """在给定可用时间（s）下返回三种策略的帧数；α=0 时 CF-IPSA 取最大可行帧数。"""
        limit_arr = np.array([limit_value])
        if finite_peak:
            strategies = M.counts(w, a, limit_arr, ablation=True)
            vals = [int(strategies["CF-IPSA"][0]), int(strategies["Li"][0]),
                    int(strategies["CF-IPSA (static PSF)"][0])]
        else:
            cap_n = max(1, int(np.floor((limit_value + M.DEAD) / M.DT)))
            vals = [cap_n, cap_n, cap_n]
        if apply_cap and max_frames is not None:
            vals = [min(v, int(max_frames)) for v in vals]
        return tuple(vals)

    # 无约束（极大预算，取 1e9 s ≈ 31.7 年，避免 int32 溢出）下的 CF-IPSA 帧数，
    # 用于区分“到达峰值”与“受预算/最大帧数限制”
    free_limit = max(1e9, 1000.0 * max(float(cap_s), *map(float, budgets)))
    n_free = _select(free_limit, apply_cap=False)[0] if finite_peak else None

    rows = []
    for W in budgets:
        limit = min(float(cap_s), float(W))
        if limit < M.E:
            rows.append(dict(budget_s=float(W), cap_s=float(cap_s), limit_s=limit,
                             feasible=False, n_cf=None, elapsed_s=None, snr=None, m_lim=None,
                             n_li=None, n_static=None, frame_limited=False,
                             mode="infeasible:<E"))
            continue
        n_cf_uncapped, _, _ = _select(limit, apply_cap=False)
        n_cf, n_li, n_static = _select(limit)
        frame_limited = bool(max_frames is not None and n_cf == max_frames
                             and n_cf < n_cf_uncapped)
        snr_v18 = float(M.score(par, n_cf)[0])          # V=18 参考目标 SNR（model.py 口径）
        snr = snr_v18 * flux_ratio                      # 目标在该视星等下的实际 SNR
        # 极限星等（与目标星等无关，由几何/阈值决定）；按用户要求 SNR 阈值取 7.68
        m_lim = float(limiting_magnitude(snr_v18, threshold=LIMITING_SNR_THRESHOLD,
                                         reference_mag=float(M.M)))
        elapsed = float(n_cf * M.DT - M.DEAD)
        # 选窗模式：可见上限 < 预算 → visible_cap；最大帧数限制 → max_frames；
        # 到达无约束峰值 → peak；否则 budget
        if limit < float(W) - 1e-12:
            mode = "visible_cap"
        elif frame_limited:
            mode = "max_frames"
        elif (not finite_peak) or (n_cf == n_free):
            mode = "peak" if finite_peak else "no_curvature"
        else:
            mode = "budget"
        rows.append(dict(budget_s=float(W), cap_s=float(cap_s), limit_s=limit,
                         feasible=True, n_cf=n_cf, elapsed_s=elapsed, snr=snr,
                         m_lim=m_lim, n_li=n_li, n_static=n_static,
                         frame_limited=frame_limited, mode=mode))
    return dict(
        params=dict(kappa_per_s4=kappa,
                    single_frame_snr=float(par[1][0]) * flux_ratio,
                    single_frame_snr_v18=float(par[1][0]),
                    rounding_loss=float(par[2][0])),
        mag=float(mag), flux_ratio_vs_18=flux_ratio,
        limiting_snr_threshold=float(LIMITING_SNR_THRESHOLD),
        max_frames=None if max_frames is None else int(max_frames),
        T_peak_s=T_peak_s, T_Li_s=T_Li_s, T_static_s=T_static,
        trail_fwhm=trail_fwhm, coupling=coupling,
        budgets=rows,
    )


# ---------------------------------------------------------------------------
# 高层 API：一步完成拟合 + 像面运动 + CF-IPSA 预测
# ---------------------------------------------------------------------------
def analyze_states(time_s, target_pos, target_vel, observer_pos, observer_vel,
                   at_time_s: float | None = None, window_s: float | None = None,
                   position_degree: int = 2, budgets=(600.0, 1800.0, 3600.0),
                   cap_s: float = 3600.0, mag: float | None = None,
                   sun_pos: np.ndarray | None = None,
                   arhou: float = tb.ARHOU_DEFAULT, aspec: float = tb.ASPEC_DEFAULT,
                   adiff: float = tb.ADIFF_DEFAULT,
                   fov_arcsec: float | None = None, fov_deg: float | None = None,
                   max_frames: int | None = None) -> dict[str, Any]:
    """给定多时刻 J2000 位置/速度序列，一步返回拟合、像面投影与优化观测结果。

    参数：
      time_s : (N,) CSV 原始时间（s），严格递增；
      target_pos, observer_pos : (N,3) km（同一 J2000 参考系/原点）；
      target_vel, observer_vel : (N,3) km/s；
      at_time_s : 观测弧段起始时刻（CSV 原始时间轴，s）；该时刻状态作为新的 t=0 与
                  固定惯性指向，只投影该时刻之后的弧段；None 表示 CSV 第一个时刻；
      window_s  : 局部 ω/α 拟合窗口半宽（s，以 at_time_s 为中心在 CSV 全弧段上取样本）；
                  None 用全部样本；
      position_degree : 位置拟合阶数 2 或 3；
      budgets, cap_s   : 仅用于固定 10 s 曝光参考模型 predict_cfipsa（兼容保留）；
      mag : 可选手动固定 V 星等；默认 None 表示用 sun_pos 按每个采样几何计算视星等；
            这里单次分析采用起始时刻 at_time_s 处的实际视星等作为该次观测的亮度；
      sun_pos : (N,3) 太阳 J2000 位置 km（与 time_s 对齐）；当 mag 为 None 时必须给出；
      arhou/aspec/adiff : 卫星亮度参数（与 targetAppMag.m 同义，默认 π/4, 0.2, 0.8）；
      fov_arcsec / fov_deg : 方形视场半角覆盖值（None 用 model.py 的 FOV）；
      max_frames : 可选最大帧数上限（正整数；None 表示仅受可见窗口约束）。
    返回字典：
      start_time_s : 观测起始时刻（CSV 原始时间轴）；
      arc          : slice_arc_from_start 后的弧段（时间已重设为 0 起）；
      fit          : 在 at_time_s 处的局部相对运动拟合结果；
      motion       : 像面 ω、α 等；
      projection   : 从起始时刻起的固定惯性指向像面投影与可见窗口（时间轴从 0 开始）；
      optimized    : 可见窗口内优化单帧曝光 + SNR 演化曲线结果；
      cfipsa       : 固定 10 s 曝光的 CF-IPSA 预算选窗参考（向后兼容）；
      mag_used     : 该次观测采用的视星等；
      brightness   : 若按 sun_pos 计算，包含起始时刻与整段弧段的相角/视星等摘要。
    """
    M = load_model()
    t_in = np.asarray(time_s, float).reshape(-1)
    start_abs = float(t_in[0]) if at_time_s is None else float(at_time_s)
    fit = fit_relative_motion(time_s, target_pos, target_vel, observer_pos, observer_vel,
                              at_time_s=start_abs, window_s=window_s,
                              position_degree=position_degree)
    motion = compute_image_motion(fit)
    arc = slice_arc_from_start(time_s, target_pos, target_vel, observer_pos, observer_vel,
                               start_time_s=start_abs)
    projection = project_arc_fixed_pointing(arc["time_s"], arc["target_pos"], arc["observer_pos"],
                                            M, fov_arcsec=fov_arcsec, fov_deg=fov_deg)
    brightness_info = None
    if mag is None:
        if sun_pos is None:
            raise ValueError("analyze_states：mag 为 None 时必须提供 sun_pos（太阳 J2000 位置 km）。")
        sun_arr = np.asarray(sun_pos, float)
        if sun_arr.shape != (len(t_in), 3) or not np.isfinite(sun_arr).all():
            raise ValueError("sun_pos 形状应为 (N,3) 且数值有限。")
        r_o = np.asarray(observer_pos, float)
        r_t = np.asarray(target_pos, float)
        bright = tb.brightness_series(r_o, r_t, sun_arr, arhou=arhou, aspec=aspec, adiff=adiff)
        mag_series = np.asarray(bright["apparent_mag"], float)
        mag_used = float(np.interp(start_abs, t_in, mag_series))
        if not np.isfinite(mag_used):
            raise ValueError("起始时刻的视星等无效（NaN），请检查太阳/目标/观测者位置。")
        brightness_info = dict(sun_phase_deg_at_start=float(np.interp(start_abs, t_in, bright["phase_deg"])),
                               app_mag_at_start=mag_used,
                               app_mag_min=float(np.nanmin(mag_series)),
                               app_mag_max=float(np.nanmax(mag_series)),
                               arhou=float(arhou), aspec=float(aspec), adiff=float(adiff))
    else:
        mag_used = float(mag)
    optimized = optimize_arc_observation(motion, M, projection["t_exit_s"], mag=mag_used,
                                        max_frames=max_frames)
    pred = predict_cfipsa(motion, M, budgets=budgets, cap_s=cap_s, mag=mag_used,
                          max_frames=max_frames)
    return dict(start_time_s=start_abs, arc=arc, fit=fit, motion=motion, cfipsa=pred,
                projection=projection, optimized=optimized, mag_used=mag_used,
                brightness=brightness_info)


def _jsonable(obj: Any) -> Any:
    """递归把 numpy 数组/标量转换为 JSON 可序列化对象。"""
    if isinstance(obj, dict):
        return {str(k): _jsonable(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    if isinstance(obj, (np.floating, np.integer)):
        return obj.item()
    return obj


# ---------------------------------------------------------------------------
# 示例数据生成（--demo）
# ---------------------------------------------------------------------------
def make_demo_csv(path: str | Path, n_points: int = 73, half_span_s: float = 1800.0) -> Path:
    """生成一份合成多时刻 J2000 位置/速度 CSV 用于自检（地心 km、km/s）。

    采用简单的解析地心圆轨道模型（目标半径 3.5e5 km、观测者半径 3.0e4 km，
    不同角速度与初始相位），时间从 0 到 2·half_span_s（默认 1 h、步长 100 s），
    并附带示例太阳 J2000 位置列 sun_x/y/z，便于验证拟合、亮度与预测流程。
    """
    path = Path(path)
    t = np.linspace(0.0, 2.0 * half_span_s, n_points)

    def circular(radius_km, omega_rad_s, phase0, inc=0.0):
        # 解析圆轨道位置与速度（同一平面、可带倾角）
        c, s = np.cos(omega_rad_s * t + phase0), np.sin(omega_rad_s * t + phase0)
        pos = np.column_stack([radius_km * c, radius_km * s * np.cos(inc), radius_km * s * np.sin(inc)])
        vel = np.column_stack([-radius_km * omega_rad_s * s,
                               radius_km * omega_rad_s * c * np.cos(inc),
                               radius_km * omega_rad_s * c * np.sin(inc)])
        return pos, vel

    # 地月尺度：目标约 35 万 km，角速度约 8e-7 rad/s；观测者约 3 万 km，角速度约 3e-5 rad/s
    r_t, v_t = circular(3.5e5, 8.0e-7, 0.4, inc=0.2)
    r_o, v_o = circular(3.0e4, 3.0e-5, 1.1, inc=0.1)
    frame = pd.DataFrame({"time_s": t})
    for i, c in enumerate(("x", "y", "z")):
        frame[f"target_{c}"] = r_t[:, i]
    for i, c in enumerate(("x", "y", "z")):
        frame[f"target_v{c}"] = v_t[:, i]
    for i, c in enumerate(("x", "y", "z")):
        frame[f"observer_{c}"] = r_o[:, i]
    for i, c in enumerate(("x", "y", "z")):
        frame[f"observer_v{c}"] = v_o[:, i]
    # 合成太阳位置（地心 J2000，km，取示例历元 2029-05-14 00:00 UTC）以便演示亮度计算
    sun_demo = tb.solar_position_j2000_approx(t, 2462270.5)
    for i, c in enumerate(("x", "y", "z")):
        frame[f"sun_{c}"] = sun_demo[:, i]
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, index=False, float_format="%.10f")
    return path


# ---------------------------------------------------------------------------
# 控制台报告
# ---------------------------------------------------------------------------
def print_report(result: dict[str, Any], M, source: str = "") -> None:
    """把拟合、固定惯性指向像面投影与优化观测结果以中文摘要/表格打印到控制台。"""
    fit, motion = result["fit"], result["motion"]
    proj, opt = result["projection"], result["optimized"]
    print("=" * 96)
    print("多时刻 J2000 位置/速度 → 固定惯性指向像面投影 → 单帧曝光优化与 SNR 演化分析")
    if source:
        print(f"输入文件: {source}")
    print("-" * 96)
    print(f"传感器/模型常量: PSF FWHM 输入={M.sensor['optics']['psf_fwhm_major_arcsec']:.3f}″，"
          f"静态有效 FWHM={M.FWHM:.4f}″≈{M.FWHM / M.P:.3f} px，像元={M.P:.4f}″/px，"
          f"V={M.V:.3f} arcsec²，RATE(V=18)={M.RATE:.4f} e-/s，VAR={M.VAR:.3f} e-²，阈值={M.THRESH:.4f}")

    print("\n[1] 局部相对运动拟合")
    print(f"  分析时刻 t_c={fit['t_c']:.3f} s，使用 {fit['n_used']} 个样本，"
          f"拟合时间跨度={fit['t_span_s']:.3f} s，位置拟合阶数={fit['position_fit_degree']}，速度拟合阶数=1")
    print(f"  相对位置 r0 (km)      = {np.array2string(np.asarray(fit['r_rel0_km']), precision=3, suppress_small=False)}")
    print(f"  相对速度 v0 (km/s)    = {np.array2string(np.asarray(fit['v_rel0_km_s']), precision=6)}")
    print(f"  相对加速度 a0 (km/s²) = {np.array2string(np.asarray(fit['a_rel_km_s2']), precision=9)}  ← 速度线性拟合")
    print(f"  位置拟合二阶导 a_pos  = {np.array2string(np.asarray(fit['a_rel_from_pos_km_s2']), precision=9)}  （交叉检查）")
    print(f"  拟合残差 RMS：位置 {fit['r_fit_rms_km']:.6g} km，速度 {fit['v_fit_rms_km_s']:.6g} km/s")
    a_vel = np.asarray(fit["a_rel_km_s2"], float)
    a_pos = np.asarray(fit["a_rel_from_pos_km_s2"], float)
    na = np.linalg.norm(a_vel)
    if np.isfinite(a_pos).all() and na > 0:
        rel_diff = float(np.linalg.norm(a_pos - a_vel) / na)
        print(f"  两套加速度相对差异 = {100 * rel_diff:.2f}% "
              f"({'一致' if rel_diff < 0.1 else '偏大，建议检查拟合窗口/阶数或数据精度'})")
    print(f"  像面运动: d={motion['distance_km']:.3f} km，|ω|={np.linalg.norm(motion['omega_arcsec_s']):.6f} arcsec/s，"
          f"|α|={np.linalg.norm(motion['alpha_arcsec_s2']):.6e} arcsec/s²")

    print("\n[2] 固定惯性指向的像面投影与可见窗口")
    if "start_time_s" in result:
        print(f"  观测弧段起始时刻（CSV 原始时间轴）={result['start_time_s']:.3f} s（已设为新的 t=0）")
    print(f"  初始指向 u0（观测者→目标单位向量）= {np.array2string(np.asarray(proj['u0']), precision=6)}")
    print(f"  半视场 FOV = {proj['fov_deg']:.4f}° = {proj['fov_arcsec']:.2f}″（方形视场，±x/±y）")
    exit_text = ("目标脱离视场" if proj["exit_reason"] == "fov_exit"
                 else "数据结束时目标仍在视场内（未覆盖完整可见弧段，可延长观测弧段）")
    print(f"  可见窗口: [0, {proj['t_exit_s']:.3f}] s = [0, {proj['t_exit_s'] / 60:.2f}] min，"
          f"结束原因={exit_text}；可见样本数 {proj['visible_samples']}/{len(proj['time_s'])}")
    print(f"  可见段像面最大偏移={proj['q_max_abs_arcsec']:.3f}″；观测者-目标距离范围="
          f"[{proj['min_range_km']:.1f}, {proj['max_range_km']:.1f}] km")

    print("\n[3] 可见时间段内优化单帧曝光与最佳窗口结果")
    if opt.get("frame_limited") and opt.get("visibility_limited"):
        t_best_text = (f"{opt['T_best_s']:.3f}（受最大帧数与可见时长限制；"
                       f"T_peak={opt['T_peak_s']:.3f}）")
    elif opt.get("frame_limited"):
        t_best_text = f"{opt['T_best_s']:.3f}（受最大帧数限制；T_peak={opt['T_peak_s']:.3f}）"
    elif opt["visibility_limited"]:
        t_best_text = f"{opt['T_best_s']:.3f}（受可见时长限制；T_peak={opt['T_peak_s']:.3f}）"
    else:
        t_best_text = f"{opt['T_peak_s']:.3f}（{opt['T_peak_s'] / 60:.2f} min）"
    table_rows = [
        ["拟合角速度 ω = (ωx, ωy)",
         f"({motion['omega_arcsec_s'][0]:.6f}, {motion['omega_arcsec_s'][1]:.6f})", "arcsec/s"],
        ["拟合角加速度 α = (αx, αy)",
         f"({motion['alpha_arcsec_s2'][0]:.6e}, {motion['alpha_arcsec_s2'][1]:.6e})", "arcsec/s²"],
        ["目标视星等 m_app(起始时刻)", f"{opt['mag']:.3f}", "mag (V)"],
        ["单帧曝光时间 t_exp", f"{opt['exposure_s']:.4f}", "s"],
        ["总帧数 N", f"{int(opt['frame_count'])}", "帧"],
        ["最佳积累时间 T_peak", t_best_text, "s"],
        ["最佳SNR ρ_best", f"{opt['best_snr']:.4f}", "—"],
    ]
    if "m_lim" in opt:
        table_rows.append(
            [f"多帧积累后极限星等 (SNR阈值 {LIMITING_SNR_THRESHOLD:.2f})",
             f"{opt['m_lim']:.3f}", "mag (V)"])
    if opt.get("max_frames") is not None:
        table_rows.append(["最大帧数上限", f"{int(opt['max_frames'])}"
                           + ("（已生效）" if opt.get("frame_limited") else "（未触发）"), "帧"])
    table = pd.DataFrame(table_rows, columns=["参数", "结果", "单位"])
    print(table.to_string(index=False))
    br = result.get("brightness")
    if br:
        print(f"  亮度模型：Arhou={br.get('arhou', float('nan')):.4f}，aspec={br.get('aspec', float('nan')):.3f}，"
              f"adiff={br.get('adiff', float('nan')):.3f}，太阳位置来源={br.get('sun_source', 'N/A')}；"
              f"起点相角={br.get('sun_phase_deg_at_start', float('nan')):.3f}°，"
              f"整弧段 m_app∈[{br.get('full_arc_app_mag_min', float('nan')):.2f}, "
              f"{br.get('full_arc_app_mag_max', float('nan')):.2f}]")
    print(f"  备注：帧周期 Δ={opt['frame_period_s']:.4f} s；N 帧实际积累跨度 (N-1)Δ={opt['T_best_s']:.3f} s，"
          f"总占用时间 (N-1)Δ+t_exp={opt['elapsed_s']:.3f} s（≤ 可见时长 {opt['visible_limit_s']:.3f} s）")
    if opt["visibility_limited"]:
        print(f"  说明：无约束最优窗口总占用 {opt['unconstrained']['elapsed_s']:.3f} s 超出可见时长，"
              f"已在可见窗口内重新优化曝光（方法：{opt['exposure_method']}），最佳窗口截断到可见上限。")
    else:
        print(f"  说明：无约束最优窗口位于可见时间段内（方法：{opt['exposure_method']}）；"
              f"可见窗口允许的最大帧数为 {opt['n_max_visible']}。")
    print(f"  参考：目标星等 V={opt['mag']:.2f}，电子率={opt['rate_e_s']:.4f} e-/s，κ={opt['kappa_per_s4']:.6e} s^-4，"
          f"单帧SNR ρ1={opt['rho1']:.4f}")
    print("=" * 96)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def build_parser() -> argparse.ArgumentParser:
    """构造命令行参数解析器。"""
    p = argparse.ArgumentParser(
        description="多时刻 J2000 位置/速度 → 像面运动 → CF-IPSA 二次分析（独立脚本）",
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    p.add_argument("csv", nargs="?", type=Path,
                   help="输入 CSV 路径（多时刻 target/observer 位置速度）；省略时自动尝试 "
                        "output/custom_geometry/observer_target_states_j2000.csv")
    p.add_argument("--demo", action="store_true", help="不读输入文件，自动生成合成示例数据并分析")
    p.add_argument("--at-time", type=float, default=0,
                   help="观测弧段起始时刻（CSV 原始时间轴，秒）：该时刻状态作为新的 t=0 和初始惯性指向，"
                        "只投影该时刻之后的弧段；默认 0（CSV 首时刻）")
    p.add_argument("--window-s", type=float, default=300,
                   help="局部 ω/α 拟合窗口半宽（s，以 at_time 为中心在 CSV 全弧段上取 |t-at_time|≤该值样本）；默认 300")
    p.add_argument("--position-degree", type=int, choices=(2, 3), default=2, help="相对位置拟合阶数（默认 2）")
    p.add_argument("--budgets", type=float, nargs="+", default=[600.0, 1800.0, 3600.0],
                   help="观测时间预算列表（秒），默认 600 1800 3600")
    p.add_argument("--cap-s", type=float, default=3600.0,
                   help="固定 10s 曝光参考模型的可见上限（秒），默认 3600；新版分析改用 FOV 自动求可见时长")
    p.add_argument("--mag", type=float, default=None,
                   help="手动覆盖统一的固定 V 视星等；默认不设置（None），改用观测者-目标-太阳"
                        "几何与 --arhou/--aspec/--adiff 逐采样计算实际视星等")
    p.add_argument("--sun-csv", type=Path, default=None,
                   help="独立太阳位置 CSV（列 sun_x,sun_y,sun_z，单位 km，可含 time_s）；"
                        "若主 CSV 已含 sun_x,sun_y,sun_z 列则无需指定；否则用 *_meta.json 的"
                        "epoch_jd_first 做解析太阳位置近似兜底")
    p.add_argument("--arhou", type=float, default=float(np.pi / 4.0),
                   help="targetAppMag.m 中的 Arhou 参数（面积/反照率组合项，默认 π/4≈0.7854）")
    p.add_argument("--aspec", type=float, default=0.2,
                   help="targetAppMag.m 中的镜面反射权重 aspec（默认 0.2）")
    p.add_argument("--adiff", type=float, default=0.8,
                   help="targetAppMag.m 中的漫反射权重 adiff（默认 0.8）")
    p.add_argument("--fov-deg", type=float, default=None,
                   help="方形视场半角（deg），用于判断何时脱离视场；默认用 model.py 的 FOV=(width/2-16)*P")
    p.add_argument("--max-frames", type=int, default=None,
                   help="可选最大帧数上限（正整数；默认 None=不限，仅受可见窗口约束）；"
                        "设置后每个历元帧数 ≤ 该值，若上限比无约束最优更紧则在约束内重新优化曝光与帧数")
    p.add_argument("--epoch-step", type=float, default=60.0,
                   help="逐历元扫描的起点时间步长（秒，默认 60=1 min；起点按 t0+k·step 对齐到最近采样点）。"
                        "CSV 的细采样（如 0.1 s）只用于 --window-s 内拟合更准确的 ω/α；"
                        "该步长同时决定合并演化图的横轴采样及 epoch_scan.csv")
    p.add_argument("--no-epoch-scan", action="store_true",
                   help="跳过逐历元扫描（不生成合并演化图与 epoch_scan.csv，速度更快）")
    p.add_argument("--include-data-end", action="store_true",
                   help="合并演化图中保留因 CSV 数据结束而未等到目标出视场的末尾起点（默认剔除，"
                        "避免最右端出现 SNR 骤降的竖直线段）")
    p.add_argument("--psf-fwhm", type=float, default=None,
                   help="覆盖光学 PSF FWHM（arcsec，主轴=次轴，例如论文表 3 用 13.751）；默认用 sensor_config.py")
    p.add_argument("--jitter", type=float, default=None,
                   help="覆盖指向抖动每轴 σ（arcsec，例如 0.20）；默认用 sensor_config.py")
    p.add_argument("--out-dir", type=Path, default=ROOT / "custom_analysis_out",
                   help="输出目录（summary.json、epoch_scan.csv、snr_curve.csv、image_plane_projection.csv "
                        "以及合并演化图 fig_brightness_and_limiting_mag_vs_epoch.png）")
    return p


def main(argv: list[str] | None = None) -> int:
    """命令行入口：读数据/生成示例 → 拟合 → 预测 → 打印并保存结果。"""
    parser = build_parser()
    args = parser.parse_args(argv)
    out_dir: Path = args.out_dir
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1) 数据源：--demo 生成合成 CSV；否则读取用户 CSV
    if args.demo:
        csv_path = make_demo_csv(out_dir / "demo_input.csv")
        source = f"内置合成示例（已写入 {csv_path}）"
    else:
        if args.csv is None:
            default_csv = ROOT / "output" / "custom_geometry" / "observer_target_states_j2000.csv"
            if default_csv.is_file():
                csv_path = default_csv
                print(f"未指定 CSV，自动使用 MATLAB 导出的默认文件：{csv_path}")
            else:
                parser.error(
                    "请提供输入 CSV 路径，或先运行 code_stk/main_detection.m 生成 "
                    "output/custom_geometry/observer_target_states_j2000.csv，"
                    "或用 --demo 运行自检。"
                )
        else:
            csv_path = args.csv
        source = str(csv_path)

    # 2) 先覆盖传感器配置，再首次 import/model（顺序不能反）
    M = load_model(psf_fwhm=args.psf_fwhm, jitter=args.jitter)

    # 3) 读取；--at-time 选定观测弧段起点（该时刻作为新的 t=0 与初始惯性指向）
    arrays = read_states_csv(csv_path)
    # 太阳 J2000 位置：优先主 CSV 的 sun_x/sun_y/sun_z 列 → --sun-csv → 解析近似兜底
    sun_pos, sun_source = resolve_sun_positions(arrays, csv_path, sun_csv=args.sun_csv)
    t_full = arrays["time_s"]
    # 全弧段逐采样亮度（按每个采样时刻的观测者、目标、太阳位置与卫星参数计算）
    bright_full = brightness_from_arrays(arrays, sun_pos, args.arhou, args.aspec, args.adiff)
    mag_series = np.asarray(bright_full["apparent_mag"], float)
    start_abs = float(t_full[0]) if args.at_time is None else float(args.at_time)
    if args.mag is None:
        mag_used = float(np.interp(start_abs, t_full, mag_series))
        if not np.isfinite(mag_used):
            raise ValueError("起始时刻的视星等为 NaN，请检查太阳/目标/观测者位置。")
    else:
        mag_used = float(args.mag)          # 手动固定星等覆盖（仅用于对比）
    fit = fit_relative_motion(arrays["time_s"], arrays["target_pos"], arrays["target_vel"],
                              arrays["observer_pos"], arrays["observer_vel"],
                              at_time_s=start_abs, window_s=args.window_s,
                              position_degree=args.position_degree)
    motion = compute_image_motion(fit)
    arc = slice_arc_from_start(arrays["time_s"], arrays["target_pos"], arrays["target_vel"],
                               arrays["observer_pos"], arrays["observer_vel"],
                               start_time_s=start_abs)
    # 把太阳位置对齐到重设后的弧段时间轴（弧段起点可能不是原始采样点，需线性插值）
    arc_abs_t = arc["time_s"] + start_abs
    sun_arc = np.column_stack([np.interp(arc_abs_t, t_full, sun_pos[:, d]) for d in range(3)])
    bright_arc = tb.brightness_series(arc["observer_pos"], arc["target_pos"], sun_arc,
                                      arhou=args.arhou, aspec=args.aspec, adiff=args.adiff)
    projection = project_arc_fixed_pointing(
        arc["time_s"], arc["target_pos"], arc["observer_pos"], M,
        fov_deg=args.fov_deg)
    optimized = optimize_arc_observation(motion, M, projection["t_exit_s"], mag=mag_used,
                                        max_frames=args.max_frames)
    pred = predict_cfipsa(motion, M, budgets=args.budgets, cap_s=args.cap_s, mag=mag_used,
                          max_frames=args.max_frames)
    mag_arc = np.asarray(bright_arc["apparent_mag"], float)
    vis_arc = np.asarray(projection["visible_mask"], bool)
    brightness_info = dict(
        arhou=float(args.arhou), aspec=float(args.aspec), adiff=float(args.adiff),
        sun_source=sun_source,
        sun_phase_deg_at_start=float(np.interp(start_abs, t_full, bright_full["phase_deg"])),
        app_mag_at_start=float(np.interp(start_abs, t_full, mag_series)),
        mag_used=float(mag_used),
        visible_app_mag_min=float(np.nanmin(mag_arc[vis_arc])) if vis_arc.any() else float("nan"),
        visible_app_mag_median=float(np.nanmedian(mag_arc[vis_arc])) if vis_arc.any() else float("nan"),
        visible_app_mag_max=float(np.nanmax(mag_arc[vis_arc])) if vis_arc.any() else float("nan"),
        full_arc_app_mag_min=float(np.nanmin(mag_series)),
        full_arc_app_mag_max=float(np.nanmax(mag_series)),
    )
    result = dict(source=source, start_time_s=start_abs, n_arc_samples=int(arc["n_arc"]),
                  sensor=dict(
        psf_fwhm_arcsec=float(M.sensor["optics"]["psf_fwhm_major_arcsec"]),
        jitter_arcsec=float(M.sensor["pointing"]["jitter_sigma_x_arcsec"]),
        static_fwhm_arcsec=float(M.FWHM), pixel_arcsec=float(M.P), px_per_arcsec=float(1 / M.P),
        V_arcsec2=float(M.V), RATE_V18_e_s=float(M.RATE), VAR_e2=float(M.VAR),
        snr_threshold=float(M.THRESH), fixed_exposure_s=float(M.E), dead_time_s=float(M.DEAD),
        fixed_frame_period_s=float(M.DT), reference_mag=float(M.M)),
        n_samples=int(len(arrays["time_s"])), brightness=brightness_info,
        fit=fit, motion=motion, cfipsa=pred,
        projection=projection, optimized=optimized,
    )

    print_report(result, M, source=source)

    # 4) 保存逐采样数据 CSV（最终图只输出两张随历元演化图，见步骤 5）
    curve_df = pd.DataFrame({"accumulation_time_s": optimized["curve_T_s"],
                             "snr": optimized["curve_snr"]})
    curve_path = out_dir / "snr_curve.csv"
    curve_df.to_csv(curve_path, index=False, encoding="utf-8-sig")

    proj_df = pd.DataFrame({
        "time_s": projection["time_s"],
        "theta_x_arcsec": projection["q_arcsec"][:, 0],
        "theta_y_arcsec": projection["q_arcsec"][:, 1],
        "range_km": projection["distance_km"],
        "inside_fov": (projection["time_s"] <= projection["t_exit_s"] + 1e-9),
        "visible": projection["visible_mask"].astype(int),
        "sun_phase_deg": np.asarray(bright_arc["phase_deg"], float),
        "app_mag": mag_arc,
        "flux_ratio_vs_18": np.asarray(bright_arc["flux_ratio_vs_18"], float),
    })
    proj_path = out_dir / "image_plane_projection.csv"
    proj_df.to_csv(proj_path, index=False, encoding="utf-8-sig")

    # 5) 逐历元扫描 + 输出共用横轴的演化图（亮度/极限星等、曝光时间、帧数）
    scan_info = None
    scan_path = None
    combo_plot_path = None
    combo_plot_stats = None
    exposure_plot_path = None
    exposure_plot_stats = None
    frame_plot_path = None
    frame_plot_stats = None
    omega_plot_path = None
    omega_plot_stats = None
    alpha_plot_path = None
    alpha_plot_stats = None
    if not args.no_epoch_scan:
        print(f"\n[4] 逐历元扫描（起点步长 {args.epoch_step:g} s，每个起点独立惯性指向与可见窗口）...")
        try:
            scan_df = scan_epochs(
                arrays["time_s"], arrays["target_pos"], arrays["target_vel"],
                arrays["observer_pos"], arrays["observer_vel"], M,
                fov_deg=args.fov_deg, window_s=args.window_s, mag=args.mag,
                sun_pos=sun_pos, arhou=args.arhou, aspec=args.aspec, adiff=args.adiff,
                epoch_step_s=args.epoch_step, position_degree=args.position_degree,
                skip_data_end=not args.include_data_end, max_frames=args.max_frames)
        except ValueError as exc:
            print(f"[4] 逐历元扫描跳过：{exc}")
            scan_df = None
        if scan_df is None or len(scan_df) == 0:
            scan_df = None
            print("    未生成演化图与 epoch_scan.csv（弧段太短或可用扫描起点为空）。")
        else:
            scan_path = out_dir / "epoch_scan.csv"
            scan_df.to_csv(scan_path, index=False, encoding="utf-8-sig")
            # 最终只输出一张合并图：同一图上画目标视星等与多帧积累后极限星等两条曲线
            combo_plot_path, combo_plot_stats = plot_brightness_and_limiting_mag_vs_epoch(
                out_dir / "fig_brightness_and_limiting_mag_vs_epoch.png",
                scan_df, brightness_info=brightness_info,
                threshold=LIMITING_SNR_THRESHOLD)
            exposure_plot_path, exposure_plot_stats = plot_exposure_vs_epoch(
                out_dir / "fig_exposure_vs_epoch.png", scan_df)
            frame_plot_path, frame_plot_stats = plot_frame_count_vs_epoch(
                out_dir / "fig_frame_count_vs_epoch.png", scan_df)
            omega_plot_path, omega_plot_stats = plot_angular_velocity_vs_epoch(
                out_dir / "fig_angular_velocity_vs_epoch.png", scan_df)
            alpha_plot_path, alpha_plot_stats = plot_angular_acceleration_vs_epoch(
                out_dir / "fig_angular_acceleration_vs_epoch.png", scan_df)
            n_free = int((~scan_df["visibility_limited"].to_numpy(bool)).sum())
            best_epoch = scan_df.loc[scan_df["best_snr"].idxmax()].to_dict()
            best_m_lim_epoch = scan_df.loc[scan_df["m_lim"].idxmax()].to_dict()
            scan_info = dict(
                n_epochs=int(len(scan_df)), step_s=float(args.epoch_step),
                fit_window_s=float(args.window_s) if args.window_s is not None else None,
                epoch_first_s=float(scan_df["epoch_time_s"].min()),
                epoch_last_s=float(scan_df["epoch_time_s"].max()),
                n_reaches_Tpeak=n_free, best_epoch=best_epoch,
                max_t_exit_s=float(scan_df["t_exit_s"].max()),
                max_best_snr=float(scan_df["best_snr"].max()),
                limiting_snr_threshold=float(LIMITING_SNR_THRESHOLD),
                limiting_mag_min=float(scan_df["m_lim"].min()),
                limiting_mag_max=float(scan_df["m_lim"].max()),
                best_limiting_mag_epoch=best_m_lim_epoch,
                brightness_stats={k: v for k, v in combo_plot_stats.items()
                                  if k != "best_limiting_mag_epoch"},
                exposure_stats=exposure_plot_stats,
                frame_count_stats=frame_plot_stats,
                angular_velocity_stats=omega_plot_stats,
                angular_acceleration_stats=alpha_plot_stats,
            )
            print("逐历元扫描结果：")
            print(f"  扫描范围: t∈[{scan_df['epoch_time_s'].min():.3f}, {scan_df['epoch_time_s'].max():.3f}] s"
                  f"（受 --window-s={args.window_s} 窗口完整性与数据终点限制）")
            print(f"  扫描起点数 = {len(scan_df)}，其中能达到解析 T_peak（不受可见时长限制）的起点数 = {n_free}")
            print(f"  最大可见时长 = {scan_df['t_exit_s'].max():.3f} s，"
                  f"出现在起点 t = {scan_df.loc[scan_df['t_exit_s'].idxmax(), 'epoch_time_s']:.3f} s")
            print(f"  最佳起始历元：t_start = {best_epoch['epoch_time_s']:.3f} s"
                  f"（CSV 时间，{best_epoch['epoch_h']:.3f} h），实际最佳 SNR = {best_epoch['best_snr']:.4f}，"
                  f"该起点视星等 m_app = {best_epoch.get('app_mag', float('nan')):.3f}，"
                  f"太阳相角 = {best_epoch.get('sun_phase_deg', float('nan')):.3f}°，"
                  f"t_exp={best_epoch['exposure_s']:.4f} s，N={int(best_epoch['frame_count'])}，"
                  f"T_best={best_epoch['T_best_s']:.3f} s，T_peak={best_epoch['T_peak_s']:.3f} s，"
                  f"{'受可见时长限制' if best_epoch['visibility_limited'] else '达到 T_peak'}")
            print(f"  极限星等范围（SNR阈值={LIMITING_SNR_THRESHOLD:.2f}，多帧积累后）："
                  f"m_lim∈[{scan_df['m_lim'].min():.3f}, {scan_df['m_lim'].max():.3f}] mag")
            print(f"  极限星等最佳历元：t_start = {best_m_lim_epoch['epoch_time_s']:.3f} s"
                  f"（{best_m_lim_epoch['epoch_h']:.3f} h），m_lim = {best_m_lim_epoch['m_lim']:.3f} mag，"
                  f"该历元 m_app = {best_m_lim_epoch['app_mag']:.3f} mag，"
                  f"best_snr = {best_m_lim_epoch['best_snr']:.4f}，"
                  f"t_exp = {best_m_lim_epoch['exposure_s']:.4f} s，N = {int(best_m_lim_epoch['frame_count'])}")
            if not args.mag:
                print(f"  逐历元扫描星等范围：m_app∈[{scan_df['app_mag'].min():.2f}, {scan_df['app_mag'].max():.2f}] mag"
                      f"（太阳位置来源：{sun_source}；Arhou={args.arhou:.4f}, aspec={args.aspec:.3f}, adiff={args.adiff:.3f}）")
            print(f"  合并演化图（目标亮度 + 极限星等）: {combo_plot_path}")
            print(f"  曝光时间演化图                  : {exposure_plot_path}")
            print(f"  帧数演化图                      : {frame_plot_path}")
            print(f"  角速度演化图                    : {omega_plot_path}")
            print(f"  角加速度演化图                  : {alpha_plot_path}")
            print(f"  逐历元数据                      : {scan_path}")

    # 写入 JSON 时去掉大数组（完整数组已存 CSV），避免 summary 膨胀
    proj_summary = {k: v for k, v in projection.items()
                    if k not in ("time_s", "time_s_abs", "q_arcsec", "visible_mask",
                                 "distance_km", "q_exit_arcsec")}
    opt_summary = {k: v for k, v in optimized.items()
                   if k not in ("curve_T_s", "curve_snr")}
    outputs = dict(snr_curve=str(curve_path.name),
                   image_plane_projection=str(proj_path.name))
    if combo_plot_path is not None:
        outputs.update(
            fig_brightness_and_limiting_mag_vs_epoch=str(combo_plot_path.name),
            fig_exposure_vs_epoch=str(exposure_plot_path.name),
            fig_frame_count_vs_epoch=str(frame_plot_path.name),
            fig_angular_velocity_vs_epoch=str(omega_plot_path.name),
            fig_angular_acceleration_vs_epoch=str(alpha_plot_path.name),
            epoch_scan=str(scan_path.name),
        )
    result_for_json = dict(result, projection=proj_summary, optimized=opt_summary,
                           epoch_scan=scan_info, outputs=outputs)
    summary_path = out_dir / "summary.json"
    summary_path.write_text(json.dumps(_jsonable(result_for_json), ensure_ascii=False, indent=2),
                            encoding="utf-8")
    print(f"已保存: {summary_path}")
    if combo_plot_path is not None:
        print(f"已保存: {combo_plot_path}")
        print(f"已保存: {exposure_plot_path}")
        print(f"已保存: {frame_plot_path}")
        print(f"已保存: {omega_plot_path}")
        print(f"已保存: {alpha_plot_path}")
    print(f"已保存: {curve_path}")
    print(f"已保存: {proj_path}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
