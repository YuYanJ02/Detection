# -*- coding: utf-8 -*-
"""由观测几何（观测者、目标、太阳 J2000 位置）与卫星光学参数计算目标视星等。

对应 MATLAB 代码（flightphoto/detect_task）：
  * sunPhaseAngleAtObsDeg.m   ：太阳-观测者-目标夹角（顶点在观测者），单位 deg；
  * pdiffFromSunPhaseAngleDeg.m：漫反射相函数 pdiff(φ)=2[sinφ+(π-φ)cosφ]/(3π²)；
  * targetAppMag.m            ：
        m = -26.74 - 2.5 log10( Arhou * (aspec/(4π) + adiff*pdiff) / d_m² )
    其中 d_m = |obsPos - tarPos|_{km} × 1000（m）。
本模块用 NumPy 向量化实现上述公式，支持标量 (3,) 与批量 (N,3) 输入。

参数含义（与 targetAppMag.m / main.m 同名）：
  Arhou : 面积/反照率组合项（m² 量级；main.m 中默认 π/4，即直径 1 m 球的截面 π/4 m²）；
  aspec : 镜面反射权重（main.m 默认 0.2）；
  adiff : 漫反射权重（main.m 默认 0.8）；
  sun_mag : 太阳视星等（默认 -26.74）。
说明：该公式与项目 code_py/photometry.py 的 DiffuseSpecularMixedModel 在
  bond_albedo=1、cross_section_area_m2=Arhou、diffuse_fraction=adiff、aspec=1-adiff
  时完全等价（本模块直接按 MATLAB 公式实现，以便允许 aspec+adiff≠1 的配置）。
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import numpy as np

# 与 flightphoto/main.m 一致的默认卫星参数
ARHOU_DEFAULT = float(np.pi / 4.0)
ASPEC_DEFAULT = 0.2
ADIFF_DEFAULT = 0.8
SUN_APPARENT_MAG_DEFAULT = -26.74

AU_KM = 149_597_870.7


def _as_n_by_3(x) -> tuple[np.ndarray, bool]:
    """把 (3,) 或 (N,3) 数组统一为 (N,3) float，并返回是否原输入为一维单点。"""
    a = np.asarray(x, dtype=float)
    single = a.ndim == 1
    if single:
        if a.shape != (3,):
            raise ValueError(f"单点位置应为 (3,)，实际 {a.shape}")
        a = a[None, :]
    if a.ndim != 2 or a.shape[1] != 3:
        raise ValueError(f"位置数组应为 (N,3)，实际 {a.shape}")
    return a, single


def phase_angle_at_observer_deg(obs_pos_km, target_pos_km, sun_pos_km):
    """太阳-观测者-目标夹角（顶点在观测者），单位度。

    参数：obs_pos_km / target_pos_km / sun_pos_km 为 (3,) 或 (N,3)，单位 km，同一 J2000 参考系。
    返回：标量（一维输入）或 (N,) 数组，范围 [0, 180] deg；距离为 0 或非有限时返回 NaN。
    对应 MATLAB sunPhaseAngleAtObsDeg.m：
        uSun = sunPos - obsPos，uTar = tarPos - obsPos，
        φ = acos( (uSun·uTar)/(|uSun||uTar|) )。
    """
    obs, single = _as_n_by_3(obs_pos_km)
    tar, _ = _as_n_by_3(target_pos_km)
    sun, _ = _as_n_by_3(sun_pos_km)
    n = max(len(obs), len(tar), len(sun))
    if not (len(obs) == len(tar) == len(sun) == n):
        # 允许单点与数组广播
        if len(obs) == 1:
            obs = np.repeat(obs, n, axis=0)
        if len(tar) == 1:
            tar = np.repeat(tar, n, axis=0)
        if len(sun) == 1:
            sun = np.repeat(sun, n, axis=0)
        if not (len(obs) == len(tar) == len(sun) == n):
            raise ValueError("obs/target/sun 的长度必须相同，或其中一方为单点 (3,)。")
    u_sun = sun - obs
    u_tar = tar - obs
    n_sun = np.linalg.norm(u_sun, axis=1)
    n_tar = np.linalg.norm(u_tar, axis=1)
    bad = (n_sun <= np.finfo(float).eps) | (n_tar <= np.finfo(float).eps) | ~np.isfinite(n_sun) | ~np.isfinite(n_tar)
    cos_ang = np.full(n, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        cos_ang[~bad] = np.einsum("ij,ij->i", u_sun[~bad], u_tar[~bad]) / (n_sun[~bad] * n_tar[~bad])
    cos_ang = np.clip(cos_ang, -1.0, 1.0)
    phase_deg = np.degrees(np.arccos(cos_ang))
    return float(phase_deg[0]) if single else phase_deg


def diffuse_phase_function_deg(phase_deg):
    """Hejduk 漫反射球相函数 pdiff(φ)，φ 单位度；对应 pdiffFromSunPhaseAngleDeg.m。

    pdiff = 2 * (sinφ + (π-φ) * cosφ) / (3π²)，φ 为弧度；返回 sr^-1。
    """
    phi = np.radians(np.asarray(phase_deg, dtype=float))
    return 2.0 * (np.sin(phi) + (np.pi - phi) * np.cos(phi)) / (3.0 * np.pi ** 2)


def brightness_series(obs_pos_km, target_pos_km, sun_pos_km,
                      arhou: float = ARHOU_DEFAULT,
                      aspec: float = ASPEC_DEFAULT,
                      adiff: float = ADIFF_DEFAULT,
                      sun_mag: float = SUN_APPARENT_MAG_DEFAULT) -> dict[str, Any]:
    """按 targetAppMag.m 公式计算每个采样的相角、距离与视星等。

    参数：
      obs_pos_km, target_pos_km, sun_pos_km : (3,) 或 (N,3) 同一 J2000 参考系位置 km；
      arhou, aspec, adiff, sun_mag : 见模块说明。
    返回字典：
      phase_deg : (N,) 太阳相角（顶点在观测者，deg）；
      range_km  : (N,) 观测者-目标距离（km）；
      range_m   : (N,) 同上，m；
      phase_function_specular : 1/(4π)；
      phase_function_diffuse  : pdiff(φ)；
      apparent_mag : (N,) 视星等 m_app；
      flux_ratio_vs_18 : 10^(-0.4*(m_app-18))，相对 V=18 等目标的光子流量比例；
      arhou, aspec, adiff, sun_mag : 使用的参数。
    无效几何（距离为 0、相角 NaN 等）对应 m_app/flux_ratio 为 NaN。
    """
    obs, single = _as_n_by_3(obs_pos_km)
    tar, _ = _as_n_by_3(target_pos_km)
    sun, _ = _as_n_by_3(sun_pos_km)
    n = max(len(obs), len(tar), len(sun))
    if len(obs) == 1 and n > 1:
        obs = np.repeat(obs, n, axis=0)
    if len(tar) == 1 and n > 1:
        tar = np.repeat(tar, n, axis=0)
    if len(sun) == 1 and n > 1:
        sun = np.repeat(sun, n, axis=0)
    if not (len(obs) == len(tar) == len(sun) == n):
        raise ValueError("obs/target/sun 的长度必须相同，或其中一方为单点 (3,)。")

    phase_deg = np.atleast_1d(phase_angle_at_observer_deg(obs, tar, sun))
    range_km = np.linalg.norm(obs - tar, axis=1)
    range_m = range_km * 1000.0
    pdiff = diffuse_phase_function_deg(phase_deg)
    f_spec = 1.0 / (4.0 * np.pi)
    with np.errstate(divide="ignore", invalid="ignore"):
        flux_term = (np.asarray(arhou, dtype=float)
                     * (np.asarray(aspec, dtype=float) * f_spec
                        + np.asarray(adiff, dtype=float) * pdiff)
                     / (range_m ** 2))
        apparent_mag = sun_mag - 2.5 * np.log10(flux_term)
    bad = (~np.isfinite(range_m)) | (range_m <= 0.0) | (~np.isfinite(phase_deg)) | (flux_term <= 0.0)
    apparent_mag = np.where(bad, np.nan, apparent_mag)
    flux_ratio = 10.0 ** (-0.4 * (apparent_mag - 18.0))
    out = dict(phase_deg=phase_deg, range_km=range_km, range_m=range_m,
               phase_function_specular=np.full(n, f_spec),
               phase_function_diffuse=pdiff, apparent_mag=apparent_mag,
               flux_ratio_vs_18=flux_ratio,
               arhou=float(arhou), aspec=float(aspec), adiff=float(adiff),
               sun_mag=float(sun_mag))
    if single:
        for k in ("phase_deg", "range_km", "range_m", "phase_function_diffuse", "apparent_mag", "flux_ratio_vs_18"):
            out[k] = float(out[k][0])
        for k in ("phase_function_specular",):
            out[k] = float(f_spec)
    return out


def apparent_magnitude(obs_pos_km, target_pos_km, sun_pos_km,
                       arhou: float = ARHOU_DEFAULT,
                       aspec: float = ASPEC_DEFAULT,
                       adiff: float = ADIFF_DEFAULT,
                       sun_mag: float = SUN_APPARENT_MAG_DEFAULT):
    """只返回视星等（标量输入返回 float，批量输入返回 (N,)）；公式与 targetAppMag.m 一致。"""
    return brightness_series(obs_pos_km, target_pos_km, sun_pos_km,
                             arhou=arhou, aspec=aspec, adiff=adiff, sun_mag=sun_mag)["apparent_mag"]


def solar_position_j2000_approx(time_s, epoch_jd_first: float) -> np.ndarray:
    """低精度解析太阳位置（地心赤道 J2000，km），用于 CSV 暂无太阳列时的近似兜底。

    参数：
      time_s : (N,) 相对 CSV 首点的时间（s）；
      epoch_jd_first : CSV 首点对应的儒略日（来自 *_meta.json 的 epoch_jd_first）。
    返回：(N,3) 太阳地心 J2000 位置（km）。
    算法（低精度太阳轨道根数，精度约 0.01–0.1°、距离约 1e-4 AU，足够计算相角/视星等）：
      n = JD - 2451545.0；平黄经 L=280.460°+0.9856474°n；平近点角 g=357.528°+0.9856003°n；
      黄经 λ=L+1.915°sin g+0.020°sin2g；黄赤交角 ε=23.439°-4e-7°n；
      日地距离 R(AU)=1.00014-0.01671cos g-0.00014cos2g；
      赤道 J2000：x=R cosλ, y=R cosε sinλ, z=R sinε sinλ。
    注意：正式相位角/星等优先使用 STK 导出的 J2000 太阳位置（sun_x,sun_y,sun_z 列）。
    """
    t = np.asarray(time_s, dtype=float).reshape(-1)
    jd = float(epoch_jd_first) + t / 86400.0
    n = jd - 2451545.0
    L = np.radians((280.460 + 0.9856474 * n) % 360.0)
    g = np.radians((357.528 + 0.9856003 * n) % 360.0)
    lam = L + np.radians(1.915) * np.sin(g) + np.radians(0.020) * np.sin(2.0 * g)
    eps = np.radians(23.439 - 4.0e-7 * n)
    r_km = (1.00014 - 0.01671 * np.cos(g) - 0.00014 * np.cos(2.0 * g)) * AU_KM
    x = r_km * np.cos(lam)
    y = r_km * np.cos(eps) * np.sin(lam)
    z = r_km * np.sin(eps) * np.sin(lam)
    return np.column_stack([x, y, z])


def read_epoch_jd_from_meta(csv_path: str | Path) -> float | None:
    """从同目录的 <csvstem>_meta.json 读取 epoch_jd_first（不存在返回 None）。"""
    csv_path = Path(csv_path)
    candidates = [csv_path.with_name(csv_path.stem + "_meta.json"),
                  csv_path.with_suffix(".meta.json")]
    for meta_path in candidates:
        if meta_path.is_file():
            try:
                meta = json.loads(meta_path.read_text(encoding="utf-8"))
                if "epoch_jd_first" in meta and np.isfinite(float(meta["epoch_jd_first"])):
                    return float(meta["epoch_jd_first"])
            except Exception:
                pass
    return None
