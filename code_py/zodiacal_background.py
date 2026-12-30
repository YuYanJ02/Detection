# -*- coding: utf-8 -*-
"""黄道光背景模型（STScI ETC / Leinert et al. 1998 Table 2）。

提供：
  * J2000 赤道方向 → 黄道坐标转换；
  * 观测者视线方向的黄纬 beta、日月黄经差 lambda' (= lambda - lambda_sun) 计算；
  * STScI ETC Table 2 的 V 波段黄道光表面亮度插值（mag/arcsec^2）；
  * 把表面亮度换算为每像元背景电子率（e-/s/pixel）。

注意：
  * 原表的部分网格点处于 HST 50° 太阳规避区（SE），没有数值；
    本模块用全表最亮有效值（最小 V 星等，偏保守/偏亮）填充这些 SE 网格点，
    并通过返回的 ``se_fallback`` 标记查询点是否触及 SE 填充区域。
  * 黄道光表是 Johnson V 波段表面亮度；这里用项目同一 V 波段的零等电子率换算，
    与现有 SNR 模型中的 V=18 参考通量保持同一套波段/口径/QE 定义。
"""
from __future__ import annotations

from typing import Any

import numpy as np

OBLIQUITY_J2000_DEG = 23.43929111111111
ARCSEC_PER_RAD = 180.0 * 3600.0 / np.pi

# STScI ETC Table 2 (Leinert et al. 1998, A&AS 129, 603, Table 17)
# 行：lambda' = lambda - lambda_sun（度）；列：黄纬 |beta|（度）
BETA_GRID_DEG = np.array(
    [0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 45.0, 50.0, 60.0, 75.0, 90.0],
    dtype=float,
)
LAMBDA_PRIME_GRID_DEG = np.array(
    [0.0, 5.0, 10.0, 15.0, 20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0,
     60.0, 75.0, 90.0, 105.0, 120.0, 135.0, 150.0, 165.0, 180.0],
    dtype=float,
)

# 单位：V mag / arcsec^2；np.nan 表示原表 SE（solar exclusion）
ZODI_MAG_TABLE = np.array([
    [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 22.0708, 22.5136, 22.9538, 23.2298],
    [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 22.0816, 22.5136, 22.9538, 23.2298],
    [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 22.1033, 22.5210, 22.9538, 23.2298],
    [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 22.1454, 22.5360, 22.9538, 23.2298],
    [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 22.2004, 22.5743, 22.9649, 23.2298],
    [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 22.0808, 22.2586, 22.6141, 22.9762, 23.2298],
    [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 22.1578, 22.3237, 22.6554, 23.0107, 23.2298],
    [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 21.9203, 22.2350, 22.3924, 22.7071, 23.0224, 23.2298],
    [np.nan, np.nan, np.nan, np.nan, np.nan, np.nan, 21.8257, 22.0287, 22.3181, 22.4628, 22.7522, 23.0343, 23.2298],
    [np.nan, np.nan, 21.0810, 21.3356, 21.5717, 21.7872, 21.9545, 22.1379, 22.3948, 22.5232, 22.7801, 23.0707, 23.2298],
    [20.8432, 21.0663, 21.3194, 21.5397, 21.7408, 21.9486, 22.0833, 22.2472, 22.4715, 22.5837, 22.8080, 23.1071, 23.2298],
    [21.1844, 21.3356, 21.5842, 21.7872, 21.9859, 22.1525, 22.2937, 22.4437, 22.6304, 22.7237, 22.9104, 23.1212, 23.2298],
    [21.6258, 21.6965, 21.8737, 22.0611, 22.2180, 22.3621, 22.4989, 22.6319, 22.7801, 22.8542, 23.0024, 23.1607, 23.2298],
    [21.9155, 21.9768, 22.0660, 22.2350, 22.3948, 22.5284, 22.6470, 22.7699, 22.9104, 22.9807, 23.1212, 23.2016, 23.2298],
    [22.1315, 22.1419, 22.2124, 22.3686, 22.5136, 22.6387, 22.7614, 22.8912, 22.9990, 23.0529, 23.1607, 23.2298, 23.2298],
    [22.2639, 22.2757, 22.3305, 22.4844, 22.5980, 22.7071, 22.8186, 22.9646, 23.0707, 23.1237, 23.2298, 23.2736, 23.2298],
    [22.3181, 22.3243, 22.3948, 22.5284, 22.6304, 22.7339, 22.8483, 22.9224, 23.0707, 23.1237, 23.2298, 23.2885, 23.2298],
    [22.3181, 22.3243, 22.4014, 22.5210, 22.6060, 22.6896, 22.7801, 22.8639, 22.9990, 23.0665, 23.2016, 23.3037, 23.2298],
    [22.2180, 22.2407, 22.3181, 22.4014, 22.4989, 22.5743, 22.6554, 22.7435, 22.9104, 22.9938, 23.1607, 23.3037, 23.2298],
    [22.0418, 22.1315, 22.2236, 22.3243, 22.4216, 22.5210, 22.6304, 22.7348, 22.8998, 22.9823, 23.1473, 23.3037, 23.2298],
], dtype=float)

_SE_GRID = ~np.isfinite(ZODI_MAG_TABLE)
_LAM_MESH, _BETA_MESH = np.meshgrid(LAMBDA_PRIME_GRID_DEG, BETA_GRID_DEG, indexing="ij")


def _filled_table() -> np.ndarray:
    """把 SE 网格点用全表最亮有效值填充（保守偏亮），返回可直接插值的完整表。"""
    filled = ZODI_MAG_TABLE.copy()
    brightest = float(np.nanmin(ZODI_MAG_TABLE))
    filled[_SE_GRID] = brightest
    return filled


_ZODI_FILLED = _filled_table()


def equatorial_to_ecliptic(vec_km: Any) -> np.ndarray:
    """J2000 赤道直角坐标/方向向量转为 J2000 黄道直角坐标（形状保持不变）。"""
    arr = np.asarray(vec_km, dtype=float)
    if arr.shape[-1] != 3:
        raise ValueError("输入向量最后一维必须为 3。")
    eps = np.deg2rad(OBLIQUITY_J2000_DEG)
    ce, se = np.cos(eps), np.sin(eps)
    x = arr[..., 0]
    y = arr[..., 1]
    z = arr[..., 2]
    return np.stack([x, y * ce + z * se, -y * se + z * ce], axis=-1)


def ecliptic_los_angles(observer_pos_km: Any, target_pos_km: Any, sun_pos_km: Any
                        ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """计算观测者→目标视线的黄纬、日月黄经差与太阳夹角。

    参数均在地心 J2000 赤道系，单位 km，形状为 (3,) 或 (N,3)（三者可广播）。
    返回 (beta_deg, lambda_prime_deg, elongation_deg)，均为数组/标量：
      beta_deg          : 视线黄纬（-90..90 deg，有符号）；
      lambda_prime_deg  : 视线黄经与太阳黄经之差，折叠到 0..180 deg；
      elongation_deg    : 观测者→目标与观测者→太阳的总夹角，0..180 deg。
    """
    obs = np.asarray(observer_pos_km, dtype=float)
    tar = np.asarray(target_pos_km, dtype=float)
    sun = np.asarray(sun_pos_km, dtype=float)
    if obs.shape[-1] != 3 or tar.shape[-1] != 3 or sun.shape[-1] != 3:
        raise ValueError("observer_pos_km / target_pos_km / sun_pos_km 最后一维必须为 3。")
    n = max(obs.shape[0] if obs.ndim > 1 else 1,
            tar.shape[0] if tar.ndim > 1 else 1,
            sun.shape[0] if sun.ndim > 1 else 1)
    if obs.ndim == 1:
        obs = np.broadcast_to(obs, (n, 3))
    if tar.ndim == 1:
        tar = np.broadcast_to(tar, (n, 3))
    if sun.ndim == 1:
        sun = np.broadcast_to(sun, (n, 3))
    if obs.shape != tar.shape or obs.shape != sun.shape:
        raise ValueError("observer/target/sun 长度必须一致或其中一方为单点。")

    u_los = tar - obs
    u_sun = sun - obs
    n_los = np.linalg.norm(u_los, axis=-1)
    n_sun = np.linalg.norm(u_sun, axis=-1)
    if np.any(n_los <= 0) or np.any(n_sun <= 0):
        raise ValueError("视线或太阳方向存在零长度向量。")
    u_los = u_los / n_los[..., None]
    u_sun = u_sun / n_sun[..., None]

    los_ecl = equatorial_to_ecliptic(u_los)
    sun_ecl = equatorial_to_ecliptic(u_sun)
    beta = np.arcsin(np.clip(los_ecl[..., 2], -1.0, 1.0))
    lam_los = np.arctan2(los_ecl[..., 1], los_ecl[..., 0])
    lam_sun = np.arctan2(sun_ecl[..., 1], sun_ecl[..., 0])
    dl = np.arctan2(np.sin(lam_los - lam_sun), np.cos(lam_los - lam_sun))
    lambda_prime = np.degrees(np.abs(dl))
    elong = np.degrees(np.arccos(np.clip(np.sum(u_los * u_sun, axis=-1), -1.0, 1.0)))
    return beta, lambda_prime, elong


def interpolate_zodiacal_mag(beta_deg: Any, lambda_prime_deg: Any
                             ) -> tuple[Any, Any]:
    """对 STScI Table 2 做双线性插值，返回 (V mag/arcsec^2, se_fallback)。

    beta_deg 取绝对值并裁剪到 [0,90]；lambda_prime_deg 裁剪到 [0,180]。
    若查询点所在网格单元涉及原始 SE 网格点，使用最亮有效值填充后的表插值，
    并把 se_fallback 标为 True（保守/偏亮处理）。
    """
    b_arr, l_arr = np.broadcast_arrays(
        np.abs(np.asarray(beta_deg, dtype=float)),
        np.asarray(lambda_prime_deg, dtype=float),
    )
    scalar = b_arr.ndim == 0
    b = np.clip(b_arr.ravel(), 0.0, 90.0)
    l = np.clip(l_arr.ravel(), 0.0, 180.0)

    ib = np.searchsorted(BETA_GRID_DEG, b, side="right") - 1
    il = np.searchsorted(LAMBDA_PRIME_GRID_DEG, l, side="right") - 1
    ib = np.clip(ib, 0, len(BETA_GRID_DEG) - 2)
    il = np.clip(il, 0, len(LAMBDA_PRIME_GRID_DEG) - 2)
    wb = (b - BETA_GRID_DEG[ib]) / (BETA_GRID_DEG[ib + 1] - BETA_GRID_DEG[ib])
    wl = (l - LAMBDA_PRIME_GRID_DEG[il]) / (
        LAMBDA_PRIME_GRID_DEG[il + 1] - LAMBDA_PRIME_GRID_DEG[il]
    )

    v00 = _ZODI_FILLED[il, ib]
    v01 = _ZODI_FILLED[il + 1, ib]
    v10 = _ZODI_FILLED[il, ib + 1]
    v11 = _ZODI_FILLED[il + 1, ib + 1]
    mag = (
        (1.0 - wb) * (1.0 - wl) * v00
        + wb * (1.0 - wl) * v10
        + (1.0 - wb) * wl * v01
        + wb * wl * v11
    )
    se_flag = (
        _SE_GRID[il, ib] | _SE_GRID[il + 1, ib]
        | _SE_GRID[il, ib + 1] | _SE_GRID[il + 1, ib + 1]
    )
    mag = mag.reshape(b_arr.shape)
    se_flag = se_flag.reshape(b_arr.shape)
    if scalar:
        return float(mag), bool(se_flag)
    return mag, se_flag


def zodiacal_background_rate(observer_pos_km: Any, target_pos_km: Any, sun_pos_km: Any,
                             zero_rate_e_s: float, pixel_scale_arcsec: float,
                             dark_current_e_per_s_pixel: float = 0.0) -> dict[str, Any]:
    """计算每个观测时刻的黄道光背景及总背景电子率（e-/s/pixel）。

    参数：
      observer_pos_km / target_pos_km / sun_pos_km : 地心 J2000 位置 km，可单点或 (N,3)；
      zero_rate_e_s       : V=0 等星总电子率（observation_model.snr_inputs()[0]）；
      pixel_scale_arcsec  : 像元角尺度（arcsec/pixel）；
      dark_current_e_per_s_pixel : 暗电流（e-/s/pixel），加到总背景中。
    返回字典（数组与输入第一个维度一致）：
      beta_deg, lambda_prime_deg, elongation_deg,
      zodi_mag_arcsec2, zodi_e_per_s_px, background_total_e_per_s_px, se_fallback
    """
    beta, lam_p, elong = ecliptic_los_angles(observer_pos_km, target_pos_km, sun_pos_km)
    m_zodi, se_fallback = interpolate_zodiacal_mag(beta, lam_p)
    m_arr = np.asarray(m_zodi, dtype=float)
    se_arr = np.asarray(se_fallback, dtype=bool)
    zodi_rate = (float(zero_rate_e_s)
                 * np.power(10.0, -0.4 * m_arr)
                 * float(pixel_scale_arcsec) ** 2)
    total = zodi_rate + float(dark_current_e_per_s_pixel)
    return dict(
        beta_deg=np.asarray(beta, dtype=float),
        lambda_prime_deg=np.asarray(lam_p, dtype=float),
        elongation_deg=np.asarray(elong, dtype=float),
        zodi_mag_arcsec2=m_arr,
        zodi_e_per_s_px=np.asarray(zodi_rate, dtype=float),
        background_total_e_per_s_px=np.asarray(total, dtype=float),
        se_fallback=se_arr,
    )


def mag_arcsec2_to_e_per_s_pixel(mag_v_arcsec2: Any, zero_rate_e_s: float,
                                 pixel_scale_arcsec: float) -> np.ndarray:
    """V mag/arcsec^2 表面亮度 → 每像元电子率 e-/s/pixel。"""
    arr = np.asarray(mag_v_arcsec2, dtype=float)
    return (float(zero_rate_e_s) * np.power(10.0, -0.4 * arr)
            * float(pixel_scale_arcsec) ** 2)
