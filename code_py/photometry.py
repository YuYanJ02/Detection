"""论文使用的 V 波段光度换算与二级“漫反射—镜面反射混合球”亮度模型。

文件作用
--------
把视星等、波段积分光子通量（ph/m²/s）与能量辐照度（W/m²）三者统一换算，
并提供两种目标亮度入口：
  1. FixedMagnitudeModel：直接给定恒定 V 星等（泛化场景）；
  2. DiffuseSpecularMixedModel：按目标距离与太阳—目标—观测者相位角，
     由 Bond 反照率、等效截面积、漫反射比例计算星等（对应 1 m 混合球基准）。
输出统一为 BrightnessResult（含星等、入瞳辐照度、光子通量及模型细节）。
单位与常数：
  V 波段零点 3640 Jy；Φ_ph,0 = F0·1e-26/h · Δλ/λ_eff（矩形带宽近似）；
  单光子能量 E=h c/λ_eff。
关键语法
--------
  * @dataclass(frozen=True)：不可变数据类，字段类型注解 + 默认值；
  * @property：把派生量写成只读属性（带宽、零等星光子通量、辐照度）；
  * __post_init__：数据类实例化后的参数合法性检查；
  * @dataclass 字段默认值 DEFAULT_V_BAND 是冻结实例，可安全共享；
  * __all__ 明确对外导出符号。
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import cos, isfinite, log10, pi, sin
from typing import Mapping


PLANCK_CONSTANT_J_S = 6.62607015e-34
LIGHT_SPEED_M_S = 299_792_458.0
ASTRONOMICAL_UNIT_M = 1.495978707e11


@dataclass(frozen=True)
class PhotometricBand:
    """波段测光约定（名称、波长上下限、有效波长、零等星流量密度）。

    参数：
      name : 波段名；wavelength_min_m / wavelength_max_m : 波长范围（m）；
      effective_wavelength_m : 有效波长（m）；zero_magnitude_flux_density_jy : 零等星谱流量密度（Jy）。
    约束（__post_init__）：名称非空；0<λmin<λmax；λmin≤λeff≤λmax；流量密度>0。
    """

    name: str
    wavelength_min_m: float
    wavelength_max_m: float
    effective_wavelength_m: float
    zero_magnitude_flux_density_jy: float

    def __post_init__(self) -> None:
        """校验波段参数合法性，不合法时抛出 ValueError（中文错误信息）。"""
        if not self.name.strip():
            raise ValueError("波段名称不能为空。")
        if not 0.0 < self.wavelength_min_m < self.wavelength_max_m:
            raise ValueError("波段上下限必须满足 0 < λ_min < λ_max。")
        if not self.wavelength_min_m <= self.effective_wavelength_m <= self.wavelength_max_m:
            raise ValueError("有效波长必须位于波段上下限之间。")
        if self.zero_magnitude_flux_density_jy <= 0.0:
            raise ValueError("零等星光谱流量密度必须为正数。")

    @property
    def bandwidth_m(self) -> float:
        """属性：矩形近似等效带宽 Δλ=λmax-λmin（m）。"""

        return self.wavelength_max_m - self.wavelength_min_m

    @property
    def zero_magnitude_photon_flux_ph_m2_s(self) -> float:
        """属性：由 3640 Jy 零点换算的 V 波段积分光子通量（ph/m²/s）。

        公式：F0[Jy]×1e-26/h × Δλ/λ_eff（矩形带内谱流量密度恒定近似）。
        """

        return (
            self.zero_magnitude_flux_density_jy
            * 1.0e-26
            / PLANCK_CONSTANT_J_S
            * self.bandwidth_m
            / self.effective_wavelength_m
        )

    @property
    def zero_magnitude_irradiance_w_m2(self) -> float:
        """属性：等效波段积分辐照度（W/m²）=光子通量×h·c/λ_eff。"""

        photon_energy_j = (
            PLANCK_CONSTANT_J_S
            * LIGHT_SPEED_M_S
            / self.effective_wavelength_m
        )
        return self.zero_magnitude_photon_flux_ph_m2_s * photon_energy_j


DEFAULT_V_BAND = PhotometricBand(
    name="Johnson_V_rectangular_approximation",
    wavelength_min_m=506.0e-9,
    wavelength_max_m=594.0e-9,
    effective_wavelength_m=550.0e-9,
    zero_magnitude_flux_density_jy=3640.0,
)


@dataclass(frozen=True)
class BrightnessResult:
    """亮度模型传给电子预算模块的统一结果结构。

    字段：apparent_magnitude（视星等）、entrance_pupil_irradiance_w_m2（入瞳辐照度）、
      entrance_pupil_photon_flux_ph_m2_s（光子通量）、model_level（1=直接星等，2=混合球）、
      model_name、details（详细中间量字典）。
    """

    apparent_magnitude: float
    entrance_pupil_irradiance_w_m2: float
    entrance_pupil_photon_flux_ph_m2_s: float
    model_level: int
    model_name: str
    details: Mapping[str, object] = field(default_factory=dict)


def magnitude_to_photon_flux(
    magnitude: float,
    band: PhotometricBand = DEFAULT_V_BAND,
) -> float:
    """按 Φ=Φ0·10^(-0.4m) 把视星等换算为波段积分光子通量（ph/m²/s）。

    参数：magnitude 视星等（+inf 返回 0）；band 波段（默认 V 波段）。
    关键语法：isfinite 检查；10.0**(-0.4*magnitude)。
    """

    if not isfinite(magnitude):
        if magnitude == float("inf"):
            return 0.0
        raise ValueError("星等必须为有限值或 +inf。")
    return band.zero_magnitude_photon_flux_ph_m2_s * 10.0 ** (-0.4 * magnitude)


def photon_flux_to_magnitude(
    photon_flux_ph_m2_s: float,
    band: PhotometricBand = DEFAULT_V_BAND,
) -> float:
    """把波段积分光子通量反算为视星等：m=-2.5log10(Φ/Φ0)。

    参数：photon_flux_ph_m2_s 非负有限值（0 返回 +inf）；band 波段。
    校验：负值或非有限值抛 ValueError。
    """

    if photon_flux_ph_m2_s < 0.0 or not isfinite(photon_flux_ph_m2_s):
        raise ValueError("光子流量必须为有限的非负数。")
    if photon_flux_ph_m2_s == 0.0:
        return float("inf")
    return -2.5 * log10(
        photon_flux_ph_m2_s / band.zero_magnitude_photon_flux_ph_m2_s
    )


def photon_flux_to_band_irradiance(
    photon_flux_ph_m2_s: float,
    band: PhotometricBand = DEFAULT_V_BAND,
) -> float:
    """用有效波长单光子能量把光子通量换算为等效波段辐照度（W/m²）。"""

    if photon_flux_ph_m2_s < 0.0 or not isfinite(photon_flux_ph_m2_s):
        raise ValueError("光子流量必须为有限的非负数。")
    photon_energy_j = (
        PLANCK_CONSTANT_J_S * LIGHT_SPEED_M_S / band.effective_wavelength_m
    )
    return photon_flux_ph_m2_s * photon_energy_j


def band_irradiance_to_photon_flux(
    irradiance_w_m2: float,
    band: PhotometricBand = DEFAULT_V_BAND,
) -> float:
    """用有效波长单光子能量把辐照度（W/m²）换算为等效光子通量（ph/m²/s）。"""

    if irradiance_w_m2 < 0.0 or not isfinite(irradiance_w_m2):
        raise ValueError("入瞳辐照度必须为有限的非负数。")
    photon_energy_j = (
        PLANCK_CONSTANT_J_S * LIGHT_SPEED_M_S / band.effective_wavelength_m
    )
    return irradiance_w_m2 / photon_energy_j


def magnitude_to_band_irradiance(
    magnitude: float,
    band: PhotometricBand = DEFAULT_V_BAND,
) -> float:
    """组合换算：视星等 → 光子通量 → 等效波段辐照度（W/m²）。"""

    return photon_flux_to_band_irradiance(
        magnitude_to_photon_flux(magnitude, band), band
    )


def band_irradiance_to_magnitude(
    irradiance_w_m2: float,
    band: PhotometricBand = DEFAULT_V_BAND,
) -> float:
    """组合换算：波段辐照度（W/m²）→ 光子通量 → 视星等。"""

    return photon_flux_to_magnitude(
        band_irradiance_to_photon_flux(irradiance_w_m2, band), band
    )


@dataclass(frozen=True)
class FixedMagnitudeModel:
    """泛化场景亮度入口：直接给定恒定 V 星等（model_level=1）。

    字段：apparent_magnitude 视星等；band 波段（默认 V）。
    """

    apparent_magnitude: float
    band: PhotometricBand = DEFAULT_V_BAND

    def evaluate(self) -> BrightnessResult:
        """返回 BrightnessResult：星等不变，换算得到入瞳光子通量与辐照度。"""
        photon_flux = magnitude_to_photon_flux(self.apparent_magnitude, self.band)
        return BrightnessResult(
            apparent_magnitude=self.apparent_magnitude,
            entrance_pupil_irradiance_w_m2=photon_flux_to_band_irradiance(
                photon_flux, self.band
            ),
            entrance_pupil_photon_flux_ph_m2_s=photon_flux,
            model_level=1,
            model_name="直接星等模型",
            details={"band": self.band.name},
        )


def _validate_phase_angle(phase_angle_rad: float) -> None:
    """校验相位角是否位于 [0, π] rad 且有限，否则抛 ValueError。"""
    if not isfinite(phase_angle_rad) or not 0.0 <= phase_angle_rad <= pi:
        raise ValueError("相位角必须位于 [0, π] rad。")


def hejduk_diffuse_phase_function(phase_angle_rad: float) -> float:
    """Hejduk 漫反射球相函数（球面反照率为朗伯体），单位 sr^-1。

    参数：phase_angle_rad 相位角（0..π rad）。
    公式：2/(3π²)·[(π-φ)cosφ + sinφ]。
    """

    _validate_phase_angle(phase_angle_rad)
    phase = phase_angle_rad
    return 2.0 / (3.0 * pi**2) * ((pi - phase) * cos(phase) + sin(phase))


def hejduk_specular_phase_function(phase_angle_rad: float) -> float:
    """Hejduk 镜面反射球相函数，单位 sr^-1：值与相位角无关，恒为 1/(4π)。"""

    _validate_phase_angle(phase_angle_rad)
    return 1.0 / (4.0 * pi)


def hejduk_mixed_phase_function(
    phase_angle_rad: float,
    diffuse_fraction: float,
) -> float:
    """以漫反射比例 β 线性组合漫反射与镜面反射相函数：β·f_diff+(1-β)·f_spec。

    参数：phase_angle_rad 相位角；diffuse_fraction β∈[0,1]（越界抛 ValueError）。
    """

    if not 0.0 <= diffuse_fraction <= 1.0:
        raise ValueError("漫反射比例 beta 必须位于 [0, 1]。")
    return (
        diffuse_fraction * hejduk_diffuse_phase_function(phase_angle_rad)
        + (1.0 - diffuse_fraction)
        * hejduk_specular_phase_function(phase_angle_rad)
    )


@dataclass(frozen=True)
class DiffuseSpecularMixedModel:
    """二级亮度模型：经验“漫反射+镜面反射”混合球（model_level=2）。

    字段：bond_albedo Bond 反照率 (0,1]；cross_section_area_m2 等效截面积 (m²)；
      diffuse_fraction 漫反射比例 β∈[0,1]；solar_apparent_magnitude 太阳视星等（默认 -26.74）；
      band 波段（默认 V）。
    """

    bond_albedo: float
    cross_section_area_m2: float
    diffuse_fraction: float
    solar_apparent_magnitude: float = -26.74
    band: PhotometricBand = DEFAULT_V_BAND

    def __post_init__(self) -> None:
        """校验反照率、截面积、漫反射比例均在物理解范围内。"""
        if not 0.0 < self.bond_albedo <= 1.0:
            raise ValueError("Bond 反照率必须位于 (0, 1]。")
        if self.cross_section_area_m2 <= 0.0:
            raise ValueError("目标等效横截面积必须为正数。")
        if not 0.0 <= self.diffuse_fraction <= 1.0:
            raise ValueError("漫反射比例 beta 必须位于 [0, 1]。")

    def evaluate(
        self,
        range_m: float,
        phase_angle_rad: float,
    ) -> BrightnessResult:
        """按目标距离和相位角计算视星等与光子通量。

        参数：range_m 目标至观测者距离（m，须为有限正数）；phase_angle_rad 相位角（rad）。
        返回：BrightnessResult（model_level=2，details 含两种相函数值与相对流量）。
        公式：relative_flux = A·β·f_mixed(φ)/r²；
          m = m_sun - 2.5·log10(relative_flux)；再由 m 求光子通量与辐照度。
        """

        if range_m <= 0.0 or not isfinite(range_m):
            raise ValueError("目标至观测器距离必须为有限正数。")
        diffuse = hejduk_diffuse_phase_function(phase_angle_rad)
        specular = hejduk_specular_phase_function(phase_angle_rad)
        mixed = hejduk_mixed_phase_function(phase_angle_rad, self.diffuse_fraction)
        relative_flux = (
            self.bond_albedo * self.cross_section_area_m2 * mixed / range_m**2
        )
        magnitude = self.solar_apparent_magnitude - 2.5 * log10(relative_flux)
        photon_flux = magnitude_to_photon_flux(magnitude, self.band)
        return BrightnessResult(
            apparent_magnitude=magnitude,
            entrance_pupil_irradiance_w_m2=photon_flux_to_band_irradiance(
                photon_flux, self.band
            ),
            entrance_pupil_photon_flux_ph_m2_s=photon_flux,
            model_level=2,
            model_name="漫镜混合模型",
            details={
                "band": self.band.name,
                "range_m": range_m,
                "phase_angle_rad": phase_angle_rad,
                "diffuse_fraction_beta": self.diffuse_fraction,
                "diffuse_phase_function_sr_inv": diffuse,
                "specular_phase_function_sr_inv": specular,
                "mixed_phase_function_sr_inv": mixed,
                "relative_flux": relative_flux,
            },
        )


__all__ = [
    "ASTRONOMICAL_UNIT_M",
    "BrightnessResult",
    "DEFAULT_V_BAND",
    "DiffuseSpecularMixedModel",
    "FixedMagnitudeModel",
    "LIGHT_SPEED_M_S",
    "PLANCK_CONSTANT_J_S",
    "PhotometricBand",
    "band_irradiance_to_magnitude",
    "band_irradiance_to_photon_flux",
    "hejduk_diffuse_phase_function",
    "hejduk_mixed_phase_function",
    "hejduk_specular_phase_function",
    "magnitude_to_band_irradiance",
    "magnitude_to_photon_flux",
    "photon_flux_to_band_irradiance",
    "photon_flux_to_magnitude",
]
