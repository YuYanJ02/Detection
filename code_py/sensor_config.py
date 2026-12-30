"""传感器及配套成像系统的统一配置字典（全项目传感器参数的唯一来源）。

文件作用
--------
SENSOR_CONFIG 供 observation_model.py（曝光—积累联合优化）、application/model.py
（CF-IPSA 窗口模型）、photometry.py（光子率与电子预算）等模块读取。
包含五部分：
  detector  : 型号 GSENSE6060，6144×6144、像元 10 µm、读出噪声 4.1 e-、暗电流 0.03 e-/s/px；
  optics    : 口径 0.166 m、焦距 750 mm、透过率 0.70、PSF FWHM（arcsec）与转角；
  band      : V 波段（500–600 nm，有效波长 550 nm，QE=0.71，零点 3640 Jy 见观测配置）；
  pointing  : 曝光内二维指向抖动的标准差（arcsec）及相关系数；
  background: 背景模式与固定兜底值；mode='zodiacal' 时按 STScI/Leinert 黄道光表
              逐历元计算黄道光背景，mode='fixed' 时使用固定 0.20 e-/s/px；
  timing    : 单帧曝光时间（None 表示自动优化）、允许曝光上下限、帧周期、最高帧率。

重要提醒（与定稿论文的关系）
----------------------------
  * 本文件保留的是历史实验默认值：psf_fwhm_major/minor_arcsec = 4.0（旧实验）。
  * 定稿论文表 3 采用 5 像元光学 FWHM：5 × 2.7502″ = 13.751″（主轴=次轴），
    抖动 0.20″。若要复现论文图 8–10 / 表 4–6，请把两个 psf_fwhm_*_arcsec 改为
    13.751（保持两者相等，model.py 有断言要求各向同性、抖动 x=y、相关系数为 0）。
  * 角尺度单位统一为 arcsec、时间 s、电子 e-；模型内部做协方差计算时换算成 rad
    （observation_model.ARCSEC_TO_RAD）。

关键语法
--------
  * SENSOR_CONFIG 是嵌套字典；调用方用“字典名['分组']['键']”读取；
  * None 作为可空配置值，由下游判断是否自动选择曝光/帧周期。
"""

# 暗电流 0.03 为约 -40 C 下的手册曲线估读值。
# 当前配置采用 0.166 m 口径、750 mm 焦距和 4 arcsec PSF。抖动与背景为示例假设。
# 曝光限制 1 ms～60 s 为计算示例约束，需由实际相机设置确认。
SENSOR_CONFIG = {
    "detector": {
        "model": "GSENSE6060",                       # 传感器型号
        "readout_mode": "Standard HG",                # 标准/HDR、HG/LG 等具体工作模式
        "shutter_type": "rolling",                # rolling 或 global
        "adc_bits": 12,                  # ADC 位数，bit
        "pga_gain": 5.6,                  # PGA 增益倍数
        "temperature_c": -40.0,             # 芯片工作温度，摄氏度
        "pixel_pitch_um": 10.0,            # 方形像元边长，um
        "width_pixels": 6144,              # 有效成像列数
        "height_pixels": 6144,             # 有效成像行数
        "read_noise_e": 4.1,              # 单像元单帧读出噪声标准差，e-
        "dark_current_e_per_s_pixel": 0.03, # 工作温度下单像元暗电流，e-/s/pixel
        "conversion_gain_dn_per_e": 0.46,  # 输出转换因子，DN/e-
        "full_well_e": 8500.0,               # 满阱电子数，e-/pixel
        "linear_full_well_e": 8400.0,        # 线性响应范围的电子数上限，e-/pixel
    },
    "optics": {
        "aperture_diameter_m": 0.166,        # 有效入瞳直径，m
        "obscuration_ratio": 0.0,         # 中心遮挡直径/入瞳直径，0～1
        "focal_length_mm": 750.0,           # 有效焦距，mm
        "throughput": 0.7,                # 光学及滤光片总透过率，0～1，不含 QE
        # 未计像元积分、曝光拖尾和平台抖动的 Gaussian 等效 PSF。
        "psf_fwhm_major_arcsec": 5.5,     # PSF 主轴 FWHM，arcsec
        "psf_fwhm_minor_arcsec": 5.5,     # PSF 次轴 FWHM，arcsec
        "psf_angle_deg": 0.0,             # 主轴从局部像面 +x 向 +y 的转角，deg
    },
    "band": {
        "name": "V",                        # 观测波段名称，例如 V
        "wavelength_min_nm": 500.0,         # 波段下限，nm
        "wavelength_max_nm": 600.0,         # 波段上限，nm
        "effective_wavelength_nm": 550.0,   # 有效波长，nm
        # 二选一。宽带模型可用光谱响应曲线，单色/有效波段模型可用标量。
        "quantum_efficiency": 0.71,        # 有效 QE，0～1，需说明光谱加权约定
        "qe_curve_nm_fraction": None,      # [[波长nm, QE(0～1)], ...]
    },
    "pointing": {
        # 曝光内的二维抖动协方差，不含目标轨迹拖尾。
        "jitter_sigma_x_arcsec": 0.2,     # 局部像面 x 方向抖动标准差，arcsec
        "jitter_sigma_y_arcsec": 0.2,     # 局部像面 y 方向抖动标准差，arcsec
        "jitter_correlation_xy": 0.0,     # x、y 抖动相关系数，-1～1
    },
    "background": {
        # zodiacal：网页/逐历元扫描按 STScI ETC (Leinert 1998) 黄道光表逐历元计算；
        # fixed：使用固定值（兼容旧脚本/无几何上下文的调用）。
        "mode": "zodiacal",
        # 已经通过光学系统及 QE 换算的固定兜底背景电子率（不含暗电流和目标信号）。
        "electron_rate_per_s_pixel": 0.2, # e-/s/pixel，不含暗电流和目标信号
    },
    "timing": {
        # 自动优化曝光时可保留 exposure_time_s 为空，并填写设备曝光上下限。
        "exposure_time_s": None,           # 指定单帧曝光时间，s
        "min_exposure_s": 0.001,            # 设备允许的最短曝光时间，s
        "max_exposure_s": 60.0,            # 设备允许的最长曝光时间，s
        "frame_period_s": None,            # 相邻帧曝光起点间隔，s
        "max_frame_rate_fps": 44.0,        # 所选模式和有效阵列下的最高帧率，fps
        "row_time_s": None,                # rolling shutter 相邻物理行曝光起点差，s
    },
}

# 参数换算和论文符号对应关系
# 像元角尺度 alpha_pix = pixel_pitch_um * 1e-3 / focal_length_mm，单位 rad。
# Gaussian PSF 标准差 = FWHM / sqrt(8*ln(2))。
# Sigma_exp = Sigma_PSF + Sigma_jitter + t_exp**2 / 12 * omega @ omega.T。
# 独立 Poisson 电子计数模型中，背景/暗电流的噪声方差率数值等于电子率。
# read_noise_e 对应 sigma_rn；其平方进入单帧噪声方差和 tau_2。
# frame_period_s 是实际采样间隔，需按所选模式的曝光和读出时序确定。
