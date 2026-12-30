"""两套轨道族图共享的观测几何入口与“曝光—积累”联合优化模型。

文件作用
--------
本模块把观测几何（目标/观测者的地心 J2000 状态、像面角速度与角加速度）
与传感器配置、星等亮度模型联系起来，给出对任意曝光时间 t_exp 的解析评价：
  * 静态像元协方差 Σ_static = Σ_PSF + Σ_jitter + (p²/12)I（可选像元积分项）；
  * 含拖尾协方差 Σ(t) = Σ_static + t²/12·ωωᵀ；
  * 曲率指标 κ(t)=αᵀΣ(t)⁻¹α、行列式 detΣ、取整损失 exp(-p²·trΣ⁻¹/48)；
  * 连续近似下消去总积累时长 T 后 SNR² 的对数评分 profile(t)（见函数内公式）；
  * 对 t_exp 做网格+三分法全局优化，并返回最优帧数 N、T_peak、log SNR 等。
主要接口：
  load_nrho_geometry(batch)   读取 MATALB/STK 导出的 epoch_transform.json + observer_state.json；
  snr_inputs()                返回零等星电子率、V=18 电子率、像元角尺度（rad）；
  peak_observation(angular, rate, pixel) 主计算函数，返回 ObservationPeak；
  ObservationPeak             结果 NamedTuple（字段说明见类注释）。
数组约定：angular 形状 (N,4) = [ωx, ωy, αx, αy]（rad/s、rad/s²），
  N 为相位（轨道×相位）数量；函数对 N 个相位同时向量化计算。

关键语法
--------
  * typing.NamedTuple：轻量不可变记录类型，支持属性访问与解包；
  * np.einsum('...i,...ij,...j->...', alpha, inverse, alpha)：批量二次型 αᵀΣ⁻¹α，
    “...”表示任意前导维度（这里是相位数）；
  * np.trace(inv, axis1=-2, axis2=-1)：批量矩阵迹；
  * np.geomspace 网格 + 30 次三分搜索：对数尺度粗搜后局部精化；
  * np.errstate(divide='ignore', invalid='ignore')：屏蔽 log(0)/0/0 警告，
    再用 np.where(kappa>0, value, -inf) 统一处理无效相位。
"""

import json
from typing import NamedTuple

import numpy as np

from observation_atlas_config import OBSERVATION_CONFIG
from orbit_fourier_validation import EpochTransform
from photometry import PhotometricBand
from sensor_config import SENSOR_CONFIG

ARCSEC_TO_RAD = np.pi / (180 * 3600)


class ObservationPeak(NamedTuple):
    """每个字段都是一维数组，元素与输入相位逐一对应（输入 (N,4) 几何）。

    字段：
      exposure_s       : 最优单帧曝光时间 t_exp（s，连续值，已做三分法精化）；
      variance_rad2    : 该曝光下静态+拖尾二维协方差的两个特征值平均？实际为
                         0.5·tr(Σ)（rad²），表征有效 PSF 方差尺度；
      curvature_per_s4 : 曲率指标 κ=αᵀΣ⁻¹α（s^-4，含拖尾与曝光）；
      frame_period_s   : 对应帧周期 Δ（s，含读出空档并受最高帧率约束）；
      t_peak_s         : T_peak=(360/κ)^(1/4)（s，连续近似峰值时长）；
      frame_count      : 最优积累帧数 N（整数数组，由 T³(T+Δ)=360/κ 附近候选选出）；
      log_snr          : 选定 (t_exp,N) 下的预测 ln SNR（自然对数）。
    """

    exposure_s: np.ndarray
    variance_rad2: np.ndarray
    curvature_per_s4: np.ndarray
    frame_period_s: np.ndarray
    t_peak_s: np.ndarray
    frame_count: np.ndarray
    log_snr: np.ndarray


def load_nrho_geometry(batch):
    """读取 MATLAB/STK 导出的参考历元坐标变换与 NRHO 观测者状态。

    参数：
      batch : Path，批次目录，须含 epoch_transform.json 与 observer_state.json。
    返回：
      (transform, observer_data, observer)：
        transform     : EpochTransform 对象（旋转/旋转率/旋转加速度/原点位置等）；
        observer_data : 原始 JSON 字典（含 epoch_utcg、position_km 等）；
        observer      : 形状 (3,3) 观测者状态，三行依次为地心 J2000 位置(km)、
                        速度(km/s)、加速度(km/s²)。
    校验：观测者历元必须与坐标变换历元一致，否则抛 ValueError。
    关键语法：json.loads(path.read_text(encoding="utf-8"))；
      np.array([observer_data[key] for key in (...)]) 按固定键序组织三行状态。
    """
    transform = EpochTransform.read(batch / "epoch_transform.json")
    observer_data = json.loads((batch / "observer_state.json").read_text(encoding="utf-8"))
    if observer_data["epoch_utcg"] != transform.epoch:
        raise ValueError("观测者与坐标变换的历元必须相同。")
    # 三行分别是地心 J2000 位置、速度、加速度，单位为 km、km/s 和 km/s²。
    observer = np.array([observer_data[key] for key in
                         ("position_km", "velocity_km_s", "acceleration_km_s2")])
    return transform, observer_data, observer


def _image_parameters(angular, pixel=None):
    """构造二维静态像元协方差，并分离像面角速度与角加速度。

    参数：
      angular : 形状 (N,4) [ωx, ωy, αx, αy]，单位 rad/s、rad/s²。
      pixel   : 像元角尺度 p（rad）；给定时向协方差加像元积分方差 (p²/12)·I。
    返回：
      static_cov : 形状 (2,2) 静态协方差 Σ_PSF+Σ_jitter(+p²/12·I)，单位 rad²；
      omega      : (N,2) 角速度；
      alpha      : (N,2) 角加速度。

    关键语法：
      * 旋转矩阵 R(θ)=[[cosθ,-sinθ],[sinθ,cosθ]]，Σ_psf=R·diag(σ_major²,σ_minor²)·Rᵀ；
      * fwhm / sqrt(8 ln2) 把 FWHM 转高斯标准差；
      * jitter[0,1]=jitter[1,0]=σxσyρ 构造带相关系数的抖动协方差。
    """
    optics, pointing = SENSOR_CONFIG["optics"], SENSOR_CONFIG["pointing"]
    fwhm = np.array([optics["psf_fwhm_major_arcsec"],
                     optics["psf_fwhm_minor_arcsec"]]) * ARCSEC_TO_RAD
    sigma = fwhm / np.sqrt(8 * np.log(2))
    angle = np.deg2rad(optics["psf_angle_deg"])
    rotate = np.array([[np.cos(angle), -np.sin(angle)],
                       [np.sin(angle), np.cos(angle)]])
    psf = rotate @ np.diag(sigma**2) @ rotate.T
    jitter_sigma = np.array([pointing["jitter_sigma_x_arcsec"],
                             pointing["jitter_sigma_y_arcsec"]]) * ARCSEC_TO_RAD
    jitter = np.diag(jitter_sigma**2)
    jitter[0, 1] = jitter[1, 0] = (np.prod(jitter_sigma)
                                   * pointing["jitter_correlation_xy"])
    static_cov = psf + jitter
    if pixel is not None:
        static_cov = static_cov + (pixel**2 / 12) * np.eye(2)
    return static_cov, angular[:, :2], angular[:, 2:]


def snr_inputs():
    """根据传感器配置计算电子率与像元角尺度（与观测几何、目标距离无关）。

    返回：
      zero_rate : 零等星（V=0）每秒进入探测器的光电子数 e-/s；
      rate18    : V=18 参考星等目标的电子率 e-/s（zero_rate·10^(-0.4·18)）；
      pixel_rad : 像元角尺度 p = pixel_pitch_um×1e-3 / focal_length_mm（rad）。

    公式：收集面积 A=π(D/2)²(1-遮挡比²)；zero_rate = Φ_ph,0·A·throughput·QE；
      Φ_ph,0 由 PhotometricBand 把 3640 Jy 换算成 V 波段积分光子通量（ph/m²/s）。
    关键语法：band_config[...] 嵌套字典读取；PhotometricBand 是不可变 dataclass。
    """
    detector, optics = SENSOR_CONFIG["detector"], SENSOR_CONFIG["optics"]
    band_config = SENSOR_CONFIG["band"]
    band = PhotometricBand(band_config["name"], band_config["wavelength_min_nm"]*1e-9,
                           band_config["wavelength_max_nm"]*1e-9,
                           band_config["effective_wavelength_nm"]*1e-9,
                           OBSERVATION_CONFIG["zero_magnitude_flux_density_jy"])
    # 光子通量乘有效收集面积、透过率和量子效率，变成探测器每秒收集的电子数。
    aperture = np.pi*(optics["aperture_diameter_m"]/2)**2*(1-optics["obscuration_ratio"]**2)
    zero_rate = (band.zero_magnitude_photon_flux_ph_m2_s*aperture
                 *optics["throughput"]*band_config["quantum_efficiency"])
    return (zero_rate, zero_rate*10**(-.4*OBSERVATION_CONFIG["reference_magnitude_v"]),
            detector["pixel_pitch_um"]*1e-3/optics["focal_length_mm"])


def peak_observation(angular, rate, pixel, background_e_per_s_pixel=None):
    """核心计算：给定 N 个相位的像面运动、目标电子率与像元角尺度，求最优曝光/帧数与 SNR。

    参数：
      angular : 形状 (N,4) 像面角速度、角加速度（rad/s、rad/s²）。
      rate    : 目标电子率 e-/s（如 snr_inputs 的 rate18，或按自定义星等缩放）。
      pixel   : 像元角尺度 p（rad）。
      background_e_per_s_pixel : 可选总背景电子率（天空/黄道光+暗电流，e-/s/pixel，
                    单值，对所有相位共用）；None 时回退到 sensor_config 固定背景+暗电流。
    返回：
      ObservationPeak(exposure_s, variance_rad2, curvature_per_s4, frame_period_s,
                      t_peak_s, frame_count, log_snr)。

    模型（论文式 6、18、22、26，消去总时长 T 后的连续曝光优化）：
      1. 帧周期 Δ(t)=max(t+readout, 1/max_fps)，或固定为实测 frame_period_s；
      2. 对候选曝光 t，Σ(t)=Σ_static + t²/12·ωωᵀ；κ(t)=αᵀΣ(t)⁻¹α；
      3. 在峰值处消去 T 后，ln SNR²（相对常数）为
           profile(t)=2ln t - ln(B(t)Δ(t)) - 0.5ln detΣ - 0.25ln κ - p²·trΣ⁻¹/24，
         其中 B(t)=背景电子率×t + 读出噪声方差；
      4. 在 [min_exposure, max_exposure] 的对数网格（97 点）上求全局最大，再对每个
         相位的最佳网格点做 30 步三分搜索，最后与网格解比较取优；
      5. 用最优曝光重算 Σ、κ；T_peak=(360/κ)^{1/4}；
         帧数由 T=(N-1)Δ 的精确驻点 T³(T+Δ)=360/κ 给出：在 floor(T_peak/Δ)+{0,1,2}
         三个整数候选中（至少 1）按增益 0.5lnN - κ[(N-1)Δ]^4/2880 取最大；
      6. ln SNR = (增益 - 损失) + ln(rate·t·p) - 0.5ln(4π·(B(t))·sqrt(detΣ)) - p²·trΣ⁻¹/48。
    关键语法：
      * 内嵌函数 cadence(t) / covariance(t) / profile(t)：利用闭包复用配置；
      * covariance 按 t 的维数（标量、向量、列向量）返回不同广播形状：
        (2,2)、 (N,2,2)、 (N,2,2,2) 以同时支持单个曝光与“曝光×相位”网格；
      * 广播技巧 grid[:,None] 使 profile 输出 (97,N) 矩阵，axis=0 的 argmax 为每相位
        独立选最佳曝光；np.where 组合粗搜/精化结果；assert 与 ValueError 处理空区间。
    """
    static_cov, omega, alpha = _image_parameters(angular, pixel)
    count = len(omega)
    trail = omega[:, :, None] * omega[:, None, :]
    timing, detector = SENSOR_CONFIG["timing"], SENSOR_CONFIG["detector"]
    readout = OBSERVATION_CONFIG["readout_dead_time_s"]
    if background_e_per_s_pixel is None:
        background = (SENSOR_CONFIG["background"]["electron_rate_per_s_pixel"]
                      + detector["dark_current_e_per_s_pixel"])
    else:
        background = float(background_e_per_s_pixel)
        if not np.isfinite(background) or background < 0:
            raise ValueError("background_e_per_s_pixel 必须为非负有限数。")
    read_variance = detector["read_noise_e"]**2
    measured_period = timing["frame_period_s"]
    minimum_period = 1/timing["max_frame_rate_fps"]

    def cadence(t):
        # Δ 是相邻两帧的曝光中心间隔。实测值已经包含读出开销。
        # 缺少实测值时，用曝光加读出空档，并满足最大帧率约束。
        """嵌套函数：由曝光时间 t 计算相邻帧曝光中心间隔 Δ（s）。

        参数：t 标量或数组（s）。返回同形状 Δ。
        规则：若配置了实测 frame_period_s 则全部取该固定值；否则
          Δ=max(t+readout_dead_time_s, 1/max_frame_rate_fps)（曝光+读出与最高帧率二者取大）。
        关键语法：np.full_like(t, measured_period)；np.maximum 数组逐元素取大。
        """
        return (np.maximum(t+readout, minimum_period) if measured_period is None
                else np.full_like(t, measured_period))

    def covariance(t):
        """嵌套函数：计算给定曝光时间的含拖尾协方差 Σ(t)。

        参数：t 标量、形状 (N,) 或 (N,1) 的曝光时间（s）。
        返回：
          t 为标量 → (2,2)；t 为 (N,) → (N,2,2)；t 为 (N,1) → (N,2,2,2)。
        公式：Σ(t)=Σ_static+(t²/12)·ωωᵀ（trail 预先算成 (N,2,2) 的外积）。
        关键语法：(t*t/12)[:,None,None]*trail 按相位广播；flat=t[:,0] 处理列向量输入。
        """
        t = np.asarray(t, dtype=float)
        if t.ndim == 0:
            return static_cov[None] + (t*t/12)*trail
        if t.shape == (count,):
            return static_cov[None] + (t*t/12)[:, None, None]*trail
        flat = t[:, 0] if t.ndim == 2 and t.shape[1] == 1 else t.reshape(-1)
        return static_cov[None, None] + (flat*flat/12)[:, None, None, None]*trail[None]

    def profile(t):
        # 在条件峰值处消去总跨度 T 后，SNR² 与下式成正比：
        # t²/[B(t)Δ]·detΣ^(-1/2)·κ^(-1/4)·exp(-pixel² trΣ⁻¹/24)。
        # Σ 已含像元积分 p²/12；额外指数是整数取整损失 p²/48·trΣ⁻¹
        # （SNR² 中为 p²/24）。
        """嵌套函数：计算对数域的相对 SNR² 评分（已消去峰值总时长 T）。

        参数：t 曝光时间（标量、向量或列向量，可广播到相位数 N）。
        返回：ln SNR²（去掉与 t、N 无关的常数和星等缩放）；κ≤0 的相位返回 -inf。
        公式：2ln t - ln(B(t)·Δ(t)) - 0.5ln detΣ - 0.25ln κ - p²·trΣ⁻¹/24。
        关键语法：
          * np.linalg.inv / np.linalg.det 支持批量 (…,2,2) 矩阵；
          * np.einsum('...i,...ij,...j->...', alpha_b, inverse, alpha_b) 批量计算 κ；
          * np.errstate(divide='ignore', invalid='ignore') 抑制 t=0 或 log 负值的警告；
          * np.where(kappa>0, value, -np.inf) 使 argmax 自动跳过零角加速度相位。
        """
        cov = covariance(t)
        inverse = np.linalg.inv(cov)
        determinant = np.linalg.det(cov)
        alpha_b = alpha if cov.ndim == 3 else alpha[None]
        kappa = np.einsum("...i,...ij,...j->...", alpha_b, inverse, alpha_b)
        trace_inv = np.trace(inverse, axis1=-2, axis2=-1)
        if cov.ndim == 3:
            tt = np.asarray(t, dtype=float)
            if tt.ndim == 0:
                tt = np.full(count, tt)
        else:
            tt = np.asarray(t, dtype=float).reshape(-1, 1)
        with np.errstate(divide="ignore", invalid="ignore"):
            value = (2*np.log(tt)-np.log(background*tt+read_variance)-np.log(cadence(tt))
                     -.5*np.log(determinant)-.25*np.log(kappa)
                     -pixel**2*trace_inv/24)
        return np.where(kappa > 0, value, -np.inf)

    lower, upper = timing["min_exposure_s"], timing["max_exposure_s"]
    if measured_period is not None:
        upper = min(upper, measured_period)
    if not 0 < lower <= upper:
        raise ValueError("曝光与帧周期的可行区间为空。")
    switch = minimum_period-readout
    # 网格含曝光上下限及帧周期转折点。grid[:, None] 加一维后，
    # scores 就是一个「候选曝光 × 相位」矩阵，每列独立选取最佳曝光。
    grid = np.unique(np.r_[np.geomspace(lower, upper, 97),
                           np.clip(switch, lower, upper)])
    scores = profile(grid[:, None])
    best = np.argmax(scores, axis=0)
    left = grid[np.maximum(best-1, 0)]
    right = grid[np.minimum(best+1, len(grid)-1)]
    # 在每列最佳网格点两侧做三分搜索，最后与网格解比较，保留可能的边界解。
    for _ in range(30):
        a, b = (2*left+right)/3, (left+2*right)/3
        prefer_right = profile(a) < profile(b)
        left, right = np.where(prefer_right, a, left), np.where(prefer_right, right, b)
    refined = (left+right)/2
    exposure = np.where(profile(refined) > scores[best, np.arange(len(best))],
                        refined, grid[best])
    cov = covariance(exposure)
    inverse = np.linalg.inv(cov)
    determinant = np.linalg.det(cov)
    kappa = np.einsum("ni,nij,nj->n", alpha, inverse, alpha)
    trace_inv = np.trace(inverse, axis1=-2, axis2=-1)
    variance = .5*np.trace(cov, axis1=-2, axis2=-1)
    period = cadence(exposure)
    noise = background*exposure+read_variance
    peak = np.divide(360.,kappa,out=np.full_like(kappa,np.inf),where=kappa>0)**.25
    if not np.isfinite(peak).all():
        raise ValueError("存在无有限解析峰值的相位，请单独处理零角加速度。")
    # T=(N-1)Δ。连续帧数的精确驻点满足 T³(T+Δ)=360/κ，
    # 且位于 [max(0,T_peak-Δ/4),T_peak]，比较附近整数帧即可。
    base = np.floor(peak/period).astype(np.int64)
    candidates = np.maximum(1, base[None,:]+np.arange(3)[:,None])
    spans = (candidates-1)*period
    improvement = .5*np.log(candidates)-kappa*spans**4/2880
    index = np.argmax(improvement, axis=0)
    columns = np.arange(len(peak))
    count_frames = candidates[index, columns]
    # 将整数帧的积累增益、轨迹损失与单帧光子响应及取整损失合并。
    log_snr = (improvement[index, columns]+np.log(rate*exposure*pixel)
               -.5*np.log(4*np.pi*noise*np.sqrt(determinant))
               -pixel**2*trace_inv/48)
    return ObservationPeak(exposure, variance, kappa, period, peak, count_frames, log_snr)
