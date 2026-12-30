"""轨道族观测实验（NRHO 远月点/近月点）的观测级配置，与 sensor_config.py 配合。

文件作用
--------
OBSERVATION_CONFIG 提供与具体传感器无关的观测约定：
  reference_magnitude_v : 参考视星等 V=18（单帧 SNR 归一化与极限星等换算的基准）；
  readout_dead_time_s   : 未指定实测帧周期时，每帧曝光后的非重叠读出死区 1.0 s；
  zero_magnitude_flux_density_jy : V 波段零等星流量密度 3640 Jy（用于光子通量换算）。
被 observation_model.snr_inputs 与 application/model.py 读取。
注意：本文件只有数据字典，没有函数；“重要语法”即字典读取与单位约定。
"""

OBSERVATION_CONFIG = {
    "reference_magnitude_v": 18.0,
    # 未指定实测帧周期时，采用的每帧非重叠读出空档（s）。
    "readout_dead_time_s": 1.0,
    "zero_magnitude_flux_density_jy": 3640.0,
}
