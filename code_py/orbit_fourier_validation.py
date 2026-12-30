"""从 MATLAB 单周期星历拟合 Fourier 级数，并验证指定历元的像面运动。

文件作用
--------
本模块是“星历/轨道状态 → 惯性系位置速度加速度 → 像面角速度与角加速度”的
基础几何库，被 observation_model.py 与 application/model.py 引用，也可独立运行：
    python orbit_fourier_validation.py ../code_stk/orbit_batch_output/DRO_2D
    python orbit_fourier_validation.py ../code_stk/orbit_batch_output/DRO_2D --harmonics 60
输入（批次目录）：
  * epoch_transform.json：MCEMR（月心旋转系）→ Earth/J2000 的旋转矩阵 R、Rdot、
    Rddot、原点位置/速度/加速度、mu、LU、TU（由 MATLAB Main_EM.m 通过 STK 导出）；
  * states_j2000.csv：MATLAB 导出的各轨道各相位地心 J2000 位置/速度快照；
  * 各 .e 星历文件：月心 MCEMR 单周期时间-位置-速度。
输出（默认 批次目录/fourier_validation/）：
  phase_validation.csv（逐相位 ω、α 的 Fourier 拟合值与参考值及误差）；
  orbit_validation_summary.csv（逐轨道 RMS/最大值汇总）。
Fourier 方法（论文附录 A.1）：对等间隔单周期采样去掉重复末点后做 rfft，
  截断到指定谐波阶数（默认最高支持阶数），在频域乘以 (2π i k /P) 与平方得到
  速度与加速度，再 irfft 回时域；对偶数采样网格最高频率导数节点取零（余弦项）。
关键语法
--------
  * @dataclass(frozen=True) + classmethod read()：类型安全的配置对象构造与校验；
  * np.fft.rfft / irfft：实数 FFT（只算非负频率），频域微分；
  * np.loadtxt(..., ndmin=2)：至少二维数组，便于统一索引；
  * itertools.groupby：按 (orbit_family, orbit_row) 顺序分组处理 CSV；
  * argparse：命令行参数（位置目录、--output-dir、--harmonics、--observer 9 个值）；
  * TemporaryDirectory(dir=output) + Path.replace：写完临时文件再原子替换；
  * csv.writer 分阶段写出逐相位/逐轨道表，strict=True 的 zip 校验长度一致。
"""

from __future__ import annotations

import argparse
import csv
import json
from dataclasses import dataclass
from itertools import groupby
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np


STATE_FIELDS = ("x_km", "y_km", "z_km", "vx_km_s", "vy_km_s", "vz_km_s")
ANGULAR_FIELDS = (
    "omega_x_rad_s", "omega_y_rad_s",
    "alpha_x_rad_s2", "alpha_y_rad_s2",
)
ERROR_FIELDS = (
    "position_error_km", "velocity_error_km_s", "acceleration_error_km_s2",
    "omega_error_rad_s", "alpha_error_rad_s2",
)
PHASE_FIELDS = (
    "orbit_family", "orbit_row", "phase_index", "phase_time_s", "phase_rad",
    "epoch_utcg", *STATE_FIELDS, "ax_km_s2", "ay_km_s2", "az_km_s2",
    "range_km", *ANGULAR_FIELDS, *(f"reference_{name}" for name in ANGULAR_FIELDS),
    *ERROR_FIELDS,
)
SUMMARY_FIELDS = (
    "orbit_family", "orbit_row", "phase_count", "harmonics",
    "closure_position_km", "closure_velocity_km_s",
    "snapshot_position_error_max_km", "snapshot_velocity_error_max_km_s",
    *(f"rms_{name}" for name in ERROR_FIELDS),
    *(f"max_{name}" for name in ERROR_FIELDS),
)


@dataclass(frozen=True)
class EpochTransform:
    """月心旋转系 MCEMR → 地心 J2000 的历元变换（含一、二阶时间导数）。

    字段：epoch 历元字符串；rotation/rotation_rate/rotation_acceleration（3×3，1/s，1/s²）；
      origin_position/velocity/acceleration（地心相对月球位置的 km、km/s、km/s²）；
      mu 质量参数；distance_unit 距离单位 LU（km）；time_unit 时间单位 TU（s）。
    """

    epoch: str
    rotation: np.ndarray
    rotation_rate: np.ndarray
    rotation_acceleration: np.ndarray
    origin_position: np.ndarray
    origin_velocity: np.ndarray
    origin_acceleration: np.ndarray
    mu: float
    distance_unit: float
    time_unit: float

    @classmethod
    def read(cls, path: Path) -> EpochTransform:
        """从 epoch_transform.json 读取并严格校验坐标变换。

        参数：path JSON 文件路径。返回：EpochTransform 实例。
        校验：源/目标必须为 Moon/MCEMR → Earth/J2000；所有数组形状与有限性；
          R 正交且行列式为正；0<mu<1、LU>0、TU>0。
        关键语法：@classmethod 以 cls(...) 构造；tuple(...) 与固定元组比较检查坐标系。
        """
        with path.open(encoding="utf-8-sig") as stream:
            data = json.load(stream)
        frames = tuple(data[key] for key in (
            "source_frame", "source_center", "target_frame", "target_center"
        ))
        if frames != ("MCEMR", "Moon", "J2000", "Earth"):
            raise ValueError(f"坐标变换应为 Moon/MCEMR → Earth/J2000：{frames}")

        def read_array(key: str, shape: tuple[int, ...]) -> np.ndarray:
            """嵌套辅助：读取 JSON 字段并校验为一维/二维指定形状的有限浮点数组，否则报错。"""
            array = np.asarray(data[key], dtype=float)
            if array.shape != shape or not np.all(np.isfinite(array)):
                raise ValueError(f"坐标变换字段 {key} 的尺寸或数值无效。")
            return array

        rotation = read_array("rotation", (3, 3))
        if (np.linalg.norm(rotation.T @ rotation - np.eye(3)) > 1e-8
                or np.linalg.det(rotation) <= 0):
            raise ValueError("坐标变换中的旋转矩阵无效。")
        mu, lu, tu = (float(data[name]) for name in ("mu", "distance_unit_km", "time_unit_s"))
        if not (np.isfinite([mu, lu, tu]).all() and 0 < mu < 1 and lu > 0 and tu > 0):
            raise ValueError("三体质量参数、距离单位或时间单位无效。")
        return cls(
            data["epoch_utcg"], rotation, read_array("rotation_rate_per_s", (3, 3)),
            read_array("rotation_acceleration_per_s2", (3, 3)),
            read_array("origin_position_km", (3,)), read_array("origin_velocity_km_s", (3,)),
            read_array("origin_acceleration_km_s2", (3,)), mu, lu, tu,
        )

    @property
    def moon_x_km(self) -> float:
        """属性：月球在质心旋转系中的 x 坐标对应物理距离 (1-mu)·LU（km）。

        用途：Fourier 拟合在质心旋转系进行，而 STK 的 MCEMR 以月心为原点，
          两者同轴纯平移，故把质心位置减去 [moon_x_km,0,0] 即得月心系坐标。
        """
        return (1 - self.mu) * self.distance_unit

    def to_j2000(
        self, barycentric_position: np.ndarray, velocity: np.ndarray, acceleration: np.ndarray
    ) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        # Fourier 拟合使用地月质心旋转系，STK 变换的输入为同轴的月心旋转系。
        """把质心旋转系的状态及其时间导数转换到地心 J2000。

        参数：barycentric_position/velocity/acceleration：质心旋转系位置(km)、速度(km/s)、
          加速度(km/s²)（可由动力学方程或 Fourier 拟合给出）。
        返回：(position, velocity, acceleration)，单位 km、km/s、km/s²。
        公式（附录式 A.10–A.12）：
          先平移至月心 p=x-[moon_x_km,0,0]，
          r=R·p+origin_p；v=R·v_p+Rdot·p+origin_v；
          a=R·a_p+2·Rdot·v_p+Rddot·p+origin_a（科氏/牵连加速度项 2Rdot·v_p）。
        关键语法：向量采用行向量约定，故右乘 R.T（等价于 R·列向量）。
        """
        position = barycentric_position - [self.moon_x_km, 0, 0]
        return (
            position @ self.rotation.T + self.origin_position,
            velocity @ self.rotation.T + position @ self.rotation_rate.T + self.origin_velocity,
            acceleration @ self.rotation.T + 2 * (velocity @ self.rotation_rate.T)
            + position @ self.rotation_acceleration.T + self.origin_acceleration,
        )


def read_ephemeris(path: Path) -> np.ndarray:
    """读取 MCEMR 单周期星历文件（.e，STK 文本格式）。

    参数：path 星历文件路径。返回：形状 (n,7) 数组 [time_s, x,y,z(km), vx,vy,vz(km/s)]。
    校验：头信息必须含 CentralBody Moon、CoordinateSystem MCEMR、DistanceUnit Kilometers；
      至少 7 个有限样本；时间从 0 开始且等间隔。
    关键语法：逐行读取定位 "EphemerisTimePosVel" 与 "END Ephemeris" 标记；
      np.loadtxt(..., ndmin=2) 读取数值块。
    """
    with path.open(encoding="utf-8-sig") as stream:
        headers = [line.strip() for line in stream if line.strip()]
    start = headers.index("EphemerisTimePosVel")
    header = [line.split() for line in headers[:start]]
    if not all(field in header for field in (
        ["CentralBody", "Moon"], ["CoordinateSystem", "AWB", "MCEMR", "CentralBody/Moon"],
        ["DistanceUnit", "Kilometers"],
    )):
        raise ValueError(f"星历必须采用月心 MCEMR，距离单位为 km：{path}")
    data = np.loadtxt(headers[start + 1:headers.index("END Ephemeris")], ndmin=2)
    if data.shape[1] != 7 or len(data) < 7 or not np.isfinite(data).all():
        raise ValueError(f"星历应包含至少 7 个有限的时间及六维状态样本：{path}")
    time = data[:, 0]
    if time[0] != 0 or time[-1] <= 0 or not np.allclose(
        time, np.linspace(0, time[-1], len(time)), rtol=2e-12, atol=1e-8
    ):
        raise ValueError(f"Fourier 拟合要求从零开始的等间隔单周期采样：{path}")
    return data


def fourier_states(
    positions: np.ndarray, period_s: float, harmonics: int | None
) -> tuple[np.ndarray, np.ndarray, np.ndarray, int]:
    """用 Fourier 级数拟合单周期位置并解析求导得到速度与加速度。

    参数：
      positions : (n+1, 3) 单周期位置采样（首尾相同时刻，均含端点）。
      period_s  : 轨道周期（s）。
      harmonics : 保留的最高谐波阶数；None 表示使用采样网格支持的最高阶 n//2。
    返回：(position, velocity, acceleration, order)：三者均 (n+1,3)，首尾闭合。
    实现：
      * sample_count=n；spectrum=rfft(positions[:-1]) 去掉重复末点；
      * 阶数 order=min(harmonics, n//2)；把 spectrum[order+1:] 置 0 截断；
      * 频域乘 (2jπk/P) 与平方，irfft 回时域并补回首点。
    关键语法：np.fft.rfft(..., axis=0) 沿时间轴；频谱整形后用广播乘。
    """
    sample_count = len(positions) - 1
    max_order = sample_count // 2
    order = max_order if harmonics is None else min(harmonics, max_order)
    spectrum = np.fft.rfft(positions[:-1], axis=0)
    spectrum[order + 1:] = 0
    # 对偶数采样网格，最高频率用余弦项表示，其一阶导数在采样节点处为零。
    derivative = (2j * np.pi * np.arange(len(spectrum)) / period_s)[:, None]
    states = []
    for coefficients in (spectrum, spectrum * derivative, spectrum * derivative**2):
        values = np.fft.irfft(coefficients, n=sample_count, axis=0)
        states.append(np.vstack((values, values[:1])))
    position, velocity, acceleration = states
    return position, velocity, acceleration, order


def cr3bp_acceleration(
    position: np.ndarray, velocity: np.ndarray, transform: EpochTransform
) -> np.ndarray:
    """按 MATLAB fun_crtbp_.m 的旋转系动力学与 Fourier 导数交叉校验加速度。

    参数：
      position : 质心旋转系位置（km），形状 (n,3)；velocity 速度（km/s）。
      transform : 提供 LU、TU、mu 的 EpochTransform。
    返回：旋转系加速度（km/s²），形状 (n,3)。
    公式：r=p/LU，v=v·TU/LU；地球在 [-mu,0,0]、月球在 [1-mu,0,0]；
      a = 引力项（地球+月球，含三次方） + 离心加速 + 科氏项 [2vy, -2vx, 0]。
    关键语法：np.linalg.norm(..., axis=1, keepdims=True)**3 按行求模并保持广播维。
    """
    lu, tu, mu = transform.distance_unit, transform.time_unit, transform.mu
    r = position / lu
    v = velocity * (tu / lu)
    earth = r + [mu, 0, 0]
    moon = r - [1 - mu, 0, 0]
    acceleration = -(1 - mu) * earth / np.linalg.norm(earth, axis=1, keepdims=True)**3
    acceleration -= mu * moon / np.linalg.norm(moon, axis=1, keepdims=True)**3
    acceleration[:, :2] += r[:, :2]
    acceleration[:, 0] += 2 * v[:, 1]
    acceleration[:, 1] -= 2 * v[:, 0]
    return acceleration * lu / tu**2


def image_plane_motion(
    state: tuple[np.ndarray, np.ndarray, np.ndarray], observer: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """论文式（2）（3）：在中心时刻视线切平面（局部像面）上投影视线导数。

    参数：
      state    : 三元组 (position, velocity, acceleration)，各 (N,3) 地心惯性系状态（km、km/s、km/s²）。
      observer : 同样三元组的观测者状态，形状可按广播匹配（如 (3,3)）。
    返回：
      (distance, motion)：
        distance : (N,) 目标相对观测者的距离 d（km，须 >0）；
        motion   : (N,4) [ωx, ωy, αx, αy]，角速度 rad/s、角加速度 rad/s²。
    公式：
      r=state-observer，d=|r|，u=r/d；
      像面轴：east = normalize(ẑ×u)（若 |u_z|≥0.99 改用 x̂ 避免退化），north = u×east，
      B=[east, north]；
      ω = Bᵀv / d；α = Bᵀa / d - 2(ḋ/d)ω，ḋ = uᵀv（式 2、3）。
    关键语法：
      * np.where((abs(los[:,2])<0.99)[:,None],[0,0,1],[1,0,0]) 向量化退化分支；
      * np.einsum('ij,ij->i', los, velocity) 逐行点积求距离率；
      * np.einsum('nij,nj->ni', basis, velocity) 批量矩阵-向量乘。
    """
    position, velocity, acceleration = (
        values - observer_part for values, observer_part in zip(state, observer, strict=True)
    )
    distance = np.linalg.norm(position, axis=1)
    if np.any(~np.isfinite(distance)) or np.any(distance <= 0):
        raise ValueError("相对距离必须为正且有限，目标与观测者不能重合。")
    los = position / distance[:, None]
    # 像面 x 轴沿惯性 +Z 与视线的叉积，接近极点时选 +X 作为参考方向。
    reference_axis = np.where((np.abs(los[:, 2]) < 0.99)[:, None], [0, 0, 1], [1, 0, 0])
    east = np.cross(reference_axis, los)
    east /= np.linalg.norm(east, axis=1, keepdims=True)
    north = np.cross(los, east)
    basis = np.stack((east, north), axis=1)
    range_rate = np.einsum("ij,ij->i", los, velocity)
    # B^T u = 0，视线二阶导数中沿视线的项投影后为零。
    omega = np.einsum("nij,nj->ni", basis, velocity) / distance[:, None]
    alpha = np.einsum("nij,nj->ni", basis, acceleration) / distance[:, None]
    alpha -= 2 * (range_rate / distance)[:, None] * omega
    return distance, np.column_stack((omega, alpha))


def validate_orbit(
    directory: Path, key: tuple[str, int], rows: list[dict[str, str]],
    transform: EpochTransform, observer: np.ndarray, harmonics: int | None,
    phases, summary,
) -> tuple[int, np.ndarray, np.ndarray]:
    """验证一条轨道的 MATLAB 快照、Fourier 拟合与像面运动。

    参数：
      directory, key  : 批次目录与 (family,row) 键；
      rows            : 该轨道在 states_j2000.csv 中的行字典列表；
      transform       : EpochTransform；observer : (3,3) 观测者状态；
      harmonics       : 谐波阶数或 None；
      phases, summary : 两个 csv.writer（逐相位表与逐轨道摘要表）。
    返回：(len(time), 误差平方和向量, 最大误差向量)，供 run 汇总全局 RMS/最大值。
    步骤：
      1. 读取对应 .e 星历，核对行数、phase_index（1..n）与采样时间；
      2. 原始星历转质心旋转系并加回月球 x 偏移 → 用 CR3BP 方程算加速度 →
         to_j2000 得参考状态；与 MATLAB 快照比对（位置差≤1e-3 km、速度差≤1e-7 km/s）；
      3. fourier_states 得拟合状态 → to_j2000 → image_plane_motion 得 ω、α；
      4. 参考状态（快照位置/速度 + 原积分点加速度）同样求像面运动；
      5. 误差：位置/速度/加速度差向量模、ω 差模、α 差模；写入逐相位 CSV 与摘要。
    关键语法：strict=True 的 zip 保证拟合状态与参考状态长度一致；
      snapshot_difference[:, start:start+3] 切片求三维向量模。
    """
    path = directory / rows[0]["ephemeris_file"].replace("\\", "/")
    ephemeris = read_ephemeris(path)
    if len(rows) != len(ephemeris):
        raise ValueError(f"{key} 的 MATLAB 快照行数与星历采样点数不一致。")
    rows.sort(key=lambda row: int(row["phase_index"]))
    indices = np.array([int(row["phase_index"]) for row in rows])
    time = ephemeris[:, 0]
    if not np.array_equal(indices, np.arange(1, len(time) + 1)) or not np.allclose(
        time, [float(row["phase_time_s"]) for row in rows], rtol=2e-12, atol=1e-8
    ):
        raise ValueError(f"{key} 的快照相位索引或采样时间与星历不一致。")
    if any((row["epoch_utcg"], row["center"], row["frame"], row["ephemeris_file"]) != (
        transform.epoch, "Earth", "J2000", rows[0]["ephemeris_file"]
    ) for row in rows):
        raise ValueError(f"{key} 的快照历元、坐标系或星历文件与输入不一致。")

    position = ephemeris[:, 1:4] + [transform.moon_x_km, 0, 0]
    velocity = ephemeris[:, 4:7]
    raw_acceleration = cr3bp_acceleration(position, velocity, transform)
    raw_j2000 = transform.to_j2000(position, velocity, raw_acceleration)
    matlab = np.array([[float(row[field]) for field in STATE_FIELDS] for row in rows])
    if not np.isfinite(matlab).all():
        raise ValueError(f"{key} 包含非有限的 MATLAB 快照状态。")
    snapshot_difference = np.hstack(raw_j2000[:2]) - matlab
    snapshot_max = [
        np.max(np.linalg.norm(snapshot_difference[:, start:start + 3], axis=1))
        for start in (0, 3)
    ]
    if snapshot_max[0] > 1e-3 or snapshot_max[1] > 1e-7:
        raise ValueError(f"{key} 的原始星历与 MATLAB 快照不一致："
                         f"位置 {snapshot_max[0]:.3g} km，速度 {snapshot_max[1]:.3g} km/s。")

    fitted_position, fitted_velocity, fitted_acceleration, order = fourier_states(
        position, time[-1], harmonics
    )
    fitted = transform.to_j2000(fitted_position, fitted_velocity, fitted_acceleration)
    # MATLAB 快照提供位置和速度；参考加速度由同一原始积分点的动力学给出。
    reference = (matlab[:, :3], matlab[:, 3:], raw_j2000[2])
    distance, angular = image_plane_motion(fitted, observer)
    _, reference_angular = image_plane_motion(reference, observer)
    angular_difference = angular - reference_angular
    errors = np.column_stack((
        *(np.linalg.norm(a - b, axis=1) for a, b in zip(fitted, reference, strict=True)),
        np.linalg.norm(angular_difference[:, :2], axis=1),
        np.linalg.norm(angular_difference[:, 2:], axis=1),
    ))
    phase = 2 * np.pi * time / time[-1]
    output_values = np.column_stack((
        time, phase, *fitted, distance, angular, reference_angular, errors,
    ))
    for index, values in zip(indices, output_values, strict=True):
        phases.writerow((*key, index, *values[:2], transform.epoch, *values[2:]))
    square_sum = np.sum(errors**2, axis=0)
    maximum = np.max(errors, axis=0)
    summary.writerow((
        *key, len(time), order, np.linalg.norm(position[-1] - position[0]),
        np.linalg.norm(velocity[-1] - velocity[0]), *snapshot_max,
        *np.sqrt(square_sum / len(time)), *maximum,
    ))
    return len(time), square_sum, maximum


def run(directory: Path, output: Path, observer: np.ndarray, harmonics: int | None) -> None:
    """批量验证入口：读取批次 states_j2000.csv，跳过失败轨道，输出两个汇总 CSV。

    参数：directory 批次目录；output 输出目录；observer (3,3) 观测者惯性状态；
      harmonics 谐波阶数或 None。
    关键语法：
      * itertools.groupby(csv.DictReader(source), key=orbit_key) 要求同一轨道行连续；
      * TemporaryDirectory(dir=output) 内写临时文件，成功后用 Path.replace 原子改名；
      * 累计 square_sum 与逐元素 maximum，最后给出 RMS 与全局最大值并打印。
    """
    transform = EpochTransform.read(directory / "epoch_transform.json")
    output.mkdir(parents=True, exist_ok=True)
    names = ("phase_validation.csv", "orbit_validation_summary.csv")
    total_phases = total_orbits = skipped = 0
    square_sum = np.zeros(len(ERROR_FIELDS))
    maximum = np.zeros(len(ERROR_FIELDS))
    with TemporaryDirectory(dir=output) as temporary:
        paths = [Path(temporary) / name for name in names]
        with (
            (directory / "states_j2000.csv").open(encoding="utf-8-sig", newline="") as source,
            paths[0].open("w", encoding="utf-8", newline="") as phase_output,
            paths[1].open("w", encoding="utf-8", newline="") as summary_output,
        ):
            def orbit_key(row: dict[str, str]) -> tuple[str, int]:
                """嵌套辅助：从 CSV 行字典提取分组键 (orbit_family, orbit_row 整数)。"""
                return row["orbit_family"], int(row["orbit_row"])

            phases = csv.writer(phase_output)
            summary = csv.writer(summary_output)
            phases.writerow(PHASE_FIELDS)
            summary.writerow(SUMMARY_FIELDS)
            for key, group in groupby(csv.DictReader(source), key=orbit_key):
                rows = list(group)
                if any(row["status"] != "ok" for row in rows):
                    skipped += 1
                    continue
                n, orbit_square_sum, orbit_maximum = validate_orbit(
                    directory, key, rows, transform, observer, harmonics, phases, summary
                )
                total_phases += n
                total_orbits += 1
                square_sum += orbit_square_sum
                maximum = np.maximum(maximum, orbit_maximum)
        if not total_phases:
            raise ValueError("没有可验证的 MATLAB 快照。请先在 MATLAB 中启用 ExportJ2000。")
        for path in paths:
            path.replace(output / path.name)
    print(f"已验证 {total_orbits} 条轨道、{total_phases} 个相位点；跳过 {skipped} 条未成功导出的轨道。")
    for name, rms, peak in zip(ERROR_FIELDS, np.sqrt(square_sum / total_phases), maximum, strict=True):
        print(f"{name}: RMS={rms:.6g}, max={peak:.6g}")
    print(f"结果目录：{output.resolve()}")


def main() -> None:
    """命令行入口：解析 batch_directory、--output-dir、--harmonics、--observer。

    关键语法：argparse.ArgumentParser；nargs=9 + type=float 接收观测者 9 分量；
      np.asarray(args.observer).reshape(3,3) 组织为 (位置,速度,加速度) 三行；
      if args.harmonics is not None and args.harmonics < 1: parser.error(...) 参数校验。
    """
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("batch_directory", type=Path, help="包含 MATLAB 汇总 CSV 和坐标变换的目录")
    parser.add_argument("--output-dir", type=Path, help="默认写入批次目录下的 fourier_validation")
    parser.add_argument("--harmonics", type=int, help="Fourier 保留阶数，默认使用采样网格支持的最高阶数")
    parser.add_argument("--observer", type=float, nargs=9, default=[0.0] * 9,
                        help="地心 J2000 的 x y z vx vy vz ax ay az（km、km/s、km/s^2）")
    args = parser.parse_args()
    if args.harmonics is not None and args.harmonics < 1:
        parser.error("Fourier 阶数必须为正。")
    if not np.isfinite(args.observer).all():
        parser.error("观测者状态必须为有限数值。")
    run(args.batch_directory, args.output_dir or args.batch_directory / "fourier_validation",
        np.asarray(args.observer).reshape(3, 3), args.harmonics)


if __name__ == "__main__":
    main()
