# -*- coding: utf-8 -*-
"""网页版多潜在目标分析的后端核心函数。

包含：
  * 观测轨道 CSV 解析（自动识别 UTC 时间列 / JD / 可选 sidecar meta 兜底）；
  * 目标轨道序列 CSV 解析（每行一个候选目标初始状态，仅需状态）；
  * scan_epochs_fast：与 custom_geometry_analysis.scan_epochs 数学一致，
    但避免了逐历元重复全数组校验/掩码，适合网页端对多个候选目标快速计算。
"""
from __future__ import annotations

import csv
import json
import os
import warnings
from pathlib import Path
from typing import Any, Callable

for _key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_key, "1")

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent

import sys
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))
CODE_PY_DIR = ROOT / "code_py"
if str(CODE_PY_DIR) not in sys.path:
    sys.path.insert(0, str(CODE_PY_DIR))

import custom_geometry_analysis as cga
import target_brightness as tb
import zodiacal_background as zb


# ---------------------------------------------------------------------------
# CSV 解析
# ---------------------------------------------------------------------------
def _norm_col(name: Any) -> str:
    return str(name).strip().lower().replace(" ", "_").replace("-", "_")


def _pick_cols(columns: list[str], candidates: list[str]) -> list[str] | None:
    norm = {_norm_col(c): c for c in columns}
    for names in candidates:
        if all(n in norm for n in names):
            return [norm[n] for n in names]
    return None


def _parse_time_column(series: pd.Series, name: str) -> dict[str, Any] | None:
    """尝试把一列解析成绝对时间；返回 {time_s, epoch_jd_first, utc_start, kind} 或 None。"""
    norm = _norm_col(name)
    s = series.dropna()
    if len(s) == 0:
        return None
    # 1) 数值列：JD 或 Unix 时间戳
    num = pd.to_numeric(series, errors="coerce")
    if float(num.notna().mean()) > 0.99:
        vals = num.to_numpy(dtype=float)
        finite = np.isfinite(vals)
        if not finite.all():
            return None
        vmin, vmax = float(np.nanmin(vals)), float(np.nanmax(vals))
        if norm in ("jd", "time_jd", "juliandate", "julian_date", "epoch_jd") or (
                2_000_000.0 < vmin and vmax < 3_000_000.0):
            t_s = (vals - vals[0]) * 86400.0
            epoch_jd = float(vals[0])
            try:
                from astropy.time import Time
                utc_start = Time(epoch_jd, format="jd", scale="utc").utc.isot
            except Exception:
                utc_start = f"JD {epoch_jd:.6f}"
            return dict(time_s=t_s, epoch_jd_first=epoch_jd, utc_start=str(utc_start),
                        kind="jd", column=name)
        if norm in ("timestamp", "unix", "unix_time", "unix_s") or vmin > 1.0e8:
            # Unix 秒（也允许毫秒若量级 >1e12）
            unit = "ms" if vmax > 1.0e12 else "s"
            dt = pd.to_datetime(vals, unit=unit, utc=True)
            t_s = (dt - dt[0]).total_seconds().to_numpy(dtype=float)
            epoch_jd = _jd_from_timestamp(dt[0])
            return dict(time_s=t_s, epoch_jd_first=epoch_jd,
                        utc_start=dt[0].isoformat().replace("+00:00", "Z"),
                        kind="unix", column=name)
        # 纯数值小量级列（如 time_s）不是绝对时间，继续找其它列
        return None
    # 2) 字符串 UTC 时间列（ISO / STK UTCG / "YYYY-MM-DD HH:MM:SS" 等）
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            dt = pd.to_datetime(series.astype(str), utc=True, format="mixed", errors="coerce")
        if float(dt.notna().mean()) < 0.99:
            return None
        dt = dt.reset_index(drop=True)
        t_s = (dt - dt.iloc[0]).dt.total_seconds().to_numpy(dtype=float)
        epoch_jd = _jd_from_timestamp(dt.iloc[0])
        return dict(time_s=t_s, epoch_jd_first=epoch_jd,
                    utc_start=dt.iloc[0].isoformat().replace("+00:00", "Z"),
                    kind="utc_string", column=name)
    except Exception:
        return None


def _jd_from_timestamp(ts: pd.Timestamp) -> float:
    """UTC pandas Timestamp → 儒略日（UTC scale）。"""
    try:
        from astropy.time import Time
        iso = ts.isoformat().replace("+00:00", "")
        return float(Time(iso, scale="utc").jd)
    except Exception:
        return float(ts.value) / 86400.0e9 + 2440587.5


def _load_sidecar_meta(csv_path: Path) -> dict[str, Any] | None:
    """尝试读取同目录 <stem>_meta.json（项目默认 CSV 的历元信息）。"""
    candidates = [csv_path.with_name(csv_path.stem + "_meta.json"),
                  csv_path.with_suffix(".meta.json")]
    for p in candidates:
        if p.is_file():
            try:
                return json.loads(p.read_text(encoding="utf-8"))
            except Exception:
                pass
    return None


def parse_observer_csv(csv_path: str | Path,
                       fallback_epoch_jd: float | None = None
                       ) -> dict[str, Any]:
    """解析观测轨道 CSV，自动识别 UTC 时间列、观测者状态及可选太阳/月球列。

    支持的 UTC 列名（大小写不敏感）：
      utc, utc_time, utcg, time_utc, datetime, date_time, timestamp, time, epoch_utc,
      jd/time_jd/juliandate（数值儒略日）。
    也支持字符串 ISO / STK UTCG（如 `14 May 2029 00:00:00.000`）。
    若文件只有相对时间 `time_s` 且同目录存在 `*_meta.json`（含 epoch_jd_first），
    或显式给出 fallback_epoch_jd（网页示例数据用），也可运行。
    返回：
      time_s (N,) 相对首点秒数；observer_pos/vel (N,3)；sun_pos/moon_pos (N,3) 或 None；
      epoch_jd_first, utc_start, utc_column, time_source, duration_s, n_samples。
    """
    csv_path = Path(csv_path)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        df = pd.read_csv(csv_path)
    if df.empty:
        raise ValueError("观测轨道 CSV 为空。")
    cols = list(df.columns)

    # --- 观测者状态列 ---
    pos_cols = _pick_cols(cols, [
        ["observer_x", "observer_y", "observer_z"],
        ["obs_x", "obs_y", "obs_z"],
        ["observer_px", "observer_py", "observer_pz"],
        ["rx", "ry", "rz"],
        ["x", "y", "z"],
    ])
    vel_cols = _pick_cols(cols, [
        ["observer_vx", "observer_vy", "observer_vz"],
        ["obs_vx", "obs_vy", "obs_vz"],
        ["observer_vrx", "observer_vry", "observer_vrz"],
        ["vx", "vy", "vz"],
    ])
    if pos_cols is None or vel_cols is None:
        raise ValueError(
            "观测 CSV 缺少状态列。需要 observer_x/y/z、observer_vx/vy/vz，"
            "或 x/y/z、vx/vy/vz（地心 J2000，km、km/s）。当前列：" + ", ".join(map(str, cols))
        )

    # --- 时间/UTC 自动识别 ---
    time_info = None
    search_order: list[str] = []
    priority = ["utc", "utc_time", "time_utc", "utcg", "datetime", "date_time",
                "timestamp", "epoch_utc", "utc_datetime", "time", "date",
                "jd", "time_jd", "juliandate", "julian_date", "epoch_jd"]
    norm_map = {_norm_col(c): c for c in cols}
    for name in priority:
        if name in norm_map and norm_map[name] not in search_order:
            search_order.append(norm_map[name])
    # 其它名字里带 utc/time/date 的列也尝试（排除 time_s 相对秒优先靠后）
    for c in cols:
        nc = _norm_col(c)
        if c not in search_order and nc != "time_s" and any(k in nc for k in ("utc", "time", "date", "epoch", "jd")):
            search_order.append(c)
    for c in search_order:
        info = _parse_time_column(df[c], str(c))
        if info is not None:
            time_info = info
            break
    time_source = ""
    if time_info is None:
        # 相对 time_s + sidecar meta / fallback epoch
        tc = _pick_cols(cols, [["time_s"], ["t_s"], ["elapsed_s"]])
        if tc is None:
            raise ValueError("观测 CSV 未找到 UTC 时间列（如 utc、UTCG、datetime、JD）。")
        t_raw = pd.to_numeric(df[tc[0]], errors="coerce").to_numpy(dtype=float)
        if not np.isfinite(t_raw).all() or len(t_raw) < 3:
            raise ValueError("观测 CSV 的相对时间列无效。")
        meta = _load_sidecar_meta(csv_path)
        epoch = None
        if fallback_epoch_jd is not None:
            epoch = float(fallback_epoch_jd)
            time_source = "meta/sample fallback"
        elif meta is not None and meta.get("epoch_jd_first") is not None:
            epoch = float(meta["epoch_jd_first"])
            time_source = "sidecar meta.json"
        if epoch is None:
            raise ValueError(
                "观测 CSV 中没有可识别的 UTC/datetime/JD 列；"
                "请加入 UTC 时间列（ISO 或 STK UTCG 格式）后重试。"
            )
        time_s = t_raw - float(t_raw[0])
        try:
            from astropy.time import Time
            utc_start = Time(epoch, format="jd", scale="utc").utc.isot
        except Exception:
            utc_start = f"JD {epoch:.6f}"
        time_info = dict(time_s=time_s, epoch_jd_first=epoch, utc_start=str(utc_start),
                         kind="relative+meta", column=tc[0])
    else:
        time_source = f"{time_info['kind']}:{time_info['column']}"

    # 按时间排序、去重
    order = np.argsort(time_info["time_s"], kind="stable")
    t_rel = time_info["time_s"][order]
    keep = np.r_[True, np.diff(t_rel) > 1e-9]
    order = order[keep]
    t_rel = t_rel[keep]
    if len(t_rel) < 10:
        raise ValueError(f"观测 CSV 有效采样点过少（{len(t_rel)} 个），至少需要 10 个。")

    obs_pos = df[pos_cols].to_numpy(dtype=float)[order]
    obs_vel = df[vel_cols].to_numpy(dtype=float)[order]
    for name, arr in (("observer_pos", obs_pos), ("observer_vel", obs_vel)):
        if not np.isfinite(arr).all():
            raise ValueError(f"观测 CSV 的 {name} 含 NaN/inf，请检查数据。")

    # 可选太阳/月球列
    sun_cols = _pick_cols(cols, [["sun_x", "sun_y", "sun_z"]])
    moon_cols = _pick_cols(cols, [["moon_x", "moon_y", "moon_z"]])
    sun_pos = None
    moon_pos = None
    if sun_cols is not None:
        arr = df[sun_cols].to_numpy(dtype=float)[order]
        if np.isfinite(arr).all():
            sun_pos = arr
    if moon_cols is not None:
        arr = df[moon_cols].to_numpy(dtype=float)[order]
        if np.isfinite(arr).all():
            moon_pos = arr

    return dict(
        time_s=t_rel,
        observer_pos=obs_pos,
        observer_vel=obs_vel,
        sun_pos=sun_pos,
        moon_pos=moon_pos,
        epoch_jd_first=float(time_info["epoch_jd_first"]),
        utc_start=str(time_info["utc_start"]),
        utc_column=str(time_info["column"]),
        time_source=time_source,
        duration_s=float(t_rel[-1]),
        n_samples=int(len(t_rel)),
        observer_pos_columns=pos_cols,
        observer_vel_columns=vel_cols,
    )


def parse_target_csv(csv_path: str | Path,
                     max_targets: int = 2000) -> list[dict[str, Any]]:
    """解析目标轨道序列 CSV：每行一个候选目标初始状态 (x,y,z,vx,vy,vz)，不需要时间列。

    支持有无表头；列名可为 x/y/z/vx/vy/vz 或 target_x/...；可选 name/id/label 列作为标签。
    max_targets：最多允许的候选目标数（默认 2000，避免误传 0.1 s 完整轨迹导致海量目标）。
    返回列表：[{index, name, state:[x,y,z,vx,vy,vz]}, ...]。
    """
    csv_path = Path(csv_path)

    def is_number(x: Any) -> bool:
        try:
            float(x)
            return True
        except Exception:
            return False

    # 流式读取并限制行数，避免把 864001 行目标轨迹全部装入内存后逐行当成候选目标
    with open(csv_path, "r", encoding="utf-8-sig", newline="") as f:
        reader = csv.reader(f)
        first = None
        for r in reader:
            if any(str(x).strip() for x in r):
                first = r
                break
        if first is None:
            raise ValueError("目标轨道序列 CSV 为空。")
        has_header = not (len(first) >= 6 and all(is_number(x) for x in first[:6]))
        data_rows: list[list[str]] = [] if has_header else [first]
        max_data = max(1, int(max_targets))
        for r in reader:
            if not any(str(x).strip() for x in r):
                continue
            data_rows.append(r)
            if len(data_rows) > max_data:
                raise ValueError(
                    f"目标 CSV 数据行数超过上限 {max_data} 行。网页程序把每一行当作一个独立的候选目标初始状态；"
                    "若上传的是 0.1 s 间隔的完整目标轨迹，计算量会不可行。请改用候选目标初始状态文件"
                    "（例如 main_detection.m 每隔 6 h 导出一个，24 h 共 4 行），或减少目标序列行数。"
                )

    if has_header:
        header = first
        norm = [_norm_col(h) for h in header]
        candidates = [
            ["x", "y", "z", "vx", "vy", "vz"],
            ["target_x", "target_y", "target_z", "target_vx", "target_vy", "target_vz"],
            ["observer_x", "observer_y", "observer_z", "observer_vx", "observer_vy", "observer_vz"],
            ["px", "py", "pz", "vx", "vy", "vz"],
            ["rx", "ry", "rz", "vx", "vy", "vz"],
        ]
        idx = None
        for names in candidates:
            if all(n in norm for n in names):
                idx = [norm.index(n) for n in names]
                break
        if idx is None:
            # 找数值列：用前若干行判断，取前 6 个数值列
            sample = data_rows[:min(20, len(data_rows))]
            numeric_idx = []
            for j in range(len(header)):
                if all(j < len(r) and is_number(r[j]) for r in sample):
                    numeric_idx.append(j)
            if len(numeric_idx) >= 6:
                idx = numeric_idx[:6]
        if idx is None:
            raise ValueError(
                "目标 CSV 找不到 6 个状态列（x,y,z,vx,vy,vz 或 target_x,...）；"
                "当前表头：" + ", ".join(map(str, header))
            )
        label_idx = None
        for lname in ("name", "id", "label", "target_id", "target_name", "norad_id"):
            if lname in norm:
                label_idx = norm.index(lname)
                break
    else:
        if len(first) < 6:
            raise ValueError("目标 CSV 每行至少需要 6 列：x, y, z, vx, vy, vz。")
        header = []
        idx = [0, 1, 2, 3, 4, 5]
        # 无表头时若第 7 列为非数值，则把它当作名称
        label_idx = 6 if len(first) > 6 and not is_number(first[6]) else None

    if len(data_rows) == 0:
        raise ValueError("目标 CSV 没有候选目标行。")
    targets = []
    for k, r in enumerate(data_rows, start=1):
        if len(r) < max(idx) + 1:
            raise ValueError(f"目标 CSV 第 {k} 行列数不足。")
        try:
            state = [float(r[j]) for j in idx]
        except Exception:
            raise ValueError(f"目标 CSV 第 {k} 行状态列不是数值。")
        if not np.isfinite(state).all():
            raise ValueError(f"目标 CSV 第 {k} 行状态含 NaN/inf。")
        name = None
        if label_idx is not None and len(r) > label_idx and str(r[label_idx]).strip():
            name = str(r[label_idx]).strip()
        targets.append(dict(index=len(targets) + 1,
                            name=name or f"Target #{len(targets) + 1}",
                            state=state))
    if not targets:
        raise ValueError("目标 CSV 中没有有效候选目标。")
    return targets


# ---------------------------------------------------------------------------
# 快速逐历元扫描（与 cga.scan_epochs 公式一致，去掉循环内的全数组重复校验）
# ---------------------------------------------------------------------------
def scan_epochs_fast(time_s: np.ndarray, target_pos: np.ndarray, target_vel: np.ndarray,
                     observer_pos: np.ndarray, observer_vel: np.ndarray, M,
                     fov_arcsec: float | None = None, fov_deg: float | None = None,
                     window_s: float | None = 300.0, mag: float | None = None,
                     sun_pos: np.ndarray | None = None,
                     arhou: float = tb.ARHOU_DEFAULT,
                     aspec: float = tb.ASPEC_DEFAULT,
                     adiff: float = tb.ADIFF_DEFAULT,
                     epoch_step_s: float = 60.0,
                     position_degree: int = 2, skip_data_end: bool = True,
                     max_frames: int | None = None,
                     moon_pos: np.ndarray | None = None,
                     sun_avoid_deg: float = 0.0,
                     earth_avoid_deg: float = 0.0,
                     moon_avoid_deg: float = 0.0,
                     progress_cb: Callable[[int, int], None] | None = None
                     ) -> pd.DataFrame:
    """逐历元扫描（数学公式与 custom_geometry_analysis.scan_epochs 相同，速度更快）。

    max_frames：可选最大帧数上限（正整数；None 表示仅受可见窗口约束）。
    天体规避角约束（0 表示不启用）：
      sun_avoid_deg / earth_avoid_deg / moon_avoid_deg：
      要求当前历元整个可见窗口 [t_i, t_i + t_exit] 内，
      ∠(太阳/地球/月球-观测者-目标) 的所有采样点都严格大于对应规避角；
      不满足的历元仍保留完整无约束指标，仅把 geometry_valid/sun_ok/earth_ok/moon_ok
      置为 False，供绘图叠加虚线与填充、以及统计时筛选有效历元。
    背景噪声：若 sensor_config 的 background.mode == 'zodiacal'，按 STScI/Leinert
      黄道光表逐历元计算太阳夹角/黄道坐标对应的背景电子率（并取可见窗口均值）
      送入曝光/帧数优化；否则使用固定背景+暗电流。
    """
    t = np.asarray(time_s, dtype=float).reshape(-1)
    r_t = np.asarray(target_pos, dtype=float)
    v_t = np.asarray(target_vel, dtype=float)
    r_o = np.asarray(observer_pos, dtype=float)
    v_o = np.asarray(observer_vel, dtype=float)
    n = len(t)
    if r_t.shape != (n, 3) or v_t.shape != (n, 3) or r_o.shape != (n, 3) or v_o.shape != (n, 3):
        raise ValueError("轨迹数组形状应为 (N,3)。")
    if not (np.isfinite(t).all() and np.isfinite(r_t).all() and np.isfinite(v_t).all()
            and np.isfinite(r_o).all() and np.isfinite(v_o).all()):
        raise ValueError("轨迹数组含 NaN/inf。")
    if np.any(np.diff(t) <= 0):
        raise ValueError("时间轴必须严格递增。")
    if position_degree not in (2, 3):
        raise ValueError("position_degree 仅支持 2 或 3。")

    def _check_avoid(name: str, value: float) -> float:
        v = float(value)
        if not np.isfinite(v) or v < 0.0 or v > 180.0:
            raise ValueError(f"{name} 必须在 0–180° 之间（0 表示不启用）。")
        return v

    sun_avoid_deg = _check_avoid("sun_avoid_deg", sun_avoid_deg)
    earth_avoid_deg = _check_avoid("earth_avoid_deg", earth_avoid_deg)
    moon_avoid_deg = _check_avoid("moon_avoid_deg", moon_avoid_deg)

    r_rel = r_t - r_o
    v_rel = v_t - v_o
    dist = np.linalg.norm(r_rel, axis=1)
    if np.any(dist <= 0):
        raise ValueError("观测者与目标存在零距离点。")
    u_los = r_rel / dist[:, None]

    if mag is None:
        if sun_pos is None:
            raise ValueError("mag=None 时必须提供太阳位置 sun_pos。")
        sun_arr = np.asarray(sun_pos, dtype=float)
        if sun_arr.shape != (n, 3) or not np.isfinite(sun_arr).all():
            raise ValueError("sun_pos 形状应为 (N,3) 且有限。")
        bright_all = tb.brightness_series(r_o, r_t, sun_arr,
                                          arhou=arhou, aspec=aspec, adiff=adiff)
        app_mags = np.asarray(bright_all["apparent_mag"], dtype=float)
        phase_all = np.asarray(bright_all["phase_deg"], dtype=float)
        range_all = np.asarray(bright_all["range_km"], dtype=float)
        sun_angle_all = phase_all
    else:
        app_mags = np.full(n, float(mag))
        phase_all = np.full(n, np.nan)
        range_all = dist.copy()
        if sun_pos is not None:
            sun_arr = np.asarray(sun_pos, dtype=float)
            if sun_arr.shape != (n, 3) or not np.isfinite(sun_arr).all():
                raise ValueError("sun_pos 形状应为 (N,3) 且有限。")
            sun_angle_all = np.atleast_1d(np.asarray(
                tb.phase_angle_at_observer_deg(r_o, r_t, sun_arr), dtype=float))
        elif sun_avoid_deg > 0:
            raise ValueError("启用太阳规避角时必须提供太阳位置 sun_pos。")
        else:
            sun_angle_all = np.full(n, np.nan)

    # 地球中心在地心 J2000 原点；观测者→地球方向为 -r_obs。
    earth_angle_all = np.atleast_1d(np.asarray(
        tb.phase_angle_at_observer_deg(r_o, r_t, np.zeros_like(r_o)), dtype=float))
    if moon_pos is not None:
        moon_arr = np.asarray(moon_pos, dtype=float)
        if moon_arr.shape != (n, 3) or not np.isfinite(moon_arr).all():
            raise ValueError("moon_pos 形状应为 (N,3) 且有限。")
        moon_angle_all = np.atleast_1d(np.asarray(
            tb.phase_angle_at_observer_deg(r_o, r_t, moon_arr), dtype=float))
    else:
        if moon_avoid_deg > 0:
            raise ValueError("启用月球规避角时必须提供月球位置 moon_pos。")
        moon_angle_all = np.full(n, np.nan)

    # 背景模式：zodiacal（STScI/Leinert 黄道光表 + 暗电流）或 fixed。
    import sensor_config as sc
    import observation_model as om
    bg_cfg = sc.SENSOR_CONFIG.get("background", {})
    bg_mode = str(bg_cfg.get("mode", "fixed")).strip().lower()
    fixed_bg_total = (float(bg_cfg.get("electron_rate_per_s_pixel", 0.2))
                      + float(sc.SENSOR_CONFIG["detector"]["dark_current_e_per_s_pixel"]))
    bg_data: dict[str, np.ndarray] | None = None
    if bg_mode == "zodiacal":
        if sun_pos is None:
            raise ValueError("启用黄道光背景模式必须提供太阳位置 sun_pos。")
        sun_bg = np.asarray(sun_pos, dtype=float)
        if sun_bg.shape != (n, 3) or not np.isfinite(sun_bg).all():
            raise ValueError("黄道光背景计算需要形状 (N,3) 且有限的 sun_pos。")
        zero_rate_e_s, _, pixel_rad_bg = om.snr_inputs()
        pixel_scale_arcsec = float(pixel_rad_bg) * zb.ARCSEC_PER_RAD
        dark_current = float(sc.SENSOR_CONFIG["detector"]["dark_current_e_per_s_pixel"])
        bg_data = zb.zodiacal_background_rate(
            r_o, r_t, sun_bg,
            zero_rate_e_s=zero_rate_e_s,
            pixel_scale_arcsec=pixel_scale_arcsec,
            dark_current_e_per_s_pixel=dark_current,
        )

    def _window_min_angle(angle_all: np.ndarray, i0: int, horizon_s: float) -> float:
        """区间 [t[i0], t[i0]+horizon_s] 内所有采样点的最小夹角（deg）。"""
        t_end = float(t[i0]) + max(0.0, float(horizon_s))
        hi = int(np.searchsorted(t, t_end, side="right"))
        hi = max(i0 + 1, min(hi, n))
        vals = np.asarray(angle_all[i0:hi], dtype=float)
        finite = vals[np.isfinite(vals)]
        if finite.size == 0:
            return float("nan")
        return float(np.min(finite))

    if fov_deg is not None:
        fov = float(fov_deg) * 3600.0
    elif fov_arcsec is not None:
        fov = float(fov_arcsec)
    else:
        fov = float(M.FOV)
    if epoch_step_s <= 0:
        raise ValueError("epoch_step_s 必须为正。")
    epoch_times = np.arange(t[0], t[-1] + 1e-9, float(epoch_step_s))
    if window_s is not None and float(window_s) > 0:
        wsec = float(window_s)
        t_tol = 1e-9 * max(1.0, abs(float(t[-1])))
        epoch_times = epoch_times[(epoch_times >= t[0] + wsec - t_tol)
                                  & (epoch_times <= t[-1] - wsec + t_tol)]
    right = np.clip(np.searchsorted(t, epoch_times, side="left"), 0, n - 1)
    left = np.clip(right - 1, 0, n - 1)
    nearest = np.where(np.abs(t[left] - epoch_times) <= np.abs(t[right] - epoch_times), left, right)
    indices = np.unique(nearest[nearest < n - 1]).astype(int)
    if len(indices) == 0:
        raise ValueError("按拟合窗口/步长限制后没有可扫描历元，请减小 window_s 或 epoch_step_s。")

    n_epochs = len(indices)
    rows: list[dict[str, Any]] = []
    for k, i in enumerate(indices):
        i = int(i)
        s0 = float(t[i])
        if window_s is not None and float(window_s) > 0:
            lo = int(np.searchsorted(t, s0 - float(window_s) - 1e-12, side="left"))
            hi = int(np.searchsorted(t, s0 + float(window_s) + 1e-12, side="right"))
        else:
            lo, hi = 0, n
        tau = t[lo:hi] - s0
        if len(tau) <= 1 + position_degree + 1:
            if progress_cb:
                progress_cb(k + 1, n_epochs)
            continue
        try:
            rr = r_rel[lo:hi]
            vv = v_rel[lo:hi]
            coef_r = np.polynomial.polynomial.polyfit(tau, rr, position_degree)
            coef_v = np.polynomial.polynomial.polyfit(tau, vv, 1)
            fit = dict(r_rel0_km=coef_r[0], v_rel0_km_s=coef_v[0], a_rel_km_s2=coef_v[1])
            motion = cga.compute_image_motion(fit)
            t_exit, reason = cga._fast_projection_from_index(t, u_los, i, M, fov)
            if t_exit <= 0:
                if progress_cb:
                    progress_cb(k + 1, n_epochs)
                continue
            mag_i = float(app_mags[i])
            if not np.isfinite(mag_i):
                if progress_cb:
                    progress_cb(k + 1, n_epochs)
                continue

            # 天体规避角约束：校验整个可见窗口 [t_i, t_i + t_exit] 的所有采样点。
            sun_start = float(sun_angle_all[i]) if np.isfinite(sun_angle_all[i]) else float("nan")
            earth_start = float(earth_angle_all[i]) if np.isfinite(earth_angle_all[i]) else float("nan")
            moon_start = float(moon_angle_all[i]) if np.isfinite(moon_angle_all[i]) else float("nan")
            sun_min = _window_min_angle(sun_angle_all, i, t_exit)
            earth_min = _window_min_angle(earth_angle_all, i, t_exit)
            moon_min = _window_min_angle(moon_angle_all, i, t_exit)
            violations: list[str] = []
            if sun_avoid_deg > 0 and (not np.isfinite(sun_min) or sun_min <= sun_avoid_deg):
                violations.append("sun")
            if earth_avoid_deg > 0 and (not np.isfinite(earth_min) or earth_min <= earth_avoid_deg):
                violations.append("earth")
            if moon_avoid_deg > 0 and (not np.isfinite(moon_min) or moon_min <= moon_avoid_deg):
                violations.append("moon")
            geometry_valid = len(violations) == 0

            # 黄道光背景：取该历元整个可见窗口 [t_i, t_i+t_exit] 内总背景电子率的均值
            # （每帧曝光优化使用该代表背景值）；同时保留起点黄道坐标/表面亮度供核查。
            if bg_data is not None:
                hi_bg = int(np.searchsorted(t, s0 + float(t_exit), side="right"))
                hi_bg = max(i + 1, min(hi_bg, n))
                bg_used = float(np.mean(bg_data["background_total_e_per_s_px"][i:hi_bg]))
                zodi_mag_start = float(bg_data["zodi_mag_arcsec2"][i])
                zodi_rate_start = float(bg_data["zodi_e_per_s_px"][i])
                zodi_beta = float(bg_data["beta_deg"][i])
                zodi_lambda_prime = float(bg_data["lambda_prime_deg"][i])
                zodi_elong = float(bg_data["elongation_deg"][i])
                zodi_se_fallback = bool(np.any(bg_data["se_fallback"][i:hi_bg]))
                background_col = bg_used
            else:
                bg_used = None
                zodi_mag_start = float("nan")
                zodi_rate_start = float("nan")
                zodi_beta = float("nan")
                zodi_lambda_prime = float("nan")
                zodi_elong = float("nan")
                zodi_se_fallback = False
                background_col = fixed_bg_total

            row = dict(
                epoch_time_s=s0, epoch_h=(s0 - t[0]) / 3600.0,
                t_exit_s=float(t_exit), exit_reason=reason,
                omega_x_arcsec_s=float(motion["omega_arcsec_s"][0]),
                omega_y_arcsec_s=float(motion["omega_arcsec_s"][1]),
                alpha_x_arcsec_s2=float(motion["alpha_arcsec_s2"][0]),
                alpha_y_arcsec_s2=float(motion["alpha_arcsec_s2"][1]),
                sun_phase_deg=sun_start, earth_angle_deg=earth_start, moon_angle_deg=moon_start,
                sun_angle_min_deg=sun_min, earth_angle_min_deg=earth_min,
                moon_angle_min_deg=moon_min,
                zodi_beta_deg=zodi_beta, zodi_lambda_prime_deg=zodi_lambda_prime,
                zodi_elongation_deg=zodi_elong, zodi_mag_arcsec2=zodi_mag_start,
                zodi_e_s_px=zodi_rate_start, background_e_s_px=background_col,
                zodi_se_fallback=zodi_se_fallback,
                geometry_valid=bool(geometry_valid),
                sun_ok=bool("sun" not in violations),
                earth_ok=bool("earth" not in violations),
                moon_ok=bool("moon" not in violations),
                avoid_violation=",".join(violations),
            )

            # 所有历元都完整计算无约束指标（不置 NaN）；规避约束仅通过上面的布尔列/角度列
            # 供绘图叠加虚线与填充并在摘要统计时筛选有效历元。
            opt = cga.optimize_arc_observation(motion, M, t_exit, mag=mag_i,
                                               max_frames=max_frames,
                                               background_e_per_s_pixel=bg_used)
            flux_ratio = float(10.0 ** (-0.4 * (mag_i - 18.0)))
            snr_v18 = float(opt["best_snr"] / flux_ratio)
            m_lim = float(cga.limiting_magnitude(snr_v18, threshold=cga.LIMITING_SNR_THRESHOLD,
                                                 reference_mag=float(M.M)))
            row.update(dict(
                exposure_s=opt["exposure_s"], frame_period_s=opt["frame_period_s"],
                frame_count=opt["frame_count"], T_peak_s=opt["T_peak_s"],
                T_best_s=opt["T_best_s"], elapsed_s=opt["elapsed_s"],
                best_snr=opt["best_snr"], visibility_limited=opt["visibility_limited"],
                frame_limited=bool(opt.get("frame_limited", False)),
                exposure_method=opt["exposure_method"],
                t_exp_unconstrained_s=opt["unconstrained"]["exposure_s"],
                T_peak_unconstrained_s=opt["unconstrained"]["T_peak_s"],
                range_km=float(range_all[i]),
                app_mag=mag_i, flux_ratio_vs_18=flux_ratio,
                snr_best_v18=snr_v18, m_lim=m_lim,
            ))
            rows.append(row)
        except ValueError:
            pass
        if progress_cb:
            progress_cb(k + 1, n_epochs)
    df = pd.DataFrame(rows)
    if not df.empty and skip_data_end:
        fov_rows = df["exit_reason"] == "fov_exit"
        if fov_rows.any():
            df = df.loc[fov_rows].reset_index(drop=True)
    return df
