"""Shared analysis pipeline for Flask and browser workers."""
from __future__ import annotations

import argparse
import json
import threading
import time
import traceback
import uuid
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
import sys
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

# 复用现有分析模块
from webapp.mcemr import MoonFrame
from webapp import backend_core as bc  # type: ignore  # noqa: E402
import custom_geometry_analysis as cga  # noqa: E402
import orbit_propagation as op  # noqa: E402
import target_brightness as tb  # noqa: E402
import numpy as np  # noqa: E402

WEBAPP_DIR = Path(__file__).resolve().parent
JOBS_DIR = WEBAPP_DIR / "jobs"
JOBS_DIR.mkdir(parents=True, exist_ok=True)

JOBS: dict[str, dict[str, Any]] = {}
JOBS_LOCK = threading.RLock()
COMPUTE_LOCK = threading.Lock()   # 顺序执行分析任务，避免多任务争抢 CPU/内存

def _json_clean(obj: Any) -> Any:
    """递归把 numpy/NaN 转为可 JSON 序列化对象。"""
    if isinstance(obj, dict):
        return {str(k): _json_clean(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [_json_clean(v) for v in obj]
    if isinstance(obj, np.ndarray):
        return _json_clean(obj.tolist())
    if isinstance(obj, (np.floating, np.integer)):
        return _json_clean(obj.item())
    if isinstance(obj, float):
        if not np.isfinite(obj):
            return None
        return obj
    if isinstance(obj, (np.bool_,)):
        return bool(obj)
    if isinstance(obj, Path):
        return str(obj)
    return obj


def _downsample_indices(n: int, max_points: int = 1500) -> np.ndarray:
    if n <= max_points:
        return np.arange(n)
    idx = np.unique(np.linspace(0, n - 1, max_points).astype(int))
    return idx


def _round_list(arr: np.ndarray, ndigits: int = 2) -> list[list[float]]:
    return np.round(np.asarray(arr, float), ndigits).tolist()


def _update_job(job_id: str, **updates: Any) -> None:
    with JOBS_LOCK:
        if job_id in JOBS:
            JOBS[job_id].update(updates)


def _get_job_snapshot(job_id: str) -> dict[str, Any] | None:
    with JOBS_LOCK:
        job = JOBS.get(job_id)
        if job is None:
            return None
        return json.loads(json.dumps(_json_clean(job), ensure_ascii=False))


def _candidate_payload(index: int, target_info: dict[str, Any], scan_df,
                       prop_nfev: int, fig_name: str,
                       orbit_xyz: dict[str, Any]) -> dict[str, Any]:
    """整理单个候选目标的数值摘要与 3D 轨道数据。"""
    df_all = scan_df
    if "geometry_valid" in df_all.columns:
        df = df_all.loc[df_all["geometry_valid"].astype(bool)]
    else:
        df = df_all
    if df.empty:
        raise RuntimeError("天体规避角约束下该目标没有有效观测历元。")
    best_bright = df.loc[df["app_mag"].idxmin()].to_dict()
    best_lim = df.loc[df["m_lim"].idxmax()].to_dict()
    state = [float(x) for x in target_info["state"]]
    summary = dict(
        n_epochs=int(len(df)),
        n_epochs_total=int(len(df_all)),
        n_epochs_excluded=int(len(df_all) - len(df)),
        epoch_first_h=float(df["epoch_h"].min()),
        epoch_last_h=float(df["epoch_h"].max()),
        app_mag_min=float(df["app_mag"].min()),
        app_mag_max=float(df["app_mag"].max()),
        m_lim_min=float(df["m_lim"].min()),
        m_lim_max=float(df["m_lim"].max()),
        brightest=dict(
            epoch_h=float(best_bright["epoch_h"]),
            epoch_time_s=float(best_bright["epoch_time_s"]),
            app_mag=float(best_bright["app_mag"]),
            m_lim=float(best_bright["m_lim"]),
            t_exit_s=float(best_bright["t_exit_s"]),
            frame_count=int(best_bright["frame_count"]),
            exposure_s=float(best_bright["exposure_s"]),
        ),
        deepest=dict(
            epoch_h=float(best_lim["epoch_h"]),
            epoch_time_s=float(best_lim["epoch_time_s"]),
            m_lim=float(best_lim["m_lim"]),
            app_mag=float(best_lim["app_mag"]),
            best_snr=float(best_lim["best_snr"]),
            snr_best_v18=float(best_lim["snr_best_v18"]),
            t_exit_s=float(best_lim["t_exit_s"]),
            frame_count=int(best_lim["frame_count"]),
            exposure_s=float(best_lim["exposure_s"]),
            visibility_limited=bool(best_lim["visibility_limited"]),
            frame_limited=bool(best_lim.get("frame_limited", False)),
        ),
        propagation_nfev=int(prop_nfev),
        sun_violated_epochs=int((~df_all["sun_ok"].astype(bool)).sum()) if "sun_ok" in df_all.columns else 0,
        earth_violated_epochs=int((~df_all["earth_ok"].astype(bool)).sum()) if "earth_ok" in df_all.columns else 0,
        moon_violated_epochs=int((~df_all["moon_ok"].astype(bool)).sum()) if "moon_ok" in df_all.columns else 0,
    )
    return dict(
        index=int(index),
        name=str(target_info["name"]),
        state=state,
        initial_pos=state[:3],
        initial_vel=state[3:],
        orbit=orbit_xyz,
        figure_url=fig_name,
        summary=summary,
    )


def _run_job(job_id: str, job_dir: Path, observer_path: Path, target_path: Path,
             params: dict[str, Any], fallback_epoch_jd: float | None = None,
             obs_source_label: str = "", target_source_label: str = "", *, draw_png: bool = True, progress_cb=None) -> None:
    """后台任务：解析输入 → 预报 → 扫描 → 生成 PNG/摘要。"""
    try:
        def _set_job(job_id, **updates):
            _update_job(job_id, **updates)
            if progress_cb:
                progress_cb(updates.get("progress"), updates.get("stage"))
        with COMPUTE_LOCK:
            t_start = time.time()
            _set_job(job_id, status="running", progress=0.01,
                     stage="解析观测轨道 CSV（自动识别 UTC/状态列）...")
            obs = bc.parse_observer_csv(observer_path, fallback_epoch_jd=fallback_epoch_jd)
            local_t = np.asarray(obs["time_s"], float)
            duration_s = float(obs["duration_s"])
            obs_idx = _downsample_indices(len(local_t), 1600)
            observer_payload = dict(
                n_samples=int(obs["n_samples"]),
                duration_h=float(duration_s / 3600.0),
                utc_start=str(obs["utc_start"]),
                epoch_jd_first=float(obs["epoch_jd_first"]),
                utc_column=str(obs["utc_column"]),
                time_source=str(obs["time_source"]),
                position_columns=list(obs["observer_pos_columns"]),
                velocity_columns=list(obs["observer_vel_columns"]),
                initial_pos=[float(x) for x in obs["observer_pos"][0]],
                initial_vel=[float(x) for x in obs["observer_vel"][0]],
                orbit=dict(
                    x=_round_list(obs["observer_pos"][obs_idx, 0], 2),
                    y=_round_list(obs["observer_pos"][obs_idx, 1], 2),
                    z=_round_list(obs["observer_pos"][obs_idx, 2], 2),
                    n_plot=len(obs_idx),
                ),
            )
            _set_job(job_id, progress=0.04, stage="解析目标轨道序列 CSV（每行一个候选目标初始状态）...",
                     observer=observer_payload)

            targets = bc.parse_target_csv(target_path)
            n_total = len(targets)
            _set_job(job_id, n_targets_total=n_total,
                     source_files=dict(observer=observer_path.name, targets=target_path.name),
                     source_labels=dict(observer=obs_source_label, targets=target_source_label))

            # 星历：优先使用观测 CSV 中附带的太阳/月球列；否则用 Astropy builtin
            _set_job(job_id, progress=0.07,
                     stage="加载传感器/亮度模型并构建太阳-月球星历...")
            # 先把页面输入的相机参数写入 sensor_config，再强制重新导入 application/model，
            # 使 M.FOV/M.FWHM/M.P/RATE 等派生量与本任务参数一致。
            import sensor_config as _sc_cam
            _camera_eff = _apply_camera_settings(_sc_cam.SENSOR_CONFIG, params)
            sys.modules.pop("model", None)
            M = cga.load_model()
            has_both = (obs.get("sun_pos") is not None and obs.get("moon_pos") is not None)
            if has_both:
                eph = op.build_ephemeris(obs["epoch_jd_first"], local_t,
                                         obs["sun_pos"], obs["moon_pos"],
                                         duration_s, step_s=300.0)
                sun_pos = np.asarray(obs["sun_pos"], float)
                sun_source = "CSV sun_x/y/z 列"
            else:
                eph = op.build_ephemeris(obs["epoch_jd_first"], None, None, None,
                                         duration_s, step_s=300.0)
                sun_pos = (np.asarray(obs["sun_pos"], float) if obs.get("sun_pos") is not None
                           else np.asarray(eph.sun(local_t), float))
                sun_source = ("CSV sun_x/y/z 列" if obs.get("sun_pos") is not None
                              else "Astropy builtin 星历")
            if obs.get("moon_pos") is not None:
                moon_pos = np.asarray(obs["moon_pos"], float)
                moon_source = "CSV moon_x/y/z 列"
            else:
                moon_pos = np.asarray(eph.moon(local_t), float)
                moon_source = "Astropy builtin 星历"
            # 3D 轨道图光照方向：地心 J2000 下指向太阳的单位向量（取时长中点）
            _sun_mid = np.asarray(sun_pos[len(local_t) // 2], float)
            _sun_norm = float(np.linalg.norm(_sun_mid))
            if np.isfinite(_sun_norm) and _sun_norm > 0:
                observer_payload["sun_dir"] = [float(v) for v in (_sun_mid / _sun_norm)]
            target_idx = _downsample_indices(len(local_t), 900)
            frame = None
            try:
                candidate = MoonFrame(local_t, moon_pos, obs_idx, target_idx)
                observer_payload["mcemr"] = dict(
                    orbit=candidate.orbit(obs["observer_pos"], obs_idx),
                    **candidate.reference(sun_pos))
                frame = candidate
            except ValueError as exc:
                # Degenerate supplied lunar positions must not block J2000 analysis.
                observer_payload["frame_error"] = str(exc)
            _set_job(job_id, observer=observer_payload,
                     ephemeris=dict(source=eph.source, sun_source=sun_source,
                                    moon_source=moon_source,
                                    propagation_model=op.PROPAGATION_MODEL_DESC,
                                    duration_h=float(duration_s / 3600.0)))

            arhou = float(params["arhou"])
            aspec = float(params["aspec"])
            adiff = float(params["adiff"])
            epoch_step = float(params["epoch_step"])
            window_s = float(params["window_s"])
            fov_deg = params.get("fov_deg")
            position_degree = int(params.get("position_degree", 2))
            srp_coeff = float(params.get("srp_coeff", op.DEFAULT_SRP_COEFF_1AU_KM_S2))
            max_frames = params.get("max_frames")
            if max_frames is not None:
                max_frames = int(max_frames)
            sun_avoid_deg = float(params.get("sun_avoid_deg", 0.0))
            earth_avoid_deg = float(params.get("earth_avoid_deg", 0.0))
            moon_avoid_deg = float(params.get("moon_avoid_deg", 0.0))
            import sensor_config as _sc_bg
            _bg_cfg = _sc_bg.SENSOR_CONFIG.get("background", {})
            _bg_mode = str(_bg_cfg.get("mode", "fixed")).strip().lower()
            if _bg_mode == "zodiacal":
                _bg_info = dict(
                    mode="zodiacal",
                    source="STScI ETC / Leinert et al. (1998) 黄道光 V 波段表",
                    url="https://etc.stsci.edu/etcstatic/users_guide/1_ref_9_background.html",
                    dark_current_e_per_s_pixel=float(_sc_bg.SENSOR_CONFIG["detector"]["dark_current_e_per_s_pixel"]),
                    read_noise_e=float(_sc_bg.SENSOR_CONFIG["detector"]["read_noise_e"]),
                )
            else:
                _bg_info = dict(
                    mode="fixed",
                    source="固定背景 0.20 e-/s/px + 暗电流 0.03 e-/s/px",
                    url=None,
                    dark_current_e_per_s_pixel=float(_sc_bg.SENSOR_CONFIG["detector"]["dark_current_e_per_s_pixel"]),
                    read_noise_e=float(_sc_bg.SENSOR_CONFIG["detector"]["read_noise_e"]),
                )

            _set_job(job_id, params_effective=dict(
                arhou=arhou, aspec=aspec, adiff=adiff,
                snr_threshold=float(cga.LIMITING_SNR_THRESHOLD),
                epoch_step_s=epoch_step, window_s=window_s,
                fov_deg=None if fov_deg is None else float(fov_deg),
                position_degree=position_degree,
                max_frames=max_frames,
                sun_avoid_deg=sun_avoid_deg,
                earth_avoid_deg=earth_avoid_deg,
                moon_avoid_deg=moon_avoid_deg,
                background=_bg_info,
                camera=_camera_eff,
                srp_coeff_1au_km_s2=srp_coeff,
                sensor=dict(psf_fwhm_arcsec=float(M.sensor["optics"]["psf_fwhm_major_arcsec"]),
                            jitter_arcsec=float(M.sensor["pointing"]["jitter_sigma_x_arcsec"]),
                            static_fwhm_arcsec=float(M.FWHM), pixel_arcsec=float(M.P)),
            ))

            # 逐候选目标计算；每完成一个就更新结果，前端可逐步显示
            n_done = 0
            for ti, target_info in enumerate(targets, start=1):
                base_frac = 0.10 + 0.88 * (n_done / max(1, n_total))
                _set_job(job_id, progress=float(base_frac),
                         stage=f"高精度预报候选目标 {ti}/{n_total}：{target_info['name']} ...")
                try:
                    y0 = np.asarray(target_info["state"], dtype=float)
                    if not np.isfinite(y0).all():
                        raise ValueError("初始状态含 NaN/inf")
                    prop = op.propagate_orbit(
                        y0, 0.0, duration_s, local_t, eph,
                        srp_coeff_1au_km_s2=srp_coeff,
                        rtol=1e-12, atol=1e-12,
                    )
                    # 逐历元扫描（快速版），并将进度映射到整个任务进度条
                    last_progress = [0.0]

                    def _scan_progress(k_done: int, k_total: int, ti=ti, base_frac=base_frac):
                        frac = (ti - 1 + k_done / max(1, k_total)) / max(1, n_total)
                        # 只保留 / 更新不超过 0.98
                        prog = 0.10 + 0.88 * frac
                        if prog - last_progress[0] >= 0.004 or k_done >= k_total:
                            last_progress[0] = prog
                            _set_job(job_id, progress=float(min(0.985, prog)),
                                     stage=f"候选目标 {ti}/{n_total} 逐历元扫描（{k_done}/{k_total}）...")

                    scan_df = bc.scan_epochs_fast(
                        local_t, prop["target_pos"], prop["target_vel"],
                        obs["observer_pos"], obs["observer_vel"], M,
                        fov_deg=fov_deg, window_s=window_s, mag=None,
                        sun_pos=sun_pos, arhou=arhou, aspec=aspec, adiff=adiff,
                        epoch_step_s=epoch_step, position_degree=position_degree,
                        skip_data_end=True, max_frames=max_frames,
                        moon_pos=moon_pos,
                        sun_avoid_deg=sun_avoid_deg,
                        earth_avoid_deg=earth_avoid_deg,
                        moon_avoid_deg=moon_avoid_deg,
                        progress_cb=_scan_progress,
                    )
                    if scan_df is None or len(scan_df) == 0:
                        raise RuntimeError("没有可用的扫描历元（弧段过短或视场内无可见段）")
                    if "geometry_valid" in scan_df.columns and not bool(scan_df["geometry_valid"].any()):
                        raise RuntimeError(
                            "天体规避角约束下该目标没有有效观测历元（"
                            f"太阳 {sun_avoid_deg:g}° / 地球 {earth_avoid_deg:g}° / 月球 {moon_avoid_deg:g}°），"
                            "请放宽规避角或检查观测几何。")
                    fig_name = f"fig_target_{ti:03d}.png"
                    fig_path = job_dir / fig_name
                    if draw_png:
                        _set_job(job_id, stage=f"绘制候选目标 {ti}/{n_total} 演化图...")
                        cga.plot_brightness_and_limiting_mag_vs_epoch(
                            fig_path, scan_df, brightness_info=None,
                            threshold=cga.LIMITING_SNR_THRESHOLD,
                            sun_avoid_deg=sun_avoid_deg,
                            earth_avoid_deg=earth_avoid_deg,
                            moon_avoid_deg=moon_avoid_deg,
                            show_legend=False,
                            dark_theme=(str(params.get("theme", "light")).lower() == "dark"),
                        )
                    orbit_xyz = dict(
                        x=_round_list(prop["target_pos"][target_idx, 0], 1),
                        y=_round_list(prop["target_pos"][target_idx, 1], 1),
                        z=_round_list(prop["target_pos"][target_idx, 2], 1),
                        n_plot=int(len(target_idx)),
                    )
                    cand = _candidate_payload(ti, target_info, scan_df, prop["nfev"],
                                              fig_name, orbit_xyz)
                    if frame is not None:
                        cand["mcemr"] = dict(orbit=frame.orbit(prop["target_pos"], target_idx))
                    cand["figure_url"] = f"/api/jobs/{job_id}/figures/{fig_name}"
                    if not draw_png:
                        cand["figure_url"] = None
                    cand["status"] = "done"
                    # 可选保存逐历元明细（便于下载/核查）
                    csv_name = f"epoch_scan_target_{ti:03d}.csv"
                    scan_df.to_csv(job_dir / csv_name, index=False, encoding="utf-8-sig")
                    cand["scan_csv_url"] = f"/api/jobs/{job_id}/files/{csv_name}"
                    cand["series_url"] = f"/api/jobs/{job_id}/series/{ti}"
                    with JOBS_LOCK:
                        if job_id in JOBS:
                            JOBS[job_id]["targets"].append(cand)
                    n_done += 1
                    _set_job(job_id,
                             progress=float(min(0.99, 0.10 + 0.88 * (n_done / max(1, n_total)))),
                             stage=f"已完成候选目标 {n_done}/{n_total}")
                except Exception as exc:
                    # 单个候选目标失败不终止其余目标
                    n_done += 1
                    with JOBS_LOCK:
                        if job_id in JOBS:
                            JOBS[job_id]["targets"].append(dict(
                                index=ti, name=target_info.get("name", f"Target #{ti}"),
                                state=[float(x) for x in target_info.get("state", [])],
                                status="error", error=str(exc),
                                summary=None,
                            ))
                    _set_job(job_id, stage=f"候选目标 {ti}/{n_total} 失败：{exc}")

            # 汇总
            with JOBS_LOCK:
                job = JOBS.get(job_id)
                if job is not None:
                    job["elapsed_s"] = float(time.time() - t_start)
                    job["status"] = "done"
                    job["progress"] = 1.0
                    job["stage"] = "计算完成"
                    job["finished_at"] = time.time()
            # 写一份 summary.json 供下载/留档
            try:
                snap = _get_job_snapshot(job_id)
                if snap is not None:
                    summary_path = job_dir / "summary.json"
                    summary_path.write_text(json.dumps(snap, ensure_ascii=False, indent=2),
                                            encoding="utf-8")
            except Exception:
                pass
    except Exception as exc:
        tb_str = traceback.format_exc()
        with JOBS_LOCK:
            if job_id in JOBS:
                JOBS[job_id].update(status="error", stage="计算失败", error=str(exc),
                                    traceback=tb_str, progress=1.0)
        try:
            (job_dir / "error.txt").write_text(tb_str, encoding="utf-8")
        except Exception:
            pass


def _validate_job_params(form: dict[str, Any]) -> dict[str, Any]:
    def _f(name: str, default: float, lo: float | None = None, hi: float | None = None) -> float:
        raw = form.get(name)
        if raw is None or str(raw).strip() == "":
            val = float(default)
        else:
            try:
                val = float(raw)
            except Exception:
                raise ValueError(f"参数 {name} 不是有效数字。")
        if not np.isfinite(val):
            raise ValueError(f"参数 {name} 必须为有限数。")
        if lo is not None and val < lo:
            raise ValueError(f"参数 {name} 必须 ≥ {lo}。")
        if hi is not None and val > hi:
            raise ValueError(f"参数 {name} 必须 ≤ {hi}。")
        return val

    arhou = _f("arhou", tb.ARHOU_DEFAULT)
    aspec = _f("aspec", tb.ASPEC_DEFAULT, 0.0)
    adiff = _f("adiff", tb.ADIFF_DEFAULT, 0.0)
    if arhou <= 0:
        raise ValueError("有效反射面积必须 > 0。")
    epoch_step = _f("epoch_step", 60.0, 1.0, 3600.0)
    window_s = _f("window_s", 300.0, 10.0, 3600.0)
    fov_raw = form.get("fov_deg")
    fov_deg = None
    if fov_raw not in (None, ""):
        fov_deg = _f("fov_deg", 2.3346, 0.01, 30.0)
    position_degree = 2
    if form.get("position_degree") not in (None, ""):
        try:
            position_degree = int(float(form.get("position_degree")))
        except Exception:
            raise ValueError("position_degree 必须为 2 或 3。")
        if position_degree not in (2, 3):
            raise ValueError("position_degree 必须为 2 或 3。")
    srp_raw = form.get("srp_coeff")
    srp_coeff = op.DEFAULT_SRP_COEFF_1AU_KM_S2
    if srp_raw not in (None, ""):
        srp_coeff = _f("srp_coeff", op.DEFAULT_SRP_COEFF_1AU_KM_S2, 0.0, 1e-7)
    max_frames = None
    mf_raw = form.get("max_frames")
    if mf_raw not in (None, ""):
        try:
            mf = float(mf_raw)
        except Exception:
            raise ValueError("最大帧数必须为正整数，或留空表示不限。")
        if not np.isfinite(mf) or mf < 1 or mf != int(mf) or mf > 100000:
            raise ValueError("最大帧数必须为 1–100000 的正整数，或留空表示不限。")
        max_frames = int(mf)
    sun_avoid_deg = _f("sun_avoid_deg", 0.0, 0.0, 180.0)
    earth_avoid_deg = _f("earth_avoid_deg", 0.0, 0.0, 180.0)
    moon_avoid_deg = _f("moon_avoid_deg", 0.0, 0.0, 180.0)
    # 相机参数（默认采用 sensor_config.py 当前值）
    aperture_m = _f("aperture_m", 0.166, 0.001, 100.0)
    f_number = _f("f_number", 4.518, 0.1, 100.0)
    pixel_scale_arcsec = _f("pixel_scale_arcsec", 2.7502, 0.001, 1000.0)
    psf_fwhm_arcsec = _f("psf_fwhm_arcsec", 5.5, 0.01, 1000.0)
    jitter_arcsec = _f("jitter_arcsec", 0.2, 0.0, 1000.0)
    read_noise_e = _f("read_noise_e", 4.1, 0.0, 10000.0)
    dark_current_e = _f("dark_current_e", 0.03, 0.0, 10000.0)
    quantum_efficiency = _f("quantum_efficiency", 0.71, 0.01, 1.0)
    throughput = _f("throughput", 0.70, 0.01, 1.0)
    theme = "dark" if str(form.get("theme") or "light").strip().lower() == "dark" else "light"
    return dict(arhou=arhou, aspec=aspec, adiff=adiff,
                epoch_step=epoch_step, window_s=window_s, fov_deg=fov_deg,
                position_degree=position_degree, srp_coeff=srp_coeff,
                max_frames=max_frames,
                sun_avoid_deg=sun_avoid_deg,
                earth_avoid_deg=earth_avoid_deg,
                moon_avoid_deg=moon_avoid_deg,
                aperture_m=aperture_m, f_number=f_number,
                pixel_scale_arcsec=pixel_scale_arcsec,
                psf_fwhm_arcsec=psf_fwhm_arcsec, jitter_arcsec=jitter_arcsec,
                read_noise_e=read_noise_e, dark_current_e=dark_current_e,
                quantum_efficiency=quantum_efficiency, throughput=throughput,
                theme=theme)


def _apply_camera_settings(sc_cfg: dict[str, Any], params: dict[str, Any]) -> dict[str, Any]:
    """把页面输入的相机参数写入 sensor_config.SENSOR_CONFIG，并返回派生参数。"""
    optics = sc_cfg["optics"]
    det = sc_cfg["detector"]
    pt = sc_cfg["pointing"]
    band = sc_cfg["band"]
    aperture_m = float(params.get("aperture_m", 0.166))
    f_number = float(params.get("f_number", 4.518))
    pixel_scale_arcsec = float(params.get("pixel_scale_arcsec", 2.7502))
    psf_fwhm_arcsec = float(params.get("psf_fwhm_arcsec", 5.5))
    jitter_arcsec = float(params.get("jitter_arcsec", 0.2))
    read_noise_e = float(params.get("read_noise_e", 4.1))
    dark_current_e = float(params.get("dark_current_e", 0.03))
    qe = float(params.get("quantum_efficiency", 0.71))
    throughput = float(params.get("throughput", 0.70))

    focal_length_mm = f_number * aperture_m * 1000.0
    pixel_scale_rad = pixel_scale_arcsec / (180.0 * 3600.0 / np.pi)
    # 采用当前 p = pixel_pitch_um*1e-3/focal_length_mm 的定义反推像元尺寸，
    # 从而保证 snr_inputs() 返回的像元角严格等于用户输入的像元角。
    pixel_pitch_um = pixel_scale_rad * focal_length_mm * 1000.0

    optics["aperture_diameter_m"] = aperture_m
    optics["focal_length_mm"] = focal_length_mm
    optics["psf_fwhm_major_arcsec"] = psf_fwhm_arcsec
    optics["psf_fwhm_minor_arcsec"] = psf_fwhm_arcsec
    optics["throughput"] = throughput
    det["pixel_pitch_um"] = pixel_pitch_um
    det["read_noise_e"] = read_noise_e
    det["dark_current_e_per_s_pixel"] = dark_current_e
    band["quantum_efficiency"] = qe
    pt["jitter_sigma_x_arcsec"] = jitter_arcsec
    pt["jitter_sigma_y_arcsec"] = jitter_arcsec
    pt["jitter_correlation_xy"] = 0.0
    return dict(
        aperture_m=aperture_m, f_number=f_number,
        focal_length_mm=focal_length_mm,
        pixel_scale_arcsec=pixel_scale_arcsec,
        pixel_pitch_um=pixel_pitch_um,
        psf_fwhm_arcsec=psf_fwhm_arcsec, jitter_arcsec=jitter_arcsec,
        read_noise_e=read_noise_e, dark_current_e_per_s_pixel=dark_current_e,
        quantum_efficiency=qe, throughput=throughput,
    )



def read_series(job_id: str, target_index: int):
    csv_path = JOBS_DIR / job_id / f"epoch_scan_target_{target_index:03d}.csv"
    import pandas as pd
    df = pd.read_csv(csv_path)
    needed = ("epoch_h", "exposure_s", "frame_count")
    if df.empty or any(c not in df.columns for c in needed):
        raise ValueError("逐历元明细缺少 epoch_h/exposure_s/frame_count 列。")
    x = pd.to_numeric(df["epoch_h"], errors="coerce").to_numpy(dtype=float)
    exp = pd.to_numeric(df["exposure_s"], errors="coerce").to_numpy(dtype=float)
    frames = pd.to_numeric(df["frame_count"], errors="coerce").to_numpy(dtype=float)
    ok = np.isfinite(x) & np.isfinite(exp) & np.isfinite(frames)
    if not ok.any():
        raise ValueError("逐历元明细中没有有效的曝光/帧数数据。")
    # 完整无约束曲线：不再把违规历元置为 NaN/中断，只返回违规掩码供前端叠加虚线与填充。
    def _violated(body: str) -> list[bool]:
        col = f"{body}_ok"
        if col in df.columns:
            ok_mask = df[col].fillna(True).astype(bool).to_numpy()
            return [bool(v) for v in (~ok_mask)]
        if "avoid_violation" in df.columns:
            return [body in str(s or "").split(",") for s in df["avoid_violation"].fillna("")]
        return [False] * len(df)

    i_exp_min = int(np.nanargmin(exp))
    i_frames_max = int(np.nanargmax(frames))
    job_params = JOBS.get(job_id, {}).get("params", {}) or {}
    payload = dict(
        index=int(target_index),
        n=int(len(x)),
        epoch_h=np.round(x, 6).tolist(),
        exposure_s=np.round(exp, 5).tolist(),
        frame_count=np.round(frames, 3).tolist(),
        app_mag=pd.to_numeric(df["app_mag"], errors="coerce").round(6).tolist() if "app_mag" in df else None,
        m_lim=pd.to_numeric(df["m_lim"], errors="coerce").round(6).tolist() if "m_lim" in df else None,
        exposure_min=dict(epoch_h=float(x[i_exp_min]), value=float(exp[i_exp_min])),
        frame_count_max=dict(epoch_h=float(x[i_frames_max]), value=float(frames[i_frames_max])),
        sun_violated=_violated("sun"),
        earth_violated=_violated("earth"),
        moon_violated=_violated("moon"),
        sun_avoid_deg=float(job_params.get("sun_avoid_deg", 0.0)),
        earth_avoid_deg=float(job_params.get("earth_avoid_deg", 0.0)),
        moon_avoid_deg=float(job_params.get("moon_avoid_deg", 0.0)),
    )
    return _json_clean(payload)
