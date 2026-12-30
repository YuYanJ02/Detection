# -*- coding: utf-8 -*-
"""本地网页版多潜在目标观测分析（Flask 后端）。

启动：
    python -B -X utf8 webapp/app.py --host 127.0.0.1 --port 5055
然后浏览器打开 http://127.0.0.1:5055

功能：
  * 上传观测轨道 CSV（自动识别 UTC 时间列、观测者状态，可选太阳/月球列）；
  * 上传目标轨道序列 CSV（每行一个候选目标初始状态 x,y,z,vx,vy,vz）；
  * 输入卫星光度参数 Arhou/aspec/adiff；
  * 后台对每个候选目标按输入时长进行 高精度预报 + 逐历元扫描（可调节步长）；
  * 返回观测/候选目标 3D 轨道数据、每个候选目标的演化 PNG 与数值摘要；
  * 前端用 Plotly.js 显示 3D 轨道并轮播“随观测时间演化”图，高亮当前目标。
"""
from __future__ import annotations

import argparse
import json
import threading
import time
import traceback
import uuid
from pathlib import Path
from typing import Any

from flask import Flask, jsonify, render_template, request, send_from_directory

ROOT = Path(__file__).resolve().parent.parent
import sys
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from webapp.engine import (
    JOBS_DIR, JOBS, JOBS_LOCK, WEBAPP_DIR, _get_job_snapshot, _run_job,
    _validate_job_params, read_series,
)
from plotly.offline import get_plotlyjs

app = Flask(__name__, static_folder=str(WEBAPP_DIR / "static"),
            template_folder=str(WEBAPP_DIR / "templates"))
app.config["MAX_CONTENT_LENGTH"] = 1024 * 1024 * 1024  # 1 GB，观测 CSV 可能较大
app.json.ensure_ascii = False

SAMPLE_OBSERVER_CSV = WEBAPP_DIR / "synthetic_observer.csv"
SAMPLE_TARGET_CSV = WEBAPP_DIR / "synthetic_targets.csv"


@app.get("/static/plotly.min.js")
def plotly_js():
    return app.response_class(get_plotlyjs(), mimetype="application/javascript")


def _create_job_files(job_dir: Path, obs_bytes: bytes | None, tgt_bytes: bytes | None,
                      obs_path: Path | None, tgt_path: Path | None) -> tuple[Path, Path]:
    job_dir.mkdir(parents=True, exist_ok=True)
    if obs_bytes is not None:
        opath = job_dir / "observer.csv"
        opath.write_bytes(obs_bytes)
    else:
        assert obs_path is not None
        opath = obs_path
    if tgt_bytes is not None:
        tpath = job_dir / "targets.csv"
        tpath.write_bytes(tgt_bytes)
    else:
        assert tgt_path is not None
        tpath = tgt_path
    return opath, tpath


@app.route("/")
def index():
    return render_template("index.html")


@app.route("/v2")
@app.route("/new")
def index_v2():
    """深色界面，和首页使用同一套模板及交互。"""
    return render_template("index_v2.html")


@app.route("/api/health")
def health():
    return jsonify(dict(ok=True, python="ok", plotly_local=True))


@app.route("/api/sample", methods=["POST"])
def start_sample_job():
    """使用项目默认观测 CSV + 4 个示例目标状态启动一个示例任务。"""
    form = request.form.to_dict()
    try:
        params = _validate_job_params(form)
    except ValueError as exc:
        return jsonify(dict(error=str(exc))), 400
    if not SAMPLE_OBSERVER_CSV.is_file() or not SAMPLE_TARGET_CSV.is_file():
        return jsonify(dict(error="示例数据文件不存在。")), 400
    fallback_epoch = None
    job_id = uuid.uuid4().hex[:12]
    job_dir = JOBS_DIR / job_id
    job_dir.mkdir(parents=True, exist_ok=True)
    with JOBS_LOCK:
        JOBS[job_id] = dict(
            id=job_id, status="queued", progress=0.0, stage="等待计算...",
            created_at=time.time(), params=params,
            observer=None, targets=[], n_targets_total=None, error=None,
        )
    thread = threading.Thread(
        target=_run_job,
        args=(job_id, job_dir, SAMPLE_OBSERVER_CSV, SAMPLE_TARGET_CSV, params),
        kwargs=dict(fallback_epoch_jd=fallback_epoch,
                    obs_source_label="1 h 观测示例",
                    target_source_label="webapp/synthetic_targets.csv（四个模拟目标）"),
        daemon=True,
    )
    thread.start()
    return jsonify(dict(job_id=job_id))


@app.route("/api/jobs", methods=["POST"])
def start_job():
    """接收浏览器上传的观测 CSV、目标序列 CSV 和参数，启动后台计算。"""
    if "observer_csv" not in request.files or "target_csv" not in request.files:
        return jsonify(dict(error="请同时上传观测轨道 CSV 和目标轨道序列 CSV。")), 400
    obs_file = request.files["observer_csv"]
    tgt_file = request.files["target_csv"]
    if not obs_file.filename or not tgt_file.filename:
        return jsonify(dict(error="上传文件名不能为空。")), 400
    try:
        params = _validate_job_params(request.form.to_dict())
    except ValueError as exc:
        return jsonify(dict(error=str(exc))), 400
    obs_bytes = obs_file.read()
    tgt_bytes = tgt_file.read()
    if len(obs_bytes) == 0 or len(tgt_bytes) == 0:
        return jsonify(dict(error="上传文件为空。")), 400
    job_id = uuid.uuid4().hex[:12]
    job_dir = JOBS_DIR / job_id
    job_dir.mkdir(parents=True, exist_ok=True)
    opath = job_dir / "observer.csv"
    tpath = job_dir / "targets.csv"
    opath.write_bytes(obs_bytes)
    tpath.write_bytes(tgt_bytes)
    with JOBS_LOCK:
        JOBS[job_id] = dict(
            id=job_id, status="queued", progress=0.0, stage="等待计算...",
            created_at=time.time(), params=params,
            observer=None, targets=[], n_targets_total=None, error=None,
            source_files=dict(observer=obs_file.filename, targets=tgt_file.filename),
            source_labels=dict(observer=obs_file.filename, targets=tgt_file.filename),
        )
    thread = threading.Thread(
        target=_run_job,
        args=(job_id, job_dir, opath, tpath, params),
        kwargs=dict(fallback_epoch_jd=None,
                    obs_source_label=obs_file.filename,
                    target_source_label=tgt_file.filename),
        daemon=True,
    )
    thread.start()
    return jsonify(dict(job_id=job_id))


@app.route("/api/jobs/<job_id>")
def get_job(job_id: str):
    snap = _get_job_snapshot(job_id)
    if snap is None:
        return jsonify(dict(error="任务不存在。")), 404
    return jsonify(snap)


@app.route("/api/jobs/<job_id>/figures/<path:filename>")
def get_figure(job_id: str, filename: str):
    if job_id not in JOBS:
        return jsonify(dict(error="任务不存在。")), 404
    job_dir = JOBS_DIR / job_id
    # 防止路径穿越
    target = (job_dir / filename).resolve()
    if not str(target).startswith(str(job_dir.resolve())):
        return jsonify(dict(error="非法文件名。")), 400
    if not target.is_file():
        return jsonify(dict(error="图片尚未生成。")), 404
    return send_from_directory(job_dir, filename, mimetype="image/png", max_age=0)


@app.route("/api/jobs/<job_id>/files/<path:filename>")
def get_job_file(job_id: str, filename: str):
    if job_id not in JOBS:
        return jsonify(dict(error="任务不存在。")), 404
    job_dir = JOBS_DIR / job_id
    target = (job_dir / filename).resolve()
    if not str(target).startswith(str(job_dir.resolve())):
        return jsonify(dict(error="非法文件名。")), 400
    if not target.is_file():
        return jsonify(dict(error="文件尚未生成。")), 404
    return send_from_directory(job_dir, filename, as_attachment=True, max_age=0)


@app.route("/api/jobs/<job_id>/series/<int:target_index>")
def get_target_series(job_id: str, target_index: int):
    """返回单个候选目标的逐历元星等、曝光时间和帧数序列。"""
    if job_id not in JOBS:
        return jsonify(dict(error="任务不存在。")), 404
    if target_index < 1:
        return jsonify(dict(error="目标序号无效。")), 400
    try:
        return jsonify(read_series(job_id, target_index))
    except FileNotFoundError:
        return jsonify(dict(error="该目标的逐历元明细尚未生成。")), 404
    except Exception as exc:
        return jsonify(dict(error=f"读取逐历元明细失败：{exc}")), 500


@app.route("/api/jobs/<job_id>/summary.json")
def get_job_summary(job_id: str):
    if job_id not in JOBS:
        return jsonify(dict(error="任务不存在。")), 404
    p = JOBS_DIR / job_id / "summary.json"
    if not p.is_file():
        return jsonify(dict(error="汇总文件尚未生成。")), 404
    return send_from_directory(p.parent, p.name, mimetype="application/json", as_attachment=True)


@app.errorhandler(413)
def too_large(_e):
    return jsonify(dict(error="上传文件过大（超过 1 GB 限制）。")), 413


def main(argv: list[str] | None = None) -> int:
    p = argparse.ArgumentParser(description="多潜在目标观测分析本地网页程序")
    p.add_argument("--host", default="127.0.0.1")
    p.add_argument("--port", type=int, default=5055)
    p.add_argument("--debug", action="store_true")
    args = p.parse_args(argv)
    app.run(host=args.host, port=args.port, debug=args.debug,
            threaded=True, use_reloader=False)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
