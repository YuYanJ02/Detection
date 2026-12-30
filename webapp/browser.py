"""Entry point in an isolated Pyodide filesystem, one worker per run."""
import json
from astropy.utils import iers
from webapp import engine

iers.conf.auto_download = False


def run(parameters, report):
    params = engine._validate_job_params(json.loads(parameters))
    job_id = "browser"
    folder = engine.JOBS_DIR / job_id
    folder.mkdir(exist_ok=True)
    engine.JOBS[job_id] = dict(params=params, targets=[], observer=None, status="running")
    engine._run_job(job_id, folder, engine.ROOT / "observer.csv", engine.ROOT / "targets.csv",
                    params, draw_png=False, progress_cb=report)
    result = engine._get_job_snapshot(job_id)
    result.pop("traceback", None)
    for t in result["targets"]:
        if t["status"] != "done":
            continue
        i = t["index"]
        t["previewSeries"] = engine.read_series(job_id, i)
        t["csv"] = (folder / f"epoch_scan_target_{i:03d}.csv").read_text(encoding="utf-8")
        t.pop("scan_csv_url", None)
        t.pop("series_url", None)
    if result["targets"] and all(t["status"] == "error" for t in result["targets"]):
        result.update(status="error", error=result["targets"][0]["error"])
    return json.dumps(result, ensure_ascii=False, allow_nan=False)
