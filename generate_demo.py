"""Build synthetic demo files entirely from analytic circular orbits."""
import csv
import json
from datetime import datetime, timedelta, timezone
from math import cos, sin, radians, sqrt
from pathlib import Path
from tempfile import TemporaryDirectory

from webapp import engine

web = Path(__file__).resolve().parent / "webapp"
start = datetime(2024, 1, 1, tzinfo=timezone.utc)


def circle(radius, inclination, phase, seconds=0):
    speed = sqrt(398600.4418 / radius)
    i = radians(inclination)
    u = radians(phase) + seconds * speed / radius
    return [round(v, 9) for v in (
        radius*cos(u), radius*sin(u)*cos(i), radius*sin(u)*sin(i),
        -speed*sin(u), speed*cos(u)*cos(i), speed*cos(u)*sin(i))]


def observer(path, duration, dt):
    with path.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow("utc,observer_x,observer_y,observer_z,observer_vx,observer_vy,observer_vz".split(","))
        for sec in range(0, duration + 1, dt):
            stamp = (start + timedelta(seconds=sec)).strftime("%Y-%m-%dT%H:%M:%SZ")
            w.writerow([stamp, *circle(58000, 27, 15, sec)])


def generate():
    observer(web / "synthetic_observer.csv", 3600, 5)
    targets = web / "synthetic_targets.csv"
    with targets.open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["name", "x", "y", "z", "vx", "vy", "vz"])
        for i in range(4):
            w.writerow([f"模拟目标 {i+1:02d}", *circle(36000+3000*i, 8+12*i, 50+90*i)])
    with TemporaryDirectory() as folder:
        path = Path(folder)
        observer(path / "demo.csv", 86400, 20)
        params = engine._validate_job_params({"epoch_step": "300"})
        engine.JOBS["demo"] = dict(params=params, targets=[])
        engine._run_job("demo", path, path / "demo.csv", targets, params, draw_png=False)
        result = engine._get_job_snapshot("demo")
        assert result["status"] == "done", result.get("error")
        preview = dict(preview=True, synthetic=True, source="generate_demo.py",
                       observer=result["observer"], targets=result["targets"],
                       n_targets_total=4, params_effective=result["params_effective"])
        for t in preview["targets"]:
            assert t["status"] == "done", t.get("error")
            for key in ("series_url", "figure_url", "scan_csv_url"):
                t.pop(key, None)
            import pandas as pd
            df = pd.read_csv(path / f"epoch_scan_target_{t['index']:03d}.csv")
            t["previewSeries"] = {k:df[k].round(6).tolist() for k in
                ("epoch_h", "app_mag", "m_lim", "exposure_s", "frame_count")}
        content = json.dumps(engine._json_clean(preview), ensure_ascii=False, allow_nan=False, separators=(",", ":"))
        (web / "static/synthetic-preview.json").write_text(content, encoding="utf-8")


if __name__ == "__main__":
    generate()
