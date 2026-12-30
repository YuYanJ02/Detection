"""Run the shipped example through both Python entry points."""
import json
import time
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from webapp import browser, engine
from webapp.app import app, SAMPLE_OBSERVER_CSV, SAMPLE_TARGET_CSV


def test_detection():
    with app.test_client() as client:
        assert client.get("/v2").status_code == 200
        assert len(client.get("/static/plotly.min.js").data) > 1000000
        assert client.post("/api/jobs").status_code == 400
        assert client.post("/api/sample", data={"epoch_step": "-1"}).status_code == 400
        job_id = client.post("/api/sample").json["job_id"]
        base = "/api/jobs/" + job_id
        for _ in range(600):
            job = client.get(base).json
            if job["status"] in ("done", "error"):
                break
            time.sleep(0.2)
        assert job["status"] == "done", job.get("error")
        assert len(job["targets"]) == 4
        with TemporaryDirectory() as temp:
            root = Path(temp)
            (root / "observer.csv").write_bytes(SAMPLE_OBSERVER_CSV.read_bytes())
            (root / "targets.csv").write_bytes(SAMPLE_TARGET_CSV.read_bytes())
            with patch.object(engine, "ROOT", root), patch.object(engine, "JOBS_DIR", root):
                web = json.loads(browser.run("{}", lambda *_: None))
        assert web["status"] == "done", web.get("error")
        assert len(web["targets"]) == 4
        for target, t in zip(job["targets"], web["targets"]):
            assert target["status"] == t["status"] == "done", t.get("error")
            assert target["summary"] == t["summary"]
            assert client.get(target["figure_url"]).data.startswith(b"\x89PNG")
            assert client.get(target["series_url"]).json == t["previewSeries"]
            assert client.get(target["scan_csv_url"]).data.decode().splitlines() == t["csv"].splitlines()
            print(target["name"], t["summary"]["n_epochs"], t["summary"]["app_mag_min"])


if __name__ == "__main__":
    test_detection()
