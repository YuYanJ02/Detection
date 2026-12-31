"""Run the shipped example through both Python entry points."""
import json
import time
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

import numpy as np
from webapp import browser, engine
from webapp.mcemr import MoonFrame, basis
from webapp.app import app, SAMPLE_OBSERVER_CSV, SAMPLE_TARGET_CSV


def test_rotation():
    times = np.array([0., 8., 73., 195., 208., 500., 905., 1320.])
    theta = times * 2.66e-6
    moon = 384400 * np.column_stack((np.cos(theta), np.sin(theta), 0*theta))
    v = np.column_stack((-np.sin(theta), np.cos(theta), 0*theta))
    rot = basis(moon, v)
    np.testing.assert_allclose(rot[0], np.diag([1., -1., -1.]))
    np.testing.assert_allclose(np.linalg.det(rot), 1.)
    idx = np.array([0, 2, 5, 7])
    frame = MoonFrame(times, moon, np.arange(len(times)), idx)
    def xyz(pos):
        o = frame.orbit(pos, idx)
        return np.array([o[k] for k in "xyz"]).T
    np.testing.assert_allclose(xyz(moon), 0.)
    np.testing.assert_allclose(xyz(0*moon), np.tile([-384400., 0., 0.], (4, 1)))
    np.testing.assert_allclose(xyz(moon + 50*v), np.tile([0., -50., 0.], (4, 1)))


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
        assert web["observer"]["mcemr"] == job["observer"]["mcemr"]
        def points(obj):
            return np.array([obj["orbit"][k] for k in "xyz"])
        for target, t in zip(job["targets"], web["targets"]):
            assert target["status"] == t["status"] == "done", t.get("error")
            assert target["summary"] == t["summary"]
            assert target["mcemr"] == t["mcemr"]
            obs = job["observer"]
            np.testing.assert_allclose(
                np.linalg.norm(points(t) - points(obs), axis=0),
                np.linalg.norm(points(t["mcemr"]) - points(obs["mcemr"]), axis=0),
                atol=0.1, rtol=0)  # J2000 positions are rounded for display
            assert client.get(target["figure_url"]).data.startswith(b"\x89PNG")
            assert client.get(target["series_url"]).json == t["previewSeries"]
            assert client.get(target["scan_csv_url"]).data.decode().splitlines() == t["csv"].splitlines()
            print(target["name"], t["summary"]["n_epochs"], t["summary"]["app_mag_min"])


if __name__ == "__main__":
    test_rotation()
    test_detection()
