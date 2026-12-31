"""Rebuild the static GitHub Pages entry point from the shared v2 template."""
from hashlib import sha256
from pathlib import Path
from jinja2 import Environment, FileSystemLoader

root = Path(__file__).resolve().parent
env = Environment(loader=FileSystemLoader(root / "webapp/templates"), autoescape=True)
page = env.get_template("index_v2.html").render(browser=True)
def revision(path):
    return sha256((root / path).read_bytes()).hexdigest()[:12]


worker = revision("analysis-worker.js")
page = page.replace('<html lang=', f'<html data-browser="{worker}" lang=')
page = page.replace('"/static/plotly.min.js"', '"https://cdn.plot.ly/plotly-2.35.2.min.js"')
page = page.replace('"/static/', '"webapp/static/')
for asset in ("workbench.js", "workbench.css", "orbit-view.js"):
    name = "webapp/static/" + asset
    page = page.replace(f'"{name}?v=4"', f'"{name}?v={revision(name)}"')
(root / "index.html").write_text(page.strip() + "\n", encoding="utf-8", newline="\n")
