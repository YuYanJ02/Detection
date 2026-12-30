"""Rebuild the static GitHub Pages entry point from the shared v2 template."""
from pathlib import Path
from jinja2 import Environment, FileSystemLoader

root = Path(__file__).resolve().parent
env = Environment(loader=FileSystemLoader(root / "webapp/templates"), autoescape=True)
page = env.get_template("index_v2.html").render(browser=True)
page = page.replace('<html lang=', '<html data-browser lang=')
page = page.replace('"/static/plotly.min.js"', '"https://cdn.plot.ly/plotly-2.35.2.min.js"')
page = page.replace('"/static/', '"webapp/static/')
(root / "index.html").write_text(page.strip() + "\n", encoding="utf-8", newline="\n")
