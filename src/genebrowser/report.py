"""Render an Analysis as a single self-contained HTML file (or JSON)."""

from __future__ import annotations

import dataclasses
import datetime as dt
import json
from pathlib import Path

from jinja2 import Environment, PackageLoader, select_autoescape

from .analyze import Analysis
from .evidence import CATEGORIES, TIERS


def _env() -> Environment:
    env = Environment(loader=PackageLoader("genebrowser", "templates"),
                      autoescape=select_autoescape(["html", "j2"]))
    env.filters["pct"] = lambda v, d=1: f"{v * 100:.{d}f}%"
    env.filters["sci"] = lambda v: "" if v is None else f"{v:.1e}"
    env.filters["num"] = lambda v: f"{v:,}"
    return env


def render_html(analysis: Analysis, source_name: str) -> str:
    return _env().get_template("report.html.j2").render(
        a=analysis,
        source_name=source_name,
        generated=dt.datetime.now().strftime("%Y-%m-%d %H:%M"),
        tiers=TIERS,
        categories=CATEGORIES,
    )


def write_html(analysis: Analysis, out: Path, source_name: str) -> Path:
    out.write_text(render_html(analysis, source_name), encoding="utf-8")
    return out


def to_json(analysis: Analysis) -> str:
    def default(o):
        if dataclasses.is_dataclass(o):
            return dataclasses.asdict(o)
        raise TypeError(type(o))
    return json.dumps(dataclasses.asdict(analysis), default=default, indent=2)
