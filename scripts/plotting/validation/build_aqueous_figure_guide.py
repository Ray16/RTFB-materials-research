#!/usr/bin/env python3
"""Build a standalone HTML guide with the aqueous validation PNGs embedded."""
import argparse
import base64
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[3]
TEMPLATE = Path(__file__).with_name("templates") / "aqueous_validation_figures.html.in"
DEFAULT_OUTPUT = ROOT / "docs/aqueous_validation_figures.html"
FIGURE_SOURCE = re.compile(r'src="(figures/merrifield_aqueous/[^"]+\.png)"')


def embed_figure(match):
    path = ROOT / "docs" / match[1]
    encoded = base64.b64encode(path.read_bytes()).decode("ascii")
    return f'src="data:image/png;base64,{encoded}"'


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    html, count = FIGURE_SOURCE.subn(embed_figure, TEMPLATE.read_text(encoding="utf-8"))
    if count == 0:
        raise ValueError("The guide template contains no aqueous figure sources")
    args.output.write_text(html, encoding="utf-8")
    print(f"Embedded {count} PNGs in {args.output}")


if __name__ == "__main__":
    main()
