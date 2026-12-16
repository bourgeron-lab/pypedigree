# /// script
# requires-python = ">=3.10"
# dependencies = ["matplotlib>=3.8"]
# ///
"""Supplementary Fig. S6: time and memory against pedigree size, from benchmarks/out/.

When `scaling_svg.json` (`bench.py --svg-only`) exists, panel a takes its SVG, layout and
parse times (up to 20,000 individuals) and panel b draws its peak memory as a second curve.
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator  # noqa: E402

OUT = Path(__file__).resolve().parent / "out"
CM = 1 / 2.54

STAGES = [  # key, label, colour
    ("png_median_s", "PNG (render_pedigree)", "#3b6fb6"),
    ("svg_median_s", "interactive SVG", "#d1453b"),
    ("layout_median_s", "layout", "#e69a35"),
    ("parse_median_s", "parse", "#5e2b7e"),
]


def main() -> None:
    results = json.loads((OUT / "scaling.json").read_text())
    meta = json.loads((OUT / "meta.json").read_text())
    n = [r["n"] for r in results]
    # bench.py --svg-only: same pedigrees up to 20,000, no PNG, matplotlib never imported
    svg_path = OUT / "scaling_svg.json"
    svg = json.loads(svg_path.read_text()) if svg_path.exists() else None
    if svg:
        assert not any(r["matplotlib_loaded"] for r in svg)

    fig, (ax_t, ax_m) = plt.subplots(1, 2, figsize=(17 * CM, 7 * CM), layout="constrained")
    for key, label, colour in STAGES:
        # PNG from the main run; SVG, layout and parse from the SVG-only run when there is one
        runs = results if key == "png_median_s" or svg is None else svg
        ax_t.plot([r["n"] for r in runs], [r[key] for r in runs], "o-", color=colour, label=label,
                  ms=3, lw=1.2)
    ax_t.set(xscale="log", yscale="log", xlabel="individuals", ylabel="time (s, median of "
             f"{meta['repeats']})")
    ax_t.legend(frameon=False, fontsize=7)
    ax_t.set_title("a", loc="left", fontweight="bold")

    ax_m.plot(n, [r["peak_rss_mb"] for r in results], "o-", color="#3b6fb6", ms=3, lw=1.2,
              label="with matplotlib (PNG and SVG)")
    if svg:
        ax_m.plot([r["n"] for r in svg], [r["peak_rss_mb"] for r in svg], "o-", color="#d1453b",
                  ms=3, lw=1.2, label="without matplotlib (SVG only)")
        ax_m.legend(frameon=False, fontsize=7)
    ax_m.set(xscale="log", yscale="log", xlabel="individuals",
             ylabel="peak memory (MB, whole process)")
    ax_m.yaxis.set_major_locator(FixedLocator([20, 50, 100, 200, 500, 1000, 2000, 5000]))
    ax_m.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:,.0f}"))
    ax_m.yaxis.set_minor_locator(NullLocator())
    ax_m.set_title("b", loc="left", fontweight="bold")

    for ax in (ax_t, ax_m):
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=7)
        ax.xaxis.label.set_size(8)
        ax.yaxis.label.set_size(8)

    fig.text(0.0, -0.04, f"pypedigree {meta['pypedigree']}, Python {meta['python']}, "
             f"{meta['cpu']}, {meta['ram_gb']} GB RAM", fontsize=6, color="#666666")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"figS6_scaling.{ext}", dpi=300, bbox_inches="tight")
        print(f"wrote {OUT / f'figS6_scaling.{ext}'}")


if __name__ == "__main__":
    main()
