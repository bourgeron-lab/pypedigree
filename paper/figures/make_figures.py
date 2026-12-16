# /// script
# requires-python = ">=3.10"
# dependencies = ["pypedigree==1.0.0"]
# ///
"""Regenerate the paper's figures from the synthetic inputs in figures/data/.

    uv run figures/make_figures.py

Outputs go to figures/out/, named after the figure they make (PNG and PDF). Only
synthetic data may be used here. Individuals are named as the NSGC numbers them
(I-1, II-3...: generation, then position from the left).

Figure 1 (fig1, 17 cm wide, pedigrees drawn as vectors, 6 pt text):
- a: the NSGC 2022 notation, on an invented four-generation family (fig1a_notation.ped);
- b: four phenotypes in quadrants and four PGS on the z scale, one curve per person
  (fig1b_family.ped; no values beside the markers, they do not fit at half width);
- c: a generated 60-person pedigree with 5 loops (fig1c_large.ped, written by this
  script from a fixed seed with the benchmark's generator).
Supplementary Fig. S1 (figS1_notation): every NSGC 2022 symbol pypedigree draws, one
invented mini-pedigree per cell (built in code with PedigreeBuilder), 16 cm wide, 6 pt.
Supplementary Fig. S2 (figS2_traits): phenotype overlays for cohort data,
- a: a quartet with three quantitative scores (SRS T-score, IQ, ADHD-RS) as bands, SRS and
  IQ in clinical steps, ADHD-RS as a gradient, and the proband's de novo variant as an
  a_ annotation below II-1 (figS2a_quantitative.ped);
- b: a quartet with four diagnoses in quadrants and four PGS (figS2b_binary_pgs.ped);
- c: two parents with their PGS and four children with their pTDT deviations for three
  PGS (figS2c_ptdt.ped, written by this script from invented parent and child PGS).
Supplementary Fig. S3 (figS3_loops): one family (figS3_loops.ped, written by this
script; birth year under each symbol, a first-cousin marriage) drawn four times, with
sibling_order "auto" or "birth" and loops "duplicate" or "cross", 16 cm wide, 6 pt.
Supplementary Fig. S4 (figS4_circular): the Fig. 1c pedigree in the circular layout,
drawn at the supplement's text width (16 cm) with its legend at 6 pt; labels hidden, as
in Fig. 1c.
Supplementary Fig. S5 (figS5_embedded): the interactive SVG inlined in a host page, with
a host CSS hook, a click highlighting relatives and a tooltip (screenshot with headless
Chrome; without Chrome, only the page figS5_page.html is written).

The intermediate files (each panel alone, the legends, the page and its screenshot)
are written to figures/out/ too.
"""

from __future__ import annotations

import importlib.util
import random
import shutil
import subprocess
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.image as mpimg  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402

import pypedigree  # noqa: E402
from pypedigree import (  # noqa: E402
    PedigreeBuilder,
    PedigreeStyle,
    compute_layout,
    parse_pedigree,
    render_interactive_svg,
    render_pedigree,
)
from pypedigree.config import resolve_style  # noqa: E402
from pypedigree.symbols import UNITS_PER_POINT  # noqa: E402

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OUT = HERE / "out"
CM = 1 / 2.54
PAGE_WIDTH, PAGE_HEIGHT = 1000, 560  # CSS px of the demo page
PAGE_MIN_FONT = 14  # smallest CSS font size on the page
CHROME = Path("/Applications/Google Chrome.app/Contents/MacOS/Google Chrome")


MIN_FONT_PT = 6  # journal minimum for printed text


def style(**kw) -> PedigreeStyle:
    s = PedigreeStyle(dpi=300)
    if hasattr(s, "min_font_size"):  # pypedigree >= 0.7.0 (#51)
        s.min_font_size = MIN_FONT_PT
    for k, v in kw.items():
        setattr(s, k, v)
    return s


def panel_a() -> None:
    """Fig. 1a: 2022 notation on an invented family (NOT1)."""
    ped = parse_pedigree(DATA / "fig1a_notation.ped")
    for ext in ("png", "pdf"):
        render_pedigree(ped, style=style(), output=OUT / f"fig1a_notation.{ext}")


def panel_b() -> None:
    """Fig. 1b: three generations, four phenotypes, four PGS (synthetic family SYN1)."""
    ped = parse_pedigree(DATA / "fig1b_family.ped")
    for layout in ("quadrants", "bands"):
        for ext in ("png", "pdf"):
            render_pedigree(ped, style=style(phenotype_layout=layout, **FAMILY_PGS),
                            output=OUT / f"fig1b_{layout}.{ext}")


def write_fig1c_input() -> Path:
    """Generate the 60-person looped pedigree with the benchmark's generator."""
    spec = importlib.util.spec_from_file_location("bench", HERE.parent / "benchmarks" / "bench.py")
    bench = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(bench)
    bench.P_CONSANGUINEOUS = 0.25  # more loops than the benchmark, to show them
    rows = bench.generate_family(60, "SYN2", random.Random(7))
    path = DATA / "fig1c_large.ped"
    header = bench.HEADER[:7] + ["b_trait_A"]
    lines = ["\t".join(header)] + ["\t".join(r[:8]) for r in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def panel_c() -> None:
    """Fig. 1c: a generated pedigree with loops, hierarchical and circular."""
    ped = parse_pedigree(write_fig1c_input())
    fam = next(iter(ped.families.values()))
    loops = sum(1 for u in fam.unions if u.is_consanguinous)
    print(f"fig1c: {len(fam.individuals)} nodes, {loops} consanguineous unions")
    for ext in ("png", "pdf"):
        render_pedigree(ped, style=style(), output=OUT / f"fig1c_hierarchical.{ext}")
        render_pedigree(ped, style=style(), output=OUT / f"fig1c_circular.{ext}", circular=True)


PAGE = """<!doctype html>
<html lang="en"><head><meta charset="utf-8"><title>Cohort browser (demo)</title>
<style>
  body {{ font: 14px/1.35 -apple-system, Helvetica, Arial, sans-serif; margin: 0; color: #222; }}
  header {{ background: #1f3a5f; color: #fff; padding: 8px 16px; font-weight: 600; font-size: 16px; }}
  main {{ display: grid; grid-template-columns: 235px 1fr; gap: 14px; padding: 10px 16px; }}
  aside table {{ border-collapse: collapse; width: 100%; font-size: 14px; }}
  aside td, aside th {{ border-bottom: 1px solid #ddd; padding: 2px 5px; text-align: left; }}
  aside tr.variant td {{ background: #fff4d6; }}
  .card {{ border: 1px solid #ddd; border-radius: 6px; padding: 8px; }}
  /* Host-page hook: pypedigree writes the css_class column on each node */
  .pypedigree .node.variant .shape {{ stroke: #e0a100; stroke-width: 0.08; }}
</style></head>
<body>
<header>Cohort browser &mdash; family SYN1 (synthetic demo page)</header>
<main>
<aside>
  <h3 style="margin:2px 0 6px;font-size:15px">Individuals</h3>
  <table><tr><th>ID</th><th>variant</th></tr>{rows}</table>
  <p style="font-size:14px;color:#666">Rows and outlined symbols come from the same
  <code>css_class</code> column; the page styles them, pypedigree does not.</p>
</aside>
<div class="card">{svg}</div>
</main>
<script>
// Run at the end of the body (not on load), so the screenshot always shows it.
(function () {{
  const node = id => document.querySelector('.pypedigree .node[data-id="' + id + '"]');
  node('{click}').dispatchEvent(new MouseEvent('click', {{bubbles: true}}));
  node('{hover}').dispatchEvent(new MouseEvent('mouseenter'));
}})();
</script>
</body></html>
"""


def figure_embedded() -> None:
    """Supplementary Fig. S5: the interactive SVG in a host page (screenshot)."""
    src = (DATA / "fig1b_family.ped").read_text().splitlines()
    carriers = {"I-4", "II-2", "III-1", "III-4"}  # NSGC numbering (generation-position)
    lines = [src[0] + "\tcss_class\tdata_variant"]
    for line in src[1:]:
        iid = line.split("\t")[1]
        lines.append(line + ("\tvariant\tGENE1 c.100A>G" if iid in carriers else "\tnoncarrier\tnone"))
    path = OUT / "figS5_family.ped"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    ped = parse_pedigree(path)
    svg = render_interactive_svg(ped, style=style(font_size=13, **FAMILY_PGS), show_legend=False, id_prefix="syn1-", responsive=True)
    rows = "".join(
        f'<tr class="{"variant" if i in carriers else ""}"><td>{i}</td>'
        f'<td>{"GENE1 c.100A&gt;G" if i in carriers else ""}</td></tr>'
        for i in [ln.split("\t")[1] for ln in src[1:]])
    html_path = OUT / "figS5_page.html"
    # The page clicks one individual (relatives highlighted) and hovers another (tooltip).
    # Check they exist: after the IDs were renamed, stale ones failed silently in the page.
    click, hover = "III-1", "III-4"
    ids = set(next(iter(ped.families.values())).individuals)
    missing = {click, hover} - ids
    if missing:
        raise SystemExit(f"figS5: no individual {sorted(missing)} in the S5 family")
    html_path.write_text(PAGE.format(svg=svg, rows=rows, click=click, hover=hover),
                         encoding="utf-8")
    if not CHROME.exists():
        print("figS5: Chrome not found, wrote the page only")
        return
    shot = OUT / "figS5_screenshot.png"
    subprocess.run([str(CHROME), "--headless=new", "--hide-scrollbars",
                    "--force-device-scale-factor=2", f"--window-size={PAGE_WIDTH},{PAGE_HEIGHT}",
                    "--virtual-time-budget=3000", f"--screenshot={shot}",
                    html_path.as_uri()], check=True, capture_output=True)


def legend_image(ped, st: PedigreeStyle, path: Path, dpi: int = 600) -> Path:
    """pypedigree's own legend for `ped`, saved alone (the legend axes of its figure)."""
    fig = render_pedigree(ped, style=st)
    legend_ax = fig.axes[-1]
    # Since 0.9.1 the legend axes end at the frame's outline: pad them so its stroke is kept.
    bbox = legend_ax.get_tightbbox(fig.canvas.get_renderer()).padded(4 * fig.dpi / 72)
    fig.savefig(path, dpi=dpi, bbox_inches=bbox.transformed(fig.dpi_scale_trans.inverted()))
    plt.close(fig)
    # Keep only what is drawn in the legend axes.
    img = mpimg.imread(path)
    ink = (img[..., :3] < 0.98).any(axis=2)
    rows, cols = ink.any(axis=1).nonzero()[0], ink.any(axis=0).nonzero()[0]
    pad = int(dpi * 0.02)
    img = img[max(rows[0] - pad, 0):rows[-1] + pad, max(cols[0] - pad, 0):cols[-1] + pad]
    plt.imsave(path, img)
    return path


def place_image(ax, path: Path, xy, align, dpi: int = 600, fig_dpi: float = 300) -> None:
    """Put a PNG at its physical size (saved at `dpi`), at `xy` in axes fraction."""
    from matplotlib.offsetbox import AnnotationBbox, OffsetImage

    # OffsetImage scales by dpi / 72 itself (dpi_cor), so this gives physical size
    img = OffsetImage(mpimg.imread(path), zoom=72 / dpi)
    ax.add_artist(AnnotationBbox(img, xy, xycoords="axes fraction", box_alignment=align,
                                 frameon=False, pad=0))


def label(ax, text: str) -> None:
    ax.text(0, 1, text, transform=ax.transAxes, fontsize=10, fontweight="bold",
            va="top", ha="left")


PED_MAX_H = 7.0  # cm, the tallest a pedigree of Fig. 1a/b may be
PED_MARGINS = dict(x=0.02, y=0.04)


def natural_height(ped, st: PedigreeStyle, width_cm: float, max_h: float) -> float:
    """Height (cm) a pedigree takes at `width_cm` wide, with Fig. 1's margins."""
    fig = plt.figure(figsize=(width_cm * CM, max_h * CM))
    ax = fig.add_axes((0, 0, 1, 1))
    render_pedigree(ped, style=st, ax=ax)
    ax.margins(**PED_MARGINS)
    (x0, x1), (y0, y1) = ax.get_xlim(), ax.get_ylim()
    plt.close(fig)
    return min(max_h, width_cm * abs(y1 - y0) / abs(x1 - x0))


SUPP_WIDTH_CM = 16.0  # text width of the supplement (A4, 2.5 cm margins)


def drawn_bbox(ax):
    """Display bbox of what is drawn in `ax` (shapes, lines, text), not of the axes box.

    ax.get_tightbbox() counts the invisible frame and background, which span the whole
    axes; this counts only artists with ink, the radial labels included.
    """
    from matplotlib.axis import Axis
    from matplotlib.spines import Spine
    from matplotlib.text import Text
    from matplotlib.transforms import Bbox

    renderer = ax.figure.canvas.get_renderer()
    boxes = []
    # Not ax.findobj(): it walks into the (hidden) axes' ticks and their labels.
    drawn = [c for c in ax.get_children()
             if c is not ax.patch and not isinstance(c, (Axis, Spine)) and c.get_visible()]
    for art in (a for c in drawn for a in c.findobj()):
        if not art.get_visible():
            continue
        if isinstance(art, Text) and not art.get_text().strip():
            continue  # the axes' empty titles
        try:
            bb = art.get_window_extent(renderer)
        except (AttributeError, NotImplementedError, TypeError):
            continue
        if bb.width > 0 or bb.height > 0:
            boxes.append(bb)
    return Bbox.union(boxes)


def figure_circular() -> None:
    """Supplementary Fig. S4: the Fig. 1c pedigree in the circular layout, at page width.

    Drawn into a figure as wide as the supplement's text, so nothing is scaled when it
    is placed there, with labels hidden as in Fig. 1c. The legend is pypedigree's own,
    at 6 pt, saved from a standalone render and placed under the circle, as in Fig. 1.
    """
    fig_dpi = 300
    ped = parse_pedigree(DATA / "fig1c_large.ped")
    st = style(font_size=MIN_FONT_PT, **LEGEND)
    leg = legend_image(ped, st, OUT / "legend_circular.png")
    leg_h = mpimg.imread(leg).shape[0] / 600 * 2.54
    width_cm, pad_cm, gap_cm = SUPP_WIDTH_CM, 0.1, 0.3
    ped_h = width_cm  # the circle, at equal aspect; white space trimmed below
    height_cm = pad_cm + ped_h + gap_cm + leg_h + pad_cm
    fig = plt.figure(figsize=(width_cm * CM, height_cm * CM), dpi=fig_dpi)

    def box(top, h):  # full-width axes rectangle, measured from the top in cm
        return (0, (height_cm - top - h) / height_cm, 1, h / height_cm)

    ax = fig.add_axes(box(pad_cm, ped_h))
    render_pedigree(ped, style=st, ax=ax, circular=True, show_labels=False)
    ax.set_anchor("N")
    # The drawing is less tall than wide: put the legend right
    # under what is drawn, then save the figure cropped to its content.
    fig.canvas.draw()
    drawn = drawn_bbox(ax).transformed(fig.transFigure.inverted())
    leg_top = drawn.y0 - gap_cm / height_cm
    lax = fig.add_axes((0, leg_top - leg_h / height_cm, 1, leg_h / height_cm))
    lax.set_axis_off()
    place_image(lax, leg, (0.5, 1.0), (0.5, 1), fig_dpi=fig_dpi)
    fig.canvas.draw()
    sizes = sorted({round(t.get_fontsize(), 2) for t in fig.findobj(matplotlib.text.Text)
                    if t.get_text().strip()})
    print(f"figS4_circular: drawn {width_cm:.0f} cm wide, cropped to its content; "
          f"text sizes (pt): {sizes}")
    # Crop to the ink of the circle and the legend (bbox_inches="tight" would keep the
    # whole axes box, its invisible frame included).
    from matplotlib.transforms import Bbox
    crop = Bbox.union([drawn_bbox(ax), drawn_bbox(lax)]).transformed(fig.dpi_scale_trans.inverted())
    crop = crop.padded(pad_cm * CM)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"figS4_circular.{ext}", dpi=fig_dpi, bbox_inches=crop)
    plt.close(fig)


def composite() -> None:
    """Figure 1, 17 cm wide: pedigrees drawn as vectors into one figure.

    Each pedigree is drawn by render_pedigree into the figure's own axes (no
    legend is drawn that way); each legend is pypedigree's own, saved from a
    standalone render and placed right under its pedigree. a and b are
    top-aligned at their natural heights, so neither leaves white space.
    """
    fig_dpi = 300
    # Panels a and b are drawn about 3 and 1.5 times smaller than pypedigree's text
    # scale: text_scale (pypedigree >= 1.0, #145) keeps room for the marks at that size.
    small = style(font_size=6, text_scale=3.0)
    tiny = style(font_size=4)
    ped_a = parse_pedigree(DATA / "fig1a_notation.ped")
    ped_b = parse_pedigree(DATA / "fig1b_family.ped")
    ped_c = parse_pedigree(DATA / "fig1c_large.ped")
    leg_style = style(font_size=6, **LEGEND)
    leg_a = legend_image(ped_a, leg_style, OUT / "legend_a.png")
    leg_b = legend_image(ped_b, style(font_size=6, **LEGEND, **FAMILY_PGS), OUT / "legend_b.png")

    shot = OUT / "figS5_screenshot.png"
    page = None
    if shot.exists():
        img = mpimg.imread(shot)
        ink = (img[..., :3] < 0.97).any(axis=2)  # crop the page's white margins
        rows, cols = ink.any(axis=1).nonzero()[0], ink.any(axis=0).nonzero()[0]
        page = img[rows[0]:rows[-1] + 1, cols[0]:cols[-1] + 1]

    # Each pedigree takes its natural height at the column's width (at most
    # PED_MAX_H), top-aligned, with its own legend right under it; the a/b block
    # is as tall as the taller of the two stacks, so neither leaves white space.
    width_cm = 17.0
    left_cm, right_cm, top_cm, bottom_cm = 0.6, 0.085, 0.1, 0.085
    col_gap_cm, leg_gap_cm, row_gap_cm, c_h = 0.25, 0.15, 0.35, 4.2
    col_w = (width_cm - left_cm - right_cm - col_gap_cm) / 2
    small_b = style(font_size=6, text_scale=1.5, **FAMILY_PGS)
    cols = []
    for ped, leg, name, st in ((ped_a, leg_a, "a", small), (ped_b, leg_b, "b", small_b)):
        ped_h = natural_height(ped, st, col_w, PED_MAX_H)
        leg_h = mpimg.imread(leg).shape[0] / 600 * 2.54
        cols.append((ped, leg, name, st, ped_h, leg_h))
    block = max(ped_h + leg_gap_cm + leg_h for *_, ped_h, leg_h in cols)
    height_cm = top_cm + block + row_gap_cm + c_h + bottom_cm
    fig = plt.figure(figsize=(width_cm * CM, height_cm * CM), dpi=fig_dpi)
    print(f"fig1: {width_cm:.0f} x {height_cm:.1f} cm (a {cols[0][4]:.1f} + legend "
          f"{cols[0][5]:.1f}, b {cols[1][4]:.1f} + legend {cols[1][5]:.1f}, c {c_h:.1f} cm)")

    def box(x_cm, top, w, h):  # axes rectangle from cm, measured from the top
        return (x_cm / width_cm, (height_cm - top - h) / height_cm, w / width_cm, h / height_cm)

    # a: notation; b: phenotypes and PGS; each legend under its pedigree.
    for i, (ped, leg, name, st, ped_h, leg_h) in enumerate(cols):
        x = left_cm + i * (col_w + col_gap_cm)
        ax = fig.add_axes(box(x, top_cm, col_w, ped_h))
        render_pedigree(ped, style=st, ax=ax)
        ax.margins(**PED_MARGINS)
        ax.set_anchor("N")
        label(ax, name)
        lax = fig.add_axes(box(x, top_cm + ped_h + leg_gap_cm, col_w, leg_h))
        lax.set_axis_off()
        place_image(lax, leg, (0.5, 1.0), (0.5, 1), fig_dpi=fig_dpi)

    # c: large looped pedigree, hierarchical, full width
    ax = fig.add_axes(box(left_cm, top_cm + block + row_gap_cm,
                          width_cm - left_cm - right_cm, c_h))
    render_pedigree(ped_c, style=tiny, ax=ax, show_labels=False)
    ax.margins(0.01)
    label(ax, "c")

    # Report the smallest text actually printed
    fig.canvas.draw()
    sizes = sorted({round(txt.get_fontsize(), 2) for a in fig.axes for txt in a.texts
                    if txt.get_text().strip()})
    print(f"fig1: pedigree text sizes (pt): {sizes}")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"fig1.{ext}", dpi=fig_dpi)
    plt.close(fig)

    # Supplementary Fig. S5: the interactive SVG embedded in a host page
    if page is not None:
        h_cm = (width_cm - 0.4) * page.shape[0] / page.shape[1] + 0.4
        fig = plt.figure(figsize=(width_cm * CM, h_cm * CM), dpi=fig_dpi)
        ax = fig.add_axes((0.012, 0.0, 0.988, 1.0))
        ax.imshow(page)
        ax.set_axis_off()
        fig.canvas.draw()
        shown_mm = ax.get_window_extent().width / fig_dpi * 25.4
        css_px_mm = shown_mm / (page.shape[1] / 2)  # screenshot is at 2x
        print(f"figS5: {width_cm:.0f} x {h_cm:.1f} cm; smallest page text "
              f"{PAGE_MIN_FONT * css_px_mm / 0.3528:.1f} pt")
        for ext in ("png", "pdf"):
            fig.savefig(OUT / f"figS5_embedded.{ext}", dpi=fig_dpi)
        plt.close(fig)


# Conventional phenotype colours (pypedigree's KNOWN_PHENOTYPE_COLORS), reused for the
# matching scores and PGS so a trait has one colour across the figure.
AUTISM, ID, ADHD, EPILEPSY = "#386eb2", "#d34436", "#e59635", "#5e287e"
PGS_COLORS = {"PGS_autism": AUTISM, "PGS_ADHD": ADHD, "PGS_intelligence": ID,
              "PGS_epilepsy": EPILEPSY}
# Fig. 1b (and the S5 page): four PGS on the z scale, ±2 SD marked, in the traits' colours.
FAMILY_PGS = dict(pgs_scale="zscore", pgs_colors=PGS_COLORS)
# No title or sex row, tighter rows (pypedigree#67); British spelling (#79).
LEGEND = dict(legend="minimal",
              legend_text={"key_note": "Coloured: affected \u00b7 white: unaffected \u00b7 grey: unknown"})
TRAITS_A = dict(
    LEGEND,
    phenotype_layout="bands",
    phenotype_labels={"SRS": "SRS T-score"},
    band_text="value",  # the values only, in the legend's order (SRS, IQ, ADHD-RS)
    phenotype_colors={"SRS": AUTISM, "IQ": ID, "ADHD-RS": ADHD},
    # Clinical steps (pypedigree#57): SRS-2 T-score 60 mild, 66 moderate, 76 severe;
    # IQ < 70 intellectual disability, 70-84 borderline (gi_IQ: low = full colour).
    gradient_bins={"SRS": [60, 66, 76], "IQ": [70, 85]},
    gradient_bin_labels={"SRS": [None, "mild", "moderate", "severe"],  # pypedigree#81
                         "IQ": ["ID", "borderline", None]},
    gradient_bin_label_position="inside",  # names in the legend's steps (pypedigree#90)
    # ADHD-RS has no single cut-off (age and sex percentiles): white at 0, full colour
    # at the scale's maximum.
    gradient_diverging={
        "ADHD-RS": {"min": 0, "mid": 0, "max": 54, "color_low": "white", "color_high": ADHD},
    },
)
PTDT_COLORS = {f"pTDT_{t}": c for t, c in
               (("autism", AUTISM), ("ADHD", ADHD), ("intelligence", ID))}
TRAITS_PGS = dict(LEGEND, pgs_scale="zscore", pgs_colors=PGS_COLORS | PTDT_COLORS,
                  show_pgs_values=True)

# Panel c: invented PGS (z-scores) of the parents and children. The parents' PGS and the
# children's pTDT deviation are drawn: (child - mid-parent) / SD(mid-parent), with SD(mid-parent)
# = sqrt(1/2) for unrelated parents and a standardised PGS, so that it is N(0, 1)
# under no over-transmission (Weiner et al. 2017).
PTDT_TRAITS = ("autism", "intelligence", "ADHD")
PTDT_PARENTS = {"I-1": (0.2, 0.5, -0.1), "I-2": (0.6, 0.1, 0.4)}  # father, mother
PTDT_CHILDREN = (  # id, sex, autism (2 = autistic), year of birth, PGS
    ("II-1", 1, 2, 2008, (1.9, -0.3, 0.5)),
    ("II-2", 2, 2, 2010, (1.4, 0.4, 0.9)),
    ("II-3", 1, 1, 2013, (0.3, 0.7, 0.0)),
    ("II-4", 2, 1, 2016, (0.5, 0.2, 0.3)),
)


def write_figS2c_input() -> Path:
    """Write the pTDT family: children's deviations computed from the invented PGS."""
    sd_mid = 0.5 ** 0.5
    header = ["FID", "IID", "PAT", "MAT", "SEX", "PHENO", "DOB", "TWINS", "DECEASED",
              "PROBAND", "b_autism"] + [f"PGS_{t}" for t in PTDT_TRAITS] + [
              f"pTDT_{t}" for t in PTDT_TRAITS]
    na = ["NA"] * len(PTDT_TRAITS)
    lines = ["\t".join(header)]
    for iid, sex, year in (("I-1", 1, 1977), ("I-2", 2, 1979)):
        lines.append("\t".join(["SYN5", iid, "0", "0", str(sex), "1", str(year), "0", "0",
                                "0", "1"] + [f"{v:.1f}" for v in PTDT_PARENTS[iid]] + na))
    for iid, sex, aff, year, pgs in PTDT_CHILDREN:
        dev = [(c - (f + m) / 2) / sd_mid
               for c, f, m in zip(pgs, PTDT_PARENTS["I-1"], PTDT_PARENTS["I-2"], strict=True)]
        lines.append("\t".join(["SYN5", iid, "I-1", "I-2", str(sex), str(aff), str(year), "0", "0",
                                "1" if iid == "II-1" else "0", str(aff)]
                               + na + [f"{d:.2f}" for d in dev]))
    path = DATA / "figS2c_ptdt.ped"
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


def figure_traits() -> None:
    """Supplementary Fig. S2: quantitative scores, diagnoses with PGS, pTDT."""
    fig_dpi = 300
    panels = (
        ("a", "Quantitative scores", parse_pedigree(DATA / "figS2a_quantitative.ped"), TRAITS_A),
        ("b", "Diagnoses and PGS", parse_pedigree(DATA / "figS2b_binary_pgs.ped"), TRAITS_PGS),
        ("c", "Parents' PGS and children's pTDT deviations",
         parse_pedigree(write_figS2c_input()), TRAITS_PGS),
    )
    for key, _, ped, kw in panels:  # standalone panels, with pypedigree's own legend
        for ext in ("png", "pdf"):
            render_pedigree(ped, style=style(**kw), output=OUT / f"figS2{key}.{ext}")
    legends = {key: legend_image(ped, style(font_size=6, **kw), OUT / f"legend_S2{key}.png")
               for key, _, ped, kw in panels}

    width_cm = 17.0
    size = {k: mpimg.imread(p).shape[:2] for k, p in legends.items()}
    leg_h = {k: h / 600 * 2.54 + 0.3 for k, (h, _) in size.items()}
    leg_w = {k: w / 600 * 2.54 for k, (_, w) in size.items()}
    print("figS2 legends (cm): " + ", ".join(
        f"{k} {leg_w[k]:.1f} x {leg_h[k] - 0.3:.1f}" for k in legends))
    # a's and b's legends side by side, each under its panel, if each fits its column
    paired = max(leg_w["a"], leg_w["b"]) <= width_cm / 2 - 0.3
    heights = ([5.6, max(leg_h["a"], leg_h["b"]), 4.0, leg_h["c"]] if paired
               else [5.6, leg_h["a"], leg_h["b"], 4.0, leg_h["c"]])
    height_cm = sum(heights) + 0.25 * (len(heights) - 1)
    fig = plt.figure(figsize=(width_cm * CM, height_cm * CM), dpi=fig_dpi)
    gs = fig.add_gridspec(len(heights), 2, height_ratios=heights, width_ratios=[1, 1],
                          hspace=0.25 * len(heights) / sum(heights), wspace=0.06,
                          left=0.035, right=0.995, top=0.985, bottom=0.005)
    print(f"figS2: {width_cm:.0f} x {height_cm:.1f} cm")
    top = ((0.5, 1.0), (0.5, 1))
    if paired:
        slots = {"a": (gs[0, 0], fig.add_subplot(gs[1, 0]), top),
                 "b": (gs[0, 1], fig.add_subplot(gs[1, 1]), top),
                 "c": (gs[2, :], fig.add_subplot(gs[3, :]), top)}
    else:  # one row each, a's left-aligned, b's right-aligned
        slots = {"a": (gs[0, 0], fig.add_subplot(gs[1, :]), ((0.0, 1.0), (0, 1))),
                 "b": (gs[0, 1], fig.add_subplot(gs[2, :]), ((1.0, 1.0), (1, 1))),
                 "c": (gs[3, :], fig.add_subplot(gs[4, :]), top)}
    for key, title, ped, kw in panels:
        ped_slot, lax, (xy, align) = slots[key]
        ax = fig.add_subplot(ped_slot)
        render_pedigree(ped, style=style(font_size=6, **kw), ax=ax)
        ax.margins(x=0.02, y=0.12)
        label(ax, key)
        ax.annotate(title, (0, 1), xycoords="axes fraction", xytext=(10, 0),
                    textcoords="offset points", fontsize=7, va="top", ha="left")
        lax.set_axis_off()
        place_image(lax, legends[key], xy, align, fig_dpi=fig_dpi)
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"figS2_traits.{ext}", dpi=fig_dpi)
    plt.close(fig)


# --- Supplementary Fig. S3: sibling order and loops ---

def write_loops_input() -> Path:
    """Siblings A (1950), B (1952), C (1955), D (1958) of G1 x G2. A's son A1 marries
    D's daughter D1 (first cousins, a loop); C marries Cw, of the F1 x F2 family.
    Birth years as DOB (sibling order) and as an a_ annotation (written under each
    symbol). Same family as make_option_figures.py's figOpt_order."""
    header = ["FID", "IID", "PAT", "MAT", "SEX", "PHENO", "DOB", "a_born"]

    def row(iid, pat, mat, sex, year, pheno=1):
        return ["LOOP1", iid, pat, mat, sex, pheno, year, year]

    rows = [
        row("G1", 0, 0, 1, 1920), row("G2", 0, 0, 2, 1922),
        row("F1", 0, 0, 1, 1925), row("F2", 0, 0, 2, 1927),
        row("A", "G1", "G2", 1, 1950), row("B", "G1", "G2", 2, 1952),
        row("C", "G1", "G2", 1, 1955), row("D", "G1", "G2", 2, 1958),
        row("Aw", 0, 0, 2, 1951), row("Bh", 0, 0, 1, 1950), row("Dh", 0, 0, 1, 1956),
        row("Cw", "F1", "F2", 2, 1956), row("Cs", "F1", "F2", 1, 1959),
        row("A1", "A", "Aw", 1, 1975), row("A2", "A", "Aw", 2, 1977),
        row("B1", "Bh", "B", 2, 1978), row("B2", "Bh", "B", 1, 1980),
        row("C1", "C", "Cw", 1, 1982),
        row("D1", "Dh", "D", 2, 1981), row("D2", "Dh", "D", 1, 1984),
        row("E1", "A1", "D1", 1, 2005, pheno=2), row("E2", "A1", "D1", 2, 2008),
    ]
    path = DATA / "figS3_loops.ped"
    lines = ["\t".join(header)] + ["\t".join(str(v) for v in r) for r in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return path


# pypedigree 1.0.0 grows the generation gap for annotation lines but not for the ID
# label enlarged by text_scale, so at this scale the years under the parents reach
# their children's sibship line (2.0 by default): more room between the rows.
LOOPS_GENERATION_GAP = 2.8

LOOP_PANELS = (  # (sibling_order, loops, panel title)
    ("auto", "duplicate", "Sibling order: auto, loops: duplicate (defaults)"),
    ("birth", "duplicate", "Sibling order: birth, loops: duplicate"),
    ("auto", "cross", "Sibling order: auto, loops: cross"),
    ("birth", "cross", "Sibling order: birth, loops: cross"),
)


def figure_loops() -> None:
    """Supplementary Fig. S3: one family drawn with each choice of sibling_order x loops.

    2 x 2 panels at the supplement's text width, pedigrees drawn as vectors into the
    figure's axes, all at one scale (the largest at which the widest fits its column),
    so symbols and text are the same size in every panel. No legend: one affected
    person, named in the caption.
    """
    fig_dpi = 300
    ped = parse_pedigree(write_loops_input())
    width_cm, ncols, gap_cm, title_cm = SUPP_WIDTH_CM, 2, 0.4, 0.45
    col_w = (width_cm - gap_cm) / ncols
    margins = dict(x=0.02, y=0.08)  # y: room for the years under the bottom row

    def extents_at(text_scale: float) -> tuple[list[PedigreeStyle], list[tuple[float, float]]]:
        """Styles and data extents (layout units, with margins) of the four panels."""
        styles = [style(font_size=MIN_FONT_PT, text_scale=text_scale, sibling_order=o,
                        loops=lp, generation_gap=LOOPS_GENERATION_GAP)
                  for o, lp, _ in LOOP_PANELS]
        extents = []
        for st in styles:
            f = plt.figure()
            a = f.add_axes((0, 0, 1, 1))
            render_pedigree(ped, style=st, ax=a)
            a.margins(**margins)
            (x0, x1), (y0, y1) = a.get_xlim(), a.get_ylim()
            extents.append((abs(x1 - x0), abs(y1 - y0)))
            plt.close(f)
        return styles, extents

    # The layout keeps room for text at text_scale (pypedigree#145): set it to the scale
    # the panels are printed at, which itself depends on how wide the layout is.
    text_scale = 1.0
    for _ in range(6):
        styles, extents = extents_at(text_scale)
        cm_per_unit = col_w / max(w for w, _ in extents)
        pt_per_unit = cm_per_unit / 2.54 * 72
        wanted = round(1 / (UNITS_PER_POINT * pt_per_unit), 2)
        if abs(wanted - text_scale) < 0.05:
            break
        text_scale = wanted
    sizes = [(w * cm_per_unit, h * cm_per_unit) for w, h in extents]
    row_h = [max(sizes[i][1] for i in range(r * ncols, r * ncols + ncols)) + title_cm
             for r in range(len(LOOP_PANELS) // ncols)]
    height_cm = sum(row_h) + gap_cm * (len(row_h) - 1) + 0.3  # + the last years
    fig = plt.figure(figsize=(width_cm * CM, height_cm * CM), dpi=fig_dpi)
    for i, ((_, _, title), st, (w, h)) in enumerate(zip(LOOP_PANELS, styles, sizes)):
        r, c = divmod(i, ncols)
        top = sum(row_h[:r]) + gap_cm * r  # cm from the top
        left = c * (col_w + gap_cm)
        ax = fig.add_axes((left / width_cm, (height_cm - top - title_cm - h) / height_cm,
                           w / width_cm, h / height_cm))
        render_pedigree(ped, style=st, ax=ax)
        ax.margins(**margins)
        fig.text(left / width_cm, 1 - top / height_cm, "abcd"[i], fontsize=10,
                 fontweight="bold", va="top", ha="left")
        fig.text((left + 0.45) / width_cm, 1 - (top + 0.05) / height_cm, title,
                 fontsize=7, va="top", ha="left")
    fig.canvas.draw()
    sizes_pt = sorted({round(t.get_fontsize(), 2) for t in fig.findobj(matplotlib.text.Text)
                       if t.get_text().strip()})
    print(f"figS3_loops: {width_cm:.0f} x {height_cm:.1f} cm, "
          f"{cm_per_unit:.2f} cm per layout unit, text_scale {text_scale}; "
          f"text sizes (pt): {sizes_pt}")
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"figS3_loops.{ext}", dpi=fig_dpi)
    plt.close(fig)


# --- Supplementary Fig. S1: NSGC 2022 notation chart ---

def _one(**kw) -> PedigreeBuilder:
    kw.setdefault("phenotype", "unaffected")
    return PedigreeBuilder().add_individual("x1", **kw)


def _parents(b: PedigreeBuilder | None = None) -> PedigreeBuilder:
    b = b or PedigreeBuilder()
    return (b.add_individual("p1", sex="male", phenotype="unaffected")
             .add_individual("p2", sex="female", phenotype="unaffected"))


def _kids(sexes, twin=None, **kw) -> PedigreeBuilder:
    b = _parents()
    ids = [f"c{i}" for i in range(len(sexes))]
    for i, s in zip(ids, sexes, strict=True):
        b.add_individual(i, sex=s, phenotype="unaffected", father="p1", mother="p2", **kw)
    if twin:
        b.add_twins(ids, twin)
    return b


def _couple(**union) -> PedigreeBuilder:
    return _parents().add_union("p1", "p2", **union)


def _adopted(kind: str) -> PedigreeBuilder:
    return _parents().add_individual("c0", sex="female", phenotype="unaffected",
                                    father="p1", mother="p2", adopted=kind)


def _two_partners() -> PedigreeBuilder:
    b = (PedigreeBuilder()
         .add_individual("w1", sex="female", phenotype="unaffected")
         .add_individual("m", sex="male", phenotype="unaffected")
         .add_individual("w2", sex="female", phenotype="unaffected"))
    b.add_individual("c1", sex="female", phenotype="unaffected", father="m", mother="w1")
    b.add_individual("c2", sex="male", phenotype="unaffected", father="m", mother="w2")
    return b


# (section, [(caption, builder, columns)]): 8 columns of 2 cm.
NOTATION_CELLS = [
    ("Individuals", [
        ("Man", _one(sex="male"), 1),
        ("Woman", _one(sex="female"), 1),
        ("Sex not known", _one(sex="unknown"), 1),
        ("Non-binary\nperson", _one(sex="female", gender="nonbinary"), 1),
        ("Transgender\nman", _one(sex="female", gender="man"), 1),
        ("Transgender\nwoman", _one(sex="male", gender="woman"), 1),
        ("Affected", _one(sex="male", phenotype="affected"), 1),
        ("Deceased", _one(sex="female", deceased=True), 1),
        ("3 men", _one(sex="male", count=3), 1),
        ("Number\nnot known", _one(sex="unknown", count="n"), 1),
        ("Proband, affected", _one(sex="female", phenotype="affected", proband=True), 1),
        ("Consultand", _one(sex="female", consultand=True), 1),
        ("Documented\nevaluation", _one(sex="male", evaluated="WGS: negative"), 1),
        ("Carrier", _one(sex="female", phenotypes={"cr_GENE": 1}), 1),
        ("Affected carrier", _one(sex="female", phenotype="affected", phenotypes={"cr_GENE": 1}), 1),
        ("Asymptomatic\ncarrier", _one(sex="female", asymptomatic=True), 1),
    ]),
    ("Pregnancy and assisted reproduction", [
        ("Pregnancy", _one(pregnancy="P"), 1),
        ("Spontaneous\nabortion", _one(pregnancy="SAB"), 1),
        ("Termination,\naffected", _one(pregnancy="TOP", phenotype="affected"), 1),
        ("Ectopic\npregnancy", _one(pregnancy="ECT"), 1),
        ("Stillbirth", _one(sex="male", pregnancy="SB"), 1),
        ("Gamete donor", _one(sex="female", art="D"), 1),
        ("Surrogate", _one(sex="female", art="S"), 1),
    ]),
    ("Childlessness and adoption", [
        ("No children\nby choice", _one(sex="male", childless="choice"), 1),
        ("Infertility", _one(sex="female", childless="infertility"), 1),
        ("Couple, no\nchildren by choice", _couple(childless="choice"), 1),
        ("Couple,\ninfertility", _couple(childless="infertility"), 1),
        ("Adopted in", _adopted("in"), 1),
        ("Adopted out", _adopted("out"), 1),
    ]),
    ("Relationships and twins", [
        ("Couple, children", _kids(["male", "female"]), 1),
        ("Separated", _parents().add_union("p1", "p2", broken=True)
                               .add_individual("c0", sex="male", phenotype="unaffected",
                                               father="p1", mother="p2"), 1),
        ("Consanguinity", _parents().add_union("p1", "p2", consanguineous=True)
                                   .add_individual("c0", sex="male", phenotype="affected",
                                                   father="p1", mother="p2"), 1),
        ("Two partners", _two_partners(), 2),
        ("Monozygotic twins", _kids(["female", "female"], "MZ"), 1),
        ("Dizygotic twins", _kids(["male", "female"], "DZ"), 1),
        ("Twins, zygosity\nnot known", _kids(["male", "male"], "TW"), 1),
    ]),
]

NOTATION_COL_W, NOTATION_CM_PER_UNIT = 2.0, 0.6  # cm per column, cm per layout unit


def figure_notation() -> None:
    """Supplementary Fig. S1: the NSGC 2022 notation as pypedigree draws it, one cell each.

    Each cell is a small invented pedigree built with PedigreeBuilder and drawn into its own
    axes at one scale (NOTATION_CM_PER_UNIT), at the supplement's text width, 6 pt text.
    IDs are hidden (their Text artists made invisible after drawing) so that the notes the
    notation writes under a symbol (AFAB, ECT, SB, an evaluation's result) stay.
    """
    path = OUT / "figS1_notation"
    st = style(font_size=MIN_FONT_PT)
    rows = []  # (section or None, [(caption, builder, span)], height_cm)
    for section, cells in NOTATION_CELLS:
        rows.append((section, None, 0.45))
        line, used = [], 0
        for c in cells:
            if used + c[2] > 8:
                rows.append((None, line, 0.0))
                line, used = [], 0
            line.append(c)
            used += c[2]
        rows.append((None, line, 0.0))
    # each pedigree's extent in layout units, from its own layout
    sized = []
    for section, line, h in rows:
        if line is None:
            sized.append((section, None, h, None))
            continue
        ext = []
        for caption, b, span in line:
            ped = b.build()
            fam = next(iter(ped.families.values()))
            lay = compute_layout(fam, resolve_style(st, ped.phenotype_names), labels=True)
            xs = [n.x for n in lay.nodes]
            ys = [n.y for n in lay.nodes]
            has_notes = any(n.notes or n.annotations for n in lay.nodes)
            ext.append((ped, (min(xs), max(xs), min(ys), max(ys)), has_notes))
        depth = max(e[1][3] - e[1][2] for e in ext)
        notes = any(e[2] for e in ext)
        h = 0.2 + (depth + st.shape_size) * NOTATION_CM_PER_UNIT + (0.75 if notes else 0.3) + 0.5
        sized.append((None, list(zip(line, ext)), h, depth))
    width = 8 * NOTATION_COL_W  # = SUPP_WIDTH_CM
    height = sum(r[2] for r in sized) + 0.2
    fig = plt.figure(figsize=(width * CM, height * CM), dpi=300)
    top = 0.1
    for section, line, h, depth in sized:
        if line is None:
            fig.text(0.1 / width, 1 - (top + 0.3) / height, section, fontsize=7,
                     fontweight="bold", va="baseline", ha="left")
            top += h
            continue
        x = 0.0
        for (caption, b, span), (ped, (x0, x1, y0, y1), _) in line:
            w = span * NOTATION_COL_W
            ax = fig.add_axes((x / width, 1 - (top + h) / height, w / width, h / height))
            render_pedigree(ped, style=st, ax=ax, show_legend=False)
            ids = set(next(iter(ped.families.values())).individuals)
            for t in ax.texts:
                if t.get_text() in ids:
                    t.set_visible(False)
            cx = (x0 + x1) / 2
            half_w = w / NOTATION_CM_PER_UNIT / 2
            sym_top = y1 + st.shape_size / 2 + 0.2 / NOTATION_CM_PER_UNIT  # 0.2 cm above the symbols
            ax.set_xlim(cx - half_w, cx + half_w)
            ax.set_ylim(sym_top - h / NOTATION_CM_PER_UNIT, sym_top)
            ax.set_aspect("auto")
            ax.set_axis_off()
            ax.text(0.5, 0.02, caption, transform=ax.transAxes, ha="center", va="bottom",
                    fontsize=MIN_FONT_PT, linespacing=1.1)
            x += w
        top += h
    fig.canvas.draw()
    sizes = sorted({round(t.get_fontsize(), 2) for t in fig.findobj(matplotlib.text.Text)
                    if t.get_text().strip() and t.get_visible()})
    print(f"figS1_notation: {width:.0f} x {height:.1f} cm; text sizes (pt): {sizes}")
    for ext in ("png", "pdf"):
        fig.savefig(path.with_suffix("." + ext), dpi=300)
    plt.close(fig)


def main() -> None:
    if OUT.exists():
        shutil.rmtree(OUT)
    OUT.mkdir()
    print(f"pypedigree {pypedigree.__version__}")
    panel_a()
    panel_b()
    panel_c()
    figure_embedded()
    composite()
    figure_circular()
    figure_traits()
    figure_loops()
    figure_notation()
    for path in sorted(OUT.iterdir()):
        print(f"wrote {path.relative_to(HERE.parent)}")


if __name__ == "__main__":
    main()
