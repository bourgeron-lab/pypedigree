"""The generation gap holds the text under a symbol, ID label included.

`_room_below_labels` widens the gap for the lines under the ID label in fixed
steps, enough at the default sizes. With text enlarged by `text_scale` (#145)
or `min_font_size`, the label itself outgrows the room: drawn at that scale,
a parent's annotation ran into their children's sibship line. The layout now
widens the gap until the whole block ends above that line; at the default
sizes nothing moves.

All pedigrees here are synthetic.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import pytest
from matplotlib.text import Text

from pypedigree import (
    PedigreeStyle,
    compute_layout,
    parse_pedigree_from_string,
    render_pedigree,
    symbols,
)
from pypedigree.models import EdgeType

# Three generations, a birth year written under everyone (an a_ annotation).
YEARS = (
    "FID\tID\tFather\tMother\tSex\tPheno\ta_born\n"
    "F\tG1\t0\t0\t1\t1\t1920\nF\tG2\t0\t0\t2\t1\t1922\n"
    "F\tA\tG1\tG2\t1\t1\t1950\nF\tAw\t0\t0\t2\t1\t1951\n"
    "F\tB\tG1\tG2\t2\t1\t1952\n"
    "F\tA1\tA\tAw\t1\t2\t1975\nF\tA2\tA\tAw\t2\t1\t1977\n"
)
PLAIN = "\n".join(line.rsplit("\t", 1)[0] for line in YEARS.splitlines()) + "\n"


def _family(text: str):
    return parse_pedigree_from_string(text).families["F"]


def _rows(style: PedigreeStyle, text: str) -> list[float]:
    return sorted({round(n.y, 6) for n in compute_layout(_family(text), style).nodes})


class TestDefaultUnchanged:
    @pytest.mark.parametrize(("text", "gap"), [(PLAIN, 2.0), (YEARS, 2.3)])
    def test_rows(self, text, gap):
        """At the default style the gap is as before: 2.0, plus 0.3 for a line below."""
        assert _rows(PedigreeStyle(), text) == pytest.approx([-2 * gap, -gap, 0.0])

    def test_labels_hidden(self):
        """Without labels nothing is drawn under the symbols: no extra room."""
        layout = compute_layout(_family(PLAIN), PedigreeStyle(text_scale=5.0), labels=False)
        assert sorted({round(n.y, 6) for n in layout.nodes}) == pytest.approx([-4.0, -2.0, 0.0])


def _drawn_at_scale(text: str, style: PedigreeStyle):
    """Draw into axes at the scale the layout plans text for:
    1 / units_per_point(text_scale) points per unit."""
    ped = parse_pedigree_from_string(text)
    layout = compute_layout(_family(text), style)
    xs = [n.x for n in layout.nodes]
    ys = [n.y for n in layout.nodes]
    pad = 1.5
    x0, x1 = min(xs) - pad, max(xs) + pad
    y0, y1 = min(ys) - pad, max(ys) + pad
    pt_per_unit = 1 / symbols.units_per_point(style.text_scale)
    fig = plt.figure(figsize=((x1 - x0) * pt_per_unit / 72, (y1 - y0) * pt_per_unit / 72))
    ax = fig.add_axes((0, 0, 1, 1))
    render_pedigree(ped, style=style, ax=ax, show_legend=False)
    ax.set_xlim(x0, x1)
    ax.set_ylim(y0, y1)
    return fig, ax, layout


def _text_crossing_sibship_lines(fig, ax, layout) -> list[str]:
    """Texts of the row above a sibship line whose ink reaches below it."""
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    to_data = ax.transData.inverted()
    boxes = []
    for t in ax.findobj(Text):
        if t.get_text().strip() and t.axes is ax and t.get_visible():
            bb = t.get_window_extent(renderer).transformed(to_data)
            boxes.append((t.get_text(), bb))
    hits = []
    for e in layout.edges:
        if e.edge_type is not EdgeType.SIBSHIP or e.start[1] != e.end[1]:
            continue
        y = e.start[1]
        lo, hi = sorted((e.start[0], e.end[0]))
        for text, bb in boxes:
            # the row above the line: text starting above it, over its span
            if bb.y1 > y and bb.x1 > lo and bb.x0 < hi and bb.y0 < y:
                hits.append(text)
    return hits


class TestTextAboveSibshipLine:
    @pytest.mark.parametrize(
        "style",
        [
            PedigreeStyle(),
            PedigreeStyle(text_scale=2.0),
            PedigreeStyle(font_size=6, min_font_size=6, text_scale=3.72),
            PedigreeStyle(text_scale=5.0),
            PedigreeStyle(min_font_size=14),
            PedigreeStyle(text_scale=3.72, labels="both"),
            PedigreeStyle(text_scale=3.72, loops="cross"),
        ],
        ids=["default", "x2", "paper", "x5", "min14", "both", "cross"],
    )
    @pytest.mark.parametrize("text", [PLAIN, YEARS], ids=["id", "id+year"])
    def test_drawn_at_scale(self, style, text):
        fig, ax, layout = _drawn_at_scale(text, style)
        try:
            assert _text_crossing_sibship_lines(fig, ax, layout) == []
        finally:
            plt.close(fig)
