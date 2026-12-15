# CLAUDE.md - PyPedigree Development Guide

## Project Overview

pypedigree is a Python package that generates publication-quality pedigree (family tree) diagrams
from standard pedigree files used in genetics research.

Architecture follows a strict four-stage pipeline:

```
Parser -> Data Model -> Layout Engine -> Renderer
```

Each stage is independently testable with no circular dependencies.

## Quick Reference

```bash
# Install (development mode with all dev dependencies)
uv sync --extra dev

# Install with pandas support
uv sync --extra dev --extra pandas

# Run the CLI
uv run pypedigree tests/data/basic/simple_trio.ped -o output.png

# Run as module
uv run python -m pypedigree tests/data/basic/simple_trio.ped --show

# Run all tests
uv run pytest

# Run tests with coverage
uv run pytest --cov=pypedigree --cov-report=term-missing

# Lint
uv run ruff check src/ tests/ web/

# Format
uv run ruff format src/ tests/ web/

# Type-check (CI's lint job runs it too)
uv run mypy
```

## Architecture

```
src/pypedigree/
  errors.py    -> Custom exceptions + warning categories (no dependencies)
  models.py    -> Data structures (depends on: errors)
  config.py    -> PedigreeStyle dataclass + style resolution (depends on: errors, models)
  colors.py    -> Color parsing as matplotlib.colors.to_rgb does, without matplotlib (no dependencies;
                  hands xkcd:/C0 colors to matplotlib only if installed)
  parser.py    -> File I/O + validation + pandas (depends on: models, errors; optional: pandas)
  layout.py    -> Coordinate math, incl. circular layout (depends on: models, config, symbols, errors)
  carriers.py  -> Carrier notation decisions shared by both renderers, no matplotlib (depends on: models, errors)
  symbols.py   -> Standard notation (pregnancies, adoption, childlessness, donors, gender, consultand):
                  decisions and geometry shared by layout and both renderers, no matplotlib (depends on: models)
  phenotypes.py -> Phenotype display decisions shared by both renderers: column modes, band colors/text,
                   legend rows and geometry, text fitted to bands; no matplotlib (depends on: models,
                   config, colors, carriers, symbols, errors)
  renderer.py      -> Matplotlib drawing (depends on: models, config, layout, carriers, phenotypes, symbols)
  svg_renderer.py  -> Interactive SVG rendering (depends on: models, config, layout, carriers, phenotypes, symbols)
  api.py           -> PedigreeBuilder fluent API (depends on: models, config, renderer, svg_renderer)
  batch.py         -> render_families / family_file_names: one file per family (#49) (depends on:
                      models, config, carriers, phenotypes; renderer or svg_renderer inside the function)
  canrisk.py   -> CanRisk files (#109) rewritten as pedigree text for _parse_text (depends on: errors)
  phenopackets.py -> GA4GH Phenopackets v2 Family/Pedigree JSON read as pedigree text; Pedigree export
                  (#108) (depends on: errors, models; parser.fam_rows inside the export)
  transmission.py -> pTDT deviations computed from the parents' PGS (#52) (depends on: config, errors, models)
  cli.py       -> Click CLI (depends on: parser, config; renderer and matplotlib only for PNG/PDF)
  __init__.py  -> Public re-exports (includes compute_layout_circular); render_pedigree and
                  render_family are imported lazily through a module __getattr__ (PEP 562)
  __main__.py  -> python -m entry point
```

## Key Design Rules

1. **layout.py never imports matplotlib.** It produces pure numeric
   coordinates in FamilyLayout dataclasses. More generally, only `renderer.py`
   imports matplotlib (and numpy) at module level: `import pypedigree`, the
   parser, the layout, `phenotypes.py` and the SVG writer must not load it
   (#8). The CLI, `PedigreeBuilder.render()` and `_repr_png_()` import it
   inside the function. Colors go through `pypedigree.colors`, whose tables
   must stay equal to matplotlib's (`TestColorsMatchMatplotlib`);
   `tests/test_light_import.py` checks in a fresh interpreter that
   matplotlib, numpy and pandas stay out of `sys.modules`, and that SVG output
   works with matplotlib blocked.

2. **Hierarchical edges are orthogonal.** Every edge `compute_layout` emits is
   horizontal or vertical, as pedigree nomenclature requires; an offset single
   child hangs from a short sibship-level segment. `TestOrthogonalDescent`
   checks this on every fixture and on the large synthetic pedigrees. (The
   circular layout uses straight and curved lines by design.)

3. **Sibship lines never overlap.** Rows first: `_assign_generations` puts founders on row 0,
   aligns partners and keeps children below parents, then `_lower_to_children` moves a set of
   people down (a group of partners and everyone hanging from it by a line as short as it can be)
   while that shortens more parent-child or original-duplicate lines than it lengthens, so
   founders whose son marries into a younger generation stand just above him and his copy, if
   any, stays in his row (`TestMarriedInFounders`, `complex/married_in_founders.ped`). It runs once
   per loop-breaking pass, so it is kept cheap (groups looked up once, an early return when no line
   has slack, starts only from groups reaching one); `tests/test_lower_to_children.py` compares it
   with the plain algorithm; `run()` starts
   blocks from the top rows down, so such an in-law family is placed after the lineage it
   married into and the copy is the son's, never his wife's father's.
   `PedigreeStyle.sibling_order` "birth" (`layout.SIBLING_ORDERS`, `check_sibling_order`) leaves
   `_children_group`'s order alone (no first/within/last), and `loops_to_break` also copies a
   child drawn beside a partner elsewhere out of birth order; two siblings who are partners stay
   side by side. `tests/test_sibling_order.py`. `PedigreeStyle.loops` "cross" (`LOOP_MODES`,
   `check_loops`; the circular layout forces "duplicate"): `loops_to_break` returns only a
   partnership's own remote partner (entries `(ui, other)` keyed by `ui`, a relationship line
   through symbols); `_sibship_lanes` gives overlapping sibship spans of a row lanes below the
   usual height (widest on top, `_LANE_ROOM`, `_LANE_STEP_HOPS` x `hop_radius`), passed to
   `_compute_edges` and `_compute_twin_connectors`; `_with_hops` puts `symbols.hop_path` in the
   `waypoints` of each solid horizontal line a vertical one crosses. The SVG draws an edge with
   waypoints as a polyline. Rule 3 holds per height. `tests/test_crossing_lines.py`. `_HierarchicalPlacer` packs each union's
   descendants as a block against its neighbours' contours, so two couples'
   children never interleave. Loops are drawn side by side unless that
   stretches a sibship line over another one; then `_place_hierarchically`
   duplicates the partner and lays out again. To make that rare,
   `_children_group` orders each sibship so a loop's branches meet: a child
   whose line leads to a partner in a family placed later goes last, one whose
   line leads to a partner already drawn goes first, and the two ends of a loop
   closing inside the sibship (cousins marrying) go together just before the
   last ones, so a sibling marrying out never parts them. `loops_to_break` breaks
   one loop per tangle (group of overlapping lines) per pass, the one
   stretching the widest line, and every tangled loop only after half of
   `_MAX_LOOP_BREAKING_PASSES`. Don't add passes that move nodes individually
   after placement (the old sweep / barycenter / refinement passes broke
   this). `TestSibshipSeparation` checks it; `TestLoopDuplicates` guards the
   duplicate count. The dotted line joining the two copies is routed by
   `_route_duplicate_arcs` (#149): up from the top of each copy (`_ARC_EXIT` half-sizes off centre),
   across the band between the row's tops and its sibship lines, which holds no symbol, and down,
   with rounded corners (`DuplicateArc.waypoints`); overlapping lines of a row get separate lanes,
   the shorter lower. Copies in two rows (a parser copy for a partner from a younger generation)
   are joined through the gap beside the upper copy facing the lower one, the first not between a
   couple (`couples`, their descent line) and clear of the rows between, else past the row's end:
   across the lower band, up, across the upper band (`TestCopiesInTwoRows`). Corners by `_rounded`.
   The circular layout keeps the curve (`curvature`). `tests/test_duplicate_arcs.py`. A partner normally takes the side given by the
   partnership's order, but the end twins of a twin group take theirs on the
   group's outer side (`_twin_outer_sides`), so no spouse sits between twins
   under the twin connector; loop partners keep their forced right side.
   `TestTwinSpouses` checks it. The "?" of unknown zygosity is placed in points from the
   connector's apex (`symbols.twin_mark_offset`: down the widest gap between lines, its ink
   `TWIN_MARK_GAP_EM` from each, #139), as the evaluation asterisk is from an outline. A
   separated couple (`Union.is_broken`) gets two slashes across its relationship line
   (`symbols.separation_marks`, #141, in half symbol sizes like the other line notation): between
   the left partner and the line of descent when `EdgeLayout.has_descent`, the line stopping round
   them; the circular layout draws that line outline to outline.

   A proband's or consultand's marker sits at the lower left of the symbol,
   level with the labels. A PGS box goes on `NodeLayout.pgs_side` (#78): "right" for the right-hand
   partner of a couple with no partner on their right (`layout._pgs_right_side`), so no box sits on a
   partner line; `phenotypes.pgs_box_left` / `pgs_values_x` place box and values (far side) for both
   renderers, `symbols.pgs_box_near` measures from the shape's reach (a diamond's tip, grown round outer borders, #111),
   clears the evaluation asterisk and, for a struck-through symbol, the deceased
   line's end (`DECEASED_OVERSHOOT` + `PGS_DECEASED_MARGIN`, #80; the placer counts the extra over a
   square's box, `_pgs_extra`) and an adopted person's brackets (gap from the bracket's stroke, #136), and the placer keeps
   `style.pgs_box_room` (set by `apply_pgs_spacing`) right of such nodes (`_add(..., pgs_right)`). `_HierarchicalPlacer.marker_room` gives each of them
   the distance their left neighbour needs (`symbols.marker_clearance`, for the
   longest label of the generation, and the widest-reaching evaluation asterisk of the generation,
   `symbols.evaluation_mark_reach`, #143; text converted with
   `symbols.UNITS_PER_POINT`, the SVG's scale); only those needing more than
   the sibling gap are listed. It is applied while packing, not after: as a
   left margin on the contour (`_Block.add(sid, x, gen, left, right)`, via
   `_HierarchicalPlacer._add`) and as a wider couple gap when they are the
   partner on the right (`_couple_gap`); with children, that gap also keeps their marker off the
   line of descent in its middle (`symbols.descent_clearance`, `marker_reach`; the "P" sat on it). At the default style it is never
   needed, so nothing moves.

   Labels get room the same way (#41). `_label_reach` gives each node half
   its widest line of text (`symbols.label_width`: ID, then notes and
   annotations at `SMALL_TEXT_SCALE`; character widths of DejaVu Sans in
   `symbols._CHAR_EM`, checked against the font by `tests/test_label_spacing.py`,
   converted with `UNITS_PER_POINT`) plus half of `LABEL_GAP_EM`, for every
   labelled node. `_add` puts what reaches beyond half the sibling gap on both
   sides of the contour (the left side takes the larger of it and the marker
   margin) and `_couple_gap` widens a couple to the sum of both reaches, a
   short one included (it once counted as nothing beside a long one), and a couple
   with children to at least twice the larger reach, so each partner's text stays on
   its side of the descent line from the middle of the gap (#130). Labels
   that fit change nothing: at 8 pt no fixture moves (IDs up to ~13
   characters). `compute_layout(..., labels=show_labels)`; the circular layout
   calls `_place_hierarchically(..., labels=False)` and is unchanged. The SVG's
   `_family_extent` also widens the `viewBox` by labels wider than their symbol.
   The marker itself is sized in ems of the
   label font, never in layout units (`symbols.MARKER_ARROW_EM`,
   `MARKER_LETTER_GAP_EM`): the PNG draws the arrow and the right-aligned "P"
   as offsets in points from the tip (`annotate(..., textcoords="offset
   points")`), the SVG with `symbols.marker_points(tip, font_size * _PT)`. In
   layout units the arrow shrank to its head and the "P" covered it when a
   pedigree was drawn small (0.4.6). A curve's "PGS" caption goes above the curve
   for a proband or consultand, whose marker takes the place below
   (`phenotypes.pgs_caption_above`). `tests/test_proband_marker.py`.

   A family of exactly two founders, a man and a woman, with no union
   (parents whose child is missing) gets a placeholder child from
   `with_unknown_offspring()` before placement (`Individual.is_unknown_offspring`),
   so the couple, father left, and its descent line are laid out as usual; both
   renderers draw that node as a "?" (`symbols.unknown_offspring_anchor`) with no
   symbol, label or tooltip. The parsed `Family` is not modified.
   `tests/test_unknown_offspring.py` checks it.

4. **renderer.py never computes positions.** It only draws from
   pre-computed FamilyLayout objects. Keep drawing linear in the number of
   artists: `_render_layout` turns matplotlib's autoscaling off while it
   draws (otherwise each `fill_betweenx` re-fits the view to every artist)
   and `_finalize_axes` fits the view once. In figures `render_pedigree` makes (never
   with a caller's `ax`), after `tight_layout`: `_keep_text_scale` grows the figure until
   no hierarchical pedigree is drawn below `1 / symbols.units_per_point(style.text_scale)` points per
   unit, the scale the layout measures text at (`UNITS_PER_POINT` times `text_scale`, #145), while the drawing fits `_MAX_FIG_WIDTH_IN` x
   `_MAX_FIG_HEIGHT_IN` (`tests/test_text_scale.py`); then `_fit_view_to_content` shrinks each
   pedigree's axes to what is drawn plus `_VIEW_PAD_PT` at the same scale (limits and
   position together; text and the draw-time artists measured, shapes and lines taken
   from `dataLim`, so it stays one pass over the text; before it, `_same_scale` gives families side by side the
   smallest one's scale, the tops of their drawings level, #123), `_fit_figure` packs families
   `_FAMILY_GAP_PT` apart and makes the figure that size plus `_FIGURE_PAD_PT`, then the
   legend grows it downward and `_fit_legend_width` narrows the legend's axes to its frame
   and the figure to the wider of the two (`tests/test_figure_fit.py`). `fig_width` x
   `fig_height` only set the scale of a small pedigree. Never call `len(ax.patches)` or
   the like per node (each call walks all artists). `TestDrawingCost`. It supports waypoint-based
   polyline edges for curved/non-orthogonal connections (circular layout).
   The one exception is where a circular-layout label goes around its node,
   decided at drawing time from the text's real size (`_RadialLabels`).

5. **models.py has no I/O.** It is pure data structures.

6. **All visual parameters live in PedigreeStyle.** No magic numbers
   anywhere in layout or renderer code.

7. **Type hints on all public functions.** Google-style docstrings.

8. **Style resolution is centralized in `config.py`.** `resolve_style()` fills
   in pedigree-dependent style defaults (palette colors) and is pure and
   idempotent — it never mutates its argument. Every entry point (CLI,
   `PedigreeBuilder`, `render_pedigree`, `render_interactive_svg`) calls it, so
   the API and the CLI always produce the same figure. `apply_pgs_spacing()` is
   *not* idempotent: each renderer's entry point (`render_pedigree()`,
   `render_interactive_svg()`) applies it exactly once, and nothing else does.

9. **Phenotype display decisions are resolved once per figure, in
   `phenotypes.py`, and shared by both renderers.** `PhenotypeRender` maps each
   column to its effective mode (`binary`/`gradient`/`categorical`/`outline`/
   `carrier`/`pgs`) and, for categorical columns, to its value -> color mapping.
   `band_cell()` gives each band's color and text, `legend_rows()` the legend's
   rows. With `phenotype_layout` "auto" (the default since 0.5.0) or "quadrants",
   `with_quadrants()` stores in
   `PhenotypeRender.quadrants` which quadrant each column or carrier source
   takes (`assign_quadrants()`: `phenotype_quadrants`, then the conventional
   quadrant of autism/ADHD/ID/epilepsy, then free ones in order; more than four
   columns fall back to bands, silently with "auto", with a warning with
   "quadrants"), `quadrant_box()`/`quadrant_center()`
   give the geometry (with an `up` sign for the SVG) and `quadrant_cell()` the
   fill and shorter text. With carrier sources but no band column,
   `with_quadrants()` assigns nothing: the symbol is drawn whole, as with bands,
   and the legend has no key; under "auto" a single source (one band column, no carrier
   column) is drawn whole too, as NSGC draws one condition (#108). Conventional colors (`KNOWN_PHENOTYPE_COLORS`,
   `known_phenotype()`) are applied in `config.resolve_style()`. The matplotlib renderer and the SVG renderer only translate these into
   artists or elements, so the PNG, its legend and the interactive SVG can never
   disagree. Put any new display decision there, not in a renderer. Nothing is
   cached in module-level state between renders.

10. **No module-level mutable state in the renderer.** Anything derived from a
   pedigree or a style is computed per call and passed down. Caching it at
   module level leaks between renders in one process (Jupyter, batch loops,
   web services) and makes output depend on render order.

11. **Diagnostics use the `Pedigree*Warning` categories** from `errors.py`, never
   a bare `UserWarning`, so callers can filter or escalate them. The CLI
   runs parsing, style resolution and rendering inside `cli._reported_warnings()`,
   which captures them with `warnings.catch_warnings` and re-emits each message
   once as `Warning: <message>` on stderr, before "Saved". `TestRenderWarnings`
   checks it for every output, on a real stderr too.

12. **Standard notation is decided in `symbols.py`.** `models.Notation` holds an
    individual's pregnancy, adoption, childlessness, assisted-reproduction role,
    gender identity and consultand flag. `symbols.py` decides what they look like
    (shape sex from gender, AMAB/AFAB and "SB"/"ECT" notes, triangle and bracket
    geometry, the letter inside) with no matplotlib, and functions whose result
    is not symmetric top to bottom take an `up` sign so the SVG (y down) uses
    them too. The layout copies the decisions into `NodeLayout` (`sex`,
    `is_deceased`, `notes`, `marker_depth`) and emits the childlessness marker as
    `EdgeType.CHILDLESS` edges and an adopted-in child's line as dashed, so both
    renderers draw them without knowing about notation.

13. **The legend panel derives its own geometry, from the font.** `legend_metrics()`
    (in `phenotypes.py`) returns a `LegendMetrics` from the row count and
    `style.font_size` (`LegendMetrics.font`: more, with `min_font_size`, so its
    row text reaches it; captions through `caption_fs()`, never below it); one
    legend unit is a fixed multiple of that font size
    (`LEG_UNIT_X_EM`, `LEG_UNIT_Y_EM`), so text and swatches scale together and
    never with the figure. Both renderers use it: `_add_legend_axes()` grows the
    matplotlib figure downward by the panel height rather than taking a share of
    the pedigree's, and `_svg_legend()` places the panel below the pedigree.
    Each row type has its own drawing function; the quadrant key row is two
    rows tall (`LegendRow.slots`, `legend_slot_count()`, `legend_row_centers()`),
    is drawn before the Affected/Unaffected/Unknown captions, and takes its
    layout from `quadrant_key_geometry()`. With `legend` "compact" (the "auto"
    default with quadrants) two or more binary columns of the key become one
    `binary_shared` row (first swatch striped with their colors, #56). The PGS
    row's `key` (score name, color) is placed by `legend_key_items()`: a dash
    then the name, measured with `symbols.text_width`, after the label. Legend geometry constants
    (`LEG_*`) are not user-tunable style. `TestLegendPhysicalSize` checks it. The header
    (#67) is placed by `legend_metrics` too (`title`, `title_y`, `sex_y`, `content_top`): the
    title and the sex row are optional, and `legend_spacing` multiplies the row height and every
    gap, but a row is never shorter than its swatch, `LEG_CAPTION_GAP` and a caption line, so
    gradient and category captions keep clear of the next row (at 1.0 that floor is never
    reached). With "minimal" the quadrant key has one symbol (`LegendRow.single_symbol`,
    `QuadrantKeyGeometry.circle` None) and its binary columns get no row, only a `key_note` row
    (`KEY_ROW_KINDS`, drawn with the key) under it. Below the last row, `legend_metrics(...,
    bottom_captions)` adds room for captions hanging under its swatch (`legend_caption_lines`,
    `CAPTIONED_ROW_KINDS`; frame inset and pad), only when they need it (#77). The PGS row wraps (#68): both renderers get
    their rows and metrics from `legend_layout(rows, style)`, which sets the row's `wrap_right`
    (the widest other row's end, `legend_row_right`, or up to `legend_max_width`, never less) and
    its `lines`, and counts the extra lines (`legend_metrics(..., extra_lines)`, `m.line_h`).
    `pgs_row_layout` gives the caption's lines and each key item's `line`: one line when it fits,
    else caption first (wrapped between words if too long), then the key under its text, broken
    between scores. `legend_row_centers` returns a wrapped row's first-line centre. The PGS row's
    icon (#159) is the figure's box, upright: `pgs_icon_geometry` (box in ems of the legend font,
    `LEG_PGS_BOX_*_EM`; "high" / "low" from `LegendRow.high` / `.low`, the ±2 SD names from
    `LegendRow.tails`, none on "minmax", `legend_text` roles `pgs_high`, `pgs_low`, `pgs_plus_2sd`,
    `pgs_minus_2sd`), centred on the row's text; `PgsRowLayout.text_x` starts the text past its
    labels; `pgs_row_extra_h` makes the row as tall (plus twice `caption_overhang` of the row above).

14. **Every text size comes from `PedigreeStyle.text_size(scale)`** (#51): `font_size`
    times the text's fraction, never below `min_font_size`. Fractions are named
    (`symbols.SMALL_TEXT_SCALE` notes/annotations, `BAND_TEXT_SCALE`, `NA_TEXT_SCALE`,
    `PGS_CAPTION_SCALE`, `phenotypes.QUADRANT_FONT_SCALE`, `LEG_TEXT_SCALE`); never write
    `style.font_size * 0.7` in a renderer. The layout measures labels with the same sizes
    (`symbols.label_width(label, below, size, below_size)`). Gaps around text follow its drawn size
    too (#66): the lines below a label start at `symbols.below_label_offsets` (each step the larger
    of `TEXT_LINE_STEP` and `TEXT_LINE_HEIGHT_EM` of the line above + `TEXT_LINE_GAP_EM` of its
    own), the "PGS" caption at `phenotypes.pgs_caption_offset` (the larger of 0.15 × half and half
    a dot + `PGS_CAPTION_GAP_EM`); the SVG converts with `_PT`, the PNG draws `renderer._OffsetText`,
    which moves itself at draw time at the figure's scale, and the layout's `_room_below_labels`
    uses the same offsets. At default sizes the fixed distances win, so nothing moves. `check_min_font_size()` runs
    with the other style checks. `tests/test_min_font_size.py` checks that no text of the
    PNG or SVG is below the minimum, on fixtures with every kind of text.

## File Format

See `docs/pedigree_standard.md` for the complete specification.

Standard 6-column format (TSV/CSV/space-separated):

| Col | Name | Values |
|-----|------|--------|
| 1 | family_id | Family identifier |
| 2 | sample_id | Individual identifier |
| 3 | paternal_id | Father's sample_id (0/NaN = unknown) |
| 4 | maternal_id | Mother's sample_id (0/NaN = unknown) |
| 5 | sex | 1=male, 2=female, 0/-9=unknown |
| 6 | phenotype | 1=unaffected, 2=affected, 0/-9=unknown |

Parent IDs with no row become phantoms keeping that ID (`_create_phantom_parents`,
which returns one warning message per missing parent); a child with one parent given
gets a `_phantom_*` parent with no label. `PedigreeBuilder.build()` calls the same function.

To keep some families, use `Pedigree.subset(ids)` (the CLI's `--family`, the web app,
`render_families`): it keeps `phenotype_names`, `phenotype_display_modes` and `annotation_names`,
and the whole pedigree as `source`. `Pedigree(families=...)` drops them, and the family is drawn
without bands, PGS curves or legend (#50). Both renderers resolve columns (`resolve_phenotype_render`:
AUTO modes, category colors; `resolve_carrier_scheme`) over `pedigree.column_scope` (`source`
or itself), since the parser normalised values over the whole file: a subset is drawn as in the
whole figure (#49). Decide anything else that depends on all values the same way.

`render_families` (`--output-dir`) checks the style once, then draws `subset([fid])` per family
into `family_file_names()` (safe characters, Windows device names, case-insensitive collisions
→ `_2` with a `PedigreeDataWarning`). A failing family is recorded and the others drawn; then
`PedigreeBatchError(written, failures)`; the CLI prints `Saved:` per file, `Error: family '<id>'`
per failure, exit 1. matplotlib figures are closed per family (`_save_figure`), only those it
opened. `tests/test_batch.py`.

Extended format adds:
- Column 7: date_of_birth (YYYYMMDD, YYYYMM, or YYYY)
- Column 8: twins (comma-separated TYPE:sample_id entries)
- Column 9: deceased (1=deceased, 0=alive)
- Column 10: proband (1=proband, 0=not proband)
- `css_class` column and `data_` prefixed columns: classes and `data-*` attributes on the
  individual's SVG node (`Individual.css_classes`, `.data_attributes`; validated by
  `parse_css_classes()` / `data_attribute_name()`; `node`, `dimmed` and pypedigree's own
  `data-*` names are reserved). Empty/./NA left out, 0 and -9 kept. Not drawn in the PNG.
- `not_sampled` column (aliases `inferred`, `unsampled`, `dummy`; 1/yes/true), by header name:
  `Individual.is_inferred`, a row never sampled (a "dummy"). Drawn dashed like a phantom
  (`NodeLayout.is_inferred`) but keeps label, phenotypes and `.fam` export; unlike
  `is_phantom`, it does not suppress bands. `tests/test_inferred.py`
- Columns with `a_` prefix: annotation columns (text displayed below individual's ID label, not phenotypes). Missing values (0, -9, NA, empty) produce no annotation line. Generation gap auto-increases when present.
- Standard notation columns, by header name (`_NOTATION_ROLES` in parser.py; codes
  case-insensitive, unknown code -> `PedigreeParseError` with the line):
  `pregnancy` (P/SAB/TOP/ECT/SB), `adopted` (in/out), `childless` (choice/infertility),
  `art` (D/S), `evaluated` (1/yes/true, or a result text written below; asterisk at the
  lower right, `symbols.evaluation_mark_placement`: a point on the outline and an offset in points to
  the ink's middle, half the stroke + the ink's half-extent + `EVALUATION_MARK_GAP_EM`, #110; round
  adoption brackets, `bracket_width=` puts it outside the right one (#134), `symbols.bracket_offset`; the PNG
  draws it with `annotate(..., textcoords="offset points")`, the SVG with
  `evaluation_mark_position(..., _PT)`), `gender_identity` (man/woman/nonbinary; `gender` means this only when
  a `sex` column is also present, otherwise it is the sex column), `consultand` (1).
  `build_notation()` accepts the same codes (used by `PedigreeBuilder`). #104 adds `count` (`number`;
  2+ or "n", `Notation.count`, written inside as the inner text, `symbols.inner_letter`; `_check_count_rows`:
  not a parent; left out of `fam_rows` exports with a warning; `parser._reclaim_phenotype_columns` reads a `count` /
  `asymptomatic` column as a phenotype, with a warning, when a value is not that notation or a counted row is a
  parent, as these names were before 0.10.0, #118), `asymptomatic` (`presymptomatic`;
  `symbols.asymptomatic_line`, overshooting by `ASYMPTOMATIC_OVERSHOOT`; `PhenotypeRender.asymptomatic`:
  `with_quadrants` draws bands under "auto", warns under "quadrants"; `warn_asymptomatic_sections`; legend
  row "asymptomatic") and a couple's childlessness (`childless` `choice:<ID>`, `Notation.childless_partner`;
  `parser.add_childless_unions` makes a `Union(childlessness=...)` with no children, also from
  `PedigreeBuilder.add_union(..., childless=)`; naming oneself raises, two different kinds warn and keep the
  first, #122; `layout._couple_childless_edges` with `symbols.couple_childless_segments` from the middle of the
  relationship line, its bars `half` + `CHILDLESS_STEM` away, below the partners' symbols (#124), outward in the
  circular layout; no individual marker or `marker_depth` then). `tests/test_nsgc_additions.py`. The inner letter
  "P"/"D"/"S" is always at the centre (#105), on a white backing over bands, quadrants or carrier
  sections; band and quadrant text keeps clear of it through `fit_text(..., letter=, offset=)` /
  `phenotypes.clear_of_letter` (a band's text moves right of it, `FittedText.dx`; a quadrant's gets
  less room).
- Columns 11+: extra phenotypes (requires header row with column names)

NSGC numbering (#125): `PedigreeStyle.labels` "id" (default), "generation", "both" (`symbols.LABEL_MODES`,
`layout.check_labels` raises `PedigreeError`). `layout._numbered` runs after `_build_nodes` (both layouts): every
labelled, non-duplicate node gets `symbols.generation_numbers(generations, x_positions, ...)` (Roman rank of the
level among levels holding someone numbered, then rank by x), a duplicate its original's; `NodeLayout.label` and
`.number` set; with "both" the ID becomes the first of `notes` and `_room_below_labels(..., extra_lines=1)`. Placement
still measures ID labels, and the order does not depend on their text. Circular: the hierarchical placement's
numbers. SVG: tooltip "Number: …", `data-number` (reserved: `RESERVED_DATA_ATTRIBUTES`). Web app select "labels".
`tests/test_nsgc_numbering.py`.

Smart header-based column mapping:
- When a header is present, columns are matched by name (not position)
- Any column after the core 5 (FID, ID, Father, Mother, Sex) that doesn't match
  a known structural name is treated as a phenotype column
- Supports aliases: Pat/Father/Dad, Pheno/Phenotype/Affected, etc.
- `ColumnMapping` dataclass in parser.py handles the name→role mapping
- `_parse_individual_mapped()` uses ColumnMapping instead of fixed indices.
  `_parse_text` uses it whenever the header has extra phenotype, annotation or
  notation columns, or a structural column outside the standard order
  (`ColumnMapping.is_positional`); only a header in the standard order goes
  through the positional `_parse_individual()`

Multi-phenotype support:
- Inline phenotypes parsed from columns 11+ when header is present
- Separate .pheno TSV file via `--pheno` CLI option
- Binary phenotypes: 1=unaffected (white), 2=affected (color), 0=unknown (grey), -9=no data (grey with "NA" text: `NA_FILL`, the grey of 0, and `NA_TEXT_COLOR`; a `cr_` band with no data too; `show_na_labels=False` / `--no-na-labels` drops the text, leaving plain grey)
- Not applicable (#107): `N/A` / `not_applicable` / `not applicable` (`parser.NOT_APPLICABLE_VALUES`) in an extra
  column → raw None (no data) and the name in `Individual.not_applicable` (copied to `NodeLayout` and duplicates;
  `PedigreeBuilder` takes "N/A"; `--pheno` files read it as no data). `band_cell` → `BandCell(not_applicable=True)`:
  white (`NOT_APPLICABLE_FILL`), as unaffected, no text, no mark and no legend row (the grey diagonal of 0.10.0 read
  as the deceased line, #120; `legend_text` role `not_applicable` still accepted, unused). A `cr_` band or quadrant
  that is N/A is white without "NA" (#121); alone, `cr_` columns divide the symbol for carriers only. Tooltip
  "name: not applicable" (carrier keys too). `band_has_no_data` is False for it; `all_bands_na` needs one no-data band
  among no-data-or-N/A ones. `pd.read_csv` makes "N/A" NaN unless `keep_default_na=False` (documented).
  `tests/test_not_applicable.py`, golden `not_applicable`
- When all bands are NA for an individual, a single centered "NA" is shown instead of repeating per band
  (`phenotypes.all_bands_na`, per band `band_has_no_data`: -9/NA, a missing category or no value at
  all; a 0 "unknown" or a category is a value. `tests/test_na_label.py`)
- Continuous phenotypes → color gradient bands
- PGS scale: `pgs_scale` ("zscore" default since 0.10.0, #106; "minmax", "percentile") decides the position on the curve
  (`phenotypes.warn_pgs_scale`: on "zscore", a PGS column with a value beyond `ZSCORE_MAX_ABS`, every value within
  `ZSCORE_TINY` (from 2 values not all 0), a spread under `ZSCORE_MIN_SD` (from 5) or a mean beyond `ZSCORE_MAX_MEAN`
  (from 3; #117: clinical trios and quartets) warns, over `pedigree.column_scope` minus duplicates, so every family gets
  one message):
  `active_curves(node, names, style)`, `pgs_position(z) = 0.5 + z * PGS_CURVE_SIGMA` on fixed scales,
  `pgs_tail_positions()` (±2 SD dotted lines; per box `box_tail_positions`), `pgs_value_text()` for the SVG tooltip. Curves (and the
  legend) are drawn even with no other phenotype column. `tests/test_pgs_scale.py`
- PGS boxes and dots (#147): `phenotypes.pgs_box_width` widens the boxes to hold an individual's dots
  (`pgs_dot_count`: the columns of the most numerous kind) side by side at full size at the style's
  text scale; each renderer passes it to `apply_pgs_spacing`, which adds the extra to the room and
  keeps the width in `style.pgs_box_width` (read through `phenotypes.box_width`, everywhere a box is
  placed or drawn). Drawn smaller than planned, `pgs_dot_size` shrinks the dots to fit (not below
  `PGS_DOT_MIN_PT`), at draw time in the PNG, at `pt` in the SVG; PNG dots have no edge, as SVG circles.
- PGS markers (#54): each score a solid line `PGS_MARKER_LINE_PT` wide across the box (#158, dashed
  before; the legend's key the same, a line with a dot in its middle) and a dot. Dots closer than `PGS_DOT_PT` are set side by side (`phenotypes.spread_dots`,
  `PGS_DOT_SPREAD` diameters apart, closer when the group would pass the box's width, #89); with `show_pgs_values` each value (`pgs_marker_text`:
  "+2.1"/U+2212 minus, percentile, 3 significant digits) is written left of the box, right-aligned,
  in the marker's color with a white halo (`PGS_VALUE_HALO_PT`; SVG `paint-order="stroke"`, PNG
  `patheffects.withStroke`), spread by `spread_labels` within the box height. The SVG decides at `_PT`
  (`_svg_pgs_values`); the PNG draws `renderer._PgsMarks`, an artist placing its dots and texts at
  draw time (its `get_children()` lets `findobj` see them). `pgs_values_width` (widest value +
  gap + `PGS_BOX_PAD`, at the SVG's scale) is passed to `apply_pgs_spacing(..., values_width)` and
  to the SVG viewBox. `tests/test_pgs_values.py`
- Several `o_` borders (#46): `phenotypes.outline_colors` gives one color per `o_` column the
  individual is affected in (column order); the first is the shape's outline (`OUTLINE_WIDTH_SCALE`
  × `shape_line_width`), the others lie `outline_ring_offsets` points further out (one border's
  width + `OUTLINE_RING_GAP_PT`), grown with `symbols.grown_half` (the diamond's vertices move
  √2/`DIAMOND_SCALE` times further). `with_outline_rings` stores the most borders one drawn
  individual has in `PhenotypeRender.outline_rings` (warns above `MAX_QUIET_OUTLINE_RINGS`);
  each renderer then applies `config.apply_outline_spacing(style, outline_reach(...))` once: both
  gaps widen by twice the reach and `label_offset` by the reach, for every symbol, so labels stay
  level. Per node, the PGS box, proband arrow, deceased line, brackets, asterisk and outside
  letter move by that node's own reach. The SVG draws `class="outline-ring"` shapes at `_PT`;
  the PNG draws `renderer._OutlineRings`, an artist sizing its patches in points at draw time
  (rotated with the node in the circular layout), and lifts the first border above the bands
  (zorder 5) so it is drawn whole, as wide as the others. Legend row `"outline_rings"`
  (`LEG_OUTLINE_RINGS_LABEL`), tooltip "Borders: …". Nothing changes when nobody has two.
  `tests/test_outline_rings.py`
- pTDT columns (#52): `config.is_ptdt_column` (`pTDT` prefix), drawn on a curve as a kind of its own
  (`is_pgs_column` stays PGS-only). `phenotypes.column_scale(name, style)` puts pTDT on "zscore"
  whatever `pgs_scale`. Legend: a "pgs" row of its own, `ptdt_legend_description()`; tooltip
  `curve_value_text` ("pTDT = +2.12").
- Curve kinds (#165): `config.curve_kind(name, style)` is a curve column's caption, its kind: the
  `curve_captions` entry, else "pTDT" / "PGS" by name, else the shown name of a column with a
  `curve_reference`; `is_curve_column(name, style)`. A `z_` column (`PhenotypeDisplayMode.CURVE`) gets
  its default caption in `curve_captions` from `resolve_style(style, names, display_modes)` (every
  caller passes `pedigree.phenotype_display_modes`). Effective mode "curve" (`PhenotypeRender.curve_names`;
  the legend row kind stays "pgs"). `curve_reference` (`{"IQ": {"mean": 100, "sd": 15}}`): `curve_zscore`
  = (x − mean) / sd, values written raw (`pgs_marker_values`), tooltip "IQ: 115 (z = +1.00, 84th
  percentile)"; without one a `z_` column is z-scores, checked by `warn_pgs_scale(..., style)` (separate
  "Curve column(s)" message). `check_curve_options` with the other style checks. One box per kind:
  `active_curves(node, names, style)` → [(kind, markers)] in column order (`kind_columns`), drawn by
  `renderer._draw_curve_box` / `svg_renderer._svg_curve_box` at `pgs_box_left(node, style, ring, index)`,
  index 0 nearest, each `box_width + style.pgs_box_gap` further out. `curve_spacing(nodes, names, style)`
  gives `apply_pgs_spacing` its `values_width`, `box_width`, `boxes` (`curve_box_count`, the most kinds one
  drawn individual has) and `box_gap` (`curve_box_gap`: values + `CURVE_BOX_GAP`, or the widest caption);
  with one box per person nothing changes. Legend: a row per kind (`curve_legend_description`: "IQ
  distribution (mean 100, SD 15)", no key when its one column is named as the kind).
  `tests/test_curve_traits.py`, golden `curve_traits`.
  `_assign_pgs_colors` colors each kind apart (pTDT_autism may share PGS_autism's color). Captions keep
  "±2 SD" and the pTDT formula together with no-break spaces (`NBSP`, `TWO_SD`) when a row wraps
- Computed pTDT (#52 step 2): `transmission.with_transmission(pedigree, style)`, first thing in both renderers (and
  `check_transmission` in `render_families`): with `pgs_transmission`, over `column_scope`, a copy of the pedigree
  where each child with two parents valued in `PGS_x` gets `pTDT_x` = (child − mid-parent) / `ptdt_midparent_sd`
  (√½ default), a duplicate parent read as its original; returns the computed names (a child then
  shows a PGS box and a pTDT box); a `pTDT_x` given in the file is kept, with a warning; a subset is re-subset from the computed whole.
  `--ptdt`. `tests/test_ptdt_computed.py`
- PGS columns: any column starting with `PGS` (case-insensitive) → gaussian distribution curve, upright,
  baseline near the box's right edge and peak to the left (`phenotypes.pgs_curve_base` / `pgs_curve_x`,
  `PGS_CURVE_MARGIN`, `PGS_CURVE_REACH`, both renderers; #126: turned clockwise it is the legend's bell,
  positive values on the right); markers and dots are unchanged. Multiple PGS columns (e.g. `PGS_autism`, `PGS_IQ`) show colored markers on a single curve. Marker colors via `pgs_colors` style option; unset ones are filled by `config._assign_pgs_colors` when there are several PGS columns (#53): a known phenotype's color (its column's in the figure if any), else the first of `DEFAULT_PGS_COLOR` + palette + extras not `_alike` any other score or band. One PGS column keeps `DEFAULT_PGS_COLOR` (now in `config.py`). `couple_gap` and `sibling_gap` auto-increase when PGS present.
- Colors from `phenotype_colors` in style JSON, or auto-assigned from palette
  (`config.resolve_style`): by position among all columns, lookalikes of known
  phenotypes skipped; when any color is fixed (known phenotype or user's), a
  color equal or `_alike` (CIE76 < 20, or an `_ALIKE_PAIRS` pair such as green
  and teal) to one in use is replaced by the first distinct one of the palette +
  `EXTRA_PHENOTYPE_COLORS`. With none fixed the palette order is kept exactly (no
  figure changes). Columns are never left grey since 0.6.1.
- Comma decimal separator: parser accepts `0,712` as `0.712` (European locale)
- Gradient band values always written, fitted to their place (#55, `band_text`, default "auto"):
  `phenotypes.cell_texts` gives the candidates ("name: value", then `BandCell.short`, the value),
  `band_room` / `quadrant_room` the width inside the symbol at the text's height
  (`symbols.shape_half_width_at`), and `fit_text` picks the first that fits, else the last
  smaller down to `min_font_size` or `FIT_FLOOR_SCALE` x `font_size`, else None. Widths in
  DejaVu Sans Bold (`symbols._CHAR_EM_BOLD`, `text_width(bold=True)`). The SVG calls it with
  `_PT`; the PNG draws `renderer._FittedText`, a `Text` that fits itself in `draw` and
  `get_window_extent` from the axes' transform (works with a caller's `ax`, a resize, a tight
  bbox). Same for quadrant text and every "NA". `tests/test_band_text.py` checks no SVG band
  text leaves its symbol or quadrant.
- AUTO mode (no prefix) is resolved **once per column** from all of its values:
  any string value -> categorical, any numeric value outside 0/1/2 -> gradient,
  otherwise binary. Never per individual, so a column cannot mix band types.

Additional PedigreeStyle fields:
- `curve_reference: dict[str, dict]`, `curve_captions: dict[str, str]` — a curve column's mean/SD and its
  box's caption (#165, see "Curve kinds"); `pgs_box_gap` (set by `apply_pgs_spacing`) between two boxes
- `pgs_colors: dict[str, str]` — curve column name → hex color for marker line (default: `#e74c3c` for one PGS column, distinct colors for several)
- `gradient_range: dict[str, list[float]]` — custom min/max for gradient normalization (e.g. `{"SRS": [40, 90]}`)
- `gradient_bins: dict[str, list[float]]` — clinical thresholds (#57): `phenotypes.bin_index` (a value
  at a cut-off goes up), `bin_color` (white to the column color in `len + 1` even steps, reversed for
  `gi_`), `bin_labels` ("< 60", "60–65", "≥ 76"); `band_cell` uses them before diverging and range;
  legend row kind `"binned"` (`LegendRow.bins`, `binned_row_geometry`: steps as wide as their limits,
  label after the bar); SVG tooltip "SRS: 70 (66–75)" (`bin_text`); `check_gradient_bins()` with the
  other style checks. With `gradient_range`, the gradient legend row writes its ends, not Low / High
- `gradient_bin_labels: dict[str, list[str | None]]` — step names (#81), lowest step up: `bin_names`
  (() when none named), `LegendRow.bin_names`; a named binned row has `lines=2` (`legend_layout`), its
  names one caption line under the limits (`BinnedGeometry.name_dy`), steps as wide as their names;
  `bin_text` "≥ 76, severe"; checked by `check_gradient_bins`. `legend_metrics(bottom_lines)` lets the
  last row's extra line hold part of its captions. Every gradient and binned bar is as wide as the
  widest (`LegendMetrics.bar_w`, `with_bar_width`, `legend_gradient_width`; `legend_bar_width` "own" keeps
  each its own, #95). The names of all swatch and bar rows start at one
  column, `LegendMetrics.name_x` (`with_name_column`, past the widest binned bar; `NAMED_ROW_KINDS`, #88)
- `gradient_bin_label_position: str | dict[str, str]` — "below" or "inside" (#90), `bin_label_position`:
  `LegendRow.names_inside`; `binned_row_geometry` widens steps to their names and gives `bar_h` (a line of
  names + padding when taller than a swatch); the row takes all of the growth, half above and half below (`LegendRow.extra_h`,
  `legend_metrics(extra_h)`, `legend_row_centers` moves its centre down by half, #94), which keeps the
  gap from the row above and the bottom margin of #77 exact. Names below their limits are one row line
  (`m.line_h`) under them, the line the row takes for them, so every row gap is the same (#94)
- `gradient_diverging: dict[str, dict]` — tricolor diverging gradient config (e.g. `{"IQ": {"min": 40, "mid": 100, "max": 160, "color_low": "#e74c3c", "color_high": "#2ecc71"}}`)
- `zero_pad_ids: int` — zero-pad IDs to this width (0 = no padding)
- `min_font_size: float | None` — smallest size of any text in points (None = no minimum, #51)
- `text_scale: float` — 1.0; how many times larger than by default everything sized in points is,
  relative to the symbols, for a pedigree drawn into one's own smaller axes (#145). Every place that
  converts points to layout units goes through `symbols.units_per_point(style.text_scale)`: the
  layout's room for labels, markers, the asterisk, PGS boxes and values (`upp=` of `label_width`,
  `marker_clearance`, `evaluation_mark_reach`, `pgs_box_near`, `text_width`), `outline_reach`,
  `pgs_values_width`, the SVG's `pt` (no module constant: each function takes it from its style) and
  `_keep_text_scale`. `config.check_text_scale` (both layouts, both renderers, `render_families`).
  `--text-scale`. `tests/test_text_scale_option.py`; the generation gap then also holds the enlarged ID label and
  every line under it above the sibship line below (`layout._gap_for_text`, `_SIBSHIP_HEIGHT`),
  `tests/test_text_gap.py`
- `band_text: str` — "auto" (fit, default), "name_value", "value" or "none" (#55)
- `show_pgs_values: bool` — write PGS values beside their markers (#54)
- `phenotype_labels: dict[str, str]` — names shown for columns (#56); everything shown goes through
  `phenotypes.display_name()` (label, else `_` as spaces) or `pgs_trait_name()` (the PGS key), never
  the raw column name: legend, quadrant key, band text, SVG tooltips, `carriers.label(..., shown)`
- `legend: str` — "auto" (compact with quadrants), "compact", "full" (#56) or "minimal" (#67); `check_legend()`
- `legend_title: str | None`, `legend_sex_symbols: bool`, `legend_spacing: float` (0.6–3) — the legend's
  header and spacing (#67). Read only through `phenotypes.legend_title()` / `legend_sex_symbols()` /
  `legend_spacing()`, which apply "minimal"'s defaults (no title, no sex row, 0.7) to options left at theirs
- `legend_text: dict[str, str]` — the legend's fixed wording by role (#79): `LEGEND_TEXT_DEFAULTS`,
  read through `phenotypes.legend_text(style, role)`, `legend_binary_captions`, `legend_sex_items` (the
  female symbol moves right for a long "male" text); `check_legend` rejects unknown roles with a
  suggestion. With "minimal" the frame hugs its content (`legend_min_right`)
- `legend_max_width: float | str | None` — widest the legend may be (cm, or "85mm"/"8.5cm"/"3.3in";
  `legend_max_width_inches()`); the PGS row wraps at it or at the widest other row (#68)
Warnings and errors:
- `PedigreeWarning` (base), `PedigreeStyleWarning`, `PedigreeDataWarning`
- Unknown keys in a style JSON warn with a suggested spelling (they are still ignored)
- Invalid colors raise `PedigreeError` naming the option, checked before any drawing

- Prefix-based display modes in column names:
  - `b_` → binary (color/white/grey/NA, no text by default)
  - `g_` → gradient (white→color continuous scale)
  - `gi_` → gradient inverted (color→white scale; high value = white, low = full color; for metrics where low = bad)
  - `o_` → outline (colored shape border, not a band; one border per `o_` column the individual is affected in, inner first)
  - `c_` → categorical (distinct color per unique string value)
  - `cr_` → carrier status of one gene or condition (0/1/2), drawn as a patterned section, not a band
  - `z_` → a normally distributed trait drawn on a curve in a box of its own, as a PGS (#165)
  - No prefix → auto-detect from data

## CLI Options

```bash
pypedigree INPUT.ped [OPTIONS]

-o, --output PATH        Output file path
--format [png|svg|pdf]   Output format (auto-detected from extension)
--family ID              Render only this family ID
--output-dir DIR         One file per family in DIR (not with -o/--show)
--export PATH            Also write .fam or .json (Phenopackets Pedigree): the six PED fields; alone, nothing drawn
--dpi INT                Output resolution (default: 150)
--show                   Display interactively instead of saving
--style PATH             JSON file with style overrides
--separator [tab|comma|space]  Force field separator
--pheno PATH             Separate .pheno TSV file with extra phenotype data
--annotations PATH       Separate TSV file with annotation text (displayed below IDs)
--outline-color COLOR    Shape/deceased outline color (e.g. 'grey', '#888888')
--carrier-notation [nsgc2022|legacy]  Carrier notation (default: nsgc2022)
--min-font-size PT       Smallest size of any text, in points (style `min_font_size`)
--text-scale X           Text and marks X times larger relative to the symbols (style `text_scale`)
--no-labels              Hide sample ID labels
--sibling-order [auto|birth]  Birth order (DOB, then file order); loops may move a child (auto) or not (birth)
--loops [duplicate|cross]  Loops with a person drawn twice (default) or crossing lines with hops
--labels [id|generation|both]  Sample IDs (default), NSGC numbers from the drawing (I-1, II-3), or both (style `labels`)
--canrisk-names          For a CanRisk file: its Name column as labels, where given and unique
--hpo-features           For a Phenopackets Family: each HPO term as a binary column
--ptdt                   Compute each child's pTDT deviation from the parents' PGS (style `pgs_transmission`)
--no-legend              Hide the phenotype legend
--show-phenotype-labels  Show YES/NO text inside binary phenotype bands
--no-na-labels           Do not write "NA" in bands with no data (style `show_na_labels`)
--pgs-scale [zscore|minmax|percentile]  PGS position: z-score (default), min-max over the pedigree (raw scores) or percentile
--show-pgs-values        Write each PGS value beside its marker (style `show_pgs_values`)
--phenotype-layout [auto|quadrants|bands]  Quadrants for 2-4 phenotypes, whole symbol for 1, bands beyond (auto, default), or one of them
--interactive            Generate interactive SVG with tooltips and click highlighting
--no-script              With --interactive: same SVG, no script or tooltip (`render_svg`)
--id-prefix PREFIX       With --interactive: prefix every id in the SVG
--responsive             With --interactive: width="100%", no height
--circular               Use circular/radial layout (founders at center, descendants on concentric rings)
--plink                  Parse as PLINK format (ignore genotype columns after col 6)
```

Circular layout (experimental from 1.0.0: drawing may change in 1.x): `compute_layout_circular` reuses `_place_hierarchically` and
wraps its x order around the circle (`_circular_positions`), so it inherits the
hierarchical guarantees (no interleaved sibships, loops broken with duplicates).
Shapes stay upright; `NodeLayout.label_angle` is the direction of the ID label,
radially outward. The renderer places these labels in `_RadialLabels`, an
artist that runs when the figure is drawn: text is in points and the geometry in
layout units, so whether a label fits is only known at the final scale (a figure
may be resized after `render_pedigree`). Each label tries `_RADIAL_LABEL_TURNS`
(outward, then turning to either side, never inward) and takes the first whose
text touches no line, patch outline or text of the axes, nor an earlier label
(`_label_obstacles`, `_box_hits`); otherwise the least touching one. Notes and
annotations follow it in points. `TestRadialLabels`. Twin connectors hang from the sibship arc, and
duplicate arcs are emitted as in the hierarchical layout. A lone founder couple at the centre is `couple_gap` apart, and PGS box
sides are decided by page x, not angle (#151). The renderer still
supports `NodeLayout.rotation` for API callers: rotated labels sit below the
rotated outline, band text is never upside down, and the proband marker stays
upright.

Interactive SVG: `svg_renderer.py` draws the same figure as `renderer.py`
(bands, outline colors, PGS curves, annotations, carrier notation, legend) from
the same `phenotypes.py` / `carriers.py` / `symbols.py` decisions, plus per-individual tooltips,
click highlighting and zoom/pan. Families are laid side by side; element ids are
generated (`f<family>n<node>`), never derived from sample IDs. Each node group
carries `data-id`, `data-parents/children/siblings` and `data-x`, `data-y`,
`data-size` (symbol centre and size in `#main-group` coordinates, which zoom/pan
transform) for host overlays; `TestSvgNodePositions` checks them. Text, titles and `data-*`
values go through `_xml` (escaped, non-ASCII as `&#NNNN;`): the output stays ASCII, so Python holds
it at one byte per character (a single "−" doubled the memory of a large SVG;
`tests/test_svg_ascii.py`, tests read it with `conftest.decode_char_refs`). Text is placed
with explicit baseline offsets (`_BASELINE_SHIFT`), not `dominant-baseline`,
which librsvg and older Inkscape ignore. Font sizes and line widths in points are
scaled by `pt = symbols.units_per_point(style.text_scale)` layout units per point (#145). No circular layout in the SVG.
Embedding (#4): `_wrap_svg` gives the root `class="pypedigree"` (`ROOT_CLASS`)
and scopes every CSS rule under it; `render_svg()` is the same drawing with
`_SvgWrap(interactive=False)` (no script, no tooltip group). `id_prefix` is
applied once, by `_prefix_ids` on the wrapped markup before the script is
appended: it rewrites ` id="`, `="url(#` and ` href="#` only, which text and
titles never contain because `html.escape` turns `"` into `&quot;`. So new ids
need no prefix at their call site, as long as they and their references use
those attribute forms. The script finds its own root (`document.currentScript
.closest('svg')`, else the last `svg.pypedigree`), looks elements up with
`[id="<prefix>..."]` inside it, never on `document`/`window`, and zooms on a
plain wheel only when the SVG is the document. `tests/test_svg_embedding.py`.

Validation warnings are printed to stderr as `Warning: <message>`.

## Testing

- All tests in `tests/` directory, mirroring `src/` structure
- Test data files in `tests/data/` with subdirectories: `basic/`, `consanguinity/`,
  `extended/`, `twins/`, `multi_partner/`, `phenotype/`, `plink/`, `format/`, `complex/`,
  `nomenclature/`
- **All fixtures are synthetic.** Never add pedigrees derived from real
  individuals, even pseudonymised — accession numbers and sample barcodes are
  pseudonyms, not anonymisation. See `tests/data/README.md`.
  - `tests/data/generate_fixtures.py` writes the generated ones from a fixed
    seed: `uv run python tests/data/generate_fixtures.py`. Among them,
    `complex/multigenerational.ped` (81 people, five generations, two loops) is
    the gallery's large example and a visual-regression golden
  - `tests/test_fixtures.py` asserts the files match the generator output and
    that no fixture carries an accession-shaped identifier or a populated DOB
- `conftest.py` sets matplotlib to Agg backend (no GUI windows)
- `tests/test_layout_large.py` — stress tests for large pedigrees (100-200 individuals)
- `conftest.py` generators: `generate_clinical_pedigree` (descent tree with outside
  partners, optional cousin marriages), `generate_realistic_pedigree` (every child
  marries into another branch: worst case for loops), deep and wide pedigrees
- `tests/visual/test_visual_regression.py` — comparison against golden images by
  changed-pixel count (a channel moving by > 0.1; fails above 0.01% of pixels or on
  any size change). Renders are pixel-reproducible across platforms and matplotlib
  3.7-3.10, so any failure is a real change; a mean over the image hid regressions.
  matplotlib 3.11 places text about a pixel lower, so outside `GOLDEN_MATPLOTLIB`
  (3.7 to <3.11) the comparison is skipped, not failed
  - Golden images in `tests/visual/golden/`; a failure writes `<name>.actual.png`
    and `<name>.diff.png` (changes in red) next to the golden
  - Regenerate: `uv run pytest tests/visual/ --regen-golden`
- `tests/test_api.py` — PedigreeBuilder programmatic API tests
- `tests/test_batch.py` — One file per family: file names, `render_families` (formats, failures,
  figures closed, same legend in every file), `--output-dir`
- `tests/test_carrier.py` — Carrier notation: NSGC 2022 sections and `cr_` columns, legacy half-fill / dot (model, parsing, rendering, API, CLI)
- `tests/test_light_import.py` — No matplotlib on import, parsing, layout, SVG or `--interactive` (fresh
  interpreter, matplotlib blocked); lazy `render_pedigree`; `pypedigree.colors` equal to `matplotlib.colors`
- `tests/test_svg_renderer.py` — Interactive SVG renderer (XML validity, nodes, tooltips, interactivity, CLI;
  `TestSvgPhenotypes` checks each band's color against `band_cell`, legend, PGS, outline, annotations;
  `TestSvgFixtures` renders every fixture and checks ids are unique; multi-family placement)
- `tests/test_svg_embedding.py` — SVG inlined in a page (#4): root class, scoped CSS, `id_prefix`
  (every id and reference), script scoped to its root, `render_svg()`, `responsive`, CLI options
- `tests/test_phenotype_resolution.py` — Style resolution (purity, idempotence),
  per-column AUTO mode detection, categorical color assignment, API/CLI parity,
  color validation
- `tests/test_layout_circular.py` — Circular layout: ring geometry, spacing,
  rotation, edge composition, arc waypoints, rendering across 15 fixtures
- `tests/test_legend.py` — Legend panel metrics, physical size and row composition
- `tests/test_inside_bar_room.py` — The same gap above a taller "inside" bar as above a swatch (#94)
- `tests/test_bin_names_inside.py` — Step names inside the legend's steps (#90)
- `tests/test_bin_names.py` — Names for the steps of `gradient_bins` (#81)
- `tests/test_legend_bar_width.py` — One width for all the legend's bars (#95)
- `tests/test_text_scale.py` — The PNG drawn no smaller than the layout's text scale, so long
  labels do not overlap; capped at the largest figure; circular layout left alone
- `tests/test_figure_fit.py` — The figure fitted to its pedigree and legend, same margin all round, same scale (PNG/PDF)
- `tests/test_legend_bottom.py` — The last legend row's captions inside the frame (#77)
- `tests/test_legend_compact.py` — Legend title, sex symbols, spacing and "minimal" (#67)
- `tests/test_ptdt.py` — pTDT deviation columns: z scale, captions, legend row, tooltip, colors (#52)
- `tests/test_curve_traits.py` — `z_` traits on a curve, `curve_reference`, `curve_captions`, one box per kind (#165)
- `tests/test_ptdt_computed.py` — pTDT deviations computed from the parents' PGS (#52 step 2)
- `tests/test_legend_name_column.py` — The names of swatch and bar rows in one column (#88)
- `tests/test_legend_text.py` — The legend's wording (`legend_text`), the minimal legend's frame (#79)
- `tests/test_legend_wrap.py` — The PGS legend row wrapped at the other rows or `legend_max_width` (#68)
- `tests/test_gradient_bins.py` — Clinical thresholds (`gradient_bins`) and a range's legend ends (#57)
- `tests/test_legend_labels.py` — Names shown (`phenotype_labels`, `_` as spaces), compact legend
  with quadrants, the PGS key (#56)
- `tests/test_outline_rings.py` — One border per `o_` column (#46): order, spacing, labels level,
  PGS box, tooltip, legend row, PNG borders in points, warning above three
- `tests/test_fixtures.py` — Fixture provenance: reproducibility and identifier scan
- `tests/test_deceased_pgs.py` — The deceased line clear of the PGS box (#80)
- `tests/test_nsgc_additions.py` — Several individuals in one symbol, asymptomatic carriers, a childless couple (#104)
- `tests/test_nsgc_numbering.py` — NSGC numbers from the drawing (#125): Roman numerals, order, duplicates, phantoms,
  "both", circular, SVG, CLI
- `tests/test_pgs_curve_side.py` — The PGS / pTDT curve's peak to the left, baseline on the right (#126)
- `tests/test_phenopackets.py` — Phenopackets v2 Family / Pedigree read, Pedigree written (#108)
- `tests/test_canrisk.py` — CanRisk files v1-v4 (#109): structure, target, cancers and N/A, annotations, PRS, errors
- `tests/test_not_applicable.py` — Not applicable (N/A) values: parsing, cells, drawn as unaffected, tooltip,
  `cr_` columns (#107, #120, #121)
- `tests/test_notation_clearance.py` — The evaluation asterisk's gap in ems, in PNG pixels too (#110),
  the inner letter at the centre with band text clear of it (#105), a diamond's PGS box (#111)
- `tests/test_pgs_dots_in_box.py` — Spread-out PGS dots kept inside their box (#89)
- `tests/test_pgs_side.py` — The right-hand partner's PGS box on their right, off the partner line (#78)
- `tests/test_proband_marker.py` — The proband's "P" clear of the label on its left: room kept by
  the layout with tight spacing or large text, none at the default style, no overlap in the PNG
- `tests/test_web.py` — The web app: `web/pypedigree_web.py` (options, errors, warnings, without
  matplotlib/numpy/click), every example of `web/build.py`, the site build, ids used by `app.js`
- `tests/test_unknown_offspring.py` — A couple alone in its family: when the
  placeholder child is added, father left, "?" in PNG and SVG, no node or tooltip
- `tests/test_quadrants.py` — Quadrant layout: assignment (known names, explicit, free
  order, more than four), validation, geometry, PNG/SVG/circular drawing, carrier
  quadrant, legend key, CLI and style options
- `tests/test_nomenclature.py` — Standard notation: parsing and codes, `symbols.py`
  decisions and geometry, layout (shape from gender, dashed adopted-in line,
  childless edges, circular direction), PNG and SVG drawing, builder
- CI runs the suite on Linux, macOS and Windows, Python 3.10–3.14. Read and write text
  files with an explicit `encoding="utf-8"` (inputs: `parser._read_text`, UTF-8 with an
  optional BOM): the default is the locale's, cp1252 on Windows. `.gitattributes` checks
  text out with LF everywhere, so generated fixtures match byte for byte
- CI also runs the suite with the newest release of every dependency
  (`uv sync --upgrade`, job `test-latest-versions`), since `uv.lock` pins older ones
- CI also runs the suite with every dependency at its declared minimum version
  (`uv pip install --resolution lowest-direct`) on Python 3.10; raising a lower
  bound in `pyproject.toml` is a user-visible change
- Run: `uv run pytest -v`

## Visual Reference

Reference images for every visual element are in `docs/imgs/`, drawn by
pypedigree from invented individuals with
`uv run python docs/imgs/make_notation_images.py` (fixed scale, 0.8 inch per
layout unit, cropped to the content). Rerun it after a change to how a symbol
or line is drawn. The `diagram_informations.png` shows the labeled structure of a
complete pedigree diagram (relationship line, descent line,
sibship line, individual lines).

## Documentation

- `docs/pypedigree_documentation.html` — Full HTML documentation
- `docs/pypedigree_documentation.pdf` — PDF version of the documentation
- `docs/pedigree_standard.md` — File format specification
- `docs/api.md` — API reference for all public functions, classes, and types
- `docs/examples_gallery.md` — Gallery of example files with CLI commands
- `docs/RELEASING.md` — Release procedure and the one-time PyPI trusted-publishing setup
- `docs/imgs/` — Reference images for visual elements (`make_notation_images.py`)
- `docs/imgs/examples/` — Example images for documentation, drawn from `tests/data/` by
  `uv run python docs/imgs/examples/make_example_images.py` (rerun before a release)

## Web app

`web/` holds a static page that runs pypedigree in the browser with Pyodide
(version pinned in `web/build.py`, `PYODIDE_VERSION`), installed with
`micropip.install(wheel, deps=False)`: this relies on rule 1 (no matplotlib,
numpy or click for parsing, layout and SVG).
- `pypedigree_web.py` is the only Python the page runs: `render(text,
  options_json)` returns JSON (interactive SVG with `id_prefix="pv-"` and
  `responsive=True`, static SVG, families, warnings, or an error). Keep all
  pedigree logic in the package; this file only maps form options onto
  `PedigreeStyle` (`STYLE_CHOICES` must match the `<select>` options of
  `index.html`).
- `app.js` loads Pyodide and the wheel, shows the interactive SVG in a
  sandboxed `<iframe srcdoc>` (scripts set by `innerHTML` would not run), and
  makes the PNG from the static SVG on a canvas (its size is in CSS pixels, 96
  per inch). Every `$("id")` it uses must exist in `index.html`.
- `help.html`: tutorial, file format, how to read the drawing, privacy. Update it
  with user-visible changes, as for the HTML documentation.
- `build.py` writes `web/_site` (ignored): page files, the wheel of the
  checkout (`uv build --wheel`, or `--wheel PATH`), `config.json` (version,
  wheel, Pyodide, examples), the synthetic examples listed in `EXAMPLES` and
  the HTML documentation as `docs/`.
- `.github/workflows/pages.yml` publishes it on GitHub Pages on each `v*` tag
  (a release created by `release.yml` cannot trigger a workflow) and on
  `workflow_dispatch`.
- `tests/test_web.py` checks the glue (also with matplotlib, numpy and click
  blocked), every example, the build and the page's ids. `web/` is not in the
  sdist; the tests skip there. CI runs ruff on `web/` too.

## PLINK Integration

Native support for PLINK bioinformatics formats:

- `parse_fam_file(path)` — reads `.fam` files (6-column, no header)
- `parse_plink_ped(path)` — reads PLINK `.ped` files (ignores genotype columns after col 6)
- `export_fam(pedigree, path)` — writes `.fam` format (excludes phantoms/duplicates)
- CLI `--export PATH` (`cli._export`, `EXPORT_FORMATS`: `.fam`, `.json`), checked before parsing; both writers keep
  the six PED fields only (docs/api.md "What the writers keep"). `tests/test_cli.py::TestExport`
- CLI: `.fam` extension auto-detected; `--plink` flag for PLINK `.ped` files

## CanRisk files

`canrisk.is_canrisk` (first line `##CanRisk`) and `canrisk_to_text` (#109): `parser._parse_any`, called by
`parse_pedigree` and `parse_pedigree_from_string`, rewrites a CanRisk file (v1-v4, several family blocks,
columns by the names of the `##FamID` line) as header + tab text and calls `_parse_text(..., header=True)`.
Target → `consultand` (and `proband` if affected); one `b_` column per cancer someone has, "N/A" (#107) for
ovarian/prostate cancer of the other sex assigned at birth (an age given is kept, with a warning); `a_`
columns in NSGC order (age, cancers, one per gene tested, pathology, ancestry); `##PRS_*` z-scores on the
block's target as `PGS_*_cancer`. `Name` and risk-factor keys are dropped. `tests/test_canrisk.py`,
fixtures `tests/data/format/canrisk_v*.txt`; web example "CanRisk file". As the CanRisk services (bws) read a file
(#119): rows split on any whitespace; without a `##FamID` line, columns by position (`_DEFAULT_COLUMNS`: 28 / 27 / 26
fields for formats 4, 2-3, 1); header lines belong to the family after them, so a block's PRS goes to that family's
target, with a warning when other families of the block have one (`_give_prs`). Gene tests (#120): `_gene_lines`
groups genes by (result, detail, test type), positives first, `GENES_PER_LINE` a line, with the type (`_TEST_TYPES`:
S "search", T "direct test"), into `a_gene_tests_<n>` columns. `canrisk_to_text(text, names=True)`
(`parse_pedigree(..., canrisk_names=True)`, `--canrisk-names`): `_use_names` replaces `IndivID` (and parents'
references) by `Name` where given and unique in the family, else keeps it with a warning.

## GA4GH Phenopackets v2

`phenopackets.load_phenopacket` (text starting with `{`: JSON with a top-level `pedigree` or `persons`,
else `PedigreeParseError`), `phenopacket_to_text` (persons; camelCase or snake_case; enums by name or
Phenopackets number, `Sex` FEMALE = 1, MALE = 2; proband from `proband.subject.id`, deaths from every
phenopacket's `vitalStatus`) and `mark_declared_consanguinity` (`consanguinousParents`: the proband's
parents' union `is_consanguinous`, warning when the structure did not find it), all called by
`parser._parse_any`. `export_phenopacket_pedigree` writes `{"persons": [...]}` from `parser.fam_rows(..., named_phantoms=True)`: the
rows `export_fam` writes plus a parent named without a row (a phantom keeping that ID), so every ID has a person (#108).
`phenopacket_to_text(data, features)`: the proband's one non-excluded disease → `b_<name>` (`_disease_column`,
`_term_name`: label else ID, `[^\w-]+` → `_`), the affected status again; with `features`
(`parse_pedigree(..., phenopacket_features=True)`, `--hpo-features`) `_features` makes one `b_` column per HPO term
(observed 2, excluded 1, not in that phenopacket 0, no phenopacket NA). `tests/test_phenopackets.py`.

## Pandas Integration

Optional pandas support via `parse_pedigree_from_dataframe()`:

```python
import pandas as pd
from pypedigree import parse_pedigree_from_dataframe

df = pd.read_csv("family.ped", sep="\t", header=None)
ped = parse_pedigree_from_dataframe(df)
```

The frame is written as file text and parsed by `_parse_text`: with its column names as the
header (`_parse_text(..., header=True)`) when the first one is a header token or a family ID
alias (`_names_columns`), otherwise by position (warning for columns past the tenth). Cells go
through `_dataframe_cell` (NaN/None/pd.NA → "NA", 2.0 → "2", True → "1"), never `fillna("0")`:
0 is a value in extra columns. `TestDataFrameHeader` checks every fixture with a header gives
the same SVG through `pd.read_csv` as from the file.

Install with: `pip install pypedigree[pandas]`

## Adding a New Feature

1. If it affects data representation, update `models.py` first
2. If it affects file parsing, update `parser.py` with tests
3. If it affects positioning, update `layout.py` with coordinate tests
4. If it affects drawing, put the decision in `phenotypes.py` / `carriers.py` /
   `symbols.py` and draw it in both `renderer.py` and `svg_renderer.py`, with tests
5. Update `config.py` if new style parameters are needed
6. Update CLI if new flags are needed
7. Add example `.ped` file if the feature is user-visible
