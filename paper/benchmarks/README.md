# Scaling benchmark

Supplementary Fig. S6 and the scaling and batch numbers quoted in the paper.

```bash
uv run benchmarks/bench.py             # 10 to 5,000 individuals, PNG and SVG, and the batch run (about 10 min)
uv run benchmarks/bench.py --svg-only  # 10 to 20,000 individuals, interactive SVG only
uv run benchmarks/plot.py              # Supplementary Fig. S6 (benchmarks/out/figS6_scaling.png/.pdf)
uv run benchmarks/bench.py --quick     # smoke test: up to 500 individuals, 2 repeats
```

Run from `paper/`. `bench.py` installs `pypedigree==1.0.0`, the release the paper
describes. Run `--svg-only` before `plot.py`, which takes the SVG curves from it.

## Synthetic pedigrees

All generated in `bench.py` from a fixed seed (20261118, plus the size for each size);
no real family is involved.
- One family of exactly 10, 50, 100, 500, 1,000, 2,000 or 5,000 individuals (up to
  20,000 with `--svg-only`), grown generation by generation from one founder couple.
- Each couple has 1 to 5 children. 80% of children get a partner, who marries
  in. 3% of new unions are between two members of the same generation from
  different sibships, which makes a loop. 3% of members have a second partner.
  3% of sibships include twins (MZ or DZ).
- A married-in partner is created only with the couple's first child, so nobody
  in the file is unconnected.
- Columns: the standard six plus `twins`, two binary phenotypes (`b_trait_A`,
  `b_trait_B`, drawn as quadrants) and one PGS (`PGS_trait_A`, a curve beside
  every symbol). This is a heavy drawing, close to the worst case for PNG.

## Measures

Each size runs in a fresh process, so its peak memory (max RSS) is its own.
Each stage runs after a warm-up on a 10-person pedigree, 5 times; the median
is reported.

| stage | call |
|---|---|
| parse | `parse_pedigree(path)` |
| layout | `compute_layout(family)` |
| PNG | `render_pedigree(pedigree, output="….png")`, default style, includes layout |
| SVG | `render_interactive_svg(pedigree)` to a string, includes layout |

The SVG time is the time to write the SVG text; opening it in a browser is not
included. With `--svg-only`, matplotlib is never imported (`matplotlib_loaded` is
false), so peak memory is that of parsing, layout and SVG alone.

Batch: 1,000 trios and quartets in one file, with the same extra columns. Timed
twice: as a Python loop, one `Pedigree.subset([fid])` per family drawn with
`render_pedigree` to a PNG file and `render_interactive_svg` to a string (per-family
medians), and with `render_families` (what the CLI's `--output-dir` calls), one PNG
file and one interactive SVG file per family (totals).

## Output (`benchmarks/out/`)

- `meta.json`, `meta_svg.json`: date, machine (CPU, cores, RAM, OS), Python, pypedigree
  and matplotlib versions, seed, generator parameters.
- `scaling.json`: one entry per size, with every repeat, medians, peak RSS, PNG and
  SVG sizes, and the family's unions, loops, duplicate arcs and generations.
- `scaling_svg.json`: the same from `--svg-only` (no PNG fields).
- `batch.json`: totals and per-family medians.
- `figS6_scaling.png`/`.pdf`, written by `plot.py` (not included). Panel a: PNG times
  from `scaling.json` (10 to 5,000); SVG, layout and parse times from `scaling_svg.json`
  (10 to 20,000). Panel b: peak memory with matplotlib (`scaling.json`, PNG and SVG in
  one process) and without (`scaling_svg.json`).

## Results (pypedigree 1.0.0)

The run quoted in the paper, 2026-12-15: pypedigree 1.0.0, matplotlib 3.11.2, Python 3.14.2,
Apple M4 Max (16 cores), 64 GB RAM, macOS 27.2.1. Medians of 5 runs, from the files
above. Timings depend on the machine; the relative costs (layout against rendering,
SVG against PNG) should hold elsewhere.

PNG and SVG (`scaling.json`):

| individuals | generations | loops | duplicates | parse (s) | layout (s) | PNG (s) | SVG (s) | SVG size (MB) | peak memory (MB) |
|---|---|---|---|---|---|---|---|---|---|
| 10 | 3 | 0 | 0 | 0.000 | 0.000 | 0.10 | 0.001 | 0.0 | 157 |
| 50 | 6 | 1 | 0 | 0.000 | 0.001 | 0.45 | 0.004 | 0.2 | 380 |
| 100 | 5 | 0 | 2 | 0.001 | 0.001 | 0.87 | 0.009 | 0.3 | 658 |
| 500 | 8 | 3 | 8 | 0.004 | 0.012 | 3.18 | 0.049 | 1.7 | 996 |
| 1,000 | 8 | 8 | 9 | 0.012 | 0.026 | 6.30 | 0.104 | 3.5 | 1,351 |
| 2,000 | 9 | 23 | 34 | 0.034 | 0.139 | 12.60 | 0.294 | 7.2 | 2,254 |
| 5,000 | 10 | 37 | 72 | 0.167 | 0.516 | 33.80 | 0.930 | 18.1 | 4,888 |

SVG only, matplotlib never imported (`scaling_svg.json`):

| individuals | generations | loops | duplicates | parse (s) | layout (s) | SVG (s) | SVG size (MB) | peak memory (MB) |
|---|---|---|---|---|---|---|---|---|
| 10 | 3 | 0 | 0 | 0.000 | 0.000 | 0.001 | 0.0 | 38 |
| 50 | 6 | 1 | 0 | 0.000 | 0.001 | 0.004 | 0.2 | 40 |
| 100 | 5 | 0 | 2 | 0.001 | 0.001 | 0.009 | 0.3 | 39 |
| 500 | 8 | 3 | 8 | 0.004 | 0.012 | 0.051 | 1.7 | 53 |
| 1,000 | 8 | 8 | 9 | 0.011 | 0.026 | 0.100 | 3.5 | 65 |
| 2,000 | 9 | 23 | 34 | 0.033 | 0.130 | 0.292 | 7.2 | 89 |
| 5,000 | 10 | 37 | 72 | 0.164 | 0.519 | 0.931 | 18.1 | 169 |
| 10,000 | 12 | 79 | 137 | 0.559 | 1.989 | 2.893 | 36.4 | 301 |
| 15,000 | 11 | 98 | 194 | 1.285 | 3.061 | 4.403 | 55.2 | 429 |
| 20,000 | 11 | 141 | 293 | 2.412 | 4.518 | 6.258 | 74.2 | 611 |

Batch, 1,000 trios and quartets (`batch.json`): parse 0.023 s. `render_families`:
1,000 interactive SVG files in 1.62 s, 1,000 PNG files in 69.0 s. Python loop:
1.5 ms per family for an interactive SVG, 69 ms per family for a PNG (medians);
peak memory 453 MB.

Notes:
- From file to interactive SVG, 20,000 individuals take 8.7 s (parse 2.41 s, then
  6.26 s for layout and SVG) and 611 MB. The SVG is 74 MB, which a browser may be
  slow to open.
- At 5,000, peak memory is 169 MB without matplotlib, against 4,888 MB with the PNG.
