# Paper materials

Scripts, synthetic data and the notebook behind the figures and numbers of:

> Mathieu A, Korkmaz S, de Saint Agathe J-M, Bourgeron T, Leblond CS, Cliquet F.
> pypedigree: Visualising multiple phenotypes and polygenic scores in family cohorts.
> *Bioinformatics* <year>, <doi>.

The paper describes pypedigree 1.0.0 (<https://doi.org/10.5281/zenodo.25257845>). Every
script here installs that exact version, so the figures can be redrawn as published
whatever version this repository has reached.

**All data in this directory are synthetic.** Every individual was written by hand
or generated from a fixed seed. None comes from a real family, even anonymised.

## Requirements

[uv](https://docs.astral.sh/uv/). Each script declares its own dependencies (PEP 723),
so `uv run` installs them in an isolated environment. Supplementary Fig. S5 also needs
Google Chrome, for a headless screenshot (path set in `make_figures.py`, macOS by
default). Without it, the script writes the HTML page only.

## Contents

```
figures/
  make_figures.py       Fig. 1 and Supplementary Figs. S1–S5
  data/                 synthetic pedigrees read by make_figures.py
benchmarks/
  bench.py              timing and memory benchmark (Supplementary Fig. S6)
  plot.py               draws Supplementary Fig. S6 from benchmarks/out/
  out/                  results of the run quoted in the paper
notebooks/
  pedigree_in_jupyter.ipynb   pypedigree with pandas in Jupyter (run, with outputs)
  make_cohort.py              writes data/cohort.ped
  data/cohort.ped             synthetic cohort of six families
```

## Figures

```bash
uv run figures/make_figures.py
```

Writes PNG and PDF files to `figures/out/`, each named after its figure: `fig1`,
`figS1_notation`, `figS2_traits`, `figS3_loops`, `figS4_circular` and `figS5_embedded`.
The inputs in `figures/data/` carry the same prefix; `fig1c_large.ped`,
`figS2c_ptdt.ped` and `figS3_loops.ped` are rewritten by the script each run. Supplementary
Fig. S1 is built in the script with `PedigreeBuilder`, and Supplementary Figs. S4
and S5 reuse the inputs of Fig. 1c and 1b.

The drawing options of each figure are listed in the Supplementary Note.

## Benchmarks

```bash
uv run benchmarks/bench.py              # 10 to 5,000 individuals, PNG and SVG, and the batch run
uv run benchmarks/bench.py --svg-only   # 10 to 20,000 individuals, SVG only (no matplotlib)
uv run benchmarks/plot.py               # Supplementary Fig. S6 (figS6_scaling)
uv run benchmarks/bench.py --quick      # smoke test: up to 500 individuals, 2 repeats
```

Pedigrees are generated in the script from a fixed seed (`20261118 + n` for size n).
Each size runs in a fresh process, and each stage is timed five times after a warm-up,
keeping the median. `benchmarks/out/` holds the run quoted in the paper
(pypedigree 1.0.0, Python 3.14.2, matplotlib 3.11.2, Apple M4 Max, 64 GB, macOS 27.2.1):

- `scaling.json`, `meta.json`: full run
- `scaling_svg.json`, `meta_svg.json`: SVG-only run
- `batch.json`: 1,000 synthetic trios and quartets drawn one file per family

Timings depend on the machine. Relative costs (layout against rendering, SVG against
PNG) should hold elsewhere. See `benchmarks/README.md` for the full method.

## Notebook

```bash
uv run --with "pypedigree[pandas]==1.0.0" --with jupyterlab jupyter lab notebooks/pedigree_in_jupyter.ipynb
```

It is stored with its outputs, so it can be read on GitHub without running it. The
interactive SVG cell shows a static image there, because GitHub's viewer strips scripts. It reads
`figures/data/fig1b_family.ped` and `notebooks/data/cohort.ped`. Running it writes one
PNG per family to `notebooks/out/`. To rewrite the cohort (same seed, same file):

```bash
python3 notebooks/make_cohort.py
```

## Licence

MIT, as pypedigree.
