"""Write the synthetic cohort of the Jupyter notebook: notebooks/data/cohort.ped.

    python3 notebooks/make_cohort.py

Six invented families (no real individual): their structures and diagnoses are
written by hand below, their polygenic scores drawn from a fixed seed. Parents'
scores are N(0, 1); a child's is the mid-parent score plus N(0, 1/2), plus 0.8
for a child with the matching diagnosis. Some relatives were not genotyped:
their scores are NA, which pandas reads as NaN.
"""

from __future__ import annotations

import random
from pathlib import Path

OUT = Path(__file__).resolve().parent / "data" / "cohort.ped"
SEED = 20261121
COLUMNS = ("FID", "IID", "PAT", "MAT", "SEX", "PHENO", "DOB", "TWINS", "DECEASED", "PROBAND",
           "b_autism", "b_ADHD", "b_intellectual_disability", "PGS_autism", "PGS_ADHD")
SHIFT = 0.8  # PGS excess of a child with the diagnosis, in SD

# family, id, father, mother, sex, year, twins, deceased, proband,
# (autism, ADHD, ID) as 1 unaffected / 2 affected / 0 unknown, genotyped
FAMILIES = [
    ("C01", "F", "0", "0", 1, 1976, "0", 0, 0, (1, 1, 1), True),
    ("C01", "M", "0", "0", 2, 1979, "0", 0, 0, (1, 1, 1), True),
    ("C01", "1", "F", "M", 1, 2009, "0", 0, 1, (2, 1, 1), True),
    ("C01", "2", "F", "M", 2, 2012, "0", 0, 0, (1, 1, 1), True),
    ("C02", "F", "0", "0", 1, 1980, "0", 0, 0, (1, 2, 1), True),
    ("C02", "M", "0", "0", 2, 1982, "0", 0, 0, (1, 1, 1), True),
    ("C02", "1", "F", "M", 1, 2011, "0", 0, 1, (2, 2, 1), True),
    ("C03", "F", "0", "0", 1, 1972, "0", 0, 0, (1, 1, 1), True),
    ("C03", "M", "0", "0", 2, 1974, "0", 0, 0, (1, 1, 1), True),
    ("C03", "1", "F", "M", 1, 2004, "0", 0, 1, (2, 1, 2), True),
    ("C03", "2", "F", "M", 1, 2007, "0", 0, 0, (2, 1, 1), True),
    ("C03", "3", "F", "M", 2, 2010, "0", 0, 0, (1, 1, 1), True),
    ("C04", "GF", "0", "0", 1, 1948, "0", 1, 0, (0, 0, 0), False),
    ("C04", "GM", "0", "0", 2, 1951, "0", 0, 0, (1, 1, 1), True),
    ("C04", "F", "0", "0", 1, 1977, "0", 0, 0, (1, 1, 1), True),
    ("C04", "M", "GF", "GM", 2, 1979, "0", 0, 0, (1, 2, 1), True),
    ("C04", "1", "F", "M", 1, 2008, "MZ:C04-2", 0, 1, (2, 1, 1), True),
    ("C04", "2", "F", "M", 1, 2008, "MZ:C04-1", 0, 0, (2, 2, 1), True),
    ("C04", "3", "F", "M", 2, 2013, "0", 0, 0, (1, 1, 1), True),
    ("C05", "F", "0", "0", 1, 1983, "0", 0, 0, (1, 1, 1), False),
    ("C05", "M", "0", "0", 2, 1985, "0", 0, 0, (2, 1, 1), True),
    ("C05", "1", "F", "M", 2, 2014, "0", 0, 1, (2, 1, 2), True),
    ("C05", "2", "F", "M", 1, 2016, "0", 0, 0, (1, 2, 1), True),
    ("C06", "F", "0", "0", 1, 1975, "0", 0, 0, (1, 1, 1), True),
    ("C06", "M", "0", "0", 2, 1978, "0", 0, 0, (1, 1, 1), True),
    ("C06", "1", "F", "M", 2, 2006, "0", 0, 0, (1, 1, 1), True),
    ("C06", "2", "F", "M", 1, 2009, "0", 0, 1, (2, 2, 2), True),
]


def main() -> None:
    rng = random.Random(SEED)
    scores: dict[str, tuple[float, float]] = {}
    rows = ["\t".join(COLUMNS)]
    for fid, iid, pat, mat, sex, year, twins, deceased, proband, dx, typed in FAMILIES:
        key = f"{fid}-{iid}"
        autism, adhd, intellectual = dx
        if twins.startswith("MZ:") and twins[3:] in scores:
            pgs = scores[twins[3:]]  # monozygotic twins share their genome
        elif pat == "0":
            pgs = (rng.gauss(0, 1), rng.gauss(0, 1))
        else:
            mid = [(a + b) / 2 for a, b in zip(scores[f"{fid}-{pat}"], scores[f"{fid}-{mat}"])]
            pgs = tuple(m + rng.gauss(0, 0.5**0.5) + SHIFT * (d == 2)
                        for m, d in zip(mid, (autism, adhd)))
        scores[key] = pgs
        shown = [f"{p:.2f}" if typed else "NA" for p in pgs]
        pheno = 2 if 2 in dx else 1
        parent = lambda p: "0" if p == "0" else f"{fid}-{p}"  # noqa: E731
        rows.append("\t".join(map(str, (
            fid, key, parent(pat), parent(mat), sex, pheno, year, twins, deceased, proband,
            autism, adhd, intellectual, *shown))))
    OUT.parent.mkdir(exist_ok=True)
    OUT.write_text("\n".join(rows) + "\n", encoding="utf-8")
    print(f"{OUT}: {len(rows) - 1} individuals, {len({f[0] for f in FAMILIES})} families")


if __name__ == "__main__":
    main()
