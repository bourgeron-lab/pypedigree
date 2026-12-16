# /// script
# requires-python = ">=3.10"
# dependencies = ["pypedigree==1.0.0"]
# ///
"""Scaling benchmark for pypedigree (Supplementary Fig. S6).

Synthetic pedigrees only: every individual is generated here from a seed.

    uv run benchmarks/bench.py            # all sizes + batch, writes benchmarks/out/
    uv run benchmarks/bench.py --quick    # sizes up to 500, 2 repeats (smoke test)

Each size runs in a fresh Python process, so that peak memory (max RSS) belongs
to that size alone. Inside it, each stage is timed REPEATS times after a warm-up
on a small pedigree (font cache, imports), and the median is kept:

- parse: `parse_pedigree` on the file written by the generator;
- layout: `compute_layout` on the family;
- png: `render_pedigree` to a PNG file (includes its own layout, as a user sees it);
- svg: `render_interactive_svg` to a string (includes its own layout).
"""

from __future__ import annotations

import argparse
import json
import os
import platform
import random
import resource
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

os.environ.setdefault("MPLBACKEND", "Agg")

HERE = Path(__file__).resolve().parent
OUT = HERE / "out"
SIZES = [10, 50, 100, 500, 1000, 2000, 5000]
# --svg-only: larger families, no PNG and no matplotlib in the process
SVG_SIZES = [10, 50, 100, 500, 1000, 2000, 5000, 10000, 15000, 20000]
REPEATS = 5
SEED = 20261118
HEADER = ["family_id", "sample_id", "paternal_id", "maternal_id", "sex", "phenotype",
          "twins", "b_trait_A", "b_trait_B", "PGS_trait_A"]

# Generator parameters (synthetic, chosen for realistic shape, not from any cohort)
CHILDREN = (1, 5)        # children per couple, uniform
P_PARTNER = 0.8          # a child gets a partner
P_CONSANGUINEOUS = 0.03  # a new union is between two members of the pedigree (a loop)
P_SECOND_PARTNER = 0.03  # a member has a second partner, with children
P_TWINS = 0.03           # a sibship includes a twin pair
P_AFFECTED = (0.10, 0.15)


def generate_family(n: int, fam: str, rng: random.Random) -> list[list[str]]:
    """Rows of one synthetic pedigree of exactly `n` individuals.

    Generation by generation from one founder couple: each couple has children,
    most children get a partner who marries in (a founder), a few marry another
    member of the same generation from a different sibship (a consanguineous
    loop), a few have a second partner. The last generation is cut at `n`.
    """
    people: dict[str, dict] = {}
    counter = 0

    def new(sex: int, father: str = "0", mother: str = "0", gen: int = 0) -> str:
        nonlocal counter
        counter += 1
        pid = f"{fam}_{counter}"
        people[pid] = {"sex": sex, "father": father, "mother": mother, "gen": gen,
                       "twin": "", "partners": 0}
        return pid

    # A couple is (member, partner); a partner who marries in is None until the
    # couple's first child, so that nobody is left in the file without a link.
    couples: list[tuple[str, str | None]] = [(new(1), new(2))]
    last_full: tuple[str, str] | None = None
    gen = 0
    while len(people) < n:
        gen += 1
        children: list[str] = []
        for member, partner in couples:
            if partner is None:
                if len(people) + 2 > n:
                    continue  # no room for a partner and a child
                partner = new(3 - people[member]["sex"], gen=gen - 1)
            father, mother = (member, partner) if people[member]["sex"] == 1 else (partner, member)
            last_full = (father, mother)
            sibs = []
            for _ in range(rng.randint(*CHILDREN)):
                if len(people) >= n:
                    break
                sibs.append(new(rng.choice((1, 2)), father, mother, gen))
            if len(sibs) >= 2 and rng.random() < P_TWINS:
                a, b = sibs[0], sibs[1]
                kind = "MZ" if people[a]["sex"] == people[b]["sex"] and rng.random() < 0.5 else "DZ"
                people[a]["twin"], people[b]["twin"] = f"{kind}:{b}", f"{kind}:{a}"
            children.extend(sibs)
        if len(people) >= n:
            break
        if not children:
            # one place left and only married-in couples: one more child to the last couple
            father, mother = last_full
            new(rng.choice((1, 2)), father, mother, gen)
            break
        couples = []
        single = list(children)
        rng.shuffle(single)
        taken: set[str] = set()
        for c in single:
            if c in taken or rng.random() >= P_PARTNER:
                continue
            taken.add(c)
            partner = None
            if rng.random() < P_CONSANGUINEOUS:
                cands = [o for o in single if o not in taken
                         and people[o]["sex"] != people[c]["sex"]
                         and people[o]["father"] != people[c]["father"]]
                if cands:
                    partner = rng.choice(cands)
                    taken.add(partner)
            couples.append((c, partner))
            if rng.random() < P_SECOND_PARTNER:
                couples.append((c, None))

    rows = []
    for pid, p in people.items():
        affected = "2" if rng.random() < 0.1 else "1"
        rows.append([fam, pid, p["father"], p["mother"], str(p["sex"]), affected,
                     p["twin"] or "0",
                     "2" if rng.random() < P_AFFECTED[0] else "1",
                     "2" if rng.random() < P_AFFECTED[1] else "1",
                     f"{rng.gauss(0, 1):.3f}"])
    return rows


def write_ped(path: Path, families: list[list[list[str]]]) -> None:
    lines = ["\t".join(HEADER)]
    for rows in families:
        lines += ["\t".join(r) for r in rows]
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def stats(family, layout) -> dict:
    """Size, unions, loops and duplicates, from the parsed family and its layout."""
    inds = family.individuals.values()
    return {
        "individuals_in_file": sum(1 for i in inds if not i.is_duplicate and not i.is_phantom),
        "phantoms": sum(1 for i in inds if i.is_phantom),
        "unions": len(family.unions),
        "consanguineous_unions": sum(1 for u in family.unions if u.is_consanguinous),
        "layout_nodes": len(layout.nodes),
        "duplicate_arcs": len(layout.duplicate_arcs),
        "generations": len({round(nd.y, 6) for nd in layout.nodes}),
    }


def timed(fn, repeats: int) -> list[float]:
    out = []
    for _ in range(repeats):
        t = time.perf_counter()
        fn()
        out.append(time.perf_counter() - t)
    return out


def run_one(n: int, repeats: int, svg_only: bool = False) -> dict:
    """One size, in this process. With `svg_only`, no PNG: matplotlib is never imported."""
    import pypedigree as pp

    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        # warm-up: imports, font cache, first figure
        write_ped(tmp / "warm.ped", [generate_family(10, "W", random.Random(1))])
        warm = pp.parse_pedigree(tmp / "warm.ped")
        if not svg_only:
            pp.render_pedigree(warm, output=tmp / "warm.png")
        pp.render_interactive_svg(warm)

        ped_path = tmp / f"n{n}.ped"
        write_ped(ped_path, [generate_family(n, "SYN", random.Random(SEED + n))])
        ped = pp.parse_pedigree(ped_path)
        fam = next(iter(ped.families.values()))
        layout = pp.compute_layout(fam)
        res = {
            "n": n,
            "family": stats(fam, layout),
            "parse_s": timed(lambda: pp.parse_pedigree(ped_path), repeats),
            "layout_s": timed(lambda: pp.compute_layout(fam), repeats),
            "svg_s": timed(lambda: pp.render_interactive_svg(ped), repeats),
        }
        if not svg_only:
            res["png_s"] = timed(lambda: pp.render_pedigree(ped, output=tmp / "out.png"), repeats)
            res["png_bytes"] = (tmp / "out.png").stat().st_size
        res["svg_bytes"] = len(pp.render_interactive_svg(ped).encode())
    if not svg_only:
        import matplotlib.pyplot as plt
        plt.close("all")
    res["matplotlib_loaded"] = "matplotlib" in sys.modules
    # ru_maxrss is bytes on macOS, kilobytes on Linux
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    res["peak_rss_mb"] = rss / (1024 * 1024 if sys.platform == "darwin" else 1024)
    for k in ("parse_s", "layout_s", "png_s", "svg_s"):
        if k not in res:
            continue
        res[k.replace("_s", "_median_s")] = statistics.median(res[k])
    return res


def run_batch(n_families: int) -> dict:
    """1,000 trios and quartets in one file: one PNG and one SVG string per family."""
    import matplotlib.pyplot as plt
    import pypedigree as pp

    rng = random.Random(SEED)
    fams = []
    for i in range(n_families):
        fid = f"B{i + 1:04d}"
        size = rng.choice((3, 4))
        rows = [[fid, f"{fid}_F", "0", "0", "1", "1"], [fid, f"{fid}_M", "0", "0", "2", "1"]]
        for c in range(size - 2):
            rows.append([fid, f"{fid}_C{c + 1}", f"{fid}_F", f"{fid}_M",
                         str(rng.choice((1, 2))), "2" if c == 0 else "1"])
        fams.append([r + ["0", "2" if rng.random() < 0.3 else "1",
                          "2" if rng.random() < 0.2 else "1", f"{rng.gauss(0, 1):.3f}"]
                     for r in rows])
    with tempfile.TemporaryDirectory() as tmp:
        tmp = Path(tmp)
        path = tmp / "batch.ped"
        write_ped(path, fams)
        t0 = time.perf_counter()
        ped = pp.parse_pedigree(path)
        parse_s = time.perf_counter() - t0
        per_png, per_svg = [], []
        t0 = time.perf_counter()
        # One family per figure, as render_families draws them: subset keeps the
        # phenotype columns and resolves them over the whole file (#49, #50).
        singles = {fid: ped.subset([fid]) for fid in ped.families}
        for fid, one in singles.items():
            t = time.perf_counter()
            pp.render_pedigree(one, output=tmp / f"{fid}.png")
            plt.close("all")
            per_png.append(time.perf_counter() - t)
        png_total = time.perf_counter() - t0
        t0 = time.perf_counter()
        for fid, one in singles.items():
            t = time.perf_counter()
            pp.render_interactive_svg(one)
            per_svg.append(time.perf_counter() - t)
        svg_total = time.perf_counter() - t0
        n_png = len(list(tmp.glob("B*.png")))
        # The documented way (CLI --output-dir): render_families writes the files.
        t0 = time.perf_counter()
        written_png = pp.render_families(ped, tmp / "rf_png", fmt="png")
        rf_png_s = time.perf_counter() - t0
        t0 = time.perf_counter()
        written_svg = pp.render_families(ped, tmp / "rf_svg", interactive=True)
        rf_svg_s = time.perf_counter() - t0
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {
        "families": n_families, "png_files_written": n_png, "parse_s": parse_s,
        "svg_bytes_first_family": len(pp.render_interactive_svg(next(iter(singles.values()))).encode()),
        "png_total_s": png_total, "png_per_family_median_s": statistics.median(per_png),
        "svg_total_s": svg_total, "svg_per_family_median_s": statistics.median(per_svg),
        "render_families_png_s": rf_png_s, "render_families_png_files": len(written_png),
        "render_families_svg_s": rf_svg_s, "render_families_svg_files": len(written_svg),
        "peak_rss_mb": rss / (1024 * 1024 if sys.platform == "darwin" else 1024),
    }


def machine() -> dict:
    import pypedigree as pp
    import matplotlib

    def sysctl(key: str) -> str:
        try:
            return subprocess.run(["sysctl", "-n", key], capture_output=True, text=True).stdout.strip()
        except OSError:
            return ""

    mem = sysctl("hw.memsize")
    return {
        "date": time.strftime("%Y-%m-%d %H:%M:%S %z"),
        "pypedigree": pp.__version__, "matplotlib": matplotlib.__version__,
        "python": platform.python_version(), "os": platform.platform(),
        "cpu": sysctl("machdep.cpu.brand_string") or platform.processor(),
        "cpu_count": os.cpu_count(),
        "ram_gb": round(int(mem) / 1024**3, 1) if mem.isdigit() else None,
        "seed": SEED, "repeats": REPEATS,
        "generator": {"children": CHILDREN, "p_partner": P_PARTNER,
                      "p_consanguineous": P_CONSANGUINEOUS,
                      "p_second_partner": P_SECOND_PARTNER, "p_twins": P_TWINS},
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--one", type=int, help=argparse.SUPPRESS)
    ap.add_argument("--batch", type=int, help=argparse.SUPPRESS)
    ap.add_argument("--repeats", type=int, default=REPEATS)
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--svg-only", action="store_true",
                    help=f"sizes {SVG_SIZES}, interactive SVG only, no batch; writes *_svg.json")
    args = ap.parse_args()

    if args.one:
        print(json.dumps(run_one(args.one, args.repeats, args.svg_only)))
        return 0
    if args.batch:
        print(json.dumps(run_batch(args.batch)))
        return 0

    sizes = SVG_SIZES if args.svg_only else [s for s in SIZES if s <= 500] if args.quick else SIZES
    repeats = 2 if args.quick else args.repeats
    n_batch = 50 if args.quick else 1000
    OUT.mkdir(exist_ok=True)
    meta = machine() | {"repeats": repeats, "quick": args.quick}
    results = []
    for n in sizes:
        cmd = [sys.executable, __file__, "--one", str(n), "--repeats", str(repeats)]
        r = subprocess.run(cmd + (["--svg-only"] if args.svg_only else []),
                           capture_output=True, text=True)
        if r.returncode:
            print(r.stderr, file=sys.stderr)
            return 1
        res = json.loads(r.stdout.strip().splitlines()[-1])
        results.append(res)
        print(f"n={n:>5}  parse {res['parse_median_s']:.3f} s  layout {res['layout_median_s']:.3f} s  "
              + (f"png {res['png_median_s']:.2f} s  " if "png_median_s" in res else "")
              + f"svg {res['svg_median_s']:.2f} s ({res['svg_bytes'] / 1e6:.1f} MB)  "
              f"peak {res['peak_rss_mb']:.0f} MB  gens {res['family']['generations']}  dup {res['family']['duplicate_arcs']}  loops {res['family']['consanguineous_unions']}", flush=True)
    if args.svg_only:
        meta["svg_only"] = True
        (OUT / "meta_svg.json").write_text(json.dumps(meta, indent=2))
        (OUT / "scaling_svg.json").write_text(json.dumps(results, indent=2))
        print(f"wrote {OUT}/meta_svg.json, scaling_svg.json")
        return 0
    r = subprocess.run([sys.executable, __file__, "--batch", str(n_batch)], capture_output=True, text=True)
    if r.returncode:
        print(r.stderr, file=sys.stderr)
        return 1
    batch = json.loads(r.stdout.strip().splitlines()[-1])
    print(f"batch {n_batch} families: png {batch['png_total_s']:.1f} s total, "
          f"svg {batch['svg_total_s']:.1f} s total; render_families png "
          f"{batch['render_families_png_s']:.1f} s, interactive svg "
          f"{batch['render_families_svg_s']:.1f} s", flush=True)
    suffix = "_quick" if args.quick else ""
    (OUT / f"meta{suffix}.json").write_text(json.dumps(meta, indent=2))
    (OUT / f"scaling{suffix}.json").write_text(json.dumps(results, indent=2))
    (OUT / f"batch{suffix}.json").write_text(json.dumps(batch, indent=2))
    print(f"wrote {OUT}/meta{suffix}.json, scaling{suffix}.json, batch{suffix}.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
