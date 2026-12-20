"""Run the Letter's checks and plots in isolation, then compare the data with this checkout."""
import argparse
import contextlib
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parent
EXTERIOR = ROOT / "away_from_extremality"
ANGULAR = EXTERIOR / "angular"
VACUUM = EXTERIOR / "schwarzschild_check"
VARIATIONAL = EXTERIOR / "variational"
AFFINE = ROOT / "non_axisymmetric" / "implementation_a" / "exact_logs.json"
PLOTS = ROOT / "figures"
PANELS = (
    "figRN1_towers", "figRN2_polygons", "figRN3_regularity", "figRN4_love",
    "figRN5_tilt", "figS1a_tilt", "figS1b_shape",
)
CURVES = {"regularity.csv", "charge.csv", "tilt_signed.csv", "tilt.csv",
          "shape_curves.csv", "tilt_ratios.csv"}
FIGURE_DATA = CURVES | {"towers.csv", "polygon_coefficients.csv", "polygons.npz", "shape_samples.csv"}
SEEDS = {"tilt_seeds.csv", "shape_seeds.csv"}
FITS = {"gap_samples.csv", "radial_tails.csv"}
REFERENCES = {
    **{f: PLOTS / "data" / f for f in FIGURE_DATA},
    **{f: ANGULAR / f for f in SEEDS},
    **{f: EXTERIOR / "route_a" / f for f in FITS},
}


def execute(work, label, script, *args):
    print(f"Running {label}", flush=True)
    env = {**os.environ, "MPLBACKEND": "Agg", "SOURCE_DATE_EPOCH": "1797724800",
           "MPLCONFIGDIR": str(work / ".mplconfig")}
    cmd = [sys.executable, "-B", "-X", "utf8", str(script), *map(str, args)]
    run = subprocess.run(cmd, cwd=work, env=env, capture_output=True, encoding="utf8")
    if run.stderr:
        print(run.stderr, file=sys.stderr)
    if run.returncode:
        print(run.stdout, file=sys.stderr)
        run.check_returncode()
    (work / "results" / (label + ".txt")).write_text(run.stdout, encoding="utf8", newline="\n")


def solve(work, include_fits):
    data = work / "data"
    jobs = [
        (VACUUM / "triangle.py", ()),
        (ANGULAR / "tilt_test.py", (ROOT, data / "tilt_seeds.csv")),
        (ANGULAR / "shape_test.py", (ROOT, data / "shape_samples.csv", data / "shape_seeds.csv")),
        (ANGULAR / "signed_direct.py", (ROOT,)),
        (ROOT / "non_axisymmetric" / "project_logs.py", (AFFINE,)),
        (ROOT / "level5_quadrupole" / "rank_check.py", (AFFINE,)),
        (VARIATIONAL / "compare_vertices.py", (ROOT,)),
        (VARIATIONAL / "strong_rows.py", (ROOT,)),
        (EXTERIOR / "every_charge" / "verify_text_numbers.py", ()),
        (EXTERIOR / "every_charge" / "verify_charge_response_and_couplings.py", ()),
    ]
    if include_fits:
        jobs.append((EXTERIOR / "route_a" / "radial_samples.py", (ROOT, data)))
    for script, args in jobs:
        execute(work, script.stem, script, *args)


def make_plots(work):
    # Copy only inputs. A missing generator cannot pass by reusing its stored PDF or CSV.
    plots = work / "figures"
    for script in PLOTS.glob("*.py"):
        shutil.copyfile(script, plots / script.name)
    data = plots / "data"
    data.mkdir()
    markers = work / "data" / "shape_samples.csv"
    if not markers.exists():
        shutil.copyfile(REFERENCES[markers.name], markers)
    shutil.copyfile(markers, data / markers.name)
    shutil.copyfile(PLOTS / "love_charge.json", plots / "love_charge.json")
    for name in PANELS:
        execute(work, name, plots / "export_plot.py", name)
        if not (plots / (name + ".pdf")).is_file():
            raise FileNotFoundError(name + ".pdf")
    for p in data.iterdir():
        if p.name != markers.name:
            shutil.copyfile(p, work / "data" / p.name)


def compare(work, mode):
    import numpy as np
    expected = {"checks": SEEDS | {"shape_samples.csv"},
                "figures": FIGURE_DATA, "all": set(REFERENCES)}[mode]
    files = {p.name: p for p in (work / "data").iterdir() if p.is_file()}
    if set(files) != expected:
        raise AssertionError(f"Missing or extra files: {sorted(expected ^ set(files))}")
    for name, p in sorted(files.items()):
        ref = REFERENCES[name]
        if name == "polygons.npz":
            with np.load(p, allow_pickle=False) as new, np.load(ref, allow_pickle=False) as old:
                assert set(new.files) == set(old.files)
                for key in new.files:
                    np.testing.assert_allclose(new[key], old[key], rtol=2e-13, atol=2e-13,
                                               equal_nan=False, err_msg=key)
        elif name in CURVES:
            assert p.read_bytes().splitlines()[0] == ref.read_bytes().splitlines()[0], name
            np.testing.assert_allclose(np.loadtxt(p, delimiter=",", skiprows=1),
                                       np.loadtxt(ref, delimiter=",", skiprows=1),
                                       rtol=1e-11, atol=1e-15, equal_nan=False, err_msg=name)
        elif p.read_bytes() != ref.read_bytes():
            raise AssertionError(f"Reference mismatch: {name}")
    print("Matched", len(files), "datasets:", ", ".join(sorted(files)))
    if mode != "checks":
        pdfs = list((work / "figures").glob("*.pdf"))
        assert {p.stem for p in pdfs} == set(PANELS)
        assert all(p.read_bytes().startswith(b"%PDF-") for p in pdfs)
        print("Generated", len(pdfs), "figure PDFs.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("figures", "checks", "all"), default="all",
                        help="figures uses stored markers; checks skips plots and extrapolations")
    parser.add_argument("--out", type=Path,
                        help="retain results in a new directory outside the repository")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled.")
    if args.out:
        out = args.out.resolve()
        if out.exists() or out.is_relative_to(ROOT):
            parser.error("--out must name a new directory outside the repository")
        out.mkdir(parents=True)
        target = contextlib.nullcontext(out)
    else:
        target = tempfile.TemporaryDirectory(prefix="rn-reproduction-")
    with target as path:
        work = Path(path)
        for sub in ("data", "results", "figures"):
            (work / sub).mkdir()
        if args.mode != "figures":
            solve(work, args.mode == "all")
        if args.mode != "checks":
            make_plots(work)
        compare(work, args.mode)
        print("Checks passed." if not args.out else f"Checks passed. Results in {work}")


if __name__ == "__main__":
    main()
