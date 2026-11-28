"""Exact comparison of the proposed A-basis formulas, using raw B-basis coefficients."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path
import argparse
import json
import re

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1]


def entries(c, m, ell):
    """Return [output c+1, output c+3] for unit A amplitude in degree ell."""
    n = c + 1
    t = m * m
    assert c >= 2 and 1 <= abs(m) <= ell
    if ell == c - 1:
        p = -6 * (n + 3) * (2 * (n - 1)**2 + 7) * t
        h = ((n - 1)**2 - t) * (n*n - t)
        d = n*n * (n - 1) * (n + 1) * (2*n - 3) * (2*n - 1) * (2*n + 1) * (2*n + 3)
        return F(p * h, d), F(0)
    assert ell == c + 1
    p = 18 * (n - 2) * (n + 3) * t * (3*n*(n+1) - 1 - 5*t)
    d = n * (n+1)**2 * (2*n-1) * (2*n+1) * (2*n+3)**2
    p2 = -6 * (n-2) * (n+3) * (2*(n+2)**2 + 7) * t
    h2 = ((n+1)**2-t) * ((n+2)**2-t)
    d2 = n*(n+1)**3 * (n+2) * (2*n+1) * (2*n+3)**2 * (2*n+5)
    return F(p, d), F(p2*h2, d2)


def kappa(ell, m):
    return F(factorial(ell + m), factorial(ell))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--require-complete", action="store_true")
    args = p.parse_args()
    compact = json.loads((INPUTS / "maps_A.json").read_bytes())
    extracted = json.loads((HERE / "a_extract.json").read_bytes())
    assert compact == extracted
    a_checked = Counter()
    check_columns = {}
    for key, matrix in compact.items():
        c, m = map(int, key.split(","))
        for i, ell in enumerate(matrix["cols"]):
            prediction = entries(c, m, ell)
            observation = tuple(F(row[i]) for row in matrix["M"])
            assert prediction == observation, ("A", c, m, ell, prediction, observation)
            assert prediction == entries(c, -m, ell)
            a_checked[c] += 2
            check_columns[(c, m, ell)] = observation

    jobs = set()
    for line in (INPUTS / "jobs_B.txt").read_text().splitlines():
        c0, m0, col = line.split()
        jobs.add((int(c0), int(m0), col))
    observed = set()
    b_checked = Counter()
    b_overlap = Counter()
    dig = sha256()
    for path in sorted((INPUTS / "runs_B").glob("c*_m*_*.json")):
        raw = path.read_bytes()
        d = json.loads(raw)
        c, m, col, ell = (d[k] for k in ("c", "m", "col", "ell"))
        assert path.stem == f"c{c}_m{m}_{col}"
        assert ell == {"mp": c - 1, "black": c + 1}[col]
        assert (c,m,col) in jobs and (c,m,col) not in observed
        observed.add((c,m,col))
        dig.update(path.name.encode("ascii") + b"\x00" + raw)
        prediction = entries(c, m, ell)
        for i, L in enumerate((c+1, c+3)):
            # lb = (amplitude in output B basis with a B-unit input).
            # Divide by the input Wigner conversion to form an A-unit input.
            reconstructed = F(d[f"lamB_{L}"]) * kappa(L,m) / kappa(ell,m)
            assert reconstructed == F(d[f"MA_{L}"])
            assert prediction[i] == reconstructed, ("B", c, m, ell, L, prediction[i], reconstructed)
            b_checked[c] += 1
            if (c,m,ell) in check_columns:
                assert check_columns[c,m,ell][i] == reconstructed
                b_overlap[c] += 1

    ng_checked = []
    pattern = r"N=(\d+): alpha_N (-?[\d/]+) ok, alpha_N\+2 (-?[\d/]+) ok"
    for line in (INPUTS.parent / "regular_polygons" / "out_closed_forms.txt").read_text().splitlines():
        match = re.fullmatch(pattern, line)
        if match:
            n = int(match[1])
            observed_ngon = (F(match[2]), 4 * F(match[3]) / (n + 2))
            assert entries(n - 1, n, n) == observed_ngon
            ng_checked.append(n)
    assert ng_checked == list(range(3, 11))
    assert entries(5, 5, 6)[0] == 0 and entries(5,5,6)[1] < 0
    missing = sorted(jobs - observed)
    # A and B overlap intentionally; report both the comparison count and unique entries.
    unique = dict(a_checked + b_checked)
    for c, n in b_overlap.items():
        unique[c] -= n
    result = dict(
        positive_m_A_scalar_entries=dict(sorted(a_checked.items())),
        B_run_count=len(observed), B_manifest_count=len(jobs),
        B_runs_filenames_and_bytes_sha256=dig.hexdigest(),
        B_scalar_entries=dict(sorted(b_checked.items())),
        A_B_overlap_scalar_entries=dict(sorted(b_overlap.items())),
        unique_matrix_entries_by_level=dict(sorted(unique.items())),
        ngon_reference_N_checked=ng_checked,
        single_channel_c5_m5=[str(v) for v in entries(5,5,6)],
        pending_B_runs=[f"c{c}_m{m}_{col}" for c,m,col in missing])
    (HERE / "comparison.json").write_text(json.dumps(result, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(result, indent=2))
    if args.require_complete:
        assert not missing, missing


if __name__ == "__main__":
    main()

