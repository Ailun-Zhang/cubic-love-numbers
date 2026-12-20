"""Fit the four reduced coefficients using A at c=2,...,6; evaluate later data separately.

Usage from the higher_levels directory:
    python -I derivation/fit_entries/fit.py
    python -I derivation/fit_entries/fit.py --test
The first command never opens any implementation-B file or sectoral-data script.
The second checks every available B run against the frozen output of the first.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
N, u = sp.symbols("N u")


def raising_factor(j, u):
    """Unnormalized shift-by-two coefficient in the A basis."""
    return ((j + 1)**2 - u) * ((j + 2)**2 - u)


def map_entry(record, row, column):
    return sp.Rational(record["M"][row][column])


def reduced_coefficients(table, c):
    """Separate angular shapes, parametrizing M12=u*(h+g*u)."""
    j = c + 1
    r1 = table[f"{c},1"]
    r2 = table[f"{c},2"]
    aa = map_entry(r1, 0, 0) / raising_factor(j - 2, 1)
    dd = map_entry(r1, 1, -1) / raising_factor(j, 1)
    b1 = map_entry(r1, 0, -1)
    b2 = map_entry(r2, 0, -1) / 4
    gg = (b2 - b1) / 3
    hh = b1 - gg
    return {"a": aa, "d": dd, "g": gg, "h": hh}


def fit():
    table = json.loads((ROOT / "maps_A.json").read_text())
    training = range(2, 7)
    reduced = {c + 1: reduced_coefficients(table, c) for c in training}

    # Denominator ansatz from poles at small integer and half-integer shifts.
    # These were selected by inspecting A and the supplied sectoral family.
    # Interpolation produces candidates; it does not prove the pole ansatz.
    abot = N**2 * (N - 1) * (N + 1) * (2*N - 3) * (2*N - 1) * (2*N + 1) * (2*N + 3)
    bbot = N * (N + 1)**2 * (2*N - 1) * (2*N + 1) * (2*N + 3)**2
    dbot = N * (N + 1)**3 * (N + 2) * (2*N + 1) * (2*N + 3)**2 * (2*N + 5)
    denoms = {"a": abot, "d": dbot, "g": bbot, "h": bbot}
    out = {}
    for key, denominator in denoms.items():
        pts = [(n, denominator.subs(N, n) * red[key]) for n, red in reduced.items()]
        numerator = sp.factor(sp.interpolate(pts, N))
        out[key] = sp.factor(numerator / denominator)

    entries = {
        "M11": sp.factor(out["a"] * u * raising_factor(N - 2, u)),
        "M12": sp.factor(u * (out["h"] + out["g"] * u)),
        "M21": sp.Integer(0),
        "M22": sp.factor(out["d"] * u * raising_factor(N, u)),
    }
    # Independently verify the supplied formulas for maximally rotating black data.
    alpha_low = -18*N*(N-1)*(N-2)*(N+3)/((N+1)**2*(2*N+1)*(2*N+3)**2)
    alpha_high = -6*N*(N-2)*(N+3)*(2*N**2+8*N+15)/((N+1)**2*(2*N+3)**2*(2*N+5))
    assert sp.cancel(entries["M12"].subs(u, N**2) - alpha_low) == 0
    assert sp.cancel(entries["M22"].subs(u, N**2) - 4 * alpha_high/(N+2)) == 0
    per_level = {}
    for key, record in table.items():
        c, m = map(int, key.split(","))
        assert c in training
        for jcol, ell in enumerate(record["cols"]):
            for row in (0, 1):
                name = ("M11", "M21")[row] if ell == c-1 else ("M12", "M22")[row]
                actual = map_entry(record, row, jcol)
                assert actual == entries[name].subs({N: c+1, u: m*m}), (c,m,name)
                per_level[c] = per_level.get(c, 0) + 1
    result = {
        "conventions": "A amplitudes, N=c+1, u=m^2; rows N,N+2; columns N-2,N",
        "training": "Only implementation A c=2 through 6 was opened by fit(). Supplied sectoral expressions informed denominator choice. Empirical denominator ansatz.",
        "reduced": {k:str(v) for k,v in out.items()},
        "entries": {k:str(v) for k,v in entries.items()},
        "implementation_A_exact_entries_checked_by_c": per_level,
        "number_A_checked": sum(per_level.values()),
        "sectoral_closed_forms_match_symbolically": True,
    }
    (HERE / "result.json").write_text(json.dumps(result, indent=2) + "\n")
    return result


def test_frozen():
    # The fitting stage has no B input, and the checking stage never changes the fit.
    fit_result = json.loads((HERE / "result.json").read_text())
    entries = {k:sp.sympify(v, locals={"N": N, "u":u}) for k,v in fit_result["entries"].items()}
    checks = {}
    for file in sorted((ROOT / "runs_B").glob("*.json")):
        record = json.loads(file.read_text())
        c, m, col = (record[key] for key in ("c", "m", "col"))
        names = ("M11","M21") if col == "mp" else ("M12","M22")
        for target,name in zip((c+1,c+3),names):
            res = entries[name].subs({N:c+1, u:m*m}) - sp.Rational(record[f"MA_{target}"])
            assert res == 0, (file, name, res)
            checks[c] = checks.get(c,0) + 1
    result = {"B_entries_checked_by_level": dict(sorted(checks.items())), "total":sum(checks.values())}
    (HERE / "held_out_checks.json").write_text(json.dumps(result,indent=2) + "\n")
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--test", action="store_true", help="Read frozen fit and compare to available B data")
    args = parser.parse_args()
    print(json.dumps(test_frozen() if args.test else fit(), indent=2))
