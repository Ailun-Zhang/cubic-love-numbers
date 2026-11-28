"""Read implementation A's full polynomials once and audit lowest-broken-axis restrictions."""
from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
INPUTS = HERE.parents[1]


def main():
    raw = (INPUTS.parent / "non_axisymmetric" / "implementation_a" / "exact_logs.json").read_bytes()
    log_data = json.loads(raw)
    compact = json.loads((INPUTS / "maps_A.json").read_bytes())
    extracted = {}
    summary = {}
    polynomial_count = 0
    term_count = 0
    retained = Counter()
    for n_key, degrees in log_data.items():
        n = int(n_key)
        for degree_key, powers in degrees.items():
            L = int(degree_key)
            assert L in (n - 1, n + 1)
            for power_key, modes in powers.items():
                power = int(power_key)
                assert power >= 1
                assert {int(h) for h in modes} == set(range(-L, L + 1))
                for mode_key, polynomial in modes.items():
                    m = int(mode_key)
                    polynomial_count += 1
                    denominator = polynomial["denominator"]
                    seen = set()
                    for num, factors in polynomial["terms"]:
                        term_count += 1
                        term = tuple(sorted(tuple(f) for f in factors))
                        assert num and term not in seen
                        seen.add(term)
                        assert sum(w * e for w, ell, h, e in term) == n
                        assert sum(h * e for w, ell, h, e in term) == m
                        assert sum(e for w, ell, h, e in term) % 2 == 1
                        # Retain all monomials compatible with coaxial data below c,
                        # with no restriction on data at c and above.
                        for c in range(max(2, n - 2), 7):
                            if any(w < c and h != 0 for w, ell, h, e in term):
                                continue
                            assert n == c + 2 and m != 0, (c, n, L, power, m, term)
                            assert power == 1, (c, n, L, power, m, term)
                            assert len(term) == 2 and term[0] == (1, 2, 0, 2)
                            w, ell, h, e = term[1]
                            assert (w, h, e) == (c, m, 1) and ell in (c - 1, c + 1)
                            key = (c, L, ell, m)
                            assert key not in extracted
                            extracted[key] = Fraction(num, denominator)
                            retained[c] += 1

    output = {}
    for c in range(2, 7):
        entries = 0
        for m in range(1, c + 2):
            cols = [ell for ell in (c - 1, c + 1) if ell >= m]
            M = []
            for L in (c + 1, c + 3):
                row = []
                for ell in cols:
                    value = extracted.get((c, L, ell, m), 0)
                    conjugate = extracted.get((c, L, ell, -m), 0)
                    assert value == conjugate
                    row.append(str(value))
                    entries += 1
                M.append(row)
            output[f"{c},{m}"] = dict(cols=cols, M=M)
        summary[c] = {"compared_positive_m_entries": entries,
                      "nonzero_terms_both_m_signs": retained[c]}
    assert output == compact
    audit = dict(
        full_polynomial_sha256=sha256(raw).hexdigest(),
        levels_in_full_file=sorted(map(int, log_data)),
        log_powers_in_full_file=sorted({int(k) for dd in log_data.values()
                                        for pp in dd.values() for k in pp}),
        total_polynomials=polynomial_count,
        total_nonzero_monomials=term_count,
        by_lowest_noncoaxial_level=summary,
        checks=["each monomial has stated weight, azimuth and odd amplitude degree",
                "log-free through c+1 under full lower-level coaxial restriction",
                "only q^2 times one level-c datum at c+2, both m signs",
                "all log powers above one vanish under that restriction",
                "no s, no level-(c+1) data, no mixed zonal lower-weight background terms",
                "all positive and negative m values agree; positive m matches compact A"])
    (HERE / "a_audit.json").write_text(json.dumps(audit, indent=2) + "\n", encoding="utf-8")
    (HERE / "a_extract.json").write_text(json.dumps(output, indent=1) + "\n", encoding="utf-8")
    print(json.dumps(audit, indent=2, ensure_ascii=True))


if __name__ == "__main__":
    main()

