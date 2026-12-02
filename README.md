# Horizon Resonances Give Black Holes Cubic Love Numbers: code and data

Code and data for the Letter

> **Horizon Resonances Give Black Holes Cubic Love Numbers**
>
> Alan Zhang (Department of Physics and Astronomy, McMaster University, and Perimeter Institute for Theoretical Physics)
>
> [arXiv:2612.01349](https://arxiv.org/abs/2612.01349)

Static Love numbers of black holes vanish in linear theory, and static tides of an extremal Reissner–Nordström black hole decay toward the horizon with integer exponents, so the deformed horizon was expected to stay smooth. The Letter shows that one resonance at third order in the tide changes both. Away from extremality, regularity at the horizon generates cubic Love numbers at every charge, down to Schwarzschild. At extremality the Maxwell invariant acquires a term $r^n\log r$, with $r$ an affine distance from the horizon and $n=4$ for generic tides, unless the tide has a common symmetry axis, as the static tide of a single companion does; the horizon is then real-analytic.

This repository holds the calculations behind these statements: scripts, stored outputs and run logs, with independent implementations of the main results. Equation, section and figure numbers refer to the arXiv version of the Letter and its Supplemental Material (SM).

The companion paper, *Horizon resonances, near-extremal thermodynamics and singular non-BPS black holes in Calabi–Yau compactifications* (A. Zhang and Y. Zhou, [arXiv:2611.39093](https://arxiv.org/abs/2611.39093)), has its own [repository](https://github.com/Ailun-Zhang/horizon-resonances).

## What is here

| Folder | Contents | In the Letter |
|---|---|---|
| [`non_axisymmetric/`](non_axisymmetric/) | Two independent solvers for static tides without symmetry: the cancellation at level three and the logarithms at level four | Eqs. (1) and (2), SM S1–S2 |
| [`level4_criterion/`](level4_criterion/) | The criterion: the level-four logarithms vanish only for tides with a common axis | SM S3 |
| [`level5_quadrupole/`](level5_quadrupole/), [`higher_levels/`](higher_levels/), [`regular_polygons/`](regular_polygons/) | Logarithms beyond level four: a pure quadrupole, the lowest non-coaxial multipole at every level, and masses on a regular polygon | SM S2–S3, Fig. 2 |
| [`near_horizon_series/`](near_horizon_series/), [`weyl_recursion/`](weyl_recursion/), [`factorization/`](factorization/), [`convergence/`](convergence/) | Tides with a common axis: no logarithm at any order, checked by four methods | Eq. (4), SM S4 |
| [`exterior_sources/`](exterior_sources/) | The matter that produces the tides, the map from applied moments to horizon data, and the regularity of the fields | Eq. (3), SM S5–S6 |
| [`four_derivative_eft/`](four_derivative_eft/), [`scalar_control/`](scalar_control/) | Four-derivative corrections and a scalar coupling, both of which break integrability | Eq. (5), SM S7 |
| [`away_from_extremality/`](away_from_extremality/) | The cubic Love numbers at every charge, their Schwarzschild limit with an independent check, the worldline couplings, and the expansion near extremality | Eqs. (6) and (7), Figs. 3 and 4, SM S8 |
| [`figures/`](figures/) | The four figures and their data | Figs. 1–4 |

Every folder has its own `README.md`. At the top level, [`REPRODUCING.md`](REPRODUCING.md) maps each result of the Letter and SM to its script, command and expected output; [`SMOKE_TESTS.md`](SMOKE_TESTS.md) lists the commands run from this copy with their times; [`PATCHES.md`](PATCHES.md) lists the edits made to the original records; and `MANIFEST.sha256` holds the SHA-256 of every file.

## Requirements

* Python 3.12 with the packages pinned in [`requirements.txt`](requirements.txt): SymPy, mpmath, NumPy, SciPy and Matplotlib. The stored results were produced with CPython 3.12.13.
* Wolfram Language 15 (Mathematica, or wolframscript with a local kernel) runs the `.wl` checks.

## Quick start

```sh
git clone https://github.com/Ailun-Zhang/cubic-love-numbers.git
cd cubic-love-numbers
python -m venv .venv && . .venv/bin/activate        # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
python -I make_manifest.py --check                  # every file matches MANIFEST.sha256

cd figures && python -B check_examples.py && cd ..              # level-four logarithms of the examples, Eq. (2)
cd near_horizon_series && python -B gnc_series.py 3 && cd ..    # common axis: no logarithm through level three
cd away_from_extremality/every_charge && python -B verify_text_numbers.py && cd ../..          # Eq. (6) and SM S8
cd away_from_extremality/schwarzschild_check && python -B compute.py --shift-check && cd ../..  # independent check
```

The four checks take about fifteen seconds in total. Run each command from the folder shown; `-B` keeps Python from writing bytecode next to the records. The manifest check skips the virtual environment and the other local files that `.gitignore` lists, so it can be repeated at any time. `gnc_series.py` rewrites its stored output with new timings, which the check then lists as changed; `git restore .` or a fresh clone brings the released file back.

## Reproducing a specific result

Look up the equation, section or figure in [`REPRODUCING.md`](REPRODUCING.md). Each row names the record, the command and the expected output, and the sections below the table list every command of each folder with its run time. Most checks take seconds; the longest take a few minutes.

## Conventions

The near-horizon calculations use $M=Q=1$, and "level $n$" is the coefficient of $r^n$. $\mathcal Q$ is the quadrupole part of the level-one coefficient of the electric potential, and $\mathcal D$ and $\mathcal O$ are the dipole and octupole parts of its level-two coefficient; $\lambda_3$ and $\lambda_5$ are the level-four logarithms of Eq. (1). Away from extremality $k=\sqrt{M^2-Q^2}$ and $\varrho$ is the areal radius minus $M$. The notation of the other calculations is in [`REPRODUCING.md`](REPRODUCING.md#notation).

## License

The code and data are released under the MIT License ([`LICENSE`](LICENSE)).

## How to cite

If you use the code or data, please cite the Letter and this repository; [`CITATION.cff`](CITATION.cff) has the same information in machine-readable form.

```bibtex
@article{Zhang2026CubicLove,
  author        = {Zhang, Alan},
  title         = {Horizon Resonances Give Black Holes Cubic {Love} Numbers},
  year          = {2026},
  eprint        = {2612.01349},
  archivePrefix = {arXiv},
  primaryClass  = {gr-qc}
}

@software{Zhang2026CubicLoveCode,
  author  = {Zhang, Alan},
  title   = {Horizon Resonances Give Black Holes Cubic {Love} Numbers: code and data},
  version = {1.0.0},
  year    = {2026},
  url     = {https://github.com/Ailun-Zhang/cubic-love-numbers}
}
```

Questions and reports of problems are welcome as GitHub issues.
