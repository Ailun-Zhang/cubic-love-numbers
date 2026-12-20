# Horizon Resonances Give Black Holes Cubic Love Numbers: code and data

Code and data for the Letter

> **Horizon Resonances Give Black Holes Cubic Love Numbers**
>
> Alan Zhang (Department of Physics and Astronomy, McMaster University, and Perimeter Institute for Theoretical Physics)
>
> [arXiv:2612.01349](https://arxiv.org/abs/2612.01349)

What can an uncharged black hole tell us about the horizon of an extremal charged one? Under the same gravitational tide, the exterior response of a Schwarzschild black hole fixes the coefficient of a logarithm in the electromagnetic invariant at the extremal horizon. The two measurements probe the same cubic resonance.

**[Revised Letter, code and tests](v2/README.md)** · [Numerical tables and map grids](v2/data/README.md) · [First-preprint snapshot](https://github.com/Ailun-Zhang/cubic-love-numbers/tree/ad7c345ea5f4449b46a789831ec606a89c87e690)

To reproduce the triangle prediction with the Python standard library alone, run this command from the repository root.

```sh
python -B v2/checks/triangle.py
```

The Schwarzschild coefficient $1792/1061775$ gives the extremal coefficient $76/11$. Reversing a small tilt between two applied tides provides a signed check. The [exact output](v2/results/triangle.txt) includes the contractions, angular norms and both slopes.

The [v2 guide](v2/README.md) follows the revised numbering, including the End Matter and Supplemental Material. The original calculations remain in their existing directories. The table below and the commands for those directories follow [v1](https://arxiv.org/abs/2612.01349v1).

The companion paper, *Horizon resonances, near-extremal thermodynamics and singular non-BPS black holes in Calabi–Yau compactifications* (A. Zhang and Y. Zhou, [arXiv:2611.39093](https://arxiv.org/abs/2611.39093)), has its own [repository](https://github.com/Ailun-Zhang/horizon-resonances).

## Original calculations and numbering

| Folder | Contents | In v1 |
|---|---|---|
| [`non_axisymmetric/`](non_axisymmetric/) | Two independent solvers for static tides without symmetry: the cancellation at level three and the logarithms at level four | Eqs. (1) and (2), SM S1–S2 |
| [`level4_criterion/`](level4_criterion/) | The criterion: the level-four logarithms vanish only for tides with a common axis | SM S3 |
| [`level5_quadrupole/`](level5_quadrupole/), [`higher_levels/`](higher_levels/), [`regular_polygons/`](regular_polygons/) | Logarithms beyond level four: a pure quadrupole, the lowest non-coaxial multipole at every level, and masses on a regular polygon | SM S2–S3, Fig. 2 |
| [`near_horizon_series/`](near_horizon_series/), [`weyl_recursion/`](weyl_recursion/), [`factorization/`](factorization/), [`convergence/`](convergence/) | Tides with a common axis: no logarithm at any order, checked by four methods | Eq. (4), SM S4 |
| [`exterior_sources/`](exterior_sources/) | The matter that produces the tides, the map from applied moments to horizon data, and the regularity of the fields | Eq. (3), SM S5–S6 |
| [`four_derivative_eft/`](four_derivative_eft/), [`scalar_control/`](scalar_control/) | Four-derivative corrections and a scalar coupling, both of which break integrability | Eq. (5), SM S7 |
| [`away_from_extremality/`](away_from_extremality/) | The cubic Love numbers at every charge, their Schwarzschild limit with an independent check, the worldline couplings, and the expansion near extremality | Eqs. (6) and (7), Figs. 3 and 4, SM S8 |
| [`figures/`](figures/) | The four figures and their data | Figs. 1–4 |

At the top level, [`REPRODUCING.md`](REPRODUCING.md) maps each result of the Letter and SM to its script, command and expected output; [`SMOKE_TESTS.md`](SMOKE_TESTS.md) lists the commands run from this copy with their times; [`PATCHES.md`](PATCHES.md) lists the edits made to the original records; and `MANIFEST.sha256` holds the SHA-256 of every file.

## Requirements

* Python 3.12 with the packages pinned in [`requirements.txt`](requirements.txt): SymPy, mpmath, NumPy, SciPy and Matplotlib. The stored results were produced with CPython 3.12.13.
* Wolfram Language 15 (Mathematica, or wolframscript with a local kernel) runs the `.wl` checks.

## Reproducing the calculation

```sh
git clone https://github.com/Ailun-Zhang/cubic-love-numbers.git
cd cubic-love-numbers
python -m venv .venv && . .venv/bin/activate        # Windows: .venv\Scripts\activate
python -m pip install -r requirements.txt
python -I make_manifest.py --check                  # every file matches MANIFEST.sha256

python -B v2/reproduce.py                           # all revised datasets and plots, in a scratch directory
```

The original v1 checks can also be run separately.

```sh
cd figures && python -B check_examples.py && cd ..              # level-four logarithms of the examples, Eq. (2)
cd near_horizon_series && python -B gnc_series.py 3 && cd ..    # common axis: no logarithm through level three
cd away_from_extremality/every_charge && python -B verify_text_numbers.py && cd ../..          # Eq. (6) and SM S8
cd away_from_extremality/schwarzschild_check && python -B compute.py --shift-check && cd ../..  # independent check
```

The four v1 checks take about fifteen seconds in total. Run each command from the folder shown; `-B` keeps Python from writing bytecode next to the records. The manifest check skips the virtual environment and the other local files that `.gitignore` lists, so it can be repeated at any time. `gnc_series.py` rewrites its stored output with new timings, which the check then lists as changed. Run those original tests in a disposable checkout if you want to retain the original timings.

## Reproducing a specific result

For the revised results see [v2](v2/README.md). For v1 look up the equation, section or figure in [`REPRODUCING.md`](REPRODUCING.md). Each row names the record, the command and the expected output, and the sections below the table list every command of each folder with its run time. Most checks take seconds; the longest take a few minutes.

## Conventions

The revised Letter uses $k=\sqrt{1-(Q/M)^2}$ and $K=Mk$. The original near-horizon calculations use $M=Q=1$, and "level $n$" is the coefficient of $r^n$. $\mathcal Q$ is the quadrupole part of the level-one coefficient of the electric potential, and $\mathcal D$ and $\mathcal O$ are the dipole and octupole parts of its level-two coefficient; $\lambda_3$ and $\lambda_5$ are the level-four logarithms of v1 Eq. (1). In the original exterior calculation $k=\sqrt{M^2-Q^2}$ and $\varrho$ is the areal radius minus $M$. The notation of the other calculations is in [`REPRODUCING.md`](REPRODUCING.md#notation).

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
  version = {1.1.0},
  year    = {2026},
  url     = {https://github.com/Ailun-Zhang/cubic-love-numbers}
}
```

Questions and reports of problems are welcome as GitHub issues.
