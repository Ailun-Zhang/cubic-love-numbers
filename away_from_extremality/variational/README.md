# Variational calculation of the tidal response

This derivation starts from the action and reconstructs the cubic response in the equations of motion. To run it in a fresh Wolfram Language kernel, set the working directory to the repository root and evaluate

```wl
response = Get["away_from_extremality/variational/run_all.wl"];
response["success"]
response["results"]["degree5"]
```

| Program | Result |
|---|---|
| [quartic_action.wl](quartic_action.wl) | Derives the degree-three response and the six seed maps. |
| [quartic_five.wl](quartic_five.wl) | Computes the degree-five channel from the same action. |
| [quartic_quadrupoles.wl](quartic_quadrupoles.wl) | Tests independent gravitational and electric quadrupoles. In Eq. (S55) the two coefficients are $-64/2835$ and $136/2835$. |
| [angular_stf.wl](angular_stf.wl) | Tests the angular decomposition and the symmetric trace-free tensor normalization. |
| [charge_checks.wl](charge_checks.wl) | Converts seed coefficients into physical moments and checks the two charge sectors. |
| [radial_checks.wl](radial_checks.wl) | Checks radial solutions, parity and endpoint behavior on the real exterior branch. |

The [vertex comparison](compare_vertices.py) evaluates the [route A kernel](../route_a/response.py) on additional shapes. The [direct projection](strong_rows.py) uses the strong field equations. Both take the repository root as their argument. They reuse the indicated solver inputs and test different parts of the calculation.

[Vertex results](compare_vertices_output.txt) · [Polarized equations](strong_rows_output.txt) · [Reference calculations](../../REPRODUCING.md)
