# Computational checks

These scripts check algebraic identities, numerical bounds, and integral
formulas in `unequal_planar_quadruple_bubbles.tex`. Run the following
commands from the repository root.

```sh
uv venv venv && uv pip install --python venv/bin/python -r verifiche/requirements.txt
venv/bin/python verifiche/check_symbolic.py
venv/bin/python verifiche/check_numeric.py
python3 verifiche/check_transfer_bounds.py
```

## Exact bounds

[check_transfer_bounds.py](check_transfer_bounds.py) uses standard-library
fractions to check the constants in the Reuleaux inequality, the pressure
and drift bounds, the integrated deficit for reflected rays, the pressure gap and
the finite transfer inequality. It assumes the bounds
`3.141 < π < 3.142` and checks them against `math.pi` separately.

## Symbolic checks

[check_symbolic.py](check_symbolic.py) uses SymPy to verify the following
identities in the paper.

- The chart pressure formulas, inverse widths and threshold.
- The concavity argument for the Reuleaux function `K`, including the identity
  for `K''`. For the chord estimate it checks the initial data,
  `b''(s) = s sin(s)` and the representation of `N` using the integral of `b`.
- The directional minimum for each pattern of tied areas on a grid of directions.
- The inversion comparison for the cross derivative.
- The two-scale comparison on the opposite ray, the arithmetic mean identity,
  the three-ray area estimate, the radial deficit identity
  and the convex lower bound for reflected rays and the pressure gap factor.
- The difference between the triangular mean curvature and the drift,
  the quadrangular drift bounds and the mean transfer directions.

## Numerical checks

[check_numeric.py](check_numeric.py) uses SciPy for numerical integration
in the Möbius chart. The observed values below describe sample runs.
These tests provide numerical evidence and do not replace the proofs.

- Compare the integral formulas for `∂_{p2} M1` and `∂_{p2} B1` with
  finite differences of numerically integrated areas (relative error about
  `1e-7`).
- Check the area loss ratio. The largest observed value was 0.26,
  compared with the theoretical upper bound `1/2`.
- Check the threshold identity `B2 = f(L) + m2(L)`.
- Check the decoration dilation estimate. The smallest observed value of
  `s f'/f` was about 2.0023, above the lower bound `2`.
  The script also tests the radial primitive estimate and the integrated
  three-ray bound for 10 radii and 21 angles.
- Test the two intermediate-value steps on six area vectors, including
  double and triple bubbles, equal areas and unequal areas.
- Reconstruct the sandwich with areas `(4,3,2,1)` and check the rounded
  values in the figure caption.
- Test pressure ordering, saturation bounds, triangular mean curvature and uniform drift
  on randomly generated ordered sandwiches.
- Test the Reuleaux inequality on 20,000 random triangles.
- Compare the area ratios at two scales with the opposite ray for 25 radii,
  six scale ratios and 31 angles. Test the normalized radial deficit identity.
  Check that the area contributed by each pair of reflected rays is at most
  R² − 2R³/81 for 25 radii and 21 samples of each angle.
- Sample the middle ordering wall at 13 angles and six widths per angle,
  including the endpoint where `λ = μ`. Check both inequalities in
  `eq:wall-increments` for the combined sector areas. The largest sampled pressure
  gap was about 0.0822, below the bound `1/7 ≈ 0.143`.
