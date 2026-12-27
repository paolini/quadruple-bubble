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

## Exact bounds in Appendix A

The paper includes [check_transfer_bounds.py](check_transfer_bounds.py)
directly in Appendix A. It checks nine groups of estimates using exact
fractions and requires only the Python 3 standard library. It assumes the
well-known bounds `3.141 < π < 3.142` and checks that they imply
`3.14 < π < 22/7`. Each successful
check prints the corresponding equation label from the LaTeX source.

## Symbolic checks

The symbolic checks include the pressure at the limiting decoration width
and the inverse formula for the width, as well as both transfer bounds for two and three areas.

[check_symbolic.py](check_symbolic.py) uses SymPy and rational arithmetic
to check the following calculations.

- The Reuleaux inequality proof uses the identities
  `f1f2+f2f3+f3f1 = 3√3 f̄-2` and `2∏sin A_i = ½∑sin 2A_i`,
  the formula for `K''` in terms of `N(2a)`, the derivatives of `N`,
  and the value `K(π/6)=A0`.
- The single-ray comparison and its radial primitive give the growth exponent `8/7`.
- The quadratic growth estimate uses the radial derivative identity,
  the first two moments over three rotations, the tangent line bound,
  and the derivative of the radial primitive.
- The area loss bound uses the numerator of the derivative, the constants
  `2/7`, `23/56`, and `5/28`, and the formula for `G'`.
- The triangular cut construction and signed curvature monotonicity use
  the equation of the third circle and the formula for `k3(ρ)`.
- The pressure calculations cover the pressure formula, the threshold
  decoration, and the admissibility condition for each width.
- The script also checks rational bounds for the pressure gap, the areas along
  reflected rays, and the finite transfer bound obtained from the uniform drift.
  The final estimates assume `157/50 < π < 22/7`, as in the paper.

## Numerical checks

[check_numeric.py](check_numeric.py) uses SciPy for numerical integration
in the Möbius chart. The observed values below describe sample runs.
These tests provide numerical evidence and do not replace the proofs.

- Compare the exact formulas for `∂_{p2} M1` and `∂_{p2} B1 = G(θ)` with
  finite differences of numerically integrated areas (relative error about
  `1e-7`).
- Check the area loss ratio. The largest observed value was 0.26,
  compared with the theoretical upper bound `23/56 ≈ 0.41`.
- Check the threshold identity `B2 = f(L) + m2(L)`.
- Check the decoration dilation estimate. The smallest observed value of
  `s f'/f` was about 2.0023, above the lower bound `2`.
  The script also tests the radial primitive estimate and the integrated
  three-ray bound for 10 radii and 21 angles.
- Test the two intermediate-value steps on six area vectors, including
  double and triple bubbles, equal areas and unequal areas.
- Reconstruct the sandwich with areas `(4,3,2,1)` and check the rounded
  values in the figure caption.
- Test pressure ordering, saturation bounds, `K_i`, and transfer drift
  on randomly generated ordered sandwiches.
- Test the Reuleaux inequality on 20,000 random triangles.
- Test the single-ray growth bound and the integrated area bound for reflected rays.
- Sample the middle ordering wall at 13 angles and six widths per angle,
  including the endpoint where `λ = μ`. The largest sampled pressure
  gap was about 0.0822, below the bound `1/7 ≈ 0.143`.
