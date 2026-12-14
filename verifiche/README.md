# Verifiche al calcolatore

Script che controllano identità algebriche, costanti numeriche e formule
integrali di `unequal_planar_quadruple_bubbles_v16.tex`.

```
uv venv venv && uv pip install --python venv/bin/python -r verifiche/requirements.txt
venv/bin/python verifiche/check_symbolic.py
venv/bin/python verifiche/check_numeric.py
```

## `check_symbolic.py` (sympy, aritmetica esatta)

- Thm Reuleaux: identità `f1f2+f2f3+f3f1 = √3F-2`, formula di `K''` tramite `N(2a)`,
  derivate di `N`, `K(π/6)=A0`, identità `2∏sin A_i = ½∑sin 2A_i`.
- Lemma decoration-dilation: somma sull'orbita `= H(r, cos 3φ)`, formula di `∂_c N`,
  fattorizzazione di `N(r,-1)`.
- Lemma lossbound: numeratore della derivata, costanti `2/7`, `23/56`, `5/28`, formula di `G'`.
- Lemma two-side / Thm signed monotonicity: equazione del terzo cerchio e `k3(ρ)`.
- Formula delle pressioni `r_θ(s)`, soglia `L_θ`, dominio `Ω`.
- Tutte le disuguaglianze razionali di pressure-gap, comparable drift e finite transfer.

## `check_numeric.py` (scipy, quadratura nella carta)

- Lemma lossderivative: confronto della formula esatta per `∂_{p2} M1` e `∂_{p2} B1 = G(θ)`
  con differenze finite di aree integrate numericamente (errore relativo ~1e-7).
- Lemma lossbound: rapporto massimo osservato 0.26 (il lemma dimostra ≤ 23/56 ≈ 0.41).
- Identità di soglia `B2 = f(L) + m2(L)`.
- Lemma decoration-dilation: minimo osservato di `s f'/f` ≈ 2.00 (> 15/8).
- Sandwich ordinati casuali: ordine delle pressioni, limiti di saturazione, `K_i`, drift.
- Disuguaglianza Reuleaux su 20000 triangoli casuali.
- Prop pressure-gap: gap massimo osservato ≈ 0.05 (il bound è 4/15 ≈ 0.27).

I controlli numerici sono a campione: confermano le formule, non sostituiscono le dimostrazioni.
