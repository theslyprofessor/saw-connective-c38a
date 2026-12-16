# Square-Lattice SAW Connective Constant Lower Bound: C_38a > 2.63330775

Standalone AST-zero-float exact-integer certificate establishing

  C_38 = mu_{Z^2} > 2^64 / 7005160740000000000 = 2.6333077510... > 10533231 / 4000000 = 2.63330775,

improving on [NW2026-38a] (2.6333075) by +2.51e-7.

## Method

Applies exact 96-bit outward-downward directed-power length transport from the
pinned [Son2026-38a] base tables (`q0 = 7005181359400581633`) and [NW2026-38a]
fresh tables (`w <= 15`, `d <= 10` at `q1 = 7005161407738956280`) down to
`q_new = 7005160740000000000` using the audited strip/kernel degree caps of
[NW2026-38a]. Verifies all 4,096 componentwise subsolution and contraction
inequalities (`f = 64618609985032482`, `r = 943/1000`, `min_slack >= 4.13e25`)
and finite-stage (`k = 400`) normalized renewal mass `>= 1.000004449868283 > 1`
in exact Fraction arithmetic without non-seam refilling.

## Verification

```bash
python3 -W error verify_c38a.py
```

- Pure Python stdlib (`int` + `Fraction`), 0 AST float violations.
- Rejects 6/6 planted-error negative controls.
- Runtime: ~0.47s, peak RSS ~50.6 MB.
- `c38a_cert.json` SHA-256: `54ba09c870c198d0b812f380ff52fb9e9dac88e8f994ec0e2f626b87ad6e0c3b`.
