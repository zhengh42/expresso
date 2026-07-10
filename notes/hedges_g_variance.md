# Hedges' g Variance Formula — Implementation Notes

## Background

Hedges' g is a bias-corrected version of Cohen's d for standardised mean
differences. The correction factor J shrinks d toward zero to remove the
positive bias that Cohen's d has in small samples:

```
d = (mean_case - mean_control) / sp          # Cohen's d (pooled SD)
J = 1 - 3 / (4 * df - 1)                    # df = n1 + n0 - 2
g = d * J                                    # Hedges' g
```

J is always < 1 (converges to 1 as n → ∞), so g is always slightly smaller
in magnitude than d. For large samples (n > 50 per group) the difference
is negligible.

---

## Formula variants

`gene_hedges_g()` exposes six Var(g) implementations via `var_method`. They
vary in:
1. Whether J² deflates the **first term** (uncertainty in the mean difference)
2. Whether **d or g** appears in the second term numerator (equivalent
   numerically: J²·d² = g²)
3. The **denominator** of the second term (2N, 2df, or 2(N−3.94))

```r
# N = n1+n0, df = N-2, g = d*J

# No J² on first term:
plugin         <- N / (n1 * n0) + g^2 / (2 * N)
plugin2        <- N / (n1 * n0) + g^2 / (2 * df)
metaIntegrator <- N / (n1 * n0) + g^2 / (2 * (N - 3.94))

# J² on first term, d² in second term (J²·d² = g²):
DeltaMethod    <- J^2 * (N / (n1 * n0) + d^2 / (2 * N))    # ← DEFAULT
DeltaMethod2   <- J^2 * (N / (n1 * n0) + d^2 / (2 * df))

# J² on first term, g² in second term (extra J² relative to DeltaMethod):
effsize        <- J^2 * (N / (n1 * n0) + g^2 / (2 * N))
```

Key relationship: since g = d·J, we have J²·d² = g², so the **second terms**
of `DeltaMethod` and the no-J² `plugin` (`g²/(2N)`) form are equal. However,
the **first terms differ**: `DeltaMethod` has J²·N/(n1·n0) while `plugin` has
N/(n1·n0). Since J < 1, `DeltaMethod` gives a strictly smaller overall
variance. The same logic applies to `DeltaMethod2` vs `plugin2` (`g²/(2df)`).
`effsize` is distinct because it applies J² to the second term **on top of**
using g², giving J⁴·d² there.

---

## plugin and plugin2 — no-J² forms

```r
plugin  <- N / (n1 * n0) + g^2 / (2 * N)      # denominator 2N
plugin2 <- N / (n1 * n0) + g^2 / (2 * df)     # denominator 2df = 2(N-2)
```

**Source:** the sampling-distribution-of-g form. `plugin2` (with 2·df) is the
Hedges & Olkin (1985) expression; `plugin` (with 2·N) is the total-N variant
used in most applied meta-analysis software (metafor, CMA, RevMan).

**Notes:**
- No J² on the first term — the estimator is written directly in terms of g.
- `plugin` and `plugin2` differ only in the second-term denominator (2N vs
  2df); `plugin2` is slightly more conservative (larger SE) because df < N.
- Each is the "undeflated" counterpart of a `DeltaMethod*` form: `plugin`
  shares its second term with `DeltaMethod`, `plugin2` with `DeltaMethod2`,
  but neither deflates the first term by J².

---

## DeltaMethod and DeltaMethod2

```r
DeltaMethod  <- J^2 * (N / (n1 * n0) + d^2 / (2 * N))    # ← DEFAULT
DeltaMethod2 <- J^2 * (N / (n1 * n0) + d^2 / (2 * df))   # df = N-2
```

**Source:** Delta-method propagation — `Var(g) ≈ J^2 × Var(d)`.

**Notes:**
- Both apply J² uniformly to the whole `Var(d)` expression.
- `DeltaMethod` uses `2*N` in the second term denominator; `DeltaMethod2`
  uses `2*df = 2*(N-2)`. The latter (`DeltaMethod2`) corresponds to the
  textbook delta-method derivation where `Var(d) = N/(n1·n0) + d²/(2·df)`.
- Since J²·d² = g², the **second term** of `DeltaMethod` equals the second
  term of `plugin` (`g²/(2N)`). But the **first terms differ**: J²·N/(n1·n0)
  vs N/(n1·n0). `DeltaMethod` gives strictly smaller variance because J² < 1
  deflates the first term. The same comparison holds for `DeltaMethod2` vs
  `plugin2` (`g²/(2df)`).

---

## metaIntegrator — metaIntegrator (.getES())

```r
cf    <- 1 - 3 / (4*(n1 + n2) - 9)          # identical to J above
g     <- cf * diff / sp
var_g <- (n1+n2)/(n1*n2) + g^2 / (2*(n1+n2-3.94))
```

**Source:** metaIntegrator R package (`R/metaAnalysisFoundation.R`),
https://github.com/cran/MetaIntegrator

**Notes:**
- Correction factor `cf` is algebraically identical to J:
  `4*(N-2)-1 = 4*N-9`, so `cf = 1 - 3/(4*N-9) = J`. ✓
- No J² on the first term.
- Denominator of second term is `2*(N−3.94)`. Since 3.94 > 0, this denominator
  is smaller than `2*N`, making the second term larger → most conservative SE.
- The constant 3.94 is confirmed in the MetaIntegrator source code:
  `se.g <- sqrt( (n1+n2)/(n1*n2) + 0.5*g^2 / (n1+n2-3.94) )`, whose square is
  the formula above.

---

## effsize — effsize::cohen.d(hedges.correction=TRUE)

```r
var_g <- J^2 * ((n1 + n0) / (n1 * n0) + g^2 / (2 * (n1 + n0)))
```

**Source:** Reverse-engineered from
https://github.com/mtorchiano/effsize/blob/master/R/CohenD.R

**How effsize actually computes it (the quirk):**
```r
dd    <- d * J                                         # dd is now g
S_d   <- sqrt((n1+n2)/(n1*n2) + 0.5*dd^2/(n1+n2))    # uses g^2 (dd = g)
S_d   <- S_d * J                                      # multiplied by J again
var   <- S_d^2
# => var = J^2 * ((n1+n2)/(n1*n2) + g^2/(2*(n1+n2)))
#        = J^2 * N/(n1*n0) + J^2 * g^2/(2*N)
#        = J^2 * N/(n1*n0) + J^4 * d^2/(2*N)
```

J is applied **twice**: once when computing dd (d → g), and once when scaling
S_d. The result differs from DeltaMethod because the second term uses **g²**
(not d²) before applying the outer J², giving J²·g² = J⁴·d² in the second
term. This is one extra J² in the second term relative to DeltaMethod.

**The effsize source itself notes this may be incorrect:**
```r
## Probably the source is incorrect!!
## The Handbook of Research Synthesis and Meta-Analysis
## (Cooper, Hedges, & Valentine, 2009) p 238
#S_d = sqrt(((n1+n2)/(n1*n2) + .5*dd^2/df) * ((n1+n2)/df))
```

---

## Comparison of formulas

Let N = n1+n0, df = N-2. All use pooled SD for d.
Table columns show the **effective** numerator and denominator of the second
term after expanding all factors. Note that J²·d² = g² numerically.

| `var_method`       | First term    | Second term numerator | Second term denominator |
|--------------------|---------------|-----------------------|-------------------------|
| metaIntegrator     | N/(n1·n0)     | g² = J²·d²            | 2·(N−3.94)              |
| plugin2 `g²/(2df)` | N/(n1·n0)     | g² = J²·d²            | 2·df = 2·(N−2)          |
| plugin  `g²/(2N)`  | N/(n1·n0)     | g² = J²·d²            | 2·N                     |
| DeltaMethod2       | J²·N/(n1·n0)  | g² = J²·d²            | 2·df = 2·(N−2)          |
| **DeltaMethod ✓**  | J²·N/(n1·n0)  | g² = J²·d²            | 2·N                     |
| effsize            | J²·N/(n1·n0)  | J²·g² = J⁴·d²         | 2·N                     |

Key observations:

- **Three no-J² variants** (`metaIntegrator`, `plugin2`, `plugin`) share the
  same first term `N/(n1·n0)` and structure `+ g²/(2X)`. They differ only in
  the denominator X: N−3.94, df, or N. The smaller the denominator, the larger
  and more conservative the SE.
- **`DeltaMethod` / `DeltaMethod2`** share the *second* term of `plugin` /
  `plugin2` respectively (since J²·d² = g²), but **not** the overall value:
  their first term is deflated by J² (J²·N/(n1·n0) vs N/(n1·n0)). Hence
  `DeltaMethod` < `plugin` and `DeltaMethod2` < `plugin2` in total variance,
  the gap being (1−J²)·N/(n1·n0).
- **effsize** is the only variant that applies J² to the second term as well,
  producing J⁴·d² there. This makes effsize the least conservative.
- For large N: J → 1, df ≈ N, all formulas converge. For small N (< 20/group),
  the differences are non-trivial, particularly in the first term.

---

## Effect on downstream meta-analysis

The per-dataset SE feeds directly into inverse-variance weights:
`w_i = 1 / var_i`

- **Larger SE** (rough order: metaIntegrator > plugin2 ≳ plugin ≳ DeltaMethod2
  ≳ DeltaMethod > effsize; each `DeltaMethod*` is slightly smaller than its
  no-J² `plugin*` counterpart because of the J² first-term deflation) →
  smaller weight → each dataset counts less in the pooled estimate → larger
  pooled SE.
- **Smaller SE** (effsize) → larger weight → datasets with small N are
  upweighted slightly more.

In practice, the difference between all formulas is small unless:
1. Sample sizes are very small (n < 10 per group)
2. Effect sizes are large (d > 1), making the d² term substantial

For typical transcriptomic meta-analyses (tens to hundreds of samples per
dataset, effect sizes mostly < 1), the formulas produce nearly identical
pooled estimates and p-values. SE differences are in the 2nd or 3rd decimal
place.

---

## Current implementation

[analysis.R](../R/analysis.R) defaults to **`DeltaMethod`** =
`J²·(N/(n1·n0) + d²/(2N))`, the delta-method propagation `Var(g) ≈ J²·Var(d)`
with `Var(d) = N/(n1·n0) + d²/(2N)`. Relative to the no-J² `plugin` form
(`N/(n1·n0) + g²/(2N)`, with which it shares the second term), `DeltaMethod`
deflates the first term by J², giving a slightly smaller variance in small
samples.

All six formulas remain selectable via `var_method`; for typical
transcriptomic data (N >> 10, effect sizes < 1) they produce nearly identical
pooled estimates and p-values.
