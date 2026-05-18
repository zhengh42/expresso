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

## DeltaMethod — Initial implementation in expresso

```r
var_g <- J^2 * ((n1 + n0) / (n1 * n0) + d^2 / (2 * df))
```

**Source:** Delta-method propagation of the correction factor through Var(d).
`Var(g) = J^2 * Var(d)` where `Var(d) = (n1+n0)/(n1*n0) + d^2/(2*df)`.

**Notes:**
- Uses `df = n1+n0-2` in the denominator of the second term.
- Applies J^2 uniformly to both terms.
- A reasonable approximation found in several textbooks.
- Limitation: introduces a redundant approximation layer (delta method applied
  on top of an already-approximate Var(d)).

---

## HedgesOlkin — Hedges & Olkin (1985) direct formula

```r
var_g <- (n1 + n0) / (n1 * n0) + g^2 / (2 * df)
```

**Source:** Hedges, L.V. & Olkin, I. (1985). *Statistical Methods for
Meta-Analysis.* Orlando: Academic Press.

**Notes:**
- No J^2 on the first term (unlike DeltaMethod).
- Uses g^2 (not d^2) in the second term. Since g = d*J, this is equivalent
  to J^2*d^2 in the numerator — same effective second term numerator as DeltaMethod.
- Net difference from DeltaMethod: the first term is **larger** (no J^2
  deflation). HedgesOlkin is therefore more conservative (larger SE) than DeltaMethod.
- Still uses `df` in the denominator.
- Most theoretically principled: derived from the approximate sampling
  distribution of g itself, not from transforming Var(d).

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
- First term has no J² factor — consistent with HedgesOlkin and Borenstein.
- Denominator of second term is `2*(N−3.94)`. Since 3.94 > 2, this is
  **smaller** than HedgesOlkin's `2*(N−2)`, making the second term **larger**
  here (smaller denominator → larger fraction → more conservative SE).
- The constant 3.94 is an empirical approximation to the non-central t
  distribution (likely from Hunter & Schmidt or a similar reference).
- More conservative than both HedgesOlkin and Borenstein in the second term.

---

## Borenstein — Borenstein et al. (2009) simplified formula — CURRENT

```r
var_g <- (n1 + n0) / (n1 * n0) + g^2 / (2 * (n1 + n0))
```

**Source:** Borenstein, M., Hedges, L.V., Higgins, J.P.T., & Rothstein, H.R.
(2009). *Introduction to Meta-Analysis.* Wiley.

**Notes:**
- Denominator of second term is `n1+n0` (total N), NOT `df = n1+n0-2`.
- Since N > df, the second term is slightly **smaller** here than in
  HedgesOlkin and metaIntegrator.
- Most widely used in applied meta-analysis software (CMA, RevMan, metafor).
- Preferred over DeltaMethod: models g's sampling distribution directly rather
  than applying the delta method to Var(d).
- Chosen as the current implementation for its statistical rationale and
  widespread adoption.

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
#        = J^2 * (N/(n1*n0) + J^2*d^2/(2*N))
```

J is applied **twice**: once when computing dd (d → g), and once when
scaling S_d. This means the second term effectively carries J^4 * d^2
instead of the J^2 * d^2 you would get from a clean derivation.

**The effsize source itself notes this may be incorrect:**
```r
## Probably the source is incorrect!!
## The Handbook of Research Synthesis and Meta-Analysis
## (Cooper, Hedges, & Valentine, 2009) p 238
#S_d = sqrt(((n1+n2)/(n1*n2) + .5*dd^2/df) * ((n1+n2)/df))
```
The commented-out line (which they flag as possibly incorrect) is the H&O
formula. Their actual implementation deviates from the standard.

---

## Comparison of formulas

Let N = n1+n0, df = N-2. All use pooled SD for d.
Table columns show the **effective** numerator and denominator of the second
term after expanding all factors (including any outer J²).

| Version         | First term    | Second term numerator | Second term denominator |
|-----------------|---------------|-----------------------|-------------------------|
| metaIntegrator  | N/(n1·n0)     | g² = J²·d²            | 2·(N−3.94)              |
| HedgesOlkin     | N/(n1·n0)     | g² = J²·d²            | 2·df = 2·(N−2)          |
| DeltaMethod     | J²·N/(n1·n0)  | J²·d²                 | 2·df = 2·(N−2)          |
| Borenstein ✓    | N/(n1·n0)     | g² = J²·d²            | 2·N                     |
| effsize         | J²·N/(n1·n0)  | J²·g² = J⁴·d²         | 2·N                     |

Rows are ordered by second term denominator (ascending = most conservative SE
in the second term). Key observations:

- **metaIntegrator** is the most conservative: denominator N−3.94 < N−2 < N.
- **HedgesOlkin and DeltaMethod** share the same denominator (2·df). They
  differ only in the first term: DeltaMethod deflates it by J², HedgesOlkin
  does not → HedgesOlkin has a larger first term and therefore larger overall SE.
- **DeltaMethod and effsize** share the same first term (J²·N/(n1·n0)). Their
  second terms differ: DeltaMethod carries J²·d²/(2·df); effsize carries
  J⁴·d²/(2·N). effsize is smaller in two compounding ways: J⁴ < J² in the
  numerator, and N > df in the denominator.
- **Borenstein and effsize** share the same denominator (2·N) but effsize adds
  J² to both terms, making effsize's first term smaller and second term even
  smaller than Borenstein's.
- For large N: J → 1, df ≈ N, all formulas converge. For small N (< 20/group),
  the differences are non-trivial.

---

## Effect on downstream meta-analysis

The per-dataset SE feeds directly into inverse-variance weights:
`w_i = 1 / var_i`

- **Larger SE** (metaIntegrator > HedgesOlkin > DeltaMethod ≈ Borenstein > effsize
  in rough order) → smaller weight → each dataset counts less in the pooled
  estimate → larger pooled SE.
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

[analysis.R](../R/analysis.R) uses **Borenstein** (Borenstein et al. 2009),
the most widely adopted formula in applied meta-analysis. It is preferred
over DeltaMethod because it models the sampling distribution of g directly
rather than applying the delta method to an already-approximate Var(d), and
over effsize because effsize carries a double application of J with no
theoretical justification.

Note: prior to this change, effsize-matched was used to maintain compatibility
with the legacy `metaStats()` workflow. Borenstein and effsize produce nearly
identical results for typical transcriptomic data (N >> 10, effect sizes < 1).
