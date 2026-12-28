# ℝ⁵ balanced diameters · numerical verdict

**No row earns a middle-slab attempt by the requested gate.** At three contacts and r=.30 one balanced diameter needs only five parameters. But the observed six-colour diameter rises from .951 to .966 to .981 as the mesh grows; .981 is **not** a continuum bound. The two nontrivial control gaps at the last resolution were .011 and .016. Even adding the smaller gives .992, above the .990 gate. This is a search verdict, not impossibility: the solver floor for this row is only .850.

**Positive result for review:** in addition to the n-dimensional common-completion lemma, two orthogonal balanced diameters in a 3-space can be selected so the first midpoint is perpendicular to both. This saves one parameter. See [proof](PROOF.md). Five contacts leave only a line; the explicit example there precludes any guaranteed balanced transverse diameter.

## Calibration

All T values are diameters, **not squared**. The calibrated estimate targets the worst, over the given parameters, of the least possible six-part diameter. The point estimate and stress range use [this protocol](METHOD.md): local search at 1,536, 4,608 and 13,824 sites; a second 13,824-site draw of each winning parameter choice; a central N^(−1/3) tail and N^(−1/4) to N^(−1/2) stress tails; and comparison with measured control gaps. The full-ball bound U=√((2+√2)r) caps any fit. A capped fit does **not** show the ball rule is sharp on the lens.

| Control | 1536 | 4608 | 13824 | True | Raw extrapolation |
|---|---:|---:|---:|---:|---:|
| Unit circle optimum | .993 | .999 | 1.000 | 1 | 1.002 |
| Ordinary sphere of radius .6 optimum | .939 | .957 | .969 | .97980 | .996 |
| ℝ⁵ ball r=.30, fixed rule | .974 | .985 | .996 | 1.01206 | 1.021 |

The raw model overshoots those controls by up to .0164. To avoid false precision, the table below also lowers the stress floor by .017. The upper end is the unmodified conservative gate statistic. The band is a **sensitivity range, not a confidence interval**. The solver floor and analytic U are much wider; e.g. .850–1.01206 at the best one-chord trial. Any row could admit a better algorithm. An unsuccessful optimization is not an obstruction to a partition.

### Reading the table

- M is the number of contacts; r the squared circumradius; k the number of chords; p counts free real parameters **after rotations**, at that r. k=0 is the contacts-only baseline. 2* uses the stronger selection just proved; all other rows allow arbitrary compatible balanced data of that size.
- SAT is the largest tested threshold proved impossible on a 1,152-site subgraph of the selected mesh. The label search L/R is the largest first-draw finite success on the two finalists / its independent repeat. Both are upper estimates for **sample** optima only.
- Fit is the raw per-row plug-in estimate capped by U. Values are rounded to .001. Gate failures: Mgn = calibrated worst margin less than .01, Dim = more than seven parameters. No row above the threshold is declared mathematically impossible.

| M | r | k | p | SAT | L/R | Fit | Stress | U ≈ | Gate failure |
|---|---|---|---|---|---|---|---|---|---|
| 3 | 0.30 | 0 | 2 | 0.860 | 0.984/0.984 | 1.011 | 0.978–1.012 | 1.01206 | Mgn |
| 3 | 0.30 | 1 | 5 | 0.850 | 0.981/0.981 | 1.012 | 0.975–1.012 | 1.01206 | Mgn |
| 3 | 0.30 | 2 | 10 | 0.860 | 0.981/0.981 | 1.008 | 0.975–1.012 | 1.01206 | Mgn, Dim |
| 3 | 0.30 | 2* | 9 | 0.860 | 0.981/0.981 | 1.012 | 0.975–1.012 | 1.01206 | Mgn, Dim |
| 3 | 0.31 | 0 | 2 | 0.870 | 0.996/0.999 | 1.023 | 0.990–1.029 | 1.02879 | Mgn |
| 3 | 0.31 | 1 | 5 | 0.860 | 0.996/0.996 | 1.029 | 0.990–1.029 | 1.02879 | Mgn |
| 3 | 0.31 | 2 | 10 | 0.880 | 0.996/0.996 | 1.029 | 0.990–1.029 | 1.02879 | Mgn, Dim |
| 3 | 0.31 | 2* | 9 | 0.880 | 0.996/0.993 | 1.029 | 0.987–1.029 | 1.02879 | Mgn, Dim |
| 3 | 0.32 | 0 | 2 | 0.890 | 1.014/1.014 | 1.045 | 1.008–1.045 | 1.04525 | Mgn |
| 3 | 0.32 | 1 | 5 | 0.890 | 1.011/1.011 | 1.038 | 1.005–1.045 | 1.04525 | Mgn |
| 3 | 0.32 | 2 | 10 | 0.890 | 1.011/1.011 | 1.045 | 1.005–1.045 | 1.04525 | Mgn, Dim |
| 3 | 0.32 | 2* | 9 | 0.890 | 1.011/1.011 | 1.045 | 1.005–1.045 | 1.04525 | Mgn, Dim |
| 3 | 1/3 | 0 | 0 | 0.900 | 1.026/1.026 | 1.053 | 1.020–1.064 | 1.06680 | Mgn |
| 3 | 1/3 | 1 | 3 | 0.900 | 1.029/1.032 | 1.056 | 1.023–1.067 | 1.06680 | Mgn |
| 3 | 1/3 | 2 | 8 | 0.910 | 1.026/1.026 | 1.060 | 1.020–1.067 | 1.06680 | Mgn, Dim |
| 3 | 1/3 | 2* | 7 | 0.910 | 1.026/1.029 | 1.060 | 1.020–1.067 | 1.06680 | Mgn |
| 4 | 0.34 | 0 | 5 | 0.910 | 1.035/1.032 | 1.076 | 1.026–1.077 | 1.07742 | Mgn |
| 4 | 0.34 | 1 | 9 | 0.920 | 1.029/1.032 | 1.063 | 1.023–1.077 | 1.07742 | Mgn, Dim |
| 4 | 0.36 | 0 | 5 | 0.940 | 1.056/1.050 | 1.090 | 1.044–1.103 | 1.10866 | Mgn |
| 4 | 0.36 | 1 | 9 | 0.940 | 1.044/1.047 | 1.091 | 1.038–1.109 | 1.10866 | Mgn, Dim |
| 5 | 0.38 | 0 | 9 | 0.950 | 0.999/0.990 | 1.040 | 0.984–1.056 | 1.13904 | Mgn, Dim |

## What changes with chords?

- Triangle, r=.30: the two-chord fit 1.008 is the lowest plug-in value, but its ten parameters exceed the limit. The one-chord fit is effectively tied with the uncut fit. A centred chord was among the worst observed parameters at .30, .31 and .32. Its large finite threshold falls by at most .003 relative to contacts alone at those radii. Moving the chord is not the only issue.
- Triangle, r=1/3: the stronger selection gives exactly seven parameters at that point, but nine immediately below it. The selection alone cannot make a generic .005 slab fit the count. At this endpoint the two-chord finite threshold is unchanged from the baseline.
- Four contacts: the largest observed finite improvement is .012 at .36, but the resulting local threshold remains above 1 and nine continuous parameters remain. Five contacts: no guaranteed balanced transverse diameter; nine support parameters already exceed the limit.
- True worst-case optima satisfy T₂*≤T₂≤T₁≤T₀ by inclusion. Small reversals between independently optimized fits are estimation error (up to .007), **not** evidence that adding a chord can worsen the true answer. Replacing each fit by the minimum over the less constrained rows still leaves every fit above .99. For three contacts without chords the entire transverse sphere of radius √r is present, so the exact Heppes lower bound √(8r/3) improves the SAT floors to .8944, .9092, .9238, .9428 respectively (rounded). The solver-to-U intervals nevertheless all straddle .99.

[Method and replay](METHOD.md) · [selected parameters](finalists.dat) · [restricted parameters](extra/finalists.dat) · [numerical records](observations.tsv). The .005 slab question remains open. A stronger six-colouring search on the low triangular rows could reverse this screening decision.
