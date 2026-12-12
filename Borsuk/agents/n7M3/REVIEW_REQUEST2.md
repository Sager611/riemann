# (M): one assignment clears all three private-label classes

**Claim for review.** At `c=433/625`, **yes**: the same admissible six-dimensional assignment satisfies `E+D_7+D_11+D_67`. The fit command requests `T(112)`; a separate exact check certifies it on the same assignment. All these constraints pass at `t=346399/500000=c−1/500000`. The assignment fails full (M) at `c` on both a Boolean and a mixed triple.

## Certificate and scope

`private7_11_67.json` stores integer rays in the sum-zero hyperplane. The unchanged loader normalizes them, enforces Boolean antipodes, forms each radial ray from strictly positive weights on its face axes, and uses the reviewed outward sign (negative of the mandatory ray). The exact positive axis dependence justifies the duplicate six-face witnesses; the singleton radial witnesses duplicate the axes. The fit moved all axes, Boolean centres and radial weights; no relabelling restriction or fixed shape enters the certificate.

Use precisely [RR1's definitions](REVIEW_REQUEST.md): `E` is all pairs, the 451 inherited cuts, all minimal cuts of size ≥5, and the four-cuts with ≥5 private labels. Each `D_P` has 2,036 distinct typed triples with private set exactly `P` (one distinct private label per row, residual incidence in `{011,101,110,111}`). The three classes are disjoint. Their only overlaps with `E` are their three inherited radial coface cuts, one per class with core the complement of `P`. The inherited Boolean triples have five private labels. Thus there are **6,105 genuinely new cuts**, or **6,106 with `T(112)`**.

The reviewed full traversal verifies all pairs and the 451 explicitly, then follows every potentially overlapping minimal union. Each prefix of such a union preserves private labels and has a suffix that could complete coverage; no compatible prefix is discarded by the pair test. A hull prune requires a nonnegative combination whose squared norm is bounded by `t²` via the integer upper Gram matrix. Open caps require strict hits, so equality excludes overlap. Nonfinite or invalid proposals cannot certify a prune, and an exhausted budget rejects. `check_rr2.py` requires no unverified cut in `E+D_7+D_11+D_67`; it does not shrink traversal to that scope. At `t`: 74,807 prefixes, 41,068 certified hull prunes, 2,069 unverified triples and 1,041 unverified non-fold fours, all outside that scope. These numbers count unverified cuts, not demonstrated failures. Increasing the cosine to `c` only weakens pair and cap constraints.

**Separate exact controls at `t`.** For each displayed cut use the weights in displayed order. For raw outward ray `r_i`, set `L_i=2⁻³² floor(2³²‖r_i‖)` by integer square root. The verifier computes the rational convex combination of `r_i/L_i` with these weights divided by their sum. Its norm is ≤`t` in each case. A common strict hit on the unit rays would have dot >`t>0` with each outward-scaled ray and hence with the combination, impossible. This is independent of the proposal weights used by the full traversal.

| Cut | Integer weights |
|---|---|
| `T(112)=(z79,z47,z31)` | `287381,1945380,1961543` |
| Old target failure `(z124,z14,z61)` | `1464625,1456038,1273640` |
| Old strict-threshold failure `(z116,z62,w29)` | `1669675,1003021,1521608` |

## Full target replay and remaining implication

The same table was traversed on full scope at `c`: 74,800 prefixes, 3,108 unverified minimal cuts. The standard fail-closed full verifier rejects on `z124,z110,z109`, now `T(19)`, not the old pinned triple. The complete traversal also finds a strict mixed hit on `w7,w14,z118`, with five private labels, so it lies outside every `D_P` with `|P|=3`. [Minimal failures](MINIMAL_FAILURES.md) gives the two probes and private bits. Both hits are verified by positive signed dots and `625²(Q·r)²>433²‖Q‖²‖r‖²`; neither follows from a failed hull proposal alone.

Next discriminating gate if reopened: retain the three certified classes and test `D_19` **and** the displayed mixed triple jointly with all geometry free. The current table's rejection proves no obstruction for other assignments. Full (M), the strict same-colour bound on the geometric star, compact transfer, and dimension seven remain open; even a full algebraic pass would not prove those geometric conclusions.

## Replay

From the repository root (NumPy supplies hull proposals, not acceptance comparisons):

```sh
p=Borsuk/agents/n7M3
clang++ -std=c++17 -O3 -shared -fPIC Borsuk/agents/n7M/scan.cpp -o "$p/scan.dylib"
python -B -O "$p/check_rr2.py" "$p/private7_11_67.json"
python -B -O "$p/check_rr2.py" "$p/private7_11_67.json" --opposite  # reject signed probe
python -B -O "$p/audit.py" "$p/private7_11_67.json" --c 433/625 --private 7 --private 11 --private 67 --private 19 --triangle 112  # reject augmented scope
python -B -O "$p/replay.py" "$p/private7_11_67.json"  # reject full scope at c
python -B -O "$p/replay.py" Borsuk/agents/n7M2/full_70775.json --c 2831/4000  # distinct full positive control, only at this threshold
```

SHA-256: `21333b958f1344c4f075d456f311ea5aca9e9fab5ca1525471631f2ecf966c5f`. The numerical fit is only a proposal: start at `private7_11.json`; run `fit_cuts.py --mode root --triangle 112 --private 7 --private 11 --private 67 --trust --trust-radius .003 --rounds 52 --input INPUT --out OUTPUT`. The smaller-radius pilot missed; the larger radius reached a proposal at batch 35. Nothing about optimizer convergence is used by the certificate. [Literature](LITERATURE.md).
