# Minimal failures and exact controls

**Coarse 75° angular shortcut fails; adaptive selector passes.** If two wide two-bearing owners choose one reserve pole each, the coarse far-angle floor 75° alone allows a third centred completion whenever the chosen poles have minor angle in `[0°,30°]` (share a reserve) or `[90°,150°]` (separate reserves). The latter interval allows two sector centres 120° apart, each within 15° of its own pole. These are sufficient angular tests, not necessary for actual lists.

The `(2,2,4)` fixture in `shape_check.py` misses both intervals for **every** first pole choice. In the transverse 120° basis write `e=(1,0)`, `U` for the positive 120° turn and `V` for the positive `2 arctan(√3/40)` turn. The ordered bearings are `(e,VUe)`, `(-U²e,-Ve)`, and their four negatives in order. The signed dot-product checks use exact `±√3/2` comparisons. The two first pairs are wide and non-equilateral. No claim of deletion-minimal adaptive failure.

**Both smallest upper-band shapes are geometrically admissible.** The companion `(4,4,0)` has first bearings `(e,-U²e,-e,U²e)`, then their four negatives. Both have raw unit contacts `(c,-s),(c,s),(-1,0)`, with `(c,s)=((1-p²)/(1+p²),2p/(1+p²))`, `p=2811/5000`. Each patch point has W-coordinate `own contact/25`, transverse vector `1741/2000` times its displayed bearing. Normalize all coordinates by `√(2+2c)`, giving squared radius `32901721/100000000`. The contacts surround 0 strictly, all patch owners and the patch/ball tests are strict, and all actual exterior lists are full. The only far edges are `i–(i+4)` for `i=0,1,2,3`; no irrelevant patch vertex. Both controls are already compact.

All first-pair mask/order tests, with the third owner 0, 1, 2 respectively:

| Shape | Passing / compatible orders | Exact repair in point order |
|---|---|---|
| (4,4,0) | 72/72, 72/72, 60/60 | `(0,0,3,4,3,3,4,1)` |
| (2,2,4) | 88/88, 88/88, 36/36 | `(0,4,1,4,2,3,2,3)` |

**Cut checks.** The prior [unconditional 96° shortcut failure](../x3sel6/MINIMAL_FAILURES.md) is a genuine geometry control, not a failure of the new coupled premise. Retuning its symmetric four-point family towards equal gaps did not find a coupled counterexample (numerical only). The old relaxation has an exact scalar countermodel: `r=.329`, `g=J`, both outer `(a,b)=(.39,.325)`, and loss `.089<F(r,J)`. Using radius `R` for the inner loss but depth `1/4` for its W-length leaves `e=g−2ψ_outer` in the signed interval and satisfies the long cap. `coupled_check.py` checks those inequalities; these are not point coordinates. The proof couples both uses of the inner depth instead of extrapolating from the numerical pilot. The exact checker rejects a raised lower projection intercept in the dyadic control.
