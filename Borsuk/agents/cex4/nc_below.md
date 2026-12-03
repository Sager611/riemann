# CERTIFIED (reviewed): an exact blocker of NC(β) BELOW the crux point: r = 11296321/33895684 ≈ 0.3332672 (cex4, 2026-12-03 01:26 UTC)

Decision (review 0012, 'stability across the row'): the failure of the contact-anchored normal cover NC(β) is NOT confined to r = 1/3.
CAP60's pigeonhole needs a diametral pole triangle (impossible for r < 1/3), but a perturbed C15* with six 'pole partners' blocks every
β exactly at r = R², R = 3361/5822, and numerically down to r ≈ 0.331 (c15_stab.py: depth 1.71° / 1.44° / 1.06° / 0.57° / 0.04° / −0.92°
at r = 0.3332 / 0.333 / 0.3325 / 0.332 / 0.331 / 0.330, optimised over a 3-fold symmetric 4-parameter family).

## Configuration X (21 points, coordinates in Q(√3); nc_exact_below.py, data out/ncb33327.json / _X.npy)
R = 3361/5822, a = 3360/6722, b = 5822/6722 (a² + b² = 1, 2Rb = 1). Contacts p_k = R p̂_k (p̂_k at 90°, 210°, 330° in W); poles
y_i = R b̂_i (b̂_i at 0°, 120°, 240° in Π); crowns c_ik = y_i − u_ik, u_ik = −a p̂_k + b b̂_i (|u_ik| = 1, |c_ik| = R); pole partners
z_i± = y_i − w_i±, w_i± = Rot_Π(120° i) w_±, w_± rational unit vectors (inverse stereographic images) in the lens of y_0 (⟨w, b̂_0⟩ ≥ b):
{  "R": "3361/5822",  "a": "1680/3361",  "b": "2911/3361",  "wp": [   "12000/3975661",   "0",   "3450000/3975661",   "1975661/3975661"  ],  "wm": [   "124000/5455397",   "0",   "4824000/5455397",   "-2544603/5455397"  ],  "names": [   "p0",   "p1",   "p2",   "y0",   "y1",   "y2",   "c00",   "c01",   "c02",   "c10",   "c11",   "c12",   "c20",   "c21",   "c22",   "z0+",   "z1+",   "z2+",   "z0-",   "z1-",   "z2-"  ],  "units": [   [    "y0",    "c00"   ],   [    "y0",    "c01"   ],   [    "y0",    "c02"   ],   [    "y0",    "z0+"   ],   [    "y0",    "z0-"   ],   [    "y1",    "c10"   ],   [    
EXACT (v2, Q3 class: coordinates A + B√3 with Fractions, signs decided exactly — reviewer fix): all |x|² ≤ r (contacts, poles, crowns on the sphere), all pairwise distances ≤ 1, Σ p_k = 0; exact unit pairs: the 9
pole–crown and 6 pole–partner pairs.

## Claim
Every crux body K at this r containing X (exists: a constant-width completion of X ∪ B̄(0, 1 − R) lies in B̄(0, R)) fits NC(β) for NO β:
for every β some pole y_i has, for every k, a vertex of W_i = {b̂_i, u_i0, u_i1, u_i2, w_i+, w_i−} ⊂ N(y_i) outside O_k(β).

## Certificate (cert_nc_below.py; mpmath interval arithmetic, outward rounding)
Grid β_j = 2° j (180 points). At β_j: for some pole i and every k a vertex u with d(u, T_k(β_j)) ≥ ε* + 1° (polar-cone witness y:
|P_T u| ≤ |u − y| ≤ cos(ε* + 1°), ⟨y, V_m⟩ > 0 verified in intervals) and, for k ≤ 3, ⟨u, p̂_k⟩ ≤ cos(65.9° + 1°). Since
frame(β + Δ) = (Π-rotation by Δ)·frame(β), d(u, T_k(·)) is 1-Lipschitz in β, so every β within 1° of a grid point is blocked.
Result: all 180 grid points certified. Float depth (nc_scan.py, 0.25° grid): min_β max_i depth = 0.94°.

## Review
Fresh reviewer (2026-12-03 01:39 UTC): two gaps, both fixed: (1) admissibility signs were decided by sympy.N(·, 60) — now exact sign decisions in Q(√3)
(nc_exact_below.py v2); (2) interval inputs passed through sympy.nsimplify — now each JSON rational is parsed as a Fraction and converted
as numerator/denominator intervals (cert_nc_below.py v2). Rerun: grid step 2.000 deg, 180 points; certified-blocked 180; failures 0 [] | CERTIFIED: every β blocked (Lipschitz step h/2 built into the thresholds). No other gap (same pole for all
five cells, polar signs, Lipschitz step incl. the grid seam, inner-ball completion argument).
Confirmatory reviewer on the two fixes (2026-12-03 01:58 UTC): NO GAPS.

## Second exact blocker, lower (2026-12-03 02:23 UTC): r = 11475457321320721/34504131685282884 ≈ 0.3325821 (CERTIFIED, same reviewed checker)
Same construction with t = 2669/10000 (b = (1 − t²)/(1 + t²), a = 2t/(1 + t²), R = 1/(2b)) and partner parameters (29.167°, 1.465°,
27.282°, 174.689°) (c15_stab.py optimum at 0.3325): exact admissibility True, 15 exact unit pairs; cert_nc_below.py with h = 0.25°:
1,440/1,440 grid points certified (float depth 0.318°). Files: out/ncb_03326.json, out/ncb_03326_X.npy.
Row picture: symmetric family on a fine grid (0.5°): depth 0.952 / 0.885 / 0.313 / −0.0005 / −0.178 / −0.663° at r = 0.3332 / 0.333 /
0.3325 / 0.332 / 0.3315 / 0.331 (r₀ ≈ 0.332; 2°-grid values were optimistic by 0.6–0.8°); asymmetric families (c15_stab2.py, 27–36
parameters) gain ≤ 0.06° at 0.320–0.330.

Hardening (2026-12-03 02:34 UTC): generator and checker use explicit checks (no asserts: dimension, unit length, lens membership, admissibility,
step range); both certificates re-run under python -O: identical exact JSON, 180/180 (r ≈ 0.3332672, 2°) and 1,440/1,440
(r ≈ 0.3325821, 0.25°) grid points certified.
