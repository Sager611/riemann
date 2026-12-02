# crux notes — n = 4, band r ∈ [0.3, 0.384]

Labels: proved / certified / numerical. All values below are numerical unless marked.
Adversary = `crux_adv.py` (multistart SLSQP over contacts, weights, frame witnesses and the pair x, y; all listed
points in B(0, √r), all pairwise distances except |x − y| ≤ 1; parts convex, so max |x − y| ≥ 1 ⇒ diameter-1 set
with a unit pair in one part, i.e. the rule fails).

## Setting and conventions
- K constant width 1 (completion, Lemma W1), circumball B(0, R), r = R², contacts on ∂B.
- Type 4 (`t4`): minimal contact set p_1..p_4 spanning H = e4^⊥. Frame: t = h_K(e4) ∈ [1 − R, 1/2] (sign of e4 chosen so
  that the top is the short side). Witnesses a+ = x(e4) = (α, t), a− = x(−e4) = a+ − e4 (constant width). K lies in the
  slab t − 1 ≤ x4 ≤ t and in B(a±, 1).

## Rule classes tested (type 4)
| rule | r | part | adversary max | worst structure |
|---|---|---|---|---|
| cap:-0.36 | 0.35 | 1 | 1.1135 | edges 0.707,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-y p3-p4 p4-x a+-a- a+-y a--x |
| cap:-0.20 | 0.36 | 1 | 1.0080 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p4 p2-x p3-p4 p3-y p4-y a+-a- a+-y a--x |
| cap:-0.20 | 0.36 | 5 | 1.0695 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.4018; unit pairs p1-p2 p1-p3 p1-p4 p1-y p2-p3 p2-y p3-p4 p3-x p4-x a+-a- |
| cap:-0.24 | 0.36 | 1 | 1.0288 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p4 p2-x p3-p4 p3-y p4-y a+-a- a+-y a--x |
| cap:-0.24 | 0.36 | 5 | 1.0466 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.4832; unit pairs p1-p2 p1-p3 p1-p4 p1-x p2-p3 p2-p4 p2-y p3-x p4-y a+-a- |
| cap:-0.28 | 0.36 | 5 | 1.0185 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.4872; unit pairs p1-p2 p1-p4 p1-y p2-p3 p2-p4 p2-x p3-p4 p3-x p4-y a+-a- |
| cap:-0.32 | 0.36 | 5 | 0.9845 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.4218; unit pairs p1-p2 p1-p3 p1-p4 p1-y p2-p3 p2-y p3-p4 p3-x p4-x a+-a- |
| reg:-0.24 | 0.36 | 1 | 1.0139 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p4 p2-y p3-p4 p3-x p4-y a+-a- a+-y a--x |
| tilt:-0.28 | 0.36 | 1 | 1.0878 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p4 p2-x p3-p4 p4-y a+-a- a+-y a--x |
| vor5:0 | 0.36 | 1 | 1.0640 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p4 p2-y p3-p4 p3-x p4-x a+-a- a+-x a--y |
| vor5:0 | 0.36 | 5 | 1.0244 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p1-y p2-p3 p2-p4 p2-x p3-y p4-x a+-a- a+-y |
| vor5:0.1 | 0.36 | 1 | 1.0448 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.4802; unit pairs p1-p2 p1-p3 p1-p4 p2-p4 p2-x p3-p4 p3-y p4-y a+-a- a+-y a--x |
| vor5:0.1 | 0.36 | 5 | 1.0671 | edges 0.853,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p1-x p2-p3 p2-p4 p2-y p3-x p4-y a+-a- a+-y |
| cap:-0.15 | 0.375 | 1 | 0.9394 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-y p3-p4 p3-x p4-y a+-p3 a+-a- a--p3 a--x |
| cap:-0.15 | 0.375 | 5 | 0.9988 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.4662; unit pairs p1-p2 p1-p3 p1-p4 p1-y p2-p3 p2-p4 p2-y p3-p4 p3-x p4-x a+-a- |
| cap:-0.20 | 0.375 | 1 | 0.9679 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-y p3-p4 p3-x p4-x a+-p2 a+-a- a--p2 a--y |
| cap:-0.20 | 0.375 | 5 | 0.9781 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.4496; unit pairs p1-p2 p1-p3 p1-p4 p1-y p2-p3 p2-p4 p2-y p3-p4 p3-x p4-x a+-a- |
| cap:-0.22 | 0.375 | 5 | 0.9681 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.4059; unit pairs p1-p2 p1-p3 p1-p4 p1-x p2-p3 p2-p4 p2-y p3-p4 p3-y p4-x a+-a- |
| cap:-0.24 | 0.375 | 1 | 0.9905 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-x p3-p4 p3-y p4-x a+-p3 a+-a- a--p3 a--y |
| cap:-0.24 | 0.375 | 5 | 0.9571 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.4757; unit pairs p1-p2 p1-p3 p1-p4 p1-y p2-p3 p2-p4 p2-x p3-p4 p3-y p4-x a+-a- |
| cap:-0.26 | 0.375 | 1 | 1.0018 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-x p3-p4 p3-y p4-x a+-a- a+-x a--y |
| cap:-0.26 | 0.375 | 5 | 0.9450 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.485; unit pairs p1-p2 p1-p3 p1-p4 p1-y p2-p3 p2-p4 p2-x p3-p4 p3-y p4-x a+-a- |
| cap:-0.28 | 0.375 | 1 | 0.9981 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-x p3-p4 p3-y p4-x a+-a- a--x |
| cap:-0.28 | 0.375 | 1 | 1.0130 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-x p3-p4 p3-y p4-x a+-a- a+-x a--y |
| cap:-0.28 | 0.375 | 5 | 0.9319 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.4563; unit pairs p1-p2 p1-p3 p1-p4 p1-x p2-p3 p2-p4 p2-y p3-p4 p3-x p4-y a+-a- |
| cap:-0.30 | 0.375 | 1 | 0.9618 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p3-p4 a+-a- a--x |
| cap:-0.30 | 0.375 | 1 | 1.0239 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-x p3-p4 p3-y p4-x a+-a- a+-x a--y |
| cap:-0.32 | 0.375 | 1 | 1.0347 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-x p3-p4 p3-y p4-y a+-a- a+-y a--x |
| cap:-0.34 | 0.375 | 1 | 1.0450 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-x p3-p4 p3-x p4-y a+-a- a+-x a--y |
| cap:-0.40 | 0.375 | 1 | 1.0724 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-y p3-p4 p3-y p4-x a+-a- a+-y a--x |
| cap:-0.40 | 0.375 | 5 | 0.8246 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.3899; unit pairs p1-p2 p1-p3 p1-p4 p1-y p2-p3 p2-p4 p2-x p3-p4 p3-x p4-y a+-a- |
| fan:0.2527:-0.1 | 0.375 | 1 | 1.0470 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-x p3-p4 p3-y p4-x a+-a- a+-x a--y |
| fan:0.2527:-0.1 | 0.375 | 5 | 0.9144 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.4941; unit pairs p1-p2 p1-p3 p1-p4 p1-x p2-p3 p2-p4 p2-y p3-p4 p3-x p4-y a+-a- |
| fan:0.2527:0 | 0.375 | 1 | 1.0118 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-x p3-p4 p3-y p4-x a+-a- a+-x a--y |
| fan:0.2527:0 | 0.375 | 5 | 0.9698 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.4421; unit pairs p1-p2 p1-p3 p1-p4 p1-x p2-p3 p2-p4 p2-y p3-p4 p3-y p4-x a+-a- |
| pow:0.6124:0 | 0.375 | 1 | 1.0457 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-y p3-p4 p3-x p4-y a+-a- a+-y a--x |
| pow:0.6124:0 | 0.375 | 5 | 0.9381 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.4921; unit pairs p1-p2 p1-p3 p1-p4 p1-x p2-p3 p2-p4 p2-y p3-p4 p3-y p4-x a+-a- |
| reg:-0.24 | 0.375 | 1 | 0.9905 | edges 1.000,1.000,1.000,1.000,1.000,1.000; t = 0.5; unit pairs p1-p2 p1-p3 p1-p4 p2-p3 p2-p4 p2-y p3-p4 p3-x p4-x a+-p2 a+-a- a--p2 a--y |


## Type 4, cap rule on AWS (a1: 60 starts, seeds 101–145) — max(part 1, part 5) per cap level C
| r | C = −0.18 | −0.20 | −0.22 | −0.24 | −0.26 | best |
|---|---|---|---|---|---|---|
| 0.375 (local) | – | 0.978 (0.968/0.978) | – | 0.991 | 1.002 | ≈ 0.978 |
| 0.372 | 0.997 (0.963/0.997) | 0.988 (0.974/0.988) | 0.985 (0.985/0.978) | 0.997 | 1.008 | ≈ 0.982 |
| 0.370 | 1.007 | 0.998 | 0.990 (0.990/0.988) | 1.001 | 1.012 | ≈ 0.988 (reg sectors 0.988) |
| 0.365 | 1.044 | 1.035 | 1.025 | 1.014 | 1.024 | ≈ 1.012 (fails) |
(part 1 / part 5 in brackets; part 5 = cap is the binding side for r ≤ 0.37.)
- Worst part 1: a+ displaced horizontally (|α| ≈ 0.2–0.35, t = 1/2) and y on the far side of the same cylinder at the cap level,
  |y − a+| ≈ 1 (y is a diametral partner of a+). Worst part 5: two points at the cap level on the circumsphere, each at distance 1
  from two contacts of opposite edges (cap cross-section B(0, √(r − C²)) ∩ ⋂ B(q_i, √(1 − C²)) too wide for irregular tetrahedra).
- Worst tetrahedra: 5 unit edges + 1 short edge e (e = 0.853 at r = 0.36, 0.909 at 0.365, 0.957 at 0.37). As r → 1/3 this family
  degenerates to the unit equilateral triangle on a great circle (e → 0): the type-3 crux.
- K-dependent cap level (kcap: C(K) = level where K ∩ {x4 ≤ C} first contains a diametral pair; witness pair u, v realised):
  0.975 (r = 0.37), 1.015 (0.365), 1.040 (0.36), 1.083 (0.35), 1.139 (0.34). No gain below 0.37: the adversary puts a horizontal
  diametral pair (two contacts at level −√(r − 1/4)) as low as possible, which makes the cylinders tall.

## Type 5 below 0.38 (crux_adv5.py, AWS a2/a3, 40 starts)
- P7 power cells (weights −1.5 λ_i) with min weight ≥ λ0: r = 0.378: 1.049 (λ0 = 0.1; worst: 3 heavy + 2 light contacts 0.134);
  r = 0.375: 1.08–1.16; r = 0.37: 1.09–1.17. Power cells do not extend below 0.38 even for non-degenerate weights.
- Cap rule on the four heavy contacts (light contact p5, frame n ⊥ aff(p1..p4), cap level relative to that hyperplane):
  r = 0.375, p5 on the long side: part 5 0.971–0.981 (λ5 ≤ 0.05), 0.988–0.997 (≤ 0.1), 1.048–1.057 (≤ 0.15);
  r = 0.37: part 5 ≈ 1.0 (λ5 ≤ 0.05), up to 1.04 (≤ 0.1), 1.09 (≤ 0.15). Gap: type 5 with λ_min ∈ [0.1, 0.25] at r < 0.38 is covered
  by neither rule.


## Type 3: β₅ of the outer body Ω₃(T) = B(0, R) ∩ ⋂ B(P_i, 1) ∩ {|x3| ≤ ½, x4 ≤ ½} (crux_beta2.py, AWS b3; samples 6000 rays
+ 1500 support points; CEGAR with CaDiCaL; UNSAT = β₅(sample) ≥ thr, an exact-able lower bound; COL = colourable sample)
| r | triangle (arcs) | edges | thr 0.98 | thr 0.99 |
|---|---|---|---|---|
| 1/3 | equilateral | 1, 1, 1 | UNSAT (1,907 pts) | COL (3,359 working pts) |
| 1/3, no frame | equilateral | 1, 1, 1 | – | COL (3,401) |
| 0.33 | equilateral | 0.995 ×3 | UNSAT (2,295) | COL (3,616) |
| 0.33 | 121.0°, 119.5° | 1, 0.9925, 0.9925 | UNSAT (2,397) | – |
| 0.33 | 121.0°, 121.0° | 1, 1, 0.9847 | UNSAT (2,387) | COL (3,484) |
| 0.325 | 122.6°, 122.6° | 1, 1, 0.961 | COL | |
| 0.32 | equilateral / 124.2°,124.2° / 124.2°,117.9° | | COL / COL / COL | |
| 0.315, 0.31 | equilateral / two unit sides | | COL | |
Reading: fixed partitions of the 3-contact outer body have at most ≈ 1–2 % room at r ≥ 0.33 (β₅ ≥ 0.98 there), more below
0.325. Not a barrier (sampled colourings exist at 0.99); the continuum value is open in [0.98, ≈ 1.03] (convex partitions, R040).
- Structure of the r = 0.31 colouring at 0.98 (col_struct.py): one class is the cylinder of one contact (all b-directions), the
  other four are sectors of the complement plane (b-angle ranges ≈ 135° each, overlapping between classes at different a), the other
  two contacts sit in two of the b-sector classes. Not a cone/fan structure.


## Type 3 with the four frame witnesses fixed (crux_beta3.py, AWS w1): β₅ of Ω₃ ∩ B(p±, 1) ∩ B(q±, 1) ∩ slab, r = 1/3
| witnesses | thr 0.94 | 0.96 | 0.98 |
|---|---|---|---|
| on the axis, t = 0.5 / 0.45 / 0.4227 | UNSAT | UNSAT | COL |
| off-axis (two positions) | UNSAT | COL | |
Reading: contacts + frame give ≥ 0.98, adding the four frame witnesses still leaves ≥ 0.96 (on-axis witnesses are the hardest);
any rule that uses only these features has ≤ 4 % room at the crux.

## Multi-fan rule at the crux (crux_mfan.py): can ONE diameter-1 set block M fixed fans?
Rule: a fixed list of M regular-simplex fans (apex 0, random rotations that separate the contact triangle); K is split by the
first fan of the list whose cones contain no diametral pair of K. Adversary: for every fan a cone and a pair x_i, y_i in it,
maximise min_i |x_i − y_i| with all 2M points + four frame witnesses in Ω₃ (r = 1/3, equilateral T) and pairwise ≤ 1
(except the pairs). Value ≥ 1 ⇒ a diameter-1 set defeating all M fans.
| M | 1 | 3 | 8 | 12 | 16 | 24 | 32 |
|---|---|---|---|---|---|---|---|
| adversary max (random-start SLSQP) | 1.054 (= √(10/9), central fan) | 1.037 | 1.016–1.017 (greedy 1.023) | 1.001–1.004 | 0.982–0.997 | 0.980–0.983 | 0.967–0.971 |
Greedy incremental adversary (fans added one by one, all 5 cones tried, warm start): M = 8: 1.023; M = 16: 1.0115 (both seeds) —
so 16 random fans ARE blockable (the random-start values 0.98–0.997 were adversary weakness). Greedy M = 24: 1.0036 (blocked);
M = 32: 0.981 (one greedy start, not blocked). Blocking capacity grows with adversary strength (≈ 24 fans now); the multi-fan route
has ≤ 2 % margin even at 32 fans and no certification path (the blocking problem is a 260-variable nonconvex QCQP). Parked.
