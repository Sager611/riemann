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


## Type 4, cap rule on remote (a1: 60 starts, seeds 101–145) — max(part 1, part 5) per cap level C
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

## Type 5 below 0.38 (crux_adv5.py, remote a2/a3, 40 starts)
- P7 power cells (weights −1.5 λ_i) with min weight ≥ λ0: r = 0.378: 1.049 (λ0 = 0.1; worst: 3 heavy + 2 light contacts 0.134);
  r = 0.375: 1.08–1.16; r = 0.37: 1.09–1.17. Power cells do not extend below 0.38 even for non-degenerate weights.
- Cap rule on the four heavy contacts (light contact p5, frame n ⊥ aff(p1..p4), cap level relative to that hyperplane):
  r = 0.375, p5 on the long side: part 5 0.971–0.981 (λ5 ≤ 0.05), 0.988–0.997 (≤ 0.1), 1.048–1.057 (≤ 0.15);
  r = 0.37: part 5 ≈ 1.0 (λ5 ≤ 0.05), up to 1.04 (≤ 0.1), 1.09 (≤ 0.15). Gap: type 5 with λ_min ∈ [0.1, 0.25] at r < 0.38 is covered
  by neither rule.


## Type 3: β₅ of the outer body Ω₃(T) = B(0, R) ∩ ⋂ B(P_i, 1) ∩ {|x3| ≤ ½, x4 ≤ ½} (crux_beta2.py, remote b3; samples 6000 rays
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


## Type 3 with the four frame witnesses fixed (crux_beta3.py, remote w1): β₅ of Ω₃ ∩ B(p±, 1) ∩ B(q±, 1) ∩ slab, r = 1/3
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


## R5 (five contacts, r ∈ (3/8, 0.384]) — paired with cex4 (PAIR.md)
### Fixed rules vs adversary (crux_adv5.py; frame witnesses a± realised; remote p1–p4)
- P7 power cells w = −1.5 λ: r = 0.382: 0.976; 0.380: 0.995; 0.378: 1.049; 0.376: 1.077 (worst = split apex F2: 3 heavy contacts
  forming a unit triangle, 2 light contacts at unit distance from all three and close to each other; 9 unit edges).
- Cap rule on the four heavy contacts (p5 = lightest, frame n ⊥ aff(p1..p4)): fails once λ5 ≥ 0.11–0.13 (1.00–1.03 at 0.376–0.38).
- Merged-pair cap rule mcap (p4, p5 merged, frame n ⊥ aff(p1, p2, p3, (p4+p5)/2)): closest pair ≤ 0.65: 0.982 (r = 0.378), 1.024 (0.376),
  1.030 (0.3752); closest pair ≤ 0.75: 1.02–1.06.
### Best power diagram per configuration (crux_powopt.py: Nelder–Mead over the 4 relative weights, cells by multistart SLSQP; contacts only)
| configuration | r | contact cells | P7 −1.5λ | best power | weights (light pair lift Δ) |
|---|---|---|---|---|---|
| F2 split apex | 0.384 | 0.984 | 0.933 | 0.933 | Δ = 0.12 |
| F2 | 0.382 | 1.018 | 0.954 | 0.944 | 0.156 |
| F2 | 0.380 | 1.072 | 0.986 | 0.956 | 0.204 |
| F2 | 0.378 | 1.161 | 1.061 | 0.972 | 0.282 |
| F2 | 0.376 | 1.217 | 1.176 | 0.995 | 0.443 |
| F2 | 0.3752 | 1.223 | 1.199 | **1.006** | 0.565 (all five cells equal) |
| adversary worst configs (EC, EA, EM, W1/W2 classes) | 0.3752–0.378 | 0.93–1.21 | 0.98–1.15 | 0.926–0.993 | various |
- So power diagrams of the contacts (any weights) fail on the split apex at r ≤ ≈0.3753 (numerical): near 3/8 the rule must use
  more than the contacts (frame or non-power cells). The optimal lift is symmetric (w_heavy = 0, w_light = Δ), Δ ≈ β·s45 with
  β = 0.23 (0.384), 0.29 (0.38), 0.34 (0.378), 0.47 (0.376) — weights affine in the squared edges (p7cert's Lemma V) are natural:
  rule powd:β, w_a = β Σ_b (1 − |p_a − p_b|²) (remote p5 running).
- Sampled β₅ of the contacts-only outer bodies (crux_beta3.py, w2): F2 at 0.378 ∈ [0.90, 0.93) (UNSAT 0.90, COL 0.93); F2 at 0.38
  and four adversary configurations at 0.3752: COL at 0.90. Large room for non-power partitions.

### Weights affine in the squared edges (rule powd:β, w_a = β Σ_b (1 − |p_a − p_b|²)), adversary (remote p5, p7)
- r = 0.382: β = 0.25 → 0.961; 0.380: 0.975; 0.3795: 0.979; 0.379: 0.989 (β = 0.3: 0.991); 0.378: ≥ 1.0007 for all β; 0.376: ≥ 1.046.
- Two competing worst families: F2 (vertex of Lemma S's simplex, wants a large lift) and F4 V-shape (one light contact with two
  equal short edges, an interior point of the simplex; wants a smaller lift). Best power per configuration: F4 0.961 (0.378),
  0.978 (0.376). Handoff to a research track: HANDOFF_p7cert.md (certify powd:0.25 for r ≥ 0.3795 by their vertex method).
### Merged-pair cap rule with frame near 3/8 (EL: two lightest within s0)
| r | s0 = 0.3 | 0.45 | 0.6 |
|---|---|---|---|
| 0.3752 | 0.983 (C = −0.18) / 0.988 (−0.22) | 1.005 / 0.996 | 1.031 / 1.020 |
| 0.376 | 0.976 / 0.979 | 0.984 / 0.986 | 1.024 / – |
| 0.378 | – | 0.971 / 0.974 | 0.991 / 0.980 |
- β₅ of the contacts-only F2 bodies: 0.376 ∈ [0.93, 0.95), 0.3752 ∈ [0.95, 0.97) (sampled; one colour class = the side of the
  lower light contact, as in the cap rule).

## Type-3 crux, deeper (r = 1/3, equilateral unit contact triangle T on a great circle, frame |x3| ≤ ½, x4 ≤ ½)
### β₅ of Ω₃^frame with denser samples (crux_beta2.py; remote b5, x1)
| samples (rays + support) | thr 0.99 | 0.995 | 1.0 |
|---|---|---|---|
| 7.4k (seed 1001) | COL | | |
| 9.9k (1301) / 12.9k (1303) | **UNSAT** (3,576 / 3,893 working points) | | |
| 9.9k (1302) | | COL | |
| 9.9k (1306) / 24.9k (1401, 1402) | | | COL (1,168 / 5,686 working points) |
- So β₅(sample) ≥ 0.99 on two dense samples (exact-able lower bound), while 25k-point samples are 5-colourable at threshold 1:
  fixed partitions of the crux outer body have room ≤ ≈1 %; β₅ > 1 (brief option ii) is NOT supported (sampled colourings at 1.0).
- Structure of the UNSAT cores at 0.99: ≈ 80 % of the points lie ON the circumsphere |x| = R; their Π-directions cluster within
  ±30° of the contact directions P̂_k, |a| ∈ [0.2, 0.5], |b| ∈ [0.3, 0.58], all b-angles. The obstruction to fixed partitions is
  spherical: the sphere part W = S(0, R) ∩ Ω₃^frame near the three half-2-spheres H_k = {R(cos α P̂_k, sin α b)}.
- Structured three-hemisphere sets H_1 ∪ H_2 ∪ H_3 (grids 30°→10°, up to 798 points, ucirc3.py) are 5-colourable at threshold 1.
- Structure of the 5-colouring at threshold 1 (24.9k samples, col_struct.py): four classes are sectors of the complement-plane
  angle (≈ 135–180° wide), one small class; the a-sector barely matters.
- New exact facts at r = 1/3 (equilateral T): (1) the projection of K to Π is exactly the Reuleaux triangle R_T and R_T ⊂ K
  (boundary arcs are forced into Π); (2) Ω₃^frame contains a second unit triangle T′ = {(0, b) : b at 30°, 150°, 270° on |b| = R}
  (rigid: it touches x3 = ±½), orthogonal to T; so the double-triangle configuration T ∪ T′ lies in the crux body.
### Case split by the circumcircle of Q = projection of K to Π^⊥ (a constant-width-1 disc-like body in D(0, R) ∩ frame)
Bodies Ω₃^frame ∩ (Π × D(c, ρ)) with the three touching points (0, v_j), |v_j − c| = ρ, as extra unit-ball centres (c = 0):
| ρ = circumradius of Q | 0.50 (Q = disc) | 0.52 | 0.54 | 0.56 | 1/√3 (Q = R_{T′}) |
|---|---|---|---|---|---|
| β₅(sample) | ≥ 0.97 | ≥ 0.95 | ≥ 0.95 | [0.93, 0.95) | [0.93, 0.95) |
- The ROUND case is the hard one: knowing that Q is the disc of radius ½ still leaves β₅ ≥ 0.97 (fixed partitions ≤ 3 % room).
  The Reuleaux end (K ⊃ T ∪ T′) is easier. So the circumcircle of Q is not a sufficient feature.

## PROVED: Theorem T4 (four contacts, r ≥ 0.369) — see T4_note.md
- Rule: deep cap {⟨x − o, n⟩ ≤ −7/32} + four contact cylinders, frame bit K ⊂ {⟨x − o, n⟩ ≤ ½}.
- Method: vertex reduction (configurations with r ≥ r₀ lie in conv{0, D e_k} of the six squared-edge defects; dual bound convex in
  the defects incl. the circumball term θ₀²εᵀE⁻¹ε (matrix-fractional)), direction patches with corner bounds; interval arithmetic.
- Certificate: 23,440 patches (r₀ = 0.369), refereed NO GAPS after one fix round. Rule fails below r ≈ 0.3685 (vertex value 1.00008).
- Observation: any rule whose parameters are affine in the defects keeps the vertex reduction, and an affine function on the simplex
  can take arbitrary values at its 7 vertices: per-vertex optimised rules come for free in the certificate.

## T4h (certified, not refereed) — see T4h_note.md
- T4 rule with the contact 3-space at height h from o, h ∈ [−13/256, 1/16], r ≥ 3/8, o′ ∈ conv: C = −15/64 (h < 0), −13/64 (h ≥ 0).
  Three interval certificates ALL OK (A_lo, A_hi, B). Covers R5 light contacts (λ ≤ 0.0915) and split apexes (λδ ≤ 13/256).
- Adversary (crux_adv4h.py, r ∈ [0.3751, 0.3901]): h ∈ [−0.05, 0] C −0.24: 0.9906; h ∈ [0, 0.065] C −0.20: 0.984; h ∈ [0, 0.092]
  C −0.18: 0.9925; h ∈ [−0.075, 0]: ≥ 1.003 for all C. At ρ ≈ 0.369 (T4's edge) any h ≥ 0.03 fails (1.016).
- t4_vertex_opt.py: at the T4 extremal vertex (5 unit edges + 1 short) the best (C, short-edge power weight W) gives 1.014 at
  r0 = 0.365 and 1.030 at 0.36: the cap rule family cannot be pushed below ≈ 0.3685 by per-vertex parameters.

## Three-contact crux, band principle (PAIR.md F3; 2026-12-02 ≈05:00 UTC)
- A fixed partition of the outer body only has to avoid distances in [1 − ε, 1] inside classes; classes may contain pairs > 1.
  In the continuum a connected class still has diameter < 1 − ε, so the gain is only through classes made of pieces > 1 apart
  (cross distances of two connected pieces form an interval).
- Data: the certified 0. (3,576 points): 91 % of its far pairs are > 1. The 0. (1,907 points) is band-colourable
  at [0.98, 1] (CaDiCaL 248 s) — but its band classes are single 0.98-linkage clusters containing pairs > 1, i.e. a sparse-sample
  artefact; the continuum test is the band CEGAR with interior shell points (crux_band.py, remote bc1).
- w-coordinates (μ, √2 b) make the sphere part an orthogonality problem: diametral ⇔ ⟨w, w′⟩ = 0, non-contact pairs need b-angles
  > 90° apart (closed b-quadrants are diametral-free), the obstruction sits at the contacts and their partner spheres S_k.

## PROVED: Theorem S120 (spherical sets at 120° with a triangle) and the bulge-free crux — see S120_note.md
- Lemma D3: σ_m(y) = √(τ/(1−τ)) (τ = position of a contact neighbour on its side, measured from vertex m), σ_q = 1/σ_r on the same
  side; neighbours y, z of two contacts sharing vertex m satisfy cos∠(π_y, π_z) ≥ −1/(2σ_m(y)σ_m(z)); dense shadows give opposite
  pairs (≥ 135°) everywhere, hence σσ′ ≤ 1/√2, and the cyclic chain over the three vertices is contradictory (factor 2√2).
- dense3.py: SAT search for three dense shadows: UNSAT on uniform grids 8×24, 16×36, 24×48 and geometric grids to 1e-7.
- s120_test.py: Tri120 colouring after D3 on 40 random sets with ~350 exact edges: 0 monochromatic edges.
- Reviewers: 1 — D3, S120 NO GAPS, corollary (a′) overstatement (fixed); 2 — corollary NO GAPS.
- Bulges break D3 as stated: neighbours of p on the R_T arc region with tiny b are compatible with everything and fill gaps.

## PROVED: Lemma Q + Theorem R (finite crux with bulges) — S120_note.md, review/Q_R_review_1.md
- δ(x) = 1/3 − |x|²; edges ⟨ν, ν′⟩ = −δ − δ′ − ⟨μ, μ′⟩; bulge points have one negative barycentric −d with μ_other ≥ d(2+d)/(1+d).
- Every edge between non-contacts has ⟨b, b′⟩ < 0 (four cases), so b-quarter classes are independent even with bulges, planar
  non-contacts touch only one contact, and the finite crux reduces to cross edges between moved neighbour sets (Theorem R).
- Compact/complete bodies: closures put contacts into every quarter class that accumulates at them; 'fat contacts' V_k need
  V_q ⊇ CP(V_p, V_r) (common partners lie within ≈1.155(η_p + η_r) of q in Π), so TRI2 with three fat contacts regresses (1.155² > 1),
  while TRI (M_p = ∅) needs only V_p ⊇ CP(V_q, V_r): large V_p, small V_q, tiny V_r. For complete K the b-image of N(p) is a convex
  cone, so D_p is an arc ≤ 180° or everything; b-full cones contain a b-disc around a fan direction (planar-type partners).

## Compact/complete bodies at the crux: where the TRI rules stand (analysis, 2026-12-02 ≈06:20 UTC)
- Exact finite sets: Lemma Q + Theorem R (proved) + Lemma X (numerical) settle the crux; compact sets need the ε-band graph
  (pairs ≥ 1 − ε separated), where points near a contact behave like the contact (Borsuk-graph effect: finite exact results do not
  transfer, e.g. S²).
- Partner spheres S_p, S_r are TANGENT at q (both tangent planes = the b-plane) and separate quadratically. Hence the common
  near-partners of V_p, V_r (b-radii ρ_p, ρ_r around p, r) near q have b-radius up to ≈ √(ρ_p² + ρ_r² + 4ε) (first/second-order
  computation with ⟨q, u_1 + u_2⟩ = 1, u_1 = q − p, u_2 = q − r). TRI2 (class 5 = V_r ∪ M_p ∪ M_q) needs V_q ⊇ CP(V_p, V_r) and
  V_p ⊇ CP(V_q, V_r), i.e. ρ_q² ≥ ρ_p² + ρ_r² + 4ε and ρ_p² ≥ ρ_q² + ρ_r² + 4ε: critically impossible (only ρ_r = ε = 0).
- TRI (M_p = ∅) needs only ρ_p² ≥ ρ_q² + ρ_r² + 4ε: works robustly when the quarter-type near-partners of V_p miss a closed
  quarter. For complete K the b-image of N(p) is a convex cone; if it is not all of ℝ² the quarter-type partners of V_p miss a
  quarter (partners with |b| ≲ ρ_p are planar-type, coloured apart: they only touch contact neighbourhoods).
- Remaining compact case: all three normal cones quarter-dense. complete_check.py: the convex closure (planar fan + 8 spread
  bulge normals per contact, from dense3b) keeps all cross-contact partner distances ≤ 0.9974, so this case is not excluded by
  convexity alone. TRI3 (no contact in class 5) avoids the regress but fails on a CEGAR-built finite set.

## Claim D3′ and the compact quantifier problem (06:36 UTC)
- D3′ (sufficient for Lemma X): for some ordered pair (v, w), the neighbours of v that have an edge to a neighbour of w have
  b-directions missing a half-open quarter. Evidence: holds on 780 random/adversarial sets (d3prime_test.py); a CEGAR adversary
  that fills the largest linked gap (d3p_adversary.py, 8 seeds × 400 rounds) stalls with all six linked gaps ≥ 106° (sets of
  23–31 points); diagnostic (.diag_d3p.py): a new neighbour of contact v placed in the gap is blocked (distance > 1) by existing
  neighbours of the OTHER two contacts — the D3 compatibility mechanism. A proof would run D3's chain on linked points; the
  obstacle is the bulge excess E(y) = A^rA^q/(A^rA^q − 3δ(1+δ)) ≥ 1 (linked points have E ≤ 5·A^q_yA^p_z/(A^r_yA^r_z), bounded
  away from the side ends only).
- Compact versions by pure compactness hit circular quantifiers: p's class needs the vicinity A_p of p's planar partners (the arc
  of R_T opposite p) kept out (radius τ ≥ C·ρ_p) while A_p's near-partners must lie in V_p (ρ_p ≥ C·τ); with a Lipschitz rate C
  (crux3 L1 gives C = 1 for complete bodies) this is again borderline (C² ≤ 1), like the TRI2 regress: the crux is critical in
  every robustification tried. Closed b-cones containing b = 0 remove the near-planar threshold for quarter classes (robust
  Lemma Q by compactness: near-diametral pairs outside the contact balls have ⟨b, b′⟩ ≤ −c < 0), but not this circularity.

## Normal-cone partitions, Theorem FS, Proposition D3E (07:27 UTC, both PROVED, fresh reviewers NO GAPS)
- Proposition N: constant-width K splits into k parts iff S^{n−1} has a closed k-cover whose cell saturations (unions of normal
  cones meeting a class) are antipodal-free. Margin-free; position-space band barriers do not apply to normal-space rules.
- Theorem FS: finitely many singular points ⇒ (K splits into n + 1 ⇔ G(singular set) is (n + 1)-colourable). Proof: prescribe an
  odd map g on the singular cells and their antipodes (cells into the open facet cone of their colour; N(y) ∩ −N(y′) = {y − y′}),
  extend oddly (Tietze + odd symmetrisation + invariant triangulation + π_{j−1}(S^{n−1}) = 0), pull back the simplex facet-cone cover.
- At the crux: Dekster's 'belt of regular points' never exists (every great 2-sphere of normals hits a contact's 60° W-arc,
  because the six arcs alternate contact/arc normals and antipodes swap them), so FS is not subsumed there.
- Proposition D3E: D3's chain with κ_i = A^i/|b| (A^i = μ_i + δ) and excess E = κ_iκ_j ≥ 1 gives m ≤ E(y)E(x₀)E(z₀)m/(2√2):
  shallow neighbours (E < √2) cannot make all three shadows 90°-dense. Finite crux sets with shallow contact neighbours split.
- Lemma X′ (open): with p the D3E contact and Q_1 in its shallow gap, the deep neighbours M_p (E ≥ √2) in Q_1 leave some (q, j′)
  free of cross edges. canon_test.py: true on 791 sets (deep points in Q_1 in 300+ of them). Mechanism (heuristic): deep y is
  near the Reuleaux arc A_p, so its non-contact partners z lie near p (A^p_z ≈ 0.5–0.99, Lemma Q(a) in the limit); a point z near
  p must satisfy 2⟨z − p, y′ − p⟩ ≥ |z − p|² for every neighbour y′ of p, which pins b_z when p's shallow neighbours spread.
  Adversary: canon_adv.py (remote canonadv).

## Theorem SR (08:00 UTC, PROVED: 3 fresh reviewers, the first two found definition gaps only, repaired; SR_note.md)
- Constant-width K ⊂ ℝⁿ splits into n + 1 ⇔ the closure V̄ of its singular set does. Proof: a proper splitting of V̄ (Lemma P:
  dimension ≤ n − 1 gives order-≤ n refinements, so no point is in all classes) → distance weights φ (colours within 2η) on a
  neighbourhood Y of the singular cells and ν (colours farther than 2η) for partner faces → c(u) = Ψ(u) − Ψ(−u) and the odd map
  G₀ = −Σ c_k v_k, whose facet-cone class is argmax c ⊂ supp Ψ(u) → odd extension to S^{n−1} → C_k = G⁻¹(T_k), saturations
  antipodal-free by (P) and (W2) → Proposition N.
- Meaning: the smooth part of a constant-width body never obstructs Borsuk; Borsuk in ℝⁿ ⇔ singular closures split. For the
  crux and the project: search spaces for obstructions can be restricted to singular skeletons (e.g. of ball polytopes).
- Recent arXiv listings (math.MG 2026-11/12, math.CO 2026-11): nothing on this; 2611.05631 'On Diameter Graphs Problems: A
  proof of Brass's Conjecture' may be relevant to finite diameter graphs in ℝ⁴ (not read).
