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
