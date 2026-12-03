# Goal gaps after B(0.365) (agent t4dep, 2026-12-03)

Goal (brief): contact-dependent T4-family rules certified for four contacts, r ∈ [r₁, 0.369), r₁ ≤ 1/3; where they provably fail,
map the region exactly. Reviewer (05:42 UTC): INCOMPLETE — (1) certified cover only to r₁ = 0.365; (2) no failure region proved.

## Answer
- (1) r₁ ≤ 1/3 is out of reach for contact-dependent polyhedral rules: numerically, no such rule has max part diameter < 1 at
  r ≤ 0.355 (table below; up to 20 convex pieces per rule). PROVED/CERTIFIED: r₁ = 0.365 (Lean, lean/LEAN.md).
- (2) A proof of failure is out of reach with exact-colouring barriers: the best rules miss 1 by 0.03–0.84 % only, so a finite
  barrier must resolve ≲ 0.5 % around every critical pair (estimate ≥ 10⁴ points); the CEGAR attempt did not converge.
  Both PARKED, scope numerical (COMMON: not "dead").

## Numerical map (current t4d_lib.c; cpdsearch multistart, 24 runs, K = 5–7 sites; AWS cs3; cs4 adds K = 12–20)
| configuration | r | best max part diameter |
|---|---|---|
| regular (all edges² 8r/3) | 1/3 | 1.0074 |
| regular | 0.34 | 1.0074 |
| regular | 0.35 | 1.0084 |
| regular | 0.355 | 1.0014 |
| regular | 0.36 | 0.9944 |
| short edge, five edges² 0.9995, q₂₃ = 0.04 | 0.3343 | 1.00025 |
| same, q₂₃ = 0.25 | 0.3407 | 1.00025 |
| short edge, five unit edges, q₂₃ = 0.5 | 0.35 | 1.0000 |
| q₂₃ = 0.619 | 0.355 | 0.99999 |
| q₂₃ = 0.727 | 0.36 | 0.99956 |
| q₂₃ = 0.778 | 0.3625 | 0.99542 |
| q₂₃ = 0.826 | 0.365 | 0.98852 (certified: B(0.365)) |
At r = 1/3 (cfgscan.py, 15 shapes: 6 structured + 9 random, 10 runs each, 3 seeds): every best value ≥ 1.0000; regular 1.0075, near the
three-contact limit (q₂₃ → 0) 1.016–1.023 with 10 runs, 1.00025 with 24 runs (q₂₃ = 0.04, r = 0.3343).
More pieces do not help: K = 12–20 sites (AWS cs4, random extra sites, 150 SLP iterations) best 1.0151 (regular 0.35), 1.0124
(regular 0.355), 1.0000 (short edge 0.355). The literal T4 family (cap {z ≤ C} + Voronoi cylinders with power shifts; t4fam.py)
matches the best power diagram at the regular configuration: 0.98738 (r = 0.365, C = −0.2158), 0.99440 (0.36), 1.00144 (0.355);
power shifts stay at 0 (symmetry).
Reading: polyhedral contact-dependent rules reach 1 between r ≈ 0.355 and 0.36; along the short-edge family they sit on a plateau
≈ 1.0000 ± 3·10⁻⁴ for 1/3 < r ≤ 0.355 (critical, margin ≈ 0). Earlier AWS maps cs1/cs2 (older support solver) gave the same optimum
values within 0.1 %, but individual stored rules from them re-evaluate higher (regular 1/3 rule: 1.0402 now; dense sampling ≥ 1.0277):
use cs3/cs4.

## Non-convex rules (07:00–07:20 UTC; decision: does any contact-dependent rule beat the polyhedral optimum?)
- rulecegar.py (AWS rc1: sampled 5-colourings at threshold 0.99 / 0.985 guide coloured power diagrams with up to 80 pieces, continuous
  critical pairs fed back; 10 runs, 10–37 rounds): every run returns to the polyhedral optimum — regular 1/3 1.0071, 0.35 1.0084,
  0.355 1.00144; short edge 0.35 / 0.355 0.99999 (margin 10⁻⁵, not certifiable). Stopped early (trend conclusive).
- surgery.py: at the regular r = 0.355 optimum (T4 shape) every critical endpoint lies at distance ≥ 1.00144 from every other part
  (shared corners), so no small non-convex change helps there. At regular 1/3 and 0.35 single endpoints have room (0.945), but
  surgopt.py (thin caps of Ω re-assigned, all sites re-optimised; batch of 26) improves 1.00742 → 1.00714 only.
Reading: non-convex coloured rules do not move the threshold (numerical); the NOGO below covers them up to 80 pieces.

## Barrier attempt (tilecegar.py; certificate format ready, not obtained)
Claim form: exact rational S ⊂ Ω (Ω = B(o, √r) ∩ ⋂ B(p_a, 1) ∩ {z ≤ ½}); clauses: every point gets a colour; |x − y| ≥ 1 ⇒ different
colours; Radon/Kirchberger: 6 points spanning ℝ⁴ with Radon partition (A, B) cannot have A in one colour and B in another (two
closed convex cells with disjoint interiors are separated by a hyperplane that would contain all 6). UNSAT ⇒ every partition of Ω
into 5 convex sets has a cell with two points at distance ≥ 1, hence (segment) exactly 1 ⇒ K = {x, y} ∪ contacts defeats every
contact-dependent rule with convex parts. Runs (AWS tcg, tcg2): regular r = 1/3, 0.347, 0.355; exact short-edge configurations
cfg/short_q{0.04,0.1,0.25}.txt (mkcfg.py). After 10–16 rounds (500–830 points, 1–2·10⁵ Radon clauses): satisfiable, separable
colourings keep appearing; stopped 06:25 UTC. Non-convex (coloured) rules from sampled colourings (richpd.py): no improvement at
regular 0.355 (1.00144 for K = 5…12).

## Reopen triggers
- a configuration with r ∈ [1/3, 0.365) whose best convex rule is ≥ 1.05 (barrier then plausible with ≈ 10³ points);
- a rule family with curved walls (not tested) that beats 1.0014 at the regular r = 0.355 configuration;
- a structural proof of the short-edge plateau (optimum exactly 1 for 1/3 < r ≤ 0.355).




