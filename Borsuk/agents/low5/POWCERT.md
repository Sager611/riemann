# Theorem PowAll — no power diagram of the contacts splits the five-contact outer body (agent a research track)

Status: CERTIFIED (exact rational box certificates, independent exact verifier: VERIFIED for all twelve configurations below).
Reviewer 2026-12-02 ≈12:10 UTC: mathematics sound (normalisation, admissibility, coverage, exact arithmetic); GAPS in the verifier only
(no dimension/index validation; asserts vanish under python -O) — fixed: unconditional structural checks, re-VERIFIED (also with -O). Refutes, at these configurations, every rule "parts = closed power cells of the five contacts with weights chosen
from the contact configuration" (configuration-dependent power diagrams, the ExPow/ExPowDR type), with an admissible witness K_w
for every weight vector w. It does NOT refute K-dependent weights (one finite K blocking all w; see powblock2.py, open).

## Setting
p_1..p_5 ∈ ℚ⁴, |p_a|² = R, |p_a − p_b| ≤ 1, 0 = Σ λ_a p_a with all λ_a > 0 (exact). Ω₅ = B̄(0, √R) ∩ ⋂_b B̄(p_b, 1).
Power cell of contact a for weights w ∈ ℝ⁵: cell_a(w) = {x : |x − p_a|² − w_a ≤ |x − p_b|² − w_b for all b} (closed, convex;
the five cells cover ℝ⁴; adding a constant to w changes nothing).

| certificate | R (= squared radius) | λ | dist(0, ∂Δ) (max √R/4) | best weights (numerical) | boxes / leaves |
|---|---|---|---|---|---|
| cert/powall_bulk0333.json | 5592405/2²⁴ ≈ 1/3 | 0.174, 0.182, 0.184, 0.239, 0.221 | 0.116 (0.144) | 1.0232 (all cells equal) | 1081 / 541 |
| cert/powall_nearreg0333.json | 5592405/2²⁴ ≈ 1/3 | 0.2015, 0.2009, 0.2012, 0.2009, 0.1956 | 0.1403 (0.144) | — | 995 / 498 |
| cert/powall_nearreg030.json | 5033165/2²⁴ = 0.3000000119 | 0.2017, 0.2019, 0.2005, 0.2003, 0.1956 | 0.1329 (0.137) | 1.0205 | 1213 / 607 |
| cert/powall_adv0355.json | 744489/2²¹ = 0.3550000191 | 0.1549, 0.2663, 0.2034, 0.1478, 0.2276 | 0.0957 (0.149) | 1.0369 (powadv.py) | 1203 / 602 |
| cert/powall_adv036.json | 3019899/2²³ = 0.3600000143 | 0.1692, 0.2588, 0.2280, 0.1489, 0.1951 | 0.0940 (0.150) | 1.0101 (powadv.py) | 1459 / 730 |
| cert/powall_fr0305.json | 5117051/2²⁴ = 0.3050000072 | 0.1959, 0.2015, 0.2010, 0.2017, 0.1999 | 0.1341 (0.138) | 1.0283 | 1223 / 612 |
| cert/powall_fr031.json | 5200937/2²⁴ = 0.3100000024 | 0.1955, 0.2008, 0.2012, 0.2014, 0.2012 | 0.1352 (0.139) | 1.0365 | 1149 / 575 |
| cert/powall_fr032.json | 5368709/2²⁴ = 0.3199999928 | 0.1996, 0.2025, 0.1963, 0.2004, 0.2011 | 0.1374 (0.141) | 1.0419 | 1059 / 530 |
| cert/powall_fr0345.json | 1447035/2²² = 0.3450000286 | 0.2011, 0.2034, 0.1998, 0.1998, 0.1960 | 0.1428 (0.147) | 1.0145 | 1101 / 551 |
| cert/powall_drq03705.json | 6215959/2²⁴ = 0.3705000281 | 0.1285, 0.2506, 0.2530, 0.1236, 0.2443 | 0.0243 | 1.0309 (deep rest DRq) | 539 / 270 |
| cert/powall_drq03705b.json | 6215959/2²⁴ = 0.3705000281 | 0.0481, 0.2462, 0.2532, 0.2310, 0.2215 | 0.0252 | 1.0117 (deep rest DRq) | 1059 / 530 |
| cert/powall_fr037.json | 3103785/2²³ = 0.3700000048 | 0.1305, 0.2451, 0.2548, 0.1299, 0.2398 | 0.0600 (0.152) | 1.0118 (powopt5.py) | 671 / 336 |

## Theorem
For each configuration in the table (r from 3/10 + 1/83886080 to 0.3705; five of them near-regular, λ within 0.005 of 1/5) and EVERY w ∈ ℝ⁵ there is an admissible five-contact set K_w = {p_1, …, p_5, x, y′}
(diam K_w = 1, smallest ball B̄(0, √R) whose only contacts are p_1..p_5, 0 interior to their simplex, so no 3- or 4-contact
representation; 3/10 ≤ R ≤ 3/8 — i.e. K_w is in the regime of Lean's Open5) such that x, y′ (|x − y′| = 1) lie in one closed
power cell cell_a(w).

## Proof
1. **Box certificate** (powcert5.py builds it, powverify5.py checks it exactly with Fractions). W = 5/4. The leaves are closed
   boxes in [−W, W]⁴ (coordinates w_1..w_4, w_0 = 0) with pairwise disjoint interiors and total volume (2W)⁴, so they cover the
   closed box. Each leaf carries a ∈ {0..4} and rational x, y with |x|², |y|² < R, |x − p_b|², |y − p_b|² ≤ 1 (all b),
   |x − y|² ≥ 1 and, for every b ≠ a, |x − p_b|² − |x − p_a|² ≥ hi(w_b) − lo(w_a) and the same for y. Hence for every w in the leaf,
   |x − p_a|² − w_a ≤ |x − p_b|² − w_b for all b, i.e. x, y ∈ cell_a(w).
2. **Normalisation (all w ∈ ℝ⁵).** Let μ = max w, i a maximiser. For x ∈ Ω₅ and any j: |x − p_j|² − |x − p_i|² = 2⟨x, p_i − p_j⟩
   ≥ −2√R |p_i − p_j| ≥ −2√R. Call j *dead* if w_j < μ − 2√R: then |x − p_j|² − w_j > |x − p_i|² − w_i on Ω₅, so cell_j ∩ Ω₅ = ∅.
   Put w′_j = max(w_j, μ − 2√R − η), η = 1/100 (dead weights raised, still dead: w_i − w′_j = 2√R + η > 2√R). For a non-dead a
   and x ∈ Ω₅: comparisons with non-dead j are unchanged, and comparisons with dead j are implied by the comparison with i (the
   dead score exceeds the score of i under w and under w′). So cell_a(w) ∩ Ω₅ = cell_a(w′) ∩ Ω₅ for every non-dead a, and dead
   cells are empty on Ω₅ for both. All w′_j lie in [μ − 2√R − η, μ], so w″ = w′ − w′_0 has w″_0 = 0, |w″_j| ≤ 2√R + η ≤ W
   (checked exactly: ((W − η)/2)² ≥ R). By step 1 some cell_a(w″) = cell_a(w′) contains x, y ∈ Ω₅; it is nonempty on Ω₅, so a is
   not dead, and x, y ∈ cell_a(w).
3. **Admissible witness.** cell_a(w) ∩ B°(0, √R) ∩ ⋂_b B̄(p_b, 1) is convex and contains x, y, hence y′ = x + (y − x)/|y − x|.
   K_w = {p_1..p_5, x, y′}: all distances ≤ 1 (contacts pairwise; x, y′ ∈ ⋂ B̄(p_b, 1)), |x − y′| = 1, so diam K_w = 1; x, y′ lie
   strictly inside B̄(0, √R), so the contacts are exactly p_1..p_5; 0 = Σ λ_a p_a with λ > 0 puts the centre in their convex hull,
   so B̄(0, √R) is the smallest ball, with the five-contact representation and (0 interior, the only contacts affinely independent)
   no 3- or 4-contact representation. ∎

## Reading
- The two r = 0.3705 configurations lie in the deep rest DRq below 3/8 (λ_min > λ*(r), every η_m above the Lemma P (a)–(d)
  thresholds, no direct T4h′ cover; float check frontier.in_DRp with REGION = DRq on the exact contacts): even inside the M5-style
  cover the remaining configurations need more than configuration-dependent power diagrams just above 77/208. Numerically ExPow
  is viable there from r ≈ 0.372 (aws/powopt3.jsonl: ≤ 0.9995 at 0.372, ≤ 0.987 from 0.373).
- Configuration-dependent power diagrams of the contacts (the rule family of p7cert's P7Pow / ExPowDR above 3/8) cannot prove
  Open5 at r ≈ 1/3 or at r = 3/10 + 1/83886080 (just above 3/10) — not even for near-regular contacts (all λ within 0.005 of 1/5). Numerically the same holds for
  all 76 adversarial configurations of the frontier grid with r ≤ 0.32 (optimised weights ≥ 1.02, aws/powopt1.jsonl).
- Anatomy (farpairs.py): at the optimal weights every cell's far pair joins two "lens points" L_ab, L_cd with {a,b} ∩ {c,d} = ∅,
  where L_ab ∈ Ω₅ has |L_ab − p_a| = |L_ab − p_b| = 1 and negative barycentric coordinates exactly at a, b: the far pairs of Ω₅ form a
  Petersen pattern on the 10 lens points (as the critical pairs R·d_jk of the central fan at r = 3/10).
- Not refuted: K-dependent weights (CEGAR powblock2.py at the bulk configuration got STUCK at 89 points: the weight vector it
  found splits every compatible extension), non-convex contact-determined rules, X-dependent rules.

## Reproduce
`uv run --no-project --with numpy --with scipy python powcert5.py CONF.json OUT.json 4096 5/4` (≈ 1 min; needs bin/libfastdiam.so:
`clang -O2 -shared -fPIC -o bin/libfastdiam.so fastdiam.c -lm`), then `uv run --no-project python powverify5.py OUT.json`
(exact, < 2 s). Configurations: conf_bulk0333.json, conf_nearreg0333.json, conf_nearreg030.json (contacts are re-rationalised
on |p|² = R by powcert5.py; the certificate stores the exact contacts used).
