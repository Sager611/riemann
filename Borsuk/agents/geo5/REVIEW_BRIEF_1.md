# Review brief 1 (agent geo5): two certified claims about rule SEP-1c (Open5, Borsuk n = 4)

Repository root: /Users/adriansager/playground/riemann. Files under Borsuk/agents/geo5/. Python 3 standard library only for the verifiers.

## Definitions (from Borsuk/agents/t4dep/o5/SEP.md)
- Admissible five-contact set K in R^d: finite, diam K <= 1, smallest enclosing ball B(0, sqrt r), exactly five points of K on its sphere
  (contacts p_0..p_4), affinely independent, 0 = sum lam_a p_a with all lam_a > 0. Open5 residual R5: such configurations with
  0.3042 < r < r_B ~ 0.374494, minus covered pieces; for r < 77/208 ~ 0.370192 the only covered pieces are the SNAP strips, which need
  r - d^2 >= 0.369 (impossible when r < 0.369).
- Near-diametral graph G_T(K): pairs at distance >= T.
- Rule SEP-1c (delta = 1/2): clusters = connected components of the graph on the contacts with edges |p_a - p_b| < 1/2; when all contact
  distances are >= 1/2 there are five singleton clusters and SEP-1c = SEP-1: contact p_a gets colour a, every other point x gets the list
  L(x) = {a : |x - p_a| < T}, and SEP-1c succeeds iff the points can be coloured from their lists with every far pair (>= T) bichromatic.
- Lemma SEP (conjecture in SEP.md): SEP-1c colours every finite admissible K of R5 at T = 0.99.

## Claim 1 (certified): SEP-1c fails at T = 19/20.
certs/real_k6_T095_l02.json is an exact (rational) 11-point set in R^4: five contacts + six points; r ~ 0.349980; lam ~ (0.180, 0.020,
0.290, 0.300, 0.210); all contact distances in [0.5001, 1]; points strictly inside the ball; diameter <= 1. At T = 19/20 its SEP-1c list
system has NO colouring. Hence Lemma SEP is false at T = 19/20 (SEP-1c has margin < 5 % on R5).
Verifier: python3 Borsuk/agents/geo5/real_verify.py Borsuk/agents/geo5/certs/real_k6_T095_l02.json  (also certs/real_k6_T095_l005.json).

## Claim 2 (certified): dimension-free barrier.
certs/sdpbar_P5_r368.json is an exact 10-point set in R^5 (five contacts spanning a 4-dim subspace, r ~ 0.368 < 77/208, lam > 0,
contact distances in [1/2, 1], five points strictly inside, diameter <= 1) whose SEP-1c list system at T = 99/100 has no colouring
(the 5-point parity path: lists {3},{3,4},{3,4},{3,4},{4} along a path of far pairs; middle points far from p0,p1,p2).
Consequence claimed: every hypothesis of Lemma SEP except the ambient dimension holds, and the contact configuration is congruent to an
R5 configuration in R^4; so a proof of Lemma SEP must use that the ambient dimension is 4 - in particular no argument that only uses
inner-product (Gram) relations valid in every dimension (e.g. Lemma R's inequalities W', W2', or degree-2 SDP/Gram certificates) can
prove Lemma SEP, even restricted to 5-point obstructions. (In R^4 the same 5-point system has numerical best slack -0.097 in squared
distance at T = 0.99, i.e. it is far from realisable there.)
Verifier: python3 Borsuk/agents/geo5/sdpbar_verify.py Borsuk/agents/geo5/certs/sdpbar_P5_r368.json

## What to check
1. Read real_verify.py and sdpbar_verify.py fully. Do they check exactly the stated properties, in exact rational arithmetic, with no
   reliance on the JSON's own claims (lists/far pairs recomputed from coordinates)? Any gap (e.g. contacts not the only sphere points,
   lam uniqueness/positivity, affine independence, diameter, SEP-1c clustering, strict vs non-strict inequalities) ?
2. Run both verifiers (python3, no packages). Report output.
3. Are the stated consequences (Lemma SEP false at T = 19/20; the barrier statement) correctly scoped? Is r ~ 0.35 (claim 1) and r ~ 0.368
   (claim 2) inside the open residual as defined above? Note any over-claim.
4. Verdict per claim: CERTIFIED / GAPS (list them) / WRONG.
