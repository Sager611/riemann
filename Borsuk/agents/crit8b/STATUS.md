DONE
UTC: 2026-12-03 02:16
Agent crit8b (n = 8, one conditional graph-first candidate). Brief: BRIEF.md. Full write-up: notes.md (sections 0-5).

## Summary
Nominated H = G13[K3] minus one vertex in each of two non-adjacent blocks (G13 = Cay(Z13, +-{1,5}), the (3,5)-Ramsey graph):
37 vertices, alpha 4, omega 6, chi 10 by counting with rounding (not topological), 10-critical, not vertex-transitive.
H passes every exact combinatorial and geometric screen of the brief (certificates, two fresh reviews: COMPLETE).
Realisation in R^8: numerically impossible (penalty 0.8199 over 4,200 starts, one basin); level-2 SOS cannot decide
(feasible). New Theorem P13 (exact LP certificate, reviewed): orthogonal subspace representations of G13 in R^D have
sum of dimensions <= (169/42) D; hence H has NO realisation on a sphere of radius <= 1/sqrt2 (in particular none on its
circumsphere). Non-spherical realisations: open, parked with a precise reduction (section 5 of notes.md).

## Claims with status
1. H is 10-critical, chi = 10, alpha = 4, omega = 6 — PROVED (exact; out/comb_cert_m02.json, code/comb_verify.py; reviewer
   COMPLETE 01:31 UTC). Same for the variant with the two reduced blocks adjacent (out/g13k3_m01.jsonl; SAT checks).
2. Screens passed — PROVED/CERTIFIED: RV_8 (Lemma RV) integer certificate, all edge cosines <= -0.13 (out/rv8_cert_m02.json,
   code/rv_verify.py); theta(H-bar) <= 8 by an exact dual SDP point, hence every signed Hoffman ratio <= 8 (Lemma V+ needs
   <= 9; out/theta_cert_m02.json); Lambda (A)-(E) no violation; iota = 8; KP vacuous (no K8); Theorem C / Lemma K
   inapplicable (no K8; m = 3 fails m > k(D - 2m)); Stiefel-Whitney height <= 4 (w^5 = 0; Lemma T test silent; an upper
   bound on the index itself was not computed). Reviewer COMPLETE.
3. Theorem P13 — PROVED (computer-assisted, exact rational LP certificate + independent verifier; reviewer: sound):
   for subspaces Y_v of R^D, v in Z13, with Y_v orthogonal to Y_w whenever w - v in {+-1, +-5}:
   sum_v dim Y_v <= (169/42) D  (<= 4D for D <= 41). Method: dimension polymatroid (Shannon inequalities) + additivity
   of orthogonal sets, symmetrised over x -> ax + b (a in <5>). out/p13_cert.json, code/p13_cert.py, code/p13_verify.py.
   Hand proof of the special case "all dims 3, D = 9" (Theorem S13: C4 lemma + parity) — PROVED, reviewer: sound.
4. Corollary — PROVED (reviewer: sound after the wording fix "sphere of radius <= 1/sqrt2"): no finite set of diameter 1
   lying on a sphere of radius <= 1/sqrt2 in R^8 has a diameter graph receiving a homomorphism from H (lift
   z = (sqrt2 (x - o), sqrt(1 - 2 rho^2)): 37 > 36 = floor(169*9/42)). Also: orthogonal rank of H >= 10.
5. Generic orthogonal packing screen — PROVED for three bases (code/orth_cert.py + independent code/orth_verify.py,
   reviewer: sound; duplicate-index checks added): lambda(C7) = 3, lambda(G13) = 169/42, lambda(Clebsch) = 5. A blow-up
   with clique blocks s_v over G has a spherical realisation in R^d only if sum s_v <= lambda(G)(d + 1): spherical
   counting candidates over C7 (C7[K4]: 28 > 27), G13 (>= 37) and Clebsch (>= 46 block vertices) are excluded in R^8.
6. Numerical: H not realisable in R^8 (0.8199; 4,000 random + 200 homotopy starts from R^9 realisations); full G13[K3]
   fails RV_8 (0.028) and realisation (2.28); Clebsch[K3] fails RV_8 (0.54); subspace representations of G13 exist iff
   sum <= 4D in all tested cases; level-2 SOS for G13[K3]/R^8 (Z39, AWS) feasible kappa = -0.00226.
7. Negative (LP computations, float): dimension counting cannot decide the non-spherical case — Lorentzian lift (exact,
   signature (9,1)) allows sum 40.24; the affine rank (<= 9) loses additivity exactly at non-cospherical closed stars
   (block + neighbour blocks not on one sphere); full stars are essential (without them 39); a realisation must have
   such stars at >= ~11.5% of instances. A proof must use the sign constraints 0 <= 1 - |x - y|^2 on non-edges.
Predictions: P1-P5 confirmed; P6 (no general-case barrier within 6 h) confirmed after ~1.5 h of measured work (all
dimension-counting routes provably insufficient, item 7); P7 confirmed (all 4,200 starts >= 0.8199).

## Compact bridge
Not applicable: every claim is a non-existence statement for finite configurations (no splitting claim).

## Files (Borsuk/agents/crit8b/)
notes.md (full write-up); review_task1.md, review_task2.md (review prompts); code/: graphs.py, mk_sub.py, num_screens.py,
homotopy.py, crit_check.py, comb_cert.py, comb_verify.py, rv_cert.py, rv_verify.py, theta_cert.py, subrep.py, subrep2.py,
c4_ip.py, poly_lp.py, poly_lp_sym.py, p13_cert.py, p13_verify.py, orth_lp.py, orth_cert.py, orth_verify.py, hom_lp.py,
comb_lp.py, check_circ.py, copies of agents/graph (sw_index.py, iota.py, link_screen.py, circ_sos_*.py) and
agents/crit8 (kp_screen.py); out/: graphs (*.jsonl), certificates (comb_cert_m02, rv8_cert_m02, theta_cert_m02, p13_cert,
orth_cert_{c7,g13,clebsch}), numerics logs, verify_all.log (final run of all verifiers); aws/: SOS and SW logs.

## Suggested TREE / NOGO lines
- TREE D7 (n = 8, graph-first): crit8b — first KP-clean (omega 6), Catlin-escaping, non-topological 10-critical candidate
  passing every exact screen: H = G13[K3] - 2 (37 v, alpha 4; RV_8 and theta-bar <= 8 certified); realisation numerically
  impossible (0.82, 4,200 starts); spherical realisations excluded exactly (Theorem P13); non-spherical case parked.
- NOGO (proved): spherical K3/K_m-blow-up counting candidates over C7, G13 (>= 37 block vertices) and Clebsch (>= 46) are
  not diameter subgraphs of R^8 on any sphere of radius <= 1/sqrt2 — orthogonal packing LP certificates
  (lambda = 3, 169/42, 5) — agents/crit8b/.
- NOGO (parked): non-spherical realisations of H in R^8 — numerically impossible; level-2 SOS feasible; dimension counting
  provably insufficient (Lorentzian 40.24; affine rank fails at non-cospherical closed stars). Trigger: a lemma using the
  sign constraints (e.g. closed stars cospherical), or level-3 SOS.
- Tool: orthogonal packing screen for spherical candidates in any dimension (code/orth_lp.py, orth_cert.py,
  orth_verify.py): spherical diameter subgraphs of R^d lift to orthogonal representations in R^{d+1} (Lemma L).
