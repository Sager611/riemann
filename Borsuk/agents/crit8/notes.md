# a research track notes: C7[K4] in R^8, radial vector colourings (agent a research track, 2026-12-02)

## 1. Candidate C7[K4] (Catlin-type lexicographic blow-up)
G = C7[K4]: blocks B_0..B_6 (4 vertices each), complete inside blocks and between cyclically consecutive blocks.
As a circulant: G = Cay(Z28, +-{1,6,7,8,13,14}) (Z28 = Z7 x Z4; k ~ (k mod 7, k mod 4)).
- 28 vertices, degree 11, alpha = 3 (independent sets take <= 1 vertex per block of an independent set of C7), omega = 8 (two consecutive blocks).
- chi = 10: chi >= 28/3 > 9 (counting); 10 colours: the 4-fold colouring of C7 with 10 colours exists (chi_4(C7) = ceil(28/3) = 10, standard).
- Why chi >= 10 is NOT topological: chi_f(G) = 28/3 and the obstruction is pure counting; G - v is 9-colourable.
- K9-free (Theorem B not applicable), alpha >= 3 (Theorem A not applicable); theta(G-bar) = 4 theta(C7-bar) = 4(1 + sec(pi/7)) = 8.4397 <= 9 (Lemma V+ passes, but forces r >= 0.44076, i.e. near-Jung circumradius).
- Exact checks (to be run): chi = 10 (DRAT), 10-criticality, Lambda/Lambda', iota, SW heights: see STATUS.

Family: C_{2k+1}[K_m] in R^{2m}: chi = ceil((2k+1)m/k) >= 2m + 2 for k = 3, m >= 4. In R^{2m-1} they contain K_{d+1} (Theorem B). C7[K4] is the
smallest member with omega <= d = 8.

## 2. Structure of a realisation (proved, elementary)
Join lemma: if A, B are point sets with all cross distances 1, then (a - a').(b - b') = 0, so dir(aff A) is orthogonal to dir(aff B),
A and B are cospherical with centres c_A, c_B, c_A - c_B orthogonal to both direction spaces and r_A^2 + r_B^2 + |c_A - c_B|^2 = 1.
For C7[K4]: blocks are regular unit tetrahedra (centre c_i, 3-dim direction space U_i, r^2 = 3/8); U_i orthogonal to U_{i+1};
e_i = c_{i+1} - c_i orthogonal to U_i + U_{i+1}, |e_i| = 1/2; non-adjacent blocks: |c_i - c_j| <= 1/2 (average of the 16 squared
distances is |c_i - c_j|^2 + 3/4 <= 1). Jung (R^2 <= 4/9) and the 8-vertex average give |o - (c_i + c_{i+1})/2| <= 1/12 for the circumcentre o.

## 3. Lemma RV (radial vector colouring) — PROVED (elementary)
Statement. Let x: V(H) -> R^d be a realisation of a graph H with |x_u - x_v| = 1 on edges and |x_u - x_v| <= 1 for all pairs
(coincidences allowed), every vertex of H non-isolated, and let o, R be the centre and radius of the smallest ball containing
x(V). Then a_u = (x_u - o)/|x_u - o| are well-defined unit vectors in R^d with
   <a_u, a_v> <= -(1 - 2R^2)/(2R^2) <= -1/d  for every edge uv.
Proof. Jung: R^2 <= d/(2(d+1)) < 1/2. If x_u = o then a neighbour v has |x_v - o| = 1 > R, impossible; so x_u != o.
For an edge, with s = |x_u - o|^2, t = |x_v - o|^2 in (0, R^2]: 1 = s + t - 2<x_u - o, x_v - o>, so
cos = (s + t - 1)/(2 sqrt(st)) =: f(s,t). df/ds = sqrt(t/s)(s - t + 1)/(4st) > 0 because |s - t| < 1; symmetric in t. Hence
f(s,t) <= f(R^2, R^2) = 1 - 1/(2R^2) <= 1 - (d+1)/d = -1/d. QED
Consequence (necessary condition, "rank-d vector colouring with threshold 1/d", VC_d): a diameter subgraph of R^d has unit vectors
in R^d (not R^{d+N} as in Lemma V) with <a_u, a_v> <= -1/d on all edges. Every (d+1)-colourable graph satisfies VC_d (regular simplex),
so VC_d can only fail for chi >= d + 2. K_{d+2} fails VC_d (|sum|^2 < 0). Lifted form: b_u = (sqrt(d/(d+1)) a_u, 1/sqrt(d+1)) are unit
vectors in R^{d+1} with <b_u, b_v> <= 0 on edges and the common handle value <b_u, e_{d+1}> = 1/sqrt(d+1).

## 4. Numerical screens (code/veccol_any.py, veccol_rank.py; best penalty sum_edges max(<a_u,a_v> + 1/d, 0)^2, 12-30 starts)
| graph | d | chi | VC_d penalty | note |
|---|---|---|---|---|
| C7[K4] | 8 | 10 | 0.01261 (30/30 same; best max edge ip -0.1055) | candidate (this node) |
| C7[K4] | 9 | 10 | 0 | control |
| C7[K2] | 3 / 4 | 5 | 0.361 / 0 | control (Borsuk true in R^3) |
| C7[K3] | 5 / 6 | 7 | 0.316 / 0 | control |
| C9[K4] | 8 | 9 | 0 | control (9-colourable) |
| Paley(17) | 4 / 5 | 6 | 0.538 / 0 | Theorem P (proved) |
| Gamma19 | 5 | 7 | 0.0877 | Theorem Gamma (proved) |
| Paley(29) | 6 / 7 | 8 | 0.142 / 0 | graph agent's OPEN target (level-2 geometric SOS feasible) / realisable |
| Paley(37) | 7 / 8 | 10 | 1.09 / 0.0417 | OPEN target R^7; n = 8 counting candidate |
| Paley(41) | 7 / 8 | 9 | 1.24 / 0 | OPEN target R^7 / 9-colourable |
| Paley(53), Paley(61) | 8 | 11, 13 | 2.77, 7.90 | n = 8 counting candidates |
| C22_2, C22_4, C23b | 6 | 8 | 0.053, 0.046, 0.243 | graph agent's OPEN R^6 survivors |
So VC_d (Lemma RV) excludes, numerically, every open circulant counting target of agents/graph and the n = 8 Paley candidates.
Exactness: needs certificates (section 5).

## 5. Certificates and their limits
- Level-2 SOS, geometric formulation (agents/graph circ_sos_sym.py, Z28): C7[K4]/R^8 FEASIBLE (kappa = -0.0011), same as R^9.
  Prediction P2 (theta-law, theta-bar 8.44 > 8) FALSIFIED.
- Level-2 SOS for VC_d (code/vc_sos_sym.py; rounding code/vc_sos_cert.py; independent verifier code/vc_sos_verify.py):
  certified C7[K2]/R^3 (kappa = 507969/1891982, both programs); C7[K3]/R^5 kappa 0.169 (solver);
  C7[K4]/R^8 FEASIBLE (kappa = -0.0069; with Sherali-Adams edge products -0.0066). Prediction P3 FALSIFIED.
- Level-2 cannot certify even the exact Kneser chain here: unit vectors in R^9 orthogonal on all edges of C7[K4] (infeasible by
  the chain argument below) is level-2 FEASIBLE (kappa = -0.0061). So degree-4 certificates are too weak for C7[K4]; it needs the
  rank (determinantal) argument.

## 6. Kneser chains (proved)
(K) If V_0..V_{2k} are m-dim subspaces of a Euclidean R^D with V_i orthogonal to V_{i+1} (indices mod n = 2k+1) then
D >= nm/k (= 2m + m/k). Proof: V_{i}, V_{i+2} lie in V_{i+1}^perp (dim D - m), so dim(V_i cap V_{i+2}) >= 3m - D; inductively
dim(V_0 cap V_2 cap ... cap V_{2j}) >= m - j(D - 2m); for j = k this is > 0 when D < nm/k, but V_{2k} = V_{-1} is orthogonal to V_0.
Applications (C7[K4], m = 4, k = 3: needs D >= 28/3, i.e. D >= 10):
- Spherical realisations (all points on a sphere of radius rho <= 1/sqrt2 about o): z_u = (sqrt2 (x_u - o), sqrt(1 - 2rho^2)) are
  orthonormal on cliques, so the block spans are 4-dim, consecutive-orthogonal subspaces of R^{d+1}; hence d >= 9. PROVED.
- Equidistant-centre realisations (a point o with all four vertices of each block equidistant from o, distances r_i with
  r_i^2 < 1/2): w_i = (c_i - o, beta_i) with beta_i beta_{i+1} = (1/4 - rho_i^2 - rho_{i+1}^2)/2 > 0 (solvable on the odd cycle by logs)
  makes U_i + R w_i consecutive-orthogonal 4-dim subspaces of R^9: contradiction in R^8. PROVED.
- VC_8 with all edge inner products exactly -1/8: lifted vectors are orthonormal on cliques in R^9: contradiction. PROVED.
- The same chain proves VC_3 fails for C7[K2] and VC_5 fails for C7[K3] (K_{d+1} rigidity forces exact -1/d on every edge).
The general (non-spherical, coincident) case is CLOSED by Theorem C (theorem_C.md): robust version of (K) (Lemma K, sharp constant
sin(pi/(2n))) + the spherical lift with slack budget 1/18 per K8 (consecutive cosine <= 2/15 < sin(pi/14)).

## 7. Relation to Kupavskii–Polyanskii (honest scope)
Kupavskii–Polyanskii (arXiv:1402.3694) confirm the Moric–Pach conjecture: two unit regular simplices on d vertices in R^d whose
union has diameter 1 share >= d - 2 vertices. Consecutive K8's of C7[K4] share 4 < 6, so INJECTIVE realisations of C7[K4] in R^8
are excluded by that theorem. The graph screens (Lambda, Lambda', iota) do not test it: code/kp_screen.py does (C7[K4]: violation).
Theorem C adds: homomorphic images (coincidences), an elementary self-contained proof, and Lemma K (not found in the literature).
Consequences of KP for blow-ups: G[K4] injective in R^8 forces G to be a matching (two edges at a vertex give K8's sharing 4).
KP also gives a SECOND PROOF of Theorem C with coincidences: the block images of C7[K4] form 8-sets pairwise sharing >= 6, which
(finite check, kissat + drat-trim VERIFIED for union sizes 11..20; code/kp_comb.py, out/kp_comb_c7.log) forces <= 10 points in all,
so chi <= 9 (no K10 in R^8). For odd cycles of length >= 9 this combinatorial route allows 11 points (SAT), so it does not extend.

## 8. Paley candidates in R^8 (counting; chi(P37) = 10, chi(P53) = 11, chi(P61) = 13, chi(P73) = 15)
- P61: NOT a diameter subgraph of R^8 — CERTIFIED (graph agent's reviewed Gamma-reduced pipeline, unchanged code; kappa = 836433/4649345;
  circ_sos_cert.py CERTIFIED and the independent circ_sos_verify.py 'CERTIFIED: no realisation', 1,790,778 monomials;
  out/gamcert_p61_d8.json.gz, out/cert_gam_p61_d8.out, out/verify_gam_p61_d8.out). Prediction P4 (theta-law: feasible since sqrt61 < 8) FALSIFIED.
- P73: Theorem Q (graph agent).
- P37, P53: level-2 FEASIBLE (geometric kappa -0.0021, -0.0020; VC Gamma-reduced P37 -0.27); numerically non-realisable
  (VC penalties 0.0417, 2.77; graph agent's realisation penalty for P37/R^8 0.829). Open.
- VC level 2 (Gamma-reduced, code/vc_sos_gamma.py) certifies P17/R^4 (kappa = 1756629/8235020, both programs; second proof of
  Theorem P) but not P29/R^6 (-0.088), P37/R^7 (-0.068), P37/R^8 (-0.27): Lemma RV needs a rank argument, not degree 4.

