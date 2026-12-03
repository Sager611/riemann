# Theorem C — C7[K4] is not a diameter subgraph of R^8 (agent crit8, 2026-12-02)

Status: PROVED. Reviewer 1 (fresh, 2026-12-02 ~22:25 UTC): Theorem C no gap; GAPS only in a corollary (chi_f parenthetical, removed).
Reviewer 2 (fresh, ~22:33 UTC): Theorem C sound; GAPS only in wording ((B) equality, family chromatic formula, scope of the SOS claim), fixed.
Novelty (scout, arXiv only, ~22:33 UTC): NOT FOUND for C7[K4] in R^8 or for Lemma K (closest: arXiv:2005.04542, arXiv:1507.04230).
Earlier: proof written (elementary); sanity checks code/thmC_check.py (out/thmC_check.json: sin(pi/14) > 2/15 in interval arithmetic;
random block-bound worst 0.1185 <= 2/15; Lemma Z identity) and code/kneser_robust.py (numerical min-max of Lemma K = 0.222523 for
(m, D) = (4, 9), (3, 6), (2, 4): the constant sin(pi/14) is attained); fresh reviewer: pending (STATUS.md).

## Statement
**Theorem C.** Let G = C7[K4]: vertex set B_0 ∪ ... ∪ B_6 (indices mod 7), |B_i| = 4, uv an edge iff u, v lie in the same
block or in cyclically consecutive blocks. There is no map x: V(G) -> R^8 with |x_u - x_v| = 1 for every edge uv and
|x_u - x_v| <= 1 for every pair (coincident points allowed). In particular no finite X ⊂ R^8 of diameter 1 has a diameter
graph containing C7[K4] (as a subgraph, homomorphic preimages included).

Context: chi(C7[K4]) = 10 (alpha = 3, 28 > 27), it is 10-critical, K9-free, alpha >= 3, theta(G-bar) = 8.44 <= 9, passes Lambda,
Lambda', the rank screen (iota = 8) and the Stiefel–Whitney test (w^7 = 0, height 6): every previously known barrier is
silent on it. Theorem C closes it.

## Ingredients
**Lemma K (robust Kneser chain).** Let k >= 1, n = 2k + 1 and let Y_0, ..., Y_{n-1} be m-dimensional subspaces of a Euclidean space
R^D (indices mod n) with m > k (D - 2m). If ||P_{Y_i} P_{Y_{i+1}}|| <= sin(psi) for all i, with 0 <= psi < pi/2, then
psi >= pi/(2n). (P_Y = orthogonal projection; the norm is the operator norm = cosine of the smallest principal angle.)
Under the dimension hypothesis the constant is sharp whenever D >= 2m: Y_i = l_i ⊗ R^m in R^2 ⊗ R^m ⊂ R^D, l_i the line at angle
i·k·pi/n (consecutive cosines |cos(k pi/n)| = sin(pi/(2n)), also across the wrap-around).

Proof. Write s = sin(psi), angles between nonzero vectors are spherical distances (triangle inequality).
(A) For nonzero a ∈ Y_i, b ∈ Y_{i+1}: |<a,b>| = |<a, P_{Y_i} P_{Y_{i+1}} b>| <= s|a||b|, so angle(a,b) >= pi/2 - psi.
(B) Let W = Y_{i+1}^perp. For nonzero a ∈ Y_i ∪ Y_{i+2}: |P_{Y_{i+1}} a| <= s|a|, since ||P_{Y_{i+1}} P_{Y_i}|| = ||(P_{Y_i} P_{Y_{i+1}})^T|| <= s
and ||P_{Y_{i+1}} P_{Y_{i+2}}|| <= s (both are consecutive pairs);
so |P_W a| >= cos(psi)|a| > 0 and angle(a, P_W a) = arccos(|P_W a|/|a|) <= psi.
(T) Transport. dim W = D - m. By (B), P_W is injective on Y_i and on Y_{i+2}; the images are m-dimensional, so they meet in
dimension >= 2m - (D - m) = 3m - D. Let A_i ⊂ Y_i be the preimage of this intersection and phi_i: A_i -> Y_{i+2},
phi_i(a) = (P_W|Y_{i+2})^{-1}(P_W a): a linear injection with angle(a, phi_i(a)) <= angle(a, P_W a) + angle(P_W a, phi_i(a)) <= 2 psi.
codim of A_i in Y_i is <= m - (3m - D) = D - 2m.
(C) Chain. Put S_0 = Y_0, F_0 = id. For j = 1..k: S_j = {a ∈ S_{j-1} : F_{j-1}(a) ∈ A_{2j-2}}, F_j = phi_{2j-2} ∘ F_{j-1} on S_j.
Each step loses at most D - 2m dimensions (F_{j-1} is injective into Y_{2j-2}, where A_{2j-2} has codimension <= D - 2m), so
dim S_k >= m - k(D - 2m) >= 1, and for a ∈ S_k nonzero, e = F_k(a) ∈ Y_{2k} = Y_{n-1} is nonzero with angle(a, e) <= 2k psi.
But Y_{n-1} and Y_0 are consecutive, so by (A) angle(a, e) >= pi/2 - psi. Hence (2k + 1) psi >= pi/2. ∎
(For n = 7, m = 4, D = 9: m - k(D - 2m) = 4 - 3 = 1 and psi >= pi/14, i.e. max_i ||P_{Y_i}P_{Y_{i+1}}|| >= sin(pi/14) = 0.222520...)

**Lemma Z (spherical lift with defect).** Let x_1..x_N ∈ R^d, o ∈ R^d, R^2 <= 1/2, eps_u = R^2 - |x_u - o|^2, and
z_u = (sqrt2 (x_u - o), sqrt(1 - 2R^2)) ∈ R^{d+1}. Then <z_u, z_v> = 1 - |x_u - x_v|^2 - eps_u - eps_v.
Proof. 2<x_u - o, x_v - o> = |x_u - o|^2 + |x_v - o|^2 - |x_u - x_v|^2 = 2R^2 - eps_u - eps_v - |x_u - x_v|^2; add 1 - 2R^2. ∎

## Proof of Theorem C
Suppose x exists. X = x(V) has diameter 1 (edges have length 1, all pairs <= 1). Let o, R be the centre and radius of its
smallest enclosing ball. Jung's theorem in R^8: R^2 <= 8/(2·9) = 4/9 < 1/2. Put eps_u = R^2 - |x_u - o|^2 >= 0.
(1) Slack budget. For each i, K^(i) = B_i ∪ B_{i+1} is a set of 8 points with all mutual distances 1, i.e. a regular unit
7-simplex with centroid g_i and circumradius^2 7/16. Hence sum_{u ∈ K^(i)} |x_u - o|^2 = 8·7/16 + 8|g_i - o|^2 >= 7/2 and
   e_i + e_{i+1} := sum_{u ∈ K^(i)} eps_u <= 8R^2 - 7/2 <= 32/9 - 7/2 = 1/18,   where e_i = sum_{u ∈ B_i} eps_u >= 0.
(2) Lift. With z_u as in Lemma Z (d = 8, so z_u ∈ R^9) and Z = Gram(z): on a clique M_uv := 1 - |x_u - x_v|^2 is 1 on the
diagonal and 0 off it, so for the 4 x 4 blocks
   Z[B_i, B_i] = I - eps_i 1^T - 1 eps_i^T,   Z[B_i, B_{i+1}] = -(eps_i 1^T + 1 eps_{i+1}^T),
where eps_i = (eps_u)_{u ∈ B_i} ∈ R^4_{>=0}, 1 = (1,1,1,1). The matrix a 1^T + 1 a^T has eigenvalues <a,1> ± |a||1| and 0, so
   lambda_min(Z[B_i,B_i]) = 1 - e_i - 2|eps_i| >= 1 - 3e_i >= 1 - 3/18 = 5/6   (|eps_i| <= e_i as eps_i >= 0),
   ||Z[B_i,B_{i+1}]|| <= 2|eps_i| + 2|eps_{i+1}| <= 2(e_i + e_{i+1}) <= 1/9.
So Y_i := span{z_u : u ∈ B_i} ⊂ R^9 is 4-dimensional, and with orthonormal bases Q_i = Z_i Z[B_i,B_i]^{-1/2} (Z_i = [z_u]_{u∈B_i}):
   ||P_{Y_i} P_{Y_{i+1}}|| = ||Z[B_i,B_i]^{-1/2} Z[B_i,B_{i+1}] Z[B_{i+1},B_{i+1}]^{-1/2}|| <= (1/9)/(5/6) = 2/15 < 0.1334.
(3) Lemma K with n = 7, k = 3, m = 4, D = 9 (4 > 3·1) gives max_i ||P_{Y_i} P_{Y_{i+1}}|| >= sin(pi/14). By Jordan's inequality
(sin x >= 2x/pi on [0, pi/2]) sin(pi/14) >= 1/7 > 2/15 (numerically 0.22252 > 0.13334). Contradiction. ∎

Where the hypotheses enter: edges (cliques K^(i) are regular 7-simplices; block Gram structure), non-edges only through
diam X <= 1 (Jung). Coincidences are harmless (adjacent points are distinct; no injectivity is used).

## Second proof (via Kupavskii–Polyanskii) — certified
KP (arXiv:1402.3694, confirming the Moric–Pach conjecture): two unit regular simplices on d vertices in R^d whose union has
diameter 1 share >= d - 2 vertices. Let phi: C7[K4] -> G(X) be a homomorphism into the diameter graph of a finite X ⊂ R^8, and
P_j = phi(B_j) (4 distinct points), Sigma_j = P_j ∪ P_{j+1} (8 distinct points, a unit regular 7-simplex). By KP,
|Sigma_i ∩ Sigma_j| >= 6 for all i, j; hence every Sigma_j has <= 2 points outside Sigma_0 and U = ∪ P_j has <= 20 points.
Finite check (code/kp_comb.py n = 7: 4-sets P_0..P_6, P_0 = {0,1,2,3} wlog, consecutive disjoint, pairwise |Sigma_i ∩ Sigma_j| >= 6,
every point of a V-set used): UNSAT for every V = 11..20 (kissat, DRAT verified by drat-trim; log out/kp_comb_c7.log). So
|U| <= 10, and phi maps C7[K4] into G(X)[U]: chi(C7[K4]) = 10 <= chi(G(X)[U]) <= |U| <= 10 forces G(X)[U] = K10, i.e. 10
mutually unit points in R^8 — impossible. (The same bound is SAT for n = 9: union 11 is possible, so this route does not
extend to longer odd cycles without more geometry.)

## Corollaries and scope
- (Family) For n = 2k + 1 and m >= k + 1, chi(C_n[K_m]) >= ceil(nm/k) = 2m + ceil(m/k) >= 2m + 2 (a colour class meets at most k
  blocks), so in R^{2m} it would be a Borsuk counterexample. (Equality holds: write m = qk + r; q disjoint palettes of the k-fold
  colouring of C_n by the n cyclic shifts of {0, 2, ..., 2k-2}, plus, if r > 0, an r-fold colouring of C_{2r+1} pulled back along a
  homomorphism C_n -> C_{2r+1}; reviewer 2. Only the lower bound is needed.) The same proof applies in R^{2m} (D = 2m + 1, Lemma K needs m > k) with slack budget 1/(2(2m+1)) per
  K_{2m} (Jung m/(2m+1) vs simplex (2m-1)/(4m)), |1| = sqrt(m): it excludes C_n[K_m] from R^{2m} whenever
  sqrt(m) sigma / (1 - (1 + sqrt(m)) sigma) < sin(pi/(2n)), sigma = 1/(2(2m+1)). Table: code/thmC_check.py.
- (Blow-ups) If G[K4] (each vertex of G replaced by a K4, each edge by a complete join) is a diameter subgraph of R^8, then G
  has odd girth >= 9: a triangle gives K12 (at most 9 mutually unit points in R^8); C5 gives C5[K4] (Theorem A, or Lemma K with
  k = 2: sin(pi/10) > 2/15); C7 gives C7[K4] (Theorem C). Hence a Catlin-type counterexample G[K4] in R^8 needs odd girth >= 9
  and chi_4(G) >= 10. For G[K_m], m <= 3, this odd-cycle obstruction gives nothing in R^8 (the K_{2m} are far from Jung-extremal,
  and Lemma K's dimension hypothesis fails).
- Theorem C is a robust-dimension statement: Lemma K forbids the LIFTED block spaces Y_i in R^9, hence the original realisation in
  R^8 (a 10-colouring does realise C7[K4] on a regular unit 9-simplex in R^9, with coincidences). Separate claim, numerical only
  (solver output, not part of this proof): degree-4 (level-2) SOS relaxations of the same problem are feasible (notes.md section 5),
  so Theorem C is not a low-degree SOS certificate.
