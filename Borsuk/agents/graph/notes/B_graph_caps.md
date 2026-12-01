# Graph-level caps for diameter graphs in ℝ^d (agent graph)

Setting: X = (v_1..v_N) ⊂ ℝ^d, all distances ≤ 1; G = pairs at distance exactly 1 (the diameter graph when diam X = 1).
A graph H is a *diameter subgraph in ℝ^d* if H ⊆ G for such an X (vertices ↦ points, edges ↦ unit pairs). The *diameter
dimension* ddim(H) is the least such d. Borsuk (finite) in ℝ^d ⟺ every H with ddim(H) ≤ d has χ(H) ≤ d + 1.

## Cap 1 — topology (agent n8, Lemma T; reused, not re-proved)
Borsuk/agents/n8/lemma_T.md: ind B₀(H) ≤ d and ind Hom(K₂, H) ≤ d − 1 for every diameter subgraph in ℝ^d; so the
Lovász / box-complex / Hom(K₂,·) bounds never certify χ ≥ d + 2. Consequences for this node:
- ddim(H) ≥ ind B₀(H) for every graph H. Kneser KG(m,k), Schrijver SG(m,k): ddim ≥ m − 2k + 1 = χ − 1, and R069
  realised SG(m,k) in dimension χ − 1 numerically: ddim(SG) = χ − 1 exactly (modulo exact realisation), so Schrijver graphs
  are Borsuk-tight. Generalised Mycielski graphs of tight graphs, Borsuk graphs: likewise tight at best.
- Remark (scope, not a theorem): Lemma T concerns Hom(K₂,·)-type bounds. For S_m-equivariant bounds from Hom(K_m,·),
  m ≥ 3, the same barycentre argument only maps Hom(K_m, H) to the space of affinely independent m-tuples in ℝ^d, which is
  not an S_m-sphere of small index; so this argument gives no cap for them. We know of no finite graph where such bounds
  beat the K₂ bound, and they are not a known source of counterexamples.

## Cap 2 — semidefinite (Lemma V, this node)
Status: **proved** — reviewer 1 (2026-12-01, ~22:50 UTC): lemma correct, conventions/qualifications requested (applied);
reviewer 2 (fresh, ~22:55 UTC): COMPLETE, no gaps. N = |V(H)| throughout.
Conventions: d ≥ 1, N ≥ 1, H simple with at least one edge (edgeless H is trivially 1-colourable). B ≥ 0 means entrywise.
**Lemma V.** If H is a diameter subgraph in ℝ^d, its vector chromatic number χ_v(H) (Karger–Motwani–Sudan:
least t ≥ 2 with unit vectors u_i, ⟨u_i, u_j⟩ ≤ −1/(t−1) on edges) is at most d + 1.
Proof. By Jung's theorem the points lie in a ball B(c, R) with R² = d/(2(d+1)) (any finite set of diameter ≤ 1). Put
u_i = (v_i − c, √(R² − |v_i − c|²)·e_i)/R ∈ ℝ^d ⊕ ℝ^N (e_i orthonormal): unit vectors. For an edge ij,
⟨u_i, u_j⟩ = ⟨v_i − c, v_j − c⟩/R² = (|v_i − c|² + |v_j − c|² − 1)/(2R²) ≤ (2R² − 1)/(2R²) = −1/d. ∎
Consequences.
- Schrijver's ϑ′(H̄) = χ_v(H) ≤ d + 1 (H with an edge): the lower bound χ ≥ ϑ′(H̄) never certifies χ ≥ d + 2. (This is
  Schrijver's ϑ′, not Lovász's ϑ; for ϑ(H̄) see the spherical case below.)
- Weighted Hoffman bound: for every symmetric B ≥ 0 (entrywise), B ≠ 0, with zero diagonal and B_ij = 0 off E(H):
  λ_max(B) ≤ d·|λ_min(B)|, i.e. the certificate χ(H) ≥ 1 + λ_max(B)/|λ_min(B)| never exceeds d + 1.
  Proof: x = Perron vector of B (x ≥ 0, |x| = 1, Bx = λ_max x), U = Gram(u_i), U′ = diag(x) U diag(x) ⪰ 0, tr U′ = 1:
  0 ≤ ⟨B − λ_min I, U′⟩ = Σ B_ij x_i x_j U_ij − λ_min ≤ −λ_max/d − λ_min (as U_ij ≤ −1/d on edges, B, x ≥ 0). ∎
  Examples (necessary conditions only): K_{d+2} (ratio d + 1 > d) is excluded; Paley(q) (q ≡ 1 mod 4 a prime power,
  λ_max = (q−1)/2, λ_min = −(√q+1)/2, ratio √q − 1) needs d ≥ ⌈√q − 1⌉.
- Spherical sets (X on a sphere about c of radius ρ ≤ R): w_i = (v_i − c, √(R² − ρ²))/R (one shared extra coordinate)
  are unit vectors with ⟨w_i, w_j⟩ = 1 − 1/(2R²) = −1/d on every edge, so the strict vector chromatic number, i.e.
  Lovász ϑ(H̄), is ≤ d + 1. If moreover H is vertex-transitive (a group acting transitively and preserving H), then
  ϑ(H) = N/ϑ(H̄) ≥ N/(d + 1); a counting certificate N/α(H) > d + 1 therefore needs α(H) < N/(d+1) ≤ ϑ(H), i.e. it can
  come from ϑ only through integer rounding (⌊ϑ(H)⌋ < N/(d+1)), never from the unrounded ratio N/ϑ(H).

## Cap 3 — Lorentzian rank (Theorem 1.6 of Yi, Zenodo 23645265; and Theorem A)
M = (1 − |v_i − v_j|²) has M_ii = 1, M = 0 on unit pairs, 0 ≤ M ≤ 1, at most one negative and at most d + 1 positive
eigenvalues, rank ≤ d + 2 (≤ d + 1 if M ⪰ 0). Yi: N² ≤ (d + 1) tr M², i.e. the complement of H has
≥ N(N − d − 1)/(2(d + 1)) edges (Turán density for K_{d+2}-free graphs).
Theorem A (notes/A_alpha2.md): if α(H) ≤ 2 then N ≤ 2d + 2 and χ ≤ d + 1 (complements of triangle-free graphs are never
counterexamples; e.g. the complement of the cyclic (3,5)-Ramsey graph on 13 vertices (χ = 7) has ddim ≥ 6).

## Cap 4 — cliques (literature + elementary)
- At most one K_{d+1} (Schur–Perles–Martini–Kupitz 2003). Short proof: a K_{d+1} has circumradius R = Jung's bound, so the
  unique minimal enclosing ball of X is its circumball; any second K_{d+1} has the same circumcentre c, and its vertices w
  satisfy ⟨w, u_i⟩ ≥ −1/d for all vertices u_i of the first (as unit vectors from c), i.e. w ∈ conv{u_i}, so w is a vertex.
- Any two K_d share ≥ d − 2 vertices; at most N copies of K_d (Kupavskii–Polyanskii, arXiv:1402.3694). Hence 3 vertices of
  any K_d meet every K_d. A vertex-transitive diameter graph with N ≥ d²/(d − 2) vertices (N ≥ 9 for d = 5, 6; N ≥ d + 3
  for d ≥ 7) is K_d-free: for the orbit F of a K_d A under a transitive group, Σ_{B∈F} |A ∩ B| = d²|F|/N, while pairwise
  intersections ≥ d − 2 give ≥ d + (|F| − 1)(d − 2), so |F|(d²/N − d + 2) ≥ 2 > 0.
- Sets containing a K_{d+1} split into d + 1 parts for d ≤ 7 (orchestrator, code/simplex_cells.py, numerical: nearest-vertex
  cells 0.911, 0.950, 0.974 for d = 5, 6, 7).

## D11 (colour-forcing gadgets) — reduction
In an (d+1)-colouring, the only rigid colour-forcing pieces built from cliques are K_{d+1} (rainbow) and pairs of K_{d+1}
sharing d vertices (apexes forced equal). The latter is impossible (two apexes at distance 2·√((d+1)/(2d)) > 1), and even
one K_{d+1} is excluded from counterexamples (above). A general gadget (H, a, b) forcing c(a) = c(b) in every
(d+1)-colouring is the same as H + ab having χ ≥ d + 2; realising H with |ab| < 1 is a "near-counterexample". Moser-type
gluing (rotate a copy about a, so that b and its image are at distance 1) needs both copies inside one set of diameter 1;
if the gadget has a unit pair through a, the rotation moves that partner by an angle ≤ 60° (necessary, not sufficient). So
gadget constructions give no shortcut: D11 reduces to
finding (d+2)-critical H with an edge e such that H − e is a diameter subgraph — i.e. to the main problem.

## Route 1 of the brief, family by family (status)
| family | why it fails / status | label |
|---|---|---|
| Kneser KG(m,k), Schrijver SG(m,k), generalised Mycielski, Borsuk graphs | topologically tight ⇒ dimension ≥ χ − 1 (Lemma T); realised in χ − 1 (R069) | proved |
| edge-critical subgraphs of SG(m,k), KG(m,k) (Lemma T does not apply automatically: a χ-critical subgraph may lose tightness) | Kaiser–Stehlík's edge-critical G_n ⊆ SG(n,2) is tight (homomorphism M(G_{n−1}) → G_n); random greedy edge-critical subgraphs of SG(8,2), KG(8,2) in ℝ⁴ and SG(9,2) in ℝ⁵: penalty 0.67–0.86 (out/critsub_*.jsonl) | numerical |
| Hajós/Ore sums of complete graphs | contain K_{d+2} − e = two K_{d+1} sharing d vertices: apexes 2√((d+1)/(2d)) > 1 apart | proved |
| complements of triangle-free graphs (Ramsey-type, odd antiholes, cyclic (3,5)-Ramsey complement on 13 vertices) | Theorem A | proved |
| strongly regular graphs / two-distance sets | Hoffman-type χ certificates ≤ d + 1 (Lemma V); two-distance sets in ℝ^d, d ≤ 7: no counterexample (D. Radchenko, reported in Musin arXiv:2511.03668, not independently checked); E6/E7 orbits (Schläfli 27, Gosset 56) are Weyl orbits (Q4: NONE) | proved (certificates) / literature / computational |
| SRG counting route (Bondarenko type, α(G) = ω(Γ)) with ω(Γ) = 3 | needs N > 3(f + 1) for the positive-eigenvalue multiplicity f; known K₄-free SRGs (λ = 1: (9,4,1,2), (15,6,1,3), (27,10,1,5), (81,20,1,6), (243,22,1,2)) all have N ≤ 3(f + 1) | checked |
| Johnson/Hamming-scheme graphs J(m,k,T), Hamming distance graphs | S_m- (S_q ≀ S_m-)equivariant realisations in ℝ^{≤7} use the standard representation only (m ≥ 8): A_{m−1}/B_m Weyl orbits, covered by Q4 (NONE); vertex-transitive diameter graphs on ≥ d²/(d−2) vertices are K_d-free | proved (structure) + computational (Q4) |
| circulant counting graphs Cay(ℤ_N, S), ω ≤ 4, α ≤ 3, χ ≥ 7 (d = 5, N = 19–24; 44 graphs) | no cyclic-orbit realisation (exact LP over all frequency sets), penalty ≥ 0.73 | certified (cyclic) / numerical (general) |
| counting route with α ≤ k − 1 (k-diametral configurations) | k = 3: Theorem A; k = 4, 5, d = 4–7: searches (notes/C_counting_route.md) | proved (k = 3) / numerical |

## What a counterexample's diameter graph must be (n = 5, 6, 7)
χ ≥ n + 2, but: χ − 1 > ind B₀ (topologically loose), χ_v ≤ n + 1 (SDP-loose), α ≥ 3, K_{n+1}-free (numerically), K_n's
pairwise sharing ≥ n − 2, and not a join reducible to lower-dimensional spherical cases (R001 L1). The only known mechanisms
beyond these caps are counting (α small relative to N; Kahn–Kalai, Bondarenko: dimension ≥ 64) and equality-case
topology (OpenAI ℝP³ ⊂ ℝ⁹; n8 T3).
