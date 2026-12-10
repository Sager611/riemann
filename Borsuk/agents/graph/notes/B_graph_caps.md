# Graph-level caps for diameter graphs in ℝ^d (agent graph)

Setting: X = (v_1..v_N) ⊂ ℝ^d, all distances ≤ 1; G = pairs at distance exactly 1 (the diameter graph when diam X = 1).
A graph H is a *diameter subgraph in ℝ^d* if H ⊆ G for such an X (vertices ↦ points, edges ↦ unit pairs). The *diameter
dimension* ddim(H) is the least such d. Borsuk (finite) in ℝ^d ⟺ every H with ddim(H) ≤ d has χ(H) ≤ d + 1.

## Cap 1 — topology (agent a research track, Lemma T; reused, not re-proved)
Borsuk/agents/n8/lemma_T.md: ind B₀(H) ≤ d and ind Hom(K₂, H) ≤ d − 1 for every diameter subgraph in ℝ^d; so the
Lovász / box-complex / Hom(K₂,·) bounds never certify χ ≥ d + 2. Consequences for this node:
- ddim(H) ≥ ind B₀(H) for every graph H. Kneser KG(m,k), Schrijver SG(m,k): ddim ≥ m − 2k + 1 = χ − 1; R069 realised the
  tested SG(m,k) (k ≥ 2, χ ≥ 6) in dimension χ − 1 numerically, so those are Borsuk-tight. Generalised Mycielski graphs of
  tight seeds, Borsuk graphs: ddim ≥ χ − 1 likewise.
- Remark (scope, not a theorem): Lemma T concerns Hom(K₂,·)-type bounds. For S_m-equivariant bounds from Hom(K_m,·),
  m ≥ 3, the same barycentre argument only maps Hom(K_m, H) to the space of affinely independent m-tuples in ℝ^d, which is
  not an S_m-sphere of small index; so this argument gives no cap for them. We know of no finite graph where such bounds
  beat the K₂ bound, and they are not a known source of counterexamples.

## Cap 2 — semidefinite (Lemma V, this node; superseded in strength by Lemma V+)
**Lemma V+ (audit of R070, Borsuk/agents/simplex8/audit.md §2, fresh reviewer: no gaps; use this form).** For every finite X
of diameter ≤ 1 with squared circumradius r and every H ⊆ G(X): every signed Hoffman ratio 1 + λ_max(B)/|λ_min(B)| (B ≠ 0
symmetric, zero diagonal, supported on E(H), any signs) and Lovász ϑ(H̄) are ≤ 1/(1 − 2r) ≤ d + 1. So no ϑ- or Hoffman-type
certificate proves a counterexample, spherical or not. Lemma V below is the earlier, weaker form (ϑ′, nonnegative weights).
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
  are unit vectors with ⟨w_i, w_j⟩ = 1 − 1/(2R²) = −1/d on every edge, so ϑ(H̄) ≤ d + 1 (now for every X by Lemma V+).
  If H is vertex-transitive (a group acting transitively and preserving H), then ϑ(H) = N/ϑ(H̄) ≥ N/(d + 1) (any X, by
  Lemma V+); a counting certificate N/α(H) > d + 1 therefore needs α(H) < N/(d+1) ≤ ϑ(H), i.e. it can come from ϑ only
  through integer rounding (⌊ϑ(H)⌋ < N/(d+1)), never from the unrounded ratio N/ϑ(H).

## Cap 3 — Lorentzian rank (Theorem 1.6 of Yi, Zenodo 23645265; and Theorem A)
M = (1 − |v_i − v_j|²) has M_ii = 1, M = 0 on unit pairs, 0 ≤ M ≤ 1, at most one negative and at most d + 1 positive
eigenvalues, rank ≤ d + 2 (≤ d + 1 if M ⪰ 0). Yi: N² ≤ (d + 1) tr M², i.e. the complement of H has
≥ N(N − d − 1)/(2(d + 1)) edges (Turán density for K_{d+2}-free graphs).
Theorem A (notes/A_alpha2.md): if α(H) ≤ 2 then N ≤ 2d + 2 and χ ≤ d + 1 (complements of triangle-free graphs are never
counterexamples; e.g. the complement of the cyclic (3,5)-Ramsey graph on 13 vertices (χ = 7) has ddim ≥ 6).

## Cap 4 — cliques (literature + elementary; reviewer 2026-12-02 ~00:10 UTC: items marked "proved" correct)
Distinct points; d ≥ 3 where stated.
- At most one K_{d+1} (Schur–Perles–Martini–Kupitz 2003) — proved. A K_{d+1} has circumradius R = Jung's bound, so its
  circumball is the unique minimal enclosing ball of X; any second K_{d+1} has the same circumcentre c, and its vertices w
  satisfy ⟨w, u_i⟩ ≥ −1/d for all vertices u_i of the first (unit vectors from c), i.e. w ∈ conv{u_i}; the only unit
  vectors there are the u_i.
- Any two K_d share ≥ d − 2 vertices (Kupavskii–Polyanskii, arXiv:1402.3694; Morić–Pach conjecture) — cited. At most N
  copies of K_d (Schur's conjecture, proved in the same paper; not a consequence of the overlap bound alone) — cited.
- For d ≥ 3, any 3 vertices of a K_d meet every K_d — proved (a second K_d misses at most 2 of them).
- A vertex-transitive diameter graph (graph automorphisms suffice) on N ≥ d²/(d − 2) vertices, d ≥ 3, is K_d-free — proved:
  for the orbit F of a K_d A (t = |F|), Σ_{B∈F} |A ∩ B| = d²t/N, while ≥ d + (t − 1)(d − 2) = t(d − 2) + 2; so a K_d needs
  N < d²/(d − 2). Thresholds: N ≥ 9 (d = 5, 6), N ≥ d + 3 (d ≥ 7).
- Sets containing a K_{d+1} split into d + 1 parts for d ≤ 7 — numerical only (review, code/simplex_cells.py:
  nearest-vertex cells 0.911, 0.950, 0.974 for d = 5, 6, 7); not a proof.

## D11 (colour-forcing gadgets) — what is proved
Let q = d + 1 colours.
- Two K_{d+1} sharing d vertices (the "rhombus", which would force its two apexes to one colour) do not exist: the apexes
  over a unit K_d are at heights ±√((d+1)/(2d)), so 2√((d+1)/(2d)) > 1 apart. Hence K_{d+2} − e is never a diameter
  subgraph in ℝ^d — proved. Any graph obtained from copies of K_{d+2} by repeated Hajós sums (no further identifications)
  contains K_{d+2} − e (each Hajós step keeps an edge-disjoint copy in each operand) — proved. (Ore compositions need not
  contain K_{d+2} − e: reviewer counterexample; no claim.)
- Equality gadget ⟺ critical edge: for a q-colourable H and nonadjacent a, b, every q-colouring of H has c(a) = c(b) iff
  H + ab is not q-colourable; then a (q+1)-critical F ⊆ H + ab contains ab, and F − ab is a diameter subgraph. So a
  gadget is a realised (d+2)-critical graph minus one edge — proved. This is a gadget *candidate*, not a counterexample:
  the missing edge may stay shorter than 1, and a Moser-type gluing (a rotated copy about a, with |bb′| = 1, needing
  |ab| ≥ 1/2) must keep all cross distances ≤ 1; for a unit partner v of a the move of v is ≤ 60° (necessary only).
- Single K_{d+1} gadgets: at most one K_{d+1} exists, and sets containing one split for d ≤ 7 (numerical, above).

## Route 1 of the brief, family by family (status)
| family | why it fails / status | label |
|---|---|---|
| Kneser KG(m,k), Schrijver SG(m,k); generalised Mycielski graphs of topologically tight seeds; Borsuk graphs B(S^{n−1}, ε) for small ε | topologically tight (Lovász; Schrijver; Stiebitz 1985: the Mycielskian raises the neighbourhood-complex connectivity) ⇒ dimension ≥ χ − 1 (Lemma T); R069 realised the tested SG(m,k) in dimension χ − 1 | proved (lower bound) / numerical (R069 realisations) |
| edge-critical subgraphs of SG(m,k), KG(m,k) (a χ-critical subgraph may lose tightness, so Lemma T does not apply automatically) | Kaiser–Stehlík's edge-critical G_n ⊆ SG(n,2) stays tight (their homomorphism M(G_{n−1}) → G_n, G_5 = C_5, Stiebitz; index is monotone under homomorphisms); random greedy edge-critical subgraphs of SG(8,2) (12), KG(8,2) (6) in ℝ⁴ and SG(9,2) (6) in ℝ⁵: penalty 0.67–0.86 (out/critsub_*.jsonl) | proved (G_n) / numerical |
| pure Hajós sums of K_{d+2} | contain K_{d+2} − e | proved |
| complements of triangle-free graphs (odd antiholes, Ramsey-type, e.g. complement of the cyclic (3,5)-Ramsey graph on 13 vertices) | Theorem A (notes/A_alpha2.md) | proved |
| strongly regular graphs / two-distance sets | Hoffman-type certificates ≤ d + 1 (Lemma V); two-distance sets in ℝ^d, d ≤ 7: no counterexample (D. Radchenko, reported in Musin arXiv:2511.03668; not independently checked); E6/E7 orbits (Schläfli 27, Gosset 56) are Weyl orbits (Q4: NONE, computational) | proved (certificate cap) / literature / computational |
| SRG counting (Bondarenko type, r-eigenspace embedding: G = Γ̄, α(G) = ω(Γ)) with ω(Γ) = 3 | the counting certificate needs N > 3(f + 1); the λ = 1 SRGs (9,4,1,2), (15,6,1,3), (27,10,1,5), (81,20,1,6), (243,22,1,2) have N ≤ 3(f + 1) (f = 4, 9, 20, 60, 132) | checked (reviewer) |
| Johnson-scheme graphs J(m,k,T) | S_m-equivariant realisations in dimension ≤ 7: for m ≥ 9 only trivial ones (every nontrivial irreducible of S_m except the sign has dimension ≥ m − 1 ≥ 8); m = 8: standard representation = A₇ Weyl orbits (Q4: NONE). Non-equivariant realisations are not covered | proved (equivariant case only) |
| binary Hamming graphs / ±1-vector graphs | B_m-equivariant: Weyl orbits (Q4) and the 90° class (Q6); q-ary Hamming not analysed | computational |
| circulant counting graphs Cay(ℤ_N, S): d = 5, N = 19–24, ω ≤ 4, α ≤ 3, χ ≥ 7 (44 graphs) | no cyclic-orbit realisation (exact LP over all frequency sets; equivariant case only), penalty ≥ 0.73 for general realisations | computational (cyclic) / numerical |
| H4:01 63-vector orthogonality core (R043, χ ≥ 6 by DRAT) as a diameter subgraph in ℝ⁴ | weighted Hoffman lower bound for χ_v only 3.97 (no exclusion); random-start penalty 3.0 (30 starts; R043 had only local rigidity) | numerical |
| counting route with α ≤ k − 1 (k-diametral configurations) | k = 3: Theorem A; k = 4, 5, d = 4–7: searches (notes/C_counting_route.md) | proved (k = 3) / numerical |

## What a counterexample's diameter graph must be (n = 5, 6, 7) — dependency map
Let H be an (n+2)-critical subgraph of the diameter graph of a finite counterexample X ⊂ ℝⁿ. Then (status in brackets):
1. ind B₀(H) ≤ n, so H is topologically loose: χ(H) ≥ ind B₀(H) + 2 [proved: Lemma T, agent a research track].
2. ϑ(H̄) and every signed Hoffman ratio ≤ 1/(1 − 2r) ≤ n + 1 [proved: Lemma V+, audit; Lemma V].
3. α(H) ≥ 3, indeed every (n+2)-chromatic induced sub-configuration has α ≥ 3 [proved: Theorem A].
4. Every j-clique link satisfies Λ (A)–(E) [proved: Lemma Λ, notes/D_link_lemma.md]; in ℝ⁵–ℝ⁷ this constrains only links of
   cliques of size ≥ n − 3 (vertex links can be Lenz configurations).
5. ≤ 1 K_{n+1}, no K_{n+2} − e, K_n's pairwise share ≥ n − 2 vertices [proved / cited]; K_{n+1}-free [numerical, n ≤ 7].
Uncovered: graphs with α ≥ 3 whose chromatic number comes from counting (k-diametral configurations: numerically negative
for k = 4, 5 and d = 4–7) or from ad hoc reasons. An exact exclusion of the counting class with α = 3 needs target K4
(notes/E_K4_open.md), open. The only known mechanisms beyond these caps are counting (Kahn–Kalai, Bondarenko: dimension ≥ 64)
and equality-case topology (external ℝP³ ⊂ ℝ⁹; agent a research track, T3).
Lean obligation for any future candidate: exact coordinates → Borsuk/code/lean_cert.py (integer points; ℤ[φ], ℤ[√2] still open).
