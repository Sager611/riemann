# cex4 — what a finite counterexample in ℝ⁴ must look like (status 2026-12-02 ≈04:10 UTC)

X ⊂ ℝ⁴ finite, diam X = 1, χ(G(X)) ≥ 6; WLOG G(X) contains a 6-critical subgraph H (min degree ≥ 5). r = squared circumradius.
Status labels: proved (reviewer verdict), certified, numerical.

| constraint | source | status |
|---|---|---|
| ≥ 11 points; H not a join; M(K₅) excluded | R001 L1–L4, R006 | proved |
| r ≥ 0.3 (five central simplex cones) | R002/R006 | proved |
| H is K₅-free (sets containing a unit regular simplex split) | p7cert Lemma REG | proved |
| r ≥ 0.3914 ⇒ 5 parts (contact cells); certification down to 0.384 running | p7cert | certified (0.3914) |
| r < 1/3 ⇒ G triangle-free ⇒ ≥ 32 points; r < 3/8 ⇒ K₄-free ⇒ ≥ 16 points | cex4 B1 (+ lit. minimal orders) | proved |
| vector chromatic number χ_v(G) ≤ 1/(1 − 2r) (≤ 3 for r ≤ 1/3, ≤ 4 for r ≤ 3/8, ≤ 4.31 for r ≤ 0.384); G maps to S³ with all edges at angle ≥ arccos(1 − 1/(2r)) | cex4 B6, B6′ | proved |
| fractional χ_f(G) ≤ 2π/(φ − sin φ); ≤ 5 for r ≤ 0.329784 (no counting / ϑ certificate there) | cex4 B4 | proved |
| not topologically certified: ind Hom(K₂, G) ≤ 3 (no Kneser/Schrijver/generalised-Mycielski/Borsuk-graph homomorphic preimage) | R001 L5, cex4 B2 | proved |
| common neighbourhoods of any two points induce straight-line thrackles; no Mycielskian M(G) with a non-thrackle neighbourhood in G | R001 L2, cex4 B7 | proved |
| no virtual edge: no enclosing ball B(c, R), R² ∈ (¼, ½], with p, q on its sphere at distance 1, q ∉ X, X ⊂ B(p,1) ∩ B(q,1), X \ B(m,½) ⊂ B(c,R), generic | cex4 Theorem E | proved |
| totally tight: for every contact p (no other point on the line op), F_p = S(o, √r) ∩ S(p, 1) ∩ ⋂_x B(x, 1) is finite (Corollary E1) | cex4 thmE.md | proved |
| spherical X: diametral angle θ ∈ [114.09°, 131.81°) and ssd type (sph Theorem V) | sph | proved |
| diametral directions meet every double cap |⟨u, v⟩| ≥ 0.3342 | cex4 B5 | proved (lit. input) |
| tested graph families (Paley P17, P17 − v, Hajós joins of them, Mycielskians, Kneser/Schrijver): not realisable | cex4 gf2/gf3/phistar | numerical |
| contacts-only outer bodies in R5 (five contacts, r ∈ (3/8, 0.384]) have β₅ ≤ ≈0.988 (sup at the split-apex limit r → 3/8, where β₅ ≥ 0.975) | cex4 pair_r5.md | numerical |
| β₅(Ω₅(P″)) ≥ 0.96999 for an explicit rational R5 configuration (split apex, s = 0.05) | cex4 r5_cert.py, cert_check.py | certified (DRAT) |
| type-3 crux (r = 1/3, unit equilateral contacts): β₅(Ω₃) ∈ [0.98, ≈1.002) — contacts-only rules have ≤ 0.2 % room, if any | crux, cex4 t3_crux.md | numerical |
| best known β₅ of any diameter-1 set in ℝ⁴: 0.9131 (Voronov et al., ball-like) | R004 | numerical |

Reading. Every certificate type we know is capped below 6 on ℝ⁴ diameter graphs in large parts of the band (topological
everywhere, vector colouring everywhere, fractional for r ≤ 0.3298); a counterexample must be a large (≥ 16–32 points),
"tight" (virtual-edge-free) configuration with r ∈ [0.3, 0.384) (or [0.3, 0.3914) until p7cert finishes), whose 6-chromaticity
is certified only combinatorially (SAT-type). No construction class with a predicted obstruction is known.
