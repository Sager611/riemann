WORKING
UTC: 2026-12-02 00:47
Refocus (orchestrator 00:15 review): non-topological, simplex-free critical graphs; rank-constrained Euclidean-distance feasibility with exact certificates; explicit target lemmas, no catalogues.

## Target lemmas (explicit)
- Λ (link lemma, exact, local) — PROVED (reviewer COMPLETE ~00:40 UTC; notes/D_link_lemma.md, code/link_screen.py): links of j-cliques lie on S^(n−j) of radius sqrt((j+1)/(2j)) > 1/sqrt2; j = n: |L| <= 1; j = n−1: <= 1 edge; j = n−2: pseudoforest; j = n−3: (2,2)-sparse, chi <= 4, odd cycles meet; any j: alpha <= 2 subsets have chi <= n − j + 1. Exact exclusions in R^4: all 18 random edge-critical subgraphs of SG(8,2)/KG(8,2), M(K5), Hajós(K6,K6), and the H4:01 63-vector 6-chromatic core (two K4 sharing one vertex; checked in Z[phi]). Weak for n >= 5 (vertex links can be Lenz configurations on S^4).
- K4 (open, independence beyond index methods): alpha(G) <= 3 ⇒ chi(G) <= pos(J − D) <= d + 1. Status: OPEN, recorded with reductions and obstacles (notes/E_K4_open.md); stopping trigger P3 applied (no proof route in the time box); numerical falsification kd1 running.
## Falsifiable predictions and stopping triggers (written before compute)
- P1 (Λ as exact certificate): Λ excludes all 44 d = 5 circulant counting candidates, >= 90% of the 325 d = 6 ones, and all tested edge-critical Kneser/Schrijver subgraphs in dimension chi − 2. STOP the local-condition line (report it as weak) if Λ excludes < 50% of the d = 5/6 candidates. OUTCOME: refuted for circulants (0/44, 0/325) ⇒ local line stopped for counting candidates; confirmed in R^4 (18/18 Kneser/Schrijver edge-critical subgraphs) but not in R^5 (0/6 SG(9,2) subgraphs).
- P2 (counting route, AWS kd1, ends ~02:20 UTC): no k-diametral configuration with (k−1)(d+1)+1 points for k = 4, 5, d = 4–7 (multiset best penalty stays >= 0.9). No compute expansion unless some run reaches penalty < 1e−3; then exact reconstruction instead.
- P3 (K4): if no proof route for the spherical (PSD, non-negative inner products) case appears within 3 h of work, record K4 as open with the reduction and stop.

## Proved so far (fresh reviewer COMPLETE)
- Theorem A (notes/A_alpha2.md): alpha(G) <= 2 ⇒ chi(G) <= d + 1, |X| <= 2d + 2 (audit of R070: OK). Theorem A′ (chi <= pos(J − D)): interlacing lines added per the audit; fresh reviewer COMPLETE (~00:50 UTC).
- Lemma V (notes/B_graph_caps.md): chi_v <= d + 1; weighted Hoffman <= d + 1. Superseded by the audit's Lemma V+ (agents/simplex8/audit.md §2): theta(H-bar) and every signed Hoffman ratio <= 1/(1 − 2r) <= d + 1 for every finite X.
- Clique/D11 facts (B_graph_caps.md, reviewer ~00:10: correct after fixes; Ore claim withdrawn).
## Numerical so far
- circulant counting candidates d = 5 (44): no cyclic realisation, penalty >= 0.73; d = 6 (325): realisability test running.
- edge-critical subgraphs of SG(8,2), KG(8,2), SG(10,3) (R^4), SG(9,2) (R^5): penalty 0.67–0.86.
- H4:01 6-chromatic 63-vector core in R^4: penalty 3.0 (30 starts).
- k-diametral d = 4, 5 (k = 4) local: best penalty = 1 (trivial basin); AWS kd1 running.
Files: notes/A_alpha2.md, notes/B_graph_caps.md, notes/C_counting_route.md, LEDGER.md, code/, out/, aws/.
Next: write Λ with proof, implement code/link_screen.py, run it on the existing candidates (P1), reviewer on Λ.
