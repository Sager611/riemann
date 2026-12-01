WORKING
2026-12-01 23:47 UTC — B1–B6 proved (reviewer verdicts recorded below); SDP screening of graph-first candidates running.
PROVED (Borsuk/agents/cex4/barriers.md; reviewer 1 2026-12-01 ≈23:30 UTC: B1, B2, B5 NO GAPS; reviewer 3 ≈23:45 UTC: B3, B4, B6 NO GAPS, OVERALL COMPLETE):
- B1 Lemma C: K_k ⊂ G(X) ⇒ r ≥ (k−1)/(2k). r < 1/3 ⇒ triangle-free (≥ 32 points, lit), r < 3/8 ⇒ K4-free (≥ 16 points, lit).
- B2 Lemma H: Z2-map Hom(K2, G(X)) → S^{d−1} (R001 L5 for homomorphisms): no graph with Hom-index ≥ d (Kneser/Schrijver/gen. Mycielski/Borsuk with χ ≥ d+2) maps into a diameter graph in R^d.
- B3 Lemma T: every graph with χ ≤ d+1 'realises' in R^d (colour classes onto a simplex) ⇒ R069's graph-first table carries nothing beyond B2; KG(8,2) realises in R^5 (R069: 'only R^7' is wrong).
- B4 Lemma F (d = 4): χ_f(G(X)) ≤ 2π/(φ − sin φ), φ = arccos(1 − 1/(2r)); χ_f ≤ 5 for r ≤ 0.329784 ⇒ no counting / Lovász-ϑ certificate of χ ≥ 6 there.
- B5 Lemma W: if all diametral directions avoid the double cap |<u,v>| ≥ 0.3342 then χ ≤ 5 (lit d5(3) ≤ 0.9425).
- B6 Lemma S: vector chromatic number χ_v(G(X)) ≤ 1/(1 − 2r) (≤ d+1 by Jung). In R^4: ≤ 2.5 (r = 0.3), 3 (1/3), 4 (3/8), ≈4.31 (0.384), 5 (2/5).
New tool (numerical SDP, exact-certifiable by duality; rsdp.py): r_SDP(H) = min squared circumradius of any diameter-1 realisation of a homomorphic image of H, any dimension; r_SDP > 2/5 ⇒ H not in R^4 (Jung); r_SDP > 0.384 ⇒ H not in a band counterexample (given P7). Values: K6 0.41667, M(K5) 0.40032 (> 2/5: independent proof of R006), Hajós(K6,K6) 0.40353 (> 2/5), C5∨C5 0.38820, P17 0.37873, P17−v 0.37511, M(Paley13) 0.36276 (K4-free, χ 6: survivor), Hajós(P17−v,P17−v) 0.37406, Hajós(C5∨C5,C5∨C5) 0.38320, gen. Mycielski^3(C5) 0.3105 (excluded by B2).
Files: Borsuk/agents/cex4/{barriers.md, theory.md, rsdp.py, gfam.py, lc_check.py, qstar.py, gf2.py, cegar_grow.py, cegar_t.py, out/}.
Next: realisability (R^4 penalty, r ≤ 0.384) of the SDP survivors M(P13), Hajós(P17−v,P17−v); exact rational SDP dual certificates for the exclusions > 2/5.
Suggested NOGO lines: see barriers.md (B2: topological graphs dead; B4: counting dead for r ≤ 0.3298; B6/SDP: graph-first needs χ_v ≤ 4.31).
