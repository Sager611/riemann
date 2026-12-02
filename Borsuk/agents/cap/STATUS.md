DONE
2026-12-02 22:50 UTC (date -u)

Node: n = 4, Open3 — global capacity inequality for the central-fan union bound UB(1) at r ≤ 1/3 (brief cap).

## Summary
No proof of UB(1) at r = 1/3 (no counterexample either).  The circumsphere stratum (X ⊂ S(0,1/√3), which contains the extremal contact
star) now has an exact structure theory and a PROVED global capacity inequality — the tube capacity — that holds with EQUALITY at the star.
It does not close UB(1): E is a union probability over a 2-dim chord family, and every union technique tried loses either regularity
(Kac–Rice/envelope need derivatives of curvature, unbounded for C^{1,1}) or a constant factor larger than the room 2.47 (patch covers,
per-axis patches ≈ 2× on the star alone, volume charging).  Off the sphere no capacity is known.  Details: SPHERICAL.md (§1–§11).

## Claims (status)
1. PROVED (fresh reviewer ≈22:40 UTC; fixes applied): arc form (a cell is bad ⟺ it contains a 120°-arc of Y ⟺ diam(Y∩T) = 120°);
   great-circle lemma (Y ∩ C is an arc ≤ 120° or an equilateral triple); medial surface H = {d(·,Y) = d(·,−Y) = 30°} with a unique
   diametral pair per point, two-sided 30°-ball condition, C^{1,1} with |κ| ≤ √3 (Whitney); tube capacity
   ∫_H (a₀ + a₂κ₁κ₂) dA ≤ 2π² (a₀ = π/6+√3/4, a₂ = π/6−√3/4), for closed H (√3/2)·area + 2πa₂χ ≤ 2π² — equality for the star
   (its tubes tile S³).
2. PROVED (same review): second-order realizability ⟺ |κ| ≤ √3; no K_{3,3} at 120° on S³; plane-stars (q, φ, W) admissible iff
   diam W ≤ D(φ) (180° at φ = 0, 60°; 120° at φ = 30°); the arc planes form a Lagrangian surface in G(2,4) = S²×S² (graph of an
   area-preserving map) — the Hopf barrier field is exactly non-Lagrangian.
3. NUMERICAL (exact per-sample tests, brute-force cross-check qcheck.py): plane-star capture Q(φ) = 0.20/0.31/0.35/0.39/0.35/0.29/0.20
   (φ = 0…60°, full direction sets, not admissible inside); admissible partial ones ≤ 0.17; one focal point with all offsets 0.993.
4. PROVED barrier B-SMALL: no inequality E ≤ λ·tube holds (one admissible diametral pair: E = p(120°) > 0, tube 0); ~300 generic,
   mutually incompatible chords would reach E ≈ 1 with tube 0, so a proof must bound the number of independent chord clusters through
   GLOBAL admissibility.  NUMERICAL barrier B-FOCAL: counting stars/Σ-spheres is not a capacity
   (direction-set diameters are).  Heuristic: maximal Y can have H with boundary ("deep holes") → a boundary term is needed.
5. NUMERICAL (axis_patch.py): ub's per-axis patch route evaluated on the star with exact patch unions: partition tiles of radius
   10/15/20/30/45/60° give 1.23/1.08/0.98/0.79/0.71/0.59 (sampled, biased low; true E 0.405) — not barred on the star but ≈ 2× loss
   there, ≤ 1.25× room left for everything else; overlapping caps ≥ 0.91 at every radius.
6. PROVED (elementary, for open3b): the star has a whole SO(3) of completely good fans — v₀ at the hub p (T₀ reaches only 75.5° from
   its centre; the Σ-arcs are centred at −p, a common generator of T₁…T₄, which no cone contains in the relative interior of a segment).

## For cex4 (adversary material)
Partial plane-stars (q, φ, W), 0 < φ < 60°, diam W ≤ D(φ): new admissible building blocks (atoms_search uses only φ = 0, 60°);
single ones capture 0.13–0.17; combinations not tested beyond a failed random search (ps_search.py).

## Suggested lines
- TREE P12: "circumsphere stratum at r = 1/3: exact structure + tube capacity (equality at the star) proved (agent cap); UB(1) there
  reduces to a union (kinematic) bound for 120°-arc families over C^{1,1} surfaces — open; off-sphere stratum: no capacity yet".
- NOGO (parked, method class): "Capacity routes to UB(1) at r = 1/3 — star/Σ counting (B-FOCAL), tube capacity alone (B-SMALL),
  per-axis fibre patches (≈ 2× loss on the star itself) — insufficient; reopen on a first-order union bound for arc families over
  C^{1,1} surfaces with constant ≤ 0.05 per tube volume plus a cluster/boundary term, or an off-sphere capacity — agents/cap/SPHERICAL.md".
- LEDGER tools: "Tube capacity at the spherical crux: ∫_H (a₀ + a₂κ₁κ₂) ≤ 2π², equality at the star (agents/cap/SPHERICAL.md §3)".

## Files (Borsuk/agents/cap/)
SPHERICAL.md (all statements, proofs, tables); qphi.py (Q(φ), exact test); qw.py (partial plane-stars); misc1.py (cap-model concavity,
focal union); axis_patch.py + axis_patch_180.out, axis_patch_vor.out (per-axis route); ps_search.py, ps_k2.out, ps_k3.out (plane-star
search); qcheck.py (brute-force cross-check).
