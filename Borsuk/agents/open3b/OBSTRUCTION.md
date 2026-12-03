# OBSTRUCTION.md — can an EXACT obstruction exist at r = 1/3, and which mechanism could force it? (open3b, 2026-12-03 01:38 UTC)

Goal gap 2 (reviewer): an exact finite admissible X at r = 1/3 whose diameter graph G(X) (pairs at distance exactly 1) is not
5-colourable — i.e. a finite set of diameter 1 in ℝ⁴ needing 6 parts, a counterexample to Borsuk's conjecture in dimension 4.
Review 0012 parks orbit/window sweeps unless a NEW obstruction mechanism is named.  This note checks the one mechanism I have.

## Facts (PROVED, elementary)
- **F1 (no K4).** For r <= 1/3, G(X) has no K4: four points pairwise at distance 1 form a regular unit tetrahedron, whose smallest
  enclosing ball has radius √(3/8) = 0.6124 > 1/√3.  So ω(G(X)) <= 3.
- **F2 (triangles are great triangles).** At r = 1/3 a triangle of G(X) is a unit equilateral triangle; its smallest enclosing ball
  has radius 1/√3 = R and is unique, so its vertices lie on the circumsphere S(0, R) in a 2-plane through 0 (pairwise 120° at 0).
  For r < 1/3, G(X) is triangle-free.
- **F3 (K4-forcing is unavailable; remark).** The standard gadget forcing two vertices to share a colour in a 5-colouring (both adjacent
  to a common K4) needs K4s, excluded by F1.  This excludes THAT gadget only, not other forcing mechanisms or χ >= 6: a 6-chromatic G(X)
  would have clique number <= 3 (triangle-free below 1/3), e.g. Mycielski- or Kneser-type structures (examples, not a classification).
  Reviewer (2026-12-03 01:41 UTC): F1–F3 SOUND (F1 via the identity mean |c − x_i|² = (m − 1)/(2m) + |c − g|² for m pairwise unit points).

## The CAP60 pigeonhole does not transfer to position colourings
In normal space (CAP60) the three Π-poles of C15* are EXCLUDED from colours 1–3 because the cover's contact sets are fixed in advance
(fat caps).  In a position colouring nothing forces a crown to share its contact's colour: BARRIERS.md (B) proves the opposite — EVERY
5-split of C15* separates some contact from one of its own crowns (distance 0.2989) — and C15* splits with margin √(2/3).  So the
fixed-cover colour assignments cannot all be imposed on position colourings (it is not claimed that EACH contact–crown pair can be
separated); the mechanism yields no forcing of position colours; it produces exact barriers for FIXED covers only (NC, contact caps).

## Evidence that the gap is wide
The certified record (cex4, DRAT) is T* >= 0.902793 at r = 1/3 (46 points): a far graph at threshold 0.9028 that is not 5-colourable;
an exact obstruction needs threshold 1.  Best central fans reach t(X) on every certified set; no search (CEGARs on far/band graphs, my
UB adversaries, cex4's pools) has produced a set with optimal margin above 0.904.
Decision: no new obstruction mechanism is available; by review 0012's rule no sweep is started.  Gap 2 stays open without a lead.
