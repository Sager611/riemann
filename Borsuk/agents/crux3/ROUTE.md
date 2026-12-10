# ROUTE — set-dependent central fans for GENERAL four-contact configurations, 0.301 < r < 0.365 (agent a research track)

## 0. Review 1113 (prove PCF or falsify it with an exact blocking set; T = 1, no threshold tuning) — ANSWER (2026-12-03 11:38 UTC; reviewer
## fixes applied)
PCF(r): every admissible X (compact, diam ≤ 1, circumcentre 0, circumradius² r, four contacts on the circumsphere with 0 in their
convex hull) has a rotation Q of the regular-simplex fan at 0 whose closed cells contain no two points of X at distance 1.
Ω = B̄(0, √r) ∩ ⋂_i B̄(q_i, 1) is the outer body of the contacts q_i.
**Status: OPEN on the window; neither proved nor falsified.** Details:
1. PROVED part: r ≤ 0.302 explicitly (ub's Theorem M1: E₁ ≤ 0.9957, so P_good ≥ 0.0043 for every compact X of diameter ≤ 1 in
   B̄(0, √r), contact-free), and PCF on [0.302, 0.302 + ε) for some non-explicit ε > 0 (M1 + L14: blockers X_n with r_n ↓ 0.302 would
   have a Hausdorff limit with r = 0.302, which M1 splits at some Q; upper semicontinuity makes the same Q split all late X_n). No
   explicit cutoff above 0.302 is proved.
2. Falsification — no blocking set found (NUMERICAL):
   - PROVED necessary condition: a blocking set has a bad cell at every rotation, hence E₁(X) ≥ 1 (the converse fails).
   - All 53 exact sets of the project with 0.3 ≤ r ≤ 0.365 (ub_exact, hybrid_rest, certified obstructions; exact unit pairs;
     20,000 fresh rotations each, pgood.py): largest sampled E₁ = 0.699, smallest sampled P_good = 0.436 (both at r = 0.365, the
     closed end covered by T4Rule; inside r < 0.365 the values are lower / higher respectively).
   - Adversary searches aimed at P_good itself, from the contacts alone (pcfadvT.py, floating point, pairs at distance
     ≥ 1 − 10⁻⁹; 8 configurations r = 5/16 … 0.365; 25 LNS rounds): best search P_good 0.539 (0.36), 0.566 (0.365), 0.65–0.99 elsewhere.
   - Earlier: ub38's polar stars (saturated extremal family, just above the window) P_good 0.39–0.45; fansat: no subset of the
     2,828- and 5,828-point adversarial pools blocks 300 fans even at distance 0.94 / 0.92 (finite statements).
   A counterexample needs E₁ ≥ 1, about ×1.43 the largest SAMPLED value any of three agents' searches reached (not a certified sup).
3. Proof — what blocks the available methods (statements about methods, not impossibility theorems unless marked):
   a. First moment (E₁ < 1 ⇒ PCF) remains viable; sampled room ×1.43. The only rigorous estimates (ub's Lemma M / Lemma K) lose a
      factor ≈ 600–800 to first order in δ = r − 3/10 (M1.md Remark 3: E ≲ 375–464δ proved vs ≈ 0.6δ observed) and stop at 0.302.
   b. Witness-based certification (pick the rotation from finitely many points W ⊂ X, certify it on Ω ∩ ⋂_{w∈W} B̄(w, 1) without
      looking at the rest of X): fails on R091's sets K = contacts ∪ S(0, 1 − √r). They are admissible and split by fans at
      0.68–0.83, but every point of B̄(0, √r) is within 1 of S(0, 1 − √r) (triangle inequality), so their witness bodies are all of
      Ω — and Ω had a cell containing a full Petersen pair for EVERY SAMPLED rotation (r = 0.31, efree2.py; sampled X-free counts
      ≥ 3.1 at r ≥ 1/3). Sampling does not prove that every rotation fails on Ω.
   c. Footprint certification (use which regions X meets and avoids): rounding to regions of size ε moves distances by at most 2ε;
      2ε < η preserves a margin η, so with the sampled room η ≈ 0.04–0.08 one needs ε ≈ 0.02 — roughly 10⁶ regions and a SAT /
      portfolio problem over compatible footprints (estimate, not a lower bound; for scale, the 2,204-point separation certificate
      took hours of kissat).
   d. Finite portfolio: on a COMPACT family such as G([0.301, 0.365]) (or the closure of the admissible sets), PCF ⟺ there is a
      finite set F of rotations such that every member is split by some Q ∈ F (PROVED: {X : d_Q(X) < 1} is open by L14;
      compactness). Certifying F means showing that no admissible set (contacts and radius variable too) holds |F| mutually
      compatible captured unit pairs. The CEGAR-built families of ≤ 11 fans tested were blocked by explicit sets; that does not
      rule out a different small portfolio.
4. What would settle it: an analytic global capacity inequality for the unit-chord family of a diameter-1 set (ub's missing lemma;
   e.g. E₁ < 1, or the second-order form P3 of §8, on the window), or a structural classification of maximal admissible sets.
   Recommendation: stop crux3 compute on PCF (no run changes this decision); reopen on a candidate capacity inequality to test or a
   candidate blocking construction with E₁ ≥ 1.

## 1. Rule and reduction (PROVED)
Rule CF0₄: put the regular simplex fan at the circumcentre of X and choose its rotation Q for X. Let d_Q(X) be the largest distance
between two points of X in one CLOSED cell, and t(X) = inf_Q d_Q(X) (a minimising rotation need not exist). It is contact-free: one rule for every
contact configuration, no cover of configuration space, no fixed frame (fixed rules are certifiably capped: ≤ 2.108 % over Open4,
< 3.001 % at crux4).
Reduction — lemmas.md L14 (proved, reviewed): G([0.301, 0.365]) = {X compact : diam X ≤ 1, smallest ball B̄(0, √r), 0.301 ≤ r ≤ 0.365}
is Hausdorff-compact and contains every Open4 set of that range (any configuration, after translation) and all its limits
(degenerations, endpoints). The function t is upper semicontinuous on it, so
  PCF: t(X) < 1 for every X ∈ G([0.301, 0.365])   ⇒   s = sup t < 1; with η = (1 − s)/2 every such X has an actual rotation Q
  with d_Q(X) < 1 − η (colour each point by one closed cell containing it).
PCF thus gives the margin for every COMPACT set of the band directly (finite sets included; FiniteMargin is then only the Lean bridge).
With ub's M1-T (r ≤ 0.301, proved) and t4dep's T4Rule(365/1000) (four-contact sets with r ≥ 0.365, Lean) it would close Open4.
PCF is a SUFFICIENT obligation for this route, not a necessary condition for Open4 (it concerns every compact set of the band, not
only four-contact ones, and insists on central fans). (L13 gives the same with fixed fans used first, e.g. pole fans; the obligation
then shrinks to the sets that defeat them.)
Remark (compactness, both directions): if PCF holds, each good rotation for X still works on a Hausdorff neighbourhood of X (d_Q is
upper semicontinuous in X), so finitely many rotations suffice for the whole band — PCF is equivalent to the existence of a FINITE
portfolio of fans splitting every set; the specific CEGAR families tested so far (≤ 8–11 fans) were all blockable (this does not
block every portfolio of that size).

## 2. The one remaining obligation: PCF (pointwise, contact-free)
Every compact X with diam X ≤ 1 and circumradius² r ∈ [0.301, 0.365] (circumcentre 0) has a rotation of the central fan with no
closed cell containing two points of X at distance ≥ 1.
- Implied by the union bound UB(1) (E₁(X) < 1 ⇒ P_good ≥ 1 − E₁ > 0) — the measure route of ub / ub38 / cap (global capacity
  inequality; largest sampled E₁ found ≈ 0.76–0.79 at r ≈ 0.365–0.369 (0.368–0.369 lie just above the band), ≈ 0.40 at r = 1/3 incl.
  Open3 limits — estimates of the sup, not bounds).
- Implied by the hybrid (pole fans, then UB on the rest; L13) — pole fans are central regular-simplex fans at the circumcentre with a
  prescribed rotation, so their successes are PCF rotations: largest sampled rest E₁ 0.60 at the top (estimate, not a bound on a sup).
- Needs only ONE good rotation per set — no measure lower bound, no uniformity (compactness supplies it).

### Ruled out as X-free shortcuts (NUMERICAL)
- Configuration-fixed fans (X-free union bound over the outer body Ω): at r = 0.31 already, each of 40 sampled rotations has a cell
  containing a full Petersen pair of Ω (cell diameter R√(10/3) = 1.0165; efree2.py, accurate local maximisation), and an admissible
  six-point set blocks each of them (m4_structure.md, correction to efree.py) — sampled rotations only, not a proof for all fixed fans.
- X-free control of star pairs (pairs through a contact; starfree.py): at short-edge r = 0.365 some contact's closed cell reaches its
  unit sphere inside Ω for 85 % of rotations (Σ_k = 1.7) — star pairs also need the set's global structure at the top of the window.

### Unifying form (contact-free; all rows at once) — a CONJECTURE that would suffice
By Jung every compact set of diameter ≤ 1 in ℝ⁴ has circumradius² ≤ 2/5, so L14 applied to G([0.301, 2/5]) gives:
  CFB₄ ("central-fan Borsuk"): every compact X ⊂ ℝ⁴ with diam X ≤ 1 and circumradius² ≥ 0.301 has a rotation Q of the regular simplex
  fan at its circumcentre with d_Q(X) < 1 (closed cells)
⇒ one uniform margin on G([0.301, 2/5]) ⇒ with M1-T (margin 1 − √0.999 for r ≤ 0.301, take the minimum): Borsuk(4) with a uniform
margin (Open3, Open4 and Open5 at once; closure and rescaling extend it to all bounded sets of positive diameter).
Estimates (NUMERICAL, sample fractions of rotations with no closed cell holding a unit pair): Open4 sets in the band ≥ 0.38; polar
stars at r = 0.368 / 0.3689 (just above the band) 0.394 / 0.390; Open5 at 0.372: 0.384 (ub38) and 0.388 (low5, T = 0.999); Open3's X₀
at 1/3 ≈ 0.6. A falsification attack (pcfadv.py: greedy single and
unit-pair moves that block good rotations, also after trimming 30 % / 60 % of a polar-star set) found no candidate of these move
types compatible with the polar-star set (a failed insertion search, not a saturation proof) and could not push the sampled fraction
below 0.39.

## 3. Evidence across configurations (NUMERICAL unless marked)
CF0₄ on the hardest known sets (certified obstructions: no colouring of them has all parts below the colouring lower bound L):
| configuration | r | set (n) | lower bound L | best fan found t̂ | achieved margin 1 − t̂ |
|---|---|---|---|---|---|
| regular | 3/10 | um_reg03_088 (3,977) | 0.8799 certified | 0.9099 (EXACT split certificate) | 9.01 % |
| regular | 3/10 | um_reg03_086 (788) | 0.8599 certified | 0.8821 (EXACT) | 11.79 % |
| regular / short-edge / random shapes (12 configurations) | 0.3125–0.364 | dcegar sets (267–757) | 0.86 (dcegar UNSAT, NUMERICAL) | 0.871–0.892 (NUMERICAL) | ≥ 10.8 % |
| regular crux4 | 1/3 | um_crux4_0900 (886) | 0.9006 certified | 0.9205 (EXACT split certificate) | 7.95 % |
| near three-contact degeneration | 1/3 | um_neardeg_0909 (1,206) | 0.9094 certified | 0.9216 (EXACT) | 7.84 % |
| short-edge vertex | 73/200 | um_short0365_088 (2,763) | 0.8799 certified | 0.8954 (EXACT) | 10.46 % |
ROOM for PCF (estimated fraction of 20,000 sampled rotations with no closed cell holding a unit pair): ub38's polar stars 0.390
(r = 0.3689 — above the band) and 0.394 (0.368 — above the band), crux3's best exact sets 0.407 (0.368), 0.417 (0.3689), 0.531
(regular 0.36), 0.579 (0.35), 0.807 (crux4). PCF only needs one good rotation per set; these estimates (≥ 39 % of sampled rotations good
on every tested set) are far from 0, while the largest observed E₁ (0.79) leaves the union bound room ×1.27 only. On every tested set at every
tested configuration a checked rotation of CF0₄ splits with margin ≥ 7.8 % (outward-rounded from the exact certificates where marked);
on the obstruction sets the witnessed fan is AT MOST 0.011–0.032 above the certified lower bound L for the best colouring (t̂ − L;
the true gap may be smaller).
Configuration sweep: sw_* in aws/ (dcegar t = 0.86 + evalrule.py), 12 four-contact configurations: R² ∈ {5/16, 0.32, 0.34, 0.35, 0.36}
regular, {0.345, 0.35, 0.355, 0.36} short-edge, three random shapes at 0.362–0.364.

EXACT split certificates for the strongest UNION-BOUND adversaries (cert/splits/README.md; splitcert.py, exact rational arithmetic):
ub38's polar stars (Open4 r = 0.368 / 0.3689, Open5 0.372): margins 14.31 % / 15.03 % / 12.86 %; low5's exact Open5 sets (0.372, 0.36):
23.77 % / 13.27 %; crux3's E₁-record set (E₁ 0.762, r = 0.368): 16.66 %. On low5's certified Open5 ceiling set crux5_r333 (48 points;
no colouring has all parts below 1 − 0.09723) an explicit fan certifies margin 9.7216 %: there the central fan is optimal to 1.4·10⁻⁵. Several of these splits leave one cone EMPTY: the sets that
are hardest for the union bound are easy for a set-dependent fan. On these sets the union bound at T = 0.99 does not certify success
(sampled E₁(0.99) = 1.08–1.17 on low5's sets) while ≥ 31 % of sampled rotations are good at T = 0.99 — the pointwise statement has far more
room than the measure statement.

Two-sided picture of the optimal uniform margin η* on Open4 (labels as stated): CERTIFIED η* ≤ 9.06 % (um_neardeg_0909, any rule);
NUMERICAL: the best central fan found splits every tested set with margin ≥ 7.8 % (largest best-fan value seen: 0.9216 on
um_neardeg_0909, 0.9205 on um_crux4_0900 and on the fan-blocking set fansat_found_0.92), so η* ≈ 7.8–9.06 % if no harder sets exist.
(For Open5, low5's ceiling 9.723 % is met by a fan to 1.4·10⁻⁵ on its witness set.)

## 4. Set-dependent beats fixed — CERTIFIED at crux4
On the certified band-0.97 point set (2,200 exact points; no fixed rule has margin ≥ 3.001 % on the six-point sets it spans) every
admissible subset is split by one of 300 explicit rational fans into parts of diameter < 0.96 (sepcert.py: exact integer geometry,
closed cones; kissat UNSAT + drat-trim VERIFIED; independent sepcheck.py in Fractions: regenerated CNF sha256 match + drat-trim
VERIFIED). Scope: admissible subsets of that finite point set only. At t = 95/100 (seed 101, 300 fans): kissat rc 20 and drat-trim
s VERIFIED (CNF sha256 67b10768…), independent sepcheck.py VERIFIED (11:47 UTC) — CERTIFIED: margin > 5 % on every admissible subset
of the pool that caps fixed rules below 3.001 %.
REG.md has the crux4 details.

## 5. Not pursued further
CERTIFIED: fixed rules have margin ≤ 2.108 % over Open4 and < 3.001 % at crux4 (these ceilings do not exclude smaller positive margins
or configuration covers). NUMERICAL (weaker in samples, not eliminated): contact-aligned rotation measures and random apex shifts
(larger sampled E₁); the specific finite fan families tested (blocked up to 8–11 members); the X-free cellwise union bound
E_Q #{k : diam(C_k ∩ Ω) ≥ 1} (sampled values ≥ 3.1 at r ≥ 1/3). The circumcentre apex with the full rotation group is the rule to prove.

## 6. Suggested attack on PCF
Bad rotations for X form a closed set B(X) = ∪_k B_k(X) ⊂ O(4) (cell k holds a pair of X at distance 1); PCF says B(X) ≠ O(4). The
extremal sets tested (polar stars, contact stars, union-bound adversaries) leave ≈ 39–81 % of sampled rotations good; the certified
obstruction sets (which have few unit pairs) leave more. A proof can be (a) a capacity inequality
(UB(1)); (b) a deterministic choice of Q from the chord structure of X (diametral chords form a 1/2-Lipschitz family, ub's Lemma M):
place the 15 cell axes away from the chord directions that come with admissible midpoints; (c) OPEN QUESTION: can a topological
argument show that the five closed sets B_k(X) cannot cover O(4)? (simplex symmetry alone does not preclude a cover; the geometry of X
must enter).

## 7. Route v2 — patch extension: fan + runner-up repair (RU) (NUMERICAL; new 2026-12-03 ≈09:40 UTC; reviewer ≈10:40 UTC: logic
## OK after fixes — tie rule, non-bipartite case, closed-class caveat, sample-fraction wording — all applied)
Review 0813's transfer ("extend a partial colouring across a geometrically forced patch") applied to CF0₄.
Rule RU(X, Q, T): colour X by the cells of the fan Q at the circumcentre (largest ⟨x, Qv_k⟩, ties to the smallest index; runner-up =
second largest, same tie rule). A cell is BAD if it holds a pair at distance ≥ T. In a bad cell the bad pairs form a graph G_k — in
every tested case bipartite (its two sides lie near two opposite edges of the cell's spherical tetrahedron, the Petersen slots of
lemmas L2); if G_k is bipartite RU uses its 2-colouring (per connected component, starting colour 0 at the smallest index), if not RU
only tries moving all its vertices. RU moves side A, side B or both of each G_k to the runner-up cells — at most 3^N choices for N bad
cells — and succeeds if then no colour class holds a pair at distance ≥ T. For a finite X success gives parts of diameter < T; for a
compact X the classes need not be closed and success gives diameter ≤ T (margin 1 − T for T < 1; no margin at T = 1). The rotation and
the side choices depend on X.
Scripts: fanrepair2.py (RU), ruanat.py (RU3: a moved point may also take its third cell; RUS: SAT recolouring of the bad cells only),
ru2nd.py (second-order quantities), ruadv.py / ruadv2.py (adversaries against RU).

Success over Haar rotations (SAMPLE FRACTIONS on fresh samples of 600–2,000 rotations, not exact probabilities; P_fan = plain fan):
| set (r) | T | P_fan | P_RU | P_RU3 | P_RUS |
|---|---|---|---|---|---|
| RU-adversary ru_r360 (0.36) | 0.99 | 0.41 | 0.88–0.89 | 0.981 | 0.992 |
| RU-adversary ru_s365x (0.365) | 0.99 | 0.37 | 0.925–0.94 | 0.989 | 0.994 |
| RU-adversary ru_o5z (Open5 0.372) | 0.99 | 0.54–0.56 | 0.89 | 0.929 | 0.946 |
| PCF-adversaries pcf_* (Open4 0.34–0.365) | 0.99 | 0.38–0.70 | 0.90–0.99 | | |
| ub38 polar stars 0.368 / 0.3689 | 0.99 | 0.33–0.35 | 0.91–0.93 | | |
| E₁-record set (0.368) | 0.99 | 0.34 | 0.90 | | |
| low5 Open5 sets (0.36–0.3727) | 0.99 | 0.31–0.34 | 0.69–0.84 | | |
| all Open4 adversaries above | 1 (unit pairs) | 0.38–1.0 | 0.95–1.0 | | |
Targeted adversary searches against RU (ruadv.py: 11 starts, 12 LNS rounds; ruadv2.py: share of blocked repair options as objective,
candidates placed in the runner-up cells of bad-pair endpoints, 11 starts, 10 rounds): best search P_RU(0.99) 0.8775–0.985 (Open4),
0.82–0.87 (Open5).
Larger margins (ruanat.py, 600 rotations; RUS = SAT recolouring of the bad cells' points only, all other points keep their cells):
| set | T | P_fan | P_RU | P_RU3 | P_RUS |
|---|---|---|---|---|---|
| ru_r360 / ru_s365x / polar 0.3689 / E₁-record 0.368 | 0.97 | 0.16–0.30 | 0.76–0.82 | 0.88–0.97 | 0.975–1.0 |
| same | 0.95 | 0.08–0.20 | 0.63–0.73 | 0.81–0.97 | 0.987–1.0 |
| same | 0.93 | 0.03–0.13 | 0.48–0.60 | 0.68–0.93 | 0.99–1.0 |
| um_crux4_0900 (certified: no colouring below 0.9006) | 0.95 / 0.93 | 0.063 / 0.005 | 0.40 / 0.12 | 0.56 / 0.22 | 0.978 / 0.937 |
| um_short0365_088 (certified: none below 0.8799) | 0.95 / 0.93 | 0.39 / 0.19 | 0.76 / 0.50 | 0.80 / 0.56 | 0.895 / 0.912 |
So RUS ("fan + SAT-recolour the bad cells' points") reaches 7 % margin for most sampled rotations even on the certified obstruction
sets (RU itself: 12 % and 50 % of rotations at T = 0.93), where the best plain fan found gives 7.95 % (exact split) and fixed rules
< 3.001 % (crux4, certified).

Why RU is a better proof target (second-order union bound; PROVED inequality for the rule as defined). RU fails only if (a) N ≥ 2
cells are bad (and every side combination conflicts), or (b) N = 1 and either G_k is not bipartite (and moving all conflicts) or
moving side A and moving side B both create a conflict. Since 1{N ≥ 2} ≤ C(N, 2),
  P(RU fails) ≤ E₂ + P(N = 1, G_k not bipartite) + P(N = 1, A- and B-moves both conflict),  E₂ = E[C(N, 2)] = Σ_{k<l} P(k, l both bad).
The middle term is small but NOT zero: non-bipartite bad graphs occur at T = 0.99 on open3b's contact-free sets (dense star at r = 1/3:
10 of 1,500 sampled rotations; free_r0375_T99999_long: 1 of 1,500); none on the Open4/Open5 adversaries above. A proof must bound it.
Open3b's exact sets (r = 1/3–0.375, T = 0.99): P_fan 0.29–0.55, P_RU 0.82–0.99.
ADMISSION TEST over all 137 exact adversary files in the project (T = 0.99, 300 sampled rotations each, admission.py):
| group (files) | min P_fan | min P_RU |
|---|---|---|
| crux3 ub_exact (34; Open4 0.30–0.369 incl. E₁ records) | 0.32 | 0.823 |
| crux3 hybrid_rest (36) | 0.417 | 0.823 |
| crux3 cert um_* (13 certified obstructions) | 0.71 | 0.913 |
| low5 exact (26; Open5) | 0.27 | 0.70 |
| open3b exact (25; Open3 / contact-free, r ≤ 0.375) | 0.223 | 0.833 |
| ub38 sets (3; polar stars) | 0.38 | 0.90 |
Fan-blocking set fansat_found_0.92 (1,184 points at crux4, built by CEGAR to defeat many fans): T = 0.95: P_fan 0.042, P_RU 0.397;
T = 0.93: 0.002 vs 0.088.
On the worst Open4 sets at T = 0.99 (sample estimates, 2,000 rotations): E₂ = 0.19–0.28, P(N=1, A&B conflict) = 0.03–0.04, bound 0.23–0.32 (room ×3–4), against the
first-order union bound E₁ = 0.78–0.91 (room ×1.1–1.3); at T = 1: bound 0.11–0.18 (E₁ 0.57–0.77); crux4: 0.01. A proof still needs a
global capacity estimate, now for PAIRS of bad cells and for blocked repairs (counting witness triples naively overcounts: 48–1,178
per rotation on these sets).
E₂-adversary (e2adv.py: maximise E₂ directly at T = 0.99, 2,000 rotations, 20 LNS rounds, Open4 starts 0.36–0.365): best search E₂
0.28 (E₁ 0.83 on that set) — PREDICTION (≤ 0.5) HELD. Heuristic reading (not proved): one star (hub + far partners) can make only the
hub's cell bad, so two bad cells need two hubs; for m hubs of equal capture probability E₁/m that act independently,
E₂ ≈ C(m,2)(E₁/m)² = (m−1)E₁²/(2m) = 0.27 for m = 4, E₁ = 0.85 — matching the samples (0.22–0.28). This is why the second-order
target has room where the first-order one has none: E₂ grows like E₁², not like E₁.
Profile of the second-order bound on the RU adversaries (ru2_*, sample estimates): T = 0.99: r = 1/3 (crux4, neardeg) 0.03–0.05,
0.34: 0.09, 0.355: 0.18, 0.36: 0.30, 0.365: 0.26, Open5 0.372: 0.21; T = 1: ≤ 0.12 everywhere (crux4 0.009).
Status: RU and its variants are NOT proved to work for every set; they are the strongest set-dependent candidates found, robust under
targeted search, and suggest the shape of a proof: a fan, plus a local repair whose failure needs two interacting near-extremal
structures.

## 8. Proof program for the route (what would close Open4 on the window; reviewer ≈11:00 UTC fixes applied)
P0 (PROVED, L14′): if every compact X ∈ G([0.301, 0.365]) has SOME partition into five parts of diameter < 1, then max_G τ < 1:
   one uniform margin for achievable partitions (not necessarily for a given rule's outputs). With M1-T (r ≤ 0.301) and
   T4Rule(365/1000) (r ≥ 0.365) this closes Open4; with Jung (r ≤ 2/5) the same for G([0.301, 2/5]) gives Borsuk(4) (CFB₄ form).
P1 (OPEN; first moment): E₁(X) < 1 for all X ∈ G (UB(1); ub / ub38 / cap). Estimated room ×1.2–1.3 at the top of the window
   (largest sampled E₁, T = 1); with the current local (Lemma-K / Fubini) estimates, which lose ×10–470 (ub, MACHINERY.md), the
   bound does not close there.
P2 (OPEN; pointwise, PCF at T = 1): P_good(X) > 0 for all X ∈ G. A good rotation has five closed cells meeting X in compact sets of
   diameter < 1, so P1 ⇒ P2 ⇒ τ(X) < 1 ⇒ (P0). Minimum observed fan-success fraction across the 137 exact adversary files of the
   project: 0.223 (T = 0.99, 300 rotations each).
P3 (OPEN; second moment, RU at a fixed T < 1, e.g. T = 0.99, for all FINITE X): for every finite X in the window (indexed, so the
   tie rules of §7 are defined), E₂(X) + P(N = 1, G_k not bipartite) + P(N = 1, A-move and B-move both blocked) < 1. Then some rotation
   makes RU succeed, so τ(X) < T for finite X; finite nets that contain the contacts (which fix the circumcentre and r) converge to any
   compact X of the window in the Hausdorff metric, so τ(X) ≤ T < 1 there too ⇒ (P0). (At T = 1 RU success on a compact set does not
   give τ < 1: repaired classes need not be closed.) Estimated maxima of the left side on the RU-adversary profile (ru2_*): 0.30 at
   T = 0.99 (up to 0.32 on another sample, §7), 0.12 at T = 1. Needed: a capacity inequality for PAIRS of near-extremal chords aligned
   with two cells (E₂) and for blocked repairs — a near-T pair across a slot of the bad cell plus, for SOME vertex of side A and SOME
   vertex of side B, a far partner in its runner-up cell (these vertices need not be adjacent; reducing this to a three-pair Petersen
   path would need a separate lemma); and a bound on the non-bipartite term.
P4 (OPEN, structural): inside one closed cell the far-pair graph of a set X with diam X ≤ 1 is bipartite (r ≤ 1/3, T = 1). It must use
   diam X ≤ 1: the purely angular graph on a cell's spherical tetrahedron (pairs at angle ≥ θ) is bipartite for θ ≥ 127° but NOT for
   θ ≤ 125° (r ≥ 0.318; sampled, angbip.py: odd cycles mixing vertex–face and edge–edge pairs), so a proof cannot be purely
   angular; per component the sides would be given by a slot functional (α_a + α_b) − (α_c + α_d) in cone coordinates. At T = 0.99 odd cycles
   were observed on particular tested sets (open3b dense star at 1/3; one at 0.375) — P4 at T = 1 is not refuted by them, but P3 at
   T = 0.99 needs the non-bipartite term bounded directly. At T = 0.999999: no non-bipartite bad graph in 137 files × 300 rotations
   (min P_RU 0.843 over all files, ≥ 0.91 on Open4 files); at T = 0.995: one (open3b dense star), min P_RU 0.787 (low5 Open5).
Chains: P1 ⇒ P2 ⇒ (P0); P3 ⇒ τ < T on finite sets ⇒ τ ≤ T on compact sets ⇒ (P0). P3 is the recommended analytic target: on the
sampled adversaries it is the only one with comfortable room at the top of the window, and it needs second-order (pair) capacity, not
sharper first-order constants.
