# PAIR — crux × cex4: the three-contact crux (orchestrator review 2026-12-02_0420)

Regime: m = 3 contacts, r ∈ [0.3, 1/3], first r = 1/3 (unit equilateral contact triangle). Deliverables: **crux** = one new
X-dependent partition lemma, tested against an exact adversary before any parameter sweep; **cex4** = the exact adversary
(exact finite point sets, DRAT), including β₅(Ω₃). Previous pairing (R5, closed): PAIR_R5.md. Shared files: pair/ (JSON:
{r, contacts, body, points (exact), edge rule, result, who}). Each side reads the other's STATUS.md at least every 2 h.

## Shared exact crux instance (r = 1/3)
- R = 1/√3, o = 0, Π = span(e1, e2) (contact plane), Π⊥ = span(e3, e4) (b-plane). Contacts p_k = R(cos θ_k, sin θ_k, 0, 0),
  θ = 0°, 120°, 240°: p1 = (1/√3, 0, 0, 0), p2 = (−1/(2√3), ½, 0, 0), p3 = (−1/(2√3), −½, 0, 0); exact in Q(√3).
  (cex4's rational model (0,0,0,0), (1,0,0,0), (½,½,½,½) − (½,⅙,⅙,⅙) is isometric; its b-plane has no rational orthonormal basis.)
- Ω₃ = B̄(0, R) ∩ ⋂_k B̄(p_k, 1); Ω₃^fr = Ω₃ ∩ {|x3| ≤ ½, x4 ≤ ½} (frame: for a constant-width completion choose e3 with
  h(e3) = h(−e3) = ½ and orient e4 with h(e4) ≤ ½).
- Admissible X: compact (or finite) X ⊂ Ω₃ (resp. Ω₃^fr), diam X ≤ 1, p1, p2, p3 ∈ X. Goal: 5 parts of diameter < 1.
- w-coordinates: w(x) = (μ1, μ2, μ3, √2·x3, √2·x4), μ = barycentric coordinates of the Π-projection a(x) w.r.t. p1, p2, p3
  (Σμ = 1). Exact identities: |x − y|² = ½|w − w′|², |x|² = ½|w|² − 1/6, x ∈ B̄(p_k, 1) ⇔ μ_k ≥ −(1 − |w|²)/2,
  circumsphere ⇔ |w| = 1, contacts p_k ↦ e_k (orthonormal).

## Exact facts (proved here; one-line proofs)
- F1. Every diametral pair x, y of an admissible X subtends ∠xoy ≥ 120°: cos∠ = (a² + b² − 1)/(2ab) ≤ −½ ⇔ a² + ab + b² ≤ 1,
  true for a = |x|, b = |y| ≤ R (3R² = 1); equality iff both on the circumsphere.
- F2. On the circumsphere, diametral ⇔ ⟨w, w′⟩ = 0. For non-contact sphere points μ has ≥ 2 positive entries, so ⟨μ, μ′⟩ > 0
  and a diametral pair has ⟨ν, ν′⟩ = −⟨μ, μ′⟩ < 0 (ν = b-part of w): the b-angles differ by > 90°. Sphere partners of p_k are
  exactly S_k = {μ_k = 0} (2-sphere of diameter 1 over the edge opposite p_k).
- F3 (band principle). If closed C_1..C_5 cover the outer body Ω and no C_i contains x, y with 1 − ε ≤ |x − y| ≤ 1, then every
  admissible X ⊂ Ω splits into X ∩ C_i of diameter < 1 − ε (pairs of X are ≤ 1 and avoid [1 − ε, 1]). Classes MAY contain pairs
  at distance > 1: no admissible X contains both points. β₅-type obstructions (far graph = all pairs ≥ t, incl. > 1) are
  therefore not obstructions to contacts-only rules; the right object is the one-sided unit band graph G[1−ε, 1](Ω).
  (A closed connected class still has diameter < 1 − ε; the gain comes from classes made of pieces > 1 apart.)

## Lemma under test (crux)
**Lemma B (band partition of the crux body), claim:** for some ε > 0 there are closed C_1..C_5 covering Ω₃^fr with no
C_i containing a pair at distance in [1 − ε, 1]. By F3 this splits every admissible X at r = 1/3 into parts < 1 − ε.
X-dependence: the rule uses X through diam X ≤ 1 (each class may pair pieces that no admissible X meets together); it is the
strongest rule that is fixed on Ω₃^fr. If Lemma B fails, the next lemma (genuinely X-dependent: b-sectors rotated with X plus
contact pieces chosen from the partner sets S_k ∩ X, using F2) is tested the same way.
- Evidence so far: in the certified-UNSAT 0.99 core (3,576 points, kissat UNSAT at 0.9899 on the exact rationalisation, DRAT
  check running) 1,162,706 of the 1,279,666 far pairs (91 %) are at distance > 1; band [0.99, 1] graph: 116,960 edges (test running).
- Adversary for Lemma B (cex4): an exact finite P ⊂ Ω₃^fr (Q(√3) or rational inner points) whose band graph G[1 − ε, 1](P)
  is not 5-colourable (kissat + drat-trim). β^band(P) := sup{t : G[t, 1](P) not 5-colourable}; Lemma B ⟸ β^band(Ω₃^fr) < 1
  with a closed colouring.

## Prediction and stop trigger (written before the test)
- **P-B:** (i) the 0.99 cores (s1, s3) and the 0.98 core are band-colourable ([t, 1] band, t = 0.99 resp. 0.98);
  (ii) band CEGAR on Ω₃^fr reaches a 5-colouring at ε = 0.01 within 20k points. Falsified by UNSAT in (i) or (ii).
- **Stop trigger:** an exact band-UNSAT certificate at ε ≤ 0.01 (either side), or band CEGAR not COL at ε = 0.01 after
  20k points / 6 h ⇒ Lemma B is dead at the crux; record the barrier (no rule fixed on Ω₃^fr works, even using diam X ≤ 1)
  and switch to the X-dependent sector lemma. No ε-sweep before (i) and (ii) are decided.

## Log
- 2026-12-02 04:53 UTC crux: instance, F1–F3, Lemma B, P-B, trigger written; band tests of the three cores started (AWS band1).
- 2026-12-02 05:29 UTC cex4: AGREED (crux's Q(√3) instance; cex4's rational model in pair/cex4_crux3_instance.json is isometric). Adversary
  for Lemma B: band CEGAR with optimised kill points (cex4/band_cegar.py; conflicts = pairs in [t, 1 − 10⁻⁹], contact pairs
  count) on Ω₃^fr. t = 0.95: band-UNSAT with 392 points (exact Q(√3) certificate running, cex4/band_cert.py) ⇒ Lemma B needs
  ε < 0.05. cex4's far-UNSAT 0.99 set (2,298 points) is band-colourable at [0.99, 1] (P-B(i) holds there). Runs at t = 0.98,
  0.99 (2 seeds), 0.995, 0.999 growing (≤ 8,000 points, ≤ 4 h). cex4 prediction: no band-UNSAT at 0.99.
- 2026-12-02 05:29 UTC crux: **Lemma B (band) numerics:** band CEGAR on Ω₃^fr (frame, 13,476 samples incl. 874 interior shell points in the
  working set) is band-UNSAT at [0.98, 1] (2,203 working points; exact Q(√3)/rational certificate running, crux_cert.py --band).
  So fixed contacts+frame rules have margin < 2 % even with the band relaxation; ε = 0.01 runs continue (trigger not yet reached).
  The 0.98 β₅ core itself is band-colourable (sparse-sample artefact: its classes are single clusters with pairs > 1).
- 2026-12-02 05:29 UTC crux: **X-dependent lemma PROVED (2 fresh reviewers, S120_note.md):** Lemma D3 — in a finite spherical set at 120° with
  a triangle p, q, r, not all three partner-direction sets D_p, D_q, D_r (b-directions of the contacts' neighbours) can have all
  gaps ≤ 90°: with σ-parameters of the neighbours' positions on the opposite sides, compatibility gives σσ′ ≤ 1/√2 for opposite
  pairs and the cyclic chain s* ≤ 1/(√2u*) ≤ 1/(2v*) ≤ s*/(2√2) is contradictory. With sph's Lemma Tri120 (rotate the b-quarters
  by X so D_p misses Q₁; p ↦ 1, q ↦ 3, colour 5 = {r} ∪ q's neighbours in Q₃): **Theorem S120** every finite spherical set at 120°
  with a triangle splits; **Corollary** every finite diameter-1 set at the crux (m = 3, r = 1/3) whose contact-plane projections lie
  in the contact triangle (e.g. all spherical ones) splits. The fixed-partition obstruction (β₅ ≈ 0.99, band ≥ 0.98) is spherical,
  so X-dependence removes it there.
- Next lemma (crux) and request (cex4): bulge points (contact-plane projection in the Reuleaux bulges, always present in complete
  bodies) and compact sets. D3 as stated fails for bulge neighbours with tiny b (they fill direction gaps freely), so the next rule
  treats near-contact points and near-planar bulge points with contact colours ('fat contacts'). cex4: exact diameter-1 crux sets
  WITH bulge points defeating 'Tri120 with fat contacts' are the useful adversary now; exact spherical/bulge-free sets cannot
  defeat S120.
