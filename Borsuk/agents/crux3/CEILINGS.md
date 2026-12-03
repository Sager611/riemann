# crux3 — certified ceilings and barriers (Open4 row, n = 4, four contacts, 3/10 ≤ r < 0.369)

Convention: margin η on F ⟺ every monochromatic distance ≤ 1 − η (Lean MarginCol). Open4Fin(r₄, η) (lean/FiniteMargin.lean) asks it
for every finite F in the Open4 regime: diam F ≤ 1, smallest ball B̄(0,R), 3/10 ≤ R² < r₄, a 4-contact representation, no 3-contact
representation. ONE finite set in the regime whose far graph {d ≥ T} is not 5-colourable refutes Open4Fin(r₄, η) for η > 1 − T and every
r₄ > R². Each set below: exact rationals; contacts on the sphere with unique positive weights; every other point strictly inside (so no
3-contact representation); diam ≤ 1 checked exactly; UNSAT by kissat + drat-trim "s VERIFIED", then re-checked independently.

| file (cert/) | configuration | R² | points | T | ⇒ Open4Fin false for | checks |
|---|---|---|---|---|---|---|
| um_reg03_086.json | regular tetrahedron of contacts | 3/10 | 788 | 8599/10⁴ | r₄ > 3/10, η > 0.1401 | cert4u + cert4u_check |
| um_reg03_088.json | regular | 3/10 | 3,977 | 8799/10⁴ | r₄ > 3/10, η > 0.1201 | cert4u (3-clique symmetry breaking) + cert4u_check --symbreak |
| um_neardeg_fam_0886.json | family δ ≤ 10⁻⁴°, 4.2δ < ε ≤ 10⁻²° (slack 1.2·10⁻⁴) | 1/3 | 154 | 8869/10⁴ | r₄ > 1/3, η > 0.1131, whole family | + family lemma (reviewed) |
| um_crux4_0900.json | regular crux4 | 1/3 | 886 | 9006/10⁴ | r₄ > 1/3, η > 0.0994 | cert4u + cert4u_check |
| um_neardeg_0909.json | near three-contact degeneration (weights 0.323/0.333/0.333/0.0099) | 1/3 | 1,206 | 9094/10⁴ | r₄ > 1/3, η > 0.0906 | cert4u + cert4u_check |
| um_short0365_088.json | short-edge vertex | 73/200 | 2,763 | 8799/10⁴ | r₄ > 73/200, η > 0.1201 | cert4u (contacts as 4-clique) + cert4u_check --symbreak |
| u3_crux_0904.json (Open3) | type-3 crux, Q(√3) contacts | 1/3 | 418 | 9044/10⁴ | Open3Fin, η > 0.0956 | cert3u + cert3u_check |

Lower side: ub's Theorem M1-T (contact-free, reviewed with fixes) gives η ≥ 1 − √0.999 ≈ 5·10⁻⁴ for every set with r ≤ 0.301, so on the
bottom slice the optimal uniform margin lies in [5·10⁻⁴, 0.1201] (with um_reg03_088).

Fixed (per-configuration) rules, i.e. band colourings of the outer body (proved equivalence, reviewed):
- uniform over Open4: margin ≤ 1 − 0.999·0.9799 = 2.108 % (crux's DRAT-verified type-3 band certificate shrunk by 999/1000 into an exact
  near-degenerate Open4 configuration; transport.py + transport_check.py: CNF sha256 = crux's, every edge in [0.9789, 1]; rerun VERIFIED);
- regular configuration r = 1/3: < 5.001 % (B95, cert4_check CERTIFIED); < 3.001 % (band 0.97, 2,200 points, cert4_check CERTIFIED);
  sphere-only band 0.97 CERTIFIED (2,482 points on the circumsphere); colourings of fixed classes impossible (K6, k6check CERTIFIED);
  T_d-equivariant relaxed covers ≥ 1.009 (symcert_check CERTIFIED).

Re-run any check: `uv run --no-project python Borsuk/agents/crux3/cert4u_check.py cert/<file>.json /tmp/x [--symbreak]` (needs kissat and
drat-trim under Borsuk/.scratch/tools; R² is read from the certificate or its 'conf').

Set-dependent rules at crux4 (REG.md; numerical): CF0₄ (central fan, rotation chosen per set) keeps margin ≥ 7.9 % on every exact
adversary (certified 886-point obstruction: best fan 0.9205; any-rule ceiling there 9.94 %), versus < 3.001 % for every fixed rule —
set-dependent rules are not bound by the band obstructions (those are families of two-point sets, not one admissible set).
CERTIFIED separation (sepcert.py + independent sepcheck.py): every admissible subset of the band-0.97 point set is split by one of 300
explicit rational fans into parts of diameter < 0.95 (finite statement about that pool; t = 0.96 and t = 0.95 both CERTIFIED by sepcert + independent sepcheck).
All configurations (ROUTE.md §3, §7): exact split certificates at r = 3/10, 1/3 (regular, near-degenerate), 73/200 (short-edge) and
on every union-bound adversary (margins 7.84–23.77 %); fan + local repair (RU / RUS) keeps ≈ 7 % margin on most rotations even on
the certified obstructions (numerical).
