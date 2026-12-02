WORKING
UTC 2026-12-02 01:06
Claim: every finite spherical set in R^4 with diametral angle θ ∈ (90°, 115.6136°] splits into 5 parts (Theorem B‴, PROVED); in the rest of the window a minimal counterexample is ssd-type, min degree ≥ 6 and has two points at angle < 60° (Proposition C60, PROVED).
PROVED (fresh reviewer, statement and full proof inline; verdicts recorded in notes/edgeplane.md):
1. Theorem B″ — θ ∈ (90°, arccos(−1/√6) ≈ 114.0948°): 5 parts. Reviewer 2026-12-01: CORRECT WITH MINOR FIXES (applied). (Theorem B, θ < 110.148°, reviewer 2026-12-01 23:04 UTC.)
2. Theorem V (ssd reduction) — every θ ∈ (90°, 180°): if conv X ⊉ B(0, |cos θ|) (equivalently the closed caps of radius 180°−θ around X do not cover S³), X splits into 5 parts. Every spherical counterexample in R^4 is of ssd type (node D14). Reviewer 2026-12-01 23:36 UTC: CORRECT WITH MINOR FIXES (applied).
3. Minimum degree six — a 6-critical spherical configuration has minimum degree ≥ 6 for every θ ∈ (90°, 180°) (Lemma D5, Lemmas 3*/4* for θ > 120°, Lemma Tri120 at θ = 120°). Reviewers 2026-12-02 00:06 and 00:20 UTC: CORRECT WITH MINOR FIXES (applied).
4. Conditional — KMW Conjecture 4.23 (e ≤ 3|X| − 5 on S³, arXiv:2301.13076) implies Borsuk for all finite spherical sets in R^4 (reviewed 00:20 UTC).
ALSO PROVED (reviewer c744e8ce, 2026-12-02 01:05 UTC, statements, proofs and verifier inline, reran both verifications: CORRECT WITH MINOR FIXES — nonempty Y, ≥ φ₀, wording, verifier safeguards — applied):
5. Lemma LP6 + Theorem B‴ — θ ≤ arccos(−0.4323) ≈ 115.6136°: 5 parts. Method: 6-critical Y has min degree ≥ 6 and all angles ≥ φ₀(θ); a degree-weighted Delsarte LP certificate (Chebyshev U_k, g(1) + 6g(t) < 0, g < 0 on [t, cos φ₀]) excludes it. 13 exact rational certificates, out/thmB3_certs.json, verified by code/lp_verify.py (standard library, exact Bernstein checks): ALL OK.
6. Proposition C60 — for θ ∈ [115.47°, 131.81°] no finite Y ⊂ S³ with all angles ≥ 60° has min degree ≥ 6; so a minimal counterexample has a close pair (< 60°). 14 certificates, out/C60_certs.json: ALL OK. (Weak form of KMW Conj 4.23 for spread sets.)
Effect on D13: open window (90°, 131.81°) → (115.6136°, 131.81°), restricted to clustered ssd-type configurations with min degree ≥ 6.
Lean: statements compile (sorry proofs): lean/SphD13.lean.
Numerical (not proofs): single-vertex arguments fail near 113° (q1_anneal.py; with separation still fails at 114.5°, q1_sep.py); LP angle needed 51°–59° across the window (lp_smax.py); every D14 ssd set (503) has a good directed edge (tmove.py).
Files: notes/edgeplane.md (all proofs), notes/SUMMARY.md, lean/SphD13.lean, code/lp_rig.py (certificate search), code/lp_verify.py (exact checker), out/thmB3_certs.json, out/C60_certs.json, code/*.py, out/.
Next: apply review of B‴/C60; then the close-pair lemma (two points at angle < 60° in a 6-critical configuration ⇒ 5 colours); prediction: for θ < 120° a two-vertex version of the close-point argument extends B‴; stop trigger: no rigorous gain by 2026-12-03 12:00 UTC → write DONE summary.
Suggested TREE/NOGO lines: D13 — proved for θ ≤ 115.6136° (Theorem B‴); for every θ > 90° reduced to ssd-type sets (Theorem V) with min degree ≥ 6 and a pair at angle < 60° (C60); agents/sph/notes/edgeplane.md.
