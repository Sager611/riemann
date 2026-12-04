WORKING
UTC: 2026-12-04 15:27 (date -u)
Agent edm6 (n = 6, disproof side): Euclidean realisation of an 8-critical graph in R^6, or exact exclusion of natural families (BRIEF.md).
Write-ups: NOTE.md (n = 6 landscape), theorem_U.md (all n = 4..8), counting4.md (n = 4, Theorem C4); alpha3_R4.md (n = 4, Theorem A3) to follow.

## Results (labels per COMMON)
1. Theorem U — PROVED (two fresh reviews COMPLETE; novelty NOT FOUND): union of all d-cliques of a diameter graph in R^d
   (4 <= d <= 8) is (d+1)-colourable; K_d-covered graphs with chi >= d+2 are excluded (n = 6: K3-blow-ups, C_n^5, vertex-transitive
   omega 6; n = 8: all G[K4]).
2. RV relaxation barrier — CERTIFIED (out/rv22_cert.json): Lemma RV cannot exclude the alpha <= 3 counting class in R^6.
3. Circulants alpha = 4, omega <= 5 — complete list CERTIFIED (4,005 classes, N 29..56); Lemma V keeps 3,228, Lambda' 881;
   NUMERICAL: realisation >= 0.82 for all 881 (graph-blind alpha = 4 floor). Parked.
4. n = 6 counting class (alpha <= 3, 22 points): lazy CEGAR with every local exact condition (Lambda', KP, Schur, rank screen iota
   = 7 tight, new spherical-KP condition on non-adjacent pair links) leaves thousands of distinct survivors (2,444 in minutes):
   local conditions cannot close it in R^6 or R^5 (13.7k classes at N = 19). NUMERICAL: all candidates at the c3 floor.
5. Theorem C4 (n = 4) — CERTIFIED: K5-free finite sets of diameter 1 in R^4 with alpha <= 3 have <= 15 points. Two independent
   encodings (eager KP-CEGAR, lazy screen-CEGAR) give the same 283 labelled survivors (7 classes, 7 exact SOS certificates,
   both verifiers); lazy run: lemma checker OK (3,825 lemmas), kissat/drat-trim running; eager DRAT running. Reviewer: sound.
6. Theorem A3 (n = 4), in progress: no 6-chromatic K5-free alpha <= 3 diameter graph on N <= 15 points in R^4 (CEGAR over
   5-colourings + Lambda' + KP + Schur): N = 6..13 UNSAT, certified for N <= 12 (lemma checker OK, kissat UNSAT, drat-trim
   VERIFIED); N = 14, 15 running (aws/e9). With C4 + Theorem B: every finite alpha <= 3 set in R^4 is 5-colourable.
7. n = 6 analogue (8-chromatic alpha <= 3 in R^6): N <= 13 UNSAT (local); N = 14..16 running (aws/e10).

## Predictions
P7 (d = 5 counting CEGAR converges) — FALSIFIED (13.7k distinct survivor classes, stopped).
P8 (before e9): N = 14, 15 UNSAT for A3 within 12 h with no survivors.
P9 (before e10): d = 6 colouring CEGAR reaches N = 14 within 6 h; N >= 16 infeasible (iterations x10 per N).

## Files
theorem_U.md, NOTE.md, counting4.md, review_*.md, novelty_*.md, scout_*.md; code/ (circ_enum.c, k4_sat3kp.py, kd_cegar.py,
kd_col_cegar.py, kd_col_check.py, kp16_iso.py, rv_exact.py, real6.py, sph_yi.py, frame_test.py, SOS copies, fetch.sh, aws_*.sh);
out/ (kp16_classes.jsonl, kp16_iso.json, cert_c0..6.json, rv22_cert.json, e9/, circ/); aws/ (e1..e11).
