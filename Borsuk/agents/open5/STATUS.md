WORKING
2026-12-03 03:02 UTC (date -u)
Agent open5 (n = 4, Open5 below 3/8, residual R5). Main file: NOTE.md (short answer, region map, suggested lines).

## Results so far
1. Theorem KKM (proved; reviewer ≈01:40 UTC: NO GAPS after the wording fix "at most 10 points") — KKM.md. Fixed-frame rules with offsets
   chosen after seeing K fail on K iff one offset b* has a far pair of K in all five cells iff they fail on a ≤10-point subset.
2. Theorem PowK (certified + reviewed) — KKM.md, kkm/certx_pow_*.json, kkm_verify.py (12 VERIFIED, -O): at all twelve PowAll configurations
   (r = 0.3 … 0.3705) an exact 15-point K* (five exact unit pairs) defeats every power diagram of the contacts with weights chosen after seeing
   K*, any tie-breaking. Power diagrams are dead in R5 up to r = 0.3705 even set-dependently.
3. Numerical: at fr031 (r = 0.31) seven fixed frames (aligned, anti, 5 random) are blocked at T = 1 with per-K apex; atlases of 2–4 random
   rotations jointly blocked at ≥ 0.9945. Aligned fan + per-K apex has room from r ≈ 0.345 (τ 0.978–0.997 at 5 configurations).
4. Numerical: free apex cuts union-bound failure 3–7× (freeapex.py): worst UB set r = 0.372: P(no apex) ≤ 0.22 at T = 0.999 (E 0.873),
   ≤ 0.36 at T = 0.99 (E 1.317).
5. Falsified (numerical): contact-determined lens power diagrams (E1, ≥ 1.06 at fr031); coarse zone colouring (zonecol.py).

6. Certified (KKM.md): PowK extended to r = 0.371 (drq_0.371, λ_min 0.064, d 0.036, outside Lemma R′ / P (a), (b)): every per-K power
   diagram has a part with a pair ≥ 0.999983 (kkm/cert_pow_drq0371.json; ratconf.py rationalises float configurations exactly).
7. Numerical τ map (kkm/map/map_tau.jsonl): regular contacts τ_al = τ_pow = 1 for r ≤ 0.32, 0.979 (1/3) … 0.898 (0.3745); low5's
   fan-adversarial configurations: τ_al = τ_pow = 1 at r = 0.3–0.345; r ≥ 0.36: τ_al 0.938–0.997 while τ_pow = 1 up to 0.371 (0.972 at 0.375).
   Reading: fixed frames with per-K offsets (the KKM-certifiable class) can work only from r ≈ 0.36 (aligned fan); power diagrams only from
   ≈ 0.372; below 0.345 the rotation must depend on K.

## Running
- DONE: fresh reviewer on COVERAGE_B.md's proof (≈02:45 UTC): NO GAPS (BANDB.md).
- PowK: second independent verifier kkm_verify2.py (integer arithmetic): 13 VERIFIED2; kkm_falsify.py mutations rejected by both.
- Shor+RLT SDP relaxation of the KKM blocking problem (kkm_sdp.py, pilot): feasible at T = 1.0 at regular r = 0.36 where the true τ = 0.936 —
  too weak to certify frame rules; Lasserre level 2 too large under 300 MB. Parked.
- fancegar.py: attacker STUCK early (T = 0.95: round 10; T = 0.92: round 17) — weaker than low5's (610-point set blocks fans at 0.92);
  P-C1 undecided (attacker too weak); dropped.
- Free apex on other rows' worst UB sets: 4–11× fewer failing rotations (NOTE.md point 4).
- rotopt.py (local): min over rotations of τ(QU) at nearreg0333, bulk0333, fr031 (does any fixed rotation work at r ≈ 1/3?).
- AWS bandB (since 00:45 UTC): dr5's band-B pipeline, r_B ≈ 0.374494 ≤ r ≤ 3/8. 02:22: 37/75 tree certificates OK, 31/105 cover parts done,
  0 failures. P-B1 (0 failures within 8 h, 70 %) on track. Stop: 10 h wall or 2 failures in a slice.

## Next (predictions before runs)
- Map: τ_al, τ_pow (KKM threshold, per-K offsets) at regular configurations r = 0.30 … 0.3745 and low5's fan-adversarial configurations.
  Decision: where fixed frames with per-K offsets can work at all (τ < 1) = the region where a KKM certificate is a possible future route.
  P-M: τ_al = 1 for r ≤ 0.33 and < 0.99 for r ≥ 0.35 at regular contacts (60 %). Stop: one pass.
- Petersen blocking structures for fans near r = 0.3 (combinatorial enumeration; theory note).
- Band B: verify + aggregate + reviewer when complete.

Files: NOTE.md, KKM.md, kkm_block.py, kkm_cert.py, kkm_certx.py, kkm_verify.py, kkm_atlas.py, kkm/, freeapex.py, lpd.py, zonecol.py, pcell.c, pc.py,
bandB/ (mk_qB5.py, runB.sh, qB5.txt); fd.py/fastdiam.c/geom5.py copied from low5.
