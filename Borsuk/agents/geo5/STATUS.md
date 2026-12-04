WORKING
UTC: 2026-12-04 11:35 (date -u)
Agent geo5 (n = 4, Open5): geometric realisability of minimal inconsistent list-colour constraint sets (BRIEF.md; review 2026-12-04_0013 START 3).

Current claims (labels per COMMON):
- P1 (numerical, SAT-exact on float graphs): known failures have LARGE minimal cores. crux5_r333 plain COL core at T = 0.90: 46 vertices / 247 edges (6-edge-critical); SEP-1c core at 0.90: 38 points, lists mostly size 4. Petersen list instance: 4368 list colourings (38 S5-orbits) -> no small augmentation can block it.
- CENSUS (exact enumeration, enum_obs.py / enum_obs2.py): minimal inconsistent constraint systems (connected H, far sets F(v), constraint-critical) for SEP-1c with five clusters: k = 2..6 points: 1, 2, 8, 72, 1642 systems (K5-free); merged pair: k <= 6: 21 + 230.
- REALISABILITY IN R^4 (numerical, SLSQP multistart, free configuration in R5 with contacts >= 1/2 apart): max slack t at T = 0.99 (squared units) k = 2..6: -0.098, -0.097, -0.074, -0.070, -0.064 (tau_k = sqrt(T^2 + t) = 0.939, 0.940, 0.951, 0.954, 0.957). Merged pair: <= -0.134. No small obstruction is close at T = 0.99.
- SDP BARRIER (certified, exact rational): the 5-point parity path [3]-[3,4]-[3,4]-[3,4]-[4] is realisable at T = 99/100 by an exact set in R^8 (Gram rank 5) with five contacts on the sphere (r ~ 0.3708, pairwise 1/2..1, lam > 0), points strictly inside, diameter <= 1: certs/sdpbar_P5.json, sdpbar_verify.py -> VERIFIED. In R^4 the same system has slack -0.097. So dimension-free (Gram/SDP, Lemma R-type inner-product) arguments cannot prove Lemma SEP even for 5-point obstructions. Caveat: r = 0.3708 > 77/208; instance inside the open residual pending (scan at r <= 0.3702 running).
Experiments (decision first):
- E-k7: census + realisability k = 7. Prediction: best t <= -0.05 (tau < 0.966). Decision: t >= -0.02 at some k <= 7 -> larger-k search in that class (possible SEP-1c refutation at 0.99); else small obstructions are not the threat.
- E-S1: continuum limit of the S^1-level (2-far region) obstructions (best k = 6 system lives in Omega_{01}). Decision: tau_inf(S1) < 0.99 -> S^0/S^1 levels excluded asymptotically (numerical); else search there.
Files: Borsuk/agents/geo5/ (core.py, enum_obs*.py, realise.py, run_realise.py, sdp_bound.py, sdpbar.py, sdpbar_verify.py, certs/, enum/, aws/)
Next: k = 7 census on AWS; SDP barrier instance in the open residual; S1 continuum analysis.
