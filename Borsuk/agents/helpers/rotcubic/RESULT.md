**Certified:** No degree-six Haar-matching obstruction for $h=1/2+T_3/16$, $R^2=81/256$. Every such design has $E[C(1-U)]\ge 0.00442621195$; the bound also holds for $J\le U$.
**Numerical:** No obstruction found among 209 admissible profiles of degrees 3, 5, 7, 9, 11, 13.

- **Certified dual:** For $p_k=\sum_i q_i^k$, basis $(1,p_3,p_4,p_5,p_3^2)$, Haar moments are $(1,0,2/5,0,3/40)$ (`moments.py`). Dual coefficients are $(-4690000000,-11142483330,9470155073,26502146701,12084855770)/10^9$.
- **Certified pointwise:** `cover.cpp` used outward intervals and exact halfspace clipping for all 25 support pairs in the sorted chamber; all 27,686 leaves passed, depth 22 (`cover-last.log`).
- **Numerical best:** Cubic 79,850-axis LP +0.537488673382. Unshifted sampled dual replaces the certified constant by −4.1569375387 and rounds to the same other coefficients at 9 decimals. Independent 11,255-axis numerical upper/lower cell pricing agreed; joint LP on 4,005 axes gave +0.54416841 (`refine.log`, `replay.log`).
- **Certified replay:** `cubic-exact.json` has positive rational weights, five rational axes matching degree-six Haar moments exactly and strict separate chord witnesses. Objective for the witnessed labels lies in [0.5374886733739, 0.5374886733741] (`exact_cubic.py`).
- **Certified profiles:** Width/centring/radius checks of the 209 decimal profiles passed; centred $R^2$ in [0.3140576818, 0.3259944247] (`profile_check.py pool.log`).
- **Numerical noncubic:** Retested degree 5/7/9/11/13 minima: +1.41755/+2.09106/+2.05638/+2.22892/+2.35065. Axes, weights, coefficients and chords in `*-best.npz`; joint witnesses in `cubic-joint.npz`.
- **Limit:** Only the specified cubic has a global lower bound. Noncubic and sampled dual results do not prove FORM I.

Replay from repository root:
```sh
D=Borsuk/agents/helpers/rotcubic
bash "$D/run.sh" 40 build-cover; bash "$D/run.sh" 900 cover 39 -4690000000
bash "$D/run.sh" 40 build; bash "$D/run.sh" 40 refine.py saved
bash "$D/run.sh" 40 profile_check.py pool.log; bash "$D/run.sh" 40 exact_cubic.py
```
Numerical seeds: pool `700 51519 33 80`; cubic `3500 64261 105`; bracket `4500 76319 118`; joint `1600 81233 105 13`; others `pool.log 2700 55333 105`.
