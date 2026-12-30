# Small-radius windows: review requested

Claim in [PROOF.md](PROOF.md): a centred regular fan gives squared part diameters <1−10⁻¹⁴ for squared radii

| n | upper r |
|---|---:|
| 5 | .295044765950 |
| 6 | .287082854132 |
| 7 | .282120412599 |
| 8 | .278083074241 |

Please independently audit the projection labels, the convex secant on U², swapped angular errors and the d·d′ radial loss. Check the Haar argument (four classes possible for n≥6) and §5's genuine two-chord examples at r+10⁻¹². These attack only a forbidden interval spanning the critical angle.

Replay both exact scripts and SHA256SUMS as in §4. [check.py](check.py) uses tensor Bernstein coefficients and 16 mutations. [verify.py](verify.py) independently uses adaptive boxes and verifies the limiting witnesses. [PILOT.md](PILOT.md) and [pilot.py](pilot.py) are numerical, not inputs to the theorem; no third-phase claim.