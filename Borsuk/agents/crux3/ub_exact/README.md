# ub_exact — exact Open4 adversaries for the union bound (agent crux3)

Each JSON is an EXACT finite set in the Open4 regime: four rational contacts on the sphere |q|² = R2 (R2 rational, field "R2"),
positive barycentric weights for the centre 0, every other point rational and strictly inside the ball, all pairwise distances
≤ 1 (checked in Fractions by exactify.py). So the smallest ball is B(0, √R2), the set has a 4-contact and no 3-contact representation.
Fields: config, R2, weights, contacts, points (strings "a/b"; contacts first), E = {T: {E, P_good, far_pairs}} measured for the
central simplex fan at 0 (closed cells argmax ⟨x, Q v_k⟩) on 20,000 Haar rotations (numpy default_rng(12345)); E is numerical.
Built from greedy adversaries (ub4.py: add the admissible point blocking the most good rotations), points shrunk by 1 − 10⁻⁷.
None has an exact unit pair, so E at T = 1 is 0; they are adversaries for UB(T) with T < 1.

| file | configuration | R2 | points | E(0.999) | E(0.99) | E(0.95) |
|---|---|---|---|---|---|---|
| open4_short0365_E0999.json | short-edge vertex (five edges 1 − 10⁻⁹) | 73/200 | 168 | 0.671 | 0.726 | 1.325 |
| open4_short0368_E0999.json | short-edge vertex (homothety of the float instance to r = 0.368; edges < 1) | 46/125 | 154 | 0.607 | 0.703 | 1.328 |
| open4_short036_E0999.json | short-edge vertex | 9/25 | 182 | 0.628 | 0.693 | 1.378 |
| open4_reg036_E0999.json | regular tetrahedron | 9/25 | 160 | 0.536 | 0.632 | 1.361 |
| open4_crux4_E0999.json | regular, r = 1/3 | 1/3 | 172 | 0.207 | 0.302 | 1.175 |
| open4_neardeg_E0999.json | near three-contact degeneration (weights 0.323/0.333/0.333/0.0099) | 1/3 | 186 | 0.209 | 0.277 | 1.086 |
| open4_pyr004_E0999.json | light-contact pyramid λ₄ = 0.04 | 1/3 | 190 | 0.217 | 0.290 | 1.071 |
| open4_reg032_E0999.json | regular | 8/25 | 102 | 0.025 | 0.046 | 0.733 |
| open4_short0365_E095.json | short-edge vertex (greedy at T = 0.95) | 73/200 | 260 | 0.380 | 0.595 | 1.795 |

Also exact, with certified far-graph obstructions (cert/um_*.json, cert4u.py): their best central fan equals t(X) ≈ 0.875–0.924 and
E(0.999) ≤ 0.146 (STATUS.md table).
