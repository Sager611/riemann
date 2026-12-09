# Wave 2: deepest vacancies force the wrong fan

**Fresh review requested.** Exact obstruction at squared circumradius `r_v=(4−√6)/5≈0.310102 < 8/25 < r_c`. One compact three-contact set makes **every** deepest-vacancy frame fail for **every** apex and tie-breaking, even when the selector searches O(4). The obstruction is not just a bad frame satisfying loose support inequalities: a true, isolated Borsuk–Ulam zero is a global optimum, and all global optima give its fan. Weaker vacancies and other balance zeros are not excluded. The reviewed contact-free floor remains 0.3043.

## Rule being tested

In `H=1^⊥⊂ℝ⁵`, with projection `P`, put `v_i=Pe_i/√(4/5)` and `w_{ij}=−P(e_i+e_j)/√(6/5)`. For support function `h_X`, first impose the three wave-1 balance equations `h_X(Qw_{0j})=h_X(−Qw_{0j})`, `j=1,2,3`. Over all such `Q∈O(H)`, minimize `M(Q)=max_{j=1,…,4}h_X(Qw_{0j})` (deeper support vacancies preferred; automatically tests both signs). Then choose arbitrary offsets `b_i` and color by maximizing `(Q⁻¹x)_i+b_i`. This allows every apex of the resulting regular simplex fan. Also refuted: the pointwise inference that *any* balance zero with fourth support ≤1/2 can be repaired by a free apex.

## Admissible set

Let `R=√r_v`, `p_a=−R v_a` for `a=2,4`, and `f_i=−R w_{i4}` for `i=0,1,2,3`. Write `E` for these six vertices. Put

`e=(1,−1,−1,−1,2)/√8`, `δ=2/25`, `ρ=377/1000`, `s=151/400`,

`G=B̄(0,s) ∩ {z: |⟨w_{0j},z⟩|≤ρ, j=1,2,3}`, `X=conv(E ∪ (δe+G))`.

- **Anchor compatibility.** The two hubs have direction dot `−1/4`; distinct `f_i` have direction dot `1/6`. A hub `p_a` and mate `f_i` have direction dot `−√6/4` if `a∈{i,4}`, positive otherwise. Thus all distances ≤1, with equality at each named hub–mate pair (`2r_v(1+√6/4)=1`).
- **Filler compatibility.** Its diameter ≤`2s<1`, and its norm ≤`δ+s<R`. The smallest axial projection among anchors is `⟨p_4,e⟩=−R√(5/8)`; the others are positive. Thus `max_{u∈E}|u−δe|² ≤ r_v+δ²+2δR√(5/8) < (1−s)²`; for the strict rational check use `r_v<.3102`, `R<.557`, `√(5/8)<.791`. Convex hull preserves both the ball and diameter bounds.
- **Contact row.** `p₂+p₄+√(3/2)f₂=0`; all three lie on the radius-`R` sphere. A positive affine combination at 0 forces this enclosing ball (average the squared distances to any candidate centre). There is no antipodal pair on that sphere since `2R>1`. Thus the least support size is three.

## Exact global optimizer

`G` contains `B̄(0,ρ)` and is centrally symmetric. For unit `d≠±w_{0j}` (`j=1,2,3`), the point `ρd` satisfies all constraints strictly, so `h_G(d)>ρ`. At each of those six normals `h_G=ρ`. Because `e⊥w_{0j}`, and all anchor projections on those six normals are ≤`2R/3<ρ`, the six values of `h_X` are also exactly `ρ`. The anchor bound follows from the two-subset dots `( |A∩B|−4/5)/(6/5)` and the hub dots with absolute value ≤`√(3/8)`.

For every balance frame the three common supports are at least `ρ+δ|⟨e,Qw_{0j}⟩|≥ρ`; they are strictly above `ρ` for any associated normal outside the six listed. Hence `M≥ρ`. At `I`, the fourth support is `<ρ`: `⟨e,w_{04}⟩=−√15/4`, the filler contributes ≤`s−δ/2`, and the largest anchor contribution is `R√(3/8)`. So `M(I)=ρ`.

If `M(Q)=ρ`, the three rotated normals must permute the original three up to signs. Their off-diagonal dots are `1/6`, so all signs are equal. They span `e^⊥`. Thus `Q=σP_πJ^k`, where `σ=±1`, `π` permutes labels 1–3 fixing 0,4, and `J` reflects in `e^⊥` (`k=0,1`). `P_π` fixes `w_{04}`. Three of the four possibilities for the fourth direction are impossible:

| Fourth direction | Anchor lower bound on support |
|---|---|
| `−w_{04}` | `⟨f₀,−w_{04}⟩=R` |
| `Jw_{04}` | `⟨f₀,Jw_{04}⟩=(7/8)R` |
| `−Jw_{04}` | `⟨p₄,−Jw_{04}⟩=(3/2)R√(3/8)` |

Each exceeds `ρ`. For the last equality, `(⟨e,p₄⟩/R)⟨e,w_{04}⟩=(5/4)√(3/8)` and `⟨p₄,w_{04}⟩/R=√(3/8)`. Thus the minimizers are exactly `P_π`; they all give the same unlabelled fan. Over SO(4), retain the even permutations only.

The identity is also an isolated regular zero in any wave-1 left-quaternion slice: near it the anchors lose strictly at the three test normals and their negatives, so the odd support differences are exactly `2δ⟨e,qw_{0j}⟩`. As linear forms in `q∈ℍ`, these are independent (the rows are proportional to `e conj(w_{0j})`) with common kernel the real axis. The nonzero differential on `T₁S³` gives a simple zero, not a whole plateau. Its antipode fails the optional fourth-support sign check (`R>1/2`).

## All apices fail; robustness

At the centred identity fan, `p₄,f_i` are a unit pair in closed cell `i` for `i=0,1,2,3`; `p₂,f₂` are a unit pair in closed cell 4. This follows by comparing coordinates: `p_a` maximizes at all indices except `a`; `f_i` maximizes at precisely `i,4`. For any offset vector `b`, an index maximizing `b_i` retains its original cell. Thus no offsets eliminate all the pairs.

This is not a tie artifact. Each centred cell contains a strict interior point of the filler (take `v_i/10`, whose distance to `δe` is ≤`.18<ρ`). Move each of its two endpoints fraction `ε` toward that point. The new endpoints in `X` are strict winners, at mutual distance `1−ε`. The cell maximizing `b_i` retains these strict winners. For any `T<1`, take `1−ε>T`: strictness persists for frames in a neighbourhood of each minimizer. Balance frames form a compact set and `M` is continuous; consequently for some `η_T>0`, every balance frame with `M≤ρ+η_T` also fails at level `T` for all apices. No finite-witness assumption is used.

**Replay:** `uv run --no-project --with numpy python -O Borsuk/agents/fantopo/vacancy2_check.py` (stdlib only). It recomputes dot products from rational projected coordinates and checks the strict bounds; the continuous optimizer argument above is separate.

**Scope.** Neither decision threshold becomes a floor. This stops guaranteeing success by (i) applying a pointwise lemma at any support-balance zero, even with all apex coordinates free; or (ii) finding the deepest four vacancies before choosing an apex. It does **not** refute searching or geometrically distinguishing weaker zeros, rotating away by a finite amount, changing the cone shapes, or Borsuk(4). An exact round should not call it an obstruction to every vacancy-based selector.
