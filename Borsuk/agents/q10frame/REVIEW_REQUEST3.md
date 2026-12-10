# Q10: overlapping pressure, thin-strip selector

**Review requested.** One exact 185-point doubled odd cycle has genuinely overlapping actual B deletions, yet extends in every frame and tie. Compatible rotated copies cannot amplify it. A different low three-colouring, a thin strip between the original rays, screens entire high pressure groups at a common strict threshold. It supplies an open region even after arbitrary admissible low additions and for an explicit class of perturbed high inputs. The unrestricted selector remains open.

Use the [reviewed freezing rules and radius split](../q10deep/REVIEW_REQUEST2.md): radius 1, contacts `a_i`, diameter √3, `D²=3−ε`, `ε=1/65536`, `H=.4`, `η=1/20480`, `R_l²=769/1024`. Keep the top/strip, band, patch and central loans. Write `x=(w,p+zc)`, `L=max a_i·w`, `m=max f_j·p`, `S=L+z−m`. Residuals have `S≤H`. A far low pair has `|x+y|<δ=.063` and each norm `>D−R_l>.865`; set `μ=D²−1−R_l²>1.249`. Far means distance ≥D. All bounds below include equality at D.

## 1. Complete overlapping-pressure test

Let `ρ=√3/2`, `e` be a unit W vector orthogonal to `a₀`, `c₀` a transverse unit normal and `g_j` the 45 equally spaced unit directions in its orthogonal plane, `g_(j+1/2)` the half-step directions. Put `N=45`, `J=22`, `E=.001`, and

- `R²=(3−ε/2)/(4cos²(π/(2N)))`, `U=R²+E²`, `P=(2−U)/(2R cos(π/N))`;
- `T=(1+√(9−12P²))/4`, `Z=(1−T)/√3`;
- lows `X_j^σ=(σEe,Rg_j)`, clones `Y_j^σ=(Ta₀,−P g_(j+1/2)+σZc₀)`, apexes `V^σ=(−a₀/2,σρc₀)`, with `σ=±1`.

Adjoin the three contacts. The lows have squared norm `U∈(.75,R_l²)`; the other points are unit (`T²+Z²+P²=1`). Radius 1 is forced by the mean of squared distances to the contacts. The complete distance replay certifies 16,384 short, 180 strictly near and 456 exact diameter pairs. The strict-near edges are exactly low step `±J`, with all four sign pairs: their squared distances are `3−ε/2` or `3−ε/2+4E²`. The diameter edges are the contact triangle, apex pair, each apex to `a₀` and all opposite-sign clones, and each clone to both signs of its two successive rim indices. These equalities use `V^−·Y_j^+=−T/2−ρZ=−1/2` (also reversed), `a₀·V^σ=−1/2`, and `2PR cos(π/N)=2−U`; interval containment is only a consistency check. Thus admissible. The low far graph is a doubled 45-cycle (each step edge replaced by `K₂,₂`), with degree four, not a cactus.

**Actual overlap.** At `c=c₀`, align `f₀` with `−g_(1/2)`. The two signs in each of the columns `N−1,0,1` are strictly residual: `T+Z−P cos(2π/N)<H−η`, heights `<.21` and W magnitude `>.63`. All lows are residual; only `V⁺` of the apexes is top. Keep either allowed owner A₁/A₂ there. Assign `Y_0^+→B₀`, `Y_0^−→B₁`, every other residual clone → A₀, and `V^−→B₂`. This is proper high, with every A₀ available by the next paragraph. Each of the four lows in columns 0 and 1 starts with all six colours; both central clones are neighbours, and its other two clone neighbours use A₀. The actual mask is `63→38={A₁,A₂,B₂}`. The two B pressure groups overlap on all four sites; adjacent *columns* in cyclic index order are not being assumed low-far.

**Every frame, every tie.** Low points can freeze only to their unique W owner A₁ or A₂: their norm excludes patches and central loans. Apexes avoid those loans too and have precisely the W tie A₁/A₂; at most one can be frozen, since `S(V⁺)+S(V⁻)≤.5<2(H−η)` and a band loan of one gives the other height `≤−.7`. The clones have unique W owner A₀ and avoid patch and central loans. Their only possible far frozen neighbours are apexes or lows, never A₀. Therefore simultaneously give all residual clones A₀. Give the residual apexes different reserves by sign, and one proper alternating-then-third B colouring to the step-`J` odd cycle, identically on both twins and restricted to the residual lows. No low-apex edge exists. The frozen subgraphs are already proper by the reviewed bounds. This assignment works even on frame boundaries: every legal tie was included, without selecting favourites.

**What fails.** If no noncontact may use A *and none is preassigned*, the bare graph is not three-colourable. The two apexes take different B labels; call the third `b`. In either low sign copy, on every pair of consecutive cyclic indices `j,j+1`, using `b` at exactly one endpoint would force both clones to the same remaining colour, which one apex forbids. Thus `b` occurs on all or none of the low sign copy, contrary to its odd step cycle. This rules out every high reserve assignment on that bare graph, not the actual-list problem (some noncontacts freeze, and the clones can borrow). See [minimal subcore](MINIMAL_FAILURES.md).

## 2. Compatible whole-copy fusion is rigid

Allow one common orthogonal motion on each of W and Π for the noncontacts of a copy, with the contact set kept. If its union with the seed is admissible, fix any rotated unit rim direction `h=v+uc₀`. Choose the rim twin with nonpositive `a₀·w`. The original clones of both signs impose

`max_j g_(j+1/2)·v + (Z/P)|u| ≤ cos(π/N)`.

Indeed expand the diameter inequality and drop the nonpositive contribution `T a₀·w` to the dot product. The maximum is at least `cos(π/N)|v|`. Thus `√(1−u²)+γ|u|≤1` with `γ=Z/(P cos(π/N))∈(.2,.3)`. A nonzero `|u|` must be at least `2γ/(1+γ²)>.36`. If the rotated plane is tilted, its nonzero projected height sinusoid has a zero direction; the nearest sampled direction (or its next neighbour at an exact zero) has `0<|u|≤2π/N<.14`, a contradiction. So the planes agree. At `u=0` the halfplanes in the display define `conv{g_j}` (their lines support its consecutive sides); its only norm-one points are its vertices. Hence the rotated rims have the same transverse directions. At each such direction, the matched exact clone constraints force both W twin shifts perpendicular to `a₀` (their signed `T a₀·w` must both be ≥0). Likewise each rotated clone's matched rim constraints force its W shift perpendicular to `e`; its norm is `T>.63`, so `−Ta₀` would violate the unit constraint to `a₀`. The common W motion fixes `a₀`; `e` and `c₀` may reverse but both signs were included. All roles coincide. This excludes all compatible unions of these whole copies, not independent arbitrary motions of their points.

## 3. Thin-strip lemma and a sufficient selector

For a given frame choose a transverse planar unit ray `g` halfway between two of its original `f_j`, and a unit perpendicular `e_g` in that plane. Write `u=g·p`, `v=e_g·p`. Use the following low reserve classes instead of whole 120° sectors:

- B₂ if `u≥0` and `|v|≤δ`;
- otherwise B₀ for `v≥0`, B₁ for `v≤0`, with either at a tie.

**Low–low.** Suppose a far pair is monochromatic. In B₀ or B₁, `v,v′` have the same weak sign; a point with `u≥0` would then give `|v+v′|>δ`. Thus both `u<0`; coordinate sums show `|p|,|p′|<√2δ<.09` and `|p|+|p′|≤√2|p+p′|`. In B₂ both `u≥0`, so `u,u′<δ` and again `|p|,|p′|<.09`; moreover `|p|+|p′|≤|p+p′|+2δ`. In either case equilateral width and the two inequalities `S≤H` give

`(3/2)|w| ≤ L(w)+L(w′)+|w+w′| ≤ 2H+|z+z′|+|w+w′|+|p|+|p′| < .8+(√3+2)δ`.

The same holds for `w′`; both norms are `<.691`. The low norm lower bound yields `|z|,|z′|>.51`. One is positive (`|z+z′|<δ`) with `S≥z−|p|>.42>H`, contradiction.

**High–low screens.** Only highs with a residual low far neighbour need screening. A high B₀ point with `e_g·b≥.71` cannot be far from a low B₀: their sum has projection ≥.71 while `|x+h|²≤2(1+R_l²)−D²<.71²` on a far pair. Use the opposite sign for B₁. For B₂, at `u≥0`, `m=u/2+ρ|v|`, so every low in the strip obeys `n_i·x≤H+ρδ` for `n_i=(a_i,c−g/2)` and all i. Thus a high `h` is safe there if for some i and `λ≥0`,

`R_l · |−2h−λ n_i| + λ(H+ρδ) < μ`.  (★)

A far pair would require `−2h·x≥μ`, contradicting Cauchy and the strip inequality. In particular any high within `.012` of `V_i^−(c)=(−a_i/2,−ρc)` passes (★) with `λ=1`: the left side is `<.4+.867·.888+.867·.063+2·.867·.012<μ`. This works simultaneously for all three apex caps. Their union is independent (diameter `<.90`). Thus **any proper high actual-list assignment meeting the screens on its B colours extends**, irrespective of how often these B pressure groups overlap. Unscreened highs may use A from their actual lists; highs without residual low edges impose no low condition.

## 4. An open region with arbitrary admissible low additions

A sufficient high geometry: for a common `c₀`, besides contacts all highs are within `.01` of some `V_i^±(c₀)=(−a_i/2,±ρc₀)`, or have `w=t a_i+d` with `.63≤t≤.70`, `|d|≤.01`, `|c₀·b|≤.21`, `|p_(c₀)|≤.73`. All lows may be arbitrary admissible additions. These conditions include the doubled fixture and any compatible variants still in these boxes. For all `|c−c₀|<.001`, the apex error is `<.012`, corridor height is `<.22`, and corridor lateral norm `<.74` (orthogonal projection changes by at most `2|c−c₀|`). All rolls and W ties are allowed.

Positive apexes are strictly top, never with their own indexed Aᵢ; negative apexes are strictly residual (also outside all loans) and take B₂ by (★). Loan each residual corridor to its unique W owner Aᵢ. Same-index corridor pairs have squared distance `≤.09²+1.48²+.44²<D²`; a corridor is short to its Aᵢ contact. A positive apex of another index j has dot product with the borrower at least `t/4−.22ρ−.005−.012>−.06`, hence cannot block the loan. Corridor points cannot be patch borrowers by their W norm. It remains to check frozen lows of the same A colour. For a top/strip low `y`, put `a=a_i·w_y≥0`, `l=|p_y|`; then `a+z_y−l/2≥H−η`. If the corridor borrower has height `z_h`, bound its negative dot by

`−h·y ≤ .74l−z_h z_y−t a+.01 R_l ≤ .49l+(.5−z_h)z_y+(.5−t)a+.01 R_l−(H−η)/2 < .882 R_l−(H−η)/2 < μ/2`.

For a band owner loan `z_y≥.7`, so `l<.512` and `−h·y≤.74·.512+.23R_l<μ/2`. Central points are universally short, and low norms exclude patches. This proves simultaneous compatibility, including every allowed W tie. Now use the strip rules for all residual lows. The cap is open and the proof is pointwise, including compact inputs, with class diameters at most the same D. This removes the entire stated high geometry from the selector problem; it is not a restriction on how large or dense its low kernel may be.

**Remaining:** select a good generic chamber and proper high assignment for arbitrary admissible high geometry. In particular one need not satisfy the screens, but control is required for the high edges/actual A exclusions that prevent meeting them in a common frame, or else a kernel proof that tolerates those unscreened deletions. There is no all-chamber obstruction here, no general endpoint proof, and no row or Lean settlement. The prior finite-to-compact bridge would apply to an unrestricted uniform selector at this D.

**Replay from repo root:** `python -O Borsuk/agents/q10frame/doubles.py`; repeat with `--mutate` and `--mutate-tie`. The first must accept the pair counts and four masks; moving just the `Y₀⁺` half-step rejects a designated diameter pair, and admitting illegal A₀ at an apex tie rejects the clone loan. All-frame and open-cap statements are analytic. The replay uses outward integer intervals, Machin's π identity with alternating arctangent bounds, and the sine Taylor series through degree 17 (tail less than one interval unit on `[0,π/2]`).
