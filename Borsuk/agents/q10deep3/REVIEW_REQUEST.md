# Q10 actual lists: exact peeling test and angular-window extension

**Review requested.** At the specified Hall-bad frame, the 249-point fixture peels completely from its actual lists. In general, even degree peeling *plus removal of bipartite components* cannot be required to empty the kernel in some frame at the working threshold. A uniform low-list extension below uses flexible 45° windows and actual A loans rather than Hall or rigid sector labels. General adaptive extension is open.

Use radius 1, diameter √3, `D²=3−1/65536`, `H=2/5`, `η=1/20480`, and the fixed top/strip, patch, high and central loans of [q10deep R1](../q10deep/REVIEW_REQUEST.md). A far edge has square ≥D². Put `L=max_i a_i·w`, `z=c·b`, `p=b−zc`, `m=max_j f_j·p`. Residuals have `L+z−m≤H`. The low cutoff is `R_l²=769/1024`. Each actual list initially includes all B's and exactly those A's not deleted by far fixed points.

## 1. Prescribed falsification test: empty kernel (certified)

Use the exact [249-point coordinates and graph](../q10deep2/REVIEW_REQUEST.md), with `c=c₀` and rays at `120°j` from `e₀`. This frame is Hall-bad by the inherited proof. Resolve the W ties of the positive tip and any fixed bridges to A₁. [peel.c](peel.c) builds the reviewed graph and bounds the actual frozen tests with its directed integer intervals; indices are in [MINIMAL_FAILURES.md](MINIMAL_FAILURES.md). A₀/A₁/A₂ fix respectively 7/6/2 points. Of the 234 residual vertices, the negative tip has three choices, 17 have five and 216 have six. Every other residual vertex initially has list size minus residual degree ≥3. Delete all 233 nontips in index order, then the tip. Reverse insertion supplies an explicit proper actual-list colour assignment, checked edge by edge. No core remains to minimize. This is one exact frame, not a frame sample; fixed-test and graph checks use no floats. The graph, lists and result apply on the whole squared interval `[D²,3]` since the designated edges equal 3 and all other pairs are below D².

Replay from repo root:

```sh
D=Borsuk/agents/q10deep3
export
clang -std=c17 -O2 -Wall -Wextra -Wpedantic -Werror \
  -Wconversion -Wshadow -Wstrict-prototypes -fsanitize=undefined -fno-sanitize-recover=all \
  "$D/peel.c" -o "$D/peel.bin"
"$D/peel.bin"
"$D/peel.bin" --mutate  # expected exit 1
rm "$D/peel.bin"
```

Mutation hides the positive A₂ pin from the deletion mask, losing the mandatory A₂ deletion at the negative tip. Exact W owners follow from the symbolic W coordinates (`±v a₀` for mesh, `−a₀/2` for tip, `a_i/4` for pins). Outside the top/strip/high regions, the central loan is excluded by norm >.73, and patches by norm <.97 or height <.47. The norm and strict score tests are checked independently in the replay.

## 2. Angular separation and a pointwise low-list extension

**Claim.** Each endpoint of a low–low residual far edge has `|p|>1/6`; the smaller angle between the two lateral directions exceeds `7π/8`. Consequently any lateral arc of width at most `7π/8` is independent on residual low vertices incident to low–low edges, in every frame.

For a far pair `x,y`, `|x+y|²≤4R_l²−D²=257/65536`, so `|x+y|<.063`. Write `v=w_x+w_y`, `s=z_x+z_y`, `q=p_x+p_y`. If `u=min(|p_x|,|p_y|)≤1/6`, the equilateral support width gives `m(p_x)+m(p_y)≤√3 u+|q|` (use Lipschitz continuity of m and evaluate `m(p)+m(−p)` at the shorter p, noting the triangle's diameter √3). Similarly `L(w)+L(−w)≥(3/2)|w|` by projecting the closest equilateral side line. For both endpoints,

`(3/2)|w| ≤ L(w_x)+L(w_y)+|v| ≤ 2H+√3 u+|v|+|s|+|q| < .8+√3(1/6+.063)<1.2`.

Both lateral norms are `<1/6+.063<.23`. If both heights are negative their magnitudes are below .063, hence both squared norms are `<.8²+.23²+.063²`. Otherwise take the nonnegative endpoint and put `a=|w|`. Then `0≤z≤H-L+m≤.63−a/2`. Its squared norm is at most `a²+(.63−a/2)²+.23²`, maximized at 0 or .8 by convexity, and at most .7458. Both cases contradict `|x|,|y|≥D−R_l>1.732−.867=.865` (the decimals are rational bounds). This proves `|p|>1/6`. With θ the smaller angle, `|q|²=(|p_x|−|p_y|)²+2|p_x||p_y|(1+cosθ)`. Hence `cosθ≤−1+18·257/65536<−.925<−cos(π/8)`; the last inequality follows by squaring `cos(π/8)=√(2+√2)/2` with `√2<1.415`.

**Window lemma.** Provisionally colour the residual high graph from its actual lists, then recompute the low lists by deleting the labels of *all* far high neighbours. In a non-singleton connected low component place three consecutive arcs of widths `π/4,7π/8,7π/8`. Choose two distinct labels p₁,p₂; require respectively p₁,p₂ on the two wide arcs and **any** label outside `{p₁,p₂}` at each point of the short arc, not necessarily the same label. This suffices for actual extension: use the required wide labels, choose any listed allowed label on the short arc, and apply the angle bound inside each arc. Across arcs the palettes are disjoint; between low components no edge exists. Endpoints may be allocated with half-open arcs; requiring the respective tests on closed arcs is also sufficient. Singleton components only need a nonempty updated list and no angular coordinates. Bipartite low components can instead use any two labels common to all their updated lists. This is a different sufficient rule from sector-Hall: it uses actual A loans and different low colours within one angular window.

In particular if the high neighbours of a component use at most one reserve B₀, the wide arcs can use the other two reserves. The *bad* points for the short arc are exactly those with no remaining A and no B₀. Only these points must miss a 45° window; high-neighbour angular coverage alone need not be avoided. On the 249-point frame in §1 the sole residual high vertex uses B₀. Its low neighbours have bearings among `60°k`, so the closed window `[7.5°,52.5°]` works even without A on the short arc. On the original [71-point ring](../q10deep/REVIEW_REQUEST3.md#2-exact-alternating-ring-hall-not-list-colouring-fails) at its bad axis, there are B₀ deletions from its high apex at all north bearings (maximum gap 11.25°), but no A deletions at the low ring from any fixed or high point once the apex takes B₀. Thus every short arc is usable, using A₀ when B₀ is deleted. Both controls use actual lists with the inherited fixed top and loans, not the failed component-Hall criterion.

## 3. Exact all-frame barrier to emptying the trimmed kernel

**Claim.** At every fixed squared threshold in `[D²,3)`, some finite admissible input has a non-bipartite degree kernel in every frame, even if one alternates strict list-degree deletions with deleting whole bipartite components. It nevertheless extends in every frame. First give explicit coordinates at D; larger thresholds use a finer finite ring. No barrier at exact diameter.

Use the three contacts and only extras on the sphere `w=0, |b|=r=√3/2`. All cross pairs among extras have distance ≤2r=√3, and each contact–extra square is 7/4; the contacts give diameter √3 and radius 1. For each nonzero integer `u∈[−2,2]³`, put `n=u/|u|`. Choose `e` by normalizing `n×e_i` for the least coordinate axis not parallel to n, and put `f=n×e`. In this plane include the regular 4095-gon at radius r, with angles `2πj/4095`, `0≤j<4095`. The coordinates are exact algebraic (roots of unity and normalization). A common point from different planes is included once.

Given c, round the coordinates of `2c` to integers to obtain a nonzero u with `|u/2−c|≤√3/4`. Its normalized direction n satisfies `c·n>0` and `sin∠(c,n)≤√3/4` by orthogonal projection of c to the line of u. The chosen plane's sites have `|z|≤r√3/4=3/8`. Any extra far neighbour y anywhere on the carrier obeys `|x+y|≤1/256` because both norms equal r. Hence it has `|z_y|≤3/8+1/256<H−η`; it is outside the high band, central ball and patch balls (norm r<.97). The sites themselves obey the same strict tests. Contact comparisons are short. Thus each selected site really has all six labels against *all* frozen points, independent of tie choices.

On the selected plane, squared distance falls short of 3 by `3 sin²(β/2)`, where β is angular distance to the antipode. At the six offsets `2045,…,2050 mod 4095`, `β≤5π/4095<1/256` by `π<22/7`, so the deficit is `<3/512²<1/65536`. Otherwise `β≥7π/4095>1/200` by `π>3`; then the deficit is `>3(.99/400)²>1/65536` by monotonicity and `sin(1/400)>.99/400` (Taylor bound). The induced graph is 6-regular and contains the Hamiltonian odd cycle of step 2047, since `2·2047=4095−1` implies coprimality. No vertex of it can be the first removed by either trimming rule. With just the selected plane and contacts, removal of any one site starts a degree-five cascade through the connected graph, so this fixed-frame witness is deletion-minimal. Also, its neighbourhoods are distinct cyclic intervals of length six (their first sites differ), so no vertex can copy a dominating non-neighbour's colour by neighbourhood containment. This extra assertion is only for the single-plane fixture. Three-reserve extension on the selected plane and on the entire carrier follows from the reviewed low-shell theorem. The barrier is to the trimming argument, not the actual lists.

For any larger threshold E<√3, put `β_E=2 arcsin √((3−E²)/3)`. Choose odd N strictly between `5π/β_E` and `7π/β_E` (interval length >2 since `0<β_E<1/128`). Replace 4095 by N. Exactly six offsets meet `β<β_E`; the step `(N−1)/2` again gives the Hamiltonian odd cycle, and all other arguments are unchanged. At smaller thresholds the D witness still has the non-bipartite min-degree-six subgraph (lists have at most six choices). Thus changing the fixed strict margin alone cannot make empty trimming a universal proof. The full compact sphere contains all these carriers and still extends at D in every frame.

## 4. Precise missing selection lemma and scope

A sufficient new kernel lemma: at **one uniform D<√3** (e.g. this D), find a frame and a proper actual-list colouring of the residual high graph such that **every** updated low component has a window assignment of §2 or a proper two-label bipartite assignment, with singleton lists nonempty. The degree check in §1 cannot establish this (nor the original extension theorem) by itself, by §3. The geometric gap in the window route is to control the *joint* A/B deletions after high colouring: in the common-two-reserve case one must find a 45° arc avoiding all points simultaneously denied the third reserve and every A, or colour the angularly spread exceptional components by another actual-list argument. A clustered Hall estimate is not a premise. No such universal high/frame selector or all-frame failure of actual lists is shown.

All positive bounds are at this fixed D, i.e. `T=D/√3<1` in diameter-one units. The pointwise rules apply directly where the requisite frame/high assignment exists on a compact input; a universal finite result would instead transfer by reviewed [R1 §5](../q10deep/REVIEW_REQUEST.md#5-missing-lemma-and-bridge), adjoining contacts then applying graph-colouring compactness (no common limiting frame needed for Q10). The finite obstruction is already compact and concerns only the trimming rule at D. No endpoint or Lean claim.
