# Q10: tangent wheels and an actual-list repair

**Review requested.** Any subset of the high spherical wheel, even perturbed by `10⁻⁶`, accepts arbitrary compatible low additions in the apex frame. The repair colours only the low vertices that actually lose their sector's reserve, not entire low components. A wheel retaining the earlier five-colour pressure cannot have an odd low component even after rim thinning. A weaker tangent wheel has exact mixed edges from two reserves to an odd low component; its lists extend at both thresholds. No unrestricted frame selector.

## 1. Setup and high colouring

Use the reviewed [top and loans](../q10deep/REVIEW_REQUEST.md), [low-sector independence and neighbourhood bound](../q10deep/REVIEW_REQUEST2.md#1-low-shell-theorem-all-frames), and [wheel](../q10deep3/REVIEW_REQUEST2.md#5-all-frame-obstruction-to-a-universal-single-high-reserve). Normalize radius 1, diameter `√3`. Put `r=√3/2`, `ε=1/65536`, `D²=3−ε`, `R_l²=769/1024`, `M=D²−1−R_l²>1.249`, `δ=.063`, `H=.4`, `η=1/20480`. An edge means squared distance ≥`D²`. Low means squared norm ≤`R_l²`. Two low edge endpoints satisfy `|x+y|<δ` by `|x+y|²≤257/65536`; two neighbours of a low vertex have distance `<√2` by the reviewed neighbourhood bound. Decimals below are rationals.

Use unit contacts `a_i`, `g∈W` with `a_1=−a_0/2+r g`, `a_2=−a_0/2−r g`, and an axis `c∈Π`. Let `h=−a_0/2+r c`, `v=r a_0+c/2`. The wheel rim is

`Y(t,q)=−h/2+r(t v+q)`, `q∈Π∩c^⊥`, `t²+|q|²=1`.

Its points are unit and at squared distance 3 to h. Their `a_0` coordinate is `(1+3t)/4`, their height in frame c is `r(t−1)/2`, and their lateral coordinate is `r q`.

**Claim.** Let X be any admissible input with the contacts, and all other high points within `ρ=1/1000000` of h or the rim. Then at axis c and any roll, with any allowed prescribed ties, the actual lists extend at D. No required low shape, component size, or neighbourhood type. The proof works even if h or any rim sites are virtual.

Points near h are strictly top: their height exceeds `.865`, and lateral norm ≤ρ. For near-rim points, neither high-band nor patch nor central loan is possible (height ≤ρ, norm ≥`1−ρ`). An owner `i=1,2` has support ≤`.25+ρ`, so its strip score is ≤`.25+2ρ`; any fixed near-rim point is therefore A₀. Give every residual near-rim high point its projected 120° sector's B, using any consistent ties. For a far pair of them with rim references `Y(u),Y(u')` (`u=t v+q`), `|Y(u)−Y(u')|≥D−2ρ`, so `|u+u'|²≤(ε+4Dρ)/r²<.0055²`. If the actual pair shares a sector, the sum of its two lateral lengths is ≤`2r|u+u'|+4ρ` (dot the sum with the common ray). Thus each reference has `|q|<.012`. Their t's have opposite signs, with the positive one >`.999` by the norm and antipodal-sum bounds. Its actual point has `L+z−m>.98>H`, contradiction. This verifies the high assignment and its actual lists (all B's were available before assigning residuals).

## 2. Repair only the conflicting low vertices

For a residual low x, write `λ=a_0·x`, `γ=g·x`, `z=c·x`, `p=P_(Π∩c^⊥)x`, `s=|p|`, `α=h·x`, `β=v·x`. Thus `λ=rβ−α/2`, `z=rα+β/2`, `N=|x|²=α²+β²+γ²+s²`. Use the same sector assignments on low vertices. Define P to be exactly the low vertices with a far residual high neighbour in that same sector. Outside P use the sector's B; those assignments are proper by the low-sector theorem. A-low loans on P cannot conflict with any residual high colour (all are B).

If x belongs to P and y is such a high neighbour with rim reference Y, `|x−Y|²≥D²−4ρ`. The angle of the actual high lateral direction with p gives `p·q≥−s|q|/2` for an exact rim point. **For displaced points use the actual lateral vector** in this angle inequality: for `p_y=r q+e`, `|e|≤ρ`, it gives `p·q≥−s|q|/2−3sρ/(2r)`. Hence, writing `Q=√(3β²+3s²/4)`,

`F(x)=α+Q ≥ M−4ρ−3sρ >1.249`.

(The inequality follows from `|x−Y|²=1+N+α−√3(tβ+p·q)` and maximizing over t.) Also `Q<1.502`, hence `α>−.253`. F is 2-Lipschitz: it is the support function of vectors `h−√3 t v+r√(1−t²)e` for `−1≤t≤1` and unit lateral e, of length ≤2. If x,y in P form a low edge, `F(−x)>1.249−2δ`, so `Q>1.186`. Since `Q²≤.75R_l²+2.25β²`, both endpoints have `|β|>.61`; their β signs are opposite. No connectivity or two-colouring assumption on the full low graph is used.

**Actual A tests.** The only possible fixed A₁/A₂ witnesses at x in P are the corresponding contacts, near-apex points and fixed low points. Near-apex points are short to x: their distances to its far near-rim neighbour exceed `√3−2ρ>√2`. The contact a_i is short if `−a_i·x<M/2`. A far fixed low point y has `|x+y|<δ`; it is not a patch (its norm is too small) or central loan (its norm is too large for that loan by `D−R_l>.865`). Thus only strip and high-band owner loans can matter. Either test below excludes its A_i:

- If `(a_i−a_0)·x>√3 δ`, then at y, `a_i·y<a_0·y`; i is not its W owner.
- Its i-strip score is bounded by `−a_i·x−z−s/2+1.5δ`. Indeed take the linear upper bound on that score with lateral support vector of length 1/2 opposite p in the inscribed disc of the ray triangle (any such vector at p=0). Its normal `(a_i,c−g')` has norm 3/2. Evaluate at `−x` and use `|x+y|<δ`.

**Every x in P has at least one of A₁,A₂.** Choose the label matching the sign of γ (A₁ for nonnegative). Its contact is short since `−a_i·x=λ/2−r|γ|≤R_l/2`. If `|γ|≥δ`, every far low y has the opposite sign, forbidding that owner. If `|γ|<δ` and `λ<−.11`, the owner exclusion holds for both labels: `−1.5λ−r|γ|>.165−.867δ>√3δ`. Otherwise `β>−.274` from `λ≥−.11`, `α>−.253`; thus `z>−.357` and no far low y reaches the high band.

In this last case `s>.11`: otherwise the residual test gives `λ+z≤H+s≤.51`. For `β≤.35`, the bounds on β and s in Q give `α>.635`, so `λ≥−.11` implies `β>.239`. Then `(r+.5)β+(r−.5)α>.558`. For `.35<β≤.45` one gets `α>.463` and `λ+z>.647`. For `β>.45` use `α>−.253` to get `λ+z>.521`. These all contradict `.51`. Now the strip score bound for either label, using `λ/2−z=−(r+.25)α+(r/2−.5)β`, is at most

`1.117·.253+.067·.274+.867δ−.11/2+1.5δ=.395080<H−η`.

**Every nonisolated vertex of P has both A₁ and A₂.** For `β<−.61`, `λ<−.401`, `|γ|<.616`, so both contacts are short. If `|γ|≤.55`, the owner exclusion margin is `>.6015−.867·.55>√3δ`. Otherwise `Q²≤3(.751−.55²)`, giving `Q<1.16`, `α>.089`, `λ<−.572`; the margin is `>.858−.867·.616>√3δ`.

For `β>.61`, residuality gives `s≥(r+.5)β+(r−.5)α−.4`. The successive bounds below use `N<.751`, `Q²≤.75(.751−γ²)+2.25β²`, and `α>1.249−Q`. To exclude the proposed β cutoff, insert it and the previous α bound into the lower bound on s, then add `β²+s²+γ²`.

| Assumptions | β upper | Q upper | α lower |
|---|---:|---:|---:|
| `α>−.253` | .72 | 1.316 | −.067 |
| `α>−.067` | .70 | 1.291 | −.042 |
| `α>−.042` | .69 | 1.279 | −.030 |
| `α>−.030`, `|γ|>.36` | .65 | 1.191 | .058 |
| `α>.058`, `|γ|>.41` | .63 | 1.154 | .095 |

After row 3, `s>.422`, `|γ|<.449`, `z>.278`, so the high band cannot supply a far low witness, and the strip bound is at most `1.117·.030+.867·.449−.422/2+1.5δ<.307`. For contacts use `−a_i·x≤.4335β−α/4+.867|γ|`. If `|γ|≤.36`, row 3 makes this `<.619`; if `.36<|γ|≤.41`, row 4 makes it `<.623`. Both are below `M/2`. The case `|γ|>.41` is impossible: row 5 gives `s>.468`, hence `N>.61²+.41²+.095²+.468²>.751`.

Colour nonisolated P by A₁ at positive β and A₂ at negative β. Isolated P use the sign-matching available A above. These are proper on P and avoid all actual fixed A deletions. This finishes the proof for the wheel tube, finite or compact, with diameter bound `D/√3` in original units. It does not require a palette separation of entire bipartite low components.

## 3. Why the five-colour wheel cannot retain its obstruction and gain an odd low core

Assume here the exact wheel (h present, arbitrary rim subset, include a₀ as the rim direction v, plus a₁,a₂). If its high graph at D needs at least five colours, the rim directions form a chord `1/20`-net of the unit sphere in `V=span(v,Π∩c^⊥)`. To prove the contrapositive, start with a hole of radius `1/20` around n. Move n by chord ≤`1/50` away from either of `±v` if necessary to a centre n' at chord ≥`1/50` from both (along their great circle, any great circle through v when coincident). The new hole has radius `3/100`. Colour the rim by three sectors in `n'^⊥∩V`. A far same-sector pair would have `|u+u'|≤√ε/r`; its two lateral norms sum to ≤`2√ε/r<.01`, so both are near opposite poles, one within chord `<√2·.01<.03` of n'. Impossible. Choose a sector centred on the projection of v, whose norm is >`.0199`. All rim vertices far to a₁ or a₂ have `t≥1−4ε/3` by their squared contact distance `9/4+3t/4`; their directions are at chord `<.0064` from v. Their projections lie in that same sector (distance less than half the central projection's norm). Use a fourth colour on h and a₁ (short pair), and either other sector's colour on a₂. This colours the high graph with four colours as asserted, independent of prescribed lists.

For a low edge endpoint x define `b=|P_Vx|`. Apex compatibility gives `α>−.626` from `|x|>.865`; its partner and `δ` also give `α<.689`. Net compatibility gives `α+√3 b≤2−N+√3 b(1/20)²/2<1.254`: a direction within chord `1/20` loses at most `(1/20)²/2` in its dot product with the maximizing direction. The function is 2-Lipschitz (support of `h+√3 u`). Applying it to the low partner gives `−α+√3 b<1.254+2δ=1.38`. Thus `α²+b²≤1.38²/3=.6348` by convexity of `k²+(1.38−k)²/3` on `[0,.689]` and comparison of its endpoints. This forces `|γ|>.33`, with opposite signs on partners. The low graph is bipartite even before freezing. In particular the original five-colour mechanism cannot force two high reserves while touching any odd low component, even with arbitrary rim thinning that preserves that chromatic obstruction. No such inference from a four-colour wheel or from actual-list pressure alone.

## 4. Exact positive controls and checker

**Tangent odd core.** Use orthonormal lateral e₀,e₁, `n=65`, `m=1025`, `d=π/(2n)`, `R=r/cos d`, `μ=(2−R²)/(2r²)`, `u=μ e₁+√(1−μ²)g`. Add low sites `x_j=R[cos((4j+1)d)u+sin((4j+1)d)e₀]` (`0≤j<n`) and exact high rim sites `Y(cos(2πk/m), sin(2πk/m)e₁)` (`0≤k<m`), plus `Y(0,±e₁)`, h and the fixed contacts. These are exact algebraic coordinates. Low-site chords of steps 32 and 33 equal `2R cos d=√3`, and all others are below D; the low graph is one odd cycle at both thresholds. The high ring step 512 is far at D (`3 cos²(π/(2m))>D²`), hence its graph needs ≥3 and h forces ≥4. Rim distances and contact bounds are as in the exact wheel. The checker verifies low norm and strict low/contact and apex comparisons.

For a low site and a rim point write `U=x_j·u`, `q=sin(2πk/m)` (or ±1). The squared distance is `1+R²−2r μ q U`. Since `|U|≤R cos d=r`, this is ≤3; equality requires `q=±1` with the opposite extremal U, attained by `x_0,x_32` respectively against `Y(0,−e₁),Y(0,+e₁)`. At D there are also two grid sites near each tangent (checked); all six neighbours stay residual. In the frame with rays `r e₁+e₀/2, −r e₁+e₀/2, −e₀`, high sector assignments delete B₁ at `x_0` and B₀ at `x_32`, at both thresholds. No low point freezes or loses an A, and all other low lists are full. Original sectors colour the low polygon, since the deleted B is opposite the chosen one. Thus an odd low component really sees two different reserves in this proper high sector colouring. It is not unavoidable: in the same frame choose A₁ at h and recolour the entire negative-bearing residual rim from B₁ to A₂. The group is independent (it is the same high sector); only a₂ is fixed A₂, and every rim vertex far to a₂ is strictly top by `t≥1−4ε/3`. The odd component then sees only B₀, loses A₂ instead of B₁ at `x_0`, and still takes its sectors. The ≥5 barrier above explains why the inherited wheel forcing cannot be kept in this test.

**Strict same-sector loss.** In the apex frame with first ray e₀ use the contacts, h, `y=Y(−√(1−q²),q e₀)`, `q=.001`, and `x=αh+βv+p e₀`, `α=.14`, `p=.55`. Let β be the positive root of `β²+√3√(1−q²)β+α+α²+p²−√3 qp−2=0`; this gives `|x−y|²=3`. Both strictly choose B₀ by sector and are residual. Give y B₀; then x loses B₀ but still has A₁ (far only to y). The only other edges outside the contact triangle are h to a₀, h to y, and y to a₀ only at D. The checker verifies these bounds. This control uses the P-loan itself, not just safe low sectors.

**Replay.** From the root, set `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1`; use `D=Borsuk/agents/q10deep4`, then:

```sh
bash .scratch/memcap.sh 290 10 clang -std=c17 -O2 -Wall -Wextra -Wpedantic -Werror \
  -Wconversion -Wshadow -Wstrict-prototypes -fsanitize=undefined -fno-sanitize-recover=all \
  "$D/wheel.c" -o "$D/wheel.bin"
bash .scratch/memcap.sh 290 10 "$D/wheel.bin"
bash .scratch/memcap.sh 290 10 "$D/wheel.bin" --mutate  # expected exit 1
rm "$D/wheel.bin"
```

Normal: 65-cycle, mixed 6/2, masks 47,55 at both thresholds (bits A₀,A₁,A₂,B₀,B₁,B₂); the high A₂ loan changes these to 59,55. Mutation omits the B₁ deletion on the exact edge at `x_0`: 63,55 at diameter, exit 1. Directed intervals inherit `2^−28` scale. The sine routine reduces exact indices to `[0,π/2]`, uses the first nine alternating terms with error below `2^−28`; π is bracketed by `3141592653/10⁹` and `3141592654/10⁹` (Machin identity with 8 and 3 arctangent terms, alternating remainder). Exact distances 3 use the identities above, not floating tests or interval overlap.

## 5. Remaining implication

**General conditional repair.** Given any frame/proper high actual-list colouring, let P be the low vertices denied their projected sector B, and update A lists against all high and frozen neighbours. If every isolated vertex of P has a surviving A and each nontrivial component of P has two disjoint surviving A palettes on a bipartition (each vertex meets its side's palette), colour P by these loans. Its complement uses the original B sectors, independent by the low-sector theorem; the A/B palettes are disjoint across this cut. This tests only the actual conflict graph P, not Hall or a whole-low-component window.

**Missing selector.** For arbitrary admissible input, choose one frame and proper high colouring satisfying those P conditions, or otherwise guaranteeing the original whole-component actual-list extension. The wheel proof supplies high sector independence and the β/A bounds on P only inside the wheel tube. A uniform finite selector would transfer by the reviewed finite-margin bridge. Endpoint and full row remain open; no Lean claim.
