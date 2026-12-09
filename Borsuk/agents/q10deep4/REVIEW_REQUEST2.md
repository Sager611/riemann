# Q10: competing loans and two-pressure repair

**Review requested.** Two disjoint odd low cycles can have distinct high pairs and a shared frozen pin deleting the same loan on both. Both pairs must use multiple reserves in an open axis cap, yet the full lists extend at every frame. A second exact fixture rules out synchronizing every low vertex's high neighbours at a fixed axis, and rules out minimizing high reserves there if low A loans are prohibited. The new repair covers two separated pressure groups on cactus low cores; a pinned-wheel extension covers arbitrary low geometry in its frame. No all-frame obstruction to the general selector.

Use normalization and the reviewed top/loans and low-neighbourhood bound of [R1](REVIEW_REQUEST.md). Thus `r=√3/2`, `D²=3−1/65536`, `R_l²=769/1024`, `M=D²−1−R_l²>1.249`, and low–low far edges satisfy `|x+x'|<δ=.063`. Two neighbours of a low vertex have distance `<√2`. All distance tests below use D unless marked diameter.

## 1. Two distinct odd components, two high pairs, shared A₂ pins

Use the R1 basis `a₀,g,e₀,e₁,c` and `h=−a₀/2+rc`, `v=ra₀+c/2`. Let `q₁=e₁`, `q₂=(3v+4e₀)/5`, `w=(4v−3e₀)/5`. The four tips are `y_(b,σ)=−h/2+σ r q_b`, `b∈{1,2}`, `σ=±1`. Let `n=65`, `d=π/(2n)`, `R=r/cos d`, `μ=(2−R²)/(2r²)`, `ν=√(1−μ²)`, `η=7/20`, `ζ=√(1−η²)`. Use two orthonormal plane bases

- `U₁=μ e₁+ν g`, `E₁=e₀`;
- `U₂=μ q₂−ν(ζ w+η g)`, `E₂=3 e₁/4+(√7/4)(η w−ζ g)`.

The low points are `x_(b,j)=R[cos((4j+1)d)U_b+sin((4j+1)d)E_b]`, `0≤j<n`. In each plane chords of steps 32 and 33 equal `2R cos d=√3`, so each is one odd cycle. Each `y_(b,+)` is exactly far to `x_(b,32)`, and each `y_(b,−)` to `x_(b,0)`: the low plane is orthogonal to h, and `q_b` projects onto `μ U_b`. Thus the designated squared distance is `1+R²+2r·μr=3`. The other mixed distances, including all cross-plane distances, are checked strictly below D.

**Pins.** For a scalar A write `C_A=(1−A)/(2r)`. Include the ten unit pins below, for each σ. All pin equalities follow by taking the dot with the named tip, `−A/2−r C_A=−1/2`.

| Fixed label at axis c | Pin | Exactly far tips |
|---|---|---|
| A₀ | `√(2/3)v−σ C_0 q₁` | `(1,σ)` |
| A₀ | `(7/10)h+√(12/25)w−σ C_(7/10) q₂` | `(2,σ)` |
| A₁ | `Ah+√(1−A²−C_A²)g−σ C_A q_b`, `A=99/100`, each b | `(b,σ)` |
| A₂ | `Ah−√(1−A²−2C_A²)g−σ C_A(q₁+q₂)`, `A=99/100` | **both** `(1,σ),(2,σ)` |

Within each high pair the chord is exactly `√3`; between pairs it is short. The three contacts supply the remaining three exact edges. The directed checker compares all 10,731 pairs: 151 prescribed unit identities, 10,580 strictly short pairs. Norms are 1 except the low sites (`3/4<R²<.7505`); the contacts enforce enclosing radius 1. These certificates apply to the exact diameter graph as well as D, not just to sampled axes.

**Real contention.** At c and every roll, all four tips and both cycles are residual, and every pin has the unique indicated W owner and is fixed. In fact this holds on `|c'−c|≤10⁻³`: the checker verifies low `L+z−|p|/2<.39`, tip score bound `<.21` and tip `z<−.17`, and each pin `L+z−|p|>.41` or `z>.72`. Height changes by ≤`.001`, lateral length by ≤`.002`; the low heights are `<.69`, low norms avoid patch/central loans, and non-A₀ pins are W-distance `>√.1` from patch centres. At these axes all four tips have exactly the three B's. In **every** proper high colouring there, each intact odd component sees both distinct reserves of its pair. Removing just the shared positive A₂ pin restores A₂ at both positive tips, nowhere else among the tips; both can borrow it simultaneously since they are short. A₂ pressure is real and cross-copy, not an abstract incompatibility.

**Full lists nevertheless extend in every frame.** Colour the unfrozen positive/negative tips B₀/B₁ and any unfrozen pins B₂. In each cycle order `j=32k mod 65`, put B₀/B₁ alternately for `k=0,…,63` and B₂ at k=64; restrict to the unfrozen sites. The two tangent sites are k=0,1 and avoid their respective high neighbours. This colours every possible residual induced subgraph; fixed A assignments cannot delete B on their own. So the actual lists extend even in the contested cap, and choosing a frame can also avoid multireserve exposure: take `c'=(e₀+e₁)/√2`, rolling so the lateral projection of `y_(1,+)` lies on a sector boundary. Then `L+z−m>.4` for both positive tips (for the second use `m≤|p|`); the checker verifies the two inequalities. With both positive tips frozen, each low component sees at most its own negative tip in reserve. This is not an all-frame loan barrier. More generally **any chosen high point** can be frozen by aligning the axis to its Π projection: `L+z≥|w_x|/2+|b_x|≥|x|/2>H`, and if `b_x=0` this holds at any axis. Thus two sole potentially mixed high vertices cannot by themselves force simultaneous residual exposure in every frame, regardless of what the frozen pins do.

## 2. Why the odd planes had to skew

**Claim.** Two centred regular odd polygons with intersecting direction planes and with their own longest chords ≥D must have a cross edge at D. The radii and numbers of vertices may differ. At exact diameter, if each longest chord is `√3`, the planes are distinct, and the combined diameter is at most `√3`, the polygons share a site on the intersection line.

Fix a unit e on the intersection. On polygon i with n_i odd, write `d_i=π/(2n_i)` and `a_i^+,a_i^-` for its angular distances to the closest sites from e and −e. The grid and its antipode alternate, so `a_i^++a_i^-=2d_i`. One of `a_1^++a_2^-`, `a_1^-+a_2^+` is at most `d_1+d_2`. Reflect the second site in that comparison and use the angular triangle inequality. The corresponding cross squared distance is at least

`(R₁−R₂)²+4R₁R₂ cos²((d₁+d₂)/2) ≥ (R₁−R₂)²+(2R₁ cos d₁)(2R₂ cos d₂) ≥ D²`,

using `cos²((d₁+d₂)/2)−cos d₁ cos d₂=sin²((d₁−d₂)/2)`. At exact diameter all inequalities must be equalities, hence the radii and d_i agree and the two opposite-pole sums both equal `2d₁`. Therefore `a_1^+=a_2^+`. If this common value is interior to `[0,2d₁]`, the spherical triangle inequality is strict: the two nonzero arcs lie in distinct planes through e and cannot concatenate to a single great-circle arc. At either endpoint the polygons have a common pole site. In particular mere rotation about a shared line cannot produce disjoint residual odd components while retaining both complete cycles.

## 3. General repairs extracted from the fusion

**Two-pressure cactus lemma.** Fix any frame and proper high colouring from its actual lists. Among residual high B vertices with residual low neighbours, suppose all are in groups G₀ and G₁ assigned B₀ and B₁ respectively (empty allowed). Each group has diameter ≤`4/3`; every cross-group distance is ≥`√2`. If the residual low graph is a cactus (every block an edge or a cycle, including isolated vertices), its actual lists extend using only B. The same holds if a cactus remains after peeling low vertices of degree strictly less than their updated B-list size; components with no pressure can instead use their sectors.

For low vertices x,x' joined by a far edge, with far high neighbours y,y' respectively, `x·y≤−M/2`, `x'·y'≤−M/2`. Thus `x·(y'−y)≥M−δ>1.186`, implying `|y−y'|>4/3` since `|x|<.867`. Therefore each group's low neighbour set is independent. The two sets are disjoint by the `<√2` low-neighbourhood bound. Lists on the two types are `{B₁,B₂}`, `{B₀,B₂}`; neutral vertices have all three. The low graph is triangle-free by the same bound.

Each cycle of length ≥4 extends **any** allowed colour on one of its vertices. With that vertex precoloured, walk the remaining path, tracking the set of reachable last colours. Once there are two possibilities, each later vertex has its whole list reachable (one prior choice differs from any given next choice). A neutral vertex on the path creates two possibilities. If there is no neutral there, the types alternate; in the first three vertices singleton propagation would require the first forced colour to be B₂ (the only intersection of consecutive lists), forcing the second not B₂, which cannot force the third. At the end choose a reachable colour different from the precolour. Edges are greedy, so extend along the cactus block tree, and reinsert any peeled vertices in reverse order. For compact/infinite sets apply finite graph-colouring compactness with the actual updated lists at this frame (the cactus hypothesis can be imposed on every finite induced low graph). The resulting diameter bound in original units is `D/√3`.

**Pinned-wheel extension of R1.** At the rim axis, allow arbitrary additional high points provided they are fixed in that frame and each added A₁/A₂ point is at distance ≥`√2` from every residual near-rim high point. No separation requirement for added A₀ points. Then the wheel-tube actual-list theorem still holds, for arbitrary compatible lows: colour the rim residual by sectors as in R1; at a conflicting low vertex, a far high rim witness excludes a far added A₁/A₂ witness by the low-neighbourhood bound. All other A₁/A₂ tests and the β-sign repair of R1 are unchanged. It suffices to impose separation only against rim vertices that actually witness a conflict. In particular all high points in a ball of radius `.3` about h may be added: `z−|p|≥r−√2·.3>H` fixes them, and their distance to the `10⁻⁶` rim tube exceeds `√2`. The fixed pins of §1 also qualify: dot products between its A₁/A₂ pins and all tips are among `−.5,−.495,−.49`, so their squared distances are at least `2.98>2`. The A₀ pins may be closer. This extension and the two-pressure lemma do not assume high A loans survive.

## 4. Exact failure of two-reserve minimization and monochromatic pressure fibres

Use one planar low `65`-cycle, `x_i=R(cos(4id)e₀+sin(4id)e₁)`, with R,d as in §1. Put

`P=(2−R²)/(2R cos(2d))`, `s=√(3/4−P² cos²d)`, `t=√(1−P²−s²)`,

`b_j=cos((4j+2)d)e₀+sin((4j+2)d)e₁`, `W_j=−t a₀+σ_j s g`, `Y_j=W_j−P b_j`,

where `σ_j=+1` for `0≤j<32`, and −1 otherwise. Then `Y_j` is unit and its two exactly far low sites are `x_j,x_(j+1 mod 65)` (dot its lateral direction with their two nearest bearings; other low comparisons are strictly shorter). Among the high sites, the exact far graph is the path `Y_32–Y_0–Y_33–Y_1–…–Y_31–Y_64`: opposite signs with cyclic difference 32 or 33 give squared distance `4s²+4P² cos²d=3`. Same signs or other steps are strictly shorter.

For each j, add three unit pins `f_(j,i)=w_i+κ_(j,i)b_j+z_(j,i)c`, `κ_(j,i)=(1/2+w_i·W_j)/P`, `z_(j,i)=√(1−|w_i|²−κ_(j,i)²)`, with `w₀=.9a₀`, `w₁=−.005a₀+.001g`, `w₂=−.005a₀−.001g`. Pin `f_(j,i)` is exactly far to `Y_j` by dot product `−1/2`. Include the three contacts. The checker verifies every other comparison short at D, the two cycle/path identities and the intended 457 unit edges in 328 points. Norms and exact equalities follow from the coordinates. The y's and low x's are residual for all rolls at c. Pin A₀ is strictly top; pins A₁/A₂ are in the high band with height in `(.71,.73)` and strictly own their W colour. Their height precludes both patch types (centre heights `.5,r`, radius `.03`), so they keep A₁/A₂ whether fixed by strip or the band. All actual high y masks are `56` and no low A is deleted.

If we require all high neighbours of each low vertex to use a common reserve, then the sharing at x_i identifies `Y_(i−1)` with `Y_i` around the whole cycle, contradicting a high edge. If the high path uses only two B colours, its colouring is forced by σ up to permutation; the adjacent lows `x_0,x_32` each lose both B labels and are left with the same single reserve (full actual mask `39` in the tested permutation). A reserve-only low completion is then impossible; a low A loan is still legal.

**Actual extension.** Colour the low cycle by its step-32 order as above. Give `Y_j` the colour of `x_(j+33 mod 65)` because the latter's two cycle neighbours are precisely `x_j,x_(j+1)`. A high edge pulls back to a low edge. Give each pin any B different from its sole y neighbour if it is residual; otherwise keep its fixed A. Restricting this colouring to the residual vertices works in every frame and for either threshold, regardless of fixed ties. Thus neither monochromatizing every pressure fibre nor minimizing high reserves with no A repair is a valid fixed-frame theorem. Neither obstruction is to adaptive frames or the unconstrained actual lists.

## 5. Replay and precise remaining selector

From repo root, `D=Borsuk/agents/q10deep4`; export `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1`.

```sh
bash .scratch/memcap.sh 290 12 clang -std=c17 -O2 -Wall -Wextra -Wpedantic -Werror \
  -Wconversion -Wshadow -Wstrict-prototypes -fsanitize=undefined -fno-sanitize-recover=all \
  "$D/fuse.c" -o "$D/fuse.bin"
bash .scratch/memcap.sh 290 10 "$D/fuse.bin"
bash .scratch/memcap.sh 290 10 "$D/fuse.bin" --overlap
# Each must fail:
for m in --mutate --flatten --overlap-mutate; do bash .scratch/memcap.sh 290 10 "$D/fuse.bin" "$m"; done
rm "$D/fuse.bin"
```

Directed intervals and sine routine as in reviewed `wheel.c`; compare every pair with its algebraic edge declaration. No equality is inferred from interval overlap. Normal counts `151/10580` and `457/53171` unit/short pairs. `--mutate` hides one shared A₂ deletion (`60,56;56,56` instead of `56,56;56,56`); `--flatten` places the second cycle in the first plane and fails the cross-edge test. `--overlap-mutate` omits one pressure edge in the low mask (`55,39` instead of `39,39`). All three exit 1; valid replays exit 0.

**Missing:** choose one frame/proper high colouring for arbitrary geometry. The pinned-rim theorem handles arbitrary low graphs with separated fixed outsiders; the cactus theorem needs two independent, nonoverlapping pressure types after peeling. Outside these, even two-reserve high choices can leave adjacent low conflict vertices with overlapping B demands; the exact overlap example excludes synchronizing every fibre as a fixed-frame repair. What remains is a joint selector controlling the *intersections* of pressure neighbourhoods and the surviving A palettes on non-cactus conflict cores, or a different repair for those cores. No universal selector or failed actual-list extension, and no endpoint or Lean claim. The reviewed uniform finite-to-compact bridge still applies to any future selector at D.
