# Wave 2 review — polar non-threshold cap

**C (scope correction).** `REVIEW_REQUEST.md` now says a baseline-rejected cube on the historical failed cap face. `probe_patch.sh` isolates that cube; no claim the historical run visited it. The independent width certificate is unchanged.

## Rule

**POLAR-FREECAP.** Centre at 0, four canonical contacts `p_i=(h_i,0)`, and signed normal coordinate `z` chosen so `max_X z ≤ 1/2`. Use the four B(0.365) side scores of the active defect-order cone, continued with constant sites outside its certified simplex. Allow any cap `C ⊆ X ∩ {z ≤ 0}`; every point outside `C` uses a highest-scoring side. Membership inside the halfspace need not be a threshold or a cell. The cut `z≤0` can be relaxed to any set-dependent ceiling `≤3/8` in the blocker below.

For fixed side tie-breaking and a target `T<1`, feasibility is 2-SAT. Write `c_x` for membership in the cap. Each far edge (`|x−y|>T`) gives `¬c_x ∨ ¬c_y`; if its endpoints have the same best side, also `c_x ∨ c_y`. Ineligible points give `¬c_x`. These are exactly the same-colour exclusions. The results below do not depend on side tie-breaking.

## D — exact repair of all A/B witnesses

At `T=9999/10000`, each witness in A/B has only the two designated unit chords as far edges (`d²<.9994<T²` on all others). They are disjoint and each has a strictly negative-height endpoint. Choose one such endpoint from each and no other point for the cap. Every far edge crosses the split, regardless of side assignments (power or T4), with the same choices for the whole A interval and at the four B fixtures. `repair_fixtures()` checks the far graph, sign and polar eligibility exactly. In the payload order of `interval_check.py`, cap indices are `(0,3)` for A and B/T4(.355), `(1,3)` for the other B fixtures.

## E — exact blocker, `r∈[69/200,173/500]=[.345,.346]`

For every such **squared** circumradius, a nine-point diameter-one set forces the cap to contain `D` at `z(D)>3/8` (approximately `.378230`) if side winners are preserved. Its unique ball has exactly four sphere contacts, each contact weight `>.21`, and all facet distances `>.14` (above the largest cited SNAP cutoff `.1359`). Rule failure holds for every `T<1`, even if all four scores are each perturbed by at most `1/500` at each point: the four strict winning gaps exceed `1/250`. This bars the power-side family in the stated polar range, not a T4 fallback, arbitrary side changes, or unrestricted cap membership.

**Coordinates.** Divide every integer row below by `10000`. Set `S(t)=(2t,1−|t|²)/(1+|t|²)` and `H_n(v)=v−2(n·v)n/(n·n)`.

- Contacts: `√r (S(t_i),0)`, in order `(-11485,-6687)`, `(16198,-6926)`, `(-839,9547)`, `(652,550)` for `t_i`.
- `A=(-3936,2193,-2388,-2850)`; beacon `P=(-634,1011,2693,-5045)`.
- `u=S(8148,-4694,4216)`, `t=S(2281,-3299,2040)`, `n=e₁−u`, `m=(0,2343,3139,-3030)` (divide the chart inputs and `m`, not the resulting unit vectors, by `10000`).
- `B=A+u`, `C=A+H_n(e₁/2+H_m((0,1,1,1)/2))`, `D=A+t`.

`H_n(e₁)=u`. The two preimage triangle directions have squared norm 1 and dot product 1/2, since `H_m` preserves `e₁⊥` and squared norm 3/4 there. Thus `AB,AC,BC` are exactly unit; so is `AD` by stereography. `polar_check.py` also checks each exact edge. All other distances are `<9999/10000` throughout the band. The five payload points are distinct and strictly inside the ball. Affine independence and positive barycentrics at 0 imply minimality, uniqueness and exactly four minimal contacts: the weighted mean squared distance from any centre `c` to the contacts is `r+|c|²`, and the unique barycentrics cannot be supported on a proper subset.

**Frame and scores.** `P_z<−1/2` and every height `<1/2`, so the opposite sign is excluded. Strict increasing defect order is `13,03,12,02,01,23` (contact indices 0–3); the canonical permutation is unique and the active continuation is `c26`. Compare side scores `−Σ c_j⟨x,p_j−p_0⟩ + βz + b` using `../t4dep/aws/band0365/c26.in` (with `j=1,2,3` in the sum). On `A,B,C,D`, winners are `1,4,4,1`. The exact checker encloses `√r` in rational endpoints. Each payload–contact squared distance is convex in this scale, and every score difference is affine; endpoint checks suffice. Positive rescaling preserves barycentrics and defect order, increases facet depths, and maximizes contact edge lengths at the upper endpoint. This covers both radii and every radius between, not samples.

**Forced tip.** `BC` requires one endpoint in cap (same side 4). Its unit edge to `A` excludes `A` from cap. `AD` then requires `D` in cap (same side 1). Thus no allowed polar choice works, regardless of the other five points' colours. If we permit arbitrary cap, `{C,D}` works at the fixture margin; both points are positive-height, so this is not a blocker for an optional opposite-halfspace cap under the same side scores.

**Residual.** No smaller Open4 obligation. For positive results on a full parameter sub-band, prove one uniform `T<1` for every admissible finite set, then use `FiniteMargin`; A/B repairs alone do not provide it. E is already a compact obstruction to the named rule. Pilots on unrestricted FREECAP produced no certified obstruction or margin; reopen on a new implication-cycle mechanism, not more shape grids.

## Replay from repo root

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
D=Borsuk/agents/xmid4
bash .scratch/memcap.sh 290 20 uv run --no-project --with numpy python -O "$D/polar_check.py"
bash .scratch/memcap.sh 290 20 uv run --no-project --with numpy python -O "$D/patch_check.py"
bash "$D/probe_patch.sh"
```
