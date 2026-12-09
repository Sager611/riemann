# Q10 minimal failures and controls

No actual-list failure found. All coordinates normalized to radius 1, diameter √3. Far threshold unless stated: `D²=3−1/65536`. Keep inherited top/strip, patches, high and central loans.

## F1 — inherited minimal Hall failure; actual degree kernel empty

Exact coordinates: [249-point mesh](../q10deep2/REVIEW_REQUEST.md#1-exact-two-sided-low-mesh) and its [83-point subfixture](../q10deep2/REVIEW_REQUEST.md#2-two-bad-signed-axes-not-an-all-frame-obstruction) (three contacts kept). Use `c=c₀`, ray bearings `120°j`, A₁ at W ties. Zero-based IDs follow the inherited `replay.c:data()`; reproducible via [peel.c](peel.c).

On the full mesh:

| Colour | Initially fixed IDs | Actual deletion at active IDs |
|---|---|---|
| A₀ | 0,59,60,63,64,67,68 | 4,179,180,183,184,187,188 |
| A₁ | 1,3,5,238,242,246 | 4,7,8,117,118,120,121,122,124,125,126,128 |
| A₂ | 2,6 | 4 |

No B deletions. On the inherited 83 points only 0,1,2,5,6 are fixed; only vertex 4 loses A₀,A₁,A₂. The Hall prescription demands distinct B labels across three occupied sectors in the same low component; the three high-to-low leaf edges make the negative tip's label unavailable in all three. Every noncontact deletion repairs **that Hall rule** by breaking the connecting tree/demand or releasing an A at the tip. At full actual lists hold fixed classes unchanged; put the negative tip in B₁, sites in B₂ and bridges in B₀ on the 83 points. On the full fixture the checker restores actual lists by reverse peeling, or use B₁ at the negative tip, B₂ on active sites/pins and B₀ on active bridges. This obstruction is inherited; no new Hall refinement or adaptive failure.

## F2 — deletion-minimal non-bipartite trimming failure (not uncolourable)

Exact coordinates at the base frame `c=e₂`: contacts plus one plane of [REVIEW_REQUEST §3](REVIEW_REQUEST.md#3-exact-all-frame-barrier-to-emptying-the-trimmed-kernel), `n=e₂`, `e=e₁`, `f=−e₀`. All 4095 extras are residual, with no deleted A or B. Their graph joins the six offsets 2045–2050 modulo 4095 and contains the Hamiltonian odd cycle of step 2047. Neither strict list-degree peeling, bipartite component removal nor nonadjacent neighbourhood domination can start. Any site deletion drops its neighbours to degree five and cascades through the connected graph; the fixed-frame subfixture is deletion-minimal for nonempty trimming. Recolouring is unrestricted by real lists: use three reserves on three consecutive 120° arcs. The finite union over normals supplies a surviving induced copy in every frame, with exact six-colour lists on that copy; no minimality or domination claim for the union. It still extends in every frame by the low-shell theorem. For strict thresholds closer to the diameter change the odd grid size as in §3; no failure at exact diameter claimed.
