# Exact scope failures at T² = 1−10⁻⁷

| Input | What fails | Actual deletions and surviving moves |
|---|---|---|
| 44 points: `B`, borrowers `x₀,x₂`, 14 private blockers | Both canonical old wings, even with unrestricted active lists; more generally fixing old layers `(9,20)=(0,0)`. | Both borrower lists lose `1234567` to frozen singletons and 0 to the prescribed layers. Their far edge rules out two reserves. No swap and `{0,8}` fail with those prescribed colours; all other options can release one private hue. No swap works if layer 20 uses 6. |
| 46 points: add the hue-4 trap and old `9/4` ray | Same fixed-layer failure on a genuinely mixed 3-path with two active layer ports. | The ray activates the trap; the two borrower lists are unchanged. Layer `20→6` repairs with no swaps. Not addition-minimal. |
| 40 points: two compatible nonparent 3-paths with locked mixed leaves | The two exact block projections are not equal or nested, even with original activity fixed and after quotienting active rays. | Each leaf loses `0123567` to six anchors and one frozen ray. Gate row `(4,8,5,5)` fails the positive lock only; `(5,5,4,8)` fails the negative lock only; `(5,5,6,6)` passes both. At no swap there are `50+50` exclusive and `1,293` shared rows; all 37 options have shared states. |

The 44-point obstruction is **addition-minimal for the fixed-layer no-swap rule**: remove one blocker and take its hue at its target, or remove one borrower and reserve the survivor. Activity is recomputed for each deletion. No claim of minimality over changes to retained prototypes.

Two simpler disjoint 3-path placements passed every actual old state. Gate-contact and same-wing numerical negatives did not exclude any geometry. Coordinates, compatibility checks, full-state accounting and allowed repairs: [review packet §3](REVIEW_REQUEST.md#3-exact-full-input-attacks-and-boundary-of-the-proof).

No failure of unrestricted common-pair feasibility, ordinary nine-colourability, or Q9.
