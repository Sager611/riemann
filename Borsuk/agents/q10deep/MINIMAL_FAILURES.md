# Failed rules, exact inputs, allowed repairs

| Input | Threshold/frame | Actual deletions | Fails | Permitted repair |
|---|---|---|---|---|
| [R4 eleven points](../q10phase/REVIEW_REQUEST4.md#4-exact-barrier-to-one-loan-repair-with-actual-lists) | D_*, base | Each endpoint loses A₀,A₁,A₂ (one exact pin per label); no B deletions. | Keep B₀ or borrow A. Minimal among added points with contacts retained: deleting either endpoint removes the conflict; deleting either endpoint's pin restores its corresponding loan. | B₀/B₁ split; or the reviewed 60° spin. |
| [R3 carrier](COORDS.md#inherited-inputs) | D_*, **all** frames | None on the exhibited deep K₆,₆ (all possible far neighbours remain unfixed). | Raw list-degree peeling; not a full-list failure. K₆,₆ alone is minimal for survival with these six-element lists. | Three reserves via R4's tip/shell/orbit assignment; replay verifies the full carrier cap at D_*. |
| [Two bundles, 27 points](COORDS.md#two-orthogonal-bundles-27-points) | D_* through √3, **all** frames | None on the selected deep K₆,₆, including after the extra fixed loans. | Raw peeling even at exact diameter. Each selected core is deletion-minimal. | Give the two types different reserves. No top changes. |
| [Mycielski five-cycle, 14 points](COORDS.md#mycielski-five-cycle-14-points) | D_* through √3, base | None. Forbidding A₀,A₁,A₂ is an **artificial** restriction. | Three-reserve-only extension, vertex-minimal on the 11 residual points. | Borrow A₁ at v₀; remaining graph takes three reserves. |
| [Ten-point star](REVIEW_REQUEST2.md#4-fixed-frame-falsifier-of-freezing-the-shell-sectors-in-general) | D_* through √3, base | Apex loses A₀,A₁,A₂ to the pins. Leaves lose nothing. Forcing the three leaf sectors at distinct B's then removes every B at the apex. | Global low-shell sector preassignment; deletion-minimal among extras. | Give the three leaves the same reserve and the apex a different reserve. No A changes. |

No failed full-list extension exhibited. Proofs and replay: [R1](REVIEW_REQUEST.md), [replay.c](replay.c); [wave 6](REVIEW_REQUEST2.md), [wave6.c](wave6.c).
