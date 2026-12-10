# Q10 minimal failed extensions — q10frame

## F1 — fixed proper high colouring, not frame feasibility

**Coordinates.** [R1](REVIEW_REQUEST.md#coordinates-and-complete-graph), keep the three contacts, `x_0,x_M`, all four `Y_j`, and the six pins `p_(0,i),p_(M,i)` (15 points). This subcore occurs in the 817-point theta in every frame of the certified base cap at squared threshold `D²=3−1/65536`. The whole theta is not deletion-minimal for this failure.

**Actual lists.** The four Y's are residual high, all with mask 63. Keep their proper `(B₀,B₁,B₀,B₁)` in order `(0,N−1,M−1,M)`. For each pressure site the three fixed pins each delete their unique `A_i`, giving mask 56. Its two Y neighbours delete B₀ and B₁ separately, giving mask 32 there and at its adjacent partner. No other colour deletion is assumed, and no sector label is prescribed. Preserve the three original contacts. Drop either low and there is no low conflict. Drop any one high or any pin and its unique deletion disappears exactly at the corresponding site, restoring one extra colour there (verified by the replay); this repairs the two-vertex low edge with the remaining high labels unchanged. Thus the subcore is noncontact-deletion-minimal **relative to the fixed high assignment**.

**Allowed recolourings.** Keeping the six pins and the frame, `(B₀,B₀,B₁,B₁)` on the four Y's allows `x_0=B₁,x_M=B₀` and extends the full theta. Any high choice outside the six classified failures also extends there. At the reverse cap the Y sign assignment extends when the now-residual pins borrow A₀ and the two lows take distinct other A's. All frames (including ties) admit some high colouring. At exact diameter the low theta edges disappear; no fixed-choice obstruction is claimed there or against adaptive high choice at D.

`--mutate` drops the A₁ deletion from `p_(0,1)` and rejects the altered mask 34. `--flatten` changes only the middle chart lift and adds the unintended edge `x_k–b_*`; it is a graph-fidelity mutant, not a list failure.

## F2 — bare three-reserve restriction, not an actual-list failure

Keep the contacts and `X_j^+,Y_j^+,V⁻` from [R3 §1](REVIEW_REQUEST3.md#1-complete-overlapping-pressure-test) (94 points). Suppress freezing of noncontacts and disallow all their A choices. At the same D the noncontact graph is the Mycielskian of the odd step cycle: in step order a clone meets both rim neighbours of its own index because `J⁻¹=−2 mod 45`. Give the apex label B₂; every clone loses B₂. Replacing each B₂ rim label by its clone's label then makes a two-colouring of the odd rim, impossible.

Noncontact-deletion-minimal for this restricted rule. Delete the apex: copy a proper rim colouring to the clones. Delete clone 0: make rim 0 the only B₂ rim, alternate B₀/B₁ along the remaining path, and colour each retained clone in B₀/B₁ avoiding its neighbours. Delete rim 0: on the path `1,…,44`, give rim 1 B₂, then alternate B₀/B₁ starting with B₀ at 2. The retained clones have at most one different forbidden colour in B₀/B₁ (the clone of 0 sees B₀ and B₂). Rotation handles other deletions. None of the A deletions in this restricted test is asserted for actual lists: each clone may take A₀ after any permitted freezing, so both this subcore and the full 185-point input extend in every frame and tie. The actual joint deletions `63→38` in R3 do not produce a failed extension.

## F3 — no geometric screen label, not an actual-list failure

At any frame and original gap ray, choose `d` as in [R4 §2](REVIEW_REQUEST4.md#2-one-exact-input-in-the-complement). Keep the contacts, `h(−d)`, its three `P_i(d)` blockers, and `y(d)` (eight points). The frozen blockers delete exactly A₀,A₁,A₂ at h. Its actual mask is `56`. The dual and wing tests admit no B label; its far residual y sits in the tested strip, so B₂ fails that test as well. This fixed-frame, fixed-gap joint veto is noncontact-deletion-minimal: deleting a blocker restores its A at h; deleting y leaves no residual low far neighbour and turns off the strip/wing restrictions; deleting h removes the veto. Deleting y need not repair the dual cone test by itself. No all-frame minimality of the full menu is asserted.

H and y admit distinct B colours, and the full asymmetric carrier extends (all ties). The new band-capped screen also works. `--mutate` extends the A₀ blocker past diameter, and the antipodal identity check rejects it. This is a barrier to coverage by the named geometric screens, not to choosing actual high/low colours.
