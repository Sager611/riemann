# Q10 minimal failed extensions — q10frame

## F1 — fixed proper high colouring, not frame feasibility

**Coordinates.** [R1](REVIEW_REQUEST.md#coordinates-and-complete-graph), keep the three contacts, `x_0,x_M`, all four `Y_j`, and the six pins `p_(0,i),p_(M,i)` (15 points). This subcore occurs in the 817-point theta in every frame of the certified base cap at squared threshold `D²=3−1/65536`. The whole theta is not deletion-minimal for this failure.

**Actual lists.** The four Y's are residual high, all with mask 63. Keep their proper `(B₀,B₁,B₀,B₁)` in order `(0,N−1,M−1,M)`. For each pressure site the three fixed pins each delete their unique `A_i`, giving mask 56. Its two Y neighbours delete B₀ and B₁ separately, giving mask 32 there and at its adjacent partner. No other colour deletion is assumed, and no sector label is prescribed. Preserve the three original contacts. Drop either low and there is no low conflict. Drop any one high or any pin and its unique deletion disappears exactly at the corresponding site, restoring one extra colour there (verified by the replay); this repairs the two-vertex low edge with the remaining high labels unchanged. Thus the subcore is noncontact-deletion-minimal **relative to the fixed high assignment**.

**Allowed recolourings.** Keeping the six pins and the frame, `(B₀,B₀,B₁,B₁)` on the four Y's allows `x_0=B₁,x_M=B₀` and extends the full theta. Any high choice outside the six classified failures also extends there. At the reverse cap the Y sign assignment extends when the now-residual pins borrow A₀ and the two lows take distinct other A's. All frames (including ties) admit some high colouring. At exact diameter the low theta edges disappear; no fixed-choice obstruction is claimed there or against adaptive high choice at D.

`--mutate` drops the A₁ deletion from `p_(0,1)` and rejects the altered mask 34. `--flatten` changes only the middle chart lift and adds the unintended edge `x_k–b_*`; it is a graph-fidelity mutant, not a list failure.
