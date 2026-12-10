# Minimal failures, loan-free band

## Four essential blockers for a frozen pair (not the adaptive selector)

Use two orthogonal equilateral unit bases (Gram diagonal 1, off-diagonal −1/2). Let \(E_0,E_1,E_2\) have bearings \(0,120,240\) degrees. Put \(S_t\) for rotation with cosine \((1-3t^2)/(1+3t^2)\), sine \(2\sqrt3t/(1+3t^2)\). Freeze the three contacts \(((5657/10000)E_i,0)\). In the order below append

- anchors \((-(67/250)S_{\pm 1/40}E_0,(467/1000)E_0)\), plus sign first;
- for \(j=1,2\), the two vertices \(((5069/10000)S_{\pm 1/40}E_0,(251/1000)E_j)\), plus sign first.

Divide all points by \(\sqrt{99877701/10^8}\). The resulting diameter is exactly 1, squared radius \(32001649/99877701\), and the patch owners are `(2,1,0,0,0,0)` (strict). The normalized contact triple has mean zero and is norm-maximal, hence certifies the smallest ball. The complete patch far graph is `02 04 13 15`, indexing from 0 and excluding contacts. No actual list colour is deleted. `four_check.py` tests all distances in this one placement and reuses its exact diameter on deletions.

Freeze anchor 0 in reserve 3 and anchor 1 in reserve 4. Each of the last owner's two bearings is forbidden for **both** reserves, via different witnesses. Both signed unions have exactly the three equilateral bearings (maximum gap exactly 120°). The two occupied bearings cannot both contact in any half-open sector. Loans are inactive; extra actual contact colours cannot be used in this selector. Each single patch deletion repairs, with surviving first choices fixed:

| Deleted index | Fan labels in surviving patch order |
|---|---|
| 0 | `4 0 0 3 3` |
| 1 | `3 0 0 4 4` |
| 2 | `3 4 3 0 0` |
| 3 | `3 4 4 0 0` |
| 4 | `3 4 0 0 3` |
| 5 | `3 4 0 0 4` |

Unfrozen repair `2 1 0 0 3 3`; keeping both anchors reserved but sharing reserve 3 also repairs (`3 3 0 0 4 4`). This rejects compressing to one actual representative per bearing, not compressing to a bearing group with the **union** of its forbidden tags.

## A moderate turn cannot be assigned to the whole bearing group

Same contacts and basis; let \(a=5069/10000, b=251/1000, h=2899/10000,\ t=9/250\). Append

\[
 (aS_{-t}E_0,bE_0),\quad(aS_tE_0,bE_0),\quad(aS_tE_1,(h/2)E_0+hE_1),\quad(aS_{-t}E_2,-(h/2)E_0-hE_1).
\]

Divide by the square root of the exact maximum squared distance (computed by `four_check.py`). Squared radius \(503921524639987204/1572563583627412615\), strict owners `(0,0,1,2)`, far edges `02 13` only, both transverse angles exactly 90°. Actual lists are full. The first two vertices have the same bearing but receive different moderate turns from the true geometry. This is not an adaptive failure: labels `0 0 1 2` work. A graph proof imposing one turn per occupied ray would reject this admissible input.
