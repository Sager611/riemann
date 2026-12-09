# Q10 good frames: an exact pressured theta

**Review requested.** At the common working threshold `D²=3−1/65536`, one admissible 817-point input has a non-cactus low theta, with two intersecting high-colour demands and actual loss of all A's on a low edge. Exactly six of 900 proper high colourings fail to extend in an open cap; **every frame admits a successful high colouring**, with any allowed ties. A reverse cap even admits the originally failing choices on their four high sites. This tests the existential high choice, not any fixed rule. [R2](REVIEW_REQUEST2.md) gives the general kernel and the remaining frame implication.

## Coordinates and complete graph

Use the reviewed [normalization, top and loans](../q10deep/REVIEW_REQUEST.md), with radius 1, diameter `√3`, `H=2/5`, `η=1/20480`, and `R_l²=769/1024`. An edge means squared distance ≥`D²`. Let `r=√3/2`; `a_0,g` is an orthonormal basis of W, with `a_1,a_2=−a_0/2±r g`. Include the three contacts. In an orthonormal transverse basis `e_0,e_1,c`, put

`e=(1599e_0+80c)/1601`, `n=(−80e_0+1599c)/1601`, `N=801`, `M=400`, `α=π/N`, `k=200`.

For `j mod N`, put `q_j=cos(2jα)e+sin(2jα)e_1`, `x_j=rq_j`. Zero W is implicit. The low graph on these sites is the odd step-M cycle; `gcd(M,N)=1`. Set `v=−sin(2kα)e+cos(2kα)e_1` and use the exact chart `F(u,t)=(q_k+u v+t n)/√(1+u²+t²)`. With `d=2/765`, add the three low points

`b_- = rF(−d,d)`, `b_* = −rF(0,2d)`, `b_+ = rF(d,d)`.

The added low edges are precisely `x_(k+M)–b_-–b_*–b_+–x_(k+M+1)`. The same branch endpoints already have a two-edge route through `x_k` and a length `N−2` route in the old cycle. Hence this is a theta with path lengths `2,4,799`, not a duplicated vertex, even under unrestricted recolouring. These low edges are strictly below diameter, not asserted to be edges at squared threshold 3.

The four pressure vertices use `J=(0,N−1,M−1,M)`. For `j∈J`, set

`P₀=5/(8r)`, `P=P₀/cos α`, `s=√(3/4−P² cos²(α/2))`, `t=17/100`, `z=√(1−t²−s²−P²)`,

`Y_j=t a_0+σ_j s g−P[cos((2j+1)α)e+sin((2j+1)α)e_1]+z n`, where `σ_j=+1` for `j<M`, `−1` otherwise.

Add the six pins `p_(j,i)=s_j a_i−P₀ q_j+√(1−s_j²−P₀²)n`, for `j∈{0,M}`, `i=0,1,2`, and `s_0=3/10`, `s_M=1/10`. All high points and contacts have norm 1; all other sites have norm r. The non-low edges are exactly the contact triangle, the matching `Y_0–Y_M`, `Y_(N−1)–Y_(M−1)`, the eight tangencies `Y_j–x_j,x_(j+1)`, and the six pin edges `p_(j,i)–x_j`. Their squared distances are exactly 3: the matching uses `4s²+4P² cos²(α/2)`, the tangencies use `1+r²+2rP cos α`, and the pins use `1+r²+2rP₀`. These identities use the orthonormal bases and norm formulas, not interval overlap. The checker verifies all other pairs strictly below `D²` except the 805 prescribed low edges strictly between `D²` and 3; it also verifies distinctness. This proves admissibility and diameter, and the contacts force enclosing radius 1 by averaging their squared distances from any proposed centre.

## Frame classification and actual lists

At the base frame use axis `c` and rays `e_0,−e_0/2±r e_1`. The checker encloses every frame score/height with strict slack `1/500` against the relevant cutoff: the `j=0` pins are strictly top, the `j=M` pins in the high band, and all other noncontacts below the strip and high cutoffs. Pin W owners are unique; every high W norm exceeds `.03`, excluding the six patches even when a pin also meets the strip. The low norm r excludes patches (unit centres), and every point is too large for the central loan. The statements persist when each template vector moves by `<1/1000` since height moves by at most that amount and the score by at most twice it. The same tests with axis `−c` and the same ray set give a reverse cap with every noncontact residual. Relabelling two rays if needed for handedness does not change the score or the patch set.

In the base cap each `Y_j` has all six labels (none of its neighbours is frozen). The pressure sites `x_0,x_M` each start with just the three B's (one actual A deletion from each pin of their triple). They are adjacent. A proper high colouring replaces each pressure site's B list by that list minus the colours of its own two Y neighbours, disregarding colours outside B. Every other low sees at most one high neighbour, short of all pins and contacts, so has at least two surviving A's. Exactly the following high choices fail: **both pressure sites lose the same two different B labels**, leaving equal singleton lists. Necessity follows from their edge. Otherwise choose distinct available reserves on the two sites. Removing them from the ring leaves one path, colourable greedily with its ≥2 A choices; each interior detour site has all three A's, so the detour extends any choices at its endpoints. There are two proper orders per lost B pair, since the high matching forces the opposite ordering along its edges, hence `2·3=6` failures out of `(6·5)²=900`. For example, the high assignments in J order `(B₀,B₁,B₀,B₁)` give masks 56→32 at both sites (bits `A₀,A₁,A₂,B₀,B₁,B₂`). The legal choice `(B₀,B₀,B₁,B₁)` repairs this cap. On the reverse cap, keep the formerly failing four choices but give the six now-residual high pins A₀. This leaves different A choices at the two pressure sites (`A₁,A₂`), extends along the remaining path with A's, and extends the detour. No claim that a specific sign choice works on every other frame.

**Every frame is good, including ties.** Before doing any freezing, colour the noncontact graph with the three B's: alternate B₀/B₁ along step-M order on the ring except the last vertex, which is B₂. Colour the length-four detour from its two already coloured endpoints using three colours. Give `Y_j` the ring colour of `x_(j+M+1)` (indices mod N); the two low neighbours of this index are precisely `x_j,x_(j+1)`. The two high edges pull back to ring edges since the original high index differences are M or M+1. Each pin is a leaf; give it a B different from its low neighbour. Now restrict these B assignments to the residual in **any** frame, taking its required frozen A's. No frozen point can delete a B, and the reviewed top/loan classes are proper for every allowed tie. This covers all of SO(3), not just the two open caps, and every squared threshold in `[D²,3]` (the obstruction is asserted only where the pressure edge survives). The fixture is finite and compact; in diameter-one units the achieved cap is `D/√3` on this fixture only.

## Replay

From repo root, with one job at a time:

```sh
D=Borsuk/agents/q10frame
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
bash .scratch/memcap.sh 290 15 clang -std=c17 -O2 -Wall -Wextra -Wpedantic -Werror \
  -Wconversion -Wshadow -Wstrict-prototypes -fsanitize=undefined -fno-sanitize-recover=all \
  "$D/theta.c" -o "$D/theta.bin"
bash .scratch/memcap.sh 290 10 "$D/theta.bin"               # expected 0
bash .scratch/memcap.sh 290 10 "$D/theta.bin" --mutate      # expected 1
bash .scratch/memcap.sh 290 10 "$D/theta.bin" --flatten     # expected 1
rm "$D/theta.bin"
```

Outward `2^−28` intervals use the reviewed primitives from `q10deep2/replay.c`. Sine reduces to `[0,π/2]`, nine alternating terms with remainder below `2^−28`; the π bracket follows from Machin's identity with eight and three alternating arctangent terms, respectively. Normal: `805/19/332512` near/unit/short pairs; `6/900` high choices blocked. `--mutate` omits one A₁ deletion at `x_0`: 58→34 instead of 56→32, exit 1. `--flatten` changes the middle chart lift from `4/765` to `1/765`: unexpected edge `x_k–b_*`, exit 1. Normal timing: 0.82 s wall incl. memcap, peak binary footprint reported by `/usr/bin/time -lp` about 2.1 MB (max RSS 12.7 MB). No floating classifications, frame sampling, or binary left behind.
