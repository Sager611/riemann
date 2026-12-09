# Minimal failed extensions — Q9

## F1: all pairs fail own-or-reserve, not the arbitrary-active patch

**Coordinates.** [REVIEW_REQUEST.md](REVIEW_REQUEST.md) gives the 28 prototypes. Take all neutral-max rays \((1-t)z+t v_j\) and the eight anchors. At \(t=10^{-9}\), \(T^2=9999999/10^7\), this is one exact 56-point sample. For a fixed pair \(P\), select the first listed partition neither block of which equals \(P\), and for each wing/group use the least \(j\in C\setminus P\) on its layer and matching gate. The eight selected rays plus anchors form a nonanchor deletion-minimal fixed-pair failure, checked for all 28 pairs. The full 56-point sample is not claimed minimal. The compact hull supplies these subcores at every eligible \(T<1\) by shrinking \(t\); ties at the prototypes are not used.

**Exterior and deletions on the intact eight-ray subcore at the replay threshold:** only anchors are frozen; no active vertex is far from an anchor, hence **no actual base-colour deletions**. The imposed rule allows only own or reserve at each selected endpoint (all labels outside \(P\)); exterior swaps cannot restore a colour forbidden by this policy. Each same-label match needs an endpoint in reserve. The complementary layer edge on each wing forces a reserve gate, and the opposite gates conflict. Deleting any ray admits own-or-reserve with recomputed activity. Relaxing the patch's palette repairs even the entire hull uniformly: send active layers to their low-group minimum, active positive gates to reserve, no exterior changes. This is not a broad batch failure.

## F2: failed aligned fusion, not a colour failure

The inherited [14-point fixture](../q9swap/MINIMAL_FAILURES.md) has lower sites 03,12,45 with squared edge 1/2 and height −1/2. Their squared circumradius is 1/6, so any point within unit distance of all three has height at most \(\sqrt{5/6}-1/2\). The inherited and new two-wing gate cores both exceed that positive height in every relabelling/reflection preserving the given anchor simplex. The fusion has no admissible colours or exterior to test. This rules out that alignment only; no assertion about other geometries.
