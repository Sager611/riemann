# Fresh review 3 of CAPTURE2.md — fix check of review 2 (reviewer subagent, Thu Dec  3 19:28:24 UTC 2026)

| Fix | Verdict | Finding |
|---|---|---|
| 1. D4 witness and scope | **NOT APPLIED** throughout | §4 correctly restricts variable \(h\) to \(0.3<r\le0.4\), and the fixed witness works for every \(r\ge0.31\). The headline still identifies the actual-chord supremum with Theorem L’s cap radius. Write \(\rho_1\ge\sup_{\rm actual}D4>s_0\). This makes the **cap factor** trivial; it does not show the layer estimate fails. |
| 2. Sufficiency and radius | **NOT APPLIED** throughout | §5 and Corollary R now state sufficiency. The opening “VF chords do not prevent the union bound past \(r_{\rm vf}\)” still lacks the requested endpoint. Say “VF leaves a positive budget for \(r_{\rm vf}<r\le0.3121\).” |
| 3. Display checks and `.3043` | **APPLIED** | The exact-rational `DISPLAY` checks cover the Theorem V displays; \(1.033507\) is retained as an upper estimate, not evidence that the exact value exceeds 1. |
| 4. C0 and rigid chord | **APPLIED** | “Near-converse,” the approximate gap, the endpoint norms of \(As^v,At^v\), and their **squared** separation are correct. |
| 5. Candidates and ratios | **WRONG** in one qualifier | The values and ceiling/count distinction are correct. At `.3110`, the difference is \(0.34090\%\) of the ceiling: **about**, not **at most**, \(0.34\%\). Specify that the four ratios use *unrounded* certificate ceilings; the displayed `.000320` would give \(33{,}354\), not \(33{,}314\). |

Two remaining label issues: SLSQP gives candidates **in the exact-chord model, subject to feasibility tolerances**, not verified exact chords. Comparing those candidates with ceilings also does not establish that the \(\varepsilon\) gap comes from (I9); qualify that attribution.

**OVERALL: PASS WITH FIXES.** Correct the two headlines and numerical wording above. No Theorem V ceiling needs changing.