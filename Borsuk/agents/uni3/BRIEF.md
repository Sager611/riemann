# uni3 — three-contact endpoint in ℝ⁶, ℝ⁷, ℝ⁸

Wave 1, 9 Dec 2026. Orca agent (pi, openai/gpt-6.2-sol, thinking max). Rules: Borsuk/agents/COMMON.md (attached; obey it). Write only in Borsuk/agents/uni3/. Paths below are relative to Borsuk/ unless they start with Borsuk/.

**Obligation.** For n ∈ {6, 7, 8}, the top of row 3 (r = 1/3, unit equilateral contacts, X ⊂ Ω₃ ⊂ W² ⊕ Π^{n−2}): one T < 1 such that every finite admissible X has an (n+1)-colouring with all monochromatic distances < T. Part of the open middle rows of borsukN_iff_rowsB (n = 6, 8) and borsuk7_iff_rowsB_sharp (agents/lean58/review/R5_orchestrator.md).
**Known.** Lemma Q for all n (agents/rows58/N5END_proofs.md P3); P4/P5: direction-class rules fail in ℝ⁵; contact-star barrier T ≥ m_n (m₆ = 0.8763, m₇ = 0.8820, m₈ = 0.8873, proved P5; m_n → 1); n = 5: R104, R105.
**Task 1 (falsify first).** Certified lower bounds on the endpoint margin for n = 6 (7 colours) by R104's method (exact coordinates, admissibility check, kissat + drat-trim; template agents/rows58/far_check5.py). Decision it informs: does the needed margin grow toward 1 with n, and which rule families are excluded?
**Task 2.** A dimension-general construction for n ≥ 6 using the extra colours (n + 1 colours, Π of dimension n − 2): e.g. a central simplex fan in Π combined with W-sectors and colours reserved near contacts. Prove a uniform margin for one n, then all three.
**Start.** agents/rows58/{N5END,N5END_proofs,LOW}.md, rounds/R104.md, R105.md, agents/lean58/review/R5_orchestrator.md. **Deliver.** A proved endpoint theorem for some n ∈ {6, 7, 8} (REVIEW_REQUEST.md), or certified bounds excluding named families.
