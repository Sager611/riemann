# Endpoint proof audit and dependency plan

Estimates are initial Lean line ranges, not completion estimates. No mathematical claim of completion.

| Obligation | Dependencies and source | Lines | Risk |
|---|---|---:|---|
| Endpoint, C, OSI | [Terms](Terms.lean), [comparison](STATEMENTS.md) | 150 | Low |
| Coordinate, support identities | [REDUCTION](../borsukhalf4/REDUCTION.md) 2–3, [HalfCircle](../borsukhalf4/HalfCircle.lean) coord_gt_depth, quadric | 200–400 | Low |
| Arc persistence, turns | REDUCTION 4–6. Unit vectors instead of angles; determinants for signed order. Support pair serves a phase iff its two normals occupy opposite quadrants. | 250–500 | Medium |
| Single-point bounds | REDUCTION 7; HalfCircle.quotient_bound. For sub, compare Ms times the base RHS to the current RHS directly using ε ≤ p+q. | 200–450 | Medium |
| Two-point bounds | REDUCTION 8. Use α itself to average c and b; show α(R_c−R_b) ≤ R_t−R_b without introducing α₀. | 300–600 | High |
| No full phase cover | Above + OSI → Theorem 9; handle m = 1/2 by storing a finite R placeholder and requiring q = 0 there. Specialise to finite X by least R and a direct similarity. | 300–600 | Medium |
| Certificate | [Integer checker](../borsukhalf4/verify2.rs), [rows](../borsukhalf4/table.txt). Sound box exclusions, recursive splits, row validation. | 1200–3000 | High: evaluation scale |
| Frame and compact tools | [Endpoint](../borsukphases4/Endpoint.lean), [CLOSED](../borsukhalf4/CLOSED.md) §0. Coordinate map, equilateral equality case, compactness of pairs, tangents. | 800–1600 | Medium |
| Gapped | CLOSED §1 and closed graph limits | 400–900 | Medium |
| Dense | CLOSED §2, HalfCircle.state_angle and no_coexistence. Shell threshold choice, state transitions, chains, modular sectors, pigeonhole. | 2500–6000 | High |
| Empty | CLOSED §3 and no full phase cover. Two limits in order; record 1−2m instead of compactified radius. | 900–2000 | High |
| Uniform endpoint | Compact theorem, hyperspace subsequences and thickened classes as in CLOSED corollary (endpoint only) | 250–600 | Medium |

## Referee notes

- The unit pair through Tᵢ already forces negative transverse product using δ ≤ τ and the strictly positive edge coordinates. This bypasses invoking the full projection lemma until the compact cases.
- Persistence must use a **single** earlier choice compatible with every later bound. Picking unrelated paths at the sampled phases does not justify (B).
- In (A), strict projection increase forces M_c < M_t. Thus when m_t < 1/2 and M_t ≥ 1 all three radii in the averaging argument are finite. For M_c ≥ 1 the scale (1−2m_b)(3−2M_c)/(1−2m_c) is between 1 and its t counterpart. For M_c ≤ 1 use scale 1. This gives both directions of the comparison needed for averaging.
- The bounded-region paragraph invokes β ≤ 142.5° without listing that restriction in its opening sentence. Impose it (or an equivalent algebraic bound) for the actual rows. Without it, as β → 180°, λ = 2, ν = 6, M = μ = 1 satisfy the normal constraints eventually, contrary to a blanket ν ≤ 5. This is not a counterexample to OSI.
- In case 1 let ϱᵢ shrink *after* fixing ϱ: this excludes x approaching the other two contacts. In case 2 the T-far versions of (U1) use the strictly weaker shell thresholds. Use (2)–(3) only for both |b| ≥ u. Trim chains at their last lower crossing as in [review](../borsukhalf4/review/R1_2026-12-24.md). The angle near 90° for mixed old/new assignments requires opposite balls and the critical sectors (or a conflict), not arbitrary equal colours.
- In case 3 do not take diagonal limits of qR′. Freeze the tested point first, take the support limit, then the point limit. At infinite R, recover equality from the reverse inequality given by qR ≥ 0. No bound on R is inferred from compactness of m.

## Case 2 implementation plan

Relabel blind coordinates i,j. Near either contact let Core mean that coordinate ≥ 9/10. Low means k ≤ |b|/10. Angles measured with a frame of either orientation; in the frame use a sliding unnormalised normal d = (1−t,t) as t goes from 0 to 1. The i-colour bits test X and det(d,b); the j-colour bits test dot(d,b) and Y. Equal bits imply (1−t)b·b′ ≥ 0, and terminal colours are disjoint. A conflict at adjacent t forces both points to switch bits and lie very near ±d (i) or its perpendicular (j). A directed link from new to old turns by −90° in the frame.

Replace the fixed shells by induction from the terminal state: at every upper cutoff request a colouring of the whole Core with positive margin, using the given state above cutoff and the spare colour only on high points below cutoff. Reachability of low critical pairs implements a step. Failure yields low chains from arbitrarily small radius to a fixed positive radius. Opposite orientations use the existing no_coexistence lemma with a common separating radius (compactness keeps both ends clear). Choose one orientation or the other after finding a blocked direction. No need for a finite shell count. Outside the core use the original arc rule and U2/U3.
