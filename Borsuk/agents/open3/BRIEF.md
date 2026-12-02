# Brief open3 — n = 4: the three-contact crux (Open3), proof lead

## Context (agent crux, DONE: Borsuk/agents/crux/STATUS.md, CRUX_STATE.md, SR_note.md, FS_note.md, S120_note.md, PAIR.md)
- **Open3** (Lean statement in Borsuk/agents/lean6/Route6.lean): every compact K ⊂ ℝ⁴ of diameter 1 whose circumcentre is held by 3 contacts, with r ∈ [3/10, 1/3], splits into 5 parts. Borsuk(4) needs Open3 ∧ Open4 ∧ Open5 (Borsuk/LEDGER.md).
- **Proved, reviewed:**
  - Theorem SR (any n): a constant-width body splits into n + 1 parts iff the closure of its singular set does.
  - Theorem FS: if the singular set is finite, the body splits iff the diameter graph of the singular set is (n + 1)-colourable.
  - At the crux (m = 3, r = 1/3, unit equilateral contact triangle), finite sets split when they are spherical or bulge-free (S120), have shallow bulges (D3E), or satisfy TRI2 (Lemma Q + Theorem R).
- **Open:**
  - **Lemma X:** every finite crux set satisfies TRI2; canonical form X″. Numerically always true: 2,600 sets, and every exact adversary stalls.
  - Singular closures with infinitely many points (the compact problem).
  - Non-equilateral triangles with r ∈ [0.3, 1/3]. There the diameter graph is triangle-free for r < 1/3 (cex4 barrier B1).
- **Barriers:** fixed contacts+frame rules at the crux have margin < 2.01 % (DRAT); far graph β₅ ≥ 0.9899 (kissat; DRAT check running).

## Goals (in order)
1. **Prove Lemma X** in crux's precise form, with a fresh reviewer verdict. Agent cex4 is your exact adversary; coordinate through Borsuk/agents/crux/PAIR.md, adding a section "open3".
2. **Compact bridge** via SR/FS: handle singular closures with infinitely many points at the crux (uniform margins or compactness), or state the exact remaining obligation.
3. **Extend** from the equilateral crux to all three-contact configurations with r ∈ [0.3, 1/3].

## Method
Falsify first: target one precise missing lemma at a time. Get reviewer verdicts. Write Lean-friendly statements. Every compute expansion needs a prediction and a stopping trigger.
