# Brief normal4 — n = 4: the normal-space (fitting-cover) approach to the middle band

## Context
- Borsuk(4) ⟺ Open3 ∧ Open4(0.369) ∧ Open5(0.3795) (Lean, Settle4.borsuk4_iff_open_final; Borsuk/LEDGER.md).
- **Theorem SR** (any n): a constant-width body splits iff the closure of its singular set does (agents/crux/SR_note.md, FS_note.md).
- **Fitting form of Proposition N** (proved; agents/open3/CRUX_AFTER_X.md §4). A constant-width K splits ⟺ there are open O₁..O₅ ⊂ S³ with O_i ∩ (−O_i) = ∅ such that every normal cone N(y) lies inside one O_i.
- **Facts about normal cones:**
  - angular diameter ≤ 60°;
  - circumradius ≤ arccos √(5/8) = 37.76°, with equality iff the point is a vertex of a unit regular simplex in K;
  - the fixed regular-simplex cover fits every cell of circumradius < 24.09°, so "blunt" bodies split;
  - crux contact cells have circumradius exactly 30°.
- This approach is not subject to the position-space band barrier (crux: contacts+frame rules have margin < 2.01 %).

## Goal
Prove fitting-cover lemmas that settle whole regimes of the middle band. Examples:
- (a) a K-adapted antipodal-free 5-family for every crux body (a "normal-space Lemma B");
- (b) a structure theorem for constant-width bodies with large normal cones (circumradius between 24.09° and 37.76°): how many such cones, how placed, and their relation to contacts and r;
- (c) combine with contact geometry so that each Open row reduces to finitely many cone patterns.

Or find the exact obstruction. Falsify first, prediction and stop trigger first, reviewer verdicts, Lean-friendly statements. Work in Borsuk/agents/normal4/.
