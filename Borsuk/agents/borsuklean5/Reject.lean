import SmallFinish

/-! Negative controls. A modified input must be rejected, not merely
different from the supplied data. These are not imported by the theorems. -/
namespace NegativeControls
open Five Five.Moment Small

example : both { c0 with below := [], above := [] } = false := by native_decide
example : cert { c0 with forms := [] } bill0 = false := by native_decide

-- Remove every high-radius invoice. The seven-band coverage check must fail.
example : ranges endpoints rows = false := by native_decide

-- The first angle enclosure must reject a shift by one last-place unit.
example : bracket 13962 (cos0 + 1) sin0 = false := by native_decide

-- A lost stack frame, an invalid split and a fake root contradiction.
example : part word0 input0 [] = false := by native_decide
example : Small.check [rootBox] ["S 0 0 -1"] = none := by native_decide
example : Small.check [rootBox] ["D"] = none := by native_decide
example : Small.check [rootBox] ["I"] = none := by native_decide
example : Small.check [rootBox] ["O"] = none := by native_decide
example : Small.check [rootBox] [""] = none := by native_decide

-- A symmetric matrix with a positive diagonal but a negative eigenvalue.
example : pd 2 (freeze (fun i j => if i = j then 1 else 2)) = false := by native_decide

end NegativeControls
