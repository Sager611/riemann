import LNPhiChk

/-! Kernel-cost pilot (not a deliverable): the 16 depth-4 subtrees of bb5, kernel-checked one by one. -/

namespace Borsuk58
namespace ThmA

def sub : List Bool → Box → Box
  | [], b => b
  | x :: xs, b => sub xs (if x then b.split.2 else b.split.1)

set_option profiler true
set_option profiler.threshold 500

set_option maxRecDepth 100000 in
theorem ks0 : bb 5 (1 / 1000) 26 (sub [false, false, false, false] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks1 : bb 5 (1 / 1000) 26 (sub [false, false, false, true] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks2 : bb 5 (1 / 1000) 26 (sub [false, false, true, false] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks3 : bb 5 (1 / 1000) 26 (sub [false, false, true, true] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks4 : bb 5 (1 / 1000) 26 (sub [false, true, false, false] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks5 : bb 5 (1 / 1000) 26 (sub [false, true, false, true] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks6 : bb 5 (1 / 1000) 26 (sub [false, true, true, false] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks7 : bb 5 (1 / 1000) 26 (sub [false, true, true, true] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks8 : bb 5 (1 / 1000) 26 (sub [true, false, false, false] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks9 : bb 5 (1 / 1000) 26 (sub [true, false, false, true] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks10 : bb 5 (1 / 1000) 26 (sub [true, false, true, false] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks11 : bb 5 (1 / 1000) 26 (sub [true, false, true, true] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks12 : bb 5 (1 / 1000) 26 (sub [true, true, false, false] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks13 : bb 5 (1 / 1000) 26 (sub [true, true, false, true] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks14 : bb 5 (1 / 1000) 26 (sub [true, true, true, false] root) = true := by decide +kernel

set_option maxRecDepth 100000 in
theorem ks15 : bb 5 (1 / 1000) 26 (sub [true, true, true, true] root) = true := by decide +kernel

end ThmA
end Borsuk58
