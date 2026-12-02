import L7T4
open T4Red T4Red.L6 T4Chk
set_option maxRecDepth 100000
set_option diagnostics true
set_option diagnostics.threshold 500
set_option profiler.threshold 50
namespace KernPilot
def la : Cand := ⟨(92107133 / 268435456 : ℚ), (168160276 / 268435456 : ℚ), 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0⟩
def lb : Cand := ⟨(149989171 / 268435456 : ℚ), 0, 0, (35842405 / 268435456 : ℚ), (63823031 / 268435456 : ℚ), 0, 0, 0, 0, 0, 0, (1 : ℚ), (109226620 / 268435456 : ℚ), 0, 0⟩
def lc : V3 := ⟨(-3 / 4 : ℚ), (-3 / 4 : ℚ), (-3 / 4 : ℚ)⟩
def ls : V3 := ⟨(1 / 4 : ℚ), (1 / 4 : ℚ), (1 / 4 : ℚ)⟩
theorem leaf_ok : leafOK T3c (1653 / 16384) false (ztQ false (-7 / 32)) (zbQ false (-7 / 32)) (facetK 6) (facetS 6) lc ls la lb = true := by decide +kernel
end KernPilot
#print axioms KernPilot.leaf_ok
