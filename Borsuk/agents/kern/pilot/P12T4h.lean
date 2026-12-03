import KT4Core2
set_option Elab.async false
set_option maxRecDepth 100000
set_option profiler true
set_option profiler.threshold 1
namespace Kern2.T4
noncomputable def T3c : TMat := ⟨(KQ.nat 1), (KQ.mk1 0 5200308914369309 53), (KQ.mk1 0 3677173697615391 53), (KQ.mk1 5200308914369309 0 52), (KQ.mk1 0 114911678050481 48), (KQ.mk1 2757880273211543 0 51)⟩
noncomputable def T3h : TMat := ⟨(KQ.nat 1), (KQ.mk1 0 5200308914369309 53), (KQ.mk1 0 1838586848807695 52), (KQ.mk1 5200308914369309 0 52), (KQ.mk1 0 114911678050481 48), (KQ.mk1 2757880273211543 0 51)⟩
#eval "MARK t4hleaf"
theorem t4hleaf : leafOKh T3h (KQ.mk1 529 0 13) (KQ.mk1 1 0 4) (KQ.mk1 9 0 7) true (ztQ true (KQ.mk1 0 13 6)) (zbQ true (KQ.mk1 0 13 6)) (facetK 0) (facetS 0) ⟨(KQ.mk1 0 3 2), (KQ.mk1 0 3 2), (KQ.mk1 0 3 2)⟩ ⟨(KQ.mk1 1 0 2), (KQ.mk1 1 0 2), (KQ.mk1 1 0 2)⟩ ⟨(KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28)⟩ ⟨(KQ.mk1 337612267 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 10778245 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28)⟩ = true := by decide +kernel
noncomputable def sub16 : CTree := (.node 2 (.leaf ⟨(KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28)⟩ ⟨(KQ.mk1 337612267 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 10778245 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28)⟩) (.leaf ⟨(KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 1), (KQ.mk1 0 0 28)⟩ ⟨(KQ.mk1 242712457 0 28), (KQ.mk1 0 0 28), (KQ.mk1 0 0 28), (KQ.mk1 10249001 0 28), (KQ.mk1 43321544 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28), (KQ.nat 0), (KQ.mk1 0 0 28)⟩))
#eval "MARK t4hsub2"
theorem t4hsub2 : treeOKh T3h (KQ.mk1 529 0 13) (KQ.mk1 1 0 4) (KQ.mk1 9 0 7) true (ztQ true (KQ.mk1 0 13 6)) (zbQ true (KQ.mk1 0 13 6)) (facetK 0) (facetS 0) ⟨(KQ.mk1 0 3 2), (KQ.mk1 0 3 2), (KQ.mk1 0 1 1)⟩ ⟨(KQ.mk1 1 0 2), (KQ.mk1 1 0 2), (KQ.mk1 1 0 1)⟩ sub16 = true := by decide +kernel
#eval "MARK end"
end Kern2.T4
