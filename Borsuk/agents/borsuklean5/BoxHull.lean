import Clip
import Mathlib.Analysis.Convex.Strict.Extreme

noncomputable section
namespace Five
open Set

def bottom (lo : ℤ) : P := ![0,0,0,(lo:ℝ)/10]

lemma box_iff (lo : ℤ) (x : P) :
    x ∈ poly (H.box lo) ↔
      (0 ≤ x 0 ∧ x 0 ≤ 1) ∧ (0 ≤ x 1 ∧ x 1 ≤ 1) ∧ (0 ≤ x 2 ∧ x 2 ≤ 1) ∧
        (lo:ℝ)/10 ≤ x 3 ∧ x 3 ≤ 1 := by
  simp [poly,H.box,expr]
  constructor
  · rintro ⟨a,b,c,d,e,f,g,h⟩
    exact ⟨⟨by linarith, by linarith⟩,⟨by linarith,by linarith⟩,
      ⟨by linarith,by linarith⟩,by linarith,by linarith⟩
  rintro ⟨⟨a,b⟩,⟨c,d⟩,⟨e,f⟩,g,h⟩
  repeat' first | constructor | linarith

lemma box_eq (lo : ℤ) : poly (H.box lo) = univ.pi (fun i => Icc (bottom lo i) 1) := by
  ext x
  rw [box_iff]
  constructor
  · rintro ⟨a,b,c,d⟩ i _
    fin_cases i
    · exact a
    · exact b
    · exact c
    exact d
  intro h
  exact ⟨h 0 trivial,h 1 trivial,h 2 trivial,h 3 trivial⟩

lemma box_compact (lo : ℤ) : IsCompact (poly (H.box lo)) := by
  rw [box_eq]
  exact isCompact_univ_pi fun _ => isCompact_Icc

lemma box_covers (lo : ℤ) (hlo : lo ≤ 10) : Covers (H.box lo) (H.initial lo) := by
  intro x hx
  rw [box_eq, extremePoints_pi] at hx
  have aux (i : Fin 4) (m : ℤ) (hm : bottom lo i = (m:ℝ)/10) (hl : m ≤ 10) :
      ∃ j ∈ [m,10], x i = (j:ℝ)/10 := by
    have hu : bottom lo i ≤ 1 := by
      have he : (m:ℝ) ≤ 10 := by exact_mod_cast hl
      rw [hm];linarith
    have he : x i ∈ (Icc (bottom lo i) 1).extremePoints ℝ := hx i trivial
    rw [extremePoints_Icc hu,hm] at he
    rcases he with he | he
    · exact ⟨m,by simp,he⟩
    exact ⟨10,by simp,by norm_num;exact he⟩
  obtain ⟨a,ha,xa⟩ := aux 0 0 (by simp [bottom]) (by decide)
  obtain ⟨b,hb,xb⟩ := aux 1 0 (by simp [bottom]) (by decide)
  obtain ⟨c,hc,xc⟩ := aux 2 0 (by simp [bottom]) (by decide)
  obtain ⟨t,ht,xt⟩ := aux 3 lo rfl hlo
  refine ⟨⟨a,b,c,t,10⟩,?_,by norm_num,?_⟩
  · exact List.mem_flatMap.mpr ⟨_,ha,List.mem_flatMap.mpr ⟨_,hb,List.mem_flatMap.mpr
      ⟨_,hc,List.mem_map.mpr ⟨_,ht,rfl⟩⟩⟩⟩
  ext i;fin_cases i <;> simp [H.pt,xa,xb,xc,xt]

lemma compact_run (cs L : List H) (h : IsCompact (poly L)) :
    IsCompact (poly (cs.reverse ++ L)) := by
  induction cs generalizing L with
  | nil => simpa
  | cons a cs ih => simpa using ih _ (compact_cut h a)

/-- Every closed convex test holding on the computed integer vertices
holds throughout the polytope, including lower-dimensional cells. -/
theorem lift_test (lo : ℤ) (hlo : lo ≤ 10) (cs : List H) {A : Set P}
    (hc : IsClosed A) (hv : Convex ℝ A)
    (test : ∀ p ∈ H.vertices lo cs, 0 < p.d → p.pt ∈ A)
    {x : P} (hx : x ∈ poly (H.box lo)) (he : x ∈ poly cs) : x ∈ A := by
  let L := cs.reverse ++ H.box lo
  have hs : (poly L).extremePoints ℝ ⊆ A := by
    intro z hz
    obtain ⟨p,hp,hd,rfl⟩ := (box_covers lo hlo).run (box_compact _) cs z hz
    exact test p hp hd
  have h := closure_minimal (convexHull_min hs hv) hc
  rw [closure_convexHull_extremePoints (compact_run _ _ (box_compact _)) (convex_poly _)] at h
  apply h
  intro a ha
  rcases List.mem_append.mp ha with ha|ha
  · exact he _ (List.mem_reverse.mp ha)
  exact hx _ ha

end Five
