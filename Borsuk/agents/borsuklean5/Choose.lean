import Intervals

namespace Five
open Moment

def Good (r : Invoice) := cert r.1 r.2 = true ∧ both r.1 = true ∧ work r.1 r.2 = true

lemma grid_sound {cs : List Invoice} (good : ∀ i ∈ cs, Good i) {hs : List ℚ}
    (checked : ranges hs cs = true) (low : hs.head? = some 0) (high : hs.getLast? = some 1)
    (len : 2 ≤ hs.length) {R h : ℝ} (hl : 3659/10000 ≤ R) (hu : R ≤ 3884/10000)
    (hp : 0 ≤ h) (hh : 16*h^2 ≤ R) (hg : R-h^2 < 36384/100000) :
    ∃ c b, Band c b R h := by
  obtain ⟨l,u,hl',hu',he⟩ := crossing edges (fun x y => across hs (coveredBy x y cs)) R
    checked (3659/10000) (3884/10000) rfl rfl (by decide)
    (by simpa using hl) (by simpa using hu)
  obtain ⟨a,z,ha,hz,hc⟩ := crossing hs (coveredBy l u cs) h he 0 1 low high len
    (by simpa using hp) (by norm_num; nlinarith)
  rcases Bool.or_eq_true_iff.mp hc with hin|hc
  · rcases of_decide_eq_true hin with hbound|⟨hpos,hbound⟩
    · have h₀ := (Rat.cast_le (K := ℝ)).mpr hbound
      unfold K at h₀
      push_cast at h₀
      linarith only [h₀,hg,hl',pow_le_pow_left₀ hp hz 2]
    have h₀ := (Rat.cast_lt (K := ℝ)).mpr hbound
    push_cast at h₀
    have h₁ : 0 ≤ (a:ℝ) := by exact_mod_cast hpos
    linarith only [h₀,hh,hu',pow_le_pow_left₀ h₁ ha 2]
  obtain ⟨⟨c,b⟩,hm,hc⟩ := List.any_eq_true.mp hc
  obtain ⟨hn,h₁,h₂,h₃,h₄⟩ := of_decide_eq_true hc
  obtain ⟨hc,hp',hw⟩ := good _ hm
  refine ⟨c,b,hc,hp',hw,hn,le_trans ((Rat.cast_le (K := ℝ)).mpr h₁) hl',?_,
    le_trans ((Rat.cast_le (K := ℝ)).mpr h₃) ha,
    le_trans hz ((Rat.cast_le (K := ℝ)).mpr h₄)⟩
  have ht := hu'.trans ((Rat.cast_le (K := ℝ)).mpr h₂)
  unfold r limit
  split
  · rw [Rat.cast_min]
    apply le_min ht
    have hu'' := hz.trans ((Rat.cast_le (K := ℝ)).mpr h₄)
    have hh' := pow_le_pow_left₀ hp hu'' 2
    unfold K;push_cast;linarith
  exact ht

end Five
