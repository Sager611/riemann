import Crossing
import Hom

noncomputable section
namespace Five
open Set

variable {a p q : H} {L v : List H} {x : P}

def Covers (L v : List H) := ∀ x ∈ (poly L).extremePoints ℝ, ∃ p ∈ v, 0 < p.d ∧ x = p.pt

lemma face_eq (hp : 0 < p.d) (he : a.eval p.pt = 0) : a.dot p = 0 := by
  rw [H.dot_eval _ _ hp] at he
  have hd : (0:ℝ) < p.d := by exact_mod_cast hp
  exact_mod_cast (div_eq_zero_iff.mp he).resolve_right hd.ne'

lemma common_count (hp : 0 < p.d) (hq : 0 < q.d)
    (hu : p.pt ∈ face L x) (hv : q.pt ∈ face L x) :
    (active L x).length ≤ (H.bind (H.bind L p) q).length := by
  induction L with
  | nil => simp [active,H.bind]
  | cons a L ih =>
    have sub {u : P} (h : u ∈ face (a::L) x) : u ∈ face L x := by
      refine ⟨fun b hb => h.1 b (by simp [hb]),?_⟩
      intro b hb
      obtain ⟨h₁,h₂⟩ := mem_active.mp hb
      exact h.2 _ (mem_active.mpr ⟨by simp [h₁],h₂⟩)
    have h := ih (sub hu) (sub hv)
    by_cases ha : a.eval x = 0
    · have h₀ : a ∈ active (a::L) x := mem_active.mpr ⟨by simp,ha⟩
      have h₁ := face_eq hp (hu.2 a h₀)
      have h₂ := face_eq hq (hv.2 a h₀)
      simpa [active,H.bind,ha,h₁,h₂] using Nat.succ_le_succ h
    simp only [active,H.bind] at h ⊢
    simp only [List.filter_cons,ha,decide_false,Bool.false_eq_true,↓reduceIte]
    split
    · simp only [List.filter_cons];split
      · rw [List.length_cons];omega
      exact h
    exact h

lemma new_vertex (h : x ∈ (poly (a::L)).extremePoints ℝ) (_hz : a.eval x = 0)
    (hp : 0 < p.d) (hq : 0 < q.d) (hu : p.pt ∈ face L x) (hv : q.pt ∈ face L x)
    (hl : a.dot p < 0) (hr : 0 < a.dot q) :
    0 < (a.meet p q).d ∧ x = (a.meet p q).pt := by
  obtain ⟨hd,r,s,hr',hs',he,hm,ha⟩ := H.meet_spec hp hq hl hr
  have hf : (a.meet p q).pt ∈ face L x := by
    rw [hm];exact face_convex L x hu hv hr'.le hs'.le he
  refine ⟨hd,(unique h ?_).symm⟩
  refine ⟨by rw [poly_cons]; exact ⟨ha.le,hf.1⟩,?_⟩
  intro b hb
  obtain ⟨hb,he⟩ := mem_active.mp hb
  rcases List.mem_cons.mp hb with rfl|hb
  · exact ha
  exact hf.2 _ (mem_active.mpr ⟨hb,he⟩)

lemma Covers.clip (h : Covers L v) (hc : IsCompact (poly L)) (a : H) :
    Covers (a::L) (H.clip L a v) := by
  intro x hx
  by_cases ho : x ∈ (poly L).extremePoints ℝ
  · obtain ⟨p,hp,hd,rfl⟩ := h x ho
    have he := hx.1 a (List.mem_cons_self ..)
    rw [H.dot_eval _ _ hd] at he
    have hi : a.dot p ≤ 0 := by
      rw [div_le_iff₀ (by exact_mod_cast hd : (0:ℝ) < p.d),zero_mul] at he
      exact_mod_cast he
    exact ⟨p,List.mem_append_left _ (List.mem_filter.mpr ⟨hp,decide_eq_true hi⟩),hd,rfl⟩
  obtain ⟨hz,⟨u,hu,hl⟩,w,hw,hr⟩ := parts hx ho
  obtain ⟨u,hu',hu,hl⟩ := side_exists hc hu hl
  obtain ⟨w,hw',hw,hr⟩ := side_exists' hc hw hr
  obtain ⟨p,hp,hd,rfl⟩ := h _ hu'
  obtain ⟨q,hq,hd',rfl⟩ := h _ hw'
  rw [H.dot_eval _ _ hd,div_lt_iff₀ (by exact_mod_cast hd : (0:ℝ) < p.d),zero_mul] at hl
  rw [H.dot_eval _ _ hd',lt_div_iff₀ (by exact_mod_cast hd' : (0:ℝ) < q.d),zero_mul] at hr
  have h₁ : a.dot p < 0 := by exact_mod_cast hl
  have h₂ : 0 < a.dot q := by exact_mod_cast hr
  have h₃ : 3 ≤ (H.bind (H.bind L p) q).length := by
    apply le_trans _ (common_count hd hd' hu hw)
    have hh := extreme_card hx
    simp [active,hz] at hh ⊢
    omega
  refine ⟨a.meet p q,?_,new_vertex hx hz hd hd' hu hw h₁ h₂⟩
  exact List.mem_append_right _ (List.mem_flatMap.mpr
    ⟨p,List.mem_filter.mpr ⟨hp,decide_eq_true h₁⟩,List.mem_map.mpr
      ⟨q,List.mem_filter.mpr ⟨List.mem_filter.mpr ⟨hq,decide_eq_true h₂⟩,decide_eq_true h₃⟩,rfl⟩⟩)

lemma Covers.run (h : Covers L v) (hc : IsCompact (poly L)) (cs : List H) :
    Covers (cs.reverse ++ L) (H.run L v cs) := by
  induction cs generalizing L v with
  | nil => simpa [H.run]
  | cons a cs ih =>
    simpa [H.run] using ih (h.clip hc a) (compact_cut hc a)

end Five
