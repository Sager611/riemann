import CutCode
import Mathlib.Analysis.Convex.KreinMilman
import Mathlib.Analysis.InnerProductSpace.PiL2
import Mathlib.LinearAlgebra.FiniteDimensional.Lemmas
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Module
import Mathlib.Tactic.Positivity

noncomputable section
namespace Five
open Set Filter Topology

abbrev P := Fin 4 → ℝ
def H.lin (a : H) : P →ₗ[ℝ] ℝ where
  toFun x := a.x*x 0 + a.y*x 1 + a.z*x 2 + a.t*x 3
  map_add' x y := by simp;ring
  map_smul' t x := by simp;ring
def H.eval (a : H) (x : P) := a.lin x + a.d
def poly (L : List H) := {x : P | ∀ a ∈ L, a.eval x ≤ 0}
def active (L : List H) (x : P) := L.filter fun a => decide (a.eval x = 0)
def face (L : List H) (x : P) :=
  {u ∈ poly L | ∀ a ∈ active L x, a.eval u = 0}

variable {a : H} {L : List H} {x y z : P}

lemma expr (a : H) (x : P) : a.eval x =
    a.x*x 0 + a.y*x 1 + a.z*x 2 + a.t*x 3 + a.d := rfl
@[fun_prop] lemma H.cont (a : H) : Continuous a.eval := by
  simp only [funext (expr a)];fun_prop

lemma eval_mix (a : H) (x y : P) (r s : ℝ) (he : r+s = 1) :
    a.eval (r • x + s • y) = r*a.eval x + s*a.eval y := by
  unfold H.eval
  rw [map_add,map_smul,map_smul,smul_eq_mul,smul_eq_mul]
  linarith only [congrArg (fun z : ℝ => z*a.d) he]

lemma poly_cons : poly (a::L) = {x : P | a.eval x ≤ 0} ∩ poly L := by
  ext; simp [poly]

lemma compact_cut (h : IsCompact (poly L)) (a : H) : IsCompact (poly (a::L)) := by
  rw [poly_cons]
  exact h.inter_left (isClosed_le a.cont continuous_const)

lemma convex_poly (L : List H) : Convex ℝ (poly L) := by
  intro u hu v hv r s hr hs he a ha
  rw [eval_mix a u v _ _ he]
  exact add_nonpos (mul_nonpos_of_nonneg_of_nonpos hr (hu a ha))
    (mul_nonpos_of_nonneg_of_nonpos hs (hv a ha))

@[simp] lemma mem_active : a ∈ active L x ↔ a ∈ L ∧ a.eval x = 0 := by simp [active]

lemma mem_face (hx : x ∈ poly L) : x ∈ face L x :=
  ⟨hx,fun _ ha => (mem_active.mp ha).2⟩

lemma between (_hx : x ∈ poly L) (hy : y ∈ poly L) (hz : z ∈ poly L)
    (h : x ∈ openSegment ℝ y z) : y ∈ face L x ∧ z ∈ face L x := by
  obtain ⟨r,s,hr,hs,he,rfl⟩ := h
  have aux (a : H) (ha : a ∈ active L (r • y + s • z)) :
      a.eval y = 0 ∧ a.eval z = 0 := by
    obtain ⟨h₁,h₂⟩ := mem_active.mp ha
    rw [eval_mix _ _ _ _ _ he] at h₂
    exact ⟨le_antisymm (hy _ h₁) (nonneg_of_mul_nonneg_right
      (by linarith only [h₂,mul_nonpos_of_nonneg_of_nonpos hs.le (hz _ h₁)]) hr),
      le_antisymm (hz _ h₁) (nonneg_of_mul_nonneg_right
        (by linarith only [h₂,mul_nonpos_of_nonneg_of_nonpos hr.le (hy _ h₁)]) hs)⟩
  exact ⟨⟨hy,fun _ h => (aux _ h).1⟩,⟨hz,fun _ h => (aux _ h).2⟩⟩

lemma face_closed (L : List H) (x : P) (hc : IsCompact (poly L)) : IsCompact (face L x) := by
  suffices IsClosed {u | ∀ a ∈ active L x, a.eval u = 0} from hc.inter_right this
  simp only [ofPred_forall]
  exact isClosed_iInter fun a => isClosed_iInter fun _ => isClosed_eq a.cont continuous_const

lemma face_convex (L : List H) (x : P) : Convex ℝ (face L x) := by
  intro u hu v hv r s hr hs he
  refine ⟨convex_poly _ hu.1 hv.1 hr hs he,?_⟩
  intro a ha
  rw [eval_mix _ _ _ _ _ he,hu.2 _ ha,hv.2 _ ha]; ring

lemma face_extreme (h : y ∈ (face L x).extremePoints ℝ) :
    y ∈ (poly L).extremePoints ℝ := by
  refine ⟨h.1.1,?_⟩
  intro u hu v hv hy
  obtain ⟨a,b⟩ := between h.1.1 hu hv hy
  have he {p : H} (hp : p ∈ active L x) : p ∈ active L y :=
    mem_active.mpr ⟨(mem_active.mp hp).1,h.1.2 _ hp⟩
  exact h.2 ⟨hu,fun _ hp => a.2 _ (he hp)⟩ ⟨hv,fun _ hp => b.2 _ (he hp)⟩ hy

lemma extreme_card (h : x ∈ (poly L).extremePoints ℝ) :
    4 ≤ (active L x).length := by
  classical
  by_contra! hsmall
  let T := active L x
  let F : P →ₗ[ℝ] (Fin T.length → ℝ) := LinearMap.pi fun i => (T.get i).lin
  have hf : LinearMap.ker F ≠ ⊥ := LinearMap.ker_ne_bot_of_finrank_lt (by
    simp only [P,Module.finrank_fin_fun];exact hsmall)
  obtain ⟨v,hv,hne⟩ := Submodule.exists_mem_ne_zero_of_ne_bot hf
  have hzero (a : H) (ha : a ∈ L) (he : a.eval x = 0) : a.lin v = 0 := by
    obtain ⟨i,rfl⟩ := List.mem_iff_get.mp (show a ∈ T from mem_active.mpr ⟨ha,he⟩)
    exact congrFun (LinearMap.mem_ker.mp hv) i
  have admissible : ∀ᶠ t : ℝ in 𝓝 0, x + t • v ∈ poly L := by
    change ∀ᶠ t : ℝ in 𝓝 0, ∀ a ∈ L, a.eval (x+t • v) ≤ 0
    apply (eventually_all_finite (p := fun a t => a.eval (x+t • v) ≤ 0) (List.finite_toSet L)).2
    intro a ha
    rcases (h.1 a ha).eq_or_lt with he|he
    · exact Eventually.of_forall fun t => by
        unfold H.eval
        rw [map_add,map_smul,hzero a ha he,smul_zero,add_zero]
        exact he.le
    have hc : Continuous (fun t : ℝ => a.eval (x+t • v)) := by fun_prop
    exact (hc.continuousAt.eventually (gt_mem_nhds (by simpa using he :
      a.eval (x+(0:ℝ) • v) < 0))).mono (fun _ ht => le_of_lt ht)
  obtain ⟨δ,hδ,hd⟩ := Metric.eventually_nhds_iff.mp admissible
  have plus := hd (y := δ/2) (by rw [Real.dist_eq];simp [abs_of_pos (half_pos hδ)];linarith)
  have minus := hd (y := -(δ/2)) (by rw [Real.dist_eq];simp [abs_of_pos (half_pos hδ)];linarith)
  have he := h.2 plus minus ⟨1/2,1/2,by norm_num,by norm_num,by norm_num,by module⟩
  exact hne ((smul_eq_zero.mp (add_eq_left.mp he)).resolve_left (by positivity))

end Five
