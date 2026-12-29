import OrderPairs
import SmallDist

noncomputable section
namespace Small
open scoped RealInnerProductSpace

def ax (v : Gen) : E := (Real.sqrt 3)⁻¹ • (v 0+v 1)
def ay (v : Gen) : E := (Real.sqrt 15)⁻¹ • ((2:ℝ) • (v 0+v 1)+(3:ℝ) • (v 2+v 3))
def az (v : Gen) : E := (Real.sqrt 10/5) • (v 0-v 1)
def at' (v : Gen) : E := (Real.sqrt 10/5) • (v 2-v 3)

def basis4 (v : Gen) : J → E := ![Real.sqrt 2 • ax v,Real.sqrt 2 • ay v,az v,at' v]

def clean (v : Gen) (x : E) : Vec ℝ :=
  ⟨⟪basis4 v 0,x⟫,⟪basis4 v 1,x⟫,⟪basis4 v 2,x⟫,⟪basis4 v 3,x⟫⟩

lemma orth (v : Gen) (h : Regular v) : Orthonormal ℝ (basis4 v) := by
  rw [orthonormal_iff_ite]
  intro i j
  have he := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 2)
  have hc := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  have hy := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 15)
  have ht := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 10)
  unfold Regular at h
  fin_cases i <;> fin_cases j
  case' «0».«0» => change ⟪Real.sqrt 2 • ax v,Real.sqrt 2 • ax v⟫ = 1
  case' «0».«1» => change ⟪Real.sqrt 2 • ax v,Real.sqrt 2 • ay v⟫ = 0
  case' «0».«2» => change ⟪Real.sqrt 2 • ax v,az v⟫ = 0
  case' «0».«3» => change ⟪Real.sqrt 2 • ax v,at' v⟫ = 0
  case' «1».«0» => change ⟪Real.sqrt 2 • ay v,Real.sqrt 2 • ax v⟫ = 0
  case' «1».«1» => change ⟪Real.sqrt 2 • ay v,Real.sqrt 2 • ay v⟫ = 1
  case' «1».«2» => change ⟪Real.sqrt 2 • ay v,az v⟫ = 0
  case' «1».«3» => change ⟪Real.sqrt 2 • ay v,at' v⟫ = 0
  case' «2».«0» => change ⟪az v,Real.sqrt 2 • ax v⟫ = 0
  case' «2».«1» => change ⟪az v,Real.sqrt 2 • ay v⟫ = 0
  case' «2».«2» => change ⟪az v,az v⟫ = 1
  case' «2».«3» => change ⟪az v,at' v⟫ = 0
  case' «3».«0» => change ⟪at' v,Real.sqrt 2 • ax v⟫ = 0
  case' «3».«1» => change ⟪at' v,Real.sqrt 2 • ay v⟫ = 0
  case' «3».«2» => change ⟪at' v,az v⟫ = 0
  case' «3».«3» => change ⟪at' v,at' v⟫ = 1
  all_goals simp only [ax,ay,az,at',inner_add_left,
    inner_add_right,inner_sub_left,inner_sub_right,real_inner_smul_left,real_inner_smul_right,
    h]
  all_goals norm_num <;> field_simp <;> first | ring1 | linarith

def chart (v : Gen) (h : Regular v) : E ≃ₗᵢ[ℝ] E :=
  (OrthonormalBasis.mk (orth v h) (by
    rw [show Submodule.span ℝ (Set.range (basis4 v)) = ⊤ from
      Submodule.eq_top_of_finrank_eq (by rw [finrank_span_eq_card (orth v h).linearIndependent];simp [E,J])])).repr

def physical (v : Gen) (x : E) : Vec ℝ := coords (clean v x) ((U:ℝ)^2)

lemma reconstruct {v : Gen} (h : Regular v) (x : E) (i : J) :
    chart v h x i = ⟪basis4 v i,x⟫ := by
  simp [chart,OrthonormalBasis.repr_apply_apply]

lemma pack_clean {v : Gen} (h : Regular v) (x : E) (i : J) :
    tuple (clean v x) i = chart v h x i := by
  rw [reconstruct];fin_cases i <;> rfl

lemma prod_clean {v : Gen} (h : Regular v) (x y : E) :
    prod (clean v x) (clean v y) = ⟪x,y⟫ := by
  rw [← (chart v h).inner_map_map x y,PiLp.inner_apply]
  simp only [← pack_clean h,Real.inner_apply,Fin.sum_univ_four]
  rfl

lemma physical_diam {v : Gen} (h : Regular v) (x y : E) :
    di (physical v x) (physical v y) = ‖x-y‖^2 * U^4 := by
  have he (x y : E) : prod (physical v x) (physical v y) = ⟪x,y⟫ * U^4 := by
    rw [← prod_clean h]
    unfold physical prod coords Vec.map
    dsimp;ring
  rw [di,← prod_self,← prod_self,he,he,he,norm_sub_sq_real,
    real_inner_self_eq_norm_sq,real_inner_self_eq_norm_sq];ring

end Small
