import Sparse
import Frame

/-! The remaining branch is two blind contacts. -/
namespace Three

def Pt.rotate (x : Pt) : Pt := ⟨x.j,x.k,x.i,x.d,x.b⟩

@[fun_prop] lemma Pt.rotate_cont : Continuous Pt.rotate := by unfold rotate;fun_prop

lemma rotation (x y : Pt) : slack x.rotate y.rotate = slack x y := by
  unfold slack Pt.rotate;ring

variable {X : Set Pt}

lemma Model.rotate (m : Model X) : Model (Pt.rotate '' X) := by
  refine ⟨m.compact.image Pt.rotate_cont,?_,?_⟩
  · rintro _ ⟨x,hx,rfl⟩
    obtain ⟨a,b,c,d,e,f,g⟩ := m.good x hx
    exact ⟨b,c,a,d,e,by change x.j+x.k+x.i=1+x.d; linarith,(rotation _ _).trans g⟩
  rintro _ ⟨x,hx,rfl⟩ _ ⟨y,hy,rfl⟩
  rw [rotation];exact m.compat _ hx _ hy

lemma paint_rot (h : Paint (Pt.rotate '' X)) : Paint X := by
  obtain ⟨ε,hε,f,hf⟩ := h
  refine ⟨ε,hε,fun x => f x.rotate,?_⟩
  intro x hx y hy he
  rw [← rotation]
  exact hf _ ⟨x,hx,rfl⟩ _ ⟨y,hy,rfl⟩ he

def DenseCase : Prop := ∀ X, Model X → Blind X Pt.i → Blind X Pt.j → Paint X

lemma sparse_pair (m : Model X) (hi : Thin X Pt.ti) (hk : Thin X Pt.tk) : Paint X := by
  obtain ⟨a,ha,ha',hai⟩ := hi
  obtain ⟨b,hb,_,hbk⟩ := hk
  apply Sparse.paint (c := min a b)
  exact ⟨m,lt_min ha hb,(min_le_left _ _).trans ha',
    fun x hx => (mul_le_mul_of_nonneg_right (min_le_left _ _) x.rad0).trans (hai x hx),
    fun x hx => (mul_le_mul_of_nonneg_right (min_le_right _ _) x.rad0).trans (hbk x hx)⟩

theorem sufficient (dense : DenseCase) : UniformEndpoint := by
  apply endpoint_of_paint
  intro X m
  by_contra hn
  have hn1 := mt paint_rot hn
  have hn2 := mt paint_rot hn1
  have pair {Y : Set Pt} (g : Model Y) (n : ¬ Paint Y) (a : Thin Y Pt.ti) :
      Blind (Pt.rotate '' (Pt.rotate '' Y)) Pt.i := by
    rcases classify g.rotate.rotate (mt paint_rot (mt paint_rot n)) with k|k
    · exact k
    obtain ⟨c,hc,hc',e⟩ := k
    exact (n (sparse_pair g a ⟨c,hc,hc',fun x hx => e _ ⟨_,⟨x,hx,rfl⟩,rfl⟩⟩)).elim
  have blind {Y : Set Pt} (g : Model Y) (n : ¬ Paint Y) (a : Blind Y Pt.i) : False := by
    rcases classify g.rotate (mt paint_rot n) with j|j
    · exact n (dense _ g a (fun x hx => j _ ⟨x,hx,rfl⟩))
    rcases classify g.rotate.rotate (mt paint_rot (mt paint_rot n)) with k|k
    · exact n (paint_rot (paint_rot (dense _ g.rotate.rotate k
        (by rintro _ ⟨_,⟨x,hx,rfl⟩,rfl⟩;exact a x hx))))
    obtain ⟨d,hd,hd',f⟩ := j
    exact n (paint_rot (paint_rot (sparse_pair g.rotate.rotate k
      ⟨d,hd,hd',by rintro _ ⟨z,hz,rfl⟩;exact f z hz⟩)))
  have ti := (classify m hn).resolve_left (blind m hn)
  exact blind m.rotate.rotate hn2 (pair m hn ti)

#print axioms sufficient
end Three
