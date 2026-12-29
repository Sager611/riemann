import Radial
import Compact

noncomputable section
namespace Small
open Equiv Set
open scoped RealInnerProductSpace

def opposite : Perm J := Fin.revPerm

def label : Fin 3 → Perm J := ![1,Equiv.swap 1 2,Equiv.swap 1 3]

def Group (p : J → ℝ) (σ : Perm J) :=
  ∀ i j : J, i.val < 2 → 2 ≤ j.val → p (σ j) ≤ p (σ i)

def direct (σ : Perm J) := σ * opposite

def side (v : Gen) := {x : E | ∀ i j : J, i.val < 2 → 2 ≤ j.val → ⟪v j,x⟫ ≤ ⟪v i,x⟫}

lemma side_closed (v : Gen) : IsClosed (side v) := by
  simp only [side,Set.ofPred_forall]
  exact isClosed_iInter fun _ => isClosed_iInter fun _ => isClosed_iInter fun _ =>
    isClosed_iInter fun _ => isClosed_le (by fun_prop) (by fun_prop)

lemma side_perm {p : J → ℝ} {v : Gen} {x : E} (h : Regular v)
    {t : ℝ} (ht : 0 < t) (hx : x = t • combine v p) (σ : Perm J) :
    x ∈ side (v ∘ σ) ↔ Group p σ := by
  unfold Group
  simp only [side,Set.mem_ofPred_eq,Function.comp_apply,hx,real_inner_smul_right,h.dot,
    mul_le_mul_iff_right₀ ht]
  exact forall_congr' fun i => forall_congr' fun j => forall_congr' fun _ =>
    forall_congr' fun _ => by constructor <;> intro e <;> linarith

lemma selected {p : J → ℝ} {a b : J} (_hp : a ≠ b) (x : ∀ i, i ≠ a → i ≠ b → p i ≤ p a ∧ p i ≤ p b)
    {σ : Perm J} (h : (σ 0 = a ∧ σ 1 = b) ∨ (σ 0 = b ∧ σ 1 = a)) : Group p σ := by
  intro i j hi hj
  have hn : σ j ≠ σ 0 := σ.injective.ne (by intro eq;subst j;norm_num at hj)
  have hm : σ j ≠ σ 1 := σ.injective.ne (by intro eq;subst j;norm_num at hj)
  rcases h with ⟨rfl,rfl⟩|⟨rfl,rfl⟩ <;> fin_cases i <;>
    first | exact (x _ hn hm).1 | exact (x _ hn hm).2 | exact (x _ hm hn).1 |
      exact (x _ hm hn).2 | simp at hi

lemma labels {p q : J → ℝ} {v : Gen} (h : Regular v) (hp : weights p)
    (hq : weights q) (hl : largeAngle v p q) :
    ∃ k, (Group p (label k) ∧ Group q (direct (label k))) ∨
      (Group q (label k) ∧ Group p (direct (label k))) := by
  have aux (p : J → ℝ) (i : J) (hi : i ≠ reorder p 0) (hj : i ≠ reorder p 1) :
      p i ≤ p (reorder p 0) ∧ p i ≤ p (reorder p 1) := by
    obtain ⟨k,rfl⟩ := (reorder p).surjective i
    have hu : 1 ≤ k := by
      have hh := (reorder p).injective.ne_iff.mp hi
      omega
    exact ⟨descending p (Fin.zero_le k),descending p hu⟩
  let a := reorder p 0
  let b := reorder p 1
  let c := reorder q 0
  let d := reorder q 1
  have hs : a ≠ b ∧ c ≠ d ∧ a ≠ c ∧ a ≠ d ∧ b ≠ c ∧ b ≠ d :=
    ⟨(reorder p).injective.ne (by decide),(reorder q).injective.ne (by decide),
      disjoint h hp hq hl (by decide) (by decide),disjoint h hp hq hl (by decide) (by decide),
      disjoint h hp hq hl (by decide) (by decide),disjoint h hp hq hl (by decide) (by decide)⟩
  let hit (σ : Perm J) (i j : J) := (σ 0=i ∧ σ 1=j) ∨ (σ 0=j ∧ σ 1=i)
  have he : ∀ a b c d : J, a ≠ b ∧ c ≠ d ∧ a ≠ c ∧ a ≠ d ∧ b ≠ c ∧ b ≠ d →
      ∃ k, (hit (label k) a b ∧ hit (direct (label k)) c d) ∨
        (hit (label k) c d ∧ hit (direct (label k)) a b) := by
    unfold hit direct label opposite
    decide
  obtain ⟨k,hk⟩ := he _ _ _ _ hs
  refine ⟨k,?_⟩
  rcases hk with ⟨x,y⟩|⟨x,y⟩
  · exact .inl ⟨selected hs.1 (aux p) x,selected hs.2.1 (aux q) y⟩
  exact .inr ⟨selected hs.2.1 (aux q) x,selected hs.1 (aux p) y⟩

lemma leading_pair {p q : J → ℝ} {v : Gen}
    (h : Regular v) (hp : weights p) (hq : weights q) (hl : largeAngle v p q)
    (h' : Group p 1) : prominent p ∧ Legal (fromWeight p) := by
  have he := sorted_shape h hp hq hl
  have aux (i : J) (hi : i.val < 2) : (reorder p i).val < 2 := by
    by_contra! h₂
    have hf := leading (hp.perm _) he.2 he.1
    have h₀ : 3/10 ≤ p (reorder p i) := by
      fin_cases i <;> first | exact hf.1 | exact hf.2 | simp at hi
    have hu : ∀ k : J, 2 ≤ k.val → p (reorder p k) ≤ 1/10 := by
      have hh := he.2.2.1
      simp only [fromWeight,perm,Function.comp_apply] at hh
      rw [u] at hh
      intro k hk
      rcases (show k = 2 ∨ k = 3 from (by decide : ∀ j : J, 2 ≤ j.val → j = 2 ∨ j = 3) _ hk) with rfl|rfl <;> linarith [hp.1 (reorder p 2),hp.1 (reorder p 3)]
    have hk : ∃ k : J, 2 ≤ k.val ∧ (reorder p k).val < 2 := by
      by_contra! hk
      have h₂' := hk 2 (by decide)
      have h₃' := hk 3 (by decide)
      have hi' := (reorder p).injective.ne (show i ≠ 2 by intro eq;subst i;norm_num at hi)
      have hi'' := (reorder p).injective.ne (show i ≠ 3 by intro eq;subst i;norm_num at hi)
      have hj' := (reorder p).injective.ne (show (2:J) ≠ 3 by decide)
      omega
    obtain ⟨k,hk,hk'⟩ := hk
    have hq' : p (reorder p i) ≤ p (reorder p k) := h' _ _ hk' h₂
    linarith [hu k hk]
  have h₀ := aux 0 (by decide)
  have h₁ := aux 1 (by decide)
  have hn := (reorder p).injective.ne (show (0:J) ≠ 1 by decide)
  have ht : (reorder p 0 = 0 ∧ reorder p 1 = 1) ∨ (reorder p 0 = 1 ∧ reorder p 1 = 0) := by omega
  have hm := he.2.2.1
  simp [fromWeight,U] at hm
  have hh : prominent p := by
    apply same (hp.perm _) hp he.1 hp.2
    · rcases ht with ⟨ha,hb⟩|⟨ha,hb⟩ <;> simp [perm,ha,hb,add_comm]
    · rcases ht with ⟨ha,hb⟩|⟨ha,hb⟩ <;> simp [perm,ha,hb,add_comm]
    linarith
  exact ⟨hh,shape_ok h hp hq hl hh⟩

end Small
