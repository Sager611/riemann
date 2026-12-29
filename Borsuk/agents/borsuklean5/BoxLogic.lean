import SmallI

noncomputable section
namespace Small

structure Params where
  s : ℝ
  d : ℝ
  f : ℝ

def Covers (a : Box) (p : Params) := Inside a p.s p.d p.f

lemma cut_interval {a : I} {x : ℝ} (h : Mem a x) (m : ℤ) :
    Mem {a with h := m} x ∨ Mem {a with l := m} x := by
  rcases le_total x (m:ℝ) with hh|hh
  · exact .inl ⟨h.1,hh⟩
  exact .inr ⟨hh,h.2⟩

lemma divide {a : Box} {p : Params} (h : Covers a p) (k : ℕ) (m : ℤ) :
    Covers (a.left k m) p ∨ Covers (a.right k m) p := by
  obtain ⟨hs,hd,hf⟩ := h
  match k with
  | 0 => exact (cut_interval hs m).imp (fun e => ⟨e,hd,hf⟩) (fun e => ⟨e,hd,hf⟩)
  | 1 => exact (cut_interval hd m).imp (fun e => ⟨hs,e,hf⟩) (fun e => ⟨hs,e,hf⟩)
  | n+2 => exact (cut_interval hf m).imp (fun e => ⟨hs,hd,e⟩) (fun e => ⟨hs,hd,e⟩)

def Match (v : Vec Box) (p : Vec Params) :=
  Covers v.x p.x ∧ Covers v.y p.y ∧ Covers v.z p.z ∧ Covers v.t p.t

lemma split_covers {v : Vec Box} {p : Vec Params} (h : Match v p) (i k : ℕ) (m : ℤ) :
    Match (put v i ((v.get i).left k m)) p ∨ Match (put v i ((v.get i).right k m)) p := by
  obtain ⟨a,b,c,d⟩ := h
  match i with
  | 0 => exact (divide a k m).imp (fun e => ⟨e,b,c,d⟩) (fun e => ⟨e,b,c,d⟩)
  | 1 => exact (divide b k m).imp (fun e => ⟨a,e,c,d⟩) (fun e => ⟨a,e,c,d⟩)
  | 2 => exact (divide c k m).imp (fun e => ⟨a,b,e,d⟩) (fun e => ⟨a,b,e,d⟩)
  | n+3 => exact (divide d k m).imp (fun e => ⟨a,b,c,e⟩) (fun e => ⟨a,b,c,e⟩)

def Has (s : Stack) (p : Vec Params) := ∃ v ∈ s, Match v p

def GoodBox (a : Box) := 0 ≤ a.s.l ∧ 10*a.s.h ≤ U

def Ready (a : Vec Box) := GoodBox a.x ∧ GoodBox a.y ∧ GoodBox a.z ∧ GoodBox a.t

def OK (l : Stack) := ∀ v ∈ l, Ready v

structure Pass (p : Vec Params) : Prop where
  order : |p.y.d| ≤ p.x.d
  live : ∀ a, Ready a → Match a p → dead a = false
  active : ∀ a, Ready a → Match a p → impossible a = false
  valid : ∀ a, Ready a → Match a p → ∀ x, (∃ z, x = parse z) → safe x a = false

namespace Pass

variable {p : Vec Params} (h : Pass p)
include h

omit h in
lemma parsed {s : String} {x : Cert} (h : read s = Job.matrix x) : ∃ a, x = parse a := by
  simp only [read] at h
  split_ifs at h
  exact ⟨_,(Job.matrix.inj h).symm⟩

lemma one {w : Vec Box} {ws u : Stack} {j : Job} (hj : ∃ s, j = read s) (hw : Ready w) (hm : Has (w::ws) p)
    (he : apply w ws j = some u) : Has u p := by
  have ht (h' : Has ws p) : Has u p := by
    obtain ⟨a,ha,hm⟩ := h'
    cases j <;> simp only [apply] at he
    · split at he
      case isFalse => contradiction
      obtain rfl := Option.some.inj he
      exact ⟨_,List.mem_cons_of_mem _ (List.mem_cons_of_mem _ ha),hm⟩
    all_goals split at he <;> first | contradiction |
      (obtain rfl := Option.some.inj he; exact ⟨_,ha,hm⟩)
  obtain ⟨a,ha,hm⟩ := hm
  rcases List.mem_cons.mp ha with rfl|ha
  · cases j with
    | split i k m =>
      simp only [apply] at he
      split at he
      case isFalse => contradiction
      obtain rfl := Option.some.inj he
      rcases split_covers hm i k m with hl|hr
      · exact ⟨_,List.mem_cons_self ..,hl⟩
      exact ⟨_,List.mem_cons_of_mem _ (List.mem_cons_self ..),hr⟩
    | empty => simp [apply,h.live _ hw hm] at he
    | order =>
      have hil : ¬ a.x.d.h < a.y.d.bot := by
        rw [not_lt]
        exact_mod_cast (hm.2.1.2.1.bot.trans (h.order.trans hm.1.2.1.2))
      simp [apply,hil] at he
    | dist => simp [apply,h.active _ hw hm] at he
    | matrix z =>
      obtain ⟨s,hs⟩ := hj
      simp [apply,h.valid _ hw hm z (parsed hs.symm)] at he
  exact ht ⟨_,ha,hm⟩

omit h in
lemma good_cut {a : Box} (h : GoodBox a) (k : ℕ) {m : ℤ}
    (hm : k = 0 → 0 ≤ m ∧ 10*m ≤ U) : GoodBox (a.left k m) ∧ GoodBox (a.right k m) := by
  match k with
  | 0 => exact ⟨⟨h.1,(hm rfl).2⟩,⟨(hm rfl).1,h.2⟩⟩
  | 1 => exact ⟨h,h⟩
  | _+2 => exact ⟨h,h⟩

omit h in
lemma go {v : Vec Box} {tail u : Stack} {j : Job} (ho : OK (v::tail))
    (he : apply v tail j = some u) : OK u := by
  have ht : OK tail := fun a ha => ho _ (List.mem_cons_of_mem _ ha)
  have hv := ho _ (List.mem_cons_self ..)
  cases j with
  | split i k m =>
    simp only [apply] at he
    split at he
    next h =>
      obtain rfl := Option.some.inj he
      intro a ha
      obtain ⟨w,x,y,z⟩ := hv
      rcases List.mem_cons.mp ha with rfl|ha
      · match i with
        | 0 => exact ⟨(good_cut w k h).1,x,y,z⟩
        | 1 => exact ⟨w,(good_cut x k h).1,y,z⟩
        | 2 => exact ⟨w,x,(good_cut y k h).1,z⟩
        | n+3 => exact ⟨w,x,y,(good_cut z k h).1⟩
      rcases List.mem_cons.mp ha with rfl|ha
      · match i with
        | 0 => exact ⟨(good_cut w k h).2,x,y,z⟩
        | 1 => exact ⟨w,(good_cut x k h).2,y,z⟩
        | 2 => exact ⟨w,x,(good_cut y k h).2,z⟩
        | n+3 => exact ⟨w,x,y,(good_cut z k h).2⟩
      exact ht _ ha
    contradiction
  | _ => simp only [apply] at he; split at he <;> first | contradiction |
      (obtain rfl := Option.some.inj he; exact ht)

lemma step {w u : Stack} {s : List String} (ho : OK w) (hm : Has w p) (he : check w s = some u) :
    Has u p := by
  induction s generalizing w with
  | nil => simp [check] at he;exact he ▸ hm
  | cons a l ih =>
    cases w
    · contradiction
    rw [check] at he
    split at he
    · contradiction
    next t ht => exact ih (go ho ht) (h.one ⟨_,rfl⟩ (ho _ (List.mem_cons_self ..)) hm ht) he

lemma piece {w u : Stack} {s : String} (ho : OK w) (hm : Has w p) (he : part s w u = true) :
    Has u p := h.step ho hm (of_decide_eq_true he : check w (s.splitOn "\n") = some u)

omit h in
lemma stays {w u : Stack} {s : List String} (ho : OK w) (he : check w s = some u) : OK u := by
  induction s generalizing w with
  | nil => simp [check] at he;exact he ▸ ho
  | cons a l ih =>
    cases w
    · contradiction
    rw [check] at he
    split at he
    · contradiction
    next t ht => exact ih (go ho ht) he

lemma keep {w u : Stack} {s : String} (hm : OK w ∧ Has w p) (he : part s w u = true) :
    OK u ∧ Has u p := ⟨stays hm.1 (of_decide_eq_true he : check w (s.splitOn "\n") = some u),
      h.piece hm.1 hm.2 he⟩

end Pass
end Small
