import Block

noncomputable section
namespace Small

def coords (v : Vec ℝ) (t : ℝ) := v.map fun x => t*x

set_option maxHeartbeats 1200000 in
lemma block_sum {q : Quad} {v : Vec ℝ} {p : Vec I} {l : ℤ} {t : ℝ}
    (h : Hits p v) (hd : diag q) (hl : (l:ℝ) ≤ t) (hu : t ≤ rt) (ht : 0 ≤ t)
    (he : enough q p l = true) : ideal q (coords v t) ≤ (q.bound:ℝ)*U^4 := by
  obtain ⟨h0,h1,h2,h3⟩ := h
  let y := q.mul (p.map I.mid)
  have l0 := linear (y.x) q.lin.x hl hu ht h0.mid
  have d0 := diagonal q.a.x ht hu h0.mid
  have o01 := offdiag q.a.y ht hu h0.mid h1.mid
  have o02 := offdiag q.a.z ht hu h0.mid h2.mid
  have o03 := offdiag q.a.t ht hu h0.mid h3.mid
  have l1 := linear (y.y) q.lin.y hl hu ht h1.mid
  have d1 := diagonal q.b.y ht hu h1.mid
  have o12 := offdiag q.b.z ht hu h1.mid h2.mid
  have o13 := offdiag q.b.t ht hu h1.mid h3.mid
  have l2 := linear (y.z) q.lin.z hl hu ht h2.mid
  have d2 := diagonal q.c.z ht hu h2.mid
  have o23 := offdiag q.c.t ht hu h2.mid h3.mid
  have l3 := linear (y.t) q.lin.t hl hu ht h3.mid
  have d3 := diagonal q.d.t ht hu h3.mid

  have hh := center_spec he hl hu
  obtain ⟨a,b,c,d,e,g⟩ := hd
  simp only [coords,ideal,y,Vec.map,Vec.dot,Quad.mul,error,← a,← b,← c,← d,← e,← g] at hh l0 l1 l2 l3 ⊢
  push_cast at d0 d1 d2 d3 hh l0 l1 l2 l3 ⊢
  linarith only [hh,l0,d0,o01,o02,o03,l1,d1,o12,o13,l2,d2,o23,l3,d3]

end Small
