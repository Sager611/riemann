import T4PRed

/-! # T4PChk: exact checker for t4dep's contact-frame power-diagram certificates (agent t4dep)

Theorem B(0.365) (Borsuk/agents/t4dep/BAND.md, ENGINE.md). Cone-simplex Π = conv{0, v₁, …, v₆}, v_{i+1} = λ_i·1_{U_i},
U_i = {ch 0, …, ch i} (a chain of edges); five contact-frame sites (c_k, β_k, b_k); piece k = Ω ∩ {z ≤ 1/2} ∩ {ℓ_k ≥ ℓ_j}.
For every leaf box of the direction trees on the faces u_f = 1 of [-1,1]⁴ (directions δ = T u) the checker verifies over ℚ,
at the 8 corners δ_i and the 7 vertices v: the affine multipliers μ(±δ_i) ≥ 0, θ ≥ 0, Θ > 0 and
GbP_v(δ_i; a) + GbP_v(-δ_i; b) - ⟨δ₀, δ_i⟩_v / n_v < 0 (δ₀ = T(centre), n_v ≥ ‖δ₀‖_v; GbP = lean6's Lemma D4 bound Gb with
the halfspace multipliers folded into the direction). Vertex data: E_v = Gram(1 - defects) > 0 (Sylvester), E_v g_v = ε_v and
g_v·ε_v ≤ 4 r_v (so r ≤ Σ β_v r_v), r_v < 73/200 at the outer vertices. -/

namespace T4P
open T4Red T4Red.L6 T4Chk

/-! ## 1. Data and the checker (computable, over ℚ) -/

/-- A halfspace Σ_j c_j aco_j(x) + m ⟨x - o, n⟩ + κ ≥ 0. -/
structure HS where
  c0 : ℚ
  c1 : ℚ
  c2 : ℚ
  m : ℚ
  κ : ℚ

/-- A site: ℓ(x) = Σ_j c_j aco_j(x) + β ⟨x - o, n⟩ + b. -/
structure Site where
  c0 : ℚ
  c1 : ℚ
  c2 : ℚ
  β : ℚ
  b : ℚ

def frameHS : HS := ⟨0, 0, 0, -1, 1/2⟩

def bisHS (s t : Site) : HS := ⟨s.c0 - t.c0, s.c1 - t.c1, s.c2 - t.c2, s.β - t.β, s.b - t.b⟩

/-- Halfspaces of piece k: 0 is the frame z ≤ 1/2, j.succ the bisector ℓ_k ≥ ℓ_{k.succAbove j}. -/
def hsOf (S : Fin 5 → Site) (k : Fin 5) : Fin 5 → HS :=
  Fin.cons (α := fun _ => HS) frameHS fun j => bisHS (S k) (S (k.succAbove j))

/-- Multiplier rule: θ constant; μ_h(δ) = μ0_h + Σ_t M_ht (δ_t - dref_t). -/
structure Cand where
  th : Fin 5 → ℚ
  mu0 : Fin 5 → ℚ
  M : Fin 5 → Fin 4 → ℚ
  dref : Fin 4 → ℚ

inductive PTree where
  | leaf (a b : Cand)
  | node (ax : Fin 3) (l r : PTree)

def muQ (a : Cand) (δ : Dir) (h : Fin 5) : ℚ :=
  a.mu0 h + (a.M h 0 * (δ.d0 - a.dref 0) + a.M h 1 * (δ.d1 - a.dref 1) + a.M h 2 * (δ.d2 - a.dref 2)
    + a.M h 3 * (δ.dz - a.dref 3))

def s5 (f : Fin 5 → ℚ) : ℚ := f 0 + f 1 + f 2 + f 3 + f 4

/-- Rule data at δ: w = D - 2θ_{2..4} with D = d + Σ μ_h c_h, ζ = d_z + Σ μ_h m_h, K = Σ μ_h κ_h. -/
structure Pre where
  w0 : ℚ
  w1 : ℚ
  w2 : ℚ
  ze : ℚ
  K : ℚ
  t0 : ℚ
  tp : ℚ
  Th : ℚ

def preQ (H : Fin 5 → HS) (a : Cand) (μ : Fin 5 → ℚ) (δ : Dir) : Pre :=
  ⟨δ.d0 + s5 (fun h => μ h * (H h).c0) - 2 * a.th 2, δ.d1 + s5 (fun h => μ h * (H h).c1) - 2 * a.th 3,
    δ.d2 + s5 (fun h => μ h * (H h).c2) - 2 * a.th 4, δ.dz + s5 (fun h => μ h * (H h).m),
    s5 (fun h => μ h * (H h).κ), a.th 0, a.th 1 + a.th 2 + a.th 3 + a.th 4, s5 a.th⟩

/-- The Lemma D4 bound at vertex matrix M and radius bound r (lean6's Gb with ν = 0, μt = μb = 0, plus K). -/
def gbQ (P : Pre) (M : M3) (r : ℚ) : ℚ :=
  (P.w0 * (M.a00 * P.w0 + M.a01 * P.w1 + M.a02 * P.w2) + P.w1 * (M.a01 * P.w0 + M.a11 * P.w1 + M.a12 * P.w2)
      + P.w2 * (M.a02 * P.w0 + M.a12 * P.w1 + M.a22 * P.w2)
      + 2 * P.tp * (P.w0 * M.a00 + P.w1 * M.a11 + P.w2 * M.a22) + 4 * P.tp ^ 2 * r + P.ze ^ 2) / (4 * P.Th)
    + P.t0 * r + P.tp * (1 - r) + P.K

def candOK (a : Cand) : Bool :=
  decide (0 ≤ a.th 0) && decide (0 ≤ a.th 1) && decide (0 ≤ a.th 2) && decide (0 ≤ a.th 3) && decide (0 ≤ a.th 4) &&
  decide (0 < s5 a.th)

def nonneg5 (μ : Fin 5 → ℚ) : Bool :=
  decide (0 ≤ μ 0) && decide (0 ≤ μ 1) && decide (0 ≤ μ 2) && decide (0 ≤ μ 3) && decide (0 ≤ μ 4)

/-- Vertex defects: v = 0 the origin; v = i.succ: λ_i on the edges e with rank e ≤ i. -/
def vdefQ (rk : Fin 6 → Fin 6) (lam : Fin 6 → ℚ) (v : Fin 7) (e : Fin 6) : ℚ :=
  if h : v = 0 then 0 else if rk e ≤ v.pred h then lam (v.pred h) else 0

/-- q_ab = 1 - s_{ab} (squared edge lengths) from a defect vector. -/
def qOfQ (s : Fin 6 → ℚ) (a b : Fin 4) : ℚ := 1 - s (pairIdx6 a b)

def vmatQ (rk : Fin 6 → Fin 6) (lam : Fin 6 → ℚ) (v : Fin 7) : M3 := M3.ofFn (gram3Q (qOfQ (vdefQ rk lam v)))

def det3 (M : M3) : ℚ :=
  M.a00 * (M.a11 * M.a22 - M.a12 * M.a12) - M.a01 * (M.a01 * M.a22 - M.a12 * M.a02)
    + M.a02 * (M.a01 * M.a12 - M.a11 * M.a02)

/-- Sylvester: leading minors > 0. -/
def sylOK (M : M3) : Bool :=
  decide (0 < M.a00) && decide (0 < M.a00 * M.a11 - M.a01 * M.a01) && decide (0 < det3 M)

/-- g = E⁻¹ ε (Cramer), ε = diag E. -/
def gvQ (M : M3) : Fin 3 → ℚ :=
  let e0 := M.a00
  let e1 := M.a11
  let e2 := M.a22
  let dt := det3 M
  ![(e0 * (M.a11 * M.a22 - M.a12 * M.a12) - M.a01 * (e1 * M.a22 - M.a12 * e2) + M.a02 * (e1 * M.a12 - M.a11 * e2)) / dt,
    (M.a00 * (e1 * M.a22 - M.a12 * e2) - e0 * (M.a01 * M.a22 - M.a12 * M.a02) + M.a02 * (M.a01 * e2 - e1 * M.a02)) / dt,
    (M.a00 * (M.a11 * e2 - e1 * M.a12) - M.a01 * (M.a01 * e2 - e1 * M.a02) + e0 * (M.a01 * M.a12 - M.a11 * M.a02)) / dt]

/-- E g = ε exactly and g·ε ≤ 4 r. -/
def radOK (M : M3) (r : ℚ) : Bool :=
  let g := gvQ M
  (M.a00 * g 0 + M.a01 * g 1 + M.a02 * g 2 == M.a00) && (M.a01 * g 0 + M.a11 * g 1 + M.a12 * g 2 == M.a11) &&
    (M.a02 * g 0 + M.a12 * g 1 + M.a22 * g 2 == M.a22) && decide (g 0 * M.a00 + g 1 * M.a11 + g 2 * M.a22 ≤ 4 * r)

def nQ (M : M3) (δ0 : Dir) : ℚ := sqrtUp (qfQ M δ0 δ0 + δ0.dz * δ0.dz)

/-- The leaf test (face u_k = 1, box c ± σ in the free coordinates). -/
def leafOK (VD : Fin 7 → M3) (rv : Fin 7 → ℚ) (T : TMat) (H : Fin 5 → HS) (k : Fin 4) (c σ : V3) (a b : Cand) : Bool :=
  candOK a && candOK b &&
  let δ0 := TQ T (insQ k 1 c)
  let ns : Fin 7 → ℚ := ![nQ (VD 0) δ0, nQ (VD 1) δ0, nQ (VD 2) δ0, nQ (VD 3) δ0, nQ (VD 4) δ0, nQ (VD 5) δ0, nQ (VD 6) δ0]
  (List.finRange 8).all fun i =>
    let δ := TQ T (insQ k 1 (corner c σ i))
    let μa : Fin 5 → ℚ := ![muQ a δ 0, muQ a δ 1, muQ a δ 2, muQ a δ 3, muQ a δ 4]
    let μb : Fin 5 → ℚ := ![muQ b δ.neg 0, muQ b δ.neg 1, muQ b δ.neg 2, muQ b δ.neg 3, muQ b δ.neg 4]
    nonneg5 μa && nonneg5 μb &&
    let Pa := preQ H a μa δ
    let Pb := preQ H b μb δ.neg
    (List.finRange 7).all fun v =>
      decide (gbQ Pa (VD v) (rv v) + gbQ Pb (VD v) (rv v) - (qfQ (VD v) δ0 δ + δ0.dz * δ.dz) / ns v < 0)

def treeOK (VD : Fin 7 → M3) (rv : Fin 7 → ℚ) (T : TMat) (H : Fin 5 → HS) (k : Fin 4) : V3 → V3 → PTree → Bool
  | c, σ, .leaf a b => leafOK VD rv T H k c σ a b
  | c, σ, .node ax l r => treeOK VD rv T H k (cL ax c σ) (sH ax σ) l && treeOK VD rv T H k (cR ax c σ) (sH ax σ) r

structure Cone where
  lam : Fin 6 → ℚ
  rv : Fin 7 → ℚ
  T : TMat
  S : Fin 5 → Site
  trees : Fin 5 → Fin 4 → PTree

/-- The cone test for the chain ch (rank rk = ch⁻¹; both are part of the statement, not of the data). -/
def coneOK (ch rk : Fin 6 → Fin 6) (C : Cone) : Bool :=
  (List.finRange 6).all (fun j => rk (ch j) == j) && (List.finRange 6).all (fun e => ch (rk e) == e) &&
  (List.finRange 6).all (fun i => decide (0 < C.lam i)) &&
  (List.finRange 6).all (fun i => decide (C.rv i.succ < 73/200)) &&
  decide (C.T.t00 ≠ 0) && decide (C.T.t11 ≠ 0) && decide (C.T.t22 ≠ 0) &&
  let VD : Fin 7 → M3 := ![vmatQ rk C.lam 0, vmatQ rk C.lam 1, vmatQ rk C.lam 2, vmatQ rk C.lam 3, vmatQ rk C.lam 4,
    vmatQ rk C.lam 5, vmatQ rk C.lam 6]
  (List.finRange 7).all (fun v => sylOK (VD v) && radOK (VD v) (C.rv v)) &&
  (List.finRange 5).all fun k =>
    let H : Fin 5 → HS := ![hsOf C.S k 0, hsOf C.S k 1, hsOf C.S k 2, hsOf C.S k 3, hsOf C.S k 4]
    (List.finRange 4).all fun f => treeOK VD C.rv C.T H f ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ (C.trees k f)

/-! ## 2. Parser (lean_cert.py format T4P1) -/

def toQn (b : ℕ) (t : String) : ℚ := ((t.toInt?.getD 0 : ℤ) : ℚ) / 2 ^ b

def parseCand (ts : List String) : Option (Cand × List String) :=
  let xs := (ts.take 34).toArray.map (toQn 40)
  if xs.size < 34 then none else
  some (⟨![xs[0]!, xs[1]!, xs[2]!, xs[3]!, xs[4]!], ![xs[5]!, xs[6]!, xs[7]!, xs[8]!, xs[9]!],
    ![![xs[10]!, xs[11]!, xs[12]!, xs[13]!], ![xs[14]!, xs[15]!, xs[16]!, xs[17]!],
      ![xs[18]!, xs[19]!, xs[20]!, xs[21]!], ![xs[22]!, xs[23]!, xs[24]!, xs[25]!],
      ![xs[26]!, xs[27]!, xs[28]!, xs[29]!]], ![xs[30]!, xs[31]!, xs[32]!, xs[33]!]⟩, ts.drop 34)

def parseTree : ℕ → List String → Option (PTree × List String)
  | 0, _ => none
  | fuel + 1, "N" :: ax :: rest => do
      let a ← ax.toNat?
      let (l, r1) ← parseTree fuel rest
      let (r, r2) ← parseTree fuel r1
      if h : a < 3 then pure (.node ⟨a, h⟩ l r, r2) else none
  | _ + 1, "L" :: rest => do
      let (ca, r1) ← parseCand rest
      let (cb, r2) ← parseCand r1
      pure (.leaf ca cb, r2)
  | _ + 1, _ => none

def parseTrees : ℕ → List String → Option (List PTree)
  | 0, _ => some []
  | n + 1, ts => do
      let (t, rest) ← parseTree ts.length ts
      let more ← parseTrees n rest
      pure (t :: more)

def candZero : Cand := ⟨0, 0, 0, 0⟩

def parseCone (data : String) : Option Cone := do
  let ts := ((data.replace "\n" " ").splitOn " ").filter (· ≠ "")
  match ts with
  | "T4P1" :: rest =>
    let h := (rest.take 44).toArray.map (toQn 60)
    if h.size < 44 then none else
    let trees ← parseTrees 20 (rest.drop 44)
    let site (i : ℕ) : Site := ⟨h[19 + 5 * i]!, h[20 + 5 * i]!, h[21 + 5 * i]!, h[22 + 5 * i]!, h[23 + 5 * i]!⟩
    pure ⟨![h[0]!, h[1]!, h[2]!, h[3]!, h[4]!, h[5]!], ![h[6]!, h[7]!, h[8]!, h[9]!, h[10]!, h[11]!, h[12]!],
      ⟨h[13]!, h[14]!, h[15]!, h[16]!, h[17]!, h[18]!⟩, ![site 0, site 1, site 2, site 3, site 4],
      fun k f => trees.getD (4 * k.val + f.val) (.leaf candZero candZero)⟩
  | _ => none

def coneZero : Cone := ⟨0, 0, ⟨0, 0, 0, 0, 0, 0⟩, fun _ => ⟨0, 0, 0, 0, 0⟩, fun _ _ => .leaf candZero candZero⟩

end T4P

namespace T4P
open T4Red T4Red.L6 T4Chk

/-! ## 3. Real interpretation and casts -/

noncomputable def HS.R (H : HS) : HSR := ⟨![(H.c0 : ℝ), H.c1, H.c2], H.m, H.κ⟩
noncomputable def thR (a : Cand) : Fin 5 → ℝ := fun k => (a.th k : ℝ)
noncomputable def muR (a : Cand) (δ : Fin 4 → ℝ) (h : Fin 5) : ℝ :=
  (a.mu0 h : ℝ) + ((a.M h 0 : ℝ) * (δ 0 - a.dref 0) + (a.M h 1 : ℝ) * (δ 1 - a.dref 1)
    + (a.M h 2 : ℝ) * (δ 2 - a.dref 2) + (a.M h 3 : ℝ) * (δ 3 - a.dref 3))

theorem muQ_cast (a : Cand) (δ : Dir) (h : Fin 5) : ((muQ a δ h : ℚ) : ℝ) = muR a δ.vec h := by
  simp only [muQ, muR, Dir.vec]
  push_cast
  simp

theorem gbQ_cast (H : Fin 5 → HS) (a : Cand) (μ : Fin 5 → ℚ) (δ : Dir) (M : M3) (r : ℚ) :
    ((gbQ (preQ H a μ δ) M r : ℚ) : ℝ)
      = GbP M.R r (fun h => (H h).R) (thR a) (fun h => (μ h : ℝ)) (dpart δ.vec) (zpart δ.vec) := by
  simp only [gbQ, preQ, s5, GbP, Gb, wv, th', qf3, Fin.sum_univ_three, Fin.sum_univ_five, M3.R, M3.get, HS.R, thR,
    Dir.vec, dpart, zpart, Fin.castSucc_zero, Fin.castSucc_one, castSucc2, last3]
  push_cast
  simp
  ring

theorem M3R_symm (M : M3) (j k : Fin 3) : M.R j k = M.R k j := by
  fin_cases j <;> fin_cases k <;> rfl

theorem det3_cast (M : M3) : ((det3 M : ℚ) : ℝ) = M.R 0 0 * (M.R 1 1 * M.R 2 2 - M.R 1 2 * M.R 1 2)
    - M.R 0 1 * (M.R 0 1 * M.R 2 2 - M.R 1 2 * M.R 0 2) + M.R 0 2 * (M.R 0 1 * M.R 1 2 - M.R 1 1 * M.R 0 2) := by
  simp only [det3, M3.R, M3.get]
  push_cast
  ring

theorem syl_sound (M : M3) (h : sylOK M = true) (x : Fin 3 → ℝ) :
    0 ≤ qf3 M.R x x ∧ (qf3 M.R x x = 0 → x = 0) := by
  simp only [sylOK, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨h0, h1⟩, h2⟩ := h
  have g0 : (0:ℝ) < M.R 0 0 := by simp only [M3.R, M3.get]; exact_mod_cast h0
  have g1 : (0:ℝ) < M.R 0 0 * M.R 1 1 - M.R 0 1 * M.R 0 1 := by
    simp only [M3.R, M3.get]; exact_mod_cast h1
  have g2 := det3_cast M
  have g2' : (0:ℝ) < ((det3 M : ℚ) : ℝ) := by exact_mod_cast h2
  rw [g2] at g2'
  exact syl_pd M.R (M3R_symm M) g0 g1 g2' x

theorem rad_sound (M : M3) (r : ℚ) (hs : sylOK M = true) (h : radOK M r = true) (g : Fin 3 → ℝ) :
    2 * ∑ j, g j * M.R j j - qf3 M.R g g ≤ 4 * (r : ℝ) := by
  simp only [radOK, Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at h
  obtain ⟨⟨⟨e0, e1⟩, e2⟩, hr⟩ := h
  set g0 := gvQ M
  refine phi_bound M.R (M3R_symm M) (fun x => (syl_sound M hs x).1) (fun j => (g0 j : ℝ)) r (fun j => ?_) ?_ g
  · fin_cases j
    · simp only [Fin.sum_univ_three, M3.R, M3.get]; exact_mod_cast e0
    · simp only [Fin.sum_univ_three, M3.R, M3.get]; exact_mod_cast e1
    · simp only [Fin.sum_univ_three, M3.R, M3.get]; exact_mod_cast e2
  · simp only [Fin.sum_univ_three, M3.R, M3.get]; exact_mod_cast hr

/-! ## 4. Vertex matrices: casts -/

theorem qOfQ_symm (s : Fin 6 → ℚ) (a b : Fin 4) : qOfQ s a b = qOfQ s b a := by
  simp only [qOfQ, pairIdx6_symm a b]

theorem gram3Q_symm (q : Fin 4 → Fin 4 → ℚ) (hq : ∀ a b, q a b = q b a) (j k : Fin 3) :
    gram3Q q j k = gram3Q q k j := by
  unfold gram3Q
  by_cases h : j = k
  · subst h; rfl
  · simp only [h, Ne.symm h, if_false]
    rw [hq j.succ k.succ]; ring

noncomputable def lamR (C : Cone) : Fin 6 → ℝ := fun i => (C.lam i : ℝ)
noncomputable def rvR (C : Cone) : Fin 7 → ℝ := fun v => (C.rv v : ℝ)

theorem vdef_cast (rk : Fin 6 → Fin 6) (lam : Fin 6 → ℚ) (v : Fin 7) (e : Fin 6) :
    ((vdefQ rk lam v e : ℚ) : ℝ) = vdefR rk (fun i => (lam i : ℝ)) v e := by
  unfold vdefQ vdefR
  split_ifs <;> simp

theorem vmat_R (rk : Fin 6 → Fin 6) (lam : Fin 6 → ℚ) (v : Fin 7) :
    (vmatQ rk lam v).R = gramR (vdefR rk (fun i => (lam i : ℝ)) v) := by
  funext j l
  have hs := gram3Q_symm (qOfQ (vdefQ rk lam v)) (qOfQ_symm _)
  have e : (vmatQ rk lam v).R j l = ((gram3Q (qOfQ (vdefQ rk lam v)) j l : ℚ) : ℝ) := by
    have h10 := hs 1 0
    have h20 := hs 2 0
    have h21 := hs 2 1
    fin_cases j <;> fin_cases l <;> simp [M3.R, M3.get, M3.ofFn, vmatQ, h10, h20, h21]
  rw [e]
  unfold gramR gram3 gram3Q qOfQ
  split_ifs <;> push_cast <;> simp [vdef_cast]

/-! ## 5. Jensen for GbP in the direction (affine multipliers) -/

theorem GbP_jensen (M : Fin 3 → Fin 3 → ℝ) (hM : ∀ j k, M j k = M k j) (hpsd : ∀ x, 0 ≤ qf3 M x x) (r : ℝ)
    (H : Fin 5 → HSR) (θ : Fin 5 → ℝ) (hθ : ∀ k, 0 ≤ θ k) (lam : Fin 8 → ℝ) (hl0 : ∀ i, 0 ≤ lam i)
    (hl1 : ∑ i, lam i = 1) (μs : Fin 8 → Fin 5 → ℝ) (ds : Fin 8 → Fin 3 → ℝ) (dzs : Fin 8 → ℝ) :
    GbP M r H θ (fun h => ∑ i, lam i * μs i h) (fun j => ∑ i, lam i * ds i j) (∑ i, lam i * dzs i)
      ≤ ∑ i, lam i * GbP M r H θ (μs i) (ds i) (dzs i) := by
  unfold GbP
  have hJ := Gb_jensen M hM hpsd r 0 0 θ hθ lam hl0 hl1 (fun i j => ds i j + ∑ h, μs i h * (H h).c j)
    (fun i => dzs i + ∑ h, μs i h * (H h).m) (fun _ => 0) (fun _ => 0) (fun _ => 0)
  have z1 : (fun j : Fin 3 => ∑ i, lam i * (fun (_ : Fin 8) => (0 : Fin 3 → ℝ)) i j) = 0 := by funext j; simp
  have z2 : ∑ i, lam i * (fun (_ : Fin 8) => (0 : ℝ)) i = 0 := by simp
  rw [z1, z2] at hJ
  have eD : (fun j => (∑ i, lam i * ds i j) + ∑ h, (∑ i, lam i * μs i h) * (H h).c j)
      = fun j => ∑ i, lam i * (ds i j + ∑ h, μs i h * (H h).c j) := by
    funext j
    simp only [mul_add, Finset.sum_add_distrib, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm (f := fun h i => lam i * μs i h * (H h).c j)]
    congr 1
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun h _ => by ring
  have eZ : (∑ i, lam i * dzs i) + ∑ h, (∑ i, lam i * μs i h) * (H h).m
      = ∑ i, lam i * (dzs i + ∑ h, μs i h * (H h).m) := by
    simp only [mul_add, Finset.sum_add_distrib, Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm (f := fun h i => lam i * μs i h * (H h).m)]
    congr 1
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun h _ => by ring
  have eK : ∑ h, (∑ i, lam i * μs i h) * (H h).κ = ∑ i, lam i * ∑ h, μs i h * (H h).κ := by
    simp only [Finset.mul_sum, Finset.sum_mul]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun h _ => by ring
  rw [eD, eZ, eK]
  have e2 : ∑ i, lam i * (Gb M r 0 0 (fun j => ds i j + ∑ h, μs i h * (H h).c j)
        (dzs i + ∑ h, μs i h * (H h).m) θ 0 0 0 + ∑ h, μs i h * (H h).κ)
      = ∑ i, lam i * Gb M r 0 0 (fun j => ds i j + ∑ h, μs i h * (H h).c j) (dzs i + ∑ h, μs i h * (H h).m) θ 0 0 0
        + ∑ i, lam i * ∑ h, μs i h * (H h).κ := by
    rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
  rw [e2]
  linarith

theorem muR_avg (a : Cand) (lam : Fin 8 → ℝ) (hl1 : ∑ i, lam i = 1) (δs : Fin 8 → Fin 4 → ℝ) (h : Fin 5) :
    muR a (fun m => ∑ i, lam i * δs i m) h = ∑ i, lam i * muR a (δs i) h := by
  simp only [muR, Fin.sum_univ_eight] at hl1 ⊢
  linear_combination ((a.M h 0 : ℝ) * a.dref 0 + (a.M h 1 : ℝ) * a.dref 1 + (a.M h 2 : ℝ) * a.dref 2
    + (a.M h 3 : ℝ) * a.dref 3 - (a.mu0 h : ℝ)) * hl1

end T4P

namespace T4P
open T4Red T4Red.L6 T4Chk

/-! ## 6. Leaf, tree and cone soundness -/

theorem nonneg5_sound (μ : Fin 5 → ℚ) (h : nonneg5 μ = true) (k : Fin 5) : (0:ℝ) ≤ (μ k : ℝ) := by
  simp only [nonneg5, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩ := h
  have := (show ∀ k, (0:ℚ) ≤ μ k from fun k => by fin_cases k <;> assumption) k
  exact_mod_cast this

theorem cand_sound (a : Cand) (h : candOK a = true) : (∀ k, 0 ≤ thR a k) ∧ 0 < ∑ k, thR a k := by
  simp only [candOK, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨h0, h1⟩, h2⟩, h3⟩, h4⟩, h5⟩ := h
  refine ⟨fun k => ?_, ?_⟩
  · have := (show ∀ k, (0:ℚ) ≤ a.th k from fun k => by fin_cases k <;> assumption) k
    simp only [thR]; exact_mod_cast this
  · simp only [thR, Fin.sum_univ_five]; simp only [s5] at h5; exact_mod_cast h5

theorem muvec_cast (a : Cand) (δ : Dir) :
    (fun h => ((![muQ a δ 0, muQ a δ 1, muQ a δ 2, muQ a δ 3, muQ a δ 4] h : ℚ) : ℝ)) = muR a δ.vec := by
  funext h
  fin_cases h <;> simp [muQ_cast]

theorem ns_eq (VD : Fin 7 → M3) (δ0 : Dir) (v : Fin 7) :
    (![nQ (VD 0) δ0, nQ (VD 1) δ0, nQ (VD 2) δ0, nQ (VD 3) δ0, nQ (VD 4) δ0, nQ (VD 5) δ0, nQ (VD 6) δ0] : Fin 7 → ℚ) v
      = nQ (VD v) δ0 := by
  fin_cases v <;> rfl

theorem leaf_sound (VD : Fin 7 → M3) (rv : Fin 7 → ℚ) (hVp : ∀ v x, 0 ≤ qf3 (VD v).R x x) (T : TMat)
    (H : Fin 5 → HS) (k : Fin 4) (c σ : V3) (a b : Cand) (hσ0 : (0:ℝ) < σ.x0) (hσ1 : (0:ℝ) < σ.x1)
    (hσ2 : (0:ℝ) < σ.x2) (h : leafOK VD rv T H k c σ a b = true)
    (x : Fin 3 → ℝ) (hx0 : |x 0 - c.x0| ≤ σ.x0) (hx1 : |x 1 - c.x1| ≤ σ.x1) (hx2 : |x 2 - c.x2| ≤ σ.x2) :
    DirGoodP (fun v => (VD v).R) (fun v => (rv v : ℝ)) (fun h => (H h).R)
      (dpart ((TmatR T).mulVec (insR k ((1 : ℚ) : ℝ) x))) (zpart ((TmatR T).mulVec (insR k ((1 : ℚ) : ℝ) x))) := by
  simp only [leafOK, Bool.and_eq_true, List.all_eq_true, List.mem_finRange, true_implies,
    decide_eq_true_eq] at h
  obtain ⟨⟨ha, hb⟩, hcor⟩ := h
  obtain ⟨lam, hl0, hl1, hlx⟩ := box_weights c σ x hσ0 hσ1 hσ2 hx0 hx1 hx2
  obtain ⟨hthA, hΘA⟩ := cand_sound a ha
  obtain ⟨hthB, hΘB⟩ := cand_sound b hb
  set δs : Fin 8 → Dir := fun i => TQ T (insQ k 1 (corner c σ i)) with hδs
  have hδ : (TmatR T).mulVec (insR k ((1 : ℚ) : ℝ) x) = fun m => ∑ i, lam i * (δs i).vec m := by
    rw [insR_avg k ((1 : ℚ) : ℝ) lam hl1 (fun i => (corner c σ i).vec) x hlx, mulVec_avg]
    funext m
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [hδs, TQ_vec, insQ_vec]
  rw [hδ]
  set δb : Fin 4 → ℝ := fun m => ∑ i, lam i * (δs i).vec m with hδb
  set δn : Fin 4 → ℝ := fun m => ∑ i, lam i * (δs i).neg.vec m with hδn
  have hneg : (fun m => -δb m) = δn := by
    funext m
    show -(∑ i, lam i * (δs i).vec m) = ∑ i, lam i * (δs i).neg.vec m
    rw [← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun i _ => by rw [neg_vec]; ring
  have hd' : (fun j => -dpart δb j) = dpart δn := by rw [← hneg]; rfl
  have hz' : -zpart δb = zpart δn := by rw [← hneg]; rfl
  -- multipliers at the corners are ≥ 0, hence on the box
  have hμa : ∀ i h, 0 ≤ muR a (δs i).vec h := fun i h => by
    have := nonneg5_sound _ (hcor i).1.1 h
    rw [← muvec_cast]; exact this
  have hμb : ∀ i h, 0 ≤ muR b (δs i).neg.vec h := fun i h => by
    have := nonneg5_sound _ (hcor i).1.2 h
    rw [← muvec_cast]; exact this
  have hμA : ∀ h, 0 ≤ muR a δb h := fun h => by
    rw [hδb, muR_avg a lam hl1 (fun i => (δs i).vec) h]
    exact Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) (hμa i h)
  have hμB : ∀ h, 0 ≤ muR b δn h := fun h => by
    rw [hδn, muR_avg b lam hl1 (fun i => (δs i).neg.vec) h]
    exact Finset.sum_nonneg fun i _ => mul_nonneg (hl0 i) (hμb i h)
  unfold DirGoodP
  rw [hd', hz']
  set δ0 : Dir := TQ T (insQ k 1 c) with hδ0
  refine ⟨thR a, muR a δb, thR b, muR b δn, hthA, hΘA, hμA, hthB, hΘB, hμB,
    fun v j => dpart δ0.vec j / ((nQ (VD v) δ0 : ℚ) : ℝ), fun v => zpart δ0.vec / ((nQ (VD v) δ0 : ℚ) : ℝ),
    fun v => ⟨?_, ?_⟩⟩
  · have hn : (0:ℝ) < ((nQ (VD v) δ0 : ℚ) : ℝ) := by exact_mod_cast sqrtUp_pos _
    apply cv_norm _ _ _ _ hn
    have h1 := le_sqrtUp_sq (qfQ (VD v) δ0 δ0 + δ0.dz * δ0.dz)
    have h2 : (((qfQ (VD v) δ0 δ0 + δ0.dz * δ0.dz : ℚ)) : ℝ) ≤ ((nQ (VD v) δ0 : ℚ) : ℝ) ^ 2 := by
      simp only [nQ]; exact_mod_cast h1
    rw [Rat.cast_add, Rat.cast_mul, qfQ_cast] at h2
    exact h2
  · set n : ℝ := ((nQ (VD v) δ0 : ℚ) : ℝ) with hn
    set M := (VD v).R with hM
    have hJa : GbP M (rv v) (fun h => (H h).R) (thR a) (muR a δb) (dpart δb) (zpart δb)
        ≤ ∑ i, lam i * GbP M (rv v) (fun h => (H h).R) (thR a) (muR a (δs i).vec) (dpart (δs i).vec)
          (zpart (δs i).vec) := by
      have e : muR a δb = fun h => ∑ i, lam i * muR a (δs i).vec h := by
        funext h; exact muR_avg a lam hl1 (fun i => (δs i).vec) h
      rw [e]
      exact GbP_jensen M (M3R_symm (VD v)) (hVp v) _ _ _ hthA lam hl0 hl1 _ _ _
    have hJb : GbP M (rv v) (fun h => (H h).R) (thR b) (muR b δn) (dpart δn) (zpart δn)
        ≤ ∑ i, lam i * GbP M (rv v) (fun h => (H h).R) (thR b) (muR b (δs i).neg.vec) (dpart (δs i).neg.vec)
          (zpart (δs i).neg.vec) := by
      have e : muR b δn = fun h => ∑ i, lam i * muR b (δs i).neg.vec h := by
        funext h; exact muR_avg b lam hl1 (fun i => (δs i).neg.vec) h
      rw [e]
      exact GbP_jensen M (M3R_symm (VD v)) (hVp v) _ _ _ hthB lam hl0 hl1 _ _ _
    have hlin : qf3 M (fun j => dpart δ0.vec j / n) (dpart δb) + zpart δ0.vec / n * zpart δb
        = ∑ i, lam i * (qf3 M (fun j => dpart δ0.vec j / n) (dpart (δs i).vec)
          + zpart δ0.vec / n * zpart (δs i).vec) := by
      have edb : dpart δb = fun j => ∑ i, lam i * dpart (δs i).vec j := rfl
      have ezb : zpart δb = ∑ i, lam i * zpart (δs i).vec := rfl
      rw [edb, qf3_wsum_right, ezb, Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    have hcorner : ∀ i, GbP M (rv v) (fun h => (H h).R) (thR a) (muR a (δs i).vec) (dpart (δs i).vec)
          (zpart (δs i).vec)
        + GbP M (rv v) (fun h => (H h).R) (thR b) (muR b (δs i).neg.vec) (dpart (δs i).neg.vec)
          (zpart (δs i).neg.vec)
        - (qf3 M (fun j => dpart δ0.vec j / n) (dpart (δs i).vec) + zpart δ0.vec / n * zpart (δs i).vec) < 0 := by
      intro i
      have h := (hcor i).2 v
      rw [ns_eq] at h
      have hR : ((gbQ (preQ H a ![muQ a (δs i) 0, muQ a (δs i) 1, muQ a (δs i) 2, muQ a (δs i) 3, muQ a (δs i) 4]
            (δs i)) (VD v) (rv v)
          + gbQ (preQ H b ![muQ b (δs i).neg 0, muQ b (δs i).neg 1, muQ b (δs i).neg 2, muQ b (δs i).neg 3,
            muQ b (δs i).neg 4] (δs i).neg) (VD v) (rv v)
          - (qfQ (VD v) δ0 (δs i) + δ0.dz * (δs i).dz) / nQ (VD v) δ0 : ℚ) : ℝ) < 0 := by exact_mod_cast h
      rw [Rat.cast_sub, Rat.cast_add, gbQ_cast, gbQ_cast, muvec_cast, muvec_cast, Rat.cast_div, Rat.cast_add,
        Rat.cast_mul, qfQ_cast] at hR
      rw [qf3_div_left]
      have ez : zpart δ0.vec / n * zpart (δs i).vec = ((δ0.dz : ℚ) : ℝ) * ((δs i).dz : ℝ) / n := by
        simp only [zpart, Dir.vec, Fin.last]; simp; ring
      rw [ez]
      have ehR : (qf3 (VD v).R (dpart δ0.vec) (dpart (δs i).vec) + ((δ0.dz : ℚ) : ℝ) * ((δs i).dz : ℝ)) / n
          = qf3 M (dpart δ0.vec) (dpart (δs i).vec) / n + ((δ0.dz : ℚ) : ℝ) * ((δs i).dz : ℝ) / n := by
        rw [add_div]
      rw [ehR] at hR
      exact hR
    have hsum := wavg_neg lam hl0 hl1 _ hcorner
    simp only [mul_sub, mul_add, Finset.sum_sub_distrib, Finset.sum_add_distrib] at hsum hlin
    show GbP M (rv v) (fun h => (H h).R) (thR a) (muR a δb) (dpart δb) (zpart δb)
      + GbP M (rv v) (fun h => (H h).R) (thR b) (muR b δn) (dpart δn) (zpart δn)
      < qf3 M (fun j => dpart δ0.vec j / n) (dpart δb) + zpart δ0.vec / n * zpart δb
    linarith

end T4P

namespace T4P
open T4Red T4Red.L6 T4Chk

theorem tree_sound (VD : Fin 7 → M3) (rv : Fin 7 → ℚ) (hVp : ∀ v x, 0 ≤ qf3 (VD v).R x x) (T : TMat)
    (H : Fin 5 → HS) (k : Fin 4) :
    ∀ (t : PTree) (c σ : V3), (0:ℝ) < σ.x0 → (0:ℝ) < σ.x1 → (0:ℝ) < σ.x2 →
    treeOK VD rv T H k c σ t = true →
    ∀ x : Fin 3 → ℝ, |x 0 - c.x0| ≤ σ.x0 → |x 1 - c.x1| ≤ σ.x1 → |x 2 - c.x2| ≤ σ.x2 →
    DirGoodP (fun v => (VD v).R) (fun v => (rv v : ℝ)) (fun h => (H h).R)
      (dpart ((TmatR T).mulVec (insR k ((1 : ℚ) : ℝ) x))) (zpart ((TmatR T).mulVec (insR k ((1 : ℚ) : ℝ) x)))
  | .leaf a b, c, σ, h0, h1, h2, h, x, hx0, hx1, hx2 =>
      leaf_sound VD rv hVp T H k c σ a b h0 h1 h2 h x hx0 hx1 hx2
  | .node ax l r, c, σ, h0, h1, h2, h, x, hx0, hx1, hx2 => by
      simp only [treeOK, Bool.and_eq_true] at h
      obtain ⟨hl, hr⟩ := h
      have a0 := abs_le.mp hx0
      have a1 := abs_le.mp hx1
      have a2 := abs_le.mp hx2
      fin_cases ax
      · by_cases hs : x 0 ≤ c.x0
        · exact tree_sound VD rv hVp T H k l (cL 0 c σ) (sH 0 σ) (by simp only [sH]; push_cast; linarith)
            (by simpa [sH] using h1) (by simpa [sH] using h2) hl x
            (by simp only [cL, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cL, sH] using hx1) (by simpa [cL, sH] using hx2)
        · exact tree_sound VD rv hVp T H k r (cR 0 c σ) (sH 0 σ) (by simp only [sH]; push_cast; linarith)
            (by simpa [sH] using h1) (by simpa [sH] using h2) hr x
            (by simp only [cR, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cR, sH] using hx1) (by simpa [cR, sH] using hx2)
      · by_cases hs : x 1 ≤ c.x1
        · exact tree_sound VD rv hVp T H k l (cL 1 c σ) (sH 1 σ) (by simpa [sH] using h0)
            (by simp only [sH]; push_cast; linarith) (by simpa [sH] using h2) hl x (by simpa [cL, sH] using hx0)
            (by simp only [cL, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cL, sH] using hx2)
        · exact tree_sound VD rv hVp T H k r (cR 1 c σ) (sH 1 σ) (by simpa [sH] using h0)
            (by simp only [sH]; push_cast; linarith) (by simpa [sH] using h2) hr x (by simpa [cR, sH] using hx0)
            (by simp only [cR, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
            (by simpa [cR, sH] using hx2)
      · by_cases hs : x 2 ≤ c.x2
        · exact tree_sound VD rv hVp T H k l (cL 2 c σ) (sH 2 σ) (by simpa [sH] using h0)
            (by simpa [sH] using h1) (by simp only [sH]; push_cast; linarith) hl x (by simpa [cL, sH] using hx0)
            (by simpa [cL, sH] using hx1)
            (by simp only [cL, sH]; push_cast; rw [abs_le]; constructor <;> linarith)
        · exact tree_sound VD rv hVp T H k r (cR 2 c σ) (sH 2 σ) (by simpa [sH] using h0)
            (by simpa [sH] using h1) (by simp only [sH]; push_cast; linarith) hr x (by simpa [cR, sH] using hx0)
            (by simpa [cR, sH] using hx1)
            (by simp only [cR, sH]; push_cast; rw [abs_le]; constructor <;> linarith)

/-! ## 7. Cone soundness -/

noncomputable def EvR (rk : Fin 6 → Fin 6) (C : Cone) (v : Fin 7) : Fin 3 → Fin 3 → ℝ := gramR (vdefR rk (lamR C) v)
noncomputable def HRk (C : Cone) (k : Fin 5) (h : Fin 5) : HSR := (hsOf C.S k h).R

/-- What a passing cone certificate proves (real statements). -/
structure ConeGood (ch rk : Fin 6 → Fin 6) (C : Cone) : Prop where
  cr : ∀ e, ch (rk e) = e
  lam : ∀ i, 0 < lamR C i
  rvo : ∀ i : Fin 6, rvR C i.succ < 73/200
  phi : ∀ v (g : Fin 3 → ℝ), 2 * ∑ j, g j * EvR rk C v j j - qf3 (EvR rk C v) g g ≤ 4 * rvR C v
  pd : ∀ v (g : Fin 3 → ℝ), 0 ≤ qf3 (EvR rk C v) g g ∧ (qf3 (EvR rk C v) g g = 0 → g = 0)
  dir : ∀ (k : Fin 5) (d : Fin 3 → ℝ) (dz : ℝ), (d ≠ 0 ∨ dz ≠ 0) → DirGoodP (EvR rk C) (rvR C) (HRk C k) d dz

theorem TmatR_surj (T : TMat) (h0 : T.t00 ≠ 0) (h1 : T.t11 ≠ 0) (h2 : T.t22 ≠ 0) :
    Function.Surjective (TmatR T).mulVec := by
  intro d
  have g0 : ((T.t00 : ℚ) : ℝ) ≠ 0 := by exact_mod_cast h0
  have g1 : ((T.t11 : ℚ) : ℝ) ≠ 0 := by exact_mod_cast h1
  have g2 : ((T.t22 : ℚ) : ℝ) ≠ 0 := by exact_mod_cast h2
  set u2 := d 2 / (T.t22 : ℝ)
  set u1 := (d 1 - (T.t12 : ℝ) * u2) / (T.t11 : ℝ)
  set u0 := (d 0 - (T.t01 : ℝ) * u1 - (T.t02 : ℝ) * u2) / (T.t00 : ℝ)
  refine ⟨![u0, u1, u2, d 3], ?_⟩
  funext i
  fin_cases i <;> simp [TmatR, Matrix.mulVec, dotProduct, Fin.sum_univ_four, u0, u1, u2] <;> field_simp <;> ring

theorem cone_sound (ch rk : Fin 6 → Fin 6) (C : Cone) (h : coneOK ch rk C = true) : ConeGood ch rk C := by
  simp only [coneOK, Bool.and_eq_true, List.all_eq_true, List.mem_finRange, true_implies, beq_iff_eq,
    decide_eq_true_eq] at h
  obtain ⟨⟨⟨⟨⟨⟨⟨-, hcr⟩, hlam⟩, hrv⟩, hT0⟩, hT1⟩, hT2⟩, hvert, htrees⟩ := h
  have hVD : ∀ v, (![vmatQ rk C.lam 0, vmatQ rk C.lam 1, vmatQ rk C.lam 2, vmatQ rk C.lam 3, vmatQ rk C.lam 4,
      vmatQ rk C.lam 5, vmatQ rk C.lam 6] : Fin 7 → M3) v = vmatQ rk C.lam v := fun v => by fin_cases v <;> rfl
  have hEv : ∀ v, (vmatQ rk C.lam v).R = EvR rk C v := fun v => vmat_R rk C.lam v
  have hsyl : ∀ v, sylOK (vmatQ rk C.lam v) = true := fun v => by have := (hvert v).1; rwa [hVD] at this
  have hrad : ∀ v, radOK (vmatQ rk C.lam v) (C.rv v) = true := fun v => by have := (hvert v).2; rwa [hVD] at this
  have hpd : ∀ v (g : Fin 3 → ℝ), 0 ≤ qf3 (EvR rk C v) g g ∧ (qf3 (EvR rk C v) g g = 0 → g = 0) := fun v g => by
    rw [← hEv]; exact syl_sound _ (hsyl v) g
  have hHk : ∀ k, (fun h => ((![hsOf C.S k 0, hsOf C.S k 1, hsOf C.S k 2, hsOf C.S k 3, hsOf C.S k 4] : Fin 5 → HS) h).R)
      = HRk C k := fun k => by funext h; fin_cases h <;> rfl
  have hVp : ∀ v x, 0 ≤ qf3 ((![vmatQ rk C.lam 0, vmatQ rk C.lam 1, vmatQ rk C.lam 2, vmatQ rk C.lam 3,
      vmatQ rk C.lam 4, vmatQ rk C.lam 5, vmatQ rk C.lam 6] : Fin 7 → M3) v).R x x := fun v x => by
    rw [hVD]; exact (syl_sound _ (hsyl v) x).1
  have hR : (fun v => ((![vmatQ rk C.lam 0, vmatQ rk C.lam 1, vmatQ rk C.lam 2, vmatQ rk C.lam 3,
      vmatQ rk C.lam 4, vmatQ rk C.lam 5, vmatQ rk C.lam 6] : Fin 7 → M3) v).R) = EvR rk C := by
    funext v; rw [hVD, hEv]
  -- the four faces u_f = 1
  have hface : ∀ (k : Fin 5) (u : Fin 4 → ℝ), (∀ j, |u j| ≤ 1) → ∀ f : Fin 4, u f = 1 →
      DirGoodP (EvR rk C) (rvR C) (HRk C k) (fun j => (TmatR C.T).mulVec u j.castSucc)
        ((TmatR C.T).mulVec u (Fin.last 3)) := by
    intro k u hu f hf
    have hb : ∀ i : Fin 3, |freeR f u i - (((0 : ℚ)) : ℝ)| ≤ (((1 : ℚ)) : ℝ) := fun i => by
      simpa using freeR_bound f u hu i
    have ht := tree_sound _ C.rv hVp C.T _ f _ ⟨0, 0, 0⟩ ⟨1, 1, 1⟩ (by norm_num) (by norm_num) (by norm_num)
      (htrees k f) (freeR f u) (hb 0) (hb 1) (hb 2)
    have e : insR f (((1 : ℚ)) : ℝ) (freeR f u) = u := by rw [Rat.cast_one, ← hf]; exact insR_eq f u
    rw [e, hR, hHk] at ht
    exact ht
  -- all of the cube surface (negation), then all directions (scaling)
  have hcube : ∀ (k : Fin 5) (u : Fin 4 → ℝ), (∀ j, |u j| ≤ 1) → (∃ f, |u f| = 1) →
      DirGoodP (EvR rk C) (rvR C) (HRk C k) (fun j => (TmatR C.T).mulVec u j.castSucc)
        ((TmatR C.T).mulVec u (Fin.last 3)) := by
    intro k u hu ⟨f, hf⟩
    rcases (abs_eq zero_le_one).mp hf with hp | hm
    · exact hface k u hu f hp
    · have hu' : ∀ j, |(-u) j| ≤ 1 := fun j => by simpa using hu j
      have h := hface k (-u) hu' f (by simp [hm])
      have h2 := dirGoodP_neg _ _ _ _ _ h
      simp only [Matrix.mulVec_neg, Pi.neg_apply, neg_neg] at h2
      exact h2
  have hsurj := TmatR_surj C.T hT0 hT1 hT2
  refine ⟨hcr, fun i => by simp only [lamR]; exact_mod_cast hlam i, fun i => by
      simp only [rvR]
      have h' := (Rat.cast_lt (K := ℝ)).mpr (hrv i)
      rw [show ((73/200 : ℚ) : ℝ) = 73/200 by norm_num] at h'
      exact h',
    fun v g => by rw [← hEv]; exact rad_sound _ _ (hsyl v) (hrad v) g, hpd, fun k => ?_⟩
  have key := cover_of_scale (fun δ => DirGoodP (EvR rk C) (rvR C) (HRk C k) (fun j => δ j.castSucc) (δ (Fin.last 3)))
    (fun δ t ht h => dirGoodP_smul _ _ _ _ _ t ht h) (TmatR C.T) hsurj (hcube k)
  intro d dz hne
  have h := key (Fin.snoc (α := fun _ => ℝ) d dz) ?_
  · simpa only [Fin.snoc_castSucc, Fin.snoc_last] using h
  · intro h0
    rcases hne with hd | hdz
    · apply hd
      funext j
      have := congrFun h0 j.castSucc
      simpa only [Fin.snoc_castSucc, Pi.zero_apply] using this
    · apply hdz
      have := congrFun h0 (Fin.last 3)
      simpa only [Fin.snoc_last, Pi.zero_apply] using this

end T4P
