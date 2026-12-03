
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
