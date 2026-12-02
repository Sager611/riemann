import L7DRChk

/-! # DR5COVER checker (agent lean7): dr5's sorted λ-box cover (LEAN_IFACE.md v3 §4, ref_check.py check_cover)

Exact ℚ, streaming over the tokens of the file. For every sorted λ-box tuple of slice j the block is: trivially empty
(T, the initial bounds are empty), or a sequence of items ending with an emptiness certificate (Z), a bound update that
empties the box (V), or 65 facet certificates (F) followed by r ≤ ρ_j (Q). Splits (S) are not accepted (dr5's files
have none). Variables v ∈ ℝ³⁶: s (0..9), r (10), λ (11..15), z_ab = λ_b s_ab (16 + 4a + position of b). -/

namespace DRC

/-- Index of the pair {a, b} (PR order) for naturals a ≠ b < 5. -/
def pkN (a b : ℕ) : ℕ := if h : a < 5 ∧ b < 5 then (pIdx ⟨a, h.1⟩ ⟨b, h.2⟩).val else 0

/-- Variable index of z_ab = λ_b s_ab (a ≠ b). -/
def ziN (a b : ℕ) : ℕ := 16 + 4 * a + (if a < b then b - 1 else b)

def cLMIN : ℚ := 183 / 2000
def cLMAX : ℚ := 1 / 4
def cRLO : ℚ := 3 / 8
def cRHI : ℚ := 759 / 2000
def cH2 : ℚ := 1 / 256
def cSMAX : ℚ := 23 / 25

/-- Data of slice j used by the cover. -/
structure CovH where
  t0 : ℚ
  t1 : ℚ
  beta : Array ℚ
  dirs : Array (List (ℕ × ℚ))
  rho : ℚ
  D : ℚ
  ms : ℕ

/-- Current state of a block: bounds of the 16 primary variables, cuts. -/
structure CSt where
  lb : Array ℚ
  ub : Array ℚ
  cuts : Array (List (ℕ × ℚ) × ℚ)

def CSt.lo (st : CSt) (k : ℕ) : ℚ := st.lb.getD k 0
def CSt.hi (st : CSt) (k : ℕ) : ℚ := st.ub.getD k 0

/-- Second index b of the ordered pair with position jj among the others of a. -/
def posB (a jj : ℕ) : ℕ := if jj < a then jj else jj + 1

/-- McCormick row i < 80 (a = i / 16, position jj = i / 4 % 4, type t = i % 4), from the current bounds. -/
def mcRow (st : CSt) (i : ℕ) : List (ℕ × ℚ) × ℚ :=
  let t := i % 4
  let a := i / 16
  let jj := i / 4 % 4
  let b := posB a jj
  let k := pkN a b
  let Z := 16 + 4 * a + jj
  let L := 11 + b
  let σ := st.lo k
  let τ := st.hi k
  let l := st.lo L
  let u := st.hi L
  if t = 0 then ([(k, l), (L, σ), (Z, -1)], l * σ)
  else if t = 1 then ([(k, u), (L, τ), (Z, -1)], u * τ)
  else if t = 2 then ([(k, -u), (L, -σ), (Z, 1)], -(u * σ))
  else ([(k, -l), (L, -τ), (Z, 1)], -(l * τ))

/-- Inequality rows: 0..79 McCormick, 80 -Σs ≤ -D, 81..84 λ_a ≤ λ_{a+1}, 85 + i cut i. -/
def rowC (H : CovH) (st : CSt) (i : ℕ) : List (ℕ × ℚ) × ℚ :=
  if i < 80 then mcRow st i
  else if i = 80 then ((List.range 10).map fun k => (k, -1), -H.D)
  else if i < 85 then ([(11 + (i - 81), 1), (12 + (i - 81), -1)], 0)
  else st.cuts.getD (i - 85) ([], 0)

/-- Equality rows: 0..4 Σ_{b≠a} z_ab + 2r + λ_a = 1, 5 Σλ = 1. -/
def eqRow (i : ℕ) : List (ℕ × ℚ) × ℚ :=
  if i < 5 then (((List.range 5).filter (· ≠ i)).map (fun b => (ziN i b, 1)) ++ [(10, 2), (11 + i, 1)], 1)
  else if i = 5 then ((List.range 5).map fun a => (11 + a, 1), 1)
  else ([], 0)

/-- Box of variable k: the primary bounds, and for z the hull of the four products. -/
def boxLo (st : CSt) (k : ℕ) : ℚ :=
  if k < 16 then st.lo k
  else
    let a := (k - 16) / 4
    let b := posB a ((k - 16) % 4)
    let s := pkN a b
    let L := 11 + b
    qmin (qmin (st.lo s * st.lo L) (st.lo s * st.hi L)) (qmin (st.hi s * st.lo L) (st.hi s * st.hi L))
def boxHi (st : CSt) (k : ℕ) : ℚ :=
  if k < 16 then st.hi k
  else
    let a := (k - 16) / 4
    let b := posB a ((k - 16) % 4)
    let s := pkN a b
    let L := 11 + b
    qmax (qmax (st.lo s * st.lo L) (st.lo s * st.hi L)) (qmax (st.hi s * st.lo L) (st.hi s * st.hi L))

/-- e[k] += x for every entry (k, x) (in place). -/
def accum (e : Array ℚ) : List (ℕ × ℚ) → Array ℚ
  | [] => e
  | p :: l => accum (e.modify p.1 (· + p.2)) l

def scaleRow (u : ℚ) (row : List (ℕ × ℚ)) : List (ℕ × ℚ) := row.map fun p => (p.1, -(u * p.2))

/-- e = c - Σ u_i R_i - Σ μ_j Rq_j (36-array). -/
def eArr (H : CovH) (st : CSt) (c : List (ℕ × ℚ)) (U Eq : List (ℕ × ℚ)) : Array ℚ :=
  Eq.foldl (fun e p => accum e (scaleRow p.2 (eqRow p.1).1))
    (U.foldl (fun e p => accum e (scaleRow p.2 (rowC H st p.1).1)) (accum (Array.replicate 36 0) c))

/-- Bound certificate value: Σ u_i H_i + Σ μ_j Hq_j + Σ_k max(e_k lo_k, e_k hi_k). -/
def cvalC (H : CovH) (st : CSt) (c : List (ℕ × ℚ)) (U Eq : List (ℕ × ℚ)) : ℚ :=
  let e := eArr H st c U Eq
  (U.map fun p => p.2 * (rowC H st p.1).2).sum + (Eq.map fun p => p.2 * (eqRow p.1).2).sum
    + ((List.finRange 36).map fun k : Fin 36 => qmax (e.getD k.val 0 * boxLo st k.val) (e.getD k.val 0 * boxHi st k.val)).sum

def allPos (U : List (ℕ × ℚ)) : Bool := U.all fun p => decide (0 < p.2)

/-! ## Cuts -/

/-- PSD cut of w: -Σ_k w_a w_b s_k - (Σw)² r ≤ -Σ_k w_a w_b. -/
def psdCut (w : Fin 5 → ℚ) : List (ℕ × ℚ) × ℚ :=
  ((List.finRange 10).map (fun k => (k.val, -(w (pA k) * w (pB k)))) ++ [(10, -((w 0 + w 1 + w 2 + w 3 + w 4) ^ 2))],
   -((List.finRange 10).map fun k => w (pA k) * w (pB k)).sum)

/-- The four other contacts of m (ascending). -/
def othersN (m : ℕ) : List ℕ := (List.range 5).filter (· ≠ m)

/-- η cut (m, μ): Σ_i μ_i s_(m,T_i) - Σ_{i<l} μ_i μ_l s_(T_i,T_l) ≤ Σμ_i - Σ_{i<l} μ_i μ_l - H2/ub(λ_m)². -/
def etaCut (m : ℕ) (μ : Fin 4 → ℚ) (ubm : ℚ) : List (ℕ × ℚ) × ℚ :=
  let T := fun i : Fin 4 => (othersN m).getD i.val 0
  let prs : List (Fin 4 × Fin 4) := [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
  ((List.finRange 4).map (fun i => (pkN m (T i), μ i)) ++ prs.map (fun q => (pkN (T q.1) (T q.2), -(μ q.1 * μ q.2))),
   (μ 0 + μ 1 + μ 2 + μ 3) - (prs.map fun q => μ q.1 * μ q.2).sum - cH2 / ubm ^ 2)

/-! ## Parsing helpers and the block check -/

def tokN (t : String) : ℕ := t.toNat?.getD 0

def pairsN (sc : ℚ) : ℕ → List String → Option (List (ℕ × ℚ) × List String)
  | 0, ts => some ([], ts)
  | n + 1, a :: b :: r => do
      let (l, r') ← pairsN sc n r
      pure ((tokN a, (tokI b : ℚ) / sc) :: l, r')
  | _ + 1, _ => none

/-- A list "TAG n (i x)×n". -/
def tagList (tag : String) (sc : ℚ) (ts : List String) : Option (List (ℕ × ℚ) × List String) :=
  match ts with
  | t :: n :: r => if t = tag then pairsN sc (tokN n) r else none
  | _ => none

/-- Bound certificate "U .. E ..". -/
def certUE (sc : ℚ) (ts : List String) : Option ((List (ℕ × ℚ) × List (ℕ × ℚ)) × List String) := do
  let (U, r) ← tagList "U" sc ts
  let (E, r) ← tagList "E" sc r
  pure ((U, E), r)

/-- Initial bounds of a block (λ-box blo, bhi of 5 entries): s ∈ [0, SMAX] (s_01 also in the slice), the η bound
s_ab ≤ max(0, 1 - H2 / min(hi_a, hi_b)²), r ∈ [RLO, RHI], λ in the box. -/
def initSt (H : CovH) (blo bhi : Array ℚ) : CSt :=
  let lbF : Fin 16 → ℚ := fun k =>
    if k.val = 0 then qmax 0 H.t0 else if k.val < 10 then 0 else if k.val = 10 then cRLO else blo.getD (k.val - 11) 0
  let ubF : Fin 16 → ℚ := fun k =>
    if h : k.val < 10 then
      qmin (if k.val = 0 then qmin cSMAX H.t1 else cSMAX)
        (qmax 0 (1 - cH2 / (qmin (bhi.getD (pA ⟨k.val, h⟩).val 0) (bhi.getD (pB ⟨k.val, h⟩).val 0)) ^ 2))
    else if k.val = 10 then cRHI else bhi.getD (k.val - 11) 0
  ⟨Array.ofFn lbF, Array.ofFn ubF, #[]⟩

def emptySt (st : CSt) : Bool := (List.range 16).any fun k => decide (st.hi k < st.lo k)

def sc30 : ℚ := 2 ^ 30
def sc20 : ℚ := 2 ^ 20

/-- The items of a non-trivial block. -/
def checkItems (H : CovH) : ℕ → CSt → ℕ → List String → Option (List String)
  | 0, _, _, _ => none
  | _, _, _, [] => none
  | fuel + 1, st, nf, t :: r =>
    if t = "C" then
      match r with
      | k1 :: w0 :: w1 :: w2 :: w3 :: w4 :: r' =>
        if k1 = "P" then
          let w : Fin 5 → ℚ := ![(tokI w0 : ℚ) / sc20, (tokI w1 : ℚ) / sc20, (tokI w2 : ℚ) / sc20,
            (tokI w3 : ℚ) / sc20, (tokI w4 : ℚ) / sc20]
          checkItems H fuel { st with cuts := st.cuts.push (psdCut w) } nf r'
        else if k1 = "H" then
          let mm := tokN w0
          let μ : Fin 4 → ℚ := ![(tokI w1 : ℚ) / sc20, (tokI w2 : ℚ) / sc20, (tokI w3 : ℚ) / sc20, (tokI w4 : ℚ) / sc20]
          if mm < 5 ∧ 0 ≤ μ 0 ∧ 0 ≤ μ 1 ∧ 0 ≤ μ 2 ∧ 0 ≤ μ 3 ∧ μ 0 + μ 1 + μ 2 + μ 3 = 1 then
            checkItems H fuel { st with cuts := st.cuts.push (etaCut mm μ (st.hi (11 + mm))) } nf r'
          else none
        else none
      | _ => none
    else if t = "V" then
      match r with
      | k :: g :: val :: r' =>
        match certUE (2 ^ H.ms) r' with
        | none => none
        | some ((U, E), r'') =>
          let kk := tokN k
          let vq : ℚ := (tokI val : ℚ) / sc30
          if kk < 16 ∧ allPos U = true then
            if g = "1" then
              if cvalC H st [(kk, 1)] U E ≤ vq then
                let st' := { st with ub := st.ub.set! kk (qmin (st.hi kk) vq) }
                if st'.hi kk < st'.lo kk then some r'' else checkItems H fuel st' nf r''
              else none
            else if g = "-1" then
              if cvalC H st [(kk, -1)] U E ≤ -vq then
                let st' := { st with lb := st.lb.set! kk (qmax (st.lo kk) vq) }
                if st'.hi kk < st'.lo kk then some r'' else checkItems H fuel st' nf r''
              else none
            else none
          else none
      | _ => none
    else if t = "F" then
      match certUE (2 ^ H.ms) r with
      | none => none
      | some ((U, E), r') =>
        if nf < 65 ∧ allPos U = true ∧ cvalC H st (H.dirs.getD nf []) U E ≤ H.beta.getD nf 0 then
          checkItems H fuel st (nf + 1) r'
        else none
    else if t = "Q" then
      match certUE (2 ^ H.ms) r with
      | none => none
      | some ((U, E), r') =>
        if nf = 65 ∧ allPos U = true ∧ cvalC H st [(10, 1)] U E ≤ H.rho then some r' else none
    else if t = "Z" then
      match tagList "U" (2 ^ H.ms) r with
      | none => none
      | some (U, r1) =>
        match tagList "E" (2 ^ H.ms) r1 with
        | none => none
        | some (Ep, r2) =>
          match tagList "N" (2 ^ H.ms) r2 with
          | none => none
          | some (En, r3) =>
            let Eq := Ep ++ En.map fun p => (p.1, -p.2)
            let et := -1 + (U.map Prod.snd).sum + (Ep.map Prod.snd).sum + (En.map Prod.snd).sum
            if allPos U = true ∧ allPos Ep = true ∧ allPos En = true ∧ cvalC H st [] U Eq + qmax 0 (10 * et) < 0
            then some r3 else none
    else none

/-- One block: 'T' iff the initial bounds are empty, else the items. -/
def checkBlock (H : CovH) (fuel : ℕ) (blo bhi : Array ℚ) (ts : List String) : Option (List String) :=
  let st := initSt H blo bhi
  if emptySt st = true then
    match ts with
    | t :: r => if t = "T" then some r else none
    | [] => none
  else checkItems H fuel st 0 ts

/-- The λ-box of a tuple (none when empty). -/
def lamBox (k0 k1 k2 k3 : ℕ) : Option (Array ℚ × Array ℚ) :=
  let lo : Fin 4 → ℚ := fun a => qmax ((![k0, k1, k2, k3] a : ℕ) / 128) cLMIN
  let hi : Fin 4 → ℚ := fun a => qmin (((![k0, k1, k2, k3] a : ℕ) + 1) / 128) cLMAX
  if hi 0 < lo 0 ∨ hi 1 < lo 1 ∨ hi 2 < lo 2 ∨ hi 3 < lo 3 then none
  else
    let lo4 := qmax (qmax (1 - (hi 0 + hi 1 + hi 2 + hi 3)) (lo 3)) cLMIN
    let hi4 := qmin (1 - (lo 0 + lo 1 + lo 2 + lo 3)) cLMAX
    if hi4 < lo4 then none else some (#[lo 0, lo 1, lo 2, lo 3, lo4], #[hi 0, hi 1, hi 2, hi 3, hi4])

/-- All tuples 11 ≤ k0 ≤ k1 ≤ k2 ≤ k3 ≤ 32 (lexicographic). -/
def tuples : List (ℕ × ℕ × ℕ × ℕ) :=
  (List.range 22).flatMap fun a0 =>
    (List.range (22 - a0)).flatMap fun a1 =>
      (List.range (22 - a0 - a1)).flatMap fun a2 =>
        (List.range (22 - a0 - a1 - a2)).map fun a3 =>
          (11 + a0, 11 + a0 + a1, 11 + a0 + a1 + a2, 11 + a0 + a1 + a2 + a3)

def checkTuples (H : CovH) (fuel : ℕ) : List (ℕ × ℕ × ℕ × ℕ) → List String → Option (List String)
  | [], ts => some ts
  | (k0, k1, k2, k3) :: l, ts =>
    match lamBox k0 k1 k2 k3 with
    | none => checkTuples H fuel l ts
    | some (blo, bhi) =>
      match ts with
      | t :: a :: b :: c :: d :: r =>
        if t = "B" ∧ tokN a = k0 ∧ tokN b = k1 ∧ tokN c = k2 ∧ tokN d = k3 then
          match checkBlock H fuel blo bhi r with
          | some r' => checkTuples H fuel l r'
          | none => none
        else none
      | _ => none

/-- Slice data from DR5Q. -/
def covH (Q : QData) (j : ℕ) (ms : ℕ) : CovH :=
  let S := Q.slices.getD j slice0
  ⟨S.t0, S.t1, S.beta.toArray,
    (Q.dirs.map fun c => ((List.finRange 10).map fun k => (k.val, c k))).toArray, S.bhi 10, Q.D, ms⟩

def covHeader (ts : List String) : Option (ℕ × ℕ × List String) :=
  match ts with
  | "DR5COVER" :: "1" :: "SLICE" :: j :: "LMIN" :: "183" :: "2000" :: "LMAX" :: "1" :: "4" :: "RLO" :: "3" :: "8" ::
      "RHI" :: "759" :: "2000" :: "H2" :: "1" :: "256" :: "SMAX" :: "23" :: "25" :: "GRID" :: "128" :: "MS" :: ms :: r =>
      some (tokN j, tokN ms, r)
  | _ => none

/-- **The cover file check** for slice j. -/
def coverOK (Q : QData) (j : ℕ) (txt : String) : Bool :=
  match covHeader (toks txt) with
  | none => false
  | some (j', ms, r) =>
    decide (j' = j) && decide (Q.dirs.length = 65) && decide ((Q.slices.getD j slice0).beta.length = 65) &&
    (match checkTuples (covH Q j ms) (r.length + 1) tuples r with
     | some ["END"] => true
     | _ => false)

end DRC
