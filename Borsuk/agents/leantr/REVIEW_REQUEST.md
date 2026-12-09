# Review: three-contact endpoint → lower-radius band

Check statement fidelity and proof below against `../xband3/REVIEW_REQUEST.md` §2. Kernel checked, fresh review pending. Uniform factor **K = 11/2**, both faces `1521/5000 ≤ r ≤ 1/3`, where `r = R²`. No endpoint colouring or residual-box certificate claimed. Not formalized: the angle-subclass table, reverse comparison, or Hausdorff estimates.

## Elaborated signatures

```lean
Open3Transfer.endpoint_extension (F : Finset CruxFin.E) (c : CruxFin.E) (R : ℝ) (hF : Open3Transfer.Admissible F c R)
  (lo : 1521 / 5000 ≤ R ^ 2) (hi : R ^ 2 ≤ 1 / 3) :
  ∃ q,
    (Pairwise fun i j => dist (q i) (q j) = 1) ∧
      Open3Transfer.Admissible (Finset.image (Open3Transfer.contract c (R ^ 2)) F ∪ Finset.image q Finset.univ) 0
          √(1 / 3) ∧
        ∀ (x y : CruxFin.E),
          dist (Open3Transfer.contract c (R ^ 2) x) (Open3Transfer.contract c (R ^ 2) y) =
            dist x y / Open3Transfer.scale (R ^ 2)
Open3Transfer.finite_transfer (T₀ : ℝ) (_hT₀ : T₀ < 1) (endpoint : Open3Transfer.EndpointCol T₀) (F : Finset CruxFin.E)
  (c : CruxFin.E) (R : ℝ) (hF : Open3Transfer.Admissible F c R) (lo : 1521 / 5000 ≤ R ^ 2) (hi : R ^ 2 ≤ 1 / 3) :
  Open3Transfer.StrictCol F (T₀ * Open3Transfer.scale (R ^ 2))
Open3Transfer.compact_transfer (T₀ : ℝ) (hT₀ : T₀ < 1) (endpoint : Open3Transfer.EndpointCol T₀) (K : Set CruxFin.E)
  (hK : IsCompact K) (hd : Metric.diam K = 1) (c : CruxFin.E) (R : ℝ) (hmin : CruxFin.IsMinBall K c R)
  (rep : CruxFin.ContactRep K c R 3) (lo : 1521 / 5000 ≤ R ^ 2) (hi : R ^ 2 ≤ 1 / 3)
  (hcut : T₀ * Open3Transfer.scale (R ^ 2) < 1) : CruxFin.Splits K
Open3Transfer.admissible_iff (F : Finset Settle4.E) (c : Settle4.E) (R : ℝ) :
  Open3Transfer.Admissible F c R ↔ Metric.diam ↑F ≤ 1 ∧ Settle4.IsMinBall (↑F) c R ∧ Settle4.ContactRep (↑F) c R 3
Open3Transfer.no_smaller_rep (K : Set Settle4.E) (hK : IsCompact K) (hd : Metric.diam K ≤ 1) (c : Settle4.E) (R : ℝ)
  (hr : 1 / 4 < R ^ 2) (m : ℕ) (hm : m < 3) : ¬Settle4.ContactRep K c R m
Open3Transfer.open3_of_endpoint_and_residual (T₀ : ℝ) (hT₀ : T₀ < 1) (endpoint : Open3Transfer.EndpointCol T₀)
  (residual :
    ∀ (K : Set Settle4.E),
      IsCompact K →
        Metric.diam K = 1 →
          ∀ (c : Settle4.E) (R : ℝ),
            Settle4.IsMinBall K c R →
              3 / 10 ≤ R ^ 2 →
                R ^ 2 ≤ 1 / 3 →
                  Settle4.ContactRep K c R 3 →
                    R ^ 2 < 1521 / 5000 ∨ 1 ≤ T₀ * Open3Transfer.scale (R ^ 2) → Settle4.Splits K) :
  Settle4.Open3
```

## Predicates and route

```lean
-- E = EuclideanSpace ℝ (Fin 4); CruxFin predicates, identical to Settle4's.
def IsMinBall (K : Set E) (c : E) (R : ℝ) : Prop :=
  K ⊆ Metric.closedBall c R ∧ ∀ c' R', K ⊆ Metric.closedBall c' R' → R ≤ R'
def ContactRep (K : Set E) (c : E) (R : ℝ) (m : ℕ) : Prop :=
  ∃ (p : Fin m → E) (w : Fin m → ℝ), AffineIndependent ℝ p ∧
    (∀ a, p a ∈ K) ∧ (∀ a, dist (p a) c = R) ∧ (∀ a, 0 < w a) ∧
    ∑ a, w a = 1 ∧ ∑ a, w a • p a = c
def Splits (K : Set E) : Prop := ∃ A : Fin 5 → Set E, K ⊆ ⋃ i, A i ∧ ∀ i, Metric.diam (A i ∩ K) < 1
def Open3 : Prop := ∀ K : Set E, IsCompact K → Metric.diam K = 1 → ∀ c R, IsMinBall K c R →
  3/10 ≤ R ^ 2 → R ^ 2 ≤ 1/3 → ContactRep K c R 3 → Splits K
-- This formalization.
noncomputable def scale (r : ℝ) : ℝ := 1 + (11 / 2) * (1 / 3 - r)
noncomputable def contract (c : E) (r : ℝ) (x : E) : E := (scale r)⁻¹ • (x - c)
def Admissible (F : Finset E) (c : E) (R : ℝ) : Prop :=
  Metric.diam (↑F : Set E) ≤ 1 ∧ IsMinBall (↑F : Set E) c R ∧ ContactRep (↑F : Set E) c R 3
def StrictCol (F : Finset E) (T : ℝ) : Prop :=
  ∃ col : E → Fin 5, ∀ x ∈ F, ∀ y ∈ F, col x = col y → dist x y < T
def EndpointCol (T : ℝ) : Prop :=
  ∀ (F : Finset E) (c : E) (R : ℝ), Admissible F c R → R ^ 2 = 1 / 3 → StrictCol F T
```

`Integration.lean` checks `CruxFin.Open3 = Settle4.Open3` and `CruxFin.Splits = Settle4.Splits` by `rfl`, and `admissible_iff` by `Iff.rfl`. The defining import chain is `T4PFinal → L7DRFinal → L7Final → L7M5 → L7Route`. Rebuilt `L7Route` from `lean6/Route6.lean` (verbatim per `lean7/mk_mods.py`; `cmp` with generated copy passed). No certificate layer imported. `no_smaller_rep` uses `Settle4.rep_bound`: `0<m` and `2R²≤1−1/m` exclude `m=1,2` here for compact sets, hence finite sets too. Minimal representation does not mean only three sphere points.

`CruxFin.Open3Fin η` uses `Admissible`, the larger band `[3/10,1/3]`, and `MarginCol F η` (same pairs, but `dist ≤ 1−η`). The finite model allows diameter ≤ 1, unlike compact `Open3`; the constructed endpoint nevertheless contains unit pairs. The endpoint class is nonempty: the triangle `(R₀/2,±1/2,0,0), (−R₀,0,0,0)` at `R₀=√(1/3)` has weights `1/3` and side lengths 1.

## Proof

1. **Bisect a chord.** Work at centre zero, radius `s`, `r=s²`, and choose a pair with dot product ≥ `−r/2` (otherwise the square of the sum of all three contacts is negative). Their half-sum and half-difference are nonzero and orthogonal. In the corresponding orthonormal frame the points are `(a,b),(a,−b),(−c,d)`, with `a≥s/2`, `b,c>0`, `a²+b²=c²+d²=r`. Here `c=a(w₀+w₁)/w₂`, `d=b(w₁−w₀)/w₂` by the positive weights. Write `x=|d|`. Then `a x ≤ b c`, and both mixed side bounds give `a c+b x ≤ A=1/2−r`.
2. **Dot comparison.** On a circle in the first quadrant a dot product with nonnegative weights `(u,v)`, `v>0`, strictly decreases from `(a,b)` to `(a',b')` if `a<a'` and `u b≤v a`: `b'<b`, `u(b+b')<v(a+a')`, and `(a+a')(a'−a)=(b+b')(b−b')`. Write `m=√3`, `B=√(r−1/4)`, `C=(A+mB)/2`, `D=(mA−B)/2`. Compare `(c,x)` with `(s,0)` for weights `(a,b)` to get `sa≤A`. Using `A²+B²=r²`, comparing `(sa,sb)` to `(A,B)` for weights `(1,m)` gives `s(a+mb)/2≥C`, because `b≤ma`. Also `c≥a` (otherwise `x>b`, violating `ax≤bc`); compare `(b,a)` with `(ms/2,s/2)` for weights `(x,c)` to get `(sc+m sx)/2≤A`. Now `C²+D²=r²`, `D≥0` since `A≥r/2`, and `(C+mD)/2=A`. If `sc<C`, compare `(sc,sx)` to `(C,D)` for weights `(1,m)` using `x≤mc`; this would give `A<(sc+m sx)/2`. Thus `sc≥C`.
3. **Uniform repair.** Set `R₀=√(1/3)`, `e=1/3−r`, `w=(11/2)e`, `g=1+w`. Choose `q₀,q₁,q₂` at `(R₀/2, ±mR₀/2), (−R₀,0)` in the same frame. They sum to zero, have norm `R₀`, and have unit sides. Step 2 gives `s⟨qᵢ,pᵢ⟩≥R₀C`. Put `t=2mB`, so `t²=12r−3`, `4/5≤t≤1`, `1−t≤(20/3)e`, and `r−C=(1−t)²/8≤(50/9)e²`. Since `R₀/s≤21/20`, `δ=R₀s−⟨qᵢ,pᵢ⟩≤(35/6)e²`. Also `R₀+s≥9/8` gives `R₀−s≤(8/9)e`, and `R₀(R₀−s)≤(21/41)e`. Therefore
   `‖gqᵢ−pᵢ‖² = (R₀−s)²+2δ + 2w(R₀(R₀−s)+δ) + w²/3`
   `≤ (64/81+35/3)e² + 2w(21/41+7/40)e + w²/3 ≤ w²`, using `e≤3/100` and rational arithmetic. No division by `e`, including at the endpoint.
4. **All pairs, admissibility, colours.** Each original pair scales by `1/g`. For any old `x`, `‖x/g−qᵢ‖≤(‖x−pᵢ‖+‖pᵢ−gqᵢ‖)/g≤1`. New pairs have lengths 0 or 1. All points remain in the ball since `g≥1` and `s≤R₀`. The new triangle is affinely independent: diagonal Gram entries `1/3`, off-diagonal `−1/6`, so a vanishing weighted sum with zero total weight gives each weight divided by 2 equal to zero. Positive weights `1/3` pin the minimum ball by `CruxFin.isMinBall_of_contactRep`. Pull back any endpoint colouring along the contraction: `dist/g<T₀` gives `dist<gT₀`. Subunit cutoff `gT₀<1` is only needed for splitting.
5. **Compact bridge.** For each compact input on the band, keep its same centre and radius by adjoining its contacts to each finite test subset. This preserves representation and diameter ≤1 and pins the same minimum ball. Apply the finite result, then restrict the colours; the strict cutoff implies `MarginCol` with `η=1−gT₀>0`, fixed for this input. `CruxFin.splits_of_finite_margin` now yields `Splits`. Inputs below this band's floor or with `gT₀≥1` remain an explicit residual hypothesis, not discharged.

## Replay

`bash Borsuk/agents/leantr/check.sh` from the root. `BUILD.log`: Lean 4.35.0-rc2, Mathlib 065356127b, exit 0; warnings-as-errors for the new modules. `AXIOMS.txt`: all seven results use only propext, Classical.choice, Quot.sound. Exact QA: `g=1` at `r=1/3`; for `T₀=999/1000`, `gT₀=9999/10000` at `e=1/6105`, and `gT₀=1` at `e=2/10989`. Replacing the last equality by `<1` fails with `⊢ False`.
