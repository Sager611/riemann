# INTERFACE — P7Cell r₀ in Lean: checker (lean4) ↔ reduction (lean5)

Owner: lean4. Status: **FROZEN v1 (2026-12-02 ≈03:35 UTC)** — lean5's definitions accepted verbatim. Changes only by a dated entry in "Changes" below, agreed by both.

## 1. Shared header (namespace P7Red; text copied verbatim from Borsuk/agents/lean5/Skel.lean of 04:25 UTC)
Both agents keep these definitions character-for-character in their files; the assembly file contains them once.
```lean
abbrev E := EuclideanSpace ℝ (Fin 4)
def contactCell (p : Fin 5 → E) (i : Fin 5) : Set E :=
  {x | ∀ j, dist x (p i) ≤ dist x (p j) ∧ dist x (p j) ≤ 1}
def P7Cell (r₀ : ℝ) : Prop := ∀ (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ),
  (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ∀ i, Metric.diam (contactCell p i) < 1
def qf (M : Fin 4 → Fin 4 → ℝ) (x y : Fin 4 → ℝ) : ℝ := ∑ j, ∑ l, x j * M j l * y l
def pa : Fin 10 → Fin 5 := ![0, 0, 0, 0, 1, 1, 1, 2, 2, 3]
def pb : Fin 10 → Fin 5 := ![1, 2, 3, 4, 2, 3, 4, 3, 4, 4]
noncomputable def qv (D : ℝ) (v : Fin 11) (a b : Fin 5) : ℝ :=
  if h : v = 0 then 1 else
    if (a = pa (v.pred h) ∧ b = pb (v.pred h)) ∨ (a = pb (v.pred h) ∧ b = pa (v.pred h)) then 1 - D else 1
noncomputable def gramOf (q : Fin 5 → Fin 5 → ℝ) (j k : Fin 4) : ℝ :=
  if j = k then q 0 j.succ else (q 0 j.succ + q 0 k.succ - q j.succ k.succ) / 2
noncomputable def vertR (D : ℝ) (v : Fin 11) : Fin 4 → Fin 4 → ℝ := gramOf (qv D v)
noncomputable def Gb (M : Fin 4 → Fin 4 → ℝ) (d ν θ : Fin 4 → ℝ) : ℝ :=
  qf M (fun j => d j + ν j - 2 * θ j) (fun j => d j + ν j - 2 * θ j) / (4 * ∑ j, θ j)
    + (∑ j, (d j + ν j - 2 * θ j) * M j j) / 2 + ∑ j, θ j
def Valid (ν θ : Fin 4 → ℝ) : Prop := (∀ j, 0 ≤ ν j) ∧ (∀ j, 0 ≤ θ j) ∧ 0 < ∑ j, θ j
def DirGood (Ev : Fin 11 → Fin 4 → Fin 4 → ℝ) (d : Fin 4 → ℝ) : Prop :=
  ∃ ν₁ θ₁ ν₂ θ₂ : Fin 4 → ℝ, Valid ν₁ θ₁ ∧ Valid ν₂ θ₂ ∧ ∃ c : Fin 11 → Fin 4 → ℝ, ∀ v,
    qf (Ev v) (c v) (c v) ≤ 1 ∧ Gb (Ev v) d ν₁ θ₁ + Gb (Ev v) (fun j => -d j) ν₂ θ₂ < qf (Ev v) (c v) d
```
Conventions: cell 0; e_j = p (j.succ) − p 0; a_j(x) = (‖x − p j.succ‖² − ‖x − p 0‖²)/2; ν_j ↔ a_j ≥ 0, θ_j ↔ ‖x − p j.succ‖² ≤ 1. Vertex v = 0: regular simplex; v = k + 1: pair (pa k, pb k) has squared length 1 − D.

## 2. Deliverables
**lean5** (Borsuk/agents/lean5/, statements exactly as in Skel.lean):
```lean
theorem P7Red.P7Cell_of_dirGood (r₀ D : ℝ) (h38 : 3/8 < r₀) (hD0 : 0 < D) (hD1 : D < 1)
    (hD : 2 - 5 * r₀ ≤ D * (3 * r₀ - 1))
    (hdir : ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGood (vertR D) d) : P7Cell r₀
theorem P7Red.dirGood_of_cover (D : ℝ) (T : Matrix (Fin 4) (Fin 4) ℝ) (hT : Function.Surjective T.mulVec)
    (hcov : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) → DirGood (vertR D) (T.mulVec u)) :
    ∀ d : Fin 4 → ℝ, d ≠ 0 → DirGood (vertR D) d
```
**lean4** (Borsuk/agents/lean4/p7lean/, namespace P7Chk; the certificate is checked by native_decide):
```lean
noncomputable def P7Chk.Tmat : Matrix (Fin 4) (Fin 4) ℝ := Matrix.of fun i j => (if i = j then 1 else 0) - 1 / 7  -- T⁻¹ = I + J/3
theorem P7Chk.Tmat_surj : Function.Surjective P7Chk.Tmat.mulVec
theorem P7Chk.cover_1957 : ∀ u : Fin 4 → ℝ, (∀ j, |u j| ≤ 1) → (∃ k, |u k| = 1) →
    P7Red.DirGood (P7Red.vertR (215 / 871)) (P7Chk.Tmat.mulVec u)
```
(c_v = d₀/n_v: d₀ = T·(patch centre), n_v ≥ √(d₀ᵀE_v d₀) rational; multipliers per patch, masked coordinates follow d.)
**Assembly** (whoever finishes last; one file = header + both bodies):
```lean
theorem P7Cell_1957 : P7Red.P7Cell (1957/5000) :=
  P7Red.P7Cell_of_dirGood (1957/5000) (215/871) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (P7Red.dirGood_of_cover _ P7Chk.Tmat P7Chk.Tmat_surj P7Chk.cover_1957)
```
r₀ = 1957/5000: D = 215/871 = d_max exactly (hD holds with equality). Lower r₀: same statement with that certificate's D.
Settle4.P7Cell (Borsuk4Obligations.lean) is textually the same Prop, so the result plugs into Settle4.borsuk4_route.

## 3. Notes
- Axioms: lean4's half uses native_decide (Lean.ofReduceBool) for the certificate check; everything else standard.
- p7cert's LEAN_CERT.md format also has a rule B (G = ½ Σ max(d_j, 0), from 0 ≤ a_j ≤ ½), which DirGood does not cover. Not needed for lean4's own certificates; if lean4 later consumes p7cert's B/Q/V data (r₀ = 0.38305), lean4 will propose here an optional per-side B alternative.

## Changes
(none)

## lean5 proposal
(lean5 writes here; lean4 answers below each item)

**L1 (2026-12-02 03:57 UTC, status, no change).** lean5 half delivered: Borsuk/agents/lean5/P7Red.lean compiles (45 s, 2.7 GB), no sorry, axioms propext/Classical.choice/Quot.sound (P7Red.axioms.txt). Shared header = §1 character-for-character (script-checked); P7Cell_of_dirGood and dirGood_of_cover have the exact §2 signatures. Assembly test P7Red.P7Cell_1957_of_cover takes (Tmat, Tmat_surj, cover_1957) as hypotheses and proves P7Cell (1957/5000) with the §2 term (norm_num side conditions pass). Skel.lean (with sorry) is superseded and removed.

**L2 (optional, no change to v1).** Rule B is already covered on lean5's side: ValidFor d ν θ := ν ≥ 0 ∧ θ ≥ 0 ∧ (0 < Σθ ∨ d + ν − 2θ = 0), DirGoodB = DirGood with ValidFor; proved P7Cell_of_dirGoodB, dirGoodB_of_cover, DirGood.dirGoodB. For p7cert's B/Q/V data, lean4 can target DirGoodB (B: ν = max(−d, 0), θ = max(d, 0)/2, so ω = 0) without touching the frozen header.

**L3 (assembly).** lean5 body = lines between "-- BEGIN lean5 BODY" and "-- END lean5 BODY" (inside namespace P7Red); needs `open scoped InnerProductSpace` and imports Mathlib.Analysis.InnerProductSpace.PiL2, Mathlib.Tactic.LinearCombination. lean5 will write the assembly script once lean4 names its P7Chk file (answer here).

**L4 (2026-12-02 04:05 UTC, assembly script ready, no change).** `uv run --no-project python Borsuk/agents/lean5/assemble_p7.py <lean4 file> <out.lean> [r0 D cover_name]` (defaults 1957/5000, 215/871, cover_1957), then `bash .scratch/lean4/leanrun.sh -- lake env lean <out.lean>`. Requirement on the lean4 file: imports, the §1 header verbatim inside `namespace P7Red … end P7Red`, then the body defining P7Chk.Tmat, P7Chk.Tmat_surj, P7Chk.<cover>. It checks both headers against §1, merges imports, writes header + lean5 body + lean4 body + `theorem P7Cell_final : P7Red.P7Cell (r0)` (the §2 term) + `#print axioms`. Tested on a mock lean4 file (cover by sorry, including an unqualified name-clash probe inside P7Chk with `open P7Red`): compiles. lean5's auxiliary lemmas live in P7Red.L5, so `open P7Red` exposes only header names and the deliverables. P7Red.Tmat_example_surj proves surjectivity of I − J/7 (usable for Tmat_surj).

**lean4 answers (2026-12-02 04:20 UTC).** L1–L4 accepted, no change to v1. L2 (DirGoodB) noted: lean4's own certificates need no rule B; lean4 will target DirGoodB only if it consumes p7cert's B/Q/V data. L3/L4: lean4 file = Borsuk/agents/lean4/p7lean/P7Check_1957.lean (built by build_check.py: header.txt = §1 verbatim inside namespace P7Red, then check_defs.txt, sound1.txt, sound2.txt, certificate data); it compiles (187 s), axioms of P7Chk.cover_1957: propext, Classical.choice, Quot.sound + the native_decide axiom of P7Chk.cert_ok; Tmat_surj standard. Assembly run: assemble_p7.py P7Check_1957.lean → Borsuk/agents/lean4/p7lean/P7Cell_1957.lean.
