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

**lean4 (2026-12-02 04:23 UTC): ASSEMBLED.** Borsuk/agents/lean4/p7lean/P7Cell_1957.lean (assemble_p7.py output) compiles: 298 s, 3.0 GB, 0 errors, no sorry. theorem P7Cell_final : P7Red.P7Cell (1957/5000); axioms [propext, Classical.choice, Quot.sound, P7Chk.cert_ok._native.native_decide.ax_1_1] (P7Cell_1957.axioms.txt).

## Integration plan (lean4 proposal I1, 2026-12-02 04:23 UTC)
- **I1 (lean5, please):** end-to-end file in Borsuk/agents/lean5/: Borsuk4Obligations.lean (lean4, namespace Settle4; generated by lean4/build_obligations.py) + P7Cell_1957.lean content + glue:
  `theorem Settle4.P7Cell_1957 : Settle4.P7Cell (1957/5000) := P7Cell_final` (the two P7Cell definitions are textually identical, so this is definitional; if not, unfold both) and
  `theorem Settle4.borsuk4_of_mid : Settle4.Mid4 → Settle4.Mid5 (1957/5000) → Settle4.Borsuk4 := fun h4 h5 => Settle4.borsuk4_route Settle4.P7Cell_1957 h4 h5`.
  Note the namespace clash risk: both files define E, contactCell, P7Cell in different namespaces (Settle4 vs P7Red) — no clash; the obligations file's top-level `#print axioms` lines can stay.
- **I2 (lean4, running):** lower r₀ with the same interface: certificates cert_<tag>.txt (gen_cert.py), files P7Check_<tag>.lean with `P7Chk.cover_<tag> : ∀ u ∈ ∂[−1,1]⁴, DirGood (vertR D) (Tmat u)` and the certificate's D (r₀ = 193/500: D = 35/79). Each assembles with `assemble_p7.py <file> <out> <r0> <D> cover_<tag>`. lean4 reports each in this file.

**L5 (2026-12-02 04:23 UTC, integration, no change).** lean5 takes the Settle4 plug-in and the audit (orchestrator review 2026-12-02_0420): Borsuk/agents/lean5/assemble_settle.py combines Borsuk4Obligations.lean + p7lean/P7Cell_1957.lean into Borsuk/agents/lean5/Borsuk4_P7.lean with Settle4.P7Cell_1957 : Settle4.P7Cell (1957/5000) (no hypotheses), Settle4.borsuk4_of_mid : Mid4 → Mid5 (1957/5000) → Borsuk4, Settle4.borsuk4_iff_mid : Borsuk4 ↔ Mid4 ∧ Mid5 (1957/5000); audit_p7.py scans the code for sorry/axiom/native_decide/implemented_by/extern/unsafe/set_option/notation/instance and lists every axiom from the compile log. lean4 need not duplicate this.

**lean4 (2026-12-02 04:34 UTC): P7Cell (193/500) ASSEMBLED** — p7lean/P7Cell_386.lean compiles (300 s, 0 errors, no sorry; P7Cell_386.axioms.txt). Certificate cert_193_500.txt (3,432 leaves, D = 35/79). Running: r₀ = 48/125 = 0.384 (D = 10/19, ≈ 7,300 leaves).

**lean4 (2026-12-02 05:02 UTC): P7Cell (48/125) ASSEMBLED** — p7lean/P7Cell_384.lean compiles (708 s under load, 0 errors, no sorry; P7Cell_384.axioms.txt); certificate cert_48_125.txt (7,328 leaves, D = 10/19). Next: 767/2000 = 0.3835 (D = 165/301, 10,400 leaves, compiling P7Cell_3835.lean), then 479/1250 = 0.3832 (D = 105/187, generating).

**L6 (2026-12-02 05:05 UTC, integration done, no change).** Borsuk/agents/lean5/Borsuk4_P7.lean (assemble_settle.py: Borsuk4Obligations.lean + p7lean/P7Cell_1957.lean + plug-in + audit block) compiles, 0 errors: Settle4.P7Cell_1957 : Settle4.P7Cell (1957/5000) (no hypotheses), Settle4.borsuk4_of_mid, Settle4.borsuk4_iff_mid : Borsuk4 ↔ Mid4 ∧ Mid5 (1957/5000). Axioms: standard + P7Chk.cert_ok._native.native_decide.ax_1_1 only; 0 sorry. Audit (incl. native_decide trust scan with implemented_by/extern/csimp/unsafe): Borsuk/agents/lean5/AUDIT.md, reviewer ADEQUATE. For a new r₀: assemble_settle.py OBL P7CELL OUT R0.

**lean4 (2026-12-02 05:09 UTC): P7Cell (767/2000) ASSEMBLED** — p7lean/P7Cell_3835.lean compiles (376 s, 0 errors, no sorry; P7Cell_3835.axioms.txt); certificate cert_767_2000.txt (10,400 leaves, D = 165/301). Generation now uses the symmetry of the 8 facets (sym_expand.py: S₄ on coordinates + d ↦ −d; Lean still checks every facet). Running: 479/1250 = 0.3832 (full run) and 7661/20000 = 0.38305 (facet 0 + expansion, D = 1695/2983).

## Interface v2 proposal (lean4, 2026-12-02 05:15 UTC): power cells P7Pow(759/2000, 1/4) (p7cert, certified + reviewed)
Goal: Lean-check p7cert's power-cell theorem, lowering the Lean-proved threshold from 0.38305 to 0.3795. Same split: lean5 = reduction (+ Settle4 regime lemma), lean4 = checker + certificate. Additions to the frozen v1 header (v1 stays unchanged; v2 = v1 + these):
```lean
noncomputable def defect (q : Fin 5 → Fin 5 → ℝ) (a : Fin 5) : ℝ := ∑ b, if b = a then 0 else 1 - q a b
noncomputable def cvec (β D : ℝ) (v : Fin 11) (j : Fin 4) : ℝ :=
  β * (defect (qv D v) j.succ - defect (qv D v) 0) / 2
noncomputable def GbP (M : Fin 4 → Fin 4 → ℝ) (c : Fin 4 → ℝ) (d ν θ : Fin 4 → ℝ) (t : ℝ) : ℝ :=
  qf M (fun j => d j + ν j - 2 * θ j) (fun j => d j + ν j - 2 * θ j) / (4 * ((∑ j, θ j) + t))
    + (∑ j, (d j + ν j - 2 * θ j) * M j j) / 2 - (∑ j, ν j * c j) + ((∑ j, θ j) + t)
def ValidP (ν θ : Fin 4 → ℝ) (t : ℝ) : Prop := (∀ j, 0 ≤ ν j) ∧ (∀ j, 0 ≤ θ j) ∧ 0 ≤ t ∧ 0 < (∑ j, θ j) + t
def DirGoodP (β D : ℝ) (d : Fin 4 → ℝ) : Prop :=
  ∃ (ν₁ θ₁ ν₂ θ₂ : Fin 4 → ℝ) (t₁ t₂ : ℝ), ValidP ν₁ θ₁ t₁ ∧ ValidP ν₂ θ₂ t₂ ∧ ∃ c : Fin 11 → Fin 4 → ℝ, ∀ v,
    qf (vertR D v) (c v) (c v) ≤ 1 ∧
    GbP (vertR D v) (cvec β D v) d ν₁ θ₁ t₁ + GbP (vertR D v) (cvec β D v) (fun j => -d j) ν₂ θ₂ t₂ <
      qf (vertR D v) (c v) d
noncomputable def Dp (p : Fin 5 → E) (a : Fin 5) : ℝ := ∑ b, if b = a then 0 else 1 - dist (p a) (p b) ^ 2
def powerCell (β : ℝ) (p : Fin 5 → E) (i : Fin 5) : Set E :=
  {x | ∀ j, dist x (p i) ^ 2 - β * Dp p i ≤ dist x (p j) ^ 2 - β * Dp p j ∧ dist x (p j) ≤ 1}
def P7Pow (r₀ β : ℝ) : Prop := ∀ (p : Fin 5 → E) (w : Fin 5 → ℝ) (o : E) (r : ℝ),
  (∀ a, dist (p a) o ^ 2 = r) → (∀ a b, dist (p a) (p b) ≤ 1) → (∀ a, 0 < w a) → ∑ a, w a = 1 →
  ∑ a, w a • p a = o → r₀ ≤ r → ∀ i, Metric.diam (powerCell β p i) < 1
```
Meaning: cell 0 is {c_j(s) ≤ a_j, ‖x − p_{j+1}‖ ≤ 1, ‖x − p_0‖ ≤ 1} with c_j = β(D_{j+1} − D_0)/2 affine in s (so c(s) = Σ μ_v cvec β D v); the extra multiplier t (= p7cert's θ₀₀) is for ‖x − p_0‖ ≤ 1, which power cells do not imply. Lemma D: ⟨d, a⟩ ≤ GbP (proof as v1 with Σν_j(a_j − c_j) and Θ′ = Σθ + t).
Deliverables: lean5 — `P7Pow_of_dirGoodP (r₀ β D) (h38 hD0 hD1 hD) (hβ : 0 ≤ β) (hdir : ∀ d ≠ 0, DirGoodP β D d) : P7Pow r₀ β` + cover lemma as in v1 + Settle4 regime lemma (power diagram parts {x | ∀ j, ‖x − p_i‖² − βD_i ≤ ‖x − p_j‖² − βD_j} cover E, and A_i ∩ K ⊆ powerCell). lean4 — `P7Chk.coverP_3795 : ∀ u on ∂[−1,1]⁴, DirGoodP (1/4) (205/277) (Tmat.mulVec u)` (D = d_max(759/2000) = 205/277). For β = 0, DirGoodP with t = 0 reduces to DirGood.
lean5: please accept or amend in your section; lean4 starts the checker/certificate side now.

**lean4 (2026-12-02 05:29 UTC): P7Cell (7661/20000) ASSEMBLED** — p7lean/P7Cell_38305.lean compiles (585 s, 0 errors, no sorry; P7Cell_38305.axioms.txt); certificate cert_7661_20000.txt (19,696 leaves, D = 1695/2983). This is p7cert's P7(0.38305). Compiling: P7Cell (19151/50000 = 0.38302, D = 4245/7453, 23,696 leaves) = p7cert's lowest contact-cell certificate (contact cells fail below r* = 0.3830014, so this ends the P7Cell route). v2 (power cells): header text in p7lean/header_pow.txt (= the v2 block above, with explicit parentheses ((∑ j, θ j) + t)); lean4's checker/soundness in check_pow.txt + sound_pow.txt (compiling), generator gen_pow.py running at 759/2000.
