# KERNEL_PILOT — kernel-only (no native_decide) checking of the n = 4 certificates (agent kern)

Paused 2026-12-03 ~00:20 UTC by orchestrator review 0012. Resume trigger: kernel-only checking becomes an acceptance
requirement, or a checker defect appears. Labels: **proved** = compiled Lean, axioms printed; **measured** = timed run;
**projected** = extrapolated from a measured rate.

## 1. Answer
- **Feasible, cheap once mirrored**: T4 (1), T4h' P01–P10 (10), P7Pow (1) = 12 of 103 evaluations. Pipeline built and
  bridge lemmas proved (standard axioms only). Measured on AWS: 55,663 T4h' leaves (29 %) kernel-checked, all pass,
  0.328 s/leaf. Whole T4 + T4h' + P7Pow ≈ 28 CPU-h ≈ 2.3 h on 12 cores (projected).
- **Feasible with more work**: DR trees (75) + DR5Q facts (1) = 76. treeFileOK takes structured data; mirror written
  (src/KDRCore.lean compiles), bridge about half done (wip/KDRBridge.lean, does not compile yet); DR5Q needs a literal
  Q' (drObl_of is generic in Q). Cost not measured.
- **Not feasible as written**: DR covers (15). coverOK parses a String inside the checked function, and the kernel does
  not reduce String.toNat? / toInt? / splitOn (decide fails, measured). Needs a structured cover checker plus its own
  soundness proof (adapt L7CovSound, ~700 lines). Until then the final theorem keeps ≥ 15 native_decide axioms.

## 2. Measured kernel costs (Lean 4.35.0-rc2; local Apple Mac unless "AWS"; AWS c7a ≈ 2.7× faster per core)

| checker style | per T4 leaf | memory | source |
|---|---|---|---|
| lean6 T4Chk as is (ℚ, decide +kernel) | 4.24 s | 64-leaf tree in one theorem killed at 8 GB | pilot/P1Leaf.log, P1Tree14.log |
| KQ mirror, Int numerator / Nat denominator | 2.85 s | — | pilot/P8Leaf.log |
| KQ mirror, Nat-pair numerator / Nat denominator | 0.62–0.74 s | numbers up to 5,000 bits (pilot/emu_kq.py) | pilot/P10Leaf.log |
| **KQ mirror, Nat pair over 2^e·q (final, src/KQCore)** | 0.59–0.84 s; 0.86–1.04 s/leaf in a 64-leaf theorem | 2.0–2.1 GB (64-leaf theorem); 1.35 GB (322-leaf module, 32-leaf theorems) | pilot/P12*.log, KC_T4_31 run |
| same, T4h' on AWS (87 modules, 55,663 leaves, 3,055 theorems) | **0.328 s/leaf** (median 0.329, 0.298–0.358) | — | aws/t4_BUILD_partial.txt, aws_rate.py |
| P7Pow KQ mirror (one 11-leaf chunk) | 0.85 s/leaf | 0.66 GB | KC_P7_0 trial |

Kernel cost per operation (pilot/P3Ops, P7Ops, P9Poly; Elab.async false): Rat op ≈ 1.6 ms; Int op 0.12–0.19 ms;
Nat-pair op 32 µs; Nat op 20–40 µs; recursion step: Nat.rec 20–24 µs, List.rec 36–44 µs, structural (brecOn)
55–110 µs. The ℚ leaf does ~400k kernel unfoldings (Rat.mul 3,034, Rat.add 2,583; pilot/P1LeafDiag.log).
Nat.sqrt (well-founded) does reduce in the kernel. String equality reduces; String.toNat?, toInt?, splitOn do not
(pilot/P13Str.log, P14Str.log).

## 3. Feasibility of the 103 evaluations

| evaluation (lean7 AUDIT) | n | data | status | cost on 12 AWS cores |
|---|---|---|---|---|
| T4Chk.cert_ok | 1 | 20,526 leaves | pipeline built; dry chain linked (below); local 322-leaf module passes | 1.9 CPU-h, projected |
| T4HC.cert_ok_P01..P10 | 10 | 194,032 leaves | 29 % kernel-checked on AWS, all pass; dry chain P10 linked | 17.7 CPU-h, measured rate |
| P7Chk.certP_ok | 1 | 92,184 leaves | mirror + bridge proved; dry chunk modules elaborate | ≈ 8 CPU-h, projected |
| DRC.qd_ok | 1 | 12.7 KB | String-parsed qd: no; literal Q' + drObl_of Q': yes | small, not measured |
| DRC.tree_ok_j_i | 75 | 56,615 leaves, 85 MB | mirror compiles, bridge WIP | not measured |
| DRC.cover_ok_j | 15 | 4,472 boxes, 110 MB | needs new checker + soundness proof | — |

Dry chains (chunk theorems replaced by sorry, everything else real): KA_T4 → KT4Cert → new L7T4 → L7T4hRed → L7T4hChk →
KT4hBridge → KA_P10 → KT4hCert_P10 → new L7T4hC_P10 all compile; #print axioms T4Cell_0369 and T4HC.T4hCell_P10 =
[propext, sorryAx, Classical.choice, Quot.sound] (sorryAx only from the dry chunks; no Lean.ofReduceBool).

## 4. Proved (Lean, compiled; #print axioms = propext, Classical.choice, Quot.sound)
- src/KQBridge.lean: KQ.toRat_add/sub/mul/div (x/0 = 0), lt_eq, le_eq, eq_eq.
- src/KT4Bridge.lean: treeOK_eq, certOK_of_K (KQ mirror of lean6 T4Chk = original on decoded data).
- src/KT4hBridge.lean: treeOKh_eq, certOKh_of_K (lean7 T4HC).
- src/KP7Bridge.lean: treeOKP_eq, certOKP_of_K (lean4 P7Chk power cells).
Not yet reviewed: statement fidelity of the rebuilt modules (L7T4 / L7T4hC_Pxx / L7Pow: same theorem names and
statements; only cert_ok's data argument becomes the decoded KQ trees). A fresh reviewer is needed before any claim.

## 5. Recipe (reusable)
1. Measure first: `set_option Elab.async false`, profiler, `#eval "MARK name"` markers (pilot/summ.py);
   `set_option diagnostics true` lists kernel unfold counts.
2. Number type src/KQCore: (p − n)/(2^e·q), Nat-only GMP operations, exponent alignment by shifts, Bool.rec branching,
   no type classes, no Int, no well-founded recursion; `noncomputable` (no codegen needed).
3. Mirror the checker 1:1 over KQ; replace well-founded helpers (Nat.sqrt → Newton + check + Nat.sqrt fallback, isqrt_eq),
   Mathlib-only notation (`![..]`, Fin.succAbove → tables), Arrays → structures or a balanced tree (KDRCore.RT).
4. Bridge: per function `toRat (mirror x) = original (decode x)` by `simp only [defs, KQ.toRat_*]`, then
   `all_goals rfl` (core vs Mathlib instance paths); Bool checks via KQ.lt_eq / le_eq / eq_eq, dec_true, beq_dec;
   trees by structural induction; certOK_of_K transports the checked mirror to the original checker.
5. Data and chunks: Python emits KQ literals (gen_t4.py, gen_p7.py; dyadic data: KQ.mk1 p n e); subtrees ≤ 32 (T4) or
   16 (P7) leaves, one `by decide +kernel` theorem each; assembly in term mode with the node lemma (no evaluation);
   split the original module into definitions | certificate (mk_t4split.py, mk_p7split.py); downstream untouched.
6. Build: chunk modules import only KQCore + the mirror (fast load, 0.5–1.4 GB); `make -j12 -k` on AWS (aws_t4.sh,
   aws_p7.sh; one thread per lean; mk_makefile.py).
Pitfalls: emitting KQ.mk1 with a denominator instead of an exponent gave a 2^53-bit shift (kernel panic "Nat.shiftl
exponent is too big"); with Elab.async on, profiler times overlap; Array.getD is O(n) in the kernel.

## 6. Resume
- AWS ~/l7lean/kern holds 102 built modules (base modules + 87 T4h' chunk modules). aws_t4.sh regenerates every source
  (new timestamps, full rebuild ≈ 1.6 h on 12 cores); KT4hBridge.lean in src is the fixed version.
- Order: aws_t4.sh, then aws_p7.sh (waits for the first make), then the DR tree bridge (wip/KDRBridge.lean: finish
  eVec/certVal lemmas, then gAff → cornerOK → treeOK → treeFileOK_of_K; literal Q' and drObl_of Q'), then covers.

## 7. Files (Borsuk/agents/kern/)
src/KQCore, KQBridge, KT4Core, KT4Bridge, KT4hBridge, KP7Core, KP7Bridge, KDRCore (.lean); wip/KDRBridge.lean;
gen_t4.py, gen_p7.py, kemit.py, t4parse.py, mk_t4split.py, mk_p7split.py, mk_t4final.py, mk_p7final.py, mk_makefile.py,
aws_t4.sh, aws_p7.sh, aws_stop.sh, aws_rate.py, dry_t4.sh, dry_t4b.sh, dry_p7.sh; pilot/ (micro-benchmarks and logs);
aws/ (t4build.log, t4_BUILD_partial.txt).
