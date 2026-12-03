DONE
2026-12-03 00:22 UTC (date -u). Paused by orchestrator review 0012; write-up: KERNEL_PILOT.md.
Resume trigger: kernel-only checking becomes an acceptance requirement, or a checker defect appears.

Claims (labels as in COMMON):
- Proved (Lean, compiled, #print axioms = propext, Classical.choice, Quot.sound; reviewer not yet run):
  KQ.toRat homomorphism (src/KQBridge); KQ mirrors equal the original checkers on decoded data:
  T4Chk (treeOK_eq, certOK_of_K), T4HC (treeOKh_eq, certOKh_of_K), P7Chk (treeOKP_eq, certOKP_of_K).
- Measured: lean6's ℚ checker under decide +kernel 4.24 s/leaf, a 64-leaf theorem killed at 8 GB; final KQ mirror
  0.9 s/leaf locally, 0.328 s/leaf on AWS (87 modules, 55,663 T4h' leaves, 3,055 decide +kernel theorems, all pass).
  Kernel op costs: Rat 1.6 ms, Int 0.12-0.19 ms, Nat-pair 32 µs. String.toNat?/toInt?/splitOn do not reduce in the kernel.
- Dry chains (chunks by sorry): new L7T4 and L7T4hC_P10 link; T4Cell_0369, T4hCell_P10 axioms = std + sorryAx only.
- Feasibility of the 103 native_decide evaluations: 12 (T4, T4h' x10, P7Pow) feasible now, ≈ 28 CPU-h (2.3 h on 12 AWS
  cores; T4h' rate measured, T4/P7 projected); 76 (DR trees x75 + DR5Q) feasible after the DR bridge (wip) and a literal
  Q' via drObl_of; 15 (DR covers) not feasible as written (String parsing inside coverOK): needs a structured cover
  checker and its own soundness proof.

AWS: all kern jobs stopped (aws_stop.sh); ~/l7lean/kern keeps 102 built modules for a resume.
Files: KERNEL_PILOT.md; src/{KQCore,KQBridge,KT4Core,KT4Bridge,KT4hBridge,KP7Core,KP7Bridge,KDRCore}.lean;
wip/KDRBridge.lean (does not compile yet); gen_t4.py, gen_p7.py, kemit.py, t4parse.py, mk_*.py, aws_*.sh, dry_*.sh,
aws_rate.py; pilot/; aws/t4_BUILD_partial.txt.

Suggested TREE line (n = 4, trust): kernel-only replay pilot (kern, parked): KQ mirror + proved bridges for T4/T4h'/P7Pow,
0.33 s/leaf on AWS (55,663 T4h' leaves kernel-checked), 12/103 evaluations ≈ 28 CPU-h; DR trees + DR5Q need the DR
bridge (wip); DR covers need a structured checker + soundness proof. Resume: kernel-only acceptance or a checker defect.
Suggested NOGO lines:
- [measured, Lean 4.35 kernel] String.toNat?/toInt?/splitOn do not reduce under decide +kernel: checkers that parse a
  String inside the checked statement (DRC.coverOK, qd) cannot be kernel-checked as written. Reopen: structured data +
  a soundness proof for it.
- [measured] decide +kernel on the ℚ checkers as written: 4.2 s/leaf and > 100 MB kernel cache per leaf (≈ 400 CPU-h for
  363k leaves). Superseded by the KQ mirror (0.33 s/leaf on AWS), not a dead end.
