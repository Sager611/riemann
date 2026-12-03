WORKING
2026-12-03 00:08 UTC (date -u)
Claim (in progress): kernel-checked (decide +kernel, no native_decide) replacements for the certificate evaluations.

Measured (kernel only; pilot/ logs; AWS c7a ≈ 3x faster per core than local):
- lean6's T4Chk as is (Rat): decide +kernel works (std axioms) but 4.2 s/leaf locally, ~120 MB kernel cache per leaf.
  Rat op ≈ 1.6 ms, Int op ≈ 0.16 ms, Nat op ≈ 0.02 ms in the kernel.
- KQ mirror (src/KQCore: (p-n)/(2^e q), Nat-only ops): T4 leaf 0.9 s local, 0.31 s/leaf on AWS (640-leaf T4h' modules ~210 s).
- String operations (String.toNat?, toInt?, splitOn) do NOT reduce in the kernel (decide fails): the DR covers
  (coverOK on a String) and DR5Q (qd parsed from a String) cannot be kernel-checked as written.
Proved in Lean (compiles; reviewer pending):
- src/KQBridge.lean: KQ.toRat homomorphism (add, sub, mul, div with x/0=0, lt/le/eq).
- src/KT4Bridge.lean / KT4hBridge.lean: KQ mirrors of T4Chk / T4HC equal the originals after decoding; certOK_of_K,
  certOKh_of_K.
- src/KP7Bridge.lean: same for lean4's P7Chk power-cell checker; certOKP_of_K.
- Dry runs (chunks by sorry) of the whole T4 chain (KA_T4, KT4Cert, new L7T4): T4Cell_0369 depends on
  [propext, sorryAx, Classical.choice, Quot.sound] only (sorryAx = dry chunks; no Lean.ofReduceBool).
Running: AWS build t4build (make -j12): T4 (20,526 leaves) + T4h' P01-P10 (194,032 leaves), ~390 modules.
Next: P7 on AWS; DR tree checker mirror (75 evaluations) with a literal Q'; then DR covers (needs a structured checker
and its own soundness proof).
Files: Borsuk/agents/kern/{src/,gen_t4.py,gen_p7.py,kemit.py,t4parse.py,mk_*.py,aws_t4.sh,dry_*.sh,pilot/}
