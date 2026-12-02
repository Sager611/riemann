# Brief dr5 — n = 4, Open5 top part: certify configuration-dependent power diagrams on the deep rest DR*

## Context (agent p7cert, DONE; Borsuk/agents/p7cert/DR_note.md, R5_reduction.md, LEAN_CERT.md §6, STATUS.md)
- **Corollary M5** (proved). For 3/8 < r < 0.3795, a five-contact K splits unless it lies in the deep rest DR(r) = {λ_min > 183/2000 and η_m > H₀(r) for all m}.
- **Direct T4h′ cover** (proved). DR → DR*: K splits when some four contacts satisfy the certified height instances.
- **PowDR is false.** A fixed power-weight rule (¼) fails at an exact admissible 7-point falsifier.
- **ExPowDR** (some configuration-dependent power diagram splits every K in DR*) holds numerically: the best power diagram is ≤ 0.9834 at all 45 hard instances, and the two hardest are certified by explicit power diagrams (one/*.txt, powone_check.py).
- **Cost estimate:** p7cert stopped at about 14,000 box-cell certificates (each a direction tree over 10²–10³ polytope vertices).

## Goal
A certified proof of ExPowDR on DR* for 3/8 < r < 0.3795. Weights may be piecewise constant per configuration box; reuse p7cert's checker (powone_check.py, p7cert.c / p7vert.c methods).
- **Budget:** AWS (Borsuk/.scratch/aws_run.sh; a 64-vCPU box shared with other agents, so use at most 32 processes), up to about 12 h of computation.
- **Before scaling:** estimate the box count and the time per box on 20 sample boxes, and write the prediction and stop trigger (for example, more than 30,000 boxes or more than 12 h means stop and report the remaining region).
- **If certified:** prepare the certificate in p7cert's Lean format (LEAN_CERT.md) and get a reviewer verdict on the reduction.
- **If time remains:** the same for five contacts just below 3/8, where M5 does not reach.
