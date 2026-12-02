# cex4 — PAIR R5 (with crux): obstruction side

Regime R5: five contacts, r ∈ (3/8, 0.384]. Deliverable (PAIR.md): an exact obstruction — β₅(Ω₅(P)) ≥ 1 for some P in R5
(Ω₅(P) = B(0, √r) ∩ ⋂ B(p_i, 1), contacts-only outer body), or a non-5-colourable diameter-1 set.

## Prediction and trigger (written before compute expansion; STATUS.md)
P-R5: no contacts-only obstruction in R5 (sampled β₅ < 0.99 on every tested P). P-lim: the limit body (r → 3/8) has β₅ < 0.99.

## Results (numerical unless stated; code r5lib.py, r5_scan.py, r5_cegar.py)
| P | r | sampled β₅ bracket / CEGAR |
|---|---|---|
| F2(s) (9 unit edges + short edge s) | 0.384 | [0.85, 0.855) |
| F2 | 0.382 | [0.86, 0.865) |
| F2 | 0.378 | [0.895, 0.90) |
| F2 | 0.376 | [0.925, 0.93) |
| F2 | 0.3752, 0.3751, 0.37505 | [0.945, 0.95) |
| 16 random near-extremal | 0.375–0.384 | 0.84–0.945 (max = F2-like split apex) |
| crux adv5 worst (pow, mcap) | 0.38 | 0.86 |
| limit (regular tetrahedron, r = 3/8) | 0.375 | 12.8k samples UNSAT at 0.96; CEGAR (optimised kill points, AWS) UNSAT at 0.97 (1,564 / 1,602 pts) and 0.975 (2,602 pts); 0.98, 0.99 growing at ≈2,850 pts |
| F2(0.05) | 0.37504 | CEGAR STALL at 1.0 (507 pts) and 0.99 (802 pts); 0.97–0.98 growing |
Structure of the near-optimal sampled colouring at the limit: deep cap + four cylinders (classes = nearest heavy contact above
a cap level), i.e. crux's rule (B).

## Reading
- No obstruction found: contacts-only bodies in R5 have sampled β₅ < 0.95 except near the split-apex limit r → 3/8, where
  β₅ ≥ 0.975 (certifiable lower bound) — contacts-only rules have at most ≈ 2.5 % room there, and power diagrams fail
  (crux: best power diagram 1.006 at r = 0.3752).
- Exact deliverable in preparation: DRAT-certified β₅(Ω₅(P″)) ≥ T for an explicit rational P″ ∈ R5 near 3/8 (r5_cert.py).
- Theorem E (thmE.md, proved) shows that the edge-plane partition of a unit contact edge pq has no internal unit pairs
  on Ω₅(P) (all of Ω₅ \ B(m, ½) lies in B(0, √r) ∩ B(p, 1) ∩ B(q, 1)), but its parts have sup-diameter 1 (B(m, ½) contains
  points near p and q): a finite-set colouring, not a rule with margin.
