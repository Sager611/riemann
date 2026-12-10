# cex4 — PAIR R5 (with crux): obstruction side

Regime R5: five contacts, r ∈ (3/8, 0.384]. Deliverable (PAIR.md): an exact obstruction — β₅(Ω₅(P)) ≥ 1 for some P in R5
(Ω₅(P) = B(0, √r) ∩ ⋂ B(p_i, 1), contacts-only outer body), or a non-5-colourable diameter-1 set.

## Prediction and trigger (written before compute expansion; [local file])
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
| limit (F2 with s = 0.0005, r = 0.375000004) | 0.375 | 12.8k samples UNSAT at 0.96; CEGAR (optimised kill points, remote) UNSAT at 0.97 (1,564 / 1,602 pts) and 0.975 (2,602 pts); 0.98, 0.99 still growing at 3,400–3,550 pts (stopped) |
| limit, upper side | 0.375 | cap rule {x4 ≤ −0.18} + 4 contact cylinders: cap ≤ 0.98838 (cert4), cylinders ≈ 0.986 (SLSQP) ⇒ β₅ ≲ 0.988 |
| F2(0.05) | 0.37504 | CEGAR UNSAT at 0.97 (1,914 pts) → **CERTIFIED** β₅ ≥ 0.96999 (rational P″, r″ = 0.3750390, 1,550 exact points, DRAT verified); STALL at 0.99 (802 pts) and 1.0 (507 pts) |
Structure of the near-optimal sampled colouring at the limit: deep cap + four cylinders (classes = nearest heavy contact above
a cap level), i.e. crux's rule (B).

## Reading
- No obstruction in R5: contacts-only bodies have sampled β₅ < 0.95 except near the split-apex limit r → 3/8, where
  β₅ ∈ [0.975, ≈0.988] (CEGAR lower bound; explicit cap rule upper bound). Power diagrams fail there (crux: 1.006 at 0.3752);
  cap/cylinder rules have ≈ 1.2 % room at the limit.
- **Exact deliverable (certified):** β₅(Ω₅(P″)) ≥ 0.96999 for an explicit rational P″ ∈ R5 (r5_cert.py; drat-trim VERIFIED;
  cert_check.py re-checks from aws/cert_f2s05_097.json). Every rule on R5 must beat 0.97 there.
- Theorem E (thmE.md, proved) shows that the edge-plane partition of a unit contact edge pq has no internal unit pairs
  on Ω₅(P) (all of Ω₅ \ B(m, ½) lies in B(0, √r) ∩ B(p, 1) ∩ B(q, 1)), but its parts have sup-diameter 1 (B(m, ½) contains
  points near p and q): a finite-set colouring, not a rule with margin.

## cert4 limitation (relevant for certifying cap/cylinder rules)
Input (cert4 format) that fails: body = B(0, √(3/8)) ∩ {x4 ≥ −0.18} ∩ sector of q_1 of the regular tetrahedron in x4 = 0.
```
1
1 4
0 0 0 0 0.375000000001
0 0 0 -1 0.18
0 -0.70710678118654746 -0.70710678118654746 0 0
-0.70710678118654746 0 -0.70710678118654746 0 0
-0.70710678118654746 -0.70710678118654746 0 0 0
2
M 0 0 0.002 0.62 400000
S 0 0 -0.57735026918962573 -0.57735026918962573 -0.57735026918962573
```
Output: `0 1.219967467825 1.088269415209 15003` (not certified) and `0.60762732822294085` (true h = 0.18/√3 = 0.1039).
The direction −(0,1,1,1)/√3 lies on a 2-face of the normal cone of the apex (two zero multipliers). A fix needs vertex-aware
certificates (e.g. the exact linear support ⟨apex, u⟩ on patches inside the vertex normal cone, active-subset certificates on
its faces) or patches aligned with the normal fan.
