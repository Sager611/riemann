# Brief open5 — n = 4: the residual five-contact row (Open5 below 3/8)

## Context
Read Borsuk/LEDGER.md, Borsuk/agents/low5/STATUS.md, NOTE.md, SHAPEMAP.md, UB5.md and exact/README.md, and Borsuk/agents/dr5/COVERAGE.md, METHOD.md, LEAN_IFACE.md and STATUS.md.
- **Open5(3/8)** in Lean (agents/lean7): every compact K of diameter 1 with five affinely independent contacts, no 3- or 4-contact representation, and 3/10 ≤ r < 3/8 splits into 5.
- **Covered on paper:**
  - r ≤ 0.301 (ub's M1-T);
  - the light-contact strips via SNAP with T4's certified margins;
  - λ_min ≤ λ*(r) for r ∈ (77/208, 3/8] (p7cert, T4h′).
- **Residual:** R₅ in (0.301, 3/8).
- **Ceilings:**
  - Any rule has margin ≤ 9.723 % near r = 1/3 (DRAT).
  - Closed-cell power diagrams with K-dependent weights fail on a Petersen 15-point configuration for some parameter range (low5, proved).
- **Template that worked above 3/8 (dr5):** configuration-dependent power diagrams + Lemma Δ + exact cover/tree certificates, now in Lean. Its band-B setup just below 3/8 exists (agents/dr5/aws/certB*, mk_qB.py).

## Goal
A set-dependent (or contact-configuration-dependent) colouring rule for R₅ with a proved or certified uniform margin compatible with the ceilings.
- Use power diagrams where they provably work, certified dr5-style.
- Use a different set-dependent rule where they fail (Petersen-type configurations); identify those regions exactly.
- Every region you close must be certified or proved, in a Lean-friendly certificate format (dr5's).

## Method
- Falsify first with low5's exact adversaries.
- Write a prediction and a measured stop trigger. Name the decision each experiment changes.
- Get fresh reviewer verdicts.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes).
