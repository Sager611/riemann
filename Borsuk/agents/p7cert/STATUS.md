WORKING
UTC 2026-12-02 03:58 (date -u)
Current claim: CERTIFIED + method REVIEWED: (a) P7Cell(0.38302): contact cells split K for r ≥ 0.38302 (sharp: fail below r* = 0.3830014); (b) NEW: P7Pow(0.3795, ¼): crux's power cells powd:¼ split K for r ≥ 0.3795 — the open five-contact band shrinks to (3/8, 0.3795). All three certificates are in one Lean-ready exact format (LEAN_CERT.md).
Results:
- CERTIFIED (exact rational check, powlean_check.py) + REVIEWED chain (LEAN_CERT.md §1, reviewers NO GAPS 03:35, 03:45, 03:51 UTC):
  - pow_cert_0.3795.txt: P7Pow(759/2000, 1/4), 5,436 leaves, 2.2 MB. (An independent 8-facet Q/B certificate, 100,976 leaves, also checked OK; deleted for size.)
  - cell_cert_0.38302.txt: P7Cell(19151/50000), 5,849 leaves, 1.25 MB.
  - cell_cert_0.3914.txt: P7Cell(1957/5000), 249 leaves, 103 KB (lean4's current r₀; was 2,444 leaves in the legacy format).
- For lean4: one checker for both statements (contactCell = powerCell with β = 0); rules B (box), Q (centre multipliers), M (multipliers at the 8 corners, joint convexity); only the 4 facets with sg = −1 (d ↔ −d symmetry). Legacy lean_cert_0.3914.txt (P7CERT 1) still valid; lean_cert_0.38305.txt removed (superseded).
- NUMERICAL: vertex method for powd:β fails below ≈ 0.3792 (β ∈ [0.23, 0.27]; powvert.py); crux's adversary limit for powd:¼ ≈ 0.3785.
- Earlier: P7(0.38305) (p7vert, interval arithmetic) and the box route; exact falsifier at r = 3807/10000; Lemma REG (proved).
Files (Borsuk/agents/p7cert/): LEAN_CERT.md, P7_note.md (§7 power cells), pow_cert_0.3795.txt, cell_cert_0.38302.txt, cell_cert_0.3914.txt, powlean.py, powlean_check.py, powvert.py, powcheck.py, aws_powcert2.sh, aws_powscan.sh, lean_cert_0.3914.txt + p7lean.c + p7lean_check.py (legacy), p7vert.c, falsifier.py, regular_cell.md, aws/ (check logs).
Next: (3) band (3/8, 0.3795) with crux/cex4: try rules certifiable by the same vertex method (any cell constraint affine in s for fixed coordinates: power cells with weights affine in s, virtual sites at fixed affine combinations of contacts such as merged-pair midpoints, barycentric caps), first by numerical adversary.
Suggested TREE line: P7 — certified (reviewed): contact cells give 5 parts for r ≥ 0.38302 (sharp, r* = 0.3830014); power cells powd:¼ give 5 parts for r ≥ 0.3795; open five-contact band now (3/8, 0.3795); Lean-ready exact certificates (p7cert/LEAN_CERT.md).
Suggested NOGO line: P7 below r* — contact cells fail for r < r* = 0.3830014 (exact falsifier r = 3807/10000); powd:¼ vertex method fails below ≈ 0.3792 (numerical).
