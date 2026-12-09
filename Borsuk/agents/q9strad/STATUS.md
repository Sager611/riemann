DONE
2026-12-09 13:22 UTC — R2 item 6 scope corrected; unrestricted Q9 open.

- **Reviewed (R2):** arbitrary outward tails at s≥1/4 now allowed if below-cut ℓ≥−1/32 and (1/4−s)²+5(−ℓ)₊≤9/16. Tail unit pairs are exactly complementary four-support points; moving one near each pair and giving its lower conflicts non-nearest vertex labels gives a uniform compact nine-cover. The exact 12-point repair example escapes wave 1 in both orientations.
- **Certified blocker:** rational 28-point residual set (62 unit pairs). With arbitrary adaptive labels of barycentric deficit Δ<9/134, the ninth class must span ≥52/67: neither one side nor any slab of width 3/4 works. Span 52/67 is attained; at Δ=9/134 the witness needs only eight colours. Separate 16-point rational witness blocks all horizontal cuts even with Δ=1/16, unlike the original rigid set.
- `REVIEW_REQUEST2.md`: statements, proofs, scope. `check2.py`: exact replay, mutation rejected, strict mypy/Ruff pass. P3 singleton and six-start C₅ pilots had no proposal; neither excludes the unrestricted lists.

R2: items 1–5 no gaps; item 6 corrected to Δ<9/134. No Lean settlement claim.

- TREE: Q9 — no tail restriction under the new tapered base allowance; common-radius non-nearest repair, full straddling still open.
- NOGO: any Δ<9/134 near-max rule with one-sided ninth or ninth height span ≤3/4 fails; reopen with free colour on both sides or larger departures from the nearest label.

## Wave 1

- **Proved (R1):** diameter-one sets within unit distance of every vertex of a unit K₈ split into nine parts of squared diameter ≤1783/1792 if projected barycentrics are ≥−1/32. More generally orient s≥−1/2 and allow minima ≥−s/3 on the s≥1/4 tail. Eight closed prism traces plus the tail; uniform for bounded/compact sets, no finite-to-compact gap. Also transfers for nonnegative projections, d=4–7.
- **Certified:** 11-point K₆ ∨ C₅ requires nine colours (8-UNSAT + DRAT, 9-SAT + direct check), deep beyond both opposite apexes at its K₈. The extension covers it and all diameter-compatible augmentations in the stated region. Rational 16-point set defeats fold and every oriented horizontal tail cut with frozen nearest-vertex cells; that set itself has eight colours.
- `REVIEW_REQUEST.md`: statements, full argument, and open residual. `check.py`: exact distances, rational endpoint checks, SAT/DRAT, rejection tests. Strict mypy and Ruff pass.

- TREE: Q9 — expanded-prism two-sided class discharged (reviewed); squared part diameters ≤1783/1792; residual has an outward point in every eligible orientation.
- NOGO: fold and horizontal-height-cut + eight frozen prisms fail on an admissible 16-point rational K₈ set; not a counterexample to nine-colouring. Reopen with set-dependent non-nearest labels, not a different global cut height.

Replay wave 2 from repo root:
```sh
env OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 \
  bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -B -O Borsuk/agents/q9strad/check2.py
```
