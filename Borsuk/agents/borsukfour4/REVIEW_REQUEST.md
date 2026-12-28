# Review request: five parts for small radius in ℝ⁴

**Claims** (diameter 1, smallest ball of squared radius r, T = 0.9997 for all sets at once):
- **(A)** Every compact X ⊂ ℝ⁴ with 0.30922 ≤ r ≤ 0.314 is a union of five compact sets of diameter ≤ T. Any number of contacts.
- **(B)** The same for 0.30922 ≤ r ≤ 0.31675 if the centre is a convex combination with positive weights of four affinely independent contacts, or of three.

If accepted, then with the reviewed theorem for r ≤ 0.30922 all sets with r ≤ 0.314, and four contacts with r ≤ 0.31675, are settled on paper. Not in Lean as a whole.

**R2 repair done; full replay passed on 28 December ([R3](review/R3_2026-12-28.md)).** Claims unchanged. See [R2](review/R2_2026-12-28.md). The C++ piece is fully initialized, both checkers enforce norms even on unused points, and §4(b) uses 0.411. Fresh executables are pinned by SHA-256. Compilation with -Wall -Wextra -Wuninitialized -Werror and ASan/UBSan replay on original boxes 75, 76, 85 passed. The installed Apple clang has no MemorySanitizer. Five surviving certificates (75, 76, 85, 90, 92) were retained for reuse after SHA-256 comparisons.

**Proof:** [PROOF.md](PROOF.md). Computer parts: [check1.cpp](check1.cpp), [check2.rs](check2.rs), [cover_check.py](cover_check.py), [design_check.py](design_check.py). Lean, standard axioms: [Cells.lean](Cells.lean), log [lean.log](lean.log).

## Please check first

- [Review R1](review/R1_2026-12-28.md), especially §6 of the revised proof: signed interval reduction to a quadrant and Taylor evaluation for C++; independent Q54 Horner evaluation and four angle doublings for Rust. The enclosure tests include radii and √3. No transcendental library outputs decide acceptance.
- Check normal and point input bounds **before** arithmetic, opposite-normal margins, the sign-dependent lower bound for the Rust correction, exact distances at 3T² = 2.99820027 and the integer cone rejection before Cramer's rule. Rust's half-space threshold is eight grid units. Controls include extreme signed inputs and a contact shifted outside its enclosure.
- Lemma 2(c) now has the direct secant proof; the older exhaustive design computation is redundant. Only ordinary corners of the piece’s own type are included; mixed cut points containing that type are included as before.

1. **Choice of three contacts.** Lemma 1 (four contacts). Lemma 2 (five contacts): the random triples in (b) and (c) are probability distributions, the formula for E|q|², and the four ranges of t in the nonnegativity proof of (c).
2. **Lemma 3.** The hypothesis at pairs of corners implies the half-space inequality for all interpolated points.
3. **Lemma 5 (c).** The degree argument: (C4) makes z − σz a cycle, (C5) computes its class.
4. **Lemma 4** and the numbers in Lemma 5 (b): interpolation moves the contacts only in the harmless direction.
5. **Checkers against PROOF.md §3.** Both must test (C1)–(C5) for the box named in the file: pieces, cut points, all pairs of the 16 corners, all points of a colour in (C3), the box sizes.
6. **Coverage.** The four exclusion rules in cover_check.py are necessary conditions for the region 𝒯_A or 𝒯_B.

## Ways it could fail
- A contact triple outside the boxes: controls.py removes one box and raises both upper ends; the coverage check then fails.
- Checker controls now include an overlong used record and a deliberately unused overlong cut record with in-range components. Both programs must specifically reject the point norm. Receipt controls corrupt exit status, executable digest and both certificate digests.
- The generator (gen/, seeds.bin) is not trusted and need not be read.

## Replay
Commands in PROOF.md §10. Use [run.sh](run.sh) in a clean workspace for independent regeneration; use `./run.sh --resume` only for an existing pinned build. [collect.py](collect.py) requires all 1,233 receipts with matching checker and input hashes, both successful exits and the correct box endpoints. It rehashes raw and packed data only for retained indices: multiples of 25 and the 20 smallest common-unit margins. Other certificates are discarded after receipt publication. Only PASS in work/r2/VERDICT after automatic collection is a complete numerical replay. [cert.log](cert.log) is a snapshot. See [controls](logs/controls.log).
