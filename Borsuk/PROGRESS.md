Read the row of a dimension n: its link opens the proof or disproof once that dimension is settled, and its current status until then.

| Dimension | Borsuk's conjecture in ℝⁿ (n + 1 parts) |
|---|---|
| n = 4 | [open — status](dims/n4.md) |
| n = 5 | [open — status](dims/n5.md) |
| n = 6 | [open — status](dims/n6.md) |
| n = 7 | [open — status](dims/n7.md) |
| n = 8 | [open — status](dims/n8.md) |

## Changelog

| Timestamp (UTC) | Change |
|---|---|
| 2026-11-29 11:43 | Created; goal extended from n = 4 to n ∈ {4, 5, 6, 7, 8} (Adrian); each settled dimension needs a Lean-checked proof or disproof |
| 2026-11-29 13:54 | n = 5–8 status pages: Tolmachev bounds; n = 8 lead ℂP² projectors (R044) |
| 2026-11-29 15:04 | Rule (Adrian): no approach is dead without a proof; unproven dead ends reopened in all dimensions ([barriers](NOGO.md)) |
| 2026-11-29 16:12 | n = 8: the ℂP² lead is closed by proof — ℂP² ⊂ ℝ⁸ splits into 9 parts of diameter < √2 (certified, [R045](rounds/R045.md)); n = 8 stays open |
| 2026-11-29 16:58 | n = 4: finite sets on a sphere of radius diam/√2 split into 4 parts (Lemma N′, [R046](rounds/R046.md)); n = 5–8: the 90° class opened as an exact, Lean-checkable route |
| 2026-11-29 18:50 | n = 4–8: spherical sets lift to non-obtuse sets one dimension up; Weyl-orbit sweeps in ℝ⁵, ℝ⁶ find no counterexample; four 120° H4 thresholds in long SAT runs ([R047](rounds/R047.md)) |
| 2026-11-29 19:46 | n = 4: no subset of any single Weyl orbit in ℝ⁴ is a counterexample (all thresholds resolved, [R048](rounds/R048.md)) |
| 2026-11-29 21:43 | n = 4: lattice subsets of ℤ⁴, D4 (squared diameter ≤ 40) and A4 (≤ 24) are not counterexamples ([R049](rounds/R049.md)) |
| 2026-11-29 22:40 | n = 5–8: no Jordan-algebra projector set (OpenAI-type) is a counterexample below dimension 9; n = 4: orbit unions and A4 lattice (squared diameter ≤ 32) give none ([R050](rounds/R050.md)) |
| 2026-11-29 23:58 | n = 4: finite subsets of a sphere split into 5 parts whenever the diametral angle is ≤ 90° or ≥ 131.81° ([R051](rounds/R051.md)) |
| 2026-11-30 02:31 | n = 5, 6: lattice subsets of ℤ⁵ (squared diameter ≤ 13), D5 (≤ 12), ℤ⁶ (≤ 7) are not counterexamples ([R053](rounds/R053.md)) |
| 2026-11-30 03:48 | n = 4, 5: 259 strongly self-dual point sets generated numerically, none needs more than n + 1 parts; n = 4: finite subsets of a sphere whose diameter graph contains 4 mutually diametral points split into 5 parts ([R054](rounds/R054.md)) |
| 2026-11-30 06:09 | n = 4: 11 more unions of two H4 orbits are not counterexamples (43 of 45 hard cases now closed); n = 5, 6, 7: all 150 tested Weyl-orbit thresholds are not counterexamples, n = 8: 22 of 27 ([R055](rounds/R055.md)) |
| 2026-11-30 06:20 | n = 4 (finite subsets of spheres, via 5-dimensional orthogonality graphs): a minimal set needing 6 parts cannot have a diametral triangle with a 90° gap in its neighbourhood directions ([R056](rounds/R056.md)) |
| 2026-11-30 07:04 | n = 4 (spherical sets via 5-dimensional orthogonality graphs): 8 more pools with a diametral triangle are not counterexamples; n = 8: the largest orbit and lattice cases remain undecided, the solver does not converge with 9 colours ([R057](rounds/R057.md)) |
| 2026-11-30 07:59 | n = 4: all unions of two H4 orbits and all A4 lattice subsets up to squared diameter 40 are not counterexamples (new branch-and-bound solver) ([R058](rounds/R058.md)) |
| 2026-11-30 10:25 | n = 5: no subset of the integer lattice ℤ⁵ with squared diameter ≤ 16 is a counterexample; n = 4: new family of quasicrystal point sets (icosians), the first window (241 points) has no counterexample ([R059](rounds/R059.md)) |
| 2026-11-30 12:13 | n = 5, 6: lattice subsets of D5 (squared diameter ≤ 16) and D6 (≤ 8) are not counterexamples; n = 8: first hard orbit case closed; n = 4: second icosian window (961 points) has no counterexample ([R060](rounds/R060.md)) |
| 2026-11-30 15:23 | n = 8: the hard symmetric cases (two Weyl orbits, the E8 roots at 90° and 120°, the second E8 shell at 138.6°, small E8 lattice subsets) are not counterexamples; n = 6: D6 lattice subsets up to squared diameter 10 are not ([R061](rounds/R061.md)) |
| 2026-11-30 21:52 | n = 4: four quasicrystal (icosian) point sets with 241 to 1,561 points contain no counterexample; n = 6: integer-lattice subsets up to squared diameter 9 are not counterexamples ([R062](rounds/R062.md)) |
| 2026-11-30 23:47 | n = 4: integer-lattice subsets of ℤ⁴ and D4 up to squared diameter 50 and A4 up to 44 are not counterexamples, nor is a fifth icosian point set; n = 6: ℤ⁶ up to 10 ([R063](rounds/R063.md)) |
| 2026-12-01 05:53 | n = 4: A4 lattice subsets up to squared diameter 50 and a sixth icosian point set contain no counterexample ([R064](rounds/R064.md)) |
| 2026-12-01 11:09 | n = 4: three octagonal quasicrystal point sets (417–809 points) contain no counterexample ([R065](rounds/R065.md)) |
| 2026-12-01 17:38 | Searches now run in parallel on AWS (computations only). n = 4: four octagonal and one icosian point set (753–2,601 points) and lattice subsets of ℤ⁴, D4 (squared diameter ≤ 70) and A4 (≤ 60) contain no counterexample; n = 5–8: unions of two signed-permutation orbits contain none so far ([R066](rounds/R066.md)) |
| 2026-12-01 19:06 | n = 8: no set containing ℂP² (with the same diameter) is a counterexample — the ball hull of ℂP² has constant width and inherits its 9-partition (proof); n = 5, 6: unions of two signed-permutation orbits contain no counterexample (all 356 cases); solver now uses symmetry ([R067](rounds/R067.md)) |
| 2026-12-01 20:37 | Methodology review every 4 h; searches no longer enlarged without a reason. n = 4: numerically, five "nearest contact" cells split every set whose enclosing ball is large (squared radius ≥ 0.383) into 5 parts, sharp threshold, proof pending; n = 7: unions of two signed-permutation orbits contain no counterexample (all 178 cases) ([R068](rounds/R068.md)) |
| 2026-12-01 21:42 | Lean check of a "cannot be split" claim now runs end to end (exact points → SAT proof → Lean with Mathlib's Euclidean diameter), tested on a small example. n = 4: weighted nearest-contact cells work down to squared radius 0.38, no such rule below 3/8. n = 4–8: the standard highly chromatic graphs (Kneser, Schrijver) fit only one dimension too high to be counterexamples ([R069](rounds/R069.md)) |
| 2026-12-01 23:22 | Seven agents now search in parallel. Proved: in every dimension 3–8, a set containing n + 1 mutually diametral points splits into n + 1 parts (dimension 8 is exactly the borderline); n = 4: sets on a sphere split whenever the diametral angle is below 110.15°; all dimensions: index-type topological bounds and spectral bounds can never show more than n + 1 parts (corrected after audit: OpenAI's ℝ⁹ example gets its extra part from an equality case, which stays possible) ([R070](rounds/R070.md)) |
| 2026-12-02 00:49 | n = 4: proved with computer help — every set of diameter 1 whose smallest enclosing ball is large (squared radius ≥ 0.3914, certified also from 0.386) splits into 5 parts, where earlier proofs needed 6; first Lean-checked partial result (sets containing 5 mutually diametral points split); still open: squared radius between 0.3 and about 0.384 ([R071](rounds/R071.md)) |
| 2026-12-02 01:19 | n = 4: checked in Lean that the conjecture in ℝ⁴ now hinges on one band — sets of diameter 1 whose smallest enclosing ball has squared radius between 0.3 and 0.38305; below 0.3 is Lean-proved, above 0.38305 is certified by computer (Lean check in progress) ([R072](rounds/R072.md)) |
| 2026-12-02 04:00 | n = 4: the open band keeps shrinking — certified splits when the circumcentre is held by four contacts and the squared radius is ≥ 0.369, or by five contacts and ≥ 0.3795; still open: squared radius from 0.3 up to about 0.37 depending on the number of contacts ([R075](rounds/R075.md)) |
| 2026-12-02 05:33 | n = 4: the large-radius theorem (squared radius ≥ 0.38305, contact cells) is now proved in Lean, and Lean proves that the conjecture in ℝ⁴ is equivalent to the middle band; one candidate for a counterexample (the 17-point Paley graph) is under test ([R076](rounds/R076.md)) |
| 2026-12-02 07:36 | n = 4: the four-contact theorem is now also proved in Lean; the 17-point Paley graph is proved not to be a diameter graph in ℝ⁴, so the strongest counting candidate for a counterexample is gone; the remaining band shrinks further at its edges ([R077](rounds/R077.md)) |
| 2026-12-02 08:24 | n = 4: Lean now proves the conjecture in ℝ⁴ equivalent to the band 0.3 ≤ r < 0.3795; a new reduction in every dimension (constant-width bodies split iff the closures of their singular sets do); counting-type counterexamples in ℝ⁴ must contain a unit regular tetrahedron; n = 5: the strongest counting candidate is excluded ([R078](rounds/R078.md)) |
| 2026-12-02 09:56 | n = 4: Lean proves the conjecture in ℝ⁴ equivalent to three explicit open statements (three, four or five contact points), with no other hypotheses; a natural rule for the three-contact case is refuted exactly ([R079](rounds/R079.md)) |
| 2026-12-02 12:26 | n = 5–8: the Paley counting mechanism is excluded in every target dimension; n = 4: any three-contact rule needs parts of diameter ≥ 0.9028, light five-contact cases reduce to the three- and four-contact cases ([R080](rounds/R080.md)) |
| 2026-12-02 13:02 | n = 4: Lean reduces each remaining statement to a finite statement with a uniform margin; fixed partitions fail at the symmetric four-contact case ([R081](rounds/R081.md)) |
| 2026-12-02 16:23 | n = 5–8: the equality-case topological route (the 11-part mechanism of ℝ⁹) has no analogue in ℝ⁵–ℝ⁸; n = 4: five contacts with 3/8 < r < 0.3795 almost certified ([R082](rounds/R082.md)) |
| 2026-12-02 18:41 | n = 5–8: colour-forcing gadgets exist but only force triples, and their compositions reduce to problems as hard as n = 4 (parked); n = 4: a random-rotation union bound is the unifying proof route ([R083](rounds/R083.md)) |
| 2026-12-02 19:33 | n = 4: every five-contact configuration with r ≥ 3/8 now splits (exact certificates, reviewed); Lean formalization under way ([R084](rounds/R084.md)) |
| 2026-12-02 21:03 | n = 4: every set with r ≤ 0.301 now splits by one rotated simplex fan (explicit margin); the route to r = 1/3 needs a global counting inequality ([R085](rounds/R085.md)) |
| 2026-12-02 22:32 | n = 4: Lean closes the five-contact band 3/8 ≤ r < 0.3795; Borsuk(4) in Lean is now equivalent to the three-contact case (r ≤ 1/3), the four-contact case (r < 0.369) and the five-contact case (r < 3/8) ([R087](rounds/R087.md)) |
| 2026-12-02 23:17 | n = 8: the smallest natural non-topological 10-chromatic candidate (C7[K4]) is proved impossible in ℝ⁸; n = 4: new barriers (margins ≤ 12 % for four contacts; capacity-only union bounds insufficient at the crux) ([R088](rounds/R088.md)) |
| 2026-12-03 06:28 | n = 4: Lean closes four-contact sets with r ≥ 0.365; Borsuk(4) in Lean ⟺ three contacts (r ≤ 1/3) ∧ four contacts (r < 0.365) ∧ five contacts (r < 3/8) ([R092](rounds/R092.md)) |
| 2026-12-03 18:24 | n = 4: every set with r ≤ 0.3042 splits (layer theorem); the current union-bound method provably cannot pass r ≈ 0.31 ([R096](rounds/R096.md)) |
| 2026-12-03 22:09 | End of the 48 h parallel-agent window: no dimension settled; n = 4 reduced in Lean to three explicit statements with open bands (0.3042, 1/3], (0.3042, 0.365), (0.3042, 0.3745) on paper; n = 5–8 parked with mechanism-level barriers ([R097](rounds/R097.md)) |
| 2026-12-04 11:42 | All five dimensions are now the objective on equal footing: each of n = 5–8 has its own ledger section (proof rows, barriers, leads). New agents: n = 8 near-Jung row (the regular 8-simplex is exactly critical: a disproof lead), the proof frame by contact rows for n = 5–8, and its Lean frame ([R098](rounds/R098.md)) |
| 2026-12-04 12:19 | Each dimension now has its own owner and attack. n = 4: Open3 patch extension and a coupled union bound. n = 5: three contacts at r = 1/3. n = 6: realising an 8-critical graph in ℝ⁶. n = 7: degenerations of the contact rows. n = 8: sets containing a regular 7-simplex on both sides of its hyperplane. Plus a Lean frame for n = 5–8 ([R099](rounds/R099.md)) |
| 2026-12-04 12:35 | n = 5–8: proved that central cones split every set of small circumradius (r < r₀(n)) and that sets near Jung equality split. Lean now reduces each of n = 5–8 to explicit rows by contact number, as for n = 4 (statement review pending). n = 4, Open5: two exact barriers for the list-colouring rule SEP ([R100](rounds/R100.md)) |
