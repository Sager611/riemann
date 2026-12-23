# Working notes · phase choice for three contacts, r = 1/3

Units: scaled by √3, so the ball has radius 1 and a unit pair has squared distance 3. x = (u, b), B = |b|, δ = 1 − |x|². φ is the transverse angle of a pair; S-chord = unit pair with a common mark, slack λ = φ − 120°.

**Labels.** Everything in §2–§5 is **numerical**: least-squares minimisation from random starts. "Violation v" is the best residual found (squared distance, unit pair = 3); v < 1e-6 is read as feasible. A positive v is not a proof of infeasibility. One such value was already wrong: five cuts 72° apart gave 3.9e-2 for the Low-only rule (q11), and structured starts then found a solution at 7e-9 (q24).

## 1. Exact datum: done with six patch sites (proved)
[DATUM.md](DATUM.md): common phases in [109.47°, 130.53°] fail for every switch mark, phase −60° passes. The planned eight sites were not needed. It is a failure of some phases only.

## 2. All-phase searches at r = 1/3
Decision asked: does some compatible limit fail at every common phase? **None found, for any rule tried.** Free phases per mark were not needed, so they were not searched.

| Rule (common fan) | Cuts that can all fail | First cuts with v > 0 |
|---|---|---|
| Three 120° sectors, own = the bad one, no returns, no switches (q22) | 4 residues | 5: 3.1e-3; 6: 2.3e-2; 8: 7.4e-2 |
| Returns with half split, one edge per cut (q4) | 6 | 7: 1.1e-2; 12: 7.5e-2 |
| Low-side returns only (q24) | 5 | 6: 5.0e-2 |
| Free sector lengths, active points (q21) | 3 | 4: 3.0e-2; 8: 1.0e-1; 12: 1.4e-1 |
| Free sector lengths, B ≥ 1/2 only (q21) | 4 | 6: 1.1e-2; 12: 8.1e-2 |
| Directional returns, starts s and s + 180° (q12, q12m) | none with a 1° margin | 9.3e-3 to 4.1e-2 |

The last row has margin zero: two equilateral triangles on the owner ties, at any relative rotation in [120°, 240°], fail both starts exactly at slot seams.

Dropping the marks, or the contact constraints, makes 8 and 12 cuts feasible again (q21). Both are essential.

## 3. Geometry tables (geo, geo2; sampled boundaries)
- Smallest angle of a unit pair of non-contacts: above 90° for every B sampled, 93.0° for B ≥ 1/2.
- Same-mark unit pairs need B ≥ 1/2 at both ends, and B = 1/2 forces a partner with B = 1.

## 4. Certificate attempts

| Attempt | Outcome | Reason |
|---|---|---|
| One canonical phase: farthest point, or best sum of three widths (q5, q8, q15, q16) | failed | a failing configuration was found at every offset tried |
| Two phases, bounded certificate (q11, q18, q34, q35) | failed | relaxing the return path to its first and last segments is feasible |
| Extremal arc plus one cut (q23); types of the S-chord (q26) | failed | feasible at every offset |
| Half circle with the two nearest contacts (q30, q31) | failed | long chords, φ near 180°, fail nine cuts at once |
| Linear functional of the support function (q40) | failed on the grid used | the optimum is the trivial direction: a mixture of failures is a legal average |
| First-order moment relaxation (q41) | too weak | 8 cuts, windows ±2°, cells ±0.05: relaxed system solvable |

## 5. Pilot for the clique search (pilot.py, Monte Carlo cell counts, numerical)
Boxes of side h in (a₀, a₁), 2h in δ, max(1°, 60h°) in the bearing. One bad-pair domain, reserve arc 120°, B ≥ 1/2. "Width" is the median interval width of 3 − |x − x′|² over live cells; it must fall below the violation to be excluded (0.03 to 0.13).

| h | width | depth 1: live cells | depth 2: share kept, offset 75° / 180° | depth 3: share kept |
|---|---|---|---|---|
| 0.100 | 2.14 | 1.2e5 | 1.00 / 1.00 | 1.000 |
| 0.070 | 1.42 | 5.4e5 | 1.00 / 1.00 | 0.999 |
| 0.050 | 0.99 | 1.9e6 | 0.97 / 0.94 | 0.920 |
| 0.035 | 0.72 | 1.1e7 | 0.83 / 0.69 | 0.561 |

At h = 0.05 depth 2 already has about 3e12 cell pairs, so the stop trigger (1e8) is exceeded before pruning starts. The width scales like 20h, so a width of 0.1 needs h ≈ 0.005, about 1e11 cells or more at depth 1 (extrapolated). **Decision: plain interval propagation is out; the domain must be shrunk by a lemma first.**

## 6. After the pilot: averages instead of cliques
- **Proved on paper** (REDUCTION.md §6–7): a set that cannot be split has mean displacement at most 360° for one monotone circle map, at any multiplicity; the two chord families separate.
- **Numerical**: the mean found is never below 375°. Rules that need more structure (radius gate, partners) give surpluses of 7° to 40°.
- **Failed**: two failing paths can start at any difference between 5° and 180° (q65), so no two-path gap lemma exists. Eight or more phases are needed for a finite pattern (q66: five equally spaced phases can fail together).
- **Failed**: on points of the sphere alone the margins are larger (0.16 at 12 cuts), but that is a subclass.
- The search missed a known minimum at least once (six phases on the prism, true value 0, found 9.3), so all minima here are upper bounds only.

- **Last attempt**: phases s and s + 60° can fail together. The solutions use points inside the ball (δ about 0.15), whose depth lets the horizontal types disagree at 135°. The radius gate does not remove them.

## 7. What this suggests
At r = 1/3 the simplest rules already seem to pass with room to spare, but every local or pairwise version of the statement is false. What is left is the averaged inequality (★) of REDUCTION.md §7. The two natural next tries: a type-sensitive (second-order) positive-definite kernel for the path family, since linear functionals fail on mixtures; or a sharp proof of M(S) ≥ 150° together with M(E) > 210°.
