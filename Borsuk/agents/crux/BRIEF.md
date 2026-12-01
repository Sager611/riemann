# Brief crux — n = 4, the band r ∈ [0.3, 0.384]

## Setting
- As in Borsuk/agents/p7cert/BRIEF.md: K ⊂ ℝ⁴, diam 1, circumball B(0, √r), contacts p_1..p_m with positive weights.
- Only these ranges are handled:
  - r < 3/10: five central simplex cones work, because their cells have diameter √(10r/3) < 1;
  - r ≥ 0.384: contact cells work (numerical, P7);
- **Number of contacts:** m = 3 is possible when r ≤ 1/3, m = 4 when r ≤ 3/8, m = 5 (possibly near-degenerate) otherwise.
- **Contact cells and power cells fail for r ≤ 3/8:** the adversary drives a weight to 0 (worst value 2√r, R069).

## Earlier work on the 3-contact crux
Rounds R007–R042; notes/p14_design.md – p17_tree_soundness.md; code rlib.py, cert4.c, p5_cert.py.
- **Upper bounds (fixed partitions):** the best fixed 5-partitions of the outer bodies H(u)/Ω₃ reach about 1.028 (power diagrams), and the central simplex fan 1.029.
- **Lower bounds:** β₅ ≥ 0.985 and ≥ 0.990, exact points, DRAT.
- **K-dependent attempts:** X-dependent fans need about 10 exact pins; the rigorous trees did not converge.
- **Status:** parked in NOGO with triggers.

## Goal
Find the obstruction or the rule for the band. Either:
- **(i) A rule.** A 5-partition rule for a sub-band (e.g. m = 5 with r ∈ [0.36, 0.384], or the m = 4 regime) that survives adversarial testing. The rule may depend on K beyond the contacts: extreme points in the missing direction, secondary contacts, the widest direction. The adversary must then realise those features inside a diameter-1 set, so add them as points with all pairwise distances ≤ 1.
- **(ii) An exact barrier.** A finite configuration family that defeats a whole class of rules, for example a point set inside an outer body Ω₃(T) of an admissible triangle T with β₅ > 1 certified by DRAT. That would show fixed partitions of the 3-contact outer body cannot work, and would sharpen what a 5-part proof must use.

## Method
- Extend Borsuk/code/p7_adv.py: rule parameters versus adversary (configuration, extra points, pair), as a min–max loop.
- Keep each experiment small and discriminating. Record every tested rule class and the adversary's best counterexample (values, structure) in notes.
