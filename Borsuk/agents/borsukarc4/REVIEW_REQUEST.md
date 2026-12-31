# Endpoint affine classifiers and stresses — review request

**Decision.** Test the global circle-cover criterion for E5. Do not treat local stress solutions as rule obstructions. All 38 registered 16,384-site samples pass with four offsets and a common phase; worst ratio ≤.94722327. This is a finite result only.

The [earlier review](review/R1_2026-12-30.md) covers the failure of the adjacent-arc rule C, not the new extension. Please check:

1. [COMPLETIONS.md](COMPLETIONS.md): core integrity and integer compatibility of all eight completions, lower bounds, free labels and support fits. Verify against the original exact C seeds and check that all regression cases pass before accepting a new rule.
2. [E.md](E.md), [REDUCED.md](REDUCED.md): analytic affine scores on the six rings, discrete frame choices, 38 controls including the 8 new fills and the [earlier 30](../borsukcomplete4/PROOF.md). Check exact integer scoring and arithmetic of seed-error margins; verify completeness of the archived table independently of the search.
3. [STRESS.md](STRESS.md): the fixed-normal alternative, the replacement margin for locally constant diameters, the first-order **necessary** system, the balanced positive example that is not a counterexample, and the difference-constraint test over the whole circle. In particular test whether an unjustified interchange of phase and witness set, or of active-branch quantifiers, has slipped in.

Reproduction: follow the two finite replay sections above, then `python3 -B -O stress.py`. Numerical fitting is optional. Verify the packet with `shasum -a 256 -c SHA256SUMS`. There is no proof of the adaptive affine rule on arbitrary complete sets.
