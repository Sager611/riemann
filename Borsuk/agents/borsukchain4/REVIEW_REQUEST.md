# Review request: exact single-edge angles, not the band theorem

Statement and proof: [ANGLES.md](ANGLES.md), [rational cuts](../helpers/arctable/TABLE.md), [checker](../helpers/arctable/check.py).

For diameter-one inputs in the three-contact geometry, .322≤r≤1/3 and .27≤g≤.30, the infima over all admissible triangles and eligible long pairs (distance >.9999) are exactly φ and ψ as given there, respectively without and with a common nearest contact. The two-maximal-gap extreme realizes both limits separately. No joint attainability claimed.

Please audit the negative-ray argument, the switch at θ=0, derivative signs for negative C, unique-owner perturbations and monotonicities. For the implications also inspect [mixed certificate](../helpers/arclow/PROOF.md) and [winding formulation](PROOF.md#winding-formulation-proved-reduction). The analytic estimate supersedes the earlier numerical and looser box bounds, not prior work on active angles.

Replay: python3 -B -O ../helpers/arctable/check.py --check from this directory. No optimisation output is trusted. The winding lower count is not an upper cutoff and no universal .9999 colouring follows yet.

## Additional claim for audit: obstruction to the sector shortcut

[FINITE.md §R](FINITE.md#r-two-bad-sectors-per-residue) defines the sufficient inequality, [STRESS.md](STRESS.md) proves **Rₙ=1 for all n** using a single 48-site witness plus contacts. Replay: `python3 -B -O ../helpers/arcunit/check.py`. Check the midpoint normalization, interval containment, assignment for k=0,1 and the direction of implication. This is a counterexample to Rₙ≤.9999, **not** to C. Run `python3 -B -O ../helpers/arcunitqa/check.py` for the direct owner check.

## Variants

[VARIANTS.md](VARIANTS.md): check the descending gate test for full finite C, the separate-gate witnesses, the .37 reduction and exact 15-site obstruction, distinguish the five- and six-colour cases. For E5 inspect the one-row exchange lemma, common-phase projection tests and sign conventions; replay [fixed triples](../helpers/arc3row/RESULT.md) and [014](../helpers/arc014/RESULT.md) at ε=0, [hybrids](../helpers/arcexact/RESULT.md). These limit restricted proof strategies and do not settle the full band.

