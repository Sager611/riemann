# Result

**Certified:** [TABLE.md](TABLE.md) encloses both cosines and both angles at all 16 cut–height combinations, and on the three slabs at the base, the respective gates, and between them. Each cut angle is bracketed by adjacent hundredths of a degree.

**Certified from the supplied monotonicities:** Opposite corners give −0.05444451 < C < 0.35861912 on the full rectangle. The slab lower bounds for q_min are 4, 5, 6 at g=.27 and 5, 5, 6 at the respective gates.

**Certified independently of monotonicity:** A 4×4 rational grid gives −0.21978910 < C < 0.55265287 on the full rectangle, so −1<C<1.

Replay: `python3 Borsuk/agents/helpers/arctable/check.py --check`. The checker regenerates and compares the table.

Scope: the slab and corner bounds use the supplied monotonicities; the geometric claims in ANGLES.md were not audited.
