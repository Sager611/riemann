# Adaptive adjacent arcs fail at .9485 — proof for review

Use diameter √3, transverse plane coordinate b, and unit contact triangle p₀,p₁,p₂ in the complementary plane. Thus pᵢ·pⱼ=−1/2 for i≠j. Write [a,r;θ]=(a,r(cos θ,sin θ)), angles in degrees. The [adaptive rule C](../borsukcomplete4/RULES.md#2-finite-inequality-system-for-c-at-9485) uses **three arbitrary** positive gates gᵢ. A point belongs to its nearest-contact class i unless |b|≥gᵢ and its bearing is in one of two adjacent free arcs, in which case that arc determines the colour. Call a pair long if its squared distance is greater than 3(.9485)²=2.69895675.

## The rings

Use the following planar centres and transverse radii. All decimals are exact. Put ε=.0001.

|Symbol|Centre|Radius|Unique nearest|
|---|---|---:|---:|
|Hᵢ (i=0,1)|−.5p₂+εpᵢ|.8659|i|
|Lᵢ (i=0,1)|−.68p₁₋ᵢ+εpᵢ|.42|i|
|A|.834p₀|.42|0|
|M|−.64p₁+εp₀|.55|0|

Along with the three contacts use the following sites (duplicate sites need be included only once).

1. For i=0,1 use Hᵢ at 72k and Lᵢ at 72k+180 for 0≤k<5.
2. At 20j for 0≤j<18 use A at even j and L₁ at odd j.
3. At 20j for 0≤j<18 use H₀ at even j and M at odd j.

## Why no parameters can work

1. **Both gates are forced.** In each pentagon of Hᵢ sites the diagonals are long. If gᵢ>.42 all five Lᵢ sites keep colour i. Each Hᵢ has a long pair with its opposite Lᵢ, so all five Hᵢ must go to the two free colours. The diagonals form an odd cycle, impossible. Hence g₀,g₁≤.42. No constraint on g₂ is needed.
2. **Short reserved blocks.** At every one of the 18 bearings the site in list 2 is now eligible. Each free arc contains at most five consecutive bearings, since six contain an A,L₁ pair 100° apart, which is long.
3. **Short complement.** The complement of two adjacent arcs is one circular interval, including under the prescribed endpoint convention. Any eight consecutive bearings contain H₀,M at separation 140°, long and both of nearest class 0, so at most seven bearings can be left outside the arcs. But 5+5+7<18.

The proof works without the <180° width cap. It does not depend on tie-breaking or on a grid approximation of the gates, phase, or angular lengths.

## Metric checks

Perturbations ε break all planar ties toward the indicated contact. All norms are ≤1 by |a|≤|a_unshifted|+ε. For compatibility of any two rows, even at arbitrary bearings, bound by |a−a′|²+(r+r′)². This is rational by the contact Gram matrix. Include the contacts as three more rows of radius zero.

The four kinds of long pair use cos 180°=−1, cos 144°<−.809, cos 100°<−.173, cos 140°<−.766. For example cos 144°=−(1+√5)/4, sin 10°> .173 and cos 40°>.766 by the alternating Taylor bounds through the cubic and sixth-order terms, respectively (3.14159<π<3.14160). The rational checks are listed in [check.py](check.py).

Scaling by 1/√3 gives a unit diameter example. The average squared distance of the three contacts to a proposed centre z before scaling is 1+|z|², so the minimum radius is exactly 1 and the centre unique. All other sites are strictly inside this ball. This refutes the proposed rule, **not** five-colourability. The finite obstruction persists in a diameter-√3 completion with this same supporting triangle by first adjoining the concentric ball of radius √3−1. It is not a counterexample to any scheme allowing a different contact frame in the completion.

## Repair 1 also fails: a gate per contact per arc

Repeat list 1 at **36**k instead of 72k, 0≤k<10. Allow each free arc to use its own thresholds gᵢⱼ. For each fixed i both arcs must take at least one Hᵢ: otherwise an odd pentagon in the decagon must use just one free colour and contact i. Thus both gᵢⱼ≤.8659. Each of the two arcs and the complement contains at most four consecutive decagon sites, since five contain a diagonal at 144°. Consequently both arcs together cover a block of m≥6 and m≤8 decagon bearings. Index them cyclically from 0, starting at the first bearing of the first arc. The uncovered indices m,…,9 have antipodes m−5,…,4. The first of those lies in the first arc since the second has size ≤4; the last lies in the second since the first has size ≤4. Each uncovered Hᵢ must have its opposite Lᵢ reserved. Hence both arc-specific gᵢⱼ≤.42. Lists 2 and 3 give the same 5+5+7 contradiction.


## Free upper on the obstruction itself

The entire six-ring family (every bearing, not just the samples) has a free partition of ratio ≤√3/2. Keep P₂,L₀,L₁,M in one part. Divide both H rings into the same four 90° sectors. Put P₀ and all of A with one sector, P₁ with another. Distances within a sector have square ≤2(.8659)²+3ε²; A to H has square at most .834²+.5²−.834/2+(.42+.8659)²+.001 < 2.25. For the common P₂ part the largest cross-row bound between unshifted L and M is .68²+.64²+.68·.64+(.42+.55)²=2.2481, increasing by <.001 under the shifts; the remaining within-part bounds are smaller. Thus the counterexamples without completion are not intrinsically hard at .9485.

