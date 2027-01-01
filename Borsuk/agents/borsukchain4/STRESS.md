# Rₙ breaks even for all phases (certificate, pending review)

For [the finite inequality](FINITE.md#r-two-bad-sectors-per-residue), the sharp **full-band** worst case is
> **Rₙ=1,   T−Rₙ=−.0001**  for every n≥1 and every choice of residues.

It occurs already at r=.322, with the two-maximal-gap extreme triangle and g=.300. This defeats the proposed inequality, **not** rule C. In fact the [direct owner check](../helpers/arcunitqa/check.py) encloses all 409 same-owner distances among the 51 points below T, both before and after normalization. Choose the two free arcs in a gap in the finite set of bearings: all points can stay with their owners.

## Single simultaneous witness

Use [48 sites](../helpers/arcunit/witness.json), two per row pair, in (x,y,h,θ°) notation. The coordinates stored are **preimages**. For each pair X,Y set M=(X+Y)/2, d=|X−Y|, and use M±(X−Y)/(2d) instead. All 24 designated lengths now equal 1. Add three planar contacts at bearings 0,A,2A, with A=acos(1−1/(2r)); two sides have length 1 and the third squared length is 4r sin²A≤1. Since all three gaps are <180°, the origin is in their convex hull and the ball is minimal.

[Replay](../helpers/arcunit/check.py) checks, before normalization, with p=1.2·10⁻⁷ and δ=10⁻¹²:

* h>.300+p, norm²<r−p, |d−1|<2δ, every non-designated site-site and site-contact distance <1−p.
* For lifted successive bearings aᵢ,bᵢ and w=120.04: p<bᵢ−aᵢ<w−p, aᵢ₊₁>aᵢ+p, b₁<w−p, a₂₄>240+p, bᵢ₊₁<w+aᵢ−p.

Each site moves by <δ. Heights change by <δ, squared norms by ≤1.2δ+δ², and distances by ≤2δ. The change in transverse bearing is at most asin(δ/.3) radians by the tangent bound, hence <400δ degrees. Thus after normalization all constraints still hold with positive slack (except the intended unit equalities). In particular the intervals (bᵢ−w,aᵢ) overlap successively and cover [0,240]. Every start s in that range has an eligible unit pair **strictly** inside its w-window. Apply this at s=t and s=t+120 for every t∈[0,120]. This gives omission k=2 throughout. The finite optimization allows repetition: one physical pair can witness several indices. Since no length can exceed 1, the claim follows.

## Stress tests

Independent searches, 8 restarts per fixed cell and 12 per variable cell, at n=4,6,8,12:

* [Extreme](../helpers/arcrext/RESULT.md) and [equilateral](../helpers/arcreq/RESULT.md): r=.322, .3277, .331, 1/3; both safe gates tested at each interior cut.
* [Variable](../helpers/arcrvar/RESULT.md): r and the two independent gaps free on each of the three slabs. These are local searches, not enclosure of a continuum.

[Exact recheck](../helpers/arcrcheck/CERTIFICATE.md) of all 60 winners gives designated lengths >.999998 in each cell. The 24-pair construction above makes these numerical pilots unnecessary for the worst-case claim. An [earlier unsaturated example](../helpers/arcrcover/RESULT.md) has [an explicit successful colouring](../helpers/arcrule/RESULT.md); an obstruction to contiguous free windows does not imply a same-owner suffix obstruction.

At the other endpoint r=1/3 and g=.285 a separate [32-pair witness](../helpers/arcunitend/RESULT.md) gives Rₙ≥.999868411 for every n by the same midpoint construction with target length .999868411 instead of 1. This alone rules out a .005 margin even on that endpoint. At this endpoint the four tested uniform meshes already have stronger bounds >.999998, but saturation for all residues is not established there. Replay [check.py](../helpers/arcunitend/check.py) with assertions enabled.


## Stability in the contact triangle

The unit result persists under admissible changes of r by at most 10⁻⁹ and of the two larger gaps from the original A by at most 10⁻⁸ radians each. Keep all normalized sites fixed. Rotate the first contact to the old first bearing. Each contact moves by at most 10⁻⁹/(2√.322)+2·10⁻⁸/√3 < 1.3·10⁻⁸, smaller than the site-contact slack. The ball can only enlarge and the gate remains .300. The unit edges still supply diameter one. This gives many maximizers, not uniqueness.

A separate [dense pilot](../helpers/arcrdense/RESULT.md) could not start under its resource limit. No claim uses it.

