# Setup for the weighted rotation inequality

Used by [BALANCED.md](BALANCED.md) and [RATE.md](RATE.md); rechecked in [the review](review/R1_2027-01-02.md).

## Bodies, frames and weight

K⊂ℝ⁴ has constant width one, centred at its minimum-ball centre. For a unit direction u its unique support points are x(u), y(u)=x(−u)=x(u)−u. Indeed the supporting hyperplanes are distance one apart, as is the diameter, so any such pair differs by u; continuity follows by compactness. Put m(u)=(x(u)+y(u))/2. Jung gives circumradius R≤√(2/5), hence h(u)≥1−R>0.

Take a Haar regular-simplex frame of unit vectors p₁,…,p₅. In marked cell i write qⱼ=(pᵢ−pⱼ)/√(5/2) for j≠i. Its cone C is qⱼ·z≥0 for all j. A direction v witnesses a bad cell if x(v),y(v)∈C. Every diameter arises in this way. Let B count bad cells; w=clip(exp(20Σ h(pⱼ)+40 min h(pⱼ)−69),.05,20). The target W is E[wB]<E[w]. The reduction works for **any** nonnegative integrable frame weight. Spherical measures are probabilities; u below is uniform independent of the frame.

## Distances between two diameters

For unit directions u, v write d=|v−u|, a=m(v)−m(u). The cross distances give |a±(v+u)/2|≤1, hence |a|²+|a·(v+u)|≤d²/4. Thus |a|≤d/2 and

    2|a·u| ≤ d²/4−|a|²+d|a| ≤ d²/2.

In particular |x(v)−x(u)|≤|a|+d/2≤d, and similarly for y.
