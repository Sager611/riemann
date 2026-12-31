# 8 · Radial levels from a smooth point

**Proof for review.** For any boundary point p of a width-one body K and farthest q, set a=q−p. Write ℓ(v)=max{t≥0:p+tv∈K} for a unit vector v. Then every superlevel {ℓ≥t}, t>0, is spherically star-shaped from every such a. If ℓ(v)=t<1, every point strictly between v and a has length **strictly larger** than t.

Translate p to 0. Completeness gives K=⋂_{z∈K} B(z,1). Thus membership in the superlevel means

    v·z ≥ (t²+|z|²−1)/(2t)  for all z∈K.

Here a·z≥|z|²/2, which strictly exceeds the right side for t<1 by (1−t)(1+t−|z|²)/(2t). Also v·a≥t/2 by taking z=a. Every interior point on the shorter arc is αv+βa with 0<α,β<1 and α+β≥1. For a nonnegative right side the combination works by α+β≥1; for a negative side use α<1 and a·z≥0. For t<1 all inequalities become strict, uniformly by compactness, proving the claim.

Choose p a smooth point (convex functions are differentiable almost everywhere in local charts). Its unique inward normal a gives its unique farthest point q. Exactly the open hemisphere v·a>0 has positive lengths: an inward direction strictly inside the tangent half-space enters the interior, and the converse follows from v·a≥ℓ(v)/2. Length is continuous by compactness and strict convexity (all shorter positive lengths are interior). On each longitude from a to the equator it decreases strictly from 1 to 0. It follows that

    x ↦ (|x−p|, direction of the projection of x−p on a⊥)

gives a homeomorphism ∂K∖{p,q}→(0,1)×S². The inverse extends over the collapsed levels 0 and 1 by uniqueness of the extremes. Thus the distance sweep has **no interior bifurcations**, even for highly singular bodies.

**Obstruction to a naive sweep.** One can cap p in a fifth class and colour levels by four labels only if each uncapped level is four-colourable and neighbouring and distant levels can be coupled. Neither the topology of one level nor the absence of saddles supplies the coupling. E.g. even for a ball take p at a pole: antipodes on different levels force cross constraints absent from each separate level. Allowing an arbitrary homeomorphism of each level depending on t leaves a nontrivial problem; the lemma does not solve it.