# What is left for four contacts: 0.31675 < r < 0.3641

Everything on this page is **numerical** unless marked. T is the least part diameter found for a fixed partition of the outer body Ω (four contact balls and the ball of radius √r).

## Map
| Shape (six contact angles) | r = 0.309 | 0.32 | 1/3 | 0.347 | 0.357 | 0.363 |
|---|---|---|---|---|---|---|
| regular (109.5° six times) | 0.984 | 0.991 | 1.007 | 1.008 | ≈ 1.000 | 0.99 |
| two opposite short edges, four at the maximum | 0.982 | 0.991 | 1.004 | 1.005 | 1.004 | – |
| one short edge, five at the maximum | – | – | – | 1.000 | 1.000 | 0.995 |
| eleven random shapes | – | 0.990–0.995 | – | – | – | – |

The regular values for r ≥ 1/3 and the short-edge values at 0.363 are from the earlier search with polyhedral parts ([GAPS.md](../t4dep/GAPS.md)); general cell partitions found here do not beat them. With general cells every shape tried has T ≥ 1 between r ≈ 0.33 and 0.355. So a partition that depends only on the contacts does not close the middle.

With only the three heaviest contact balls, as in PROOF.md, T reaches 1 near r = 0.32, first at two places: the regular triple (β = 19.5°, 0.9967 at 0.318, 0.9989 at 0.32) and the isosceles triple with two contact distances at the maximum (gaps 136.5°, 136.5°, 87°, β = 17.5°: 0.998 at 0.3175). At both the fourth ball lowers T to about 0.992. That needs six parameters instead of four.

## Tight pairs at the regular tetrahedron, r = 1/3 (T = 1.0078, lengths in units of √r)
The best partition found is symmetric under reflection in the contact space W. Three parts are symmetric, two are mirror images above contact p₁. The longest pairs form three groups:

| Share | Part | One end | Other end |
|---|---|---|---|
| 67 % | upper mirror part | in W near p₁: 11° from p₁, 103–120° from the others | one of three points t₂, t₃, t₄ at height 0.83 over W, 118° from p₁, 64–66° from p_j, 88–89° from the other two |
| 30 % | the three symmetric parts, 9–11 % each | t_i | mirror image of t_j, i ≠ j |
| 3 % | all | cap opposite a contact | near that contact |

At t₂, t₃, t₄ and their images four parts meet, so these six points decide the partition.

## What a set-dependent rule has to avoid
- X cannot contain all of these pairs at distance 1. A rule must detect which of the unit pairs (t_i, σt_j) and (t_i, near p₁) occur in X, and choose the contact p₁ and the side of W accordingly: 4 contacts × the order of the three symmetric parts.
- Moving the three walls that meet at t_i trades pairs of the first group against pairs of the second. A natural first attempt is one threshold per t_i taken from X. This was not tested.
- Near r = 1/3 the same obstruction appears for three contacts (fourth weight → 0), where fixed partitions are known to fail.
