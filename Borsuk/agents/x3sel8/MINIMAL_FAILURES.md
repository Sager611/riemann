# Minimal abstract failures; no geometric adaptive blocker found

`cube_check.c --mutate` drops only the blocking-cube exclusions. In units of 7.5°, order vertices by the displayed owners:

| Shape | Bearings | Twelve cross edges (zero-based) |
|---|---|---|
| (0,4,4) | `(); (0,3,19,23); (9,13,29,41)` | `04 05 06 15 16 17 24 26 27 34 35 37` |
| (2,2,4) | `(0,23); (3,19); (9,13,29,41)` | `04 05 06 14 15 17 25 26 27 34 36 37` |

Both are triangle-free, have every edge angle >60°, and fail all independent half-open fans, with full hypothetical own/reserve lists. Deleting any edge permits a menu; deleting any vertex permits one by restriction. These are exact bearing graphs, **not placements**: no W coordinates, contact-ball or distance certificate, and no actual list deletions. They falsify the 60°-only relaxation, not Open3 or the adaptive selector.

Refining bearings by the 90° star, 75° same-pair chord and common-radius gap cuts, then several asymmetric variants, continued to leave 12-edge cubes. For example, in the final lower-band relaxation, angles in sixteenths of a degree were `(); (27,477,2397,2879); (988,1678,3598,4828)` with the first edge set above, and `(959,2879); (237,3839); (1326,2286,4206,5166)` with `05 06 07 14 16 17 24 25 26 34 35 37`. The corresponding upper-band relaxations also retained cubes. Passing a cut family only means that family does not exclude these angular data. The attempted extension of the single-long-cross 90°/90°/150° bound below .329 exhausted its boxes; neither it nor the other undecided cut extensions are used. The proved top-slice argument uses the 88° floor and the inherited 92°/92°/148° cut instead.

Two [inherited exact physical controls](../x3sel7/MINIMAL_FAILURES.md) realize the owner counts and all eight vertices are cross-active. Their far graph is a four-edge matching, so all menus need not fail; the inherited checker verifies the distances, actual exterior lists (full), and passing orders. The new cube theorem distinguishes these controls from an all-menu obstruction.

Four-tag sparsification is sharp for an angular list alone: neighbours at `0,10,125,135` degrees of a vertex at `247.5` degrees all have bearing angle >60° to it. Each consecutive-gap sum of the four neighbours is >120°, so each has a private half-open sector avoiding the other three. No claim of a geometric sharpness placement or of an adaptive failure from this list.
