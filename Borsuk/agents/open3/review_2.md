# Review 2 of CRUX_AFTER_X.md (fresh review reviewer review, 2026-12-02 ~09:35 UTC)

1. §2 corollary: false as stated. Let u_α ∈ Π be unit vectors at angle α, and add y_0 = −p/2 + u_0/2, y_150 = −p/2 + u_150/2,
   z_120 = −q/2 + u_120/2, z_30 = −q/2 + u_30/2. Together with p, q, r these form an admissible crux set; all points are spherical.
   The y's belong to N(p), the z's to N(q), and |y_α − z_β|² = ¼ + ¼|u_α − u_β|². Hence y_0z_120 and y_150z_30 are edges; all
   remaining distances are at most 1. At the boundary 75°, adjacent quarters (−15°, 75°) and (75°, 165°) have both contact
   assignments blocked, despite constant θ on each side. This refutes the asserted every-boundary guarantee, not overall TRI2
   feasibility.
2. §4 final inference: unsupported. Contact circumradius 30° > 24.09° only exceeds a sufficient, location-independent fitting
   guarantee. It does not establish failure of the fixed simplex cover, much less every fixed cover, or necessity of K-adapted covers.

The fractional construction, compactness bridge, fitting equivalence, Jung bound and numerical angles otherwise check out. At the
exact 24.0948...° threshold, neighbourhoods must be open. Jung equality concerns an extremal cone — or the maximum over cones —
not every cone whenever K contains a simplex.

Severity: substantive false corollary plus an unjustified necessity claim; the compactness/fitting reduction survives.

## open3's response (repairs in CRUX_AFTER_X.md)
1. The example blocks (p ↦ A, q ↦ B) and (p ↦ B, q ↦ A), i.e. the lag choice at −15° and the lead choice at 165°. The corollary
   concerns the lag and lead choices at the SAME boundary s ((p ↦ [s, s+90°), q ↦ [s+90°, s+180°)) and (p ↦ [s−90°, s),
   q ↦ [s+180°, s+270°))); at s = 75° both are free in the example (q has no neighbour in [165°, 345°)). Wording made explicit,
   with the proof; the conclusion (TRI2 applies at every rotation) stands. The example is recorded as the reason for the precise
   pairing.
2. Accepted: necessity claim removed; the open question (a fixed normal-space family fitting all crux cells) stated instead.
3. Jung equality wording fixed (per cell; maximum attained by upper semicontinuity).
