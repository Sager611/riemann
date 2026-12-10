# Exact barriers at the type-3 crux (r = 1/3): fat contacts and quarter rules (agent a research track, 2026-12-02)

Status: PROVED (short proofs below) + CERTIFIED (exact Q(sqrt3) arithmetic, crown_exact.py, < 1 s; SAT re-checks of (B), (C)).
Review: fresh reviewer 2026-12-02 ~12:10 UTC — statements (A), (B), (C) and the distance table correct (recomputed by hand, script
run: exit 0, 33 edges, (B) False, (C) True); gaps only in the consequence wording, repaired below.
Convention (crux/open3): contacts p_v = R(cos th_v, sin th_v, 0, 0), th_v = 90, 210, 330 deg, R = 1/sqrt3; Pi = span(e3, e4).
Admissible = inside the closed ball B(0, R), diameter <= 1, containing p_0, p_1, p_2 (the unit triangle centred at 0).

## The sets
- Pi-pole triangle: t_k = (0, 0, R cos 120k, R sin 120k), k = 0, 1, 2.
- Crowns: c(v, k) = ((sqrt3/2) p_v^W, -(R/2)(cos 120k, sin 120k)), v, k in {0, 1, 2}  (W-part = p_v shrunk by sqrt3/2, Pi-part opposite to t_k).
- C6 = {p_v} u {t_k};  C15* = C6 u {c(v, k)}.  All 15 points lie on the circumsphere |x|^2 = 1/3; coordinates in Q(sqrt3).

## Exact distances (crown_exact.py prints all of them)
| pair | |x - y|^2 |
|---|---|
| p_v, p_w (v != w); t_k, t_l (k != l) | 1 |
| t_k, c(v, k) (every v) | 1/4 + 3/4 = 1 |
| c(v, k), c(w, l) (v != w, k != l) | 3/4 + 1/4 = 1 |
| c(v, k), c(w, k) (v != w) | 3/4 |
| p_v, c(w, k) (v != w) | (4 + sqrt3)/6 = 0.9553 |
| p_v, t_k | 2/3 |
| t_k, c(v, l) (k != l) | 1/2 |
| c(v, k), c(v, l) (k != l) | 1/4 |
| p_v, c(v, k) | (2 - sqrt3)/3 = 0.0893 (distance 0.2989) |
All values <= 1 and |x|^2 = 1/3: C15* is an admissible (spherical) crux set. Its diameter graph has 33 edges
(3 + 3 + 9 + 18 as listed); it is 5-colourable (SAT), and numerically beta5(C15*) = sqrt(2/3) = 0.8165.

## Statements
**(A) Lower bound.** Every 5-split of C6 (hence of every admissible crux set containing C6) has a part of diameter >= sqrt(2/3).
So no rule at the crux reaches a threshold below sqrt(2/3), i.e. slack 1 - threshold is at most 1 - sqrt(2/3) = 18.4 %.
Proof. C6 is two vertex-disjoint triangles of diametral pairs; with 5 parts some part contains two of the six points, from
different triangles, at distance sqrt(2/3). [Trivial; recorded as the calibration of the room.]

**(B) Fat-contact barrier.** In every partition of C15* into 5 parts of diameter < 1, some contact p_v is separated from one of
its own crowns c(v, k), at distance sqrt((2 - sqrt3)/3) = 0.2989. Hence no rule whose part of p_v contains every point of X within
distance 0.299 of p_v (for v = 0, 1, 2) splits all finite admissible crux sets — not even with margin 0.
Proof. The three contacts are pairwise diametral, so their parts P_0, P_1, P_2 are distinct. Suppose c(v, k) in P_v for all v, k.
t_k is diametral to c(v, k) for every v, so t_k lies in none of P_0, P_1, P_2; the three pairwise diametral points t_0, t_1, t_2
then lie in the two remaining parts. Contradiction. (SAT re-check: no proper 5-colouring of G(C15*) with every crown coloured
like its contact.) []

**(C) Quarter barrier (threshold T, slack < 2.26 %).** Let T^2 = (4 + sqrt3)/6 (T = 0.9774). Every 5-colouring of C15* in which all
nine crowns are coloured through one common injective quarter-to-colour map of the half-open b-quarters
[alpha + 90j, alpha + 90(j+1)) of their Pi-components (any alpha) has a colour class with two points at distance >= T.
Proof. c(v, k) has b-direction 120k + 180 deg; crowns with equal k share a colour q_k, and q_0, q_1, q_2 are distinct (directions
120 deg apart never share a half-open 90-deg quarter). p_v is at distance T from c(w, k) for both w != v and all k, so p_v avoids
q_0, q_1, q_2; the three pairwise diametral contacts would need three distinct colours among the remaining two. []
(Exhaustive check over all rotation types: crown_exact.py.)

## What this rules out (suggested NOGO lines)
- 'Fat contacts' as contact-like blobs: (B) excludes every rule requiring all three contacts to keep their entire
  0.299-neighbourhoods in their own parts, even for exact finite colourings. (Interpretation, NOT proved: together with the cyclic
  scale constraints of small fat contacts — NOTES.md §4, double blow-up t^2 + t'^2 + 4<e,e'>t t' = 0 — this suggests that robust
  versions of TRI2/S120 need contact parts that depend on the Pi-direction near the contact.)
- Quarter rules (S120, Theorem R, D3E, TRI2/Lemma X family) with uniform margin: (C) shows slack < 2.26 % for every rule that
  colours all nine crowns of C15* through one common quarter-to-colour map; escaping (C) requires breaking that hypothesis on
  C15* (e.g. exempting some crowns, at distance 0.2989 from their contacts), and a rule that instead puts every crown into its
  own contact's part is excluded by (B).
- Rigid X-dependent families (numerical, NOTES.md): Pi-rotation of a fixed join partition (RJ) blocked at 0.97 by 44 points;
  contact-aligned regular simplex fans (apex + Pi-rotation) give 1.0 on C15* (exact diametral pairs in a cell).
- Not ruled out: general simplex fans / power diagrams (10-25 parameters) reach the optimum sqrt(2/3) on C15* and 0.82-0.90 on
  every hard instance found (conjecture CF, [local file]).

## Files
crown_exact.py (exact checks, SAT re-checks), t_c15.py (beta5 numerics), out/C15star.npy (float copy).
