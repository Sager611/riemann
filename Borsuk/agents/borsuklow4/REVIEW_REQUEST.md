# Review request: added low-radius slices

Review only the intervals explicitly marked PASS below. Check scaling of the contact lens, rounded distance bounds, both checker patches, the hash chains and full rational coverage. Rebuild sample before review. No dimension settlement claimed.

# Extension of the repaired four-dimensional mesh certificates

This is a delta to [the upstream proof](../borsukfour4/PROOF.md). Only **PASS** intervals in the verification record are claimed. For each, the diameter bound for a five-set cover is $.9998$ at input diameter one; $r$ denotes squared minimum enclosing radius. A allows every contact count. B requires a balancing subset of three or four contacts. This is not a settlement of dimension four.

**Geometry.** Use the same coordinates, lens $\Omega$ and §1 contact selection, with only the upper endpoints in §7 changed. Throughout the new intervals $m(r)=1/(2r)-1$ is positive and no larger than the bound in §1. The hypotheses used for the tilt and high-tilt barycentric tests therefore remain valid. For three contacts one takes the plane through the centre, so $\beta=0$. Four gives $\sin\beta\le1/3$; five gives $\sin\beta\le1/\sqrt6$ with the unchanged additional balance condition above $13/37$. The scaled ball radius is $\sqrt{3r}<1$. All original hypotheses used inside each box are enforced by the checkers.

**Checker changes.** [build.py](build.py) checks the source hashes, changes only the two maximum target guards to $T=.9998$ and $3T^2=2.99880012$, and permits up to 300,000 half-mesh tetrahedra. The point, piece-coordinate, angular width and component bounds are unchanged. The largest sum of incident tetrahedra is bounded by the total number of face occurrences, at most 1,200,000. There are at most four pieces and 24 degree summands per tetrahedron, so even the sum of absolute degree contributions is at most 7,200,000. Neither changed count approaches a signed 32-bit bound; the arithmetic bounds for each determinant, interpolation check and norm are unchanged. Neither generator success nor a failed numerical optimization removes a box.

**Transfer.** Use [the radial lemma](radial/PROOF.md) also for new boxes: cap at $.9998^2$ instead of $.9997^2$, round each new upper radius down to billionths, and never extend angular bounds. In the Rust integer check the maximum includes squared norms for all used vertices in each colour, as well as the required pair distances. The bound also controls distances to zero. Extra unused data are not vertices of the covering pieces. The closed boxes are valid beyond the subregion that led to their selection.

**Coverage.** A verified receipt is one regenerated mesh at all 16 corners with two successful checker exits and matching exact endpoints. Each row of the slice JSONL stores the billionth endpoints, subdivision, zero-based upstream seed index, generator schedule, evidence and previous row hash. Evidence includes binary manifest and seed hashes, certificate size and SHA-256, targets, exits and both acceptance lines. The raw sample is matched to its hash. For each slice [region.py](region.py) reloads only the repaired prior boxes and the current and earlier receipts. It calls the unmodified exact rational [coverage test](../borsukfour4/cover_check.py) on the **whole** slice, over $[0,25]\times[120,180]\times[240,360]$ in angular degrees. These bounds contain all ordered triples. The test only accepts membership or the exclusions of §7; unresolved regions prevent a PASS. Adjacent slices are closed. The adaptive search tree is not part of this implication.

**Replay.** From this directory use Python ≥3.11, assertions enabled. Check the manifest with `shasum -c SHA256SUMS`, then `python3 -B radial.py` and `python3 -B region.py` for the final cover. For a prefix use `python3 -B replay.py --coverage A1` etc. To recheck the locally retained sample, `python3 -B replay.py --sample`. In a clean copy compile with build.py, polish.py, compact.py in order. Never rebuild inside a live run. Replay one receipt by `python3 -B replay.py A1 0`. Regeneration must pass both independent checkers, even on a different architecture; exact raw hashes additionally test local reproducibility. The verification log is an audit trail, not a substitute for rechecking the certificates. Independent review pending.

## Verified slices

- PASS A1 mode=5 r=[0.314,0.315] T=0.9998 boxes=796 inside=1272 excluded=1364 new=29 sha256=8235b9c6efff9e95066c3d5f85fecb990f7a755c54cbd5ca5b7f7fc09b26f6be
- PASS A2 mode=5 r=[0.315,0.316] T=0.9998 boxes=1123 inside=3559 excluded=7686 new=227 sha256=186a5e82847197fe5f81b4b5fbf8a00164e1a2954a02f603dee31311c052aba8


# Fixed-angle transfer of the repaired R2 boxes

At $T=.9998$ the [upstream](../../borsukfour4/PROOF.md) all-contact endpoint extends from $.314$ to **$.31408$** and its three/four-contact endpoint from $.31675$ to **$.3168247$** (squared radii). These are separate small consequences, not results of the new mesh search. They rely on the completed R2 replay, not the pre-repair log.

For a certified box $[a,b]\times J$ and bound $D$, take $b\le r\le b(.9998/D)^2$ with angles in J. In the centred coordinates of §1, contraction by $\sqrt{b/r}$ sends the radius constraint and contact centres to their counterparts at b, and each contact ball into the corresponding ball, since its radius does not increase. Thus the original cover at b, dilated back, covers the entire new lens with diameter at most $.9998$ in unscaled coordinates. The original box is retained. No assumption that the contracted set still has diameter exactly one is involved.

For each of 1,233 boxes use
$$D^2=\min\{.9997^2,\max\{(t+.000002)^2,(d+.000002)/3\}\},$$
where t and d are the C++ diameter and Rust scaled squared diameter printed by the accepted R2 checkers. It suffices to use Rust's bound: its maximum includes every **used** vertex's squared norm and all required pairs, with the mirror convention. Unused vertices do not enter the five polytopes. Each sum is a nonnegative integer on the $2^{-48}$ grid; after acceptance the numerator is below $3\cdot2^{48}<2^{53}$. Division by $2^{48}$ is exact and the six-decimal print error is below $2\cdot10^{-6}$. The cap follows separately from the acceptance test.

[radial.py](../radial.py) authenticates the archived [R2 receipts](r2.txt.gz) against the full log hash, checks the exit codes, hashes and box endpoints, and uses rational arithmetic and [the upstream coverage checker](../../borsukfour4/cover_check.py) on both added intervals. Only boxes containing the published endpoint that reach the entire new interval are used. See [VERDICT](VERDICT). From the parent directory: `python3 -B radial.py`. Review pending.
