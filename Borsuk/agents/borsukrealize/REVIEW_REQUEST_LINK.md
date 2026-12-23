# Review correction: both old link-screen witnesses

**Certified replay.** Neither submitted 19-vertex graph is rejected by the old link screen in dimension 8. This is a necessary-condition pass, not a realization. It does not widen the stress result from exact support to prescribed edges.

## Exact criterion

For a prescribed clique Q of size j>0, let L=N_H(Q). In any diameter-at-most-one realization, L lies on the sphere of radius squared (j+1)/(2j) in a (9−j)-flat: subtract the squared unit-distance equations for simplex Q. Extra unit pairs only strengthen these bounds. [Link lemma](../graph/notes/D_link_lemma.md):

| Test | Necessary property |
|---|---|
| A, j=8 | At most one vertex in L. |
| B, j=7 | At most one edge in H[L]. |
| C, j=6 | Each component of H[L] has at most as many edges as vertices. |
| D, j=5 | Every nonempty U⊆L spans ≤2·|U|−2 edges; χ(H[L])≤4; no two vertex-disjoint odd cycles. |
| E | Every U⊆L with α(H[U])≤2 has χ(H[U])≤9−j. For j=0 take L=V(H), using the Euclidean defect positive-index bound, not the sphere step. |

[Legacy implementation](../crit8b/code/link_screen.py) visits j=8,7,6,5,0. For E it checks only the **whole** link, when 3≤|L|≤20 by default and α(H[L])≤2. In D it tests disjoint odd cycles only for |L|≤16. The independent evaluator visits all j=0,…,8, without link-size omissions on these inputs. For E, in each triangle-free induced complement the chromatic number is the vertex count minus the matching number. Otherwise every eligible subset omits at least one vertex of any chosen complement triangle; branch on those three omissions. For D use explicit subset edge counts, independent-set recursion for colouring, and bipartiteness of both sides of every partition (two nonbipartite sides iff disjoint odd cycles).

## Inputs and controls

`LINK_INPUTS.jsonl`: literal edge lists for base H₀ and H₀ minus edge (0,10), then five graphs deliberately rejected by A, B, C, D-density and D-odd-cycles. The independent E control adds (0,1) to H₀: the unique complement triangle disappears, and 19 vertices cannot fit into nine classes of size at most two. Both 11-by-11 triangular stress minors pass; removing pivot (3,7) or admitting the upper leak (3,18) breaks the certificate as expected. The original metric controls also replayed: rectangle and simplex survive their dimension bounds; the collinear determinant is −1/8.

## Literal replay (repository root)

```sh
a=Borsuk/agents/borsukrealize
shasum -a 256 -c "$a/SHA256SUMS_LINK"
python3 -B -O "$a/link_replay.py" --emit | diff - "$a/LINK_INPUTS.jsonl"
python3 -B -O Borsuk/agents/crit8b/code/link_screen.py "$a/LINK_INPUTS.jsonl" 8 "$a/LINK_LEGACY.jsonl"
python3 -B -O "$a/link_replay.py" "$a/LINK_LEGACY.jsonl" | diff - "$a/LINK_INDEPENDENT.txt"
```

Expect seven legacy inputs, five excluded; both witness rows have `violation=null`, independent result `full=none`. Request review of this link-screen correction separately from any new D7 claim.
