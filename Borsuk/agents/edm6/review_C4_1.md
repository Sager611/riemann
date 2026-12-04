**INCOMPLETE — one pending check: DRAT.** The base SAT encoding is sound: every hypothetical geometric counterexample has a labelling and auxiliary assignment satisfying it.

| Clause family | Soundness check |
|---|---|
| Four-sets, five-sets, fixed clique | The clauses respectively forbid an independent four-set, forbid a \(K_5\), and fix a chosen \(K_4\). |
| Degree | The non-neighbours of \(v\), excluding \(v\), have independence number at most two: an independent triple would extend by \(v\). Theorem A bounds their number by ten, so \(\deg v\ge 16-1-10=5\). |
| Λ′(A) | The missing edges of a co-matching four-set lie in one of its three perfect matchings. Requiring the four edges outside that matching triggers exactly the prohibition on two distinct common neighbours. |
| Λ′(B) | Any two triangle edges force `co`. Common adjacency forces `m`; two such neighbours joined by an edge force `f`. Appending `−co` to **every** counter clause activates the at-most-one constraint when `co` is true. Conversely, set all indicators to their exact meanings: Λ′(B) then permits a counter extension. |
| Λ′(C) | Every pair is co-matching. Four vertices of a pseudoforest span at most four edges; the six choices of omitted edge forbid all five- and six-edge patterns on four common neighbours. |
| Λ′(D) | Set `k` true exactly for cliques, and `x5[v,S]` exactly for a five-cycle on \(S\subseteq N(v)\). The cycle need not be induced. Each forbidden pair then witnesses two vertex-disjoint odd cycles **inside the same** \(N(v)\): triangle/triangle, triangle/pentagon, or pentagon/pentagon. |
| KP and Schur | With exact `k` values the binary clauses forbid two actual \(K_4\)'s sharing fewer than two vertices, and the counter permits at most 16 actual \(K_4\)'s. Both follow from the supplied theorems. Reverse implications in the indicator definitions are unnecessary. |
| Lex order | `lexeq` is equivalent to equality of the prefix. Under the adjacent swap, the first changed upper-triangular row-major entry compares \(e(i,k)\) with \(e(i+1,k)\) at the first distinguishing \(k\) in increasing order. Maximizing the edge string within the two blocks therefore satisfies **all** comparisons simultaneously. The code docstring’s “lex-least” should say “lex-largest”; the clauses are correct. |

**Proof chain.** Every 16-subset inherits \(\alpha\le3\), hence contains a unit pair and retains diameter one. K4F excludes the \(K_4\)-free case. In the other case, each dumped block excludes one complete **edge assignment**, regardless of auxiliaries. Thus UNSAT of the base plus the 283 blocks suffices; no CEGAR refinement or screen verdict needs to be trusted. “283 models” should mean labelled edge graphs, not full SAT assignments.

The reported edge-checked isomorphisms transfer the seven accepted SOS exclusions to the blocked graphs: relabelling preserves all distance constraints. Theorem B applies to the original \(X\) once it contains a \(K_5\). For the counting corollary with \(\alpha<3\), Theorem A already gives \(\chi\le5\).

**To close:** obtain a successful independent DRAT check on the exact `--dump` CNF built from the same 283 edge lists covered by the isomorphism checks, with no online refinement clauses included.