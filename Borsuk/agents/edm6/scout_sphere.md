# Kupavskii sphere results

## arXiv:1306.3910 (v2, 15 Feb 2014)
URL: https://arxiv.org/abs/1306.3910 (paper: *Diameter graphs in R^4*)

**Scope warning.** The requested “partition into d parts when r > diam(X)/sqrt(2)” is NOT FOUND as Theorem 1 in this paper. The paper’s numbered sphere theorem is Theorem 2, specifically for `S^3_r` (not arbitrary `S^{d-1}_r`); its Theorem 1 is a cited result (Morić–Pach–Pinchasi), not a Kupavskii partition theorem.

**Verbatim Theorem 2** (paper §2, URL above):
> Let X be a finite subset of diameter 1 on S^3_r, |X| = n. If r > 1/sqrt(2), then:
> 1. G = G(X) has at most 2n − 2 edges.
> 2. χ(G) ≤ 4.
> 3. Any two odd cycles in G have a common vertex.

Thus X is explicitly finite; the threshold is `r > 1/sqrt(2)` for unit diameter, and the odd cycles are not disjoint (they share a vertex). Scaling gives the equivalent threshold `r > diam(X)/sqrt(2)` if diameter is D, but only in the S^3 setting after normalization.

Theorem 2(3) proof says (verbatim):
> Any two such curves must intersect. But they can intersect only in c(v) (and c′(v)) for some v ∈ V. That means that the corresponding odd cycles in G share vertex v.

**Theorem 1:** NOT FOUND as a self-contained Kupavskii theorem asserting a d-part partition. The introduction instead defines diameter graphs and cites “Theorem 1 (Morić, Pach, …)” in the later proof; no general `S^{d-1}_r`, `d`-part partition statement was located in the arXiv HTML/text extraction.

## Related Kupavskii–Raigorodskii paper
*Counterexamples to Borsuk’s conjecture on spheres of small radii*, arXiv:1010.0383v1.
URL: https://arxiv.org/abs/1010.0383

Abstract (verbatim):
> The main result of this paper is as follows: for any r > 1/2, there exists a d0 such that for all d ≥ d0, a counterexample to Borsuk’s conjecture can be found on a sphere S^{d−1}_r ⊂ R^d.

Here “counterexample” means a diameter-1 set not divisible into `d+1` parts of smaller diameter. This is the opposite direction from a universal positive partition theorem. The abstract gives no claim for `r ≤ 1/2`; no exact universal statement for all `r ≤ 1/sqrt(2)` was found. NOT FOUND.

The requested title “On the partitions of sets on spheres” and an exact theorem asserting `d` parts for `r > D/sqrt(2)` were NOT FOUND in the permitted arXiv search/results. Do not attribute that statement to arXiv:1306.3910 without another source.
