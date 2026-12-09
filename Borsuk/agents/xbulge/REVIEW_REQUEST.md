# Open3 endpoint: deep-only quarter repair cannot give a uniform margin

**Review requested:** barrier B (all subunit thresholds) and bound Q (uniform quarter diameter off the contacts). Exact finite replays below; neither result settles Open3.

## A — original witness (certified)

At T=19/20, the 435-point Lemma-X set is SAT with the Theorem R exterior frozen. **All 432 noncontacts are D3E-deep** (excess E≥√2), so the exterior is just the three contacts. Their three distinct prescribed colours can be obtained by permuting the model's labels, for every choice of frame. The entire 435-point set is inclusion-minimal for blocking TRI2: the checker enumerates all right-closed angular event bins and deletes a vertex only if every bin remains blocked. Swapping the ordered pair only shifts phase and reverses the quarter difference.

Exact checks: 867 unit edges, 33,483 T-edges; 216 noncontacts T-far from one contact and 216 from two. A checked 0-based model pins contacts to (0,1,4); it uses only colours 2,3,4 on deep points. For the original levels data, T-points in blocks 0/1/2 use 3/4/2; A-points in blocks 0/1 use 4/3; A-points in block 2 use 3 on the first level and 4 on the other two. Its longest monochromatic pair (indices 106,366) has distance ≈0.91228960. This pattern does not constrain any shallow point.

## B — three shallow points need more than one spill colour

**Claim.** For every 0<T<1 and any depth-excess bound M, there is an exact admissible nine-point set with three bulges of excess >M and >√2 on distinct sides. No colouring with monochromatic distances <T assigns each remaining noncontact either its half-open Π-quarter colour or a single reserve colour. The frame, contact colours, all reserve moves and all deep colours may be chosen arbitrarily.

**Proof.** Let p₀,p₁,p₂ be the unit equilateral contacts in W centred at 0, so |pᵢ|²=1/3, and let u∈Π be unit. Choose 0<a<1 with a>T and b>0 with a²+3b²=1. Set zᵢ=a pᵢ+b u. They lie on the circumsphere and project inside the triangle, so are never deep. Their three mutual distances are a. All have the same nonzero Π-direction, hence their joint palette has at most two colours in any frame. They already form the obstruction. Contact-to-z distances squared are 2(1−a)/3 for matching indices and (2+a)/3 otherwise, so these six points are admissible.

To add actual deep points, take H,V>0 with H²+V²=1 and H→1, and D=√3 H−1>1/2. Set yᵢ=−D pᵢ+V u. Their squared norms are (2−2D)/3 and their mutual distances are D<1. Cross distances squared are:

| Pair | Same index | Distinct indices |
|---|---:|---:|
| yᵢ,pⱼ | 1 | 1−D |
| yᵢ,zⱼ | 1−2D(1−a)/3−2Vb | 1−D(2+a)/3−2Vb |

Thus the nine points are admissible. For yᵢ the depth is (2D−1)/3>0 and its ith barycentric coordinate is its negative. The two other contact slacks 1−|yᵢ−pⱼ|² are D, so its D3E excess is D²/V²→∞. Rational parameters a=(1−3t²)/(1+3t²), b=2t/(1+3t²), H=(1−s²)/(1+s²), V=2s/(1+s²) with positive rational t,s→0 put all coordinates in ℚ(√3) in the standard contact frame. ∎

**Ties.** Even closed quarters with arbitrary per-point ties fail: add a second copy of the z-triple at Π-direction 60° from u. Its cross distances squared to the first triple are b² or a²+b²≤1; in the y–z formulas replace −2Vb by −Vb. At least one ray is strictly inside a quarter for every frame.

**Certified instance and control.** `barrier.py` uses t=1/20, s=1/100: a=397/403, three deep points, 18 T-edges. Kissat UNSAT + drat-trim for the relaxed two-colour lists on z₀,z₁,z₂, with all other colours free. Giving each zᵢ one additional option (its contact's colour, available within 1/4) restores SAT on this instance: pair zᵢ with pᵢ and colour all yᵢ with a fourth colour. This is a control, not a general repair. The obstruction disappears at T=1: it is a uniform-margin barrier, not a diameter-graph counterexample.

## Q — quantitative quarter separation (proof for review)

**Claim.** For x,y in the endpoint outer body Ω₃, write x=wₓ+bₓ in W⊕Π and Sₓ=1/3−|wₓ|². Then

`1 − |x−y|² ≥ Sₓ Sᵧ + 2⟨bₓ,bᵧ⟩`.

In one closed Π-quarter, the squared diameter is at most 1−β⁴ for |b|≥β, or at most 1−ρ⁴/9 for distance ≥ρ from every contact, even including b=0. In particular β=0.22 gives a strict T=0.999 quarter margin; no list extension is asserted.

**Proof.** For x use depth δ=1/3−|x|² and W-barycentrics μ; for y write ε,ν. The equilateral Gram matrix gives Σμᵢ=1, |μ|²=1−2Sₓ≤1, Sₓ=Σᵢ<ⱼ μᵢμⱼ=δ+|bₓ|², and |x−pᵢ|²=1−δ−μᵢ. Thus μᵢ≥−δ and 1−|x−y|²=δ+ε+μ·ν+2⟨bₓ,bᵧ⟩. It suffices to bound δ+ε+μ·ν below by SₓSᵧ.

- Both nonnegative: each term in SₓSᵧ is indexed by two 2-subsets of {0,1,2}, which intersect. Charging to all common indices bounds SₓSᵧ by Σᵢ μᵢνᵢ(1−μᵢ)(1−νᵢ)≤μ·ν.
- One negative μᵢ=−d: the other two are positive, each ≤1, and their product is Sₓ+d(1+d). Hence each is at least Sₓ and at least 2d (since Sₓ≥δ≥d). For nonnegative ν, the negative term −dνᵢ is paid by δ. The positive terms give at least Sₓ(1−νᵢ)≥SₓSᵧ, since νⱼνₖ≤(1−νᵢ)². Two negatives in one vector are impossible (the third coordinate would exceed 1).
- Both negative in the same index: the product at either other index already gives SₓSᵧ. Negative at distinct indices: write μ=(−d,1+d−c,c), ν=(1+e−c′,−e,c′). Then δ+ε+μ·ν≥cc′+dc′+ec−2de≥cc′≥SₓSᵧ, by c≥2d, c′≥2e.

For the contact cutoff let m=max μᵢ≥1/3. Then Sₓ≥m(1−m−δ): if μ≥0 use Sₓ≥m(1−m); else Sₓ=m(1−m)−dc with c the other positive coordinate, c≤m and d≤δ. Since 1−m−δ=minᵢ|x−pᵢ|², this gives Sₓ≥ρ²/3 as claimed. ∎

## Reproduce / scope

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1 PYTHONDONTWRITEBYTECODE=1
for f in test_repair repair barrier; do
  bash .scratch/memcap.sh 290 60 uv run --no-project --with numpy python -O "Borsuk/agents/xbulge/$f.py" || exit
done
```

Uniform finite-to-compact bridge: adjoin the contacts to each finite subset; if one T<1 works for all finite admissible sets, compactness of {0,…,4}^X gives a colouring with distances ≤T (see `crux3/lean/FiniteMargin.lean`). The new barrier excludes a frozen-quarter rule, not such a general T. FS only handles finite singular sets, SR requires the singular closure; neither turns the lone SAT result into the needed uniform statement. Open3 below the endpoint also remains open.
