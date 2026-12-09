# (M) at 433/625: exact feasible subsystem, robust nonextension of its witness

**Claim 1.** Delete the three-/four-label antipodal centres from (M), retaining *all* radial face witnesses, all singleton and two-/five-label antipodal centres, all remaining shared-colour pairs and **every** remaining cap cut. This system is feasible in H = {x∈ℝ⁷ : Σxᵢ=0}. Certificate: `jointpairs_free.json` (integer rays and positive face coefficients). **Claim 2.** That assignment cannot be extended even by the missing antipodal pair with three-label mask 11 ({1,2,4}, one-based). This persists if each listed base unit vector moves by Euclidean distance ≤1/1000, in one common frame with labels fixed. Certificate: `extension_sos.json` (27 positive products of affine slacks). No claim of unrestricted feasibility or infeasibility.

## 1. Feasibility proof and exact coverage

The JSON axes and z rows are nonzero integer rays in H; normalize, and negate for the complementary z masks. A face ray is the indicated positive integer combination of the raw axes in that mask, equivalent after rescaling to a positive combination of their normalized forms. For singletons use wᵢ=vᵢ. The verified cap pairs for disjoint singletons imply vᵢ·vⱼ≤−γ<0 for i≠j. Since seven axes lie in dimension six, they have a linear dependence. Mixed signs would give two positive combinations with negative mutual dot that equal the same vector. A nonnegative dependence with a zero coefficient is impossible by dotting with that absent axis. Thus a strictly positive dependence exists; a six-face witness can be −vᵢ on the face opposite i. Its mandatory point and cap duplicate the already checked complementary singleton z. There are 168 entries after omitting the duplicate singleton and six-face witnesses.

Each mandatory row `(r,A)` means the normalized r belongs to every colour in A: it contributes the cap with centre −r/‖r‖ and omitted labels A. Because both signed z rows are included, this is precisely the listed z caps and negative face caps. Shared-colour rows with negative raw dot are checked by squaring the comparison with −c; nonnegative dot passes. In the cap DFS, a pair can overlap only if the normalized dot is >2c²−1=−γ (sum of two inner products with a common point exceeds 2c). Signed squared integer comparison performs this prune, including equality.

Take any hypothetical common cap point whose omitted union is all labels. It gives an inclusion-minimal such cover. Each selected member has a private omitted label, so every increasing-index prefix preserves the private-label test. Available suffix pruning uses its whole union; pair pruning preserves all prefixes of a true overlap. For hull pruning let ℓᵢ=floor(2⁴⁰‖rᵢ‖)/2⁴⁰. A true common cap point has inner product >c with every outward ray −rᵢ/ℓᵢ. Hence a convex combination of those rays in cB excludes overlap. `outside_ball` tries all supports, computes the affine projection by rational Gram elimination, and prunes only on nonnegative weights summing to one and squared norm ≤c². Degenerate supports may be skipped: pruning only requires one valid witness. A full-union branch not pruned raises, as does reaching the branch limit. This checks **all** cuts, not just pairs through sextuples. Exact replay: 20,692 tested branches, 4,051 full unions hull-pruned. `faces_fixed6_free.json` separately passes the face-only system (9,268 branches).

## 2. Fixed-base nonextension proof

Let A be mask 11 and y the hypothetical z_A. For each old mandatory point u_B=r/‖r‖, shared labels with y or −y imply y·u_B≥−c when B meets A, and y·u_B≤c when B meets Aᶜ. Disjoint cap palettes imply y·u_B≥γ when A⊆B (caps y and −u_B), and y·u_B≤−γ when Aᶜ⊆B (caps −y and −u_B). All give rows a·y≤k‖a‖ after adjusting signs. Relax each normalized rhs by τ=1/1000: for unit y, any perturbation u′_B at distance ≤τ changes its dot by at most τ. The checker rounds the rhs times 2²⁸ upward using integer square roots (upper absolute bound if positive, lower if negative).

Write y=(x₁,…,x₆,−Σxᵢ), so |xᵢ|≤1. The exact nonnegative affine slacks s include 1, the coordinate bounds, and each rounded inequality divided by positive ‖a‖∞. The checker forms P=Σ (m/10¹²)sᵢsⱼ with nonnegative m from the certificate; hence P(x)≥0. If p₀ is its constant coefficient and e consists of the nonconstant coefficients of P+‖y‖², then ‖y‖²≤p₀+Σ|e|: each nonconstant monomial has absolute value ≤1. All 21 quadratic coefficients of ‖y‖² in x are 2. Rational replay yields p₀+Σ|e|≤997805/1000000<1. No LP or floating-point trust in either checker. This is a local exclusion, not a global one; another base may extend.

## Replay (root)

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1
p=Borsuk/agents/n7M
bash .scratch/memcap.sh 290 60 uv run --no-project --python 3.11 --with numpy python -O "$p/check_restricted.py" "$p/jointpairs_free.json" --faces 2345 --centres 2
bash .scratch/memcap.sh 290 20 uv run --no-project --python 3.11 --with numpy python -O "$p/check_extension.py"
```

**Frontier.** Adding all 35 missing antipodal pairs numerically stalled (pair miss .02318, squared hull miss .02461 against c−.0001; recurring conflict four triples in one tetrahedral face). This does not exclude them. A universal obstruction must use some three-/four-label z centre, and must rule out bases beyond the certified neighbourhood. No star colouring, compact-transfer or Lean settlement follows from the restricted fit.
