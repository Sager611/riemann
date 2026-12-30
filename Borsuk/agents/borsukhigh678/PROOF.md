# High-radius Borsuk partitions in dimensions six to eight

**Theorem for review; scalar certificates checked.** Let X⊂ℝⁿ be compact of diameter one, with minimum enclosing ball B(0,√r). For any minimal support p₁,…,p_N of that ball, the **whole outer body**

    B(0,√r) ∩ ⋂ᵢ B(pᵢ,1)

splits by a fixed rule into n+1 parts of squared diameter ≤1−5·10⁻¹³ in the following closed ranges. No conditions on distances between other points of the outer body are required.

| n | New lower endpoint of r | Upper endpoint | [Previous all-support endpoint](../borsukfix678/PROOF.md) |
|---|---:|---:|---:|
| 6 | .422649730811 | 3/7 | 77/180 |
| 7 | .435110417734 | 7/16 | 355/812 |
| 8 | 4/9 − 5.27·10⁻¹⁰ | 4/9 | 4/9 − 9·10⁻³² |

All decimals are exact. The construction depends only on the ordered support; make all choices deterministically, using least indices on ties unless otherwise specified. Restricting the partition of the closure handles nonclosed bounded sets. The argument does not settle the middle range in any dimension.

## 1. Lift and eligibility in dimension n

The centre lies in the convex hull of contacts (otherwise strict separation and compactness allow a small shift decreasing the radius). Minimality gives affine independence and positive weights λ of sum 1 with Σλᵢpᵢ=0. Thus

    r = Σ_{i<j} λᵢλⱼ |pᵢ−pⱼ|² ≤ (N−1)/(2N),     N≤n+1.

All lower endpoints exceed (n−1)/(2n), so **N=n+1**. Write g=1−2r∈[1/N,1/n). After scaling everything by √2 the contacts zᵢ have Gram matrix H−g11ᵀ, where H=I+Δ, Δ has zero diagonal and Δᵢⱼ=1−|pᵢ−pⱼ|²≥0 off the diagonal. In particular Hλ=g1. We use H≥I **entrywise**.

Following the [five-dimensional lift](../borsukpart5/PROOF.md), write a scaled point x uniquely as

    x=−Σ hᵢzᵢ,    h≥0,   min hᵢ=0,    P=Σ hᵢ.

All lifts differ by multiples of λ; subtract λ times the least coordinate ratio. Put

    u=|x|²≤1−g,    b=(1+g−u)/2≥g,    L=b+gP,    d=P−u/b.

Indeed |x−zᵢ|²≤2 gives x·zᵢ≥−b, or Hh≤L1. Hence hᵢ≤L and u≤bP; d≥0. Given τ≥0 with k=n+2τ and a=1−kg≥0, use the eligibility test

    hᵢ ≤ τL + a(d−gd²/(2L)),     hᵢ ≤ η.                         (1)

Here η is the positive angular cutoff. This covers because gd/L≤1 and some hᵢ=0. Each contact zᵢ has lift λ/λᵢ−eᵢ, since λᵢ≤g<1; label i is its only eligible index in dimensions 6,7 since λⱼ≥1−ng and (1−ng)/g>η.

### Shared-label payment

For two points x,y sharing i, prime the notation for y; write v=|y|², q=u+v, B=bb′, W=dL′+d′L−gdd′. By (1) and d²L′/L+d′²L/L′≥2dd′,

    Σ(L−hⱼ)(L′−h′ⱼ) ≥ LL′−hᵢL′−h′ᵢL ≥ (1−2τ)LL′−aW.

Expanding and substituting P=u/b+d gives

    x·y ≥ h·h′−gPP′
        ≥ PL′+P′L−kLL′−gPP′−aW
        = −kB+a(Pb′+P′b+gPP′−W)
        = −kB+a(ub′/b+vb/b′+guv/B) ≥ −kB+a(q+guv/B).             (2)

The mixed terms exceed q by (b′−b)(ub′−vb)/B≥0. The coefficient k is N−1+2τ, not N+2τ.

## 2. A shape-independent angular estimate

For nonnegative lifts vanishing in the same position, the cosine is ≥−c, where

    j=⌊n/2⌋,  l=n−j,     c²=g²jl/((1−jg)(1−lg)).                  (3)

Indeed restrict the Gram matrix to the n remaining generators. Replacing it by I−g11ᵀ can only decrease the bilinear numerator and both squared norms, by nonnegativity. Thus if the original numerator is negative its cosine can only decrease. The replacement is positive definite since ng<1.

Minimize the cosine in that model. A negative minimum −ρ is attained by unit vectors X,Y in this simplicial cone, with ρ<1 since it is pointed. For every generator active in X, differentiating its positive coefficient gives perpendicularity to Y+ρX, and similarly for Y. A generator active in both is therefore perpendicular to both. Project away the span of the h shared generators. The remaining Gram matrix is I−g′11ᵀ with g′=g/(1−hg), by the Schur complement. X,Y now use disjoint nonempty supports of sizes b₁,b₂. Cauchy on the two coefficient sums gives

    ρ² ≤ g′² b₁ b₂ / ((1−g′b₁)(1−g′b₂)).

Increase the sizes to total n−h. The right side then becomes the product of g bᵢ/(1−ng+g bᵢ) for i=1,2. It increases with either size and is maximal at total n and the balanced split (the log of each factor is concave). This proves (3).

For (1) use x₀=x+hᵢzᵢ and y₀=y+h′ᵢzᵢ. Their lifts vanish at i, and each movement is at most η since |zᵢ|<1. Expanding x·y using x₀·y₀≥−c|x₀||y₀| and |x|,|y|≤1 gives

    D=|x−y|² ≤ q+2c√(uv)+8η+4η².                                 (4)

The argument includes a zero corrected vector by the unnormalized inequality. It is the cutoff, not just the quadratic payment, that permits this angular estimate.

### Scalar test for n=6,7

Use τ=10⁻¹⁴, η=10⁻¹³, t=2−10⁻¹² and T=t−9η. Suppose D≥t. With G=1−2r_min and C≥c(G) as below, (4) implies

    T/(1+C) ≤ q ≤ 2−2/N < T,   uv ≥ (T−q)²/(4C²).

By B≤Z² where Z=(1+g−q/2)/2, inequality (2) gives

    D ≤ (2kg−1)q+2kZ²−(1−kg)g(T−q)²/(2C²Z²).                      (5)

This increases with g since kg>1/2, kg<1 and Z increases. At g=G it suffices to prove positivity of

    2Z²[t−(2kG−1)q−2kZ²]+(1−kG)G(T−q)²/C².

Take C=(⌊10¹⁷ c(G)⌋+1)/10¹⁷. Substitute q=(T/(1+C)+(2−2/N)s)/(1+s) and multiply by (1+s)⁴. All five coefficients exceed 6.591·10⁻¹² for n=6 and 5.955·10⁻¹² for n=7 by [exact expansion](check.py). This covers both endpoints and contradicts D≥t.

**Limits of this test.** At fixed g the right side of (5) increases with k and the angular allowance. Even at τ=η=0, t=T=2, C=c(g), q=2/(1+C), it exceeds 2 on reducing either stated r_min by 10⁻¹² (exact outward check in check.py). The scalar endpoints are therefore within 10⁻¹² of the best for this envelope; this is not an impossibility result for the geometry.

## 3. Why eight is different

At n=8, g=1/9, H=I, take h,h′ equal to 1/2 on disjoint four-subsets and zero elsewhere. They satisfy P=2, u=5/9, L=1/2, d=0 and the outer constraints. Their scaled squared distance is 2. The remaining index i passes (1) at both points for **every** nonnegative τ and η. Taking i first even defeats least-index selection. Thus retuning the nonlinear payment cannot separate the closed cells. We change the rule, using a quantitative version of the [five-subset incidence idea](../borsukfix678/PROOF.md).

### Regular model

Work first in the sum-zero subspace of ℝ⁹ on

    ℳ={y : u=|y|²≤8/9,   X=y+b1≥0,   b=(10/9−u)/2}.

These are precisely the scaled regular contact constraints. Set θ=3(b−1/9)∈[0,4/3]. For a second point use primes. Direct expansion gives

    ΣX=1+3θ,    ΣX²=1+θ²,    D=|y−y′|²=2+2θθ′−2X·X′.

If θ>0 put w=X/θ and H₀=Σw=3+1/θ≥15/4. In this section abbreviate H₀ to H (no Gram matrix is used). Then

    Φ(w)=(Σw−3)²+1−Σw²=0,     M=max w ≥ R(H)=H−6+10/H.

For **any** five-position block S let E=Σ_{j∉S}wⱼ. Then

    H ≥ 5−4E/3,       Σ_S w ≥ 5−7E/3.                             (6)

Indeed for H=5−d≤5, 0≤d≤5/4, Cauchy gives H−E≤√(5[(H−3)²+1])≤5−7d/4. The last squared gap is d(5/2−31d/16)≥0. For H≥5 the assertion is immediate.

### A large incidence payment

We construct thresholds t_{Si} for each i∈S, |S|=5, satisfying

    .94≤t_{Si}≤1.064,    Φ(t_S)<0,    t_{Si} t_{Ti}≥1+γ
    whenever S∩T={i},    γ=.000000192.                              (7)

Each incidence has exactly one opposite T=Sᶜ∪{i}. Single out a symbol ∞ and identify the other eight with the vectors of 𝔽₂³. A block A containing ∞ is idle if its four finite symbols sum to zero, active otherwise. Blocks B omitting ∞ form the other class. Each B has exactly one idle neighbour: the missing triple extends uniquely to a zero-sum four-set by adjoining its sum, distinct from all three. Every active A has four B neighbours. Thus the active-to-B graph is 4-regular bipartite, with a perfect matching by Hall (count edges leaving any subset). Use the lexicographically first such matching.

Put c=1+γ/2, l=1−γ/8, s=.94 and v=.979609067. Assign the rows as follows:

| block | incidence | threshold |
|---|---|---:|
| A | ∞ | c |
| idle A | each finite | l |
| active A | matched | (1+γ)/s |
| active A | other finite | v |
| B | towards idle | (1+γ)/l |
| B | matched | s |
| B | three remaining | (1+γ)/v |

Opposite products are 1+γ or c². Substitution gives Φ<−10⁻¹⁴ in all three rows. The matching lets every active row use the same large perturbation, unlike a flow supported on a few cycles. With s fixed, increase v until the active A constraint nearly binds; increasing v hurts A and helps B. The chosen γ is within 10⁻¹⁰ of the limit for this table with s fixed: at γ=1.921·10⁻⁷ and v=.979609066968, both active A and B have Φ>0. For a larger γ either v is at least this cutoff and A fails, or v is smaller and B fails, by coordinatewise monotonicity on [.94,1.064]⁵. No global optimum is asserted in eight dimensions.

### Rule and coverage

A **patch** is a point with θ>0, H≤5.11 and a five-set S with E≤.2 and wⱼ≥.74 for j∈S. Then S is unique. Outside patches choose a largest coordinate of X. On S choose any i∈S with

    wᵢ ≥ t_{Si}−E/2.                                              (8)

To see coverage write U=Σ_S w≥5−7E/3>4.5. From Φ(w)=0,

    Φ(w_S+(E/2)1)=(2U−9)E+4E²+Σ_{j∉S} wⱼ² ≥ 0.

If all tests failed, raising these five entries to t_S would strictly increase Φ: every partial derivative is twice the sum of the other four entries minus 6, positive since U−1.064>3. This contradicts (7). The chosen coordinate is ≥.84.

### Separation

Set δ=8.62·10⁻⁸. Suppose a same-label pair has D≥2−δ, so X·X′≤θθ′+δ/2. At θ=0, X is a unit coordinate vector; the other chosen entry X′ᵢ is at least min(1/9,.84/2.11). This is impossible. Otherwise

    w·w′ ≤ 1+(δ/2)(H−3)(H′−3).                                  (9)

**Two patches.** If the blocks share two or more positions, the product sum is ≥.84²+.74². Otherwise they meet just at i. By (7)–(8) the shared term is ≥1+γ−1.064(E+E′)/2. Each low entry is met by a high entry of size ≥.74, so the total is ≥1+γ. Both contradict (9) since δ·2.11²/2<γ.

**Patch versus maximum outside.** Let w be on S; write M′=w′ᵢ, T=Sᶜ∪{i}, F=Σ_{j∉T}w′ⱼ. The convex function R has tangent 1+.6(H′−5) at 5. By (9), .84M′≤1+(δ/2)·2.11(H′−3), giving H′<5.4 by the tangent bound, then w·w′<z=1.000001.

Each of the four positions outside S has w′ⱼ≥H′−F−4M′≥5−7F/3−4M′ by (6). Hence

    z > w·w′ ≥ s M′+.74F + E(5−7F/3−4.5M′).

The parenthesis is positive. Otherwise substitute M′≥(5−7F/3)/4.5 into the right side, whose slope is s−4.5E>0. This gives z>s(5−7F/3)/4.5+.74F≥5s/4.5>z. Thus sM′+.74F<z. Since M′≥1−7F/15 by (6), this forces

    F < (z−s)/(.74−7s/15) < .2,     H′ < 5+(z/s−1)/.6 < 5.11.

Every w′ⱼ on T is ≥5−7F/3−4M′>5−4z/s>.74, using 4·.74/s>7/3. So the purported outsider is itself on a patch.

**Two outside maxima.** Apply (3) to the regular model: maximum coordinates are precisely zero-lift positions. Thus D≤1.8(u+u′), and with S₀=θ+θ′, p=θθ′ we have S₀≤1+5δ/6. Also Xᵢ≥(1+θ²)/(1+3θ) and similarly for X′ᵢ. Consequently

    1+S₀²−(3+3S₀)p−8p² ≤ (δ/2)(1+3θ)(1+3θ′) < 4δ.

At p=S₀²/4 the left side equals (1−S₀)(4+4S₀+5S₀²+2S₀³)/4, with factor multiplying 1−S₀ between 1 and 4. Decreasing p increases it by at least 3(S₀²/4−p). Hence S₀≥1−4δ and (θ−θ′)²≤32δ/3<.001², so both θ lie in (.499,.501).

The slack in the displayed inequality is ≤8δ. Dividing by p(1+3θ)(1+3θ′) gives

    MM′−R(H)R(H′) ≤ 8δ/[.499(1+3·.499)]² < 10⁻⁶.

Indeed the left side uses only the chosen-product term of the nonnegative dot product. Now 4.995<H,H′<5.005, so .99<R(H)≤M<1.01 and M−R(H)<.000002. Writing S={j:wⱼ≥M/2},

    Σ|wⱼ−M1_S(j)| ≤ (2/M)Σwⱼ(M−wⱼ) = 2H(M−R(H))/M < .0001.

The sum H forces |S|=5. This is a patch, again impossible. This finishes the regular model.

## 4. All nine-contact supports

Write D_f=Σ_{i<j}Δᵢⱼ. It suffices that D_f≤d₀=4.27·10⁻⁸. Indeed

    9g−1=Σ_{i<j} Δᵢⱼ(λᵢ+λⱼ),    (1−D_f)g≤λᵢ≤g,

by Hλ=g1. In the claimed radius range, λᵢ+λⱼ≥1−7g gives D_f≤81ε/(1−63ε)<d₀ for ε=5.27·10⁻¹⁰. Conversely the defect condition alone gives g≤G=1/(9−2d₀).

Use P for orthogonal projection to the sum-zero space, qᵢ=Peᵢ and A=√(I+PΔP) there. This is positive definite since ‖Δ‖≤D_f by summing single edges. The vectors A(eᵢ−λ) have the required Gram matrix, so identify zᵢ with them. As in the [frame comparison](../borsukfix678/PROOF.md), Pλ=−PΔλ yields

    zᵢ−qᵢ=PΔ(eᵢ+λ)/2 + [(I+A)⁻¹−I/2]PΔ(eᵢ−λ).

We have |eᵢ−λ|²≤1−2(1−d₀)g+g≤1 and the bracket norm is <10⁻⁶ by the spectral bounds. Per unit edge weight the first projected vector before halving has norm ≤2G for nonincident edges. For an incident edge ij its squared norm is

    (1+λᵢ)²+λⱼ²−(1+λᵢ+λⱼ)²/9
    ≤(1+G)²+G²−(1+2·.111111)²/9 < 1.03999².

Therefore |zᵢ−qᵢ|≤e=.52d₀. Put K=1+2.1549·10⁻⁸. For any scaled point x, t=|x|,

    2xᵢ ≥ t²−1−g−2et ≥ t²/K−(10/9)K,

since ((10/9)K−1−G)(1−1/K)>e² by rational arithmetic. Keeping the t² term improves on a uniform additive radius loss. Hence y=x/K belongs to ℳ. Pull back its partition: the scaled squared diameter is ≤K²(2−δ)<2−10⁻¹². Undo the √2 scaling.

## 5. Replay and scope

[check.py](check.py) uses fractions for the quartic, the limiting failures, three threshold rows, patch inequalities and frame loss. [verify.py](verify.py) independently covers the two-variable scalar domains by closed boxes (201 and 208 leaves), builds a perfect matching and checks all 126 rows and 315 products, and checks the mixed-case implications by vertex enumeration. In the latter test replace the patch tail by 0 or .2, since the dot-product lower bound is affine in the tail; the second relaxation is empty. It also checks the maximum-product residual and the frame discriminant separately.

Mutation controls: the first script rejects 12 changed scalar parameters. The second rejects relaxing either radius or the angular cutoff in its test, and 1,260 changes of individual incidence thresholds. Rejection means failure of that certificate, not a geometric counterexample. Both run from this directory:

    python3 -B check.py
    python3 -B verify.py
    shasum -a 256 -c SHA256SUMS

The checks certify arithmetic and finite combinatorics, not the proof text. No sampling or unreviewed geometric input is needed.