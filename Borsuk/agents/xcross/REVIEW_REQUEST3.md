# Wave 3: one owner always needs at most three colours

**Submitted for fresh review.** On the full row at T=999/1000, every owner cell of the patch has a 3-colouring by a rotated 120° b-fan. Consequently actual PLE holds for any patch whose far graph is ordinary 4-critical, and no such graph can be a minimal actual-list obstruction. An exact 18-point example shows one owner with actual lists {0,3,4} can still need all three (an induced C₅). General PLE remains open.

## 1. Whole-row single-owner fan

Use the wave-1 notation, r∈[1521/5000,1/3], ε=1−T². Fix a closed owner cell. Contact gaps are ≤M=arccos(1−1/(2r)) and ≥360°−2M. Put c=1/(2r)−1≥1/2. For x,y in the cell, write (a,b)=(|u_x|,|b_x|), (a′,b′) similarly, s=|x|², s′=|y|². Write ω,φ for the W and b angles (zero W vectors contribute zero). Then cos ω≥−c. Exact identity:

    1−|x−y|² = (1+c)(2r−s−s′) + c[(a−a′)²+(b−b′)²]
               + 2aa′(cos ω+c) + 2bb′(cos φ+c).

For a far pair, either cos φ≤−c (angle ≥120°) or the last term is nonnegative and cos φ+c≤8ε since bb′>1/16. Hence every same-owner far b-angle is >118.9° (cos 118.9° > −1/2+8ε). Only *bad* edges with φ<120° can share a sector. For these all terms are nonnegative and (c−1/2)/8<ε; hence r≥1/(3+16ε)>.3298, M<122°, both endpoint squared norms >.3284, and |a−a′|<.064. The identity also gives cos ω≤−1/2+ε/(2aa′) when aa′>0.

**W length cap.** If a≥.32 then a′≥.256, so ω>118°. The owner cone has span <122°; each endpoint is within 4° of its respective bounding ray. Every contact gap exceeds 116°, so the angle from u_x to the contact across its owner is between 170° and 183° (its offset toward the bounding ray exceeds 54° and is <61°). Thus x·p_j<−.98|u_x|√r for that contact, contrary to x·p_j≥(s+r−1)/2: .98·.32√(.3298)>(1−.3284−.3298)/2. Both W lengths are therefore <.32.

**Three types, cross-angle bound.** Orient each bad edge start→end counterclockwise through its shorter b-arc (length in (118.9°,120°)). Low type: one W length <.098, hence both <.162. Otherwise high type, subdivided by whether start precedes end in the W cone's angular order or the reverse. Each high edge has ω>113°, so any start x and end y from the *same* high type have W separation >2·113°−122°=104° by angular order. Claim: within any one type, every start/end cross b-angle is <131°. In fact if ≥131°, using cos 131°<−.656 and s₀=.3284 gives:

- Low type: |x−y|²>2s₀+2[.656(s₀−.162²)−.162²]>1.
- High type: since cos 104°<−.24, |x−y|²>2s₀+2[.656√(s₀−a²)√(s₀−a′²)+.24aa′]>1. The bracket is separately concave in a,a′∈[.098,.32]; check the four corners by squaring (exact fractions).

**Rotation capacity.** In one type any two starts have circular separation ≤12.1° or ≥109°: a shorter counterclockwise separation strictly between these sends the second edge's end between 131° and 229° from the first start, contrary to the cross bound. Separation ≤12.1° is transitive here (24.2°<109°), giving clusters. At most three clusters since four representatives would have four cyclic gaps ≥109°. Each cluster fits an arc of length ≤12.1° (unwrap about one member; the extreme members are still ≤12.1° apart). In the rotation period 120° a bad edge blocks only an interval contained in [start−1.1°,start] modulo 120°. Each cluster therefore blocks ≤13.2°, and all types together block at most 3·3·13.2°=118.8°<120°. A rotation outside these windows gives three independent half-open b sectors. Edges of angle exactly 120° cannot violate them. Choice of rotation is per cell and per finite set, not common to three owners. `owner.py` checks the inequalities with rational arithmetic (Machin π enclosure, Taylor remainder for cos).

## 2. Actual lists and one-edge repair

Each patch list contains the shared 3/4 and every closed owner by L2′. If the patch is in one cell, use the fan above, with that owner's colour and 3/4. More generally, suppose G−xy is 3-colourable and x,y have distinct available contact colours. If xy is already bichromatic, any one independent colour class can take available contact colours, with the others shared. Otherwise let the class containing x,y take available contact colours, choosing them distinct at x,y; xy is its only edge in G. Again the other two classes take 3/4.

A connected ordinary 4-critical graph (all proper subgraphs 3-colourable) has such a repairable edge unless its vertices all have the same singleton contact list: two nonempty contact sets on an edge fail to permit distinct choices exactly when both equal one singleton. In the singleton case the vertices have a common closed owner, so §1 already 3-colours the graph. This applies also to a 4-critical subgraph on fixed inherited lists. An actual-list critical core can contain ordinary 4-critical proper subgraphs; their successful repairs need not amalgamate. The bare-critical route is closed, not the general one.

**Small-W full lists.** If a=|u_x|≤1/25, then all five colours are available. For any exterior e with t=|b_e|≤1/4, −x·e≤a√(r−t²)+|b_x|t. This bound is increasing on [0,1/4] since |b_x|>1/4 and √(r−1/16)>1/25. Therefore |x−e|²≤2/3+2[(21/40)/25+(26/45)/4]<T². No witness of any frozen colour can remove one.

## 3. Exact falsification of rigid-owner bipartiteness

At r=1/3 use equilateral p_i,f_i in W,Π (diag Gram 1/3, off −1/6), basis (p₀,p₁,f₀,f₁) and divide all coefficients by 10⁸. Contacts p_i. Five patch rows (34641016,0,X,Y) with (X,Y) listed in `owner.py:PENTAGON`. For each row add two exterior points: W=(87728373/10⁸)p_j (j=1,2), b=−19/40 times that patch row's b. These ext witnesses have the indicated owners. Exact all-pair check gives diameter 1, ball, actual cutoff and proper frozen exterior. The contact mean squared distance to any centre y is 1/3+|y|², so r is minimal. Each patch point has actual list {0,3,4}; far patch edges are precisely the five pentagon diagonals. They form C₅, requiring three colours, not a PLE falsifier.

Replay: `bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -B -O Borsuk/agents/xcross/owner.py` (single-thread env, UV_OFFLINE=1). Uniform finite sufficient cases transfer to compact sets when applicable to their finite subsets with contacts adjoined, by the existing finite-margin bridge (diameters ≤T). The exact pentagon is already compact.
