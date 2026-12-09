# Wave 2: short-edge coverage with own colours is false

**Claim (exact certificate, fresh review requested).** At r=1/3 and T=999/1000 an admissible 21-point set has no O⊂Q that is same-owner independent, covers every short far edge, and hits every odd cycle among the *originally shallow* points. It does have ordinary V2, and using actual lists it even has an extension covering every short edge by a contact colour. This kills the strengthened split, not V2, PLE or Open3.

## Geometry

Let (p₀,p₁,p₂) in W and (f₀,f₁,f₂) in Π be centred equilateral triples with Gram diagonal 1/3 and off-diagonal −1/6. The contacts are the p_i. Give the following six representatives in basis (p₀,p₁,f₀,f₁), all numerators divided by 10⁸. Simultaneously turn both planes by 120° twice to obtain phases i=0,1,2. On each coefficient pair the turn is (a,b)↦(−b,a−b).

| role | coefficients before division | owner at i=0 |
|---|---|---|
| Z | 100, 0, 86732519, −22568011 | 0 |
| Z′ | −100, −100, 86732612, −22567872 | 2 |
| A | 71527502, −14226399, −17326818, 49942510 | 0 |
| B | −42984533, 14011234, −90126842, −80525846 | 1 |
| C | 42984533, 56995767, 28922908, 96451199 | 1 |
| D | −71527502, −85753901, −69347099, −27389829 | 2 |

`wire.py` recomputes all pair distances and lists. The squared norm of an integer coefficient row is `(a²−ab+b²+c²−cd+d²)/(3·10¹⁶)`. For a short edge it tests the sign of the Π dot product and, if negative, compares its square to `(7/40)² |b_x|² |b_y|²`. No floating-point comparison. Contacts have distance 1 and mean squared distance to any centre y equal to 1/3+|y|²; all 18 other points are strictly inside the ball and in the patch. All pair distances ≤1; owners unique, shifted by i mod 3 in phase i. Far graph on the patch: 57 edges, six short. In particular, writing H for far same-owner edges and S for short far edges, each phase has

    Z —H— A —S— B —H— C —S— D —H— Z′.

All 18 patch points are in Q by the H edges. All six roots Z,Z′ are shallow (|u|²<d²(1/3)=13/100), and *every* pair of roots from distinct phases is far. These facts, not equality with a prescribed full edge set, are checked.

## Obstruction

If a phase had both Z,Z′ in O, its H edges would exclude A,D. Covering its S edges would put both B,C in O, contrary to B—H—C. Each phase therefore leaves a shallow root outside O. The three remaining roots are a triangle. Thus the obstruction applies even to the weaker demand to hit only originally shallow odd cycles. The wire is the binary consequence `¬O_Z ∨ ¬O_Z′`; the tripartite root gadget needs a full phase in O.

## Actual lists rescue the example

Exterior consists of the contacts only, frozen to 0,1,2 (proper). A patch colour j<3 is available exactly when distance to p_j is <T. Both roots have all five colours. In phase 0 the forbidden sets of A,B,C,D are {1},{0},{2},{1}; in phase i shift only contact colours by i mod 3. `wire.py` checks the following on the full exact far graph, not just the obstruction edges. Each tuple is in order Z,Z′,A,B,C,D.

| phase | own-list V2, short cover dropped | frozen-list extension, all short edges covered |
|---|---|---|
| 0 | (0,2,3,1,3,4) | (1,1,0,2,1,2) |
| 1 | (3,3,1,2,4,0) | (4,4,1,0,2,0) |
| 2 | (4,4,2,3,0,1) | (3,3,2,3,0,1) |

Hence one can release the blanket short-edge requirement or let some endpoints use non-owner contact colours; these are distinct repairs on this set. Neither repair is a uniform theorem. A uniform finite extension at one T would give compact class diameters ≤T by the existing bridge. This finite counterexample to the stronger requirement is already compact.

## Replay

`bash .scratch/memcap.sh 290 30 uv run --no-project --with numpy python -B -O Borsuk/agents/xcross/wire.py` (single-thread env, UV_OFFLINE=1). A fixed constrained pilot for the two-short wire gave minimum required distance² .999321515 (numerical); inward scaling and rounding produced the table, and are not trusted by the certificate. No SAT solver is needed for the obstruction or either repair.
