# Q10 pilot: can transverse symmetry defeat the aligned six-fan?

One proof/falsification test at the equilateral three-contact endpoint in ℝ⁵. No search, code, external calls or follow-up. Give a short checkable result, or isolate the first missing inequality. No speculative solution to Borsuk.

ℝ⁵ = W² ⊕ Π³. The a_i (i=0,1,2) are unit vectors 120° apart in W, p_i=(a_i/√3,0). K is compact, contains the three p_i, lies in the ball of radius 1/√3 about 0, and diam K ≤ 1. Test K invariant under all rotations of Π fixing W. An orbit is (w,rS²), r≥0. Self-compatibility requires 2r≤1. Two orbits coexist iff |w−w′|²+(r+r′)²≤1, in addition to their individual constraints (including distances to the contacts).

Rule: aligned fan, φ=0 in agents/rows58/aligned_fan.py. Fix unit c∈Π and three unit f_j 120° apart in c-perp. Top cells maximize A_i=2 a_i·w+c·b; bottom cells maximize B_j=−c·b+2 f_j·b (all six scores compete). The full family may rotate c and all f_j together after seeing K. For invariant K any transverse rotation gives the same part diameters. Use closed maximizer cells first. Practical tie rule: first maximum in order A_0,A_1,A_2,B_0,B_1,B_2.

Test the explicit claim: there exists one T<1 such that on **every** invariant admissible K each closed cell cuts K in diameter ≤T. It is enough to decide whether there exist two compatible orbits and co-cell points at distance exactly 1 (compact parameter domain; include r=0, coincident orbits, ties). With r,r′>0 equality forces opposite transverse vectors. Falsify first. An exact obstruction must certify orbit diameters, norms, all contact distances, co-cell scores, and say whether tie-breaking removes it or nearby same-colour pairs still approach 1. A positive answer must justify strictness/compactness; a partial answer must precisely separate top/bottom cases. Distinguish the invariant subclass, the φ=0 family and unrestricted six-colouring throughout.

Decision: a robust witness kills this transverse-rotation rule on all inputs; a strict gap clears all invariant orbit hulls and directs the next test to asymmetric inputs. Stop at the first decisive witness, proof, or explicit remaining equality case.
