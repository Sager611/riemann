# Proved: planar positive-measure ties about an interior point

A planar simplex cell has aperture 120°. Write the width-one support function as h(θ)=1/2+g(θ), with g antiperiodic under π. In the normal/tangent basis the endpoints are (g+1/2,g′) and (g−1/2,g′), so their angular separation is ≥120° exactly when
g²+g′²+|g′|/√3≤1/4. Equality gives exactly 120°. We construct such an h, with equality on an interval and h,h+h″>0.

Set r=1/(2√3), g₀(θ)=r sin θ and f(s)=√(1/3−s²)−r. The inequality for h is |g′|≤f(g). The disk g₀ satisfies it globally (g₀²+g₀′²=r², |g₀′|≤r). Near 0 let s solve s′=f(s), s(0)=0. It is odd since f is even; scalar comparison gives s≥g₀ for small positive θ. The difference and its first two derivatives are O(θ³), O(θ²), O(θ) by the matching initial derivatives.

Take a smooth even cutoff χ(θ/a), equal to 1 near 0, supported in |θ|<a and nonincreasing for θ≥0. Patch g=g₀+χ(s−g₀) near 0, copy by antiperiodicity near π, and keep g₀ elsewhere. On the positive half of the patch, the cutoff derivative term is nonpositive, so g′≤(1−χ)f(g₀)+χf(s)≤f(g) by concavity. There g′>0 for small a by the C¹ bounds. Symmetry gives the inequality on the rest. The C² perturbation is O(a), so h>0 and h+h″>0 (the disk has h≥1/2−r and h+h″=1/2). Hence h is the support function of a strictly convex width-one body with 0 interior.

No strict capture is possible for any frame, since every unit chord has angular separation ≥120°. In the saturated patch near 0, det(x,y)=g′>0 and the angle from x to y is exactly 120°. The first endpoint's polar angle has positive derivative (h+h″)h/|x|², so the angles of the uniquely matching cone sweep an interval. This gives positive Haar measure of weak-only capture for one label. The origin here is not required to be the circumcentre.
