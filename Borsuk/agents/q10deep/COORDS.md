# Exact fixtures (normalized radius 1, diameter √3)

Use W contacts `a₀=(1,0)`, `a₁=(-1/2,√3/2)`, `a₂=(-1/2,-√3/2)`, and Π axes `e₀,e₁,e₂`. Include the three contacts in each set below.

## Two orthogonal bundles (27 points)

Set `ρ=1/50`, `r=√(3/4−ρ²/2)`, `U={±(1,0),±(0,1),±(3/5,4/5)}`. For `i=0,1` and `(u,v)∈U` include

- `xᵢ(u,v)=(ρ(u,v),r eᵢ)`;
- `yᵢ(u,v)=(0,−r eᵢ+ρ(u eᵢ₊₁+v eᵢ₊₂))`, indices mod 3.

Each `xᵢ–yᵢ` pair has squared distance `4r²+2ρ²=3`; all other noncontact pairs have squared distance `<2` (also contact–noncontact). These are two disjoint K₆,₆ components at any squared threshold in `[2,3]`.

## Mycielski five-cycle (14 points)

Use `c=e₂`, and `gᵢ=(cos(2πi/5),sin(2πi/5),0)`, `0≤i<5`; angles specify exact algebraic numbers. Put

`κ=(1+√5)/4`, `R=√(3/(2(1+κ)))`, `a=(2−R²)/(2κR)`, `b=√(3/4−a²)`.

Include apex `h=(0,−c)`, rim `uᵢ=(0,Rgᵢ)` and clones `vᵢ=(−b a₀,agᵢ+c/2)`. The noncontact diameter edges are `uᵢ–uᵢ₊₂`, `vᵢ–uᵢ±₂`, and `h–vᵢ` (modulo 5). All other noncontact pairs and all contact–noncontact pairs have squared distance `<14/5`. No further points or pins.

## Inherited inputs

- [R4 §4](../q10phase/REVIEW_REQUEST4.md): 11-point retain-or-borrow fixture (all eight extra coordinates and pin equations).
- [R3 §§2–3](../q10phase/REVIEW_REQUEST3.md) and [`raw`](../q10phase/bottom_cert.c): full shell/tip/extra-orbit blocker and rational angle menu. For the peeling subgraph use the `v=0` level and the first six consecutive mesh directions at or after the angle perpendicular to `proj_(eᵢ⊥) c` (in cyclic order), for any i minimizing `|eᵢ·c|`. If the projection vanishes, start at angle zero. Take those six on the positive axis circle and their six exact antipodes from the negative circle.
