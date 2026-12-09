# Four simultaneous loan forks with no direct conflicts

Use the eight points and `a,H` from [COORDS_OCTAHEDRON.md](COORDS_OCTAHEDRON.md), now numbered 0–3. For each unordered transverse edge \(ij\) add \(m_{ij}=((\lambda-\mathbf1/4)/\sqrt2,(q_i+q_j)_\Pi/2)\). The first coordinate is written in the isometric contact coordinates \(V=\mathbf1^\perp\subset\mathbb R^4\) with \(p_i=(e_i-\mathbf1/4)/\sqrt2\). Use \(u=(2+\sqrt2)/4\).

| Edges \(ij\) (opposite in pairs) | \(\lambda(m_{ij})\) | Unique nearest |
|---|---|---|
| 01, 23 | \((u,1-u,0,0)\) | 0 |
| 02, 13, 03, 12 | \((0,0,u,1-u)\) | 2 |

This defines all 14 points. Equivalently, write a point as two simplex barycentric vectors \((\lambda,B)\), for the axial and transverse tetrahedra respectively. The new \(B\) is uniform on \(\{i,j\}\), a contact has unit axial barycentric vector and uniform transverse vector, and a \(q_i\) has the reverse. The distance squared of any pair is \(5/4-\lambda\cdot\lambda'-B\cdot B'\), since every point has squared norm \(3/8\). See [REVIEW_REQUEST.md](REVIEW_REQUEST.md) for all cross-distance checks and the surviving rolled frame.
