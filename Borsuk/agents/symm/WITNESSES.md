# Defect audit (exact formulas; decimal values only for scale)

For specified contacts spanning \(W\), write \(x=(w,b)\), \(h=|b|\). Use squared orbit diameter \(D^2(X)=\sup_{x,y}(|w-w'|^2+(h+h')^2)\), **including** \(x=y\). Defect is \(D^2-1\). Rotation fixes contacts, and \({\rm Sat}(\operatorname{conv} X)\subset\operatorname{conv}({\rm Sat}\,X)\), so taking a hull does not change \(D\).

| Witness | Exact $D^2$ | Decision |
|---|---:|---|
| ℝ⁵ shifted fan's $b_\pm$ (§Asymmetric test of [q10phase](../q10phase/REVIEW_REQUEST.md)) | $4/3$ | A fixed frame fails; rotating the axis to $f_0$ works. Neither extra point can enter a core with $D^2<4/3$; their unit edge needs two patch colours. |
| ℝ⁶ three circles (§5 of [n6row4](../n6row4/REVIEW_REQUEST.md)) | $109/100$ | Outside the small-defect subcase, but a certified frame works. One axial sign per circle gives an orbit-compatible core; the other signs form a subunit patch. |
| ℝ⁸ implemented 250-point shallow-latitude screen (§B of [n8row4](../n8row4/REVIEW_REQUEST.md)) | formula below, ≈ $1.1302$ | Outside $65/64$. Excludes the two stated cutoff ranges, not the existing intermediate cutoff. |
| ℝ⁸ orthogonal latitude join (§Next discriminator of [n8row4](../n8row4/REVIEW_REQUEST.md)) | $3/2$ | A specified frame works. A core at any smaller cap omits an entire latitude (diameter one). Overlapping axial supports were proposed in that note, not a completed witness there. |

- $b_\pm$ have unscaled transverse norm $1/\sqrt3$ and $w=0$. Their self-orbit diameter squared is $4/3$, the maximum $4r$ allowed anywhere in the ball.
- Three circles: let $h=3/20$, $t=1/22$, $a^2=1/4-t^2$, $q^2=h^2+t^2$. Opposite axial signs in the same group give $4a^2+4q^2=1+4h^2=109/100$. Different groups give $2a^2+4q^2<1$. Same-sign traces have squared orbit diameter $4q^2<1$; contact distances are unchanged. Keeping the contacts and all positive signs proves the split claim (negative signs' distinct-group distances are also bounded by $2a^2+4q^2$).
- The 250-point screen uses $h=7/50$ and $t=j/10^6$, $1\le j\le61$. Put $\theta_*=2\arctan(61/10^6)$. The maximum is
  \[
   D^2=\frac58+\frac{49}{2500}+\frac{7\sqrt2}{75}+\frac{3\cos\theta_*+\sin\theta_*}{6\sqrt2}.
  \]
  Indeed, each high axial component has squared norm $11/72$, and the shallow axial components have squared norm $1/4$. For each high point its absolute axial dot products with the two basis axes are $1/(2\sqrt2)$ and $1/(6\sqrt2)$ in some order, both positive before the shallow signs. The greatest high–shallow axial squared gap is $29/72+(3\cos\theta+\sin\theta)/(6\sqrt2)$ at the largest parameter ($\cos\theta-3\sin\theta>0$ throughout). Add $(h+\sqrt2/3)^2$. Shallow–shallow orbit distances squared are at most $1+4h^2=674/625$; high–high, self and contact cases cannot exceed the displayed maximum.
- Orthogonal join: axial squared separation $1/2$, the two heights both $1/2$, actual cross squared distance $1$ (orthogonal transverse subspaces). Every cross orbit distance reaches squared $3/2$. A compatible core cannot meet both latitudes.
