# Result

**Proved.** For $157/500\le r=R^2\le1/3$, the maximum diameter of $D$ over feasible full-ring contacts is
$$1+F(k),\qquad k=1-\sqrt{4-1/r},\qquad F(k)=k-3k^2+k^3.$$
The rotation hull lies in $D$. No diameter-line or rotation-hull hypothesis is needed.

**Proved.** Put $x=1/4000001$ and $k_0=x+3x^2+17x^3+120x^4$. The rational threshold
$$r_0=\frac1{3+2k_0-k_0^2}$$
gives $\operatorname{diam}D\le1+x$ for $r\ge r_0$. It is within $2x^4/9$ above the optimal real envelope threshold (replace $k_0$ by the root of $F(k)=x$ in $[0,1/10]$). The uniform linear coefficient $9/2$ on $1/3-r$ is sharp for $D$.

**Evidence (proved):** [PROOF.md](PROOF.md) splits the meridian widths using both supports. The equality pair is $R(\cos(4\eta),\pm\sin(4\eta))$, $\eta=\arccos(1/(2R))$, for contact angles $0,2\eta$. The same file constructs a centred width-one solid realizing those contacts, gives a two-way radial rescale to the endpoint RT solid, and records the exact integer threshold check.

**Scope:** Envelope sharpness does not imply rotation-hull sharpness.
