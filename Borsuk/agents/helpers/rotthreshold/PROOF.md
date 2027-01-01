# Exact uniform diameter of the two-ring envelope

**Proved.** For $157/500\le r\le1/3$, put $q=\sqrt{1-1/(4r)}$, $k=1-2q$, and $F(k)=k-3k^2+k^3$. The maximum envelope diameter over feasible ring pairs is $1+F(k)$. This is an envelope result, not a sharp bound for the rotation hull itself.

## Setup

In a meridian use $n(t)=(\cos t,\sin t)$, $R=\sqrt r$, $\theta=\arcsin(1/(2R))$, $g=3\theta-\pi$. Reflect the axis if needed. The centres are $N=(a,u)=Rn(\phi)$, $Q=(-b,v)=Rn(\pi-\beta)$ and their primed reflections across the axis. The ring conditions give $0\le\phi\le g$, $\pi-2\theta+\phi\le\beta\le\theta$. Thus $L=|N-Q'|=2R\cos((\beta-\phi)/2)\le1$, and $v\ge R\sin(\pi-2\theta)=q$. These are the constraints in `../../borsukten4/REVOLUTION.md`, §§2–3.

The meridian of $D$ is the intersection of the origin-centred radius-$R$ disk and the four unit disks with these centres. Indeed, the farthest point on a ring is at opposite azimuth. Meridional widths suffice for the diameter by rotational symmetry. Reflection and evenness of width reduce to $t\in[0,\pi/2]$; write $n=n(t)$, $m=(-\cos t,\sin t)$, $W(t)=h_D(n)+h_D(m)=h_D(n)+h_D(-n)$. We have $0\le k\le1/10$ since $q^2\ge32/157>81/400$. Also $k=2\int_{\pi/3}^{\theta}\sin s\,ds\ge\sqrt3(\theta-\pi/3)$, so $g\le\sqrt3 k$ and $\theta\le\pi/3+1/(10\sqrt3)<5\pi/14<3\pi/8$.

## Low angles: width at most $1+k/2$

Let $n(\gamma)=(N-Q')/L$, so $\phi\le\gamma\le\beta$. Between two unit normals separated by at most $\pi/2$, each intermediate unit normal is their nonnegative combination with each coefficient at most 1 (sine interpolation).

- $0\le t\le\gamma$: the disk at $N$ gives $W(t)\le1+h_{D-N}(n)$. At the three normals $n(0),n(\phi),n(\gamma)$, the support of $D-N$ is bounded by $R-a,0,1-L$, respectively, by the radius cap and the disk at $Q'$. Interpolate on either side of $\phi$.
- $\gamma\le t\le\beta$: use the disk at $Q'$ to get $W(t)\le1+h_{D-Q'}(-n)$. At $-n(\gamma),-n(\beta)$ the bounds are $1-L,0$, by the disk at $N$ and the radius cap.
- Set $\lambda=2\theta-\beta$. For $\beta\le t\le\lambda$, the same disk at $Q'$ and the radius cap give $W(t)\le1+R(1-\cos(t-\beta))\le1+2Rg^2$.

All errors are at most $k/2$: $R-a\le Rg^2/2$, $2Rg^2\le2\sqrt3 k^2\le k/2$, and $L\ge2R\cos(\theta/2)=1/\sqrt{1+k}\ge1-k/2$.

## High angles: exact maximum $2B_y$

Set $\alpha=\pi+\beta-2\theta$, $\tau=\pi/2+\beta-\theta$, $B=Rn(\alpha)=Q'+n(\tau)$ (the chord from $Q'$ turns through $2\theta$). Here $\beta\le\lambda=\pi-\alpha\le\tau\le\pi/2\le\alpha\le\pi-\beta$: use $\beta\ge\pi-2\theta$ and $7\theta<5\pi/2$ for $\lambda\le\tau$. In particular $B_x\ge Q_x, B_y\ge v$.

$B\in D$: the cap and disk at $Q'$ are tight; $Q$ is closer than $Q'$. Its distance to $N'$ is no larger than $Q$'s, because $0\le\alpha+\phi\le\pi-\beta+\phi\le\pi$ and chord length increases there. The centre $N$ is closer than $N'$. The two tight outward normals $n(\tau), n(\alpha)$ show $B$ supports every angle in $[\tau,\alpha]$.

- For $\lambda\le t\le\tau$, $\pi-t\in[\tau,\alpha]$, hence $h_D(m)=B\cdot m$. The disk at $Q'$ bounds $W(t)\le1+(B-Q)\cdot m$. This increases up to $t=\tau$, where equality holds and the width is $2B_y\sin\tau$.
- For $\tau\le t\le\pi/2$, both $t$ and $\pi-t$ are in $[\tau,\alpha]$, so $W(t)=2B_y\sin t$. The pair $B,B'$ attains $2B_y$.

At fixed $r$, $B_y=R\sin(\pi+\beta-2\theta)$ decreases in $\beta$, with maximum at $\phi=0,\ \beta=\pi-2\theta$. Writing $\eta=\pi/2-\theta$, then $\alpha=4\eta, v=q=\sin\eta, B_y=\sin(3\eta)-q=2q-4q^3$. Thus $2B_y=1+F(k)\ge1+0.7k$, dominating low angles. For any given pair the proof also gives exact diameter $2B_y$ whenever $2B_y\ge1+k/2$.

## The extremal rings really occur in a centred width-1 body

Use $N=P=(R,0),\ \beta=2\eta,\ v=q$ as above. Put $T=\arcsin(2v)$, $C=Q'+n(T)/2$ (on axis). The upper-half support point map is
$$
 p(t)=
 \begin{cases}
 P &0\le t\le\eta,\\
 Q'+n(t)&\eta\le t\le T,\\
 C+n(t)/2&T\le t\le\pi-T,\\
 Q&\pi-T\le t\le\pi-\eta,\\
 P+n(t)&\pi-\eta\le t\le\pi .
 \end{cases}
$$
Reflect below the axis. Adjacent values match, and $p'=\rho n'$ with $\rho\ge0$. Since $p'(s)\cdot n(t)=\rho(s)\sin(t-s)$, the support in direction $n(t)$ occurs at $p(t)$. Reflection gives $p(t)-p(t+\pi)=n(t)$, so the hull has width one. It lies inside $B(0,R)$: on the $Q'$-arc, $T\le3\eta\le\pi/2$ by $\sin(3\eta)-2v=v(1-4v^2)\ge0$, so $|p(t)|^2=r+1-2R\cos(t-2\eta)\le r$. On the $P$-arc use $\cos t\le-\cos\eta$; on the $C$-arc the squared norm is affine in $\cos t$, so its maximum is at an endpoint already in the ball. $P,Q,Q'$ contain the origin in their convex hull and all touch the sphere. Revolving this symmetric planar body preserves width one and the circumradius, and supplies both full contact rings.

## Endpoint proximity and threshold

At $k=0$ the constructed meridian is the Reuleaux triangle, and the envelope equals it: a strict superset of a width-one body has diameter greater than one by a separating support direction. Put $R_*=1/\sqrt3$, $\epsilon=(1+1/(3\sqrt3))k$. The displacements of the four disk centres from the endpoint are at most $\epsilon$: each polar angle moves by at most $3(\theta-\pi/3)$, and $R_*-R\le(\theta-\pi/3)/3$ by differentiating $1/(2\sin\theta)$. For $s=\min\{R/R_*,(1-R_*)/(1-R_*+\epsilon)\}$, both $sD\subseteq D_*$ and $sD_*\subseteq D$. For any centre $c$ in the target envelope the distance after scaling is bounded by $s(1+\epsilon)+(1-s)|c|\le1$, and the cap also holds. This gives Hausdorff distance at most $R_*(1-s)$.

$h=1/3-r=k(2-k)/(3(3+2k-k^2))$. The inequality $F(k)\le(9/2)h$ follows after cancellation from $11k+8k^2-10k^3+2k^4\ge0$, with the coefficient sharp as $k\downarrow0$ by $B,B'$ above.

Let $x=1/4000001$, $k_-=x+3x^2+17x^3+120x^4$, $k_+=k_-+x^4$. The rational threshold is $r_0=1/(3+2k_--k_-^2)$. Exact substitution gives $F(k_-)<x<F(k_+)$: with $M=4000001$, $d=M^4$, $p=M^3+3M^2+17M+120$ and $J(z)=Mz(d^2-3dz+z^2)$, integer comparison gives $J(p)<d^3<J(p+1)$. Since $F'>0$ on $[0,1/10]$, the optimal real threshold is $1/(3+2k_*-k_*^2)$ where $F(k_*)=x$, strictly between $1/(3+2k_+-k_+^2)$ and $r_0$.
