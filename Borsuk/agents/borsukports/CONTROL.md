# Geometry-led control: weighted hexagon

**Exact fixed-orbit test.** Lower $Y$ to seven labels, retaining $p=3,q=5$, distinct $Y$, repeated $X$, disjoint clique ports. A diameter-one ℝ⁸ set with one active three-port exists. The same design also gives all three individual cuts $(3,2,2)$ at the **same** radii, but two exterior pair distances exceed one. This is neither a disproof nor an exclusion of other seven-label shapes.

**Realization.** Use $Y$'s defect Gram
$$
H=\begin{pmatrix}I&B&0\\B&I&0\\0&0&1\end{pmatrix},\qquad
B=\begin{pmatrix}0&7/10&7/10\\7/10&0&1/50\\7/10&1/50&0\end{pmatrix}.
$$
The eigenvalues of $B$ are $1,-1/50,-49/50$: $H$ is positive semidefinite of rank six. Take $W=H^{1/2}$ restricted to its image (an exact algebraic Euclidean coordinate prescription), with columns $w_j$. Put $Q=I+B,\ k=Q^{-1}\mathbf1=(-19/2,15/2,15/2)^T,\ \alpha=1/\sqrt{12}$, and $g=\alpha W(k,k,1)^T$. Then $g$ is unit and $g\cdot w_j=\alpha$ for all $j$. The $y_j=(w_j-\alpha g)/\sqrt2$ lie in $g^\perp$ and have squared radius $r_Y=11/24$. The off-diagonal positive support of $H$ is a hexagon and an isolated vertex (so the $Y$ unit graph has independence at most two). Its matching complement gives exactly four colours.

In the complementary ℝ³ let $r_X=13/24,\ d=\sqrt{r_X},\ h=(r_X-1/2)/d,\ H_X=d-h,\ \gamma=\sqrt{7/13},\ m=\sqrt{15/52}$. The distinct positions are $D=(0,0,d),\ A=(m,1/2,h),\ B_X=(m,-1/2,h),\ C=(\gamma,0,h)$. Their squared norms are $r_X$; $D$ is universal in $X$, and $A B_X$ is unit. The $C$ distances to $A,B_X$ are short. The labels $(D,C,D,A,B_X)$ give the prescribed 5-cycle. The cross distances to $Y$ are unit.

**Port lift.** Index $i=0,1,2$ by the $X$ singletons $C,A,B_X$. Write their affine barycentric functions as $\lambda_i(x)=L_i+E_i\cdot x$. For $P(x)=(d-x_3)/H_X$, these are $(x_1-mP(x))/(\gamma-m)$ and $(P(x)-\lambda_0(x))/2\pm x_2$, respectively. Let $z=(1,0,0)$ and $q_i=W(Q^{-1}e_i,Q^{-1}e_i,z_i)^T$. The old dot products $q_i\cdot w_j$ equal one on the $i$th label of each triple and, for $i=0$, also on the isolated label; all other dots vanish. Set
$$
c_i=\alpha\, g\cdot q_i=\tfrac1{12}(2k_i+z_i),\quad
V_{ij}=\tfrac12(q_i\cdot q_j-(g\cdot q_i)(g\cdot q_j)),\quad
\Delta=1/12.
$$
Put $e=(\Delta+L_i\mu)/c_i$ and
$$
t_i=\bigl(\mu E_i/2,\ e(q_i-(g\cdot q_i)g)/\sqrt2\bigr).
$$
The radial equation is $\|t_i\|^2=r_Y-L_i\mu$, or
$$
F_i(\mu)=\tfrac14\|E_i\|^2\mu^2+(V_{ii}/c_i^2)(\Delta+L_i\mu)^2+L_i\mu-r_Y=0.
$$
Choose the unique positive root. The exact check bounds it in $(14/100,15/100)$ for $i=0$ and $(10/100,11/100)$ for $i=1,2$, with $e>0$. The actual defects are $\mu\lambda_i(x)$ on $X$, $e\,q_i\cdot w_j$ on $Y$. Thus all required contacts and active exceptions hold exactly, with no cross-distance violation. These are the only choices within the stated fixed ray for each exterior.

**Decision.** $E_0\cdot E_1=E_0\cdot E_2<0$, $V_{01}=V_{02}=-25/4$ and both coefficients $\mu,e$ are positive. Also $\|t_0\|^2+\|t_1\|^2=\|t_0\|^2+\|t_2\|^2>1$ from the rational root bounds. Hence both exterior pairs involving $t_0$ are overlength. The $t_1,t_2$ pair is short: its squared distance is $\mu^2+100e^2/49<1$. Therefore $X\cup Y\cup\{t_0\}$ alone is a legal three-port control (seven colours: use the four-colour matching on $Y$, and share its isolated label's colour with $t_0$); the all-three orbit is infeasible. This tests simultaneous Euclidean lift, not graph realizability from a screened pool.
