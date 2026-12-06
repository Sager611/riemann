A closed top cell has diameter exactly \(1\), and the specified tie rule keeps the distance-\(1\) pair in that cell.

Write \(e=a_0\) and choose a unit \(u\in W\) with \(a_1=-e/2+\sqrt3\,u/2\) and \(a_2=-e/2-\sqrt3\,u/2\). Take \(K\) to be the three contacts together with the full orbits
\[
(w,r)=\left(\frac{\sqrt3}{12}e+\frac14u,\frac12\right),
\qquad
(w',r')=\left(\frac{7\sqrt3}{30}e-\frac1{10}u,\frac25\right).
\]
Both orbits have squared norm \(1/3\), and their diameters are \(1\) and \(4/5\). The squared distances to the contacts are constant on each orbit:
\[
\begin{array}{c|ccc}
 &p_0&p_1&p_2\\ \hline
(w,rS^2)&1/2&1/2&1\\
(w',r'S^2)&1/5&1&4/5
\end{array}
\]
These entries follow from \(2/3-2a_i\cdot w/\sqrt3\) and its primed version. The contacts are mutually at distance \(1\), and the maximum squared distance between the orbits is
\[
|w-w'|^2+(r+r')^2=\frac{19}{100}+\frac{81}{100}=1.
\]
Thus \(K\) is compact, invariant, and admissible.

For any allowed fan orientation, set \(v=(3c+4f_0)/5\). The points \(x=(w,rv)\) and \(x'=(w',-r'v)\) attain the inter-orbit distance \(1\). Their scores satisfy
\[
\begin{array}{c|c|c}
 &\text{top scores}&\text{bottom scores}\\ \hline
x&A_0=A_1=\sqrt3/6+3/10>A_2&(1/2,-7/10,-7/10)\\
x'&A_0=7\sqrt3/15-6/25>\max(A_1,A_2)&(-2/5,14/25,14/25)
\end{array}
\]
In both rows \(A_0\) strictly exceeds every bottom score; in the second row this uses \(7\sqrt3>12\). Hence both points lie in the closed \(A_0\) cell, and the first-maximum rule assigns both to \(A_0\).

**Verdict:** The uniform \(T<1\) claim is false even on the invariant subclass. No transverse rotation of the \(\phi=0\) fan repairs this witness. This does not rule out unrestricted six-colouring.
