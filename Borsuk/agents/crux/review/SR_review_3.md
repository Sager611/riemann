# Fresh reviewer 3, Theorem SR + Lemma P (SR_note.md, repaired version), 2026-12-02 08:00 UTC

NO GAPS

Lemma P and Theorem SR are valid under the supplied supporting facts.

1. **Lemma P.** The compact set \(\overline V\) is closed in \(\partial K\cong S^{n-1}\), hence has covering dimension at most \(n-1\). The finite open cover therefore admits a finite closed refinement of multiplicity at most \(n\). Assigning each refinement member to **one** containing \(O_k\), then regrouping, cannot increase multiplicity: membership in distinct regrouped sets requires membership in distinct refinement members. Each \(A_k\subset O_k\), so its diameter remains \(<1\).

2. **Choice of \(\eta\).** Every nonempty \(A_k\) is compact. Since \(\operatorname{diam}K=1\) and \(A_k\) contains no diametral pair, \(\operatorname{diam}A_k<1\); thus M1 follows. Compactness and the empty common intersection give M2. An empty class makes M2 automatic, with \(N_t(\varnothing)=\varnothing\).

3. **Weights and \(H\).** Truncation makes every \(d_k\) finite and continuous, including \(d_k\equiv4\eta\) for empty classes. M2 guarantees some \(d_k(y)>3\eta\), hence \(\sum\nu_k(y)>0\). W1 follows directly from the thresholds; W2 follows from M1. Wherever \(\tau<1\), proximity to \(\overline V=\bigcup A_k\) guarantees that \(\widehat\phi\) is defined. The identity \(\|H\|_1=1-\tau\) proves continuity across \(\tau=1\).

4. **\(\Psi\) and condition P.** Both formulas give probability vectors. They agree on \(Y\cap(-Y)\), where \(\tau=0\), so closed-set pasting applies. Every antipodal pair in \(B\) has at least one member in \(Y\). The two cases given therefore exhaust all possibilities, up to interchanging \(u\) and \(-u\); W1 and W2 establish disjoint supports.

5. **Odd map and Q.** Disjoint probability-vector supports imply \(c\ne0\), while \(\sum c_k=0\). The simplex’s unique linear relation then implies \(G_0\ne0\). The displayed inner-product identity is correct. Consequently, target-cover membership selects a positive maximal coordinate of \(c\), necessarily belonging to \(\operatorname{supp}\Psi(u)\). Continuity and oddness follow directly.

6. **Odd extension.** \(B\) is closed and invariant. Tietze extension and odd averaging preserve the prescription there. Compactness supplies an invariant subcomplex neighbourhood inside the nonvanishing neighbourhood. The remaining simplex extensions have no obstruction in the stated dimensions, and pairing simplices preserves oddness.

7. **Saturation and Proposition N.** Every non-singleton cell corresponds to \(y\in V\), lies entirely in \(Y\), and has \(\Psi=\widehat\phi(y)\) throughout. Any point added by saturation must belong to such a cell. Thus Step 3 exhausts all cases, allowing interchange of \(w,-w\): neither endpoint added, one added, or both added. The respective contradictions use antipodal-freeness of \(C_k\), P, and W2. Proposition N then applies exactly as claimed.

**Minor remarks**
- For maximal explicitness, justify the closed refinement in Lemma P by taking an open refinement of multiplicity at most \(n\), a finite subcover, and a closed shrinking.
- In the skeleton-extension wording, handle \(0\)-simplices by choosing arbitrary target points and opposite values; for \(1\)-simplices use path-connectedness. This avoids interpreting \(\pi_{-1}\).
- No false claim is apparent in the general remarks. The crux-specific membership assertion is not independently established by the supplied material.
