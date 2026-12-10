Novelty review (2026-11-20; arXiv/Zenodo listing + GXL evidence API + repo scan)

Claim checked: under RH alone, continuous BBLS/Burnol D(lambda)^2 log(1/lambda) -> sum_rho m_rho^2/|rho|^2; also D(lambda)^2 << 1/log(1/lambda).

Verified RH-alone upper-bound hits: NONE.

Near-hit:
- arXiv:1608.07887; 2016-08-29; Dimitrov–Oliveira, “An extremal problem related to generalizations of the Nyman-Beurling and Báez-Duarte criteria”. Verbatim: “d_n^2(\zeta, 2) \ll (\log \log n)^{5/2+\varepsilon} (\log n)^{-1/2}”. This is discrete/fixed-n weighted-L2 extremal work, not the continuous D(lambda) claim; evidence does not establish RH-alone hypotheses.

Excluded literature hits:
- arXiv:1211.5191; 2012-11-22; Bettin–Conrey–Farmer, “An optimal choice of Dirichlet polynomials for the Nyman-Beurling criterion”: d_N^2 ~ C/log N is under RH plus a moment condition, not RH alone.
- arXiv:math/0103058; date not supplied by API; Burnol, “A lower bound in an approximation problem involving the zeros of the Riemann zeta function”: verbatim “liminf D(lambda) sqrt(log(1/lambda)) >= sqrt(sum_rho 1/|rho|^2)” (lower bound, unconditional), not upper bound.
- arXiv:math/0112254; 2001-12-22; Burnol, “On Fourier and Zeta(s)”: conjectural/related discussion, no RH-alone upper bound verified.

Repo scan: TREE/NOGO identify the exact limit and 1/log bound as ExploreDbar/R506 IDEA requiring open interpolation/tail lemmas; marked conjectural, not a result. GXL: 254 retrieved, 0 supports, 1 refute, 253 neutral.
