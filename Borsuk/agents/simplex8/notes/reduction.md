# simplex8 — reduction of the cell-diameter problem to a 4-variable inequality (derivation, 2026-12-01)

Dimension n, N = n+1 barycentric coordinates, unit edge: |x-y|^2 = |lam-mu|^2/2, c = (1/N)1.
Omega = B(c,R) ∩ ⋂_j B(v_j,1)  <=>  |lam|^2 <= 1 + 2 min(0, min_i lam_i).   Cell C_0 <=> lam_0 = max lam.
P := C_0 ∩ Omega.  Claim(n): max_{lam,mu in P} |lam-mu|^2  (= 2 diam^2).

## Step 0 (non-main cases).  a = min lam, b = min mu.
|lam-mu|^2 = |lam|^2+|mu|^2-2<lam,mu> <= 2 + 2a_- + 2b_- - 2<lam,mu>.
If a >= 0: <lam,mu> >= sum lam_i * b_- = b_- (lam >= 0, sum 1, mu_i >= b >= b_-), so |lam-mu|^2 <= 2;
equality forces |lam|^2 = 1 with lam >= 0, i.e. lam = e_0, and mu_0 = <e_0,mu> = b_- <= 0 contradicting mu_0 = max mu >= 1/N.
So pairs with a >= 0 or b >= 0 have |lam-mu|^2 < 2.  Main case: a, b < 0.

## Step 1 (axial/transverse coordinates).
lam = c + t (e_0 - c) + w,  w_0 = 0, sum_{i>=1} w_i = 0;  lam_0 = 1/N + n t/N, lam_i = (1-t)/N + w_i.
|e_0 - c|^2 = n/N, w ⟂ (e_0 - c), so |lam-mu|^2 = (n/N)(t-t')^2 + |w-w'|^2.   0 <= t <= 1.
## Step 2.  Cell: w_i <= t.  delta := -min w,  a = (1-t)/N - delta < 0 (main case: delta > (1-t)/N).
N_+ := sum w^+ = sum w^- =: Nw.  Omega: 1/N + (n/N)t^2 + |w|^2 <= 1 + 2a  <=>  |w|^2 <= A_n(t) - 2 delta,
A_n(t) = (n + 2 - 2t - n t^2)/N   (n = 8: (10 - 2t - 8t^2)/9).
## Step 3 (transport).  -<w,w'> <= sum w_i^- w'_i^+ + sum w_i^+ w'_i^- <= min(t' Nw, delta Nw') + min(t Nw', delta' Nw) =: X.
## Step 4.  Nw <= k_+ t, Nw <= k_- delta, k_+ + k_- <= n (integers)  =>  Nw <= N_I := max_{k=1..n-1} min(k t, (n-k) delta).
Cauchy-Schwarz: |w|^2 >= Nw^2 (1/k_+ + 1/k_-) >= 4 Nw^2/n  =>  Nw <= N_1 := sqrt(n (A_n(t) - 2 delta)/4).
## Step 5.  |lam-mu|^2 <= (n/N)(t-t')^2 + A_n(t) + A_n(t') - 2 delta - 2 delta' + 2X = 2 + Phi_n/N,
Phi_n := 2N X + 2 - 2n t t' - 2(t+t') - 2N(delta+delta').
Phi_n is nondecreasing in Nw, Nw'  =>  Phi_n <= Phi_n(t,delta,t',delta') with Nw = min(N_1, N_I).
Domain D_n: 0 <= t <= 1, delta >= (1-t)/N, 2 delta <= A_n(t).
## Numerics (grid, phin_grid.py; reduced_int.py)
n = 3..7: max Phi_n < 0 (-1.37, -1.17, -1.0, -0.88, ~-0.8)  =>  cells have diameter < 1 (to certify).
n = 8: max Phi_8 = 0 only at t = delta = t' = delta' = 1/4 (Nw = 1); -Phi_8/|d|_inf >= 2.7 on the grid (sharp,
because of the integer bound N_I; with the real relaxation 8 t delta/(t+delta) the max is degenerate along
d = (1,-2/3,-1,2/3)).  n = 9: max Phi_9 > 0 (the reduction cannot prove anything; true cell diameter 1.0176).
## Equality (n = 8).  |lam-mu|^2 = 2 => Phi_8 = 0 => (t,delta,t',delta') = (1/4,...) => |w|^2 = |w'|^2 = 1/2,
w' = -w (|w-w'| = sqrt 2), |w_i| <= 1/4 => w = (1/4)(1_A - 1_B), |A| = |B| = 4  =>  lam = lam_S, mu = lam_T.
