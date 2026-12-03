# crit5 — output of run_all.sh (2026-12-03 21:04 UTC)

Every check exact (Fraction); verify blocks run plainly and under `python -O`; lock certificates checked without any solver;
threshold T of each full set and certificate compared exactly ("T match"); dilation step checked by dilate_check.py (fails closed);
DRAT status lines normalised (carriage returns removed) and required to equal `s VERIFIED`. Long lines cut at 330 characters.

```
=== python 
ALL GENERAL CHECKS PASSED; |U/beta| = 0.0008627943786235292  kappa = 0.9986539011557958  lambda = [0.209, 0.2083, 0.2096, 0.1866, 0.1864]
n = 38  r = 17/50  T = 19/20  sphere points = 38  unit pairs = 18  |V| = 38 (all points)
A: ball, sphere contacts, diam = 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 36, 4 -> 630), residual radius: OK
B: far edges = 167  min degree = 8  max degree = 21  degree histogram = [(8, 31), (9, 5), (20, 1), (21, 1)]
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 38
D: proper colouring of G_T[V] with 4 colours
D: blocking colourings checked for 38 / 38 vertices (proper 5-colouring of G_T[V] - v, all five colours on N(v): v not reducible); all 10 colour pairs Kempe-locked at 2 / 38
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
n = 74  r = 17/50  T = 99/100  sphere points = 74  unit pairs = 36  |V| = 74 (all points)
A: ball, sphere contacts, diam = 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 72, 4 -> 2556), residual radius: OK
B: far edges = 334  min degree = 8  max degree = 42  degree histogram = [(8, 62), (9, 10), (40, 1), (42, 1)]
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 74
D: proper colouring of G_T[V] with 4 colours
D: blocking colourings checked for 74 / 74 vertices (proper 5-colouring of G_T[V] - v, all five colours on N(v): v not reducible); all 10 colour pairs Kempe-locked at 2 / 74
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
n = 218  r = 17/50  T = 999/1000  sphere points = 218  unit pairs = 108  |V| = 218 (all points)
A: ball, sphere contacts, diam = 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 216, 4 -> 23220), residual radius: OK
B: far edges = 1004  min degree = 8  max degree = 126  degree histogram = [(8, 184), (9, 32), (122, 1), (126, 1)]
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 218
D: proper colouring of G_T[V] with 4 colours
D: blocking colourings checked for 218 / 218 vertices (proper 5-colouring of G_T[V] - v, all five colours on N(v): v not reducible); all 10 colour pairs Kempe-locked at 2 / 218
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
n = 84  r = 17/50  T = 99/100  sphere points = 74  unit pairs = 36  |V| = 84 (all points)
A: ball, sphere contacts, diam = 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 72, 4 -> 2556), residual radius: OK
B: far edges = 751  min degree = 13  max degree = 43  degree histogram = [(13, 12), (14, 53), (15, 7), (40, 2), (41, 4), (42, 3), (43, 3)]
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 84
D: proper colouring of G_T[V] with 4 colours
D: blocking colourings checked for 84 / 84 vertices (proper 5-colouring of G_T[V] - v, all five colours on N(v): v not reducible); all 10 colour pairs Kempe-locked at 10 / 84
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
n = 610  r = 5592405/16777216  T = 99/100  sphere points = 5  unit pairs = 0  |V| = 286 (subset)
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 6, 4 -> 5), residual radius: OK
B: far edges = 1708  min degree = 5  max degree = 35  degree histogram = [(5, 13), (6, 22), (7, 20), (8, 18), (9, 34), (10, 28), (11, 31), (12, 26), (13, 12), (14, 11), (15, 17), (16, 8), (17, 7), (18, 8), (19, 5), (20, 3), (21, 2), (22, 7), (23, 2), (24, 2), (25, 1), (26, 2), (28, 1), (29, 1), (30, 1), (31, 1), (32, 1), (33, 1)
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 13  low components all Gallai trees = True  peeling core size = 286
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
n = 610  r = 5592405/16777216  T = 19/20  sphere points = 5  unit pairs = 0  |V| = 486 (subset)
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 6, 4 -> 5), residual radius: OK
B: far edges = 17191  min degree = 17  max degree = 141  degree histogram = [(17, 1), (19, 1), (23, 1), (26, 4), (28, 1), (29, 2), (30, 3), (31, 2), (32, 3), (33, 8), (34, 7), (35, 4), (36, 6), (37, 5), (38, 3), (39, 5), (40, 4), (41, 5), (42, 2), (43, 7), (44, 8), (45, 6), (46, 8), (47, 7), (48, 9), (49, 10), (50, 3), (51, 7), 
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 486
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
=== python -O
ALL GENERAL CHECKS PASSED; |U/beta| = 0.0008627943786235292  kappa = 0.9986539011557958  lambda = [0.209, 0.2083, 0.2096, 0.1866, 0.1864]
n = 38  r = 17/50  T = 19/20  sphere points = 38  unit pairs = 18  |V| = 38 (all points)
A: ball, sphere contacts, diam = 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 36, 4 -> 630), residual radius: OK
B: far edges = 167  min degree = 8  max degree = 21  degree histogram = [(8, 31), (9, 5), (20, 1), (21, 1)]
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 38
D: proper colouring of G_T[V] with 4 colours
D: blocking colourings checked for 38 / 38 vertices (proper 5-colouring of G_T[V] - v, all five colours on N(v): v not reducible); all 10 colour pairs Kempe-locked at 2 / 38
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
n = 74  r = 17/50  T = 99/100  sphere points = 74  unit pairs = 36  |V| = 74 (all points)
A: ball, sphere contacts, diam = 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 72, 4 -> 2556), residual radius: OK
B: far edges = 334  min degree = 8  max degree = 42  degree histogram = [(8, 62), (9, 10), (40, 1), (42, 1)]
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 74
D: proper colouring of G_T[V] with 4 colours
D: blocking colourings checked for 74 / 74 vertices (proper 5-colouring of G_T[V] - v, all five colours on N(v): v not reducible); all 10 colour pairs Kempe-locked at 2 / 74
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
n = 218  r = 17/50  T = 999/1000  sphere points = 218  unit pairs = 108  |V| = 218 (all points)
A: ball, sphere contacts, diam = 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 216, 4 -> 23220), residual radius: OK
B: far edges = 1004  min degree = 8  max degree = 126  degree histogram = [(8, 184), (9, 32), (122, 1), (126, 1)]
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 218
D: proper colouring of G_T[V] with 4 colours
D: blocking colourings checked for 218 / 218 vertices (proper 5-colouring of G_T[V] - v, all five colours on N(v): v not reducible); all 10 colour pairs Kempe-locked at 2 / 218
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
n = 84  r = 17/50  T = 99/100  sphere points = 74  unit pairs = 36  |V| = 84 (all points)
A: ball, sphere contacts, diam = 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 72, 4 -> 2556), residual radius: OK
B: far edges = 751  min degree = 13  max degree = 43  degree histogram = [(13, 12), (14, 53), (15, 7), (40, 2), (41, 4), (42, 3), (43, 3)]
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 84
D: proper colouring of G_T[V] with 4 colours
D: blocking colourings checked for 84 / 84 vertices (proper 5-colouring of G_T[V] - v, all five colours on N(v): v not reducible); all 10 colour pairs Kempe-locked at 10 / 84
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
n = 610  r = 5592405/16777216  T = 99/100  sphere points = 5  unit pairs = 0  |V| = 286 (subset)
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 6, 4 -> 5), residual radius: OK
B: far edges = 1708  min degree = 5  max degree = 35  degree histogram = [(5, 13), (6, 22), (7, 20), (8, 18), (9, 34), (10, 28), (11, 31), (12, 26), (13, 12), (14, 11), (15, 17), (16, 8), (17, 7), (18, 8), (19, 5), (20, 3), (21, 2), (22, 7), (23, 2), (24, 2), (25, 1), (26, 2), (28, 1), (29, 1), (30, 1), (31, 1), (32, 1), (33, 1)
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 13  low components all Gallai trees = True  peeling core size = 286
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
n = 610  r = 5592405/16777216  T = 19/20  sphere points = 5  unit pairs = 0  |V| = 486 (subset)
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 6, 4 -> 5), residual radius: OK
B: far edges = 17191  min degree = 17  max degree = 141  degree histogram = [(17, 1), (19, 1), (23, 1), (26, 4), (28, 1), (29, 2), (30, 3), (31, 2), (32, 3), (33, 8), (34, 7), (35, 4), (36, 6), (37, 5), (38, 3), (39, 5), (40, 4), (41, 5), (42, 2), (43, 7), (44, 8), (45, 6), (46, 8), (47, 7), (48, 9), (49, 10), (50, 3), (51, 7), 
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 486
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
=== R5 lock-everything certificates (solver-free) + domain and R1-R3 on the subset
T match: 181/200 certs/crux5_full_905_1000.json certs/kpeel_crux5_905_1000.json
T = 905/1000  |Y| = 31  far edges = 181  min/max degree = 7 / 15  vertices with a verified lock (proper, 5 colours on N(v), all 10 pairs locked): 31 / 31
LOCK-EVERYTHING CERTIFICATE VALID
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 2, 4 -> 3), residual radius: OK
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 31
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
T = 905/1000  valid for T^2 in [0.816690248, 0.819076552)  i.e. T in [0.903709, 0.905028) (decimals approximate)
T match: 91/100 certs/crux5_full_91_100.json certs/kpeel_crux5_091.json
T = 91/100  |Y| = 39  far edges = 265  min/max degree = 8 / 18  vertices with a verified lock (proper, 5 colours on N(v), all 10 pairs locked): 39 / 39
LOCK-EVERYTHING CERTIFICATE VALID
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 2, 4 -> 3), residual radius: OK
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 39
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
T = 91/100  valid for T^2 in [0.826713307, 0.828943984)  i.e. T in [0.909238, 0.910464) (decimals approximate)
T match: 23/25 certs/crux5_full_92_100.json certs/kpeel_crux5_92_100.json
T = 92/100  |Y| = 38  far edges = 236  min/max degree = 7 / 15  vertices with a verified lock (proper, 5 colours on N(v), all 10 pairs locked): 38 / 38
LOCK-EVERYTHING CERTIFICATE VALID
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 2, 4 -> 3), residual radius: OK
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 38
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
T = 92/100  valid for T^2 in [0.844752812, 0.846409399)  i.e. T in [0.919104, 0.920005) (decimals approximate)
T match: 93/100 certs/crux5_full_93_100.json certs/kpeel_crux5_93_100.json
T = 93/100  |Y| = 40  far edges = 240  min/max degree = 6 / 16  vertices with a verified lock (proper, 5 colours on N(v), all 10 pairs locked): 40 / 40
LOCK-EVERYTHING CERTIFICATE VALID
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 2, 4 -> 3), residual radius: OK
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 0  low components all Gallai trees = True  peeling core size = 40
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
T = 93/100  valid for T^2 in [0.862447265, 0.866876042)  i.e. T in [0.928680, 0.931062) (decimals approximate)
T match: 47/50 certs/crux5_full_94_100.json certs/kpeel_crux5_94_100.json
T = 94/100  |Y| = 37  far edges = 201  min/max degree = 5 / 14  vertices with a verified lock (proper, 5 colours on N(v), all 10 pairs locked): 37 / 37
LOCK-EVERYTHING CERTIFICATE VALID
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 2, 4 -> 3), residual radius: OK
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 1  low components all Gallai trees = True  peeling core size = 37
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
T = 94/100  valid for T^2 in [0.882765829, 0.884357516)  i.e. T in [0.939556, 0.940403) (decimals approximate)
T match: 24/25 certs/crux5_full_96_100.json certs/kpeel_crux5_96_100.json
T = 96/100  |Y| = 35  far edges = 158  min/max degree = 5 / 14  vertices with a verified lock (proper, 5 colours on N(v), all 10 pairs locked): 35 / 35
LOCK-EVERYTHING CERTIFICATE VALID
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 2, 4 -> 3), residual radius: OK
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 1  low components all Gallai trees = True  peeling core size = 35
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
T = 96/100  valid for T^2 in [0.917232636, 0.923506928)  i.e. T in [0.957723, 0.960993) (decimals approximate)
T match: 97/100 certs/crux5_full_97_100.json certs/kpeel_crux5_97_100.json
T = 97/100  |Y| = 32  far edges = 122  min/max degree = 5 / 10  vertices with a verified lock (proper, 5 colours on N(v), all 10 pairs locked): 32 / 32
LOCK-EVERYTHING CERTIFICATE VALID
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 2, 4 -> 3), residual radius: OK
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 2  low components all Gallai trees = True  peeling core size = 32
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
T = 97/100  valid for T^2 in [0.939947474, 0.941190870)  i.e. T in [0.969509, 0.970150) (decimals approximate)
  rational: T < 970149/10^6 implies T^2 < hi (checked exactly: (970149/10^6)^2 < hi)
T match: 99/100 certs/b0333_610_full.json certs/klock_b0333_099.json
T = 99/100  |Y| = 275  far edges = 1618  min/max degree = 5 / 35  vertices with a verified lock (proper, 5 colours on N(v), all 10 pairs locked): 275 / 275
LOCK-EVERYTHING CERTIFICATE VALID
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 6, 4 -> 5), residual radius: OK
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 11  low components all Gallai trees = True  peeling core size = 275
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
T = 99/100  valid for T^2 in [0.980099879, 0.980100411)  i.e. T in [0.990000, 0.990000) (decimals approximate)
  exact: T^2 in [ 70623639167786433/72057594037927936 , 35311838784075465/36028797018963968 )
  rational: T < 990000/10^6 implies T^2 < hi (checked exactly: (990000/10^6)^2 < hi)
T match: 124/125 certs/b0333_full_992.json certs/klock_b0333_992.json
ok   all points in the closed ball of squared radius r (centre o = 0)
ok   s^2 * max d^2 < 1 (max d^2 = 0.9999941993)
ok   s^2 r in (0.3042, r_B), in [3/10, 3/8)
ok   b0333_full_992.json has the same points as b0333_610_full.json
ok   (992008/10^6)^2 < s^2 H, H = smallest squared distance of Y above (992/1000)^2
DILATION CHECKS PASSED
T = 992/1000  |Y| = 225  far edges = 1108  min/max degree = 5 / 32  vertices with a verified lock (proper, 5 colours on N(v), all 10 pairs locked): 225 / 225
LOCK-EVERYTHING CERTIFICATE VALID
A: ball, sphere contacts, diam <= 1, ContactRep 5 (lambda > 0 recomputed), no ContactRep 3/4 (exhaustive; subsets surviving sign pruning: 3 -> 6, 4 -> 5), residual radius: OK
C: nested non-adjacent pairs = 0  vertices of degree <= 5 = 25  low components all Gallai trees = True  peeling core size = 225
VERDICT: NO LOCAL REDUCIBLE CONFIGURATION in G_T[V] (deg >= 5, no nesting, low parts Gallai, core = V)
T = 992/1000  valid for T^2 in [0.984026664, 0.984076234)  i.e. T in [0.991981, 0.992006) (decimals approximate)
  exact: T^2 in [ 35453296931474587/36028797018963968 , 299432237050019532546035280877414875591/304277480468187283960820543092831551488 )
  rational: T < 992006/10^6 implies T^2 < hi (checked exactly: (992006/10^6)^2 < hi)
=== DRAT checks of the four circle Kempe steps (CNF: kpeel.py --dump; proofs: kissat --no-binary)
drat/x95/kempe_1_0: s VERIFIED
drat/x95/kempe_2_1: s VERIFIED
drat/x099/kempe_1_0: s VERIFIED
drat/x099/kempe_2_1: s VERIFIED
ALL CHECKS PASSED
```
