import numpy as np, json
A = np.load('Borsuk/agents/crux3/out/b5_short036_col_0.97.npy')
inst = json.load(open('Borsuk/agents/crux3/out/inst4_short_0.36.json')); P = np.array(inst['centers'])
Z = A[:, :4]; c = A[:, 4].astype(int)
cap = Z[c == 1]; oth = Z[c != 1]
# Voronoi label in H
lab = np.argmax(Z[:, :3] @ P[:, :3].T, axis=1)
for i in range(4):
    sel_cap = cap[np.argmax(cap[:, :3] @ P[:, :3].T, axis=1) == i]; sel_o = Z[(c != 1) & (lab == i)]
    print('voronoi', i, 'cap pts', len(sel_cap), 'cap max z', sel_cap[:, 3].max().round(3) if len(sel_cap) else None,
          'noncap min z', sel_o[:, 3].min().round(3) if len(sel_o) else None)
    # cap max z vs radial |y|
    if len(sel_cap):
        ry = np.linalg.norm(sel_cap[:, :3], axis=1)
        for lo in np.arange(0, 0.6, 0.1):
            s = sel_cap[(ry >= lo) & (ry < lo + 0.1)]
            so = sel_o[(np.linalg.norm(sel_o[:, :3], axis=1) >= lo) & (np.linalg.norm(sel_o[:, :3], axis=1) < lo + 0.1)]
            print('   |y| in', round(lo, 1), 'cap n', len(s), 'cap zmax', s[:, 3].max().round(3) if len(s) else '-', ' other zmin', so[:, 3].min().round(3) if len(so) else '-')
# which non-cap class owns each voronoi region
for k in [0, 2, 3, 4]:
    S = Z[c == k]; print('class', k, 'voronoi labels', np.bincount(np.argmax(S[:, :3] @ P[:, :3].T, axis=1), minlength=4))
