import sys, json, numpy as np
for inst_f, col_f in zip(sys.argv[1::2], sys.argv[2::2]):
    inst = json.load(open(inst_f)); A = np.load(col_f); Z, zc = A[:, :4], A[:, 4].astype(int)
    z = Z[:, 3]; R = np.sqrt(inst['r'])
    desc = []
    for c in range(5):
        m = zc == c
        desc.append('[%d: n%d z %.2f..%.2f mean %.2f]' % (c, m.sum(), z[m].min(), z[m].max(), z[m].mean()))
    print(col_f.split('/')[-1], 'r %.3f' % inst['r'], ' '.join(desc))
