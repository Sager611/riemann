"""Bounded Boolean transversal search; reported assignments rechecked by direct lookup."""
from math import pi
import subprocess as sp
import sys
import numpy as np
from phases import Bool, Ints, screen, torus
from pack import poly, solve


def sat(ok: Bool, diff: Ints, exe: str) -> Ints | None:
    n = len(diff)
    jobs = [np.column_stack((u,v)) for u,v in map(np.nonzero,~ok)]
    counts = np.array([len(d) for d in jobs])
    m = int(counts[diff[np.triu_indices(n,1)]].sum())+n
    if m > 500000:
        return None
    clauses = [f'p cnf {n*15} {m}']
    for i in range(n):
        clauses.append(' '.join(str(i*15+j+1) for j in range(15))+' 0')
        for k in range(i+1,n):
            clauses.extend(f'-{i*15+j+1} -{k*15+l+1} 0' for j,l in jobs[diff[i,k]])
    p = sp.run([exe,'-q','--time=15'],input='\n'.join(clauses)+'\n',text=True,
               capture_output=True,timeout=22)
    if p.returncode!=10:
        print('solver',p.returncode,p.stdout[-60:],p.stderr[-60:],flush=True)
        return None
    pos = [int(x)-1 for s in p.stdout.splitlines() if s.startswith('v ') for x in s.split()[1:] if int(x)>0]
    sol = np.zeros(n*15,bool)
    sol[pos]=True
    a = sol.reshape(n,15).argmax(1)
    assert sol.reshape(n,15).any(1).all() and ok[diff,a[:,None],a].all()
    return a


def run(r: float,exe: str) -> None:
    for name in ('I','12','24'):
        if name=='I':
            g,d = poly(name)
        else:
            n = int(name)
            a,b = np.indices((n,n)).reshape(2,-1)
            g = torus(a*2*pi/n,b*2*pi/n)
            d = ((a-a[:,None])%n)*n+(b-b[:,None])%n
        ok = screen(g,r,3)<=1e-10
        x = solve(ok,d,tries=3)
        if x is None:
            x = sat(ok,d,exe)
        print(name,r, 'open' if x is None else 'passed',len(d),flush=True)


if __name__=='__main__':
    for s in sys.argv[2:]:
        run(float(s),sys.argv[1])
