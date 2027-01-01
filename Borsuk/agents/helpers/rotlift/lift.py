"""FORM II pilot with analytically centered columns. See METHOD.md."""
from __future__ import annotations

import json
from collections import Counter
from dataclasses import dataclass
from functools import cache
from pathlib import Path
import sys
import warnings

import numpy as np
from numpy.polynomial.chebyshev import chebder, chebval
from numpy.typing import NDArray
from scipy.linalg import qr
from scipy.optimize import linprog, OptimizeWarning

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/'rotlp'))
import rotlp as base

A = NDArray[np.float64]
I = NDArray[np.int64]
N = len(base.BASE)
T = base.DOT
G = 1-T*T
GROUP = base.actions()
PREFIX = 'curve768-81387-'


@dataclass(frozen=True)
class Column:
    name: str
    terms: tuple[tuple[str,A,float], ...]
    def __sub__(self, other: Column) -> Column:
        return combine((1.,self),(-1.,other))


def combine(*terms: tuple[float,Column]) -> Column:
    return Column(''.join(f'{a:+.16g}*({c.name})' for a,c in terms),
                  tuple((k,w,a*v) for a,c in terms for k,w,v in c.terms))


@cache
def orbits(kind: str, signs: tuple[int,int], pairs: str = 'ordered') -> tuple[Column,...]:
    """Project a monomial under signed S5; drop zero or duplicate images."""
    out: list[Column] = []
    seen: set[tuple[tuple[int,int,int],...]] = set()
    for i in range(N):
        for j in range(N):
            if (pairs=='off' and j==i) or (pairs=='sym-off' and j<=i) or (pairs=='sym' and j<i):
                continue
            count: Counter[tuple[int,int]] = Counter()
            for p,s in GROUP:
                a,b = p[i],p[j]
                if pairs.startswith('sym') and a>b:
                    a,b = b,a
                count[a,b] += s[i]**signs[0]*s[j]**signs[1]
            sig = tuple((a,b,c) for (a,b),c in sorted(count.items()) if c)
            if not sig or sig in seen or tuple((a,b,-c) for a,b,c in sig) in seen:
                continue
            seen.add(sig)
            a,b,c = np.asarray(sig,dtype=np.int64).T
            w = np.zeros_like(T)
            w[a,b] = c/len(GROUP)
            out.append(Column(f'{kind}:{base.LABEL[i]},{base.LABEL[j]}',((kind,w,1.),)))
    return tuple(out)


def center(cols: tuple[Column,...], parity: int) -> tuple[list[Column],dict[float,Column]]:
    """Each mean is a scalar times the same kernel at a fixed absolute dot."""
    out: list[Column] = []
    ref: dict[float,Column] = {}
    for c in cols:
        _,w,_ = c.terms[0]
        used = w!=0
        ts = np.unique(np.round(abs(T[used]),12))
        assert len(ts)==1
        t = float(ts[0])
        a = float(np.sum(w[used]*(np.sign(T[used])**parity)))
        if (parity and t==0) or abs(a)<1e-14:
            out.append(c)
            continue
        assert abs(abs(a)-1)<1e-12
        if t in ref:
            out.append(combine((1.,c),(-a,ref[t])))
        else:
            ref[t] = combine((1./a,c))
    return out,ref


def site(kind: str, first: int, last: int) -> Column:
    w = np.zeros_like(T)
    ii = np.arange(first,last)
    w[ii,ii] = 1./len(ii)
    return Column(f'{kind}:{base.LABEL[first][0]}',((kind,w,1.),))


def model() -> dict[str,list[Column]]:
    sites: list[Column] = []
    for kind in ('f3','fn2'):
        sites.extend([site(kind,0,5),site(kind,15,25)])
    for kind in ('f4','f2n2','n4'):
        p = site(kind,0,5)
        sites.extend([site(kind,5,15)-p,site(kind,15,25)-p])
    proj = [c for k,s in [('proj3',(0,1)),('fproj3',(1,1)),('proj4',(0,0))]
            for c in orbits(k,s,'off') if not np.any((G<1e-13)&(c.terms[0][1]!=0))]
    s31,_ = center(orbits('s31',(1,1),'off'),1)
    s22,refs = center(orbits('s22',(0,0),'sym-off'),0)
    scal = list(orbits('s21',(0,1),'off'))+s31+s22
    cross = [c for k,s,p in [('xFF',(1,0),'ordered'),('xLL',(0,1),'ordered'),
                             ('xFL',(0,1),'off'),('xLF',(1,0),'off'),('xXX',(1,0),'off')]
             for c in orbits(k,s,p)]
    # gFF diagonal differences are site f^4. Include all other contractions.
    gg, rr = [], {}
    for k,s,p,a in [('gLL',(1,1),'sym',1),('gFL',(1,1),'off',1),('gXX',(0,0),'sym-off',0)]:
        diff, rr[k] = center(orbits(k,s,p),a)
        if k=='gLL':
            # gLL diagonal differences equal 4 times site f^2 |l|^2.
            diff = [c for c in diff if not np.any(np.diag(c.terms[0][1]))]
        gg.extend(diff)
    mixed = []
    for t in sorted(rr['gLL'].keys() & rr['gFL'].keys() & rr['gXX'].keys()):
        if not 0<t<1:
            continue
        # Derive the coefficient from the actual shared |t|, not the grouping key.
        w = rr['gLL'][t].terms[0][1]
        u = float(abs(T[w!=0][0]))
        b = 1-u*u
        mixed.append(combine((1.,rr['gLL'][t]),(u/b,rr['gXX'][t]),(-2./b,rr['gFL'][t])))
    return dict(site=sites, tangent=proj, scalar=scal, cross=cross, gg=gg, gg_mixed=mixed)


def evaluate(d: A, a: A, cols: list[Column]) -> A:
    f = np.einsum('nix,nix->ni',d,a)
    l = a-f[:,:,None]*d
    u = l@d.swapaxes(1,2)
    q = l@l.swapaxes(1,2)
    n = np.diagonal(q,axis1=1,axis2=2)
    g = f*f
    # Compute only one dense monomial tensor at a time.
    fi,fj = f[:,:,None],f[:,None,:]
    gi,gj = g[:,:,None],g[:,None,:]
    ut = u.swapaxes(1,2)
    inv = np.divide(1.,np.sqrt(G.clip(0)),out=np.zeros_like(G),where=G>1e-13)
    def raw(k: str) -> A:
        if k=='proj3': return (u*inv)**3
        if k=='fproj3': return fi*(u*inv)**3
        if k=='proj4': return (u*inv)**4-n[:,:,None]**2/5
        if k=='s21': return gi*fj
        if k=='s31': return fi*gi*fj
        if k=='s22': return gi*gj
        if k=='xFF': return fi*gj
        if k=='xLL': return 2*fj*q
        if k=='xFL': return 2*fi*fj*ut
        if k=='xLF': return gi*ut
        if k=='xXX': return 2*fj*u*ut
        if k=='gLL': return 4*fi*fj*q
        if k=='gFL': return 2*gi*fj*ut
        if k=='gXX': return 4*fi*fj*u*ut
        raise KeyError(k)
    single = dict(f3=f*g,fn2=f*n,f4=g*g,f2n2=g*n,n4=n*n)
    out = np.zeros((len(d),len(cols)))
    terms: dict[str, list[tuple[int,A]]] = {}
    for i,c in enumerate(cols):
        for kind,w,b in c.terms:
            terms.setdefault(kind,[]).append((i,w*b))
    for k, entries in terms.items():
        w = np.column_stack([a.diagonal() if k in single else a.ravel() for _,a in entries])
        x = single[k] if k in single else raw(k).reshape(len(d),-1)
        vals = x@w
        for j,(i,_) in enumerate(entries):
            out[:,i] += vals[:,j]
    return out


def checks(families: dict[str,list[Column]]) -> dict[str,float]:
    cols = sum(families.values(),[])
    rng = np.random.default_rng(128)
    a = rng.normal(size=(4,N,5)) @ (np.eye(5)-.2)
    d = np.broadcast_to(base.BASE,a.shape)
    f = evaluate(d,a,cols)
    err = max(float(abs(evaluate(d[:,p]*np.array(s)[None,:,None],a[:,p],cols)-f).max())
              for p,s in GROUP)
    assert err<1e-11
    # Numerical test of the degree-k kernel nulls, independent of sample rows.
    e = 0.
    for k in range(0,43):
        # U_k = 2 T_k + 2 T_{k-2} + ... (T_0 only once).
        v = np.zeros(k+1)
        v[k::-2] = 2./(k+1)
        if k%2==0: v[0] *= .5
        K,D,Z = (chebval(T,chebder(v,m=i)) for i in range(3))
        kernels = dict(s31=K if k%2 else 0*K,s22=K if not k%2 else 0*K,
                       gLL=(2+T*T)*D-T*G*Z,gFL=G*D,gXX=G*G*Z-T*G*D)
        test = (c for m in (('scalar',) if k%2 else ('scalar','gg','gg_mixed'))
                for c in families[m])
        for c in test:
            raw = [float(b*np.sum(w*kernels[j])) for j,w,b in c.terms if j in kernels]
            e = max(e,abs(sum(raw))/max(1.,sum(map(abs,raw))))
    assert e<1e-10
    return dict(signed_S5=err,tested_kernel_relative=e)


def rows(data: base.Data, cols: list[Column]) -> A:
    paths = {p.name.removeprefix(PREFIX).removesuffix('-40.npz'):p
             for p in base.SOURCE.glob(PREFIX+'*-40.npz')}
    out = np.empty((len(data.F),len(cols)))
    for name in dict.fromkeys(data.case):
        ix = np.flatnonzero(np.asarray(data.case)==name)
        with np.load(paths[name]) as f:
            p,x = f['p'],f['x'][:,:N,0]
        for ixj in np.array_split(ix,max(1,(len(ix)+95)//96)):
            ds = base.directions(p[data.index[ixj]])
            out[ixj] = evaluate(ds,x[data.index[ixj]]-.5*ds,cols)
    return out


def program(F: A, M: A) -> base.Program:
    X = np.column_stack((np.ones(len(F)),F))
    H = np.column_stack((np.zeros(len(M)),M))
    s = np.maximum(abs(X).max(axis=0),abs(H).max(axis=0)*1e-6).clip(1e-9)
    # Do not amplify roundoff in identically zero high-order orbit columns.
    s[59:] = s[59:].clip(1e-5)
    X,H = X/s,H/s
    hs = abs(H).max(axis=1).clip(1)
    H /= hs[:,None]
    return base.Program(X,H,hs,s,int(np.linalg.matrix_rank(np.vstack((X,H)),tol=1e-9)))


def solve(p: base.Program, rhs: A) -> tuple[A,A,A,int]:
    X,H,hs,s,_ = p
    R,piv = qr(np.vstack((X,H)),mode='r',pivoting=True,overwrite_a=True)
    pivots = abs(R.diagonal())
    keep = np.sort(piv[pivots>1e-9])
    assert len(keep)==p.rank, (len(keep),p.rank)
    del R
    assert keep[0]==0
    x,h = X[:,keep],H[:,keep]
    objective = np.r_[-1.,np.zeros(len(keep)-1)]
    rng = np.random.default_rng(1122)
    active = np.unique(np.r_[rhs.argsort()[:64],rng.choice(len(rhs),256,replace=False)])
    for it in range(1,151):
        with warnings.catch_warnings():
            warnings.filterwarnings('ignore',message='Unrecognized options detected',category=OptimizeWarning)
            r = linprog(objective,A_ub=np.vstack((x[active],-h)),b_ub=np.r_[rhs[active],np.zeros(len(H))],
                        bounds=(None,None),method='highs-ds',
                        options=dict(primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9,
                                     threads=1))
        if r.status==3 and len(active)<len(rhs):
            available = np.setdiff1d(np.arange(len(rhs)),active)
            active = np.union1d(active,rng.choice(available,min(256,len(available)),replace=False))
            continue
        if not r.success:
            raise RuntimeError(r.message)
        err = x@r.x-rhs
        missing = np.flatnonzero(err>1e-8)
        if not len(missing):
            dual = -r.ineqlin.marginals
            y = np.zeros(len(rhs))
            y[active] = dual[:len(active)]
            coeff = np.zeros(len(s))
            coeff[keep] = r.x/s[keep]
            return coeff,y,dual[len(active):]/hs,it
        new = np.setdiff1d(missing,active)
        if not len(new):
            raise RuntimeError(f'excess on active rows: {err.max()}')
        active = np.union1d(active,new[np.argsort(err[new])[-64:]])
    raise RuntimeError('row generation did not stabilize')


def best_rows(data: base.Data, err: A, idx: I, size: int = 8) -> list[dict[str,int|str|float]]:
    return [dict(row=int(i),name=data.case[i],local=int(data.index[i]),violation=float(err[i]),
                 C=float(data.S[i,1]),Jlo=int(data.S[i,4]))
            for i in idx[np.argsort(err[idx])[-size:][::-1]]]


def evaluate_lp(F: A, H: A, rhs: A, p: base.Program, coeff: A, y: A, z: A) -> dict[str,float|int]:
    c,b = float(coeff[0]),coeff[1:]
    upper = float(y@rhs)
    v = c+F@b-rhs
    h = H@b
    d = y@F-z@H
    ds = (y@p.X-z@(p.H*p.hscale[:,None]))
    s = np.linalg.svd(np.vstack((p.X,p.H)),compute_uv=False)
    m = dict(c=c,dual=upper,mass=float(y.sum()),mass_negative=float(min(0,y.min(),z.min())),
             dual_residual=float(abs(d).max()),scaled_dual_residual=float(abs(ds[1:]).max()),
             worst=float(v.max()),harmonic_min=float(h.min()),support=int(np.count_nonzero(y)),
             harmonics=int(np.count_nonzero(z)),coefficient_max=float(abs(b).max()),
             scaled_coefficient_L1=float(np.sum(abs(b*p.scale[1:]))),
             min_y=float(y[y>0].min()),min_z=float(z[z>0].min()) if np.any(z>0) else 0.,
             columns=len(b),rank=p.rank,rank_F=int(np.linalg.matrix_rank(p.X[:,1:],tol=1e-9)),
             last_rank_singular=float(s[p.rank-1]),first_null_singular=float(s[p.rank]) if p.rank<len(s) else 0.)
    active_balance = np.column_stack((p.X[y>0].T,-p.H[z>0].T))
    sv = np.linalg.svd(active_balance,compute_uv=False)
    m.update(support_columns=len(sv),support_rank=int((sv>1e-9).sum()),
             support_smin=float(sv[-1]),
             rhs_negative_mass=float(y[rhs<0].sum()),rhs_positive_mass=float(y[rhs>0].sum()))
    assert abs(m['mass']-1)<1e-8 and m['mass_negative']>=-1e-10
    assert m['scaled_dual_residual']<1e-7 and abs(c-upper)<1e-6
    assert m['worst']<1e-7 and m['harmonic_min']>-1e-5, m
    return m


def dump(path: Path,obj: dict[str,object]) -> None:
    path.write_text(json.dumps(obj,indent=2)+'\n')


def main() -> None:
    replay = '--replay' in sys.argv
    basis = base.orbits()
    H0 = base.harmonics(basis)
    base.checks(basis,H0)
    families = model()
    check = checks(families)
    print('checks',check,'families',{k:len(v) for k,v in families.items()},flush=True)
    data = base.get_data(basis,interior=True)
    rhs = data.R[:,base.MODES['J']]
    assert len(rhs)==5376
    cols = sum(families.values(),[])
    E = rows(data,cols)
    stops = dict(base=0)
    for k,v in families.items():
        stops[k] = list(families).index(k)+1
    total = 0
    last = -np.inf
    for stage,num in stops.items():
        if num: total += len(families[stage])
        F = np.column_stack((data.F,E[:,:total]))
        H = np.pad(H0,((0,0),(0,total)))
        p = program(F,H)
        names = [c.name for c in basis]+[c.name for c in cols[:total]]
        path = HERE/f'{stage}.json'
        if replay:
            saved = json.loads(path.read_text())
            assert saved['names']==names
            b = np.asarray(saved['coeff'])
            y,z = np.zeros(len(rhs)),np.zeros(len(H))
            for rec in saved['y']:
                i = rec['row']
                assert data.case[i]==rec['name'] and data.index[i]==rec['local']
                assert abs(rhs[i]-rec['rhs'])<1e-12
                y[i] = rec['weight']
            for rec in saved['z']:
                z[(rec['degree']-1)//2] = rec['weight']
            iterations = int(saved['iterations'])
        else:
            b,y,z,iterations = solve(p,rhs)
        m = evaluate_lp(F,H,rhs,p,b,y,z)
        assert m['c']>=last-1e-7
        last = m['c']
        print(stage,json.dumps(m),flush=True)
        if replay:
            np.testing.assert_allclose(p.scale,saved['scale'],atol=1e-12,rtol=1e-10)
            np.testing.assert_allclose(y@F,saved['yF'],atol=1e-12,rtol=0.)
            np.testing.assert_allclose(z@H,saved['zH'],atol=1e-12,rtol=0.)
            np.testing.assert_allclose(H@b[1:],saved['Hbeta'],atol=1e-8,rtol=1e-10)
            assert abs(m['dual']-saved['metrics']['dual'])<1e-11
        else:
            yy = np.flatnonzero(y)
            zz = np.flatnonzero(z)
            d = y[yy]@F[yy]-z@H
            recs = [dict(row=int(i),name=data.case[i],local=int(data.index[i]),
                         weight=float(y[i]),rhs=float(rhs[i]),C=float(data.S[i,1]),
                         Jlo=int(data.S[i,4])) for i in yy]
            dump(path,dict(model=stage,names=names,coeff=b.tolist(),scale=p.scale.tolist(),
                           y=recs,z=[dict(degree=2*int(k)+1,weight=float(z[k])) for k in zz],
                           yF=(y[yy]@F[yy]).tolist(),zH=(z@H).tolist(),balance=d.tolist(),
                           Hbeta=(H@b[1:]).tolist(),metrics=m,checks=check,
                           data_errors=dict(pair=data.pair_error,joint=data.joint_error,
                                            diameter_excess=data.diameter_excess),
                           worst_rows=best_rows(data,b[0]+F@b[1:]-rhs,np.arange(len(rhs))),
                           iterations=iterations))
    if last>0 and not replay:
        outer = base.get_data(basis,interior=False)
        idx = np.flatnonzero(~((.314<outer.S[:,0])&(outer.S[:,0]<.366)))
        assert len(idx)==768
        Ffull = np.column_stack((outer.F,rows(outer,cols)))
        upper = outer.R[:,base.MODES['J']]
        err = b[0]+Ffull@b[1:]-upper
        dump(HERE/'outer-price.json',dict(fixed_c=float(b[0]-max(0.,err.max())),
                                         worst=best_rows(outer,err,idx)))
        pfull = program(Ffull,H)
        bf,yf,zf,itf = solve(pfull,upper)
        print('full reopt',evaluate_lp(Ffull,H,upper,pfull,bf,yf,zf),flush=True)
        dump(HERE/'full.json',dict(coeff=bf.tolist(),y=yf.tolist(),z=zf.tolist(),iterations=itf,
                                  cases=outer.case,indices=outer.index.tolist()))
        # Axial pricing is handled separately after inspecting the fitted primal.


if __name__=='__main__':
    main()
