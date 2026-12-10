"""Four-point cap for one near and a same-signed middle far match."""

# ruff: noqa: INP001
from argparse import ArgumentParser
from sys import stdout

from chain_check import (
    HALF, R0, S, T2, TWO, I, L, O, Q, Z, _angles, _cap_upper, _outer, _separate,
)
from mixed_check import _cos
from strong_turn_check import NEAR_R

BOX_LIMIT = 80_000


def _run(angle: int) -> None:
    mid = _cos(2*angle).clip(Z,O)
    long = _cos(2*(240-angle))
    slack = I(0,Q(171,1000).hi)
    stack = [(I(R0.lo,NEAR_R.hi), I(L.lo,Q(39,100).hi), slack,
              I(L.lo,Q(483,1000).hi), slack)]
    weights = (23,4,7,4,7)
    boxes = 0
    while stack:
        box = stack.pop()
        boxes += 1
        if boxes > BOX_LIMIT:
            msg = "middle cap box limit"
            raise ValueError(msg)
        r,b,d,f,h = box
        c = (r-L.sq()).sqrt()
        first = _outer(b,d,r,c,HALF,T2)
        second = _outer(f,h,r,c,mid,T2)
        if first is None or second is None:
            continue
        s,a,_,_ = first
        t,z,_,_ = second
        cap = (O-s-t+TWO*b*f*long)/(TWO*a*z)
        upper = _cap_upper(r,d,h,b,f,long,cap.hi)
        if _separate(_angles(r.lo),first,second,upper):
            continue
        i = max(range(len(box)), key=lambda k: weights[k]*(box[k].hi-box[k].lo))
        lo,hi = box[i].lo,box[i].hi
        m = (lo+hi)//2
        if m in (lo,hi):
            msg = f"middle cap undecided on {tuple((v.lo/S,v.hi/S) for v in box)}"
            raise ValueError(msg)
        stack.extend(((*box[:i],I(m,hi),*box[i+1:]),(*box[:i],I(lo,m),*box[i+1:])))
    stdout.write(f"Near-to-middle through {angle} degrees: {boxes} boxes excluded.\n")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--angle",type=int,choices=range(60,91),default=90)
    _run(p.parse_args().angle)
