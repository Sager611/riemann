"""Independent 70-digit numerical replay of the saved polar coordinates."""
from decimal import Decimal as D, localcontext
from itertools import combinations
import json
from pathlib import Path
from typing import TypedDict

HERE = Path(__file__).resolve().parent
PI = D("3.1415926535897932384626433832795028841971693993751058209749445923078164062862")
T = D(".9999")
Vec = tuple[D, ...]


class Candidate(TypedDict):
    sites: list[list[D]]
    owner: list[int]
    seed: int
    weak_loss: D


class Cell(TypedDict):
    frame: str
    gate: D
    k: int
    restarts: int
    best: Candidate
    strict: Candidate | None


def sq(a: Vec, b: Vec) -> D:
    return sum(((x-y)**2 for x, y in zip(a, b, strict=True)), D(0))


def dot(a: Vec, b: Vec) -> D:
    return sum((x*y for x, y in zip(a, b, strict=True)), D(0))


def trig(x: D) -> tuple[D, D]:
    x = (x % (2*PI))
    if x > PI:
        x -= 2*PI
    if x < -PI:
        x += 2*PI
    c = ct = D(1)
    s = st = x
    for i in range(1, 96):
        ct *= -x*x/D((2*i-1)*(2*i))
        st *= -x*x/D((2*i)*(2*i+1))
        c += ct
        s += st
    return c, s


def replay(row: Candidate, r: D, gate: D, k: int) -> tuple[dict[str, D], D, bool]:
    c = 1 - 1/(2*r)
    p = [(r.sqrt(), D(0)), (r.sqrt()*c, (r*(1-c*c)).sqrt())]
    p.append((p[1][0], -p[1][1]))
    assert max(sq(a, b) for a, b in combinations(p, 2)) <= 1+D("1e-65")
    P = [(*q, D(0), D(0)) for q in p]
    X: list[Vec] = []
    heights: list[D] = []
    for group in range(2*k):
        for a,b,h,t in row["sites"][6*group:6*group+6]:
            co, si = trig(t + group*PI/k)
            X.append((a,b,h*co,h*si))
            heights.append(h)
    assert len(X) == 12*k
    edges = [sq(X[i], X[i+1]) for i in range(0,len(X),2)]
    diam = [sq(a, b) for a,b in combinations(X, 2)]
    diam.extend(sq(a, b) for a in X for b in P)
    norm = [dot(a, a) for a in X]
    angular: list[D] = []
    owner: list[D] = []
    agrees = True
    for j in range(2*k):
        i = 6*j
        x,y,z,w,e,f = (q[3] for q in row["sites"][i:i+6])
        angular.extend((y-x,z-y,w-z,e-w,f-e))
        angular.extend((x,2*PI-f) if j%2 else (-y,z,x+2*PI-f))
        mark = row["owner"][j]
        for q in X[i+4:i+6]:
            scores = [dot(q[:2], p_i) for p_i in p]
            owner.extend(scores[mark]-t for u,t in enumerate(scores) if u != mark)
            # max visits contacts in index order: the first nearest contact wins.
            agrees &= mark == max(range(3), key=scores.__getitem__)
    gate_slack = [h-gate for h in heights]
    bad = [u-1 for u in diam] + [u-r for u in norm] + [T*T-u for u in edges]
    bad += [-u for u in owner + angular + gate_slack]
    loss = sum((u*u for u in bad if u > 0), D(0))/4
    gaps = dict(long=min(edges).sqrt()-T, diameter=1-max(diam).sqrt(), ball=r-max(norm),
                gate=min(gate_slack), owner=min(owner), angle=min(angular))
    return gaps, loss, agrees


def main() -> None:
    cells: list[Cell] = json.loads((HERE/"candidates.json").read_text(), parse_float=D)
    with localcontext() as ctx:
        ctx.prec = 70
        print("| Frame | k | Trials | Best seed | Weak loss | Strict seed | Min. long length | Diam. slack | Ball slack | Gate slack | Owner slack | Angular slack |")
        print("|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
        for cell in cells:
            r = D(".322") if cell["frame"] == "extreme" else D(1)/3
            k, g = cell["k"], cell["gate"]
            best, strict = cell["best"], cell["strict"]
            _, loss, _ = replay(best, r, g, k)
            assert abs(loss-best["weak_loss"]) < D("1e-13")
            gap, _, agrees = replay(strict or best, r, g, k)
            if strict:
                assert agrees and min(gap.values()) > D("1e-10")
            values = " | ".join(f"{gap[key]:.4e}" for key in ("diameter","ball","gate","owner","angle"))
            label = str(strict["seed"]) if strict else "—"
            loss_text = f"{loss:.8e}" if loss else "0"
            print(f"| {cell['frame']} | {k} | {cell['restarts']} | {best['seed']} | {loss_text} |"
                  f" {label} | {gap['long']+T:.11f} | {values} |")


if __name__ == "__main__":
    main()
