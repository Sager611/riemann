"""Exact witness that the elementary five-point moment relaxation does not separate."""

from fractions import Fraction as Q
from sys import argv

from chain_check import B, require
from slack_certificate import A0, A1, height

EDGES = ((0, 2), (0, 4), (1, 2), (1, 3), (2, 3), (2, 4), (3, 4))
MONO = {(0, 2), (1, 2), (3, 4)}
TRIANGLES = ((0, 2, 4), (1, 2, 3), (2, 3, 4))


def main() -> None:
    """Check scalar necessary inequalities with all seven required distances set to one."""
    require(argv[1:] in ([], ["--mutate"]), "unknown arguments")
    a = tuple(Q(v, 10000) for v in (520, 1477, 794, 794, 1477))
    s = tuple(Q(v, 10000) for v in (3033, 915, -4956, 4956, -915 if not argv[1:] else -10000))
    require(all(A0 < b < A1 and abs(t) < min(1 - B, height(b)) and b + t*t < A1
                for b, t in zip(a, s, strict=True)), "elementary one-point constraints fail")
    p = tuple((1 - 2*t*t + 8*b*b)/(1 + 8*b) for b, t in zip(a, s, strict=True))
    for i, j in EDGES:
        d = 8*a[i]*a[j] - 2*s[i]*s[j]
        require(d > (p[i]*p[j] if (i, j) in MONO else 0), "elementary edge constraints fail")
    for ids in TRIANGLES:
        mean = sum(s[i] for i in ids)/3
        require(sum(a[i] for i in ids) + 3*mean*mean < Q(5, 16), "anchor-centroid triangle bound fails")
        require(sum((s[i]-mean)**2 for i in ids) < Q(1, 2), "projected triangle variance fails")
    print("Strict rational feasibility of elementary five-point moments at deficit zero (not a realization)")


if __name__ == "__main__":
    main()
