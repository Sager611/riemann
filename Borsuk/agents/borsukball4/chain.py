"""Grow a finite chain of overlapping six-dimensional metric boxes."""

from tile import improve, write


def chain() -> None:
    endpoint = 9499900
    m = 0
    while endpoint < 9680000 and m < 80:
        base = endpoint
        width = max(5, int((endpoint - 9498000) * 0.10))
        for _ in range(10):
            mid = base + width // 2
            d = mid / 10**7
            e = width / 10**7
            v, t = improve(d, e, 45)
            if v < 0.99977 and write(d, e, t) < 0.99979:
                endpoint = mid + width
                print(mid, width, endpoint, round(v, 8), flush=True)
                break
            width = int(width * 0.72)
        else:
            raise RuntimeError(base)
        m += 1
    assert endpoint >= 9680000


if __name__ == "__main__":
    chain()
