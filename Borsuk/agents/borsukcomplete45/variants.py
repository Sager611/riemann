from core import CERTS, KINDS, generate, geometry, radial, radius


def grid() -> list[tuple[int, int]]:
    return [(i, j) for i in range(5) for j in (*range(8), 9, 13)] + [(5, j) for j in range(8, 17)]


if __name__ == "__main__":
    for i, j in grid():
        g, a = geometry(radius(i, j), KINDS[j])
        if i == 5:
            x, y, w, stats = generate(i, j, 313, 2, 8192)
            print(
                KINDS[j],
                CERTS[j - 8].name,
                round(float(radius(i, j)), 7),
                round(float(min(a)), 6),
                stats[:2],
                max(map(abs, radial(x, float(radius(i, j)))[:2])),
                flush=True,
            )
