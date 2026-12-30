from core import generate, radial, radius
from variants import grid

if __name__ == "__main__":
    for i, j in grid():
        x, y, W, info = generate(i, j, 37, 0, 512)
        err = max(map(abs, radial(x, float(radius(i, j)))[:2]))
        assert err < 1.0e-10, (i, j, err)
    print("59 prescribed contact shapes verified at 512 points")
