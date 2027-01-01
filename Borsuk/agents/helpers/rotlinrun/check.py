"""Verify a complete eight-tile signed enclosure (optional mixed-depth logs)."""
from fractions import Fraction as F
from pathlib import Path
import sys


def main() -> None:
    if len(sys.argv) < 2:
        raise SystemExit("usage: check.py LOG...")
    assert F(2237, 1000)**2 > 5
    assert (10 / (F(22, 7)**2 * F(2237, 1000))) > F(9, 20)
    nums: dict[int, F] = {}
    parameters: tuple[F, ...] | None = None
    hashes: dict[str, str] = {}
    for log in sys.argv[1:]:
        seen: set[int] = set()
        current: tuple[F, ...] | None = None
        for line in Path(log).read_text().splitlines():
            if line.startswith("params "):
                assert current is None
                current = tuple(map(F, line.split()[1:]))
                assert len(current) == 2 and 0 < current[0] <= F(1, 10000)
                assert current[1] in (F(17, 250), F(78, 625))
                assert parameters is None or parameters == current
                parameters = current
            fields = line.split()
            if len(fields) == 2 and fields[1] in ("generate.py", "integral.cpp", "check.py", "replay.sh"):
                digest, source = fields
                assert len(digest) == 64 and hashes.setdefault(source, digest) == digest
            if line.startswith("fixed "):
                _, tile, depth, leaves, num, slash, den, fingerprint, *_ = line.split()
                j, d = int(tile), int(depth)
                assert current is not None and 1 <= j <= 16
                seen.add(j)
                assert (int(leaves), slash, den) == (1 << d, "/", "2^94")
                assert len(fingerprint) == 16 and all(c in "0123456789abcdef" for c in fingerprint)
                value = F(int(num), 1 << 94)
                nums[j] = min(nums.get(j, value), value)
        assert current is not None and seen
    assert len(hashes) == 4 and set(range(2, 9)) <= nums.keys(), f"tiles present: {sorted(nums)}"
    covers = [set(range(2, 9)) | option for option in ({1}, set(range(9, 17)))]
    choices = [max(cover, key=nums.__getitem__) for cover in covers if cover <= nums.keys()]
    assert choices, "neither parent 1 nor all eight of its subtiles were checked"
    worst = min(choices, key=nums.__getitem__)
    s = nums[worst]
    assert s < 0, f"not negative; tile {worst}: S={s} ({float(s):.12f})"
    bound = F(9, 20)*s
    print(f"certified: parameters={parameters}; tile={worst}; S={s}; signed upper bound <= {bound} ({float(bound):.12f})")


if __name__ == "__main__":
    main()
