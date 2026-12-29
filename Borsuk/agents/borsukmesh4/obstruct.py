"""Optional independent graph colouring falsification check."""


def colour(adj: list[int], n: int = 5, mask: int = -1) -> tuple[bool, int]:
    if mask < 0:
        mask = (1 << len(adj)) - 1
    calls = 0

    def search(left: int, groups: list[int]) -> bool:
        nonlocal calls
        calls += 1
        if not left:
            return True
        best = max(
            (sum(bool(row & g) for g in groups), (row & left).bit_count(), i)
            for i, row in enumerate(adj)
            if left >> i & 1
        )
        i = best[2]
        for j in range(min(n, len(groups) + 1)):
            if j < len(groups) and groups[j] & adj[i]:
                continue
            new = groups[:]
            if j == len(new):
                new.append(0)
            new[j] |= 1 << i
            if search(left ^ (1 << i), new):
                return True
        return False

    return search(mask, []), calls
