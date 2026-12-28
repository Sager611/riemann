"""Summarize certified radii, geometry and warm-search timings."""

import json

from points import ROOT, model


def main() -> None:
    rows = []
    for f in (ROOT / "cert").glob("*.json"):
        name, xs, w, m, mode, *_rest = json.loads(f.read_text())
        r, _, lam = model(xs)
        hist = json.loads((ROOT / "results" / f.name).read_text())
        cpu = hist[-1][-1]
        failed = min([record[1] for record in hist if not record[2] and record[1] > w], default=0)
        rows.append((r, name, min(lam), m / 1e6, w / 1e6, mode, failed / 1e6, cpu))
    print("| Centre | r | min λ | m | w | mode | first larger miss | CPU s |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    for r, key, low, m, h, v, miss, t in sorted(rows):
        print(
            f"| [{key}](cert/{key}.json) | {r:.6f} | {low:.5f} | {m:.5f} | {h:.6f} | {v} | {miss:.6f} | {t:.2f} |"
        )


if __name__ == "__main__":
    main()
