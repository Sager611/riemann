from panels import ROOT, frames, prep, process

out = ROOT / "MIXED.tsv"
out.write_text((ROOT / "CONTROL.tsv").read_text().splitlines()[0] + "\n")
p = frames(4096, 39827)
for k, r in [(0, (0.1 + 0.8 / 3**0.5) ** 2), (1, 0.314), (2, 0.314)]:
    process(f"blend{k}", r, p, prep(p, k, r), out, 110)
    print(k, flush=True)
