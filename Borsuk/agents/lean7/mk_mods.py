"""Module sources for the lean7 build (agent lean7).
Copies verbatim inputs into [local file] as importable Lean modules and records sha256.
Usage (repo root): uv run --no-project python Borsuk/agents/lean7/mk_mods.py"""
import os as _paths_os
import hashlib
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[3]
MODS = ROOT / (_paths_os.environ.get('RIEMANN_PATH_D3DD273AD5', 'input-d3dd273ad5'))
SRC = {
    'L7Route': ('Borsuk/agents/lean6/Route6.lean', 'theorem borsuk4_iff_open_pow'),
    'L7Pow': ('Borsuk/agents/lean4/p7lean/P7Pow_3795.lean', 'theorem P7Pow_final : P7Red.P7Pow (759 / 2000) (1 / 4)'),
    'L7T4': ('Borsuk/agents/lean6/T4Cell_0369.lean', 'theorem T4Cell_0369 : T4Red.T4Cell (369 / 1000) (-7 / 32)'),
}


def main() -> None:
    MODS.mkdir(parents=True, exist_ok=True)
    lines = []
    for mod, (rel, marker) in SRC.items():
        text = (ROOT / rel).read_text()
        if marker not in text:
            raise SystemExit('marker missing in %s' % rel)
        (MODS / (mod + '.lean')).write_text(text)
        lines.append('%s <- %s sha256 %s' % (mod, rel, hashlib.sha256(text.encode()).hexdigest()))
    (MODS / 'SOURCES.txt').write_text('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()

