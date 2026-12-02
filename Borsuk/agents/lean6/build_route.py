"""Assemble Borsuk/agents/lean6/Route6.lean = lean4's Borsuk4Obligations.lean + obl/pow_route.txt (verbatim) + route_part.txt (agent lean6).
Usage: uv run --no-project python Borsuk/agents/lean6/build_route.py
Then (repo root): bash .scratch/lean4/leanrun.sh -- lake env lean Borsuk/agents/lean6/Route6.lean"""
import hashlib
import pathlib

D = pathlib.Path(__file__).resolve().parent
OBL = D.parent / 'lean4' / 'Borsuk4Obligations.lean'
POW = D.parent / 'lean4' / 'obl' / 'pow_route.txt'


def main() -> None:
    obl = OBL.read_text()
    assert 'def Mid5 (r₀ : ℝ) : Prop' in obl and 'theorem contact_normal_form' in obl, 'not the Settle4 obligations'
    pw = POW.read_text()
    assert 'def P7Pow (r₀ β : ℝ) : Prop' in pw and 'theorem powerCell_bounded' in pw, 'not lean4 pow_route.txt'
    part = (D / 'route_part.txt').read_text()
    sha = hashlib.sha256(obl.encode()).hexdigest()
    shp = hashlib.sha256(pw.encode()).hexdigest()
    out = obl.rstrip('\n') + '\n' + pw.rstrip('\n') + '\n' + part
    out = out.replace('open scoped InnerProductSpace\n', '-- Route6.lean (lean6): lean4 Borsuk4Obligations.lean (sha256 ' + sha + ') + lean4 obl/pow_route.txt (sha256 ' + shp + '), verbatim, + route_part.txt\n\nopen scoped InnerProductSpace\n', 1)
    (D / 'Route6.lean').write_text(out)
    print('wrote Route6.lean', len(out.splitlines()), 'lines; obligations sha256', sha)


if __name__ == '__main__':
    main()
