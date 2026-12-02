"""Assemble Borsuk/agents/lean6/Route6_P7.lean = Route6.lean (lean4 obligations + lean6 route, verbatim)
+ lean4's p7lean/P7Cell_<tag>.lean (verbatim) + glue discharging P7Cell r5 (agent lean6).
Usage: uv run --no-project python Borsuk/agents/lean6/assemble_route.py [P7CELL R0 OUT]
Defaults: Borsuk/agents/lean4/p7lean/P7Cell_38305.lean, 7661/20000, Borsuk/agents/lean6/Route6_P7.lean.
Then (repo root): bash .scratch/lean4/leanrun.sh -- lake env lean OUT"""
import hashlib
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[3]
D = pathlib.Path(__file__).resolve().parent
ARGS = sys.argv[1:]
P7 = ROOT / (ARGS[0] if len(ARGS) > 0 else 'Borsuk/agents/lean4/p7lean/P7Cell_38305.lean')
R0 = ARGS[1] if len(ARGS) > 1 else '7661/20000'
OUT = ROOT / (ARGS[2] if len(ARGS) > 2 else 'Borsuk/agents/lean6/Route6_P7.lean')


def split(text: str) -> tuple[list[str], str]:
    imps = [ln for ln in text.splitlines() if ln.startswith('import ')]
    body = '\n'.join(ln for ln in text.splitlines() if not ln.startswith('import '))
    return imps, body


def main() -> None:
    route = (D / 'Route6.lean').read_text()
    p7 = P7.read_text()
    ri, rb = split(route)
    pi, pb = split(p7)
    assert 'theorem borsuk4_iff_open_cert' in rb, 'Route6.lean: run build_route.py first'
    assert 'theorem P7Cell_final : P7Red.P7Cell (' + R0 + ')' in pb, 'P7Cell_final missing'
    imps: list[str] = []
    for ln in ri + pi:
        if ln not in imps:
            imps.append(ln)
    tag = R0.split('/')[0]
    tail = '''
/-! ## P7Cell (R0) discharged (agent lean6): P7Red.P7Cell and Settle4.P7Cell are the same Prop (identical text). -/

theorem Settle4.P7Cell_TAG : Settle4.P7Cell (R0) := P7Cell_final

/-- Five-contact rule at r₅ = R0 (no hypotheses). -/
theorem Settle4.P7Rule_TAG : Settle4.P7Rule (R0) := Settle4.P7Rule_of_P7Cell _ Settle4.P7Cell_TAG

/-- **Route by contact type, P7 discharged**: Borsuk(4) ⟺ Open3 ∧ Open4 0.369 ∧ Open5 (R0), given T4. -/
theorem Settle4.borsuk4_iff_open_TAG (hT : Settle4.T4Cell (369/1000) (-7/32)) :
    Settle4.Borsuk4 ↔ Settle4.Open3 ∧ Settle4.Open4 (369/1000) ∧ Settle4.Open5 (R0) :=
  Settle4.borsuk4_iff_open_cert hT Settle4.P7Cell_TAG

#print axioms Settle4.P7Cell_TAG
#print axioms Settle4.P7Rule_TAG
#print axioms Settle4.borsuk4_iff_open_TAG
'''.replace('TAG', tag).replace('R0', R0)
    sha = {p.name: hashlib.sha256(p.read_bytes()).hexdigest() for p in (D / 'Route6.lean', P7)}
    head = ('\n'.join(imps) + '\n\n/-! # Borsuk(4) route by contact type + P7Cell (' + R0 + ') in one file (agent lean6).\n'
            'Assembled by Borsuk/agents/lean6/assemble_route.py from Route6.lean (sha256 ' + sha['Route6.lean'] + ') and '
            + str(P7.relative_to(ROOT)) + ' (sha256 ' + sha[P7.name] + '). -/\n')
    OUT.write_text(head + rb.rstrip('\n') + '\n\n' + pb.rstrip('\n') + '\n' + tail)
    print('wrote', OUT.relative_to(ROOT), len(OUT.read_text().splitlines()), 'lines')


if __name__ == '__main__':
    main()
