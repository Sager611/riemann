"""Assemble Borsuk4Obligations.lean from obl/part*.txt and the cone code of BorsukCone.lean (single self-contained
file: `lake env lean` compiles one file at a time, so the cone lemma is copied, not imported)."""
import pathlib

d = pathlib.Path(__file__).parent
cone = (d / 'BorsukCone.lean').read_text()
body = cone[cone.index('namespace BorsukCone'):]
body = '\n'.join(l for l in body.splitlines() if not l.startswith('#print axioms'))
body = body.replace('/-- The ambient space ℝ⁴. -/\nabbrev E := EuclideanSpace ℝ (Fin 4)\n', '')
assert 'abbrev E' not in body
body = body.replace('namespace BorsukCone', 'namespace Cone').replace('end BorsukCone', 'end Cone')
parts = sorted(p for p in (d / 'obl').glob('part*.txt'))
texts = {p.name: p.read_text() for p in parts}
out = texts['part1.txt']
out += texts.get('part2.txt', '')
out += '\n/-! ## 4. Low regime (O4): central cones (copied from BorsukCone.lean) -/\n\n' + body + '\n'
out += texts['part3.txt']
out += texts.get('part4.txt', '')
(d / 'Borsuk4Obligations.lean').write_text(out)
print('wrote', d / 'Borsuk4Obligations.lean', len(out.splitlines()), 'lines')
