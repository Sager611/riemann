"""Translate published rows. Lean rechecks every inequality and the domain."""
from pathlib import Path
import json

root = Path(__file__).parent
rows: list[list[list[int]]] = json.loads((root.parent / 'borsukfive4/cells.json').read_text())


def h(q: list[int]) -> str:
    if len(q) != 5:
        raise ValueError(q)
    return '⟨' + ','.join(map(str, q)) + '⟩'


def cuts(q: list[int]) -> str:
    if len(q) % 5:
        raise ValueError(q)
    return ',\n    '.join('⟨' + str(q[j]) + ',' + h(q[j+1:j+5] + [0]) + '⟩'
                          for j in range(0, len(q), 5))


for n, row in enumerate(rows):
    a, b, x, y, z, t = row[0]
    forms = ',\n    '.join(map(h, row[2:-2]))
    data = f"""import Distance

namespace Five

def c{n} : Cell :=
  ⟨{a},{b},{h([x,y,z,-10**8,t])},{row[1]},
   [{forms}],
   [{cuts(row[-2])}],
   [{cuts(row[-1])}]⟩

theorem poly{n} : both c{n} = true := by native_decide
end Five
"""
    (root / f'Row{n}.lean').write_text(data)
