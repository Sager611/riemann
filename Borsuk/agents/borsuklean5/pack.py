"""Translate upper candidates in small modules sharing one moment table."""
from pathlib import Path
import json
import make_bills as mb
import make_data as md

root = Path(__file__).parent
rows: list[list[list[int]]] = [json.loads((root/f'upper{i}.tmp').read_text()) for i in range(149)]
(root/'upper.json').write_text(json.dumps(rows, separators=(',',':')))
table = mb.moments()


def cell(i: int) -> str:
    row = rows[i]
    n = 51+i
    a,b,x,y,z,t = row[0]
    forms = ',\n    '.join(map(md.h,row[2:-2]))
    data = mb.bill(n,row,table)
    bill = data[data.index('def bill'):data.index('theorem work')]
    return f"""def c{n} : Cell :=
  ⟨{a},{b},{md.h([x,y,z,-10**8,t])},{row[1]},
   [{forms}],
   [{md.cuts(row[-2])}],
   [{md.cuts(row[-1])}]⟩

{bill}
"""


for j in range(15):
    ids=range(10*j,min(10*j+10,len(rows)))
    paid = ','.join(f'(c{51+i},bill{51+i})' for i in ids)
    data = ''.join(cell(i) for i in ids)
    (root/f'High{j}.lean').write_text(f"""import Envelope

namespace Five.Moment

{data}
def block{j} : List (Cell × (J → J → Coeff)) := [{paid}]

theorem high{j} : block{j}.all (fun (c,b) => cert c b && both c && work c b) = true :=
  by native_decide

end Five.Moment
""")
