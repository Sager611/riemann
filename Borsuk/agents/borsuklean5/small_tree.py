"""Translate the untrusted exact certificate to compact integer streams."""
from pathlib import Path
import sys

root=Path(__file__).parent
type Boxes = list[list[int]]
type Node = tuple[str,list[int],Boxes]


def nodes() -> list[Node]:
    a = [0,1000000,-3333334,3333334,-1000000,1000000]
    stack: list[Boxes] = [[[*a[:2],0,*a[3:]],a,a,a]]
    result: list[Node]=[]
    with (root/'tree.tmp').open() as lines:
        next(lines)
        for line in lines:
            if not line.strip():
                continue
            boxes=stack.pop()
            op, *args=line.split()
            nums=list(map(int,args[:64]))
            if op=='S':
                k,d,v=nums
                for shift in range(2):
                    child=[b.copy() for b in boxes]
                    child[k][2*d+shift]=v
                    stack.append(child)
            result.append((op,nums,boxes))
    if stack:
        raise ValueError('incomplete tree')
    return result


def mk(vals: list[int]) -> str:
    return '⟨'+','.join(map(str,vals))+'⟩'


def box(v: list[int]) -> str:
    return '⟨'+','.join(mk(v[i:i+2]) for i in [0,2,4])+'⟩'


def quad(vals: list[int],bound: int) -> str:
    rows=[[0,1,2,3],[1,4,5,6],[2,5,7,8],[3,6,8,9],[10,11,12,13]]
    return '⟨'+','.join(mk([vals[i] for i in row]) for row in rows)+','+str(bound)+'⟩'


def pilot(n: int) -> None:
    lines=['import SmallCode','open Small']
    for i,(_,a,b) in enumerate([z for z in nodes() if z[0]=='C'][:n]):
        for j in range(4):
            q=quad(a[8+14*j:22+14*j],a[4+j])
            lines.append(f'def t{i}_{j} := verify {q} {str(bool(j%2)).lower()} {box(b[j])} 64')
    lines.append('#eval ['+','.join('t'+str(i)+'_'+str(j) for i in range(n) for j in range(4))+']')
    (root/'Quick.lean').write_text('\n'.join(lines)+'\n')


if __name__ == '__main__':
    pilot(int(sys.argv[1]))


def sample(step: int) -> None:
    raw=[' '.join(map(str,[*a,*sum(b,[])])) for tag,a,b in nodes() if tag=='C']
    sample='\n'.join(raw[::step])
    data=f'''import MatrixCode
open Small
def lines : String := "{sample}"
#eval (lines.splitOn "\\n").map pilot
#eval conc positive 50
#eval separate positive positive 60
'''
    (root/'SmallPilot.lean').write_text(data)


def state(stack: list[Boxes]) -> str:
    return '[\n  '+',\n  '.join('⟨'+','.join(map(box,b))+'⟩' for b in reversed(stack))+']'


def parts() -> None:
    a = [0,1000000,-3333334,3333334,-1000000,1000000]
    stack: list[Boxes] = [[[*a[:2],0,*a[3:]],a,a,a]]
    before = state(stack)
    lines: list[str] = []
    n = 0
    count = 0
    allnodes = nodes()
    for i,(tag,args,expected) in enumerate(allnodes):
        boxes=stack.pop()
        if boxes!=expected:
            raise ValueError(i)
        if tag=='S':
            k,d,v=args
            for shift in range(2):
                child=[b.copy() for b in boxes]
                child[k][2*d+shift]=v
                stack.append(child)
        count+=int(tag=='C')
        if tag=='C':
            lines.append(' '.join(map(str,args)))
        elif tag=='S':
            lines.append('S '+' '.join(map(str,args)))
        else:
            lines.append(tag)
        if count>=90 or len(lines)>=18000 or i+1==len(allnodes):
            after=state(stack)
            text='\n'.join(lines)
            (root/f'Piece{n}.lean').write_text(f"""import Traverse

namespace Small

def word{n} := "{text}"

def input{n} : Stack := {before}

def output{n} : Stack := {after}

theorem piece{n} : part word{n} input{n} output{n} = true := by native_decide
end Small
""")
            n+=1
            count=0
            before=after
            lines=[]
    print(n)
