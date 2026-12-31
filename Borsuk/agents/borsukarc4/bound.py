"""Lower bound by exhaustive DSATUR on the original seed with conservative long-edge tests."""
from core import cases,Spec
from check import R,S,plane
from verify import trig

def graph(specs:list[Spec],t:int)->list[int]:
    adj=[0]*len(specs)
    for i,(tag,u) in enumerate(specs):
        a=R[tag]
        for j in range(i):
            name,v=specs[j]
            b=R[name]
            c=trig(u-v)[0]
            if plane(a,b)+a.r**2+b.r**2-2*a.r*b.r*c>3*t*t+1:
                adj[i]|=1<<j
                adj[j]|=1<<i
    return adj

def obstructed(adj:list[int])->tuple[bool,int]:
    used=[0]*5
    nodes=0
    def visit(rem:int)->bool:
        nonlocal nodes
        nodes+=1
        if nodes>100000:raise TimeoutError
        if rem==0:return False
        high=-1
        todo=rem
        pick=0
        while todo:
            z=todo&-todo
            todo-=z
            i=z.bit_length()-1
            saturation=sum(bool(c&adj[i]) for c in used)
            if saturation==5:return True
            score=saturation*len(adj)+(adj[i]&rem).bit_count()
            if score>high:pick=i;high=score
        bit=1<<pick
        for k,mask in enumerate(used):
            if adj[pick]&mask:continue
            used[k]=mask|bit
            if not visit(rem^bit):return False
            used[k]=mask
            if mask==0:break
        return True
    return visit((1<<len(adj))-1),nodes

def solve(name:str,sites:list[Spec])->None:
    best=0
    for t in (7400,7600,7800,8000,8200,8400,8600,8800,9000,9200,9400,9485):
        try:
            ok,n=obstructed(graph(sites,t))
        except TimeoutError:
            print(name,t,"inconclusive")
            break
        if not ok:break
        best=t
        print(name,t,"lower",n,flush=True)
    print("RESULT",name,len(sites),best,flush=True)

if __name__=="__main__":
    for key,rows in cases().items():
        solve(key,rows[:96])
