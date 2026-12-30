"""Heuristic multilevel upper search: never treat a miss as a lower bound."""
from pathlib import Path
import os
import subprocess as sp
import sys
import time
from core import gen,WORK

def trial(raw:Path,n:int,seed:int,t:int,ini:Path|None,label:Path,phase:int,steps:int)->int:
    proc=sp.run(["work/level",str(raw),str(n),str(seed),str(t/10000),str(steps),
                 str(ini or "-"),str(label),"-","1",str(phase),str(min(n,12000))],capture_output=True,text=True)
    if proc.returncode==6:return 10**8
    proc.check_returncode()
    return int(proc.stdout.split("gap=")[1])

def search(kind:str,seed:int,levels:list[int])->None:
    raw=gen(kind,seed,max(levels))
    best=9400
    prev:Path|None=None
    for n in levels:
        path=WORK/f"{kind}-{seed}-{n}"
        start=time.process_time()+os.times().children_user
        win=path.with_suffix(".col")
        if win.exists() and path.with_suffix(".n").exists():
            best=int(path.with_suffix(".n").read_text())
            prev=win
            print(path,"resume",best,flush=True)
            continue
        cand=path.with_suffix(".partial")
        k=0
        # First find a feasible level, then descend on the same initialisation.
        t=best if prev is None else best+70
        good=10001
        bad=8000
        while k<13:
            k+=1
            base=win if good<=10000 else prev
            gap=trial(raw,n,seed+7*k,t,base,cand,seed%120,9000 if n<3000 else 12500)
            if gap==0:
                cand.replace(win)
                good=t
            else:bad=t
            print(path,t,gap,round(time.process_time()+os.times().children_user-start,3),flush=True)
            if good>10000:
                if t>=9999:break
                t=min(9999,t+120)
            elif bad==8000:t=good-130
            elif good-bad>=10:t=(good+bad)//2
            else:break
        if good>10000:raise ValueError("no colour")
        best=good
        prev=win
        path.with_suffix(".n").write_text(str(best)+"\n")
        print("PASS",kind,seed,n,best,bad,flush=True)

if __name__=="__main__":
    search(sys.argv[1],int(sys.argv[2]),list(map(int,sys.argv[3:])))
