"""Run from this directory. Import the original search, not its original core."""
import sys
import subprocess as sp
from pathlib import Path
from core import cases,WORK
sys.path.insert(1,"../borsukcomplete4")
import map as engine
from freeze import save
from lower import main as witness

for name in cases():
    for seed in (191,747):
        stem=f"{name}-{seed}"
        file=Path(f"data/{stem}-16384.col")
        if not file.exists():
            engine.search(name,seed,[1536,4096,8192,16384])
            save(stem)
        bound=int((WORK/f"{stem}-16384.n").read_text())
        print("FREE",stem,bound,flush=True)
        if bound>9485:raise ArithmeticError(stem)
        sp.run(["work/support",f"work/{stem}.grid",str(file),f"fits/{stem}.fit"],check=True)
        print("REPLAY",stem,sp.check_output(["work/replayfit",f"work/{stem}.grid",f"fits/{stem}.fit",str(len(cases()[name]))],text=True).strip(),flush=True)
        sys.argv=[sys.argv[0],stem]
        witness()
