"""Hand off a single locked controller to a new session. No model or wrapper stays."""

import os
import subprocess as sp
import sys
from pathlib import Path


def main() -> None:
    root = Path(__file__).resolve().parent
    work = root / "work"
    reader, writer = os.pipe()
    with (work / "run.log").open("ab", buffering=0) as out:
        p = sp.Popen(
            [sys.executable, "-B", str(root / "production.py"), str(writer)],
            cwd=root,
            start_new_session=True,
            stdin=sp.DEVNULL,
            stdout=out,
            stderr=out,
            close_fds=True,
            pass_fds=(writer,),
        )
    os.close(writer)
    ready = os.read(reader, 64)
    os.close(reader)
    if ready != b"ready":
        raise SystemExit("not launched; check work/run.log and work/lock")
    (work / "pid").write_text(str(p.pid) + "\n")
    print(f"controller {p.pid}, detached. See work/PROGRESS and VERDICT.")


if __name__ == "__main__":
    main()
