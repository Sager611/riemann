"""One controller, three single-thread binary slots. No shell, no remote work."""

from __future__ import annotations

import ctypes
import fcntl
import hashlib
import os
import resource
import shutil
import signal
import subprocess as sp
import sys
import tempfile
import threading
import time
from pathlib import Path
from typing import NamedTuple

from build import BIN, LIMIT, ROOT, WORK, T, digest
from pilot import SEEDS, mesh_args
from region import (
    MANIFEST,
    UPSTREAM,
    binaries,
    inputs,
    show,
    validate,
    write,
)
from tiles import Job, Try, attempts

BUDGET = 21.4 * 86400
SLOTS = 3
SCRATCH = WORK / "scratch"
CLOCK = WORK / "cpu"
HALT = threading.Event()
LOCK = threading.RLock()
START = time.process_time()
START_USED = 0.0
CHILD_USED = 0.0
SITES = 0
LAST_CHECK = 0.0
CHECKED = 0
HARD_RSS = 288 * 1024**2
CHILD_ENV = {
    **{k: v for k, v in os.environ.items() if k in ("PATH", "HOME", "TMPDIR", "LANG")},
    "LC_ALL": "C",
    "MallocLargeCache": "0",
    "OMP_NUM_THREADS": "1",
    "VECLIB_MAXIMUM_THREADS": "1",
    "OPENBLAS_NUM_THREADS": "1",
}
if sys.platform != "darwin":
    raise RuntimeError("compute runner uses Darwin proc_pidinfo")
pidinfo = ctypes.CDLL("/usr/lib/libproc.dylib").proc_pidinfo
pidinfo.argtypes = [ctypes.c_int, ctypes.c_int, ctypes.c_uint64, ctypes.c_void_p, ctypes.c_int]
pidinfo.restype = ctypes.c_int


def memory(pid: int) -> int:
    buf = ctypes.create_string_buffer(96)
    if pidinfo(pid, 4, 0, buf, 96) != 96:
        return 0
    return ctypes.c_uint64.from_buffer(buf, 8).value


class Stop(RuntimeError):
    pass


def total() -> float:
    return START_USED + time.process_time() - START + CHILD_USED


def account(delta: float) -> None:
    global CHILD_USED
    with LOCK:
        CHILD_USED += delta
        write(CLOCK, f"{total():.6f}\n")


DISK_RESERVE = 12 * 1024**3
DISK_RETRY = 600
RECHECK_AT = 0.0


def disk_delay() -> float:
    global RECHECK_AT
    with LOCK:
        now = time.monotonic()
        if now >= RECHECK_AT:
            if shutil.disk_usage(ROOT).free < DISK_RESERVE:
                print("Below 12 GiB free; pausing for 10 minutes.", flush=True)
                RECHECK_AT = now + DISK_RETRY
            elif RECHECK_AT:
                print("Disk reserve restored; resuming.", flush=True)
                RECHECK_AT = 0.0
        return max(0.0, RECHECK_AT - now)


def wait_disk(pid: int | None) -> float:
    delay = disk_delay()
    if not delay:
        return 0.0
    start = time.monotonic()
    if pid is not None:
        try:
            os.kill(pid, signal.SIGSTOP)
        except ProcessLookupError:
            return 0.0
    try:
        while delay:
            if HALT.wait(delay):
                raise Stop("interrupt")
            delay = disk_delay()
    finally:
        if pid is not None:
            try:
                os.kill(pid, signal.SIGCONT)
            except ProcessLookupError:
                pass
    return time.monotonic() - start


def guard(pid: int | None = None) -> float:
    global LAST_CHECK, CHECKED
    if HALT.is_set():
        raise Stop("interrupt")
    if total() > BUDGET - 3600:
        raise Stop("CPU reserve reached")
    paused = wait_disk(pid)
    if memory(os.getpid()) >= HARD_RSS:
        raise Stop("controller RSS")
    now = time.monotonic()
    with LOCK:
        if now - LAST_CHECK >= 10:
            used = 0
            for folder, names, files in os.walk(ROOT):
                if Path(folder) == WORK and "scratch" in names:
                    names.remove("scratch")
                for name in files:
                    try:
                        used += (Path(folder) / name).lstat().st_blocks * 512
                    except FileNotFoundError:
                        pass  # atomic status/checkpoint rotation
            CHECKED = used
            LAST_CHECK = now
        if CHECKED >= 1_700_000_000:
            raise Stop("workspace disk reserve")
    return paused


def configure() -> None:
    global START_USED
    if os.getpriority(os.PRIO_PROCESS, 0) < 15:
        os.setpriority(os.PRIO_PROCESS, 0, 15)
    assert os.getpriority(os.PRIO_PROCESS, 0) >= 15
    resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
    soft, hard = resource.getrlimit(resource.RLIMIT_FSIZE)
    resource.setrlimit(
        resource.RLIMIT_FSIZE, (min(360_000_000, soft) if soft >= 0 else 360_000_000, hard)
    )
    START_USED = float(CLOCK.read_text()) if CLOCK.exists() else 0.0
    assert 0 <= START_USED < BUDGET
    if not 0 < memory(os.getpid()) < HARD_RSS:
        raise Stop("no RSS monitor")
    for sig in (signal.SIGINT, signal.SIGTERM):
        signal.signal(sig, lambda *_: HALT.set())
    guard()


def start_lock():
    WORK.mkdir(exist_ok=True)
    file = (WORK / "lock").open("a+")
    try:
        fcntl.flock(file, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        raise SystemExit("already active") from None
    return file


class Outcome(NamedTuple):
    code: int
    line: str
    seconds: float
    peak: int


class Result(NamedTuple):
    job: Job
    tried: list[list]
    pick: Try
    log: list | None
    sample: Path | None


def run(name: str, args: list[str], dest: Path, env: dict[str, str]) -> Outcome:
    guard()
    started = time.monotonic()
    peak = 0
    with dest.open("wb") as out:
        child = sp.Popen(
            [str(BIN / name), *args],
            stdin=sp.DEVNULL,
            stdout=out,
            stderr=out,
            env=env,
            cwd=dest.parent,
            close_fds=True,
        )
        killed = ""
        try:
            while True:
                pid, status, rusage = os.wait4(child.pid, os.WNOHANG)
                if pid:
                    break
                peak = max(peak, memory(child.pid))
                if peak > HARD_RSS or time.monotonic() - started > 900:
                    killed = "memory" if peak > HARD_RSS else "timeout"
                    try:
                        os.kill(child.pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    pid, status, rusage = os.wait4(child.pid, 0)
                    break
                started += guard(child.pid)
                time.sleep(0.25)
            child.returncode = os.waitstatus_to_exitcode(status)
        finally:
            if child.returncode is None:
                try:
                    os.kill(child.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                _, status, usage = os.wait4(child.pid, 0)
                child.returncode = os.waitstatus_to_exitcode(status)
                account(usage.ru_utime + usage.ru_stime)
        spent = rusage.ru_utime + rusage.ru_stime
        account(spent)
    if dest.stat().st_size > 1000000:
        raise Stop("abnormal child output")
    return Outcome(
        child.returncode, killed or dest.read_text(errors="replace").strip(), round(spent, 4), peak
    )


def trial(
    job: Job, trial: Try, folder: Path, seal: str, retain: bool
) -> tuple[list, list | None, Path | None]:
    b = job.box
    n, i, typ = trial
    prefix = "g" if typ == "g" else "p"
    env = CHILD_ENV.copy()
    if typ == "x":
        env.update(CI="220", K1="60", KI="125", ROUNDS="3")
    out = folder / "child"
    raw = folder / "proof.bin"
    cx = folder / "mesh.cx"
    for p in (raw, cx):
        p.unlink(missing_ok=True)
    report = []
    mesh = run(prefix + "mesh", mesh_args(show(b), n, i, folder), out, env)
    report.append([*trial, mesh.code, mesh.line[-120:], mesh.seconds, mesh.peak])
    if mesh.code or not cx.exists():
        return report, None, None
    prog = "small" + prefix if n == 10 else prefix + "box"
    gen = run(prog, [*show(b), T, str(cx), str(raw)], out, env)
    report.append([gen.code, gen.line[-170:], gen.seconds, gen.peak])
    if gen.code or not raw.exists() or raw.stat().st_size < 217:
        return report, None, None
    sha = digest(raw)
    size = raw.stat().st_size
    # Always run both on any complete proposal, even on checker-1 rejection.
    x = run("check1", [str(raw), T], out, env)
    y = run("check2", [str(raw), LIMIT], out, env)
    assert digest(raw) == sha
    report.extend([[v.code, v.line[-170:], v.seconds, v.peak] for v in (x, y)])
    if x.code or y.code:
        raw.unlink()
        return report, None, None
    log = [
        seal,
        hashlib.sha256(SEEDS[2480 * i : 2480 * (i + 1)]).hexdigest(),
        size,
        sha,
        [T, LIMIT],
        x.code,
        x.line,
        y.code,
        y.line,
    ]
    validate(b, n, i, typ, seal, log)
    saved = None
    if retain:
        saved = SCRATCH / (sha + ".sample")
        raw.replace(saved)
    else:
        raw.unlink()
    return report, log, saved


def work(job: Job, seal: str, retain: bool = False) -> Result:
    reports = []
    candidates = attempts(job)
    with tempfile.TemporaryDirectory(dir=SCRATCH, prefix="task-") as name:
        for pick in candidates:
            details, log, sample = trial(job, pick, Path(name), seal, retain)
            reports.append(details)
            if log is not None:
                return Result(job, reports, pick, log, sample)
    return Result(job, reports, candidates[0], None, None)


def prepare() -> str:
    configure()
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for p in SCRATCH.glob("task-*"):
        if p.is_dir():
            shutil.rmtree(p)
    for p in SCRATCH.glob("*.sample"):
        p.unlink()
    if not MANIFEST.exists():
        write(UPSTREAM, inputs())
        write(MANIFEST, binaries())
    assert inputs() == UPSTREAM.read_text() and binaries() == MANIFEST.read_text()
    return digest(MANIFEST)
