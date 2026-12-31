"""Resumable ascending mesh coverage. Published claims only come from reloaded receipts."""

from __future__ import annotations

import ast
import contextlib
import io
import json
import os
import sys
import time
from collections import deque
from concurrent.futures import FIRST_COMPLETED, Future, ThreadPoolExecutor, wait
from datetime import datetime, timezone
from pathlib import Path
from typing import TextIO

import radial
import region
from build import ROOT, WORK, digest
from region import (
    MANIFEST,
    RECORDS,
    SLICES,
    UPSTREAM,
    Box,
    U,
    legacy,
    linehash,
    load,
    manifest,
    serial,
    show,
    write,
)
from runner import (
    HALT,
    SLOTS,
    Result,
    Stop,
    account,
    guard,
    prepare,
    start_lock,
    total,
    work,
)
from tiles import Job, contains, eligible, first, split

PROGRESS = WORK / "PROGRESS"
FINAL = ROOT / "VERDICT"
SAMPLE = WORK / "sample.bin"
RESTART = "cd Borsuk/agents/borsuklow4 && ./launch.sh"
STATUS = ROOT / "STATUS.md"
ETA = "2027-01-03 to 2027-01-10 UTC at 2–3 effective cores, depending on adaptive splits"
LIMIT = 16
LAST = 0.0


def utc() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M:%S UTC")


def update(state: str, note: str) -> None:
    global LAST
    lines = [
        state,
        utc(),
        f"Restart from repository root: {RESTART}",
        f"Expected end: {ETA}.",
        "A .314→.315→.316→.317 then B .31675→.3175→.31825→.319. T=.9998.",
        "Radial result: radial/VERDICT .31408/.3168247. Review pending.",
        "One controller, three single-thread children maximum, nice ≥15. No secondary runs.",
        "Budget 21.4 CPU days. Below 12 GiB free: pause, retry every 10 min. Usage <3 GB.",
        "Receipts in receipts/. Each work/PROGRESS line follows exact full-slice coverage.",
        f"CPU used {total() / 86400:.5f} days. {note}",
    ]
    write(STATUS, "\n".join(lines) + "\n")
    LAST = time.monotonic()


def append(f: TextIO, row: list) -> str:
    line = serial(row) + "\n"
    f.write(line)
    f.flush()
    os.fsync(f.fileno())
    return linehash(line)


def clean_tail(path: Path) -> None:
    # A kill mid-append can leave one incomplete JSON row. Never accept it.
    if not path.exists():
        path.touch()
    with path.open("rb+") as f:
        last = 0
        while line := f.readline():
            if not line.endswith(b"\n"):
                f.truncate(last)
                break
            last = f.tell()


def chain(path: Path) -> str:
    last = "0" * 64
    with path.open() as f:
        for line in f:
            last = linehash(line)
    return last


def paths(sid: int) -> tuple[Path, Path]:
    name = SLICES[sid][0]
    return RECORDS / (name + ".jsonl"), WORK / (name + ".events")


def prior(sid: int, seal: str) -> list[Box]:
    base = legacy().copy()
    for j in range(sid):
        base.extend(item[4] for item in load(paths(j)[0], seal))
    return base


def recover(sid: int, seal: str) -> tuple[list[Box], deque[Job]]:
    path, journal = paths(sid)
    for f in (path, journal):
        clean_tail(f)
    base = prior(sid, seal)
    existing = list(load(path, seal))
    base.extend(z[4] for z in existing)
    # Regenerate original roots, then replay every durable binary split.
    tree = {}
    extra = []
    with journal.open() as f:
        for line in f:
            kind, b, depth, seed, *_ = json.loads(line)
            if kind == "split":
                tree[tuple(b)] = seed
            if kind == "extra":
                extra.append(Job(tuple(b), depth, seed))
    q = deque()

    def descend(job: Job) -> None:
        if job.box in tree:
            for c in split(job.box):
                descend(Job(c, job.depth + 1, tree[job.box]))
            return
        cand = eligible(job, base, True)
        if cand is None:
            return
        if cand.box in tree:
            for c in split(cand.box):
                descend(Job(c, cand.depth + 1, tree[cand.box]))
            return
        q.append(cand)

    for root in first(sid, prior(sid, seal)) + extra:
        if root.box in tree:
            descend(root)
        elif not any(contains(v, root.box) for v in base):
            # Root boxes were already trimmed once.
            q.append(root)
    return base, deque(dict.fromkeys(q))


def sample_verify(seal: str) -> None:
    assert SAMPLE.is_file()
    sha = digest(SAMPLE)
    assert any(v[5] == sha for p in sorted(RECORDS.glob("*.jsonl")) for v in load(p, seal))


def finish_slice(sid: int) -> tuple[str, Box | None]:
    captured = io.StringIO()
    try:
        with contextlib.redirect_stdout(captured):
            text = region.check(sid)
    except AssertionError:
        line = captured.getvalue().strip()
        if not line.startswith("UNCOVERED "):
            raise
        vals = ast.literal_eval(line.split(" ", 1)[1])
        name, k, a, b = SLICES[sid]
        ends = (a, b, 0, 24094900000 if k == 5 else 19471300000, 120 * U, 180 * U, 240 * U, 360 * U)
        pad = (50000, 50000000, 50000000, 50000000)
        ext = []
        for j in range(4):
            w = pad[j]
            lo = max(ends[2 * j], round(vals[2 * j] * U) - w)
            hi = min(ends[2 * j + 1], round(vals[2 * j + 1] * U) + w)
            if hi <= lo:
                raise Stop(f"{name} uncovered outside allowed domain {line}")
            ext.extend([lo, hi])
        return "", tuple(ext)
    return text, None


def solve(sid: int, seal: str, pool: ThreadPoolExecutor) -> str:
    name, _k, _lo, _hi = SLICES[sid]
    path, journal = paths(sid)
    base, q = recover(sid, seal)
    prev = chain(path)
    running: dict[Future[Result], Job] = {}
    done = 0
    additions = 0
    requests = set()
    update("WORKING LOCAL", f"{name} started: {len(q)} open boxes.")
    with path.open("a") as successes, journal.open("a") as events:
        while True:
            guard()
            if time.monotonic() - LAST > 1200:
                update(
                    "WORKING LOCAL", f"{name}: new {done}, queue {len(q)}, running {len(running)}."
                )
            while q and len(running) < SLOTS:
                job = q.popleft()
                if any(contains(v, job.box) for v in base):
                    continue
                if job in running.values():
                    continue
                future = pool.submit(work, job, seal, not SAMPLE.exists())
                running[future] = job
            if not running:
                if q:
                    continue
                note, hole = finish_slice(sid)
                if hole is None:
                    return note
                if hole in requests or additions >= 300:
                    raise Stop(f"{name}: persistent uncovered cell {show(hole)}")
                requests.add(hole)
                additions += 1
                append(events, ["extra", hole, 4, -1])
                q.append(Job(hole, 4, -1))
                continue
            completed, _ = wait(running, timeout=10, return_when=FIRST_COMPLETED)
            for future in completed:
                job = running.pop(future)
                result = future.result()
                assert result.job == job
                b = job.box
                if result.log is not None:
                    prev = append(successes, [b, *result.pick, result.log, prev])
                    base.append(region.lift(b, result.log[6], result.log[8]))
                    if result.sample:
                        if not SAMPLE.exists():
                            result.sample.replace(SAMPLE)
                            assert digest(SAMPLE) == result.log[3]
                        else:
                            result.sample.unlink(missing_ok=True)
                    done += 1
                    append(events, ["pass", b, job.depth, result.pick.seed, prev, result.tried])
                    continue
                # A failure is not an exclusion. Never drop a failed box unless already covered.
                if job.depth >= LIMIT:
                    append(events, ["stalled", b, job.depth, result.pick.seed, result.tried])
                    if eligible(job, base, True) is None:
                        continue
                    raise Stop(f"{name} depth {LIMIT}, no verified seed for {show(b)}")
                append(events, ["split", b, job.depth, result.pick.seed, result.tried])
                for child in split(b):
                    task = eligible(Job(child, job.depth + 1, result.pick.seed), base, True)
                    if task:
                        q.append(task)


def documents(lines: list[str], success: bool, note: str) -> None:
    result = (
        ("PASS" if success else "INCOMPLETE")
        + " T=0.9998\n"
        + "\n".join(lines)
        + "\n"
        + note
        + "\n"
    )
    proof = (
        (ROOT / "METHOD.md").read_text()
        + "\n## Verified slices\n\n"
        + "".join("- " + s + "\n" for s in lines)
    )
    if not lines:
        proof += "No production slice verified.\n"
    write(ROOT / "PROOF.md", proof)
    review = (
        "# Review request: added low-radius slices\n\n"
        "Review only the intervals explicitly marked PASS below. Check scaling of the contact lens, rounded distance bounds, both checker patches, the hash chains and full rational coverage. Rebuild sample before review. No dimension settlement claimed.\n\n"
        + proof
        + "\n\n"
        + (ROOT / "radial/PROOF.md").read_text()
    )
    write(ROOT / "REVIEW_REQUEST.md", review)
    write(FINAL, result)
    files = [
        *ROOT.glob("*.py"),
        *ROOT.glob("*.md"),
        *ROOT.glob("*.sh"),
        *ROOT.glob("*.sha256"),
        *ROOT.glob("radial/*"),
        *RECORDS.glob("*.jsonl"),
        FINAL,
    ]
    if SAMPLE.exists():
        write(WORK / "sample.sha256", f"{digest(SAMPLE)}  sample.bin\n")
    files.extend(ROOT.glob("pilots/*.json"))
    files.extend(ROOT.glob("screen/*.json"))
    write(ROOT / "SHA256SUMS", manifest([p for p in files if p.is_file() and p != STATUS], ROOT))


def main() -> None:
    with start_lock():
        if FINAL.exists() and FINAL.read_text().startswith("PASS "):
            raise SystemExit("already complete")
        seal = prepare()
        radial.check()
        RECORDS.mkdir(exist_ok=True)
        finished = []
        try:
            update("WORKING LOCAL", "Checking completed receipts and resuming.")
            if len(sys.argv) > 1:
                writer = int(sys.argv[1])
                os.write(writer, b"ready")
                os.close(writer)
            if PROGRESS.exists():
                for j, line in enumerate(PROGRESS.read_text().splitlines()):
                    assert line == region.check(j)
                    finished.append(line)
            with ThreadPoolExecutor(max_workers=SLOTS) as pool:
                try:
                    for j in range(len(finished), len(SLICES)):
                        note = solve(j, seal, pool)
                        assert (
                            region.inputs() == UPSTREAM.read_text()
                            and region.binaries() == MANIFEST.read_text()
                        )
                        finished.append(note)
                        write(PROGRESS, "\n".join(finished) + "\n")
                        print(utc(), note, flush=True)
                        update(
                            "WORKING LOCAL",
                            f"{SLICES[j][0]} verified. {len(finished)}/{len(SLICES)} complete.",
                        )
                        account(0)
                finally:
                    HALT.set()
            assert region.full() == "\n".join(finished) + "\n"
            sample_verify(seal)
            documents(finished, True, "A through .317; B through .319. Independent review pending.")
            update(
                "DONE",
                "VERDICT complete. REQUEST: fresh independent reviewer; see REVIEW_REQUEST.md.",
            )
        except BaseException as exc:
            HALT.set()
            note = f"{type(exc).__name__}: {exc}"
            print(utc(), note, flush=True)
            update("BLOCKED", note)
            documents(finished, False, note)
            raise
        finally:
            account(0)


if __name__ == "__main__":
    main()
