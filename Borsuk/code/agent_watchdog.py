#!/usr/bin/env python3
"""Watchdog for the Borsuk Orca agents (orchestrator, 1 Dec 2026; adapted from .scratch/lean4/watchdog.py).

Every 5 min: writes Borsuk/.scratch/AGENTS_WATCH.md (state per agent) and logs events to
Borsuk/.scratch/agent_watchdog.log; nudges agents idle >= 10 min whose STATUS.md is not DONE
(at most every 30 min); relaunches a dead pi with its own session; flags auth errors.
At DEADLINE - 30 min sends a wrap-up message; exits when every STATUS.md says DONE or at DEADLINE. Stop: kill $(cat Borsuk/.scratch/agent_watchdog.pid)
"""
import datetime
import json
import os
import re
import subprocess
import time

ROOT = "/Users/adriansager/playground/riemann"
L = ROOT + "/Borsuk/.scratch"
DEADLINE = datetime.datetime(2026, 12, 9, 10, 0, tzinfo=datetime.timezone.utc)
SESS = "/Users/adriansager/.pi/agent/sessions/--Users-adriansager-playground-riemann--/"
PI = ("cd /Users/adriansager/playground/riemann && OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 "
      "MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 NUMEXPR_NUM_THREADS=1 taskpolicy -b nice -n 19 "
      "pi --provider openai --model gpt-6.2-sol --thinking max --session ")
NUDGE = ("continue (orchestrator watchdog): resume your Borsuk node from your STATUS.md and BRIEF.md, follow "
         "Borsuk/agents/COMMON.md, write long derivations to files, update STATUS.md. If you are done, make sure "
         "the first line of your STATUS.md is DONE with the summary.")
NUDGE_BLOCKED = ("orchestrator watchdog: your STATUS.md says BLOCKED. Change route if any route remains (falsify, "
                 "smaller sub-claim, other method); if only Adrian can decide, write the exact question under a line "
                 "'QUESTION FOR ADRIAN:' in STATUS.md and stop.")
WRAP = ("orchestrator: the agent window ends in 30 min (2026-12-09 10:00 UTC). Wrap up: finish the current "
        "step, write all results to files, and set the first line of STATUS.md to DONE with the final summary.")
INTERVAL = 300
AUTH = re.compile(r"invalid_grant|OAuth refresh failed|Refresh token expired")


def run(args, timeout=60):
    try:
        return subprocess.run(args, capture_output=True, text=True, timeout=timeout).stdout
    except Exception as e:  # noqa: BLE001
        return "ERR " + str(e)


def now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")


def log(msg):
    with open(L + "/agent_watchdog.log", "a") as f:
        f.write(now() + " " + msg + "\n")


def screen(handle):
    out = run(["orca", "terminal", "read", "--terminal", handle, "--screen", "--json"])
    try:
        t = json.loads(out)["result"]["terminal"]
        return [x for x in t.get("tail", []) if x.strip()]
    except Exception:  # noqa: BLE001
        return []


def pi_alive(shell_pid):
    rows = [r.split(None, 2) for r in run(["ps", "-Ao", "pid=,ppid=,command="]).splitlines() if r.strip()]
    kids = {}
    for r in rows:
        if len(r) == 3:
            kids.setdefault(r[1], []).append((r[0], r[2]))
    stack = [str(shell_pid)]
    while stack:
        p = stack.pop()
        for c, cmd in kids.get(p, []):
            if cmd.strip().split(" ")[0].endswith("pi"):
                return True
            stack.append(c)
    return False


def pi_alive_screen(lines):
    """pi is alive if its status bar is on screen; dead if the screen ends at a shell prompt."""
    tail = lines[-16:]
    if any(("think:" in x) or ("Opus" in x) or ("Working" in x) for x in tail):
        return True
    last = tail[-1].strip() if tail else ""
    return not (last.startswith("➜") or last.endswith("$") or last.endswith("%"))


def status_line(d):
    try:
        with open(ROOT + "/" + d + "/STATUS.md") as f:
            return f.readline().strip() or "EMPTY"
    except OSError:
        return "NO-STATUS"


def send(handle, text):
    run(["orca", "terminal", "send", "--terminal", handle, "--text", text, "--json"])
    time.sleep(1)
    run(["orca", "terminal", "send", "--terminal", handle, "--enter", "--json"])


def working(lines):
    return any("Working" in x for x in lines[-14:])


def last_commit(d):
    return run(["git", "-C", ROOT, "log", "-1", "--format=%cr %h", "--", d]).strip() or "none"


def main():
    with open(L + "/agent_watchdog.pid", "w") as f:
        f.write(str(os.getpid()))
    agents = json.load(open(L + "/agents.json"))
    st = {t: {"idle": 0, "nudges": 0, "last": 0.0, "relaunch": 0, "bnudge": 0, "status": "", "flags": ""}
          for t in agents}
    log("watchdog started")
    wrapped = False
    while True:
        if not os.path.exists(os.path.expanduser('~/Library/Application Support/orca/orca-runtime.json')):
            log('Orca runtime missing (GUI quit); relaunching with open -g -a Orca')
            subprocess.run(['open', '-g', '-a', 'Orca'])
            time.sleep(30)
        tnow = datetime.datetime.now(datetime.timezone.utc)
        if tnow >= DEADLINE:
            log("deadline reached; watchdog exits")
            return
        if not wrapped and tnow >= DEADLINE - datetime.timedelta(minutes=30):
            wrapped = True
            for t, a in agents.items():
                if not status_line(a["dir"]).startswith("DONE"):
                    send(a["handle"], WRAP)
            log("wrap-up sent")
        rows = []
        for t, a in agents.items():
            s = st[t]
            line = status_line(a["dir"])
            if line != s["status"]:
                log(t + " status: " + line)
                s["status"] = line
            flags = []
            if line.startswith("DONE"):
                rows.append((t, line, "-", "-", s))
                continue
            lines = screen(a["handle"])
            text = "\n".join(lines)
            alive = pi_alive_screen(lines)
            if AUTH.search(text):
                flags.append("AUTH-EXPIRED")
            m = re.search(r"Elapsed (\d+)h", text)
            if m:
                flags.append("LONG-TOOL " + m.group(1) + "h")
            if not alive:
                if s["relaunch"] < 5:
                    s["relaunch"] += 1
                    log(t + " pi not running: relaunch " + str(s["relaunch"]))
                    run(["orca", "terminal", "send", "--terminal", a["handle"], "--text",
                         PI + "'" + SESS + a["session"] + "'", "--enter", "--json"])
                    time.sleep(40)
                    send(a["handle"], NUDGE)
                else:
                    flags.append("NEEDS-ORCH dead")
                wk = "dead"
            elif working(lines):
                s["idle"] = 0
                wk = "working"
            else:
                s["idle"] += 1
                wk = "idle x" + str(s["idle"])
                due = s["idle"] >= 2 and time.time() - s["last"] >= 1800 and "AUTH-EXPIRED" not in flags
                if due and line.startswith("BLOCKED"):
                    if s["bnudge"] < 1:
                        s["bnudge"] += 1
                        s["last"] = time.time()
                        send(a["handle"], NUDGE_BLOCKED)
                        log(t + " blocked nudge")
                    else:
                        flags.append("NEEDS-ORCH blocked")
                elif due:
                    if s["nudges"] < 24:
                        s["nudges"] += 1
                        s["last"] = time.time()
                        send(a["handle"], NUDGE)
                        log(t + " nudge " + str(s["nudges"]))
                        time.sleep(25)
                        if not working(screen(a["handle"])):
                            run(["orca", "terminal", "send", "--terminal", a["handle"], "--enter", "--json"])
                    else:
                        flags.append("NEEDS-ORCH idle")
            s["flags"] = ", ".join(flags)
            rows.append((t, line, "alive" if alive else "DEAD", wk, s))
        with open(L + "/AGENTS_WATCH.md", "w") as f:
            f.write("# Borsuk agents, " + now() + "\n\n| agent | STATUS.md | pi | state | nudges | relaunches | last commit | flags |\n|---|---|---|---|---|---|---|---|\n")
            for t, line, al, wk, s in rows:
                f.write("| " + " | ".join([t, line[:60], al, wk, str(s["nudges"]), str(s["relaunch"]),
                                         last_commit(agents[t]["dir"]), s["flags"]]) + " |\n")
        if all(r[1].startswith("DONE") for r in rows):
            log("all DONE; watchdog exits")
            return
        time.sleep(INTERVAL)


if __name__ == "__main__":
    raise SystemExit("Watchdog disabled: automatic nudges and relaunches have no account-wide spend gate.")
