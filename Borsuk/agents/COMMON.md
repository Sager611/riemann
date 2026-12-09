# Borsuk Orca agents: common rules (orchestrator, 1 Dec 2026; revised 9 Dec 2026)

You are an Orca agent (pi, openai/gpt-6.2-sol, thinking max) working in /Users/adriansager/playground/riemann. It is a public GitHub repo, so never write secrets, keys or IP addresses.

All workers: Sol/max, no provider fallback. No nested dispatch (no subagent/scout/reviewer calls, no other model calls); the orchestrator meters spend and runs reviews. Keep derivations in files.
**Cost.** Every turn is billed. Think, then run small exact checks; don't re-read large files, don't print big outputs (cap tool output at ~60 lines), keep chat short and derivations in files.

**Goal.** For each n ∈ {4, 5, 6, 7, 8}, prove or disprove Borsuk's conjecture in ℝⁿ: every bounded set of positive diameter splits into n + 1 parts of smaller diameter. A dimension counts as settled only when Lean-checked.
- All five dimensions are the objective, and DONE needs all of them.
- n = 5–8 are not hedges. Work on them with the same standard as n = 4, and transfer tools across dimensions whenever they apply.

**Read first:**
- Borsuk/BRIEF.md
- Borsuk/TREE.md (approach tree and round index)
- Borsuk/NOGO.md (barriers, with status classes)
- the top of Borsuk/STATUS.md
- Borsuk/LEDGER.md (your dimension's section) and Borsuk/dims/n<N>.md
- the methodology review reviews/2026-12-01_2009.md (lesson: discriminating mathematics over enumeration)
- your own BRIEF.md

## How to work
- **Scope.** Work on one tree node (your BRIEF). Stay on it until you have a theorem, an exact barrier or a clean negative.
- **Falsify first.** Look for the smallest case where the key lemma fails before you improve anything.
- **Labels.** Every claim carries one: proved (proof or exact certificate), certified (exact or interval computation with a reproducible script) or numerical. Never call numerical evidence a proof.
- **Uniform margins** (review 2026-12-02_1218). A rule counts only with a margin proved on its full parameter space, including contact degenerations (weights → 0, contacts merging) and interval endpoints. Certifying isolated configurations is not progress on a row unless it decides a threshold stated in advance.
- **Records.** Improve lower bounds (such as T*) only when they can cross a decision threshold named in advance.
- **Scope words.** numerical = heuristic success or failure; certified = exact for one finite set or box; proved = universal theorem. "Dead" only within the exact proved scope; otherwise "parked" with a reopen trigger. Parking needs no proof: stop funding a family without one, and reopen it only on a named new mechanism or witness (review 2026-12-04_1212).
- **Time estimates** (Adrian, 2 Dec 2026). Agents overestimate durations by about 100×. Never stop, defer or shrink work because of an estimated duration; run a short pilot and measure. Stop triggers count only on measured time or measured counts.
- **Decision per experiment** (review 2026-12-02_2013). Before running anything, write which decision its result changes. "Not proved dead" means open, not funded.
- **Compact bridge.** Every result proved only for finite sets must state its bridge to bounded/compact sets (uniform margin, or crux's Theorems SR/FS: agents/crux/SR_note.md, FS_note.md) as an explicit open or closed obligation.
- **Compute expansions.** Before any expansion (bigger pool, more boxes, longer run), write a falsifiable prediction and a stopping trigger in STATUS.md. Report certified gap reduction and reusable lemmas, not CPU-hours.
- **Evidence.** Sampled colourings, failed partition rules and smaller abstract cores are not settlement evidence (review 2026-12-04_1212).
- **Files over context.** Put long derivations into files in your directory.

## Rules
- **Where to write.** Only in Borsuk/agents/<name>/ (code, notes, results). Never edit TREE.md, NOGO.md, STATUS.md, PROGRESS.md, rounds/, dims/, notes/ or README.md: the orchestrator integrates your results. Never commit or push; the orchestrator commits.
- **File sizes.** DRAT/CNF/LRAT, .npy/.npz and Lean build outputs are gitignored (Borsuk/agents/.gitignore). Keep committed files under 5 MB; regenerate big proofs with a script.
- **Your STATUS.md** (Borsuk/agents/<name>/STATUS.md):
  - First line exactly one of WORKING, DONE, BLOCKED.
  - Then: UTC time (from `date -u`); current claim; best results with their status; files; next step.
  - Update it at every milestone, at least every hour.
  - For a question only Adrian can answer, write a line `QUESTION FOR ADRIAN: ...`.
- **Local processes.** Each stays under 300 MB, runs single-threaded and has a time limit:
  - `bash .scratch/memcap.sh 290 LIMIT_S cmd...` (repo-root .scratch);
  - env `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MallocLargeCache=0 UV_OFFLINE=1`;
  - at most 1 local job at a time per agent (~15 agents share 10 cores); LIMIT_S ≤ 1800 unless STATUS states a prediction and decision for a longer run (≤ 14400).
- **No AWS** (off). A computation beyond that: write `COMPUTE REQUEST:` (exact command, prediction, decision it changes) in STATUS and continue with mathematics.
- **Disk.** ~13 GB free for everyone: keep your directory < 300 MB; delete big intermediates (CNF/DRAT after checking).
- **Proved.** A claim is proved only after a fresh reviewer verdict: put the exact statement and full proof in `REVIEW_REQUEST.md` and say so in STATUS; the orchestrator runs the reviewer and saves the verdict in your `review/`.
- **Python:** only `uv run --no-project --with numpy [--with scipy] [--with python-sat] python script.py`. Use script files: no `python -c` with newlines, no heredocs containing '\n'.
- **Shell:** `rg`, never grep. macOS has no `timeout`; use memcap's limit.
- **Lean:**
  - Write .lean files via python or bash, never with the write/edit tools.
  - Compile with `bash .scratch/lean4/leanrun.sh -- lake env lean FILE` from the repo root (8 GB cap).
  - Never run `lake build`, `lake update` or `lake clean`; never touch .lake.
  - Settlement pipeline: Borsuk/code/lean_cert.py (see rounds/R069.md).
- **Do not read** ~/.pi/agent/daydreaming: a hook rolls back an active run's logs.
- **Scouts/reviews:** request from orchestrator (STATUS line `REQUEST: ...`); never spawn a child. Never contact anyone.

## Tools in Borsuk/code
- bnb_colour.py: branch-and-bound K-colourability of compatible subsets, with orbital branching (BNB_SYM).
- p7_adv.py: adversarial test of contact cells.
- cert4.c: rigorous diameter and width bounds for ball/halfspace bodies. Build with `clang -O2 -o Borsuk/.scratch/cert4 Borsuk/code/cert4.c -lm`; the queries are documented in its header.
- lean_cert.py, gf_realize.py, sdc_gen.py, un_bnb.py, c5_bnb.py, p5_cert.py, rlib.py.
- kissat and drat-trim in Borsuk/.scratch/tools/.

## Done
Write DONE (or BLOCKED) as the first line of your STATUS.md, with a summary: claims with status, files, and suggested TREE/NOGO lines. Then report to the orchestrator with exactly one Orca `worker_done` (command in your Orca preamble; body ≤ 10 lines: claim, files, open, requests) and end your turn. Blocked on the orchestrator mid-task: Orca `ask` or `escalation`, not just a STATUS line. Never end a turn without reporting.
