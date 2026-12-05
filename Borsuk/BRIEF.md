# Brief: Borsuk's conjecture in ℝ⁴, ℝ⁵, ℝ⁶, ℝ⁷ and ℝ⁸

Agents (pi, openai/gpt-6.2-sol, thinking max; no fallback) in /Users/adriansager/playground/riemann (PUBLIC GitHub repo: no secrets).
- Adrian ordered the task on 27 Nov 2026 and extended it to n = 4–8 on 29 Nov. The "Goal: ended" line of AGENTS.md does not apply.
- Never ask questions or permission: decide, and record each decision in Borsuk/STATUS.md.

## Goal
For EACH n ∈ {4, 5, 6, 7, 8}, prove or disprove: every bounded X ⊂ ℝⁿ with diam X > 0 splits into n + 1 parts of diameter < diam X.
- **All five dimensions are the objective.** DONE needs all five settled.
- **No dimension is a hedge or an afterthought.** Each has its own LEDGER section, its own TREE nodes and live work at all times.
- **Allocation** follows each dimension's chance of settlement, but never drops to zero.
- **Only complete, checkable answers count.** Bounds, records, papers and DISCOVERIES entries do not.

## Settled (per dimension, Lean-checked)
- **Disproof:** an explicit finite X ⊂ ℝⁿ with exact coordinates whose diameter graph is not (n+1)-colourable. Exact distances plus DRAT checked by drat-trim (or an exhaustive certificate), and one script that reproduces every check.
- **Proof:** complete and rigorous, every computer step exact, reproducible.
- **When a dimension is settled:** its PROGRESS row links the proof or disproof, and the orchestrator notifies Adrian.

## Done (all five settled)
1. Write Borsuk/RESULT.md: per dimension, the statement, the proof or certificate, and how to check it.
2. Run one fresh reviewer on it.
3. Set STATUS line 1 to DONE, then commit and push.
4. Notify: `orca terminal send --terminal term_15386c8f-8812-4c8f-9018-7f009c48d9e9 --text 'Borsuk agent DONE: <one-line result>, see Borsuk/RESULT.md' --json`, then `--enter --json`.

No other stop: never STOPPED. A dead node opens new nodes.

## Known (verify before use)
- **Status:** true for n ≤ 3. False for n ≥ 64 (Jenrich–Brouwer 2014), and for n ≥ 9 by the unrefereed OpenAI #156 (ℝP³ ⊂ ℝ⁹). Open for 4 ≤ n ≤ 8. n + 1 ≤ b(n) ≤ Tolmachev's bounds (dims/nN.md).
- **Basic facts:** every set of diameter D lies in a body of constant width D. A finite X splits into k parts iff its diameter graph is k-colourable.
- **Proof machinery that transfers across n:**
  - Jung's bound (squared circumradius r ≤ n/(2(n+1)) at diameter 1) and the contact normal form (rows by contact number m, 2r ≤ 1 − 1/m);
  - central simplex cones at low radius, pushed further by the union bound (agents/ub, agents/chords4);
  - nearest-vertex and contact cells near Jung's radius (agents/simplex8: sets containing a unit regular n-simplex split for n ≤ 8);
  - the finite uniform-margin bridge (agents/crux3/lean/FiniteMargin.lean);
  - the Lean route by contact type (for n = 4: agents/lean6, lean7, t4dep).
- **Barriers that exclude whole disproof mechanisms for n ≤ 8:**
  - index, spectral and ϑ ceilings (Q7);
  - the equality-case route (Q7-E);
  - K_{n+1} gadgets (Theorem B);
  - Paley counting (Theorem Q);
  - Catlin blow-ups C_{2k+1}[K_m] (Theorem C; ℝ⁸ and ℝ^{2m}).

  See NOGO.md.

## Method
- **TREE.md:** proof and disproof nodes for every dimension. **LEDGER.md:** one section per dimension (proved results, open obligations, owners, trust levels).
- **Ranking:** rank work by the obligation it could remove.
- **One attack per dimension:** each dimension keeps a distinct attack of its own. Shared formalisation does not count as one (review 2026-12-04_1212).
- **Falsify first.** A dead node is one line in NOGO.md, with its status class.
- **Rounds:** Borsuk/rounds/R###.md, written only when an obligation, barrier or allocation changes.
- **Literature:** arXiv (web_search with approach "arxiv", ≤ 4 at once), Zenodo, openai/math, gxl-evidence-api. Never contact researchers.

## Rules
- **Where to write:** only under Borsuk/ (scratch: Borsuk/.scratch/, gitignored).
- **Committing:** the orchestrator commits with `bash Borsuk/.scratch/commit.sh '<msg>'`, which stages Borsuk and unstages files > 5 MB except .lean. Never `git add -A`, stash, pull, rebase or reset; never edit AGENTS.md, DISCOVERIES.md or other agents' files.
- **Processes:** every process < 300 MB, single-threaded, with a hard time limit: `bash .scratch/memcap.sh 300 <seconds> <cmd>`. Python via `uv run --no-project --with <pkg>`. Use `rg`, never grep. No Docker.
- **Agents:** only the orchestrator launches Orca agents. AWS runs computations only.
- **Borsuk/STATUS.md** stays current: first line WORKING or DONE; UTC time; nodes per dimension; last round; next step.
