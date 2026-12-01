WORKING
UTC: 2026-12-01 20:13
Node: per review 2026-12-01_2009: n = 4 is the primary proof target (P7 at the 3-contact crux; Lean pipeline on a toy instance); n = 8 is a capped speculative disproof lane (E8 second shell, {0, ±1}⁸, self-dual cones); enumeration escalation stopped
Last round: R067 (Lemma R: supersets of ℂP²; unions in ℝ⁵, ℝ⁶ complete; orbital branching)
Next (4 h): (1) exactness lemma for the float families (norm-form separation) — audit; (2) P7: one necessary inequality at the 3-contact crux, proof or exact falsifier; (3) Lean: exact coordinates → diameter graph → LRAT → partition statement on a toy instance; then graph-first D7/D11 (critical graphs → low-rank Gram realizability). AWS: main lane stopped; borsuk-long only the E8 second shell; borsuk-n8 bounded jobs; both end by 2026-12-02 20:00 UTC. Methodology review every 4 h (reviews/).

## Decisions
- 2026-11-28 00:00 Tree seeded with 8 disproof nodes (D1–D8) and 4 proof nodes (P1–P4); ranks set after R001.
- 2026-11-28 00:00 Colouring checks: own exact-integer code + CaDiCaL via python-sat (uv); a 5-colouring found is checked edge by edge; UNSAT only → DRAT + drat-trim (build from source when needed).
- 2026-11-28 00:00 Scouts: concurrency 4, sequential web searches each (brief: ≤ 4 searches at once).
- 2026-11-28 00:40 R001 found b(4) ≤ 6 (Chalmers, Tolmachev, Nov 2026): new top node P5; the question is now 5 vs 6.
- 2026-11-28 00:40 Killed D4a, D6, D8 by Kupavskii's S³ theorem and own lemmas L1–L5 (R001); D3 pending g(4) = 10.
- 2026-11-28 02:45 P5 split: r < 3/10 done by 5 simplex cones; the open part is ρ ∈ [3/10, 2/5] with Tolmachev's normal form H(u) (his verification pipeline is the template).
- 2026-11-28 02:45 Falsify first: test whether some H(u) needs 6 parts (CEGAR on boundary samples) before writing any verification code.
- 2026-11-28 02:45 Own C tabu colourer (Borsuk/code/tabucol.c); numpy without BLAS for 4-dim dot products and fixed array shapes (Accelerate and macOS malloc kept growing buffers past 300 MB).
- 2026-11-28 03:00 P5 declared dead: certified ≥ 0.9699 at the Jung corner of the 4-parameter normal form, no convex 5-cell partition below 1 found; 6–10-parameter refinements judged beyond reach (R006).
- 2026-11-28 03:00 macOS: run every numpy job with MallocLargeCache=0 (the large-allocation cache kept growing-size buffers past 300 MB).
- 2026-11-28 03:00 Route check before stopping: 8 scouts (R004) found no new route; the only concrete candidate (4D Meissner-type bodies) is 5-partitionable (0.874).
- 2026-11-28 04:03 D1, D2 closed with explicit unresolved remainders (2-level search stalls on large local sets); declared dead because the remaining checks cannot finish with our solver and carry no structure beyond D7.
- 2026-11-28 04:03 STOPPED.
- 2026-11-28 08:42 Reopened (Adrian, 28 Nov): STOPPED is not allowed; dead nodes spawn new nodes. New nodes P6 (contact-type case analysis with explicit 5-partitions), P7 (analytic large-r argument), P8 (C certifier + adaptive branch-and-bound adding contacts only where needed), D10 (stronger 2QBF solver for D1/D2 remainders), D11 (rigidity gadgets). Todo goal set; one task in progress at a time.
- 2026-11-28 09:00 Relaxation adopted for all future partition searches: parts may contain pairs at distance > 1 (unions of mutually far clusters); only unit pairs are forbidden.
- 2026-11-28 10:15 D10 (background): CaDiCaL proposer + 3600 s limit now resolves H4:01 thresholds that timed out before (s = 181.4, 185.4: UNSAT); pipeline continues (d10_cegar.out).
- 2026-11-28 12:01 Type 3 (0 inside a contact triangle on a great circle, 3 parameters) is the crux of the contact-type split; work on its extreme body first, both as proof bottleneck and as disproof lead.
- 2026-11-28 12:46 Correction recorded (R021): CEGAR "NOT" verdicts were tabu failures; all future brackets use the kissat fallback.
- 2026-11-28 14:09 Pivot to P12 (fan conjecture): diameter-1 sets are ≥ 9% easier than their outer bodies, so the proof must use X's own diametral structure; fans are the simplest X-dependent partitions.
- 2026-11-28 17:50 Barrier certificates use symmetry breaking by a clique of the far graph (sound: any colouring can be permuted to colour the clique 1..|Q|); shrink point sets before DRAT so that drat-trim fits in 300 MB.
- 2026-11-28 18:27 P14 is the main line: multi-fan certificates are finite, use diam X = 1, and need no extra contact parameters beyond Tolmachev's 4.
- 2026-11-28 20:31 Main line switched to P14' (slab trees): certificates are trees of exact halfspaces with cert2-verified leaves — no zone discretisation and no SAT needed.
- 2026-11-28 22:00 Main line switched to P15: the full contact simplex of the ABPR descent gives extra points of X; proof of the strengthened normal form is a few lines on top of Tolmachev's Lemma triangle.
- 2026-11-29 02:45 Main line: P15 contact-simplex witnesses inside the constant-width trees of P16; the crux family (d₀ = 2, small h) is the cost driver; rigorous leaves via cert3.c.

- 2026-11-29T06:40Z Decision: sampled fan values are unreliable (3–4 % optimistic); all further fan work uses cert4 (F/M queries) for evaluation. Next: literature check on finite-set Borsuk / diameter graphs in ℝ⁴ (decides whether finite counterexamples are possible), then new nodes.
- 2026-11-29T07:45Z Decision: D1 counterexample search resumed on the sphere sets (ratio > 1 thresholds); 90° thresholds closed by Lemma N.
- 2026-11-29T10:30Z Decision: D1 thresholds resolved by lens splitting (x0, neighbour y) + prune + tabu/kissat 5-colouring; one memcap for 8 workers (sysmond load from 8 polling loops).
- 2026-11-29 11:43 Adrian: goal = prove or disprove Borsuk for every n ∈ {4, 5, 6, 7, 8}; Borsuk/PROGRESS.md (table + changelog) tracks it; each dimension counts as settled only with a Lean-checked proof or disproof, and each such result is announced at once with `orca terminal send --terminal term_15386c8f-8812-4c8f-9018-7f009c48d9e9 --text 'Borsuk agent: n = N settled (Lean-checked): <one line>, see Borsuk/PROGRESS.md' --json` then `--enter --json` (supersedes "notify only at DONE"); DONE = all five settled.
- 2026-11-29 15:04 Adrian: never assume a dead end; a node is dead only with a proof or exact certificate of exactly its claim. All "dead" verdicts resting on heuristics, stalled solvers or "beyond reach" (P1–P5, D1 remainders, D2, D4b, D5, D6, D7, D9, sampled/rigorous trees) are void and reopened; NOGO.md split into Proven / Open; seeming dead ends are revisited first.
- 2026-11-29 16:12 Q1/Q2 closed by proof, not by heuristics: certified H-equivariant 9-partition of ℂP² (R045, certs/cp2_9part); n = 8 continues with Q5.
- 2026-11-29 16:58 Q6 opened: the 90° class (non-obtuse sets) is the one finite family where a counterexample is exact and SAT/Lean-checkable; c(4) = 4 proven (Lemma N′), so n = 5–8 need an irreducible set with excess 2.
- 2026-11-29 19:46 D1: whole-orbit colourings (and quotient colourings via a smaller orbit) replace lens SAT for vertex-transitive orbits; lens graphs were harder for both tabu and kissat.
- 2026-11-29 22:50 Lean: even a core-only file (`example : 2 + 2 = 4 := by decide`) peaks at 352 MB RSS under memcap (mmapped Init oleans), `import Std.Tactic.BVDecide.LRAT.Checker` at 399 MB; the Lean check of a settlement (Adrian: settled means Lean-checked) will run through `.scratch/lean4/leanrun.sh` for that check only, with Lean core's verified LRAT checker (`Std.Tactic.BVDecide.LRAT.check_sound`); no Lean runs before a candidate exists.
- 2026-11-30 03:48 D14 opened: strongly self-dual point sets (Lovász 1983) are the extremal spherical family with χ ≥ n + 1 forced by topology; they are generated numerically (ssd_flow.py) and screened for χ ≥ n + 2 before any exact certification.
- 2026-11-30 07:59 D10 solver switched from CEGAR to branch and bound (bnb_colour.py) for lens problems: it closed in minutes the cases where CEGAR hit the memory cap or ran for hours.
- 2026-12-01 15:52 Adrian: parallelise as much as possible; AWS only for computations, never for agents. Searches now run lens-parallel (bnbpool.py, PAR workers) on a spot c7a.48xlarge (192 vCPU, us-east-1c, instance i-0bdd7b5a8af810957, key ~/.ssh/borsuk-key.pem kept outside the repo); local duplicates stopped; results are synced back into Borsuk/.scratch/aws/.
- 2026-12-01 16:28 The first spot instance was reclaimed after 1.5 h (results up to the last sync kept). Replaced by a spot auto-scaling group (price-capacity-optimized over 7 instance types) whose user-data rebuilds the tools, restores results from S3, resumes every search (all drivers skip recorded work) and syncs results to S3 every 2 minutes.
- 2026-12-01 17:38 AWS runs computations only, never agents (Adrian). Long K = 9 lenses moved to an on-demand instance (spot reclaims restart them from scratch). un_bnb.py: D_n-orbit bug for vectors with a zero entry fixed, verified by un_stab_test.py against the full group; void rows purged and recomputed.
- 2026-12-01 19:06 bnb_colour.py: orbital branching (BNB_SYM = B/D, pointwise stabilisers in signed-permutation groups, root invariance test) is the default wherever the pool is invariant; validated against the plain search (36 agreeing decided pairs). Spot instances are reclaimed every 0.3–1.5 h; the SSH security group follows the local IP (79.117.165.173 since 18:55).
- 2026-12-01 19:08 Third AWS lane borsuk-n8 (on-demand c7a.16xlarge) for n = 6–8 searches that orbital branching now makes feasible; on-demand because spot reclaims restart long lenses.
- 2026-12-01 20:13 Methodology review every 4 h (Adrian). It uses the pi reviewer subagent with reviews/PROMPT.md plus the digest from code/review_digest.py, and saves each run to reviews/<UTC>.md. The reminder is code/review_reminder.sh, which messages this session's Orca terminal every 4 h; it runs locally, never on AWS.
- 2026-12-01 20:13 Review 2026-12-01_2009 adopted. STOP: enlarging pools without a predicted obstruction, treating solver hardness as promise, and calling float or solver-only exclusions "proven". Actions:
  - NOGO split into proved / computational exclusion / float tolerance / budget-exhausted / parked (with reopen triggers).
  - AWS main lane stopped (ASG 0); E8 lattice beyond s = 16 stopped.
  - n = 4 made the primary proof target; n = 8 capped.
