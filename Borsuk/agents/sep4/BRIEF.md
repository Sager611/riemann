# Brief sep4 — n = 4, Open4: the separator + boundary-list extension rule for four contacts

## Context
Read Borsuk/agents/t4dep/STATUS.md and o5/SEP.md (rule SEP-1c for five contacts); Borsuk/agents/open3b/PLE.md (patch list extension for three contacts); Borsuk/agents/crux3/STATUS.md, ROUTE.md and lemmas.md (Open4 barriers, exact adversaries in ub_exact/ and elsewhere); Borsuk/LEDGER.md.
- **Open4** (Lean): four contacts, no 3-contact representation, 3/10 ≤ r < 0.365.
  - Proved below 0.302 (M1).
  - Fixed rules fail at the regular configuration: margin < 5.001 % (B95), < 3.001 % (band 0.97); K6.
  - Contact-dependent power diagrams fail below ≈ 0.357 (t4dep, numerical).
  - PCF (set-dependent rotated fans) is open (crux3).
- **Rule SEP-1c for five contacts** (t4dep).
  - Separator = the contacts, clustered by proximity (contacts < 1/2 apart form one cluster). Each cluster gets one anchored colour; leftover colours are free.
  - Every other point x gets the list {free colours} ∪ {anchored colours of clusters with no contact at distance ≥ T from x}.
  - Extend by list-colouring G_T(K) − contacts.
  - Numerically it colours all 95 exact blockers and every subset of adversarial pools at T = 0.99. Its partial lemmas S0–S4 are proved.
- **open3b's PLE for three contacts:** a frozen exterior plus list extension of a patch; pieces certified; obstruction thresholds known.

## Goal
Transfer the separator + list-extension idea to Open4 and decide it.
1. **Define SEP4.** With 4 contacts and 5 colours, one colour is always free; anchor each contact cluster. Run admission tests on the exact Open4 adversaries:
   - crux3's certified sets (B95 1,200 points, K6, Θ6, Θ7, the crux4 band sets);
   - its ub_exact/ sets;
   - the NWC sets (agents/fanwit/).
2. **Pool CEGAR** (exists-forall over admissible subsets of pools) at T = 0.99, at the regular configuration and at general configurations across 0.302 < r < 0.365, including near-degenerate contacts.
3. **Proof target LEMMA SEP4** (uniform T < 1 on the row): prove structure lemmas as t4dep did (non-empty lists, independence of singleton-list points, K4-freeness bounds, minimal counterexample structure), and aim for a full proof or an exact admissible counterexample.

## Method
- Write a prediction and a measured stop trigger first. Name the decision each experiment changes; label what fails (rule, relaxation, candidate, family).
- Get fresh reviewer verdicts.
- AWS via Borsuk/.scratch/aws_run.sh (≤ 12 processes).
