# Replay

```sh
lake env lean -j 1 -DwarningAsError=true Borsuk/agents/borsukoverlap6/Overlap.lean
shasum -a 256 -c Borsuk/agents/borsukoverlap6/SHA256SUMS
```

[Lean stdout](REPLAY_LEAN.txt): exit 0; 17 axiom reports, only `propext`, `Classical.choice`, `Quot.sound` or none. No warnings, errors or `sorryAx`. Parent receipts are linked in [AUDIT.md](AUDIT.md).

Manual checks: the quarter offsets order the recyclers (+++, -++, --+, +-+); their matching endpoints share contact 1 and keep strictly positive score gaps at both strip endpoints. All unmatched distances are subunit. The triangle has three strict dedicated wins, hard axial scores and no pin premise. The noncontact double-cone control uses exact ties, not positive-width overlap. Both displayed point sets escape in other frames; these escapes do not claim a pass for all marks of a completion.

Lean checks scalar distances, gaps, endpoint/triangle sign clauses and the shared-gate logical implication. Support-net realization, soft-arc audit, tetrahedral coordinate reduction, set measure and compact transfer are paper arguments.
