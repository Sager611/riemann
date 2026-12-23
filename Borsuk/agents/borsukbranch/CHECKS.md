# Checks

- Strict Lean replay (union of the three import lists, then the unchanged bodies): exit 0, warnings treated as errors. Printed dependencies use only `propext`, `Classical.choice`, `Quot.sound`; no `sorryAx`. The branch extension is an explicit premise of the bridge, not a Lean theorem in this packet.
- Separate-source replay commands from the repository root:
  ```sh
  for f in Guarded Thickening Control; do
    lake env lean --threads=1 -DwarningAsError=true "Borsuk/agents/borsukbranch/$f.lean" || exit
  done
  shasum -a 256 -c Borsuk/agents/borsukbranch/SHA256SUMS
  ```
- Independent integer replay: all 55 unordered distinct pairs compatible; seven unit edges; all other squared distances ≤ 15/16; four branch centres, each with squared witness gap 1/8. Replacing the penultimate coordinate of contact 4 by one more integer unit breaks its contact-radius certificate.
- Manually checked the closed-arc diameter, offset-mask lower bound, $32/33$ whole-family repair and three-contact merging limit against the coordinates and the stated radial window. Independent review pending.
