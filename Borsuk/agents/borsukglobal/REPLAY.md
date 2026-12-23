# Replay

From repo root; set LEAN_RUNNER to the approved runner.

```sh
bash Borsuk/agents/borsukglobal/replay.sh
bash "$LEAN_RUNNER" -- lake env lean -j 1 -DwarningAsError=true Borsuk/agents/borsukglobal/Bridge.lean
```

- Exact replay: hashes, strict type check, lint and rational controls passed. Five intentional mutations rejected at first named assertions.
- First control: squared cap tie 529/625 on both signs; opposite sign 96/625. Both unit pairs have endpoints strictly inside the radius sphere. Rainbow example: low squared distance 1813/1875 to all eight outer witnesses; actual unit distance to another source; free reassignment works on the same finite input. Wider-height example: all three forbidden pairs are realized in one admissible instance.
- Lean scope: Zorn completion and true unit activation; open menus and exact compact attachment, necessity, compact/common margin and offset bound; row-3 quantitative near-neighbour cap; radial diameter pullback. Passed with warnings as errors; all nine declarations report only propext, Classical.choice, Quot.sound.
- Paper only: exact radial formula and profile parametrization, preservation of the admissible row and compact chart atlas, arbitrary transfer constants including the row-4 example. No Lean statement claims the high selector, a Borsuk dimension, or a counterexample to the full cap.
