# Replay

```sh
lake env lean -j 1 -DwarningAsError=true Borsuk/agents/borsukadaptive6/AdaptiveRoll.lean
```

Exit 0. [Lean output](REPLAY_LEAN.txt) lists all 15 `#print axioms` reports: no `sorryAx`; only standard axioms or none. The axis geometry, compact transfer, analytic walls and Fubini conclusion are paper arguments, not Lean declarations.

Manual boundary check: in the frame \(n=e_3,\ m=(1,1,1)/\sqrt3\), roll displacement at either endpoint is \(2\sqrt{2/3}\sin(1/200)\). Adding worst shortest-rotation displacement \(1/10000\) still leaves strict clearance at score \(13/40\), even at \(\rho=2^{-52}\). A low-product link at both axial equalities is omitted only if the **entire** cap satisfies the soft bounds. A threshold crossing within the cap puts it back into the envelope. Same-cone comparisons remain closed. For the triangle control, the retained opposite-sign chain \(D,C,D\) violates the original third dedicated clause, so it only passes after precisely that deletion.
