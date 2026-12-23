# Replay

From repository root (Python ≥3.12):

```sh
D=Borsuk/agents/borsukdouble
(cd "$D" && shasum -a 256 -c SHA256SUMS)
python3 -B -O "$D/exterior.py"
python3 -B -O "$D/gap_control.py"
! python3 -B -O "$D/exterior.py" --mutate deep
! python3 -B -O "$D/gap_control.py" --mutate no-complement-witness
! python3 -B -O "$D/gap_control.py" --mutate orbit-offset
lake env lean -j 1 -DwarningAsError=true "$D/Wall.lean"
```

Wall: 372 closed boxes; exact rational floors; squared bound (199/200). The deeper-band mutation is rejected as a certificate, not asserted to be a counterexample. Gap control: both internal activation channels, both short unit chords, genuine exterior deletion, and one combined five-colouring. Witness removal rejects even though both short chords remain. Rotating the complementary site of that datum creates a forbidden pair. In the compatible two-profile orbit control, a 60° relative offset is rejected.

Lean covers the contact-support scalar polynomial, coefficient and squared-distance envelopes, gap endpoint and crossed-orbit phase algebra, and rational box checks (one `native_decide` axiom for the last item; algebra standard axioms). Planar cone geometry, arc counting, the planar null-image lemma and compactness remain written arguments. No sorries or settlement invocation.

Strict inspection: format, all relevant lint rules, strict types. Manual audit: boundary rays and zero projection, left/right lifts and singleton seam, both activation witnesses, both reserves checked on their unions, exterior ties, orbit sign, planar density cover and physical scaling. The predecessor free-seam and complementary-path baselines replay unchanged.
