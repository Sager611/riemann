# rotmeans result

**Proved.** The unweighted Haar first means vanish. In the fixed frame, every ordered pair has the exact degree-k block (K, K′z, K′w, K″wzᵀ+K′PᵤPᵥ), with t=u·v, w=Pᵤv, z=Pᵥu. Multiply by aₖ=∫fₖ² dσ and sum odd k. The diagonal is (1,0,0,k(k+2)Pᵤ/3) per unit aₖ.

**Certified.** `rotmeans.py` checked all 625 blocks at each k=1,3,5,7 against an independent sphere-moment polynomial, exact tangent contractions and sign/transpose identities. Diagonal traces: 3, 15, 35, 63. It checked the 13 dot values and their multiplicities. Replay: `python3 -B Borsuk/agents/helpers/rotmeans/rotmeans.py` (capped run: 4 s, peak 38 MB).

**Proved.** `NOTES.md` derives the blocks, dot census, stationarity identities and uniform omitted-tail bounds O(m⁻⁴), O(m⁻³), O(m⁻²) for FF, FL/LF, LL.

**Scope.** These means are unweighted and depend on the body's spectral energies. No weighted means, LP, or positivity claim.
