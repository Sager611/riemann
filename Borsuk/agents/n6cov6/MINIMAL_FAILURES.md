# Minimal failures — ℝ⁶, four regular contacts

## Two independent lenders defeat one opposite-axis roll

Include the four contacts, [full circle and all three original lenses](../n6cov5/REVIEW_REQUEST.md#1-fixture-and-the-circle-inequality). Append `(a,x,y,b)` from these rational seeds, each divided by 10⁶:

| Seed | Axial coordinates | Transverse coordinates |
|---|---|---|
| a₀ | (183451,183451,−182330) | (−243704,−244459,121201) |
| x₀ | (102214,102214,353553) | (282499,283619,−258106) |
| y₀ | (−119665,−118545,−215632) | (−246959,288644,287524) |
| b₀ | (−560,452722,−560) | (102392,−237609,−175318) |

For a seed difference d write `t=d[:5]/(1+d[5])`, `S(d)=(2t,1−|t|²)/(1+|t|²)` (zero-based indexing). Use `a=a₀`, `x=a+S(x₀−a₀)`, `y=x+S(y₀−x₀)`, `b=y+S(b₀−y₀)`. The only unit edges incident to the additions are `ax, xy, yb`, exactly. All branch labels below are strict.

Rotate the sites `−H_j` by −60° around `H₀=(1,1,1)` using the right-hand convention; recycle site 0. Actual lists in order: `{C₀}`, `{C₀,D₁}`, `{C₂,D₁}`, `{C₂}`. Forced `a:C₀` deletes `C₀` at x; forced `b:C₂` deletes `C₂` at y. The two borrowers cannot both use `D₁` across `xy`.

| Removed addition | Allowed repair on the remaining additions in order |
|---|---|
| a | `C₀,D₁,C₂` |
| x | `C₀,D₁,C₂` |
| y | `C₀,D₁,C₂` |
| b | `C₀,D₁,C₂` |

Thus the core is deletion-minimal on additions, not claimed minimal in the ambient input. No change to inherited colours is required. At roll zero the borrowers instead have dedicated colours `D₃,D₁`, so `(C₀,D₃,D₁,C₂)` repairs the whole input. This is not a failure of the axis or an arbitrary selector. Exact checks: `check.py`.
