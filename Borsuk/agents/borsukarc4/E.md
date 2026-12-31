# Candidate E: five competing affine scores

The observed three-way split of the high transverse rings and the large departures from nearest planar contact in [COMPLETIONS.md](COMPLETIONS.md) suggest a rule with no privileged planar/axial directions. Choose scores sᵢ(z)=uᵢ·z+cᵢ, i=0,…,4, using the whole input, and assign z to the highest score. Simultaneous subtraction of s₄ and common positive rescaling leave **19** continuous parameters. This is a sample-dependent power diagram, not a diagram fixed from the contacts.

## Exact finite system

For each finite three-contact sample X seek **some** 5×5 affine score array. Write Bᵢ(x)=⋀_{j≠i}(sᵢ(x)>sⱼ(x)). Demand ⋁ᵢ Bᵢ(x) for each x and

> ¬(Bᵢ(x) ∧ Bᵢ(y)) for every i and every x,y∈X with 4,000,000|x−y|²>3·1897².

The contacts can be prescribed their own three labels by permutation: their mutual distances are necessarily long. On a finite input a fixed index tie convention can always be turned into strict inequalities by a small generic bias preserving all strict orderings. With finitely many sites one can multiply all scores so that every necessary strict gap is ≥1. Thus the feasibility problem is a disjunction of ordinary linear systems with long-pair exclusions. For a proposed obstruction, failure to fit labels is not enough: all legal choices of labels must be excluded. Nonrealizability of one label assignment has a Farkas witness on ≤21 site-comparison constraints by Helly in dimension 20.

A uniform positive answer for every finite subset at this threshold would imply the same diameter bound for all compact inputs by graph-colouring compactness. No single limiting power diagram or continuous dependence of its parameters is required. Then apply the reviewed [transfer](../borsukcomplete4/TRANSFER.md).

## Search versus proof

[affine.py](affine.py) learns multinomial logistic scores on the existing free labels. [refine.py](refine.py) attempts at most two rounds of long-pair loss minimisation. For each threatened pair and colour i it penalises the positive part of the smaller of the two margins sᵢ−max_{j≠i}sⱼ plus a buffer. This is a heuristic objective only. The decisive test is to freeze the integer scores, reassign every sample without the training labels, and recompute all equal-colour distances by integer arithmetic. [scorecheck.py](scorecheck.py) also accounts for the uncertain last grid unit at the exact seed sites.

## E passes the entire original six-ring family analytically

For x=(a,(z,w)) set X=a·(p₀−p₁)/√3 and Y=−a·p₂. Use
> s₀=2X+z, s₁=−2X−z, s₂=−6Y, s₃=w, s₄=−w.

The contacts get their own labels. L and M have Y≤−.3199 and |X|≤.590, so they all get 2. On A, Y=.417 and 2X=.834√3, so s₀≥.834√3−.42>.42 and A gets 0. For the H rows Y≥.5, |2X|≤.0002. Thus their (z+2X,w) coordinates use the four right-angle sectors of max(±(z+2X),±w). Within a sector two shifted vectors have nonnegative dot product, so their unshifted distance is ≤√2(.8659+.0002)+.0004. Adding the tiny planar difference in quadrature is still below 1.5. All cross-row and contact pairs assigned the same label are already covered by the free bounds in [PROOF.md](PROOF.md). This proves ratio ≤√3/2 on all the rings, independent of how ties are broken. It does not assert that these same scores work on their completions.


## Verified sample attack

For each of the eight 16,384-site samples the affine score fit alone, without a far-pair refinement, succeeds at .9485. Between 14,480 and 14,811 sites retain their original free label. This is a new classifier, not a reconstruction of the training partition. See [training.tsv](training.tsv) for numerical search diagnostics (name, number of matching labels, seed maximum and pair, full maximum and pair), and [affine.tsv](affine.tsv) for the integer-verified bounds.

|Core|191|747|
|---|---:|---:|
|Pentagon|.92111488|.92319534|
|Decagon|.91993173|.92326789|
|Pentagon dense|.93230846|.92997191|
|Decagon dense|.93230846|.92848121|

Reproduce after [the sample replay](COMPLETIONS.md): `python3 -B -O scorecheck.py`. Each [score file](scores/) is five rows of four slopes and an intercept. The evaluator multiplies the intercept by 10⁸, computes the winning class by integer comparisons, and requires every seed winner to have strictly larger margin than the sum of the four absolute differences of slopes. Thus seed rounding cannot change a label. Ratios in affine.tsv are in units of 10⁻⁸. Requires no optimisation libraries. To regenerate fits in a separate copy with NumPy and SciPy installed, run `python3 affine.py` and `python3 refine.py` in sequence.

