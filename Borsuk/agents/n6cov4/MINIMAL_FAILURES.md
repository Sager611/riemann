# Minimal failures — n6cov4

No failed actual-list extension: the proposed mixed F4 copies fail admissibility before lists are formed. All admissible full-copy unions have the common M/V cover ([proof and scope](REVIEW_REQUEST.md)).

## Dropping the lift inequalities admits mixed anchors

Use the [exact coordinates](REVIEW_REQUEST.md#coordinates-and-ownership); set \(u=p_0-p_1\), \(v=q_0-q_1\), \(c=\sqrt{15}/4\), \(\sigma=1/4\). Rotate \(u\mapsto cu+\sigma v\), \(v\mapsto-\sigma u+cv\), fixing the orthogonal complement. The image anchors alone are admissible: diagonal-profile blocks have matched entries 1 or \((1+c)/2\), active off-diagonal entries \((1-c)/2\), and nonnegative remaining entries; cross profiles are \(1/4\) or \(1/4\pm1/8\). Thus this also meets the matched owner and cross-entry bounds. It has loss \(2(1-c)>1/225^2\), falsifying the mutation without lifts.

The base lift \(x\) with ordered support `(23;01)` and \(y=Up_1=p_1+(1-c)u/2-\sigma v/2\) are individually admissible against the base anchors, but the cross score is \(1/4-\sigma(2t-1)/2<1/4\), since \(P\) misses both 0 and 1 and \(Q=(t,1-t,0,0)\). Their squared distance is \(1+S\sigma(2t-1)/2>1\). This incompatible pair is minimal with base anchors fixed: remove either and admissibility returns. No actual deletions occur. With only x retained, use the M assignment; with only y retained, its transverse height is \(\sigma/2=1/8<5/32\), so it uses its nearest contact while the transverse vertices keep the usual recycled/dedicated choices.
