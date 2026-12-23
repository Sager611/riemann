# Exact datum: an interval of forbidden common phases, and a phase that escapes

Status: **proved** (displayed computation), exact arithmetic in datum.py. Not reviewed. Scale √3: ball radius 1, unit pairs at squared distance 3, r = 1/3. Six patch sites suffice instead of the eight first planned.

Contacts p₀, p₁, p₂ ∈ W. For a contact index a write T_a(θ) = (−p_a/2, (√3/2)e_θ). This is a point of the sphere on the tie ray of the two other marks, at unit distance from p_a. Let φ = arccos(−1/3) ≈ 109.47° and ψ = arccos(−5/6) ≈ 146.44°.

| Site | Coordinates | Mark | Slack |
|---|---|---|---|
| y | (p₂/2, (√3/2)e₀) | 2 | ψ − 120° |
| y′ | T₀(ψ) | 2 | ψ − 120° |
| x | T₂(−φ) | 1 | 0 |
| x′ | T₀(120° − φ) | 1 | 0 |
| z | T₂(φ) | 1 | 0 |
| z′ | T₀(φ − 120°) | 1 | 0 |

**Compatibility.** Inner products: T_a(θ)·T_a(θ′) = 1/4 + (3/4)cos(θ − θ′); T_a(θ)·T_b(θ′) = −1/8 + (3/4)cos(θ − θ′) for a ≠ b; y·T₂(θ) = −1/4 + (3/4)cos θ; y·T₀(θ) = 1/8 + (3/4)cos θ. A pair is compatible iff the product is ≥ −1/2, with equality for unit pairs. The unit pairs are exactly yx, yz, yy′, xx′, zz′; the other ten products are at least −0.45. Contacts are at distance ≤ √3 from all sites.

**Forbidden interval.** Take one common phase s: own slot [s, s + 120°], reserves R₊ = [s + 120°, s + 240°], R₋ = [s + 240°, s + 360°], either order of the labels. *For every s ∈ [φ, 240° − φ] ≈ [109.47°, 130.53°] and all switch marks, both reserve relations cannot hold.*
Let 120° ≤ s ≤ 240° − φ; the other half follows from the reflection θ ↦ −θ, which exchanges x with z, x′ with z′ and R₊ with R₋ and only moves y′. Then x = 360° − φ and y = 360° lie in R₊, while x′ = 480° − φ and z = 360° + φ lie in R₋. The unit pair xy sits in one reserve.
- Returns: x has slack 0. The cost of y is 240° − s ≥ φ > 60°, more than any slack.
- Switching x is blocked by its unit neighbour x′ in the other reserve, which has slack 0.
- Switching y is blocked by z in the other reserve, slack 0.
- Any other switch mark leaves the pair in place. ∎

For s ≤ 120° the pair is yz in R₋, blocked by z′ and x in R₊.

**Escaping phase.** At s = −60° the own slot holds y, x′, z′, one reserve holds z, y′, the other x. None of these three groups contains a unit pair, and every bearing is more than 30° away from a slot end. So the rule passes without returns or switches, and it keeps passing on a neighbourhood of s = −60°.

This is a failure of some phases only. It says nothing against the rule class.
