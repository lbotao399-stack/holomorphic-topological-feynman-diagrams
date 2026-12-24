# A seven-terminal short-arc logarithm with rational exposed pins

Use the actual N7 signed cut of [the all-terminal signed tree formula](HEIGHT_TREE_TERMINAL_PARITY_AND_TOP_FORMS.md). Take the two exposed unmoved pins (3±4i)/5 as subdivided attachments and the other four unmoved pins strictly inside this arc (two direct, two subdivided). The moving-height pin is at holomorphic zero as usual. Use the four interior pin positions
z_m(τ)=(1+i mτ)/(1−i mτ), m=1,2,3,4,
with m=1,2 direct and m=3,4 subdivided. For any sufficiently small rational τ>0 these are all distinct rational circle positions. The log residue is evaluated exactly at τ=0 for the stripped cut and proven to persist for small τ>0; the argument does not supply a specific threshold. At τ>0 the physical direct chord is nonzero.

The common maximum is q_*=16/25, ε=1+σ q_*, σ₀=−25/16, λ=1/q_*=25/16, L=1+σ₀=−9/16. Write s=q*−q. The exposed bulk fixed q endpoint analysis gives a leading pole of order 2 because β=9/2 and the top N7 denominator power is 13/2. We now check an actual logarithm below that pole.

## Exact coalesced radial jets

In the τ=0 auxiliary calculation all four inactive pins group at holomorphic 1. Their total Dirichlet shape is A=3/2+3/2+1/2+1/2=4; write x for their total share. The exposed share shape is 1/2 on both ends. Let y=Im Z, w=y², b=12/25, δ=1−3/5=2/5, η=δ²/b²=25/36 and v=bx+δ²x², so s=v+w. The two active factors, apart from a positive constant, combine to
[(1−x)²−w/q_*]^−1/2.
After the two y signs, expand through degree two in x,w:
1+x+x²+w/(2q_*)+3wx/(2q_*)+3w²/(8q_*²).
The inactive measure x³ dx becomes (v³/b⁴)(1−5ηv+21η²v²)dv through relative degree two, from x=(v/b)(1−ηv+2η²v²)+O(v⁴). Thus the polynomial of the remaining weight has v-linear coefficient 1/b−5η, w-linear 1/(2q_*), and coefficients in v²,vw,w²
21η²−6η/b+1/b², 3/(2bq_*)−5η/(2q_*), 3/(8q_*²).
The Dir(4,1/2) moments for (v/s,w/s) are linear (8/9,1/9), quadratic (80/99,8/99,3/99). Hence
ρ(q*−s)=B s^(7/2)[1−(2975/2592)s+(26711875/5474304)s²+O(s³)], B>0.
Converting s=D/λ and multiplying by √q/√q_*=(1−D)^1/2 yields the row [1,−100/81,5990/2673].

## Exact N7 residue evaluation

Put t=σ₀q=D−1. In C₇/√σ, the six monomials of the complete angular kernel are obtained from L^p ∂_t^p[c t^a D^−7/2] times √q/√t. The rows (p,a,c) are
(0,−1/2,15/8), (1,1/2,−15/4), (1,3/2,15/2), (2,5/2,−5), (2,7/2,5/2), (3,9/2,−1).
This is the exact Wick/derivative representation: the q^−p in each undifferentiated channel cancels under its p σ-derivatives. Let j be the count of derivatives on D. For a row, its numerator at denominator D^(7/2+j) is
c L^p binom(p,j) (a)_(p−j,fall) (−1)^j (7/2)_j t^(a−1/2−p+j),
times √q. The exponent of t is an integer. Because the density has leading s^(7/2), the s^-1 coefficient at denominator order j comes from degree j−1 in the product of this numerator and the converted density row. Only j=1,2,3 are relevant. Expanding t=(−1)(1−D) by ordinary integer binomial series gives the following exact separated brackets, after stripping B√q_* λ^−9/2:
j=1: −3232467/32768,
j=2: 9620667/32768,
j=3: −1664523/8192.
Their sum is −67473/8192≠0. The s^-1 residue contributes its negative to the ε^0 log ε coefficient, by the same finite-cutoff rescaling as in [the five-terminal logarithm proof](FIVE_TERMINAL_SHORT_ARC_SUBORDINATE_LOGARITHMS.md). More singular powers contribute only poles at this order; more regular pieces are bounded.

All local radial jets and thus the residue coefficient vary real analytically with inactive positions, including their auxiliary coincidence, because the inactive linear scale coefficients remain positive and the original angular weights are fixed integrable Dirichlet weights. The log is therefore nonzero for sufficiently small τ>0 in the stated family; rational τ examples exist arbitrarily close to zero. The physical prefactor ℓ and the auxiliary √σ do not vanish at σ₀, and the distinct direct chord is nonzero at any such τ>0. An actual N7 logarithm below the leading double pole follows. No broader odd-N or rank theorem is asserted.
