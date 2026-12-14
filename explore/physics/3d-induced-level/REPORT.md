# Zero-level page and induced Chern–Simons forms (3d N=2 HT twist)

Tags: [chk] exact over $\mathbb Q$; [chk mod p] primes $2^{31}-1$, $2^{31}-19$; [drv]; [src]; [open]. Paper II: Section `sec:3d-induced`, Proposition `prop:3d-induced`, Table `tab:3d-induced`, open problem 1.

The [even-order normalization](fan_sign.md) follows from the ordered
heat integral and independently from one abelian Ward coefficient at
each even order. The [endpoint calculation](../../../notes/reviews/2026-12-13-fan-sign.md)
also gives every joint moment of the two fan endpoints.

At each even order the [abelian cycle](tadpole.md) has an explicit
bare scalar. The [first moments](tadpole_first.md) and [angular
walks](tadpole-moments/README.md) evaluate the spokes. Together with
the fan this gives every finite-jet direct abelian coefficient in
the stated theory. The [Coulomb heat integral](coulomb.md) also
includes arbitrary path-edge powers. The [independent mixture
law](../../../notes/reviews/2026-12-13-tadpole-path.md) is positive
even after tilting by a product of spoke powers.

For at least two nonzero charges in the neutral complex the
[two-loop differential into pure ghosts](pure_all.md) vanishes in
every degree and at every spin. With two unequal real magnitudes
the fourth image contains an explicit ideal. A [straightening
argument](../../../notes/reviews/2026-12-13-ghost-ideal.md)
computes its size independently.

For two nonzero real charges of unequal magnitude the
[localization proof](pure_bound.md) exhausts the higher maps from
relative degree two. The zero-level quantum and classical nonzero-level
dimensions agree [through degree two at all spins](level_all.md)
and [in all degrees at spins nine and ten](level_ten.md).
The [independent comparison](../../../notes/reviews/2026-12-13-level-ten.md)
checks the new detector and the two specializations.

In degree three the [count bound at nonzero level](level_three.md)
and the [quotient series](level_three_lift.md) show that the associated
graded spaces already differ at spin eight and count four.
At that spin the total dimensions still agree. The
[independent calculation](../../../notes/reviews/2026-12-13-level-three.md)
checks the two low-spin lifts and the exceptional charge ratios.
The [last count](level_three_bottom.md) extends the discrepancy through
count eight and through nine outside four ratios. The
[independent check](../../../notes/reviews/2026-12-13-level-three-bottom.md)
includes the obstruction on four ghosts. For zero bare level at
count at least six, the [second differential](pure_three_rank.md)
and [resonant calculation](pure_three_resonance.md) give the exact
third page. At count at least eight, the [fourth differential](pure_three_four.md)
and [one-ghost lifts](pure_three_four_lift.md) leave one string
outside the double ratios. See the independent checks of
[the ranks](../../../notes/reviews/2026-12-13-pure-three-rank.md)
and [the fourth differential](../../../notes/reviews/2026-12-13-pure-three-four.md).
The [exceptional fourth differential](pure_three_four_complete.md)
leaves the same string for all real nonzero charges of unequal
magnitude. The [sixth differential](pure_three_six.md), including
[positive double charge](pure_three_six_complete.md), removes this
last string in count at least ten. Thus the degree-three associated
graded at zero bare level vanishes there at every spin. Independent
checks cover the [coupled ranks](../../../notes/reviews/2026-12-13-pure-three-four-complete.md)
and [sixth-order conditions](../../../notes/reviews/2026-12-13-pure-three-six.md).
[Spin eleven](level_eleven.md) gives the first unfiltered discrepancy
for [every nonzero real pair with unequal squared charges](level_eleven_all.md).
At zero level the relative polynomial loses one class each in degrees
three and four. The [raw derivative calculation](../../../notes/reviews/2026-12-13-level-eleven.md)
and [exceptional specialization tests](../../../notes/reviews/2026-12-13-level-eleven-roots.md)
give independent rank checks. The comparison at higher spins remains open.

The [fourth-order calculation](fourth.md) determines both absolute
arrows at spin six for any two nonzero abelian charges in the
flavour-neutral sector. The [level comparison](level_six.md)
classifies this sector at every ratio, including exceptional
specializations. These results supersede the corresponding open
entries in the original two-loop survey below.

The [differentiated representatives](derivatives.md) and
[rank calculation through spin eight](level_eight.md) give a
single comparison criterion at each of spins six, seven and eight.
The [second polynomial elimination](../../../notes/reviews/2026-12-13-level-six.md)
tests the spin-six zero-level theory on all its exceptional strata.

The [exceptional ranks](special_fourth.md) now determine the
graded discrepancy exactly. For real nonzero charges of unequal
magnitude, the [three-ghost theorem](pure_ghost.md) gives a nonzero
relative fourth differential at every integer spin from six onward.
See the independent [filtered calculation](../../../notes/reviews/2026-12-13-special-fourth.md)
and [all-spin identity](../../../notes/reviews/2026-12-13-pure-ghost.md).

## 1. Setup [drv]

Absolute gauge-neutral complex, fixed $J_w=4J$, flavour $f$, $r=\tfrac12$, $W=0$; $a=N_B+N_\psi$, $Q_n$ lowers $a$ by $n$ ⇒ $d_{2m}:E^{R,a}\to E^{R+1,a-2m}$.
$$\operatorname{rank}d_2|_{H^{R,a}}=\operatorname{rank}\begin{pmatrix}D_{R,a}&0\\ \widehat Q_2&D_{R,a-2}\end{pmatrix}-\operatorname{rank}D_{R,a}-\operatorname{rank}D_{R,a-2}$$
$H(Q_0(k))$, $k\ne0$: quotient by $(\partial^jB_P,Q_0(k)\partial^jB_P)$ (Koszul) [drv]; equals full complex at U(1) $J_w=12$–$24$, GL(2) $J_w=16$ [chk].
Engine checks: GL(2)+1F $J_w=20$ reproduces Table 3d-ranks ($E_3=32$) [chk mod p]; $\{Q_0,\widehat Q_2\}=0$ on every monomial, six theories [chk]; order-6 kernels agree with order ≤4 on 756 entries [chk].

## 2. Rescaling [drv; chk]

$(q_i,\kappa)\simeq(q_i/\lambda,\kappa/\lambda^2)$, $\widehat Q_2$ invariant ⇒ $q=2\simeq q=1$ at $\kappa=0$; $P(H(Q_0(\kappa)))$ constant on $\kappa\ne0$. Quantization $\kappa+\tfrac12\sum q^2\in\mathbb Z$ not rescaling-invariant: $d_2$ blind to the parity anomaly.

## 3. Result: $k_{\rm eff}=\tfrac12\sum_f\operatorname{tr}_{V_f}XY$ fails [chk]

| theory | $J$ | $d^V\ne0$ | $d_2\ne0$ | $E_3$ vs $H(Q_0(k))$ |
|---|---|---|---|---|
| U(1) $q=1$ | ≤8 | y | y | = |
| U(1) $q=2$ | ≤6 | y | y | = |
| GL(2)+**2** | ≤6 | y | y | = for nondegenerate $k$ (mod p) |
| GL(2)+2·**2** | ≤5 | y | y | = (mod p) |
| U(1) (1,2),(1,−2),(1,3) | ≤6 | y | from $J=6$ | ≠ by $x^2+2x^3+x^4$ = $d_4$ room |
| U(1) (1,1) | ≤8 | y | n | ≠ at $J=6,7,8$ |
| U(1) (1,−1) | ≤6 | n | n | ≠ at $J=7/2,9/2$ |
| GL(2)+**2**+**2̄** | ≤4 | n | n | ≠ at $J=3,4$ (mod p) |

Witnesses (no $d_{2m\ge4}$ room in these sectors):
- U(1)(1,−1), $J=7/2$, $f=(-1,-1)$: $E_\infty=3x+5x^2+2x^3$, $H(Q_0(k))=2x+3x^2+x^3$.
- U(1)(1,1), $J=6$, $f=(1,-1)$: $x+14x^2+16x^3+3x^4$ vs $x+13x^2+14x^3+2x^4$.
- GL(2)+**2**+**2̄**, $J=3$, $f=(2,2)$: $5x^2+11x^3+7x^4+6x^5+11x^6+7x^7+x^8$ vs $2x^2+4x^3+2x^4+2x^5+4x^6+2x^7$.

$\sum q|q|$ (IS13 (2.7)) and $\sum q^3$ also fail on (1,1).

## 4. Spin six, GL(2)+**2** [chk mod p]

$J_w=24$, 100,424 monomials. $H(Q_0)=6x+22x^2+21x^3+11x^4+22x^5+21x^6+5x^7$; $d_2$ out-ranks $(4,9,5,4,9,5)$;
$$E_3=(1+x)(1+x^3)(2x+7x^2)=E_\infty\ (a\le3).$$
$H(Q_0(k))/((1+x)(1+x^3))=2x+7x^2$ for $s_1(s_1+2s_2)\ne0$; $2x+8x^2+x^3$ for degenerate forms.

## 5. Nonzero bare level [chk]

$d_2=0$ on $H(Q_0(k))$, $k\ne0$: U(1) $q=1$, (1,±1), (1,2), $J\le6$; GL(2)+**2**, $k=\tfrac12\operatorname{tr}XY$, $J\le4$. $P(E_3(\mathrm U(1)_{1/2}+\Phi))=P(E_\infty(\mathrm U(1)_0+\Phi))$, $J\le6$.

## 6. [open]

Formula for the class of $k_{\rm eff}$; (1,1,2) beyond $J_w=2$.

## 7. Literature [src]

AHISS hep-th/9703110 (2.11)–(2.13); Intriligator–Seiberg 1305.1633 (2.1),(2.6),(2.7); CDG 2005.00083 §1.4.1; CDFKS 1206.5218 (not cited in the paper).

## Replay

`export PYTHONPATH=<python-flint>`; from this folder:

| command | wall | RSS |
|---|---|---|
| `./run_u1.sh U1_1 24` (also U1_2, U1_1,1, U1_1,m1, U1_1,2, U1_1,m2, U1_1,3, U1_1,1,1) | ~7 s / $J_w$ | — |
| `./guard.sh L 1200 3000 python3 kernels_gen.py 6` (writes `kernels_6.pkl`, not committed) | 782 s | 984 MB |
| `python3 ilevel.py GL2F 24 --weyl --primes P --cache runs/GL2F_24_weyl_rankcache.json` | 184 s | 2.3 GB |
| `python3 ilevel.py GL2FF 20 --weyl --primes P --level 1,0 --cache runs/GL2FF_20_rankcache.json` | 245 s | 2.3 GB |
| `python3 check_q2.py THEORY JW` | <15 s | — |
| `python3 summarize.py > summary.log` | — | — |

Replayed 2026-12-08: `ilevel.py U1_1,m1 14`, `U1_1,1 24`, `GL2FA 12 --weyl` (JSON equal); `check_q2.py U1_1,m1 18`, `GL2FA 12` (0 failures).
