# Review of the four-open threefold Kodaira–Spencer exchange

This review covers the **third-order, four-open, integrated local
coefficient** in the type-I holomorphic theory on $\mathbb C^3$.
I checked the allowed fields and orders against
[Costello–Li, §§II.C–D, II.I and III.A–B](https://arxiv.org/pdf/1905.09269)
and replayed [the exchange calculation](../../explore/physics/anomalies/ks-exchange/exchange.py).
I take its individual rational integrals as input in the normalization
check below. My independent checks here concern the completeness of
the sectors, coupling, polarization and comparison with the earlier
pure contribution.

## Fields and graph count

The type-I condition in (76) retains $u^l\mathrm{PV}^{k,\bullet}$
with $k+l$ odd. The closed Poisson kernel (28) pairs only the primary
fields $l=0$, with polyvector ranks summing to two. Hence two propagating
ends must **both** have rank one. In particular neither the primary
of rank three nor the scalar descendant can be an internal end.
There is no external closed leg in this coefficient. The disk formula
(16)–(20) then gives the primary coupling of one vector $\mu$ to two
open fields. The closed interaction (32)–(33) requires the sum of
descendant orders at an $s$-vertex to be $s-3$, so only its cubic
survives here.

Write $L$ for the number of graph cycles. The top-form condition
with one heat mark is $E=3L+1$ internal edges, so a connected
graph has $V=2L+2$ vertices. Holomorphic derivatives insert currents
without altering this condition. For four external inputs
$2E+4=3V$. With all interactions at least trivalent, every vertex
must be cubic. This excludes higher disk vertices independently of
the form of their derivatives. A cubic with one open field alone
would have an invariant linear functional on the perfect gauge
algebra and is zero.

Let $d$ count mixed disks, $v$ pure closed vertices, and $c$ closed
edges. Thus $2c=d+3v$. According to (73), open propagators and
pure closed cubics carry $\lambda$, closed propagators and mixed
disks carry $\lambda^0$, and ordinary open cubics carry
$\lambda^{-1}$. The order is one plus the power of $\lambda$.
Consequently
$$
 n=1+(E-c)+v-(V-d-v)=L+c-v=L+(d+v)/2.
$$

For $n=3$ this leaves exactly the following possibilities.

| Cycles | $d+v$ | Surviving sector |
|---:|---:|---|
| 0 | 6 | Impossible on two vertices |
| 1 | 4 | Each box vertex has an open flag. The four disks give the two opposite edge pairs. |
| 2 | 2 | Two disks joined by one closed edge. There are seven placements on each theta graph. |
| 3 | 0 | Pure open graphs |

The one-cycle graph must be a box since any cycle needs at least
four edges. At two cycles a tight nonzero graph has no bridge,
since a bridge can be deleted without losing a cycle and the
remaining edges would violate the top-form bound. It has two
trivalent junctions joined by three paths with lengths summing to
seven. The four-edge cycle bound leaves $(1,3,3)$ and $(2,2,3)$.
A single closed cubic with one disk would require a tadpole, and
two closed cubics with no disk disconnect from the external open
letters. The same argument gives just the single-edge exchange
when $n=1$ and $L=0$. The tree has divisor $2(2!)^2=8$ with the
two open flags at each endpoint counted. The box has divisor eight
and each theta has divisor four when summing over all placements
on the original graph. This agrees with the
[enumeration and receipts](../../explore/physics/anomalies/ks-exchange/exchange.json).

## Normalization and independent arithmetic

Let $D=\det(p_1,p_2,p_3)$ at $p_1+p_2+p_3+p_4=0$. Write
$B=\kappa(X,X)^2$ in the action pairing and $b=1/(8\pi^3)$.
The four external fields are polarized with no factorial divisor.
A disk with ordered open momenta $p,q$ contributes
$\kappa(X,Y)(q-p)$ from the two odd assignments.
For the exchange tree the signed derivative determinant is
$$
 \det(p_2-p_1,p_4-p_3,p_1+p_2)=-4D.
$$
The factor $4!/8$ gives $-12D B$. Formula (17) of Costello–Li
specifies the coupling up to normalization. In the
[repository convention](../../explore/physics/anomalies/REPORT.md)
the pure one-loop term at identical colors is $24 b D T_1(X)$.
Hence if $T_1(X)=a B$, cancellation fixes the **product**
of the two disk normalizations and closed propagator to $2a b$ in
these conventions. This only fixes that product. For the fundamental
trace pairing on $\mathfrak{so}_8$, the identity after (81) gives
$48 T_1(X)=3B$, hence $a=1/16$ and the exchange factor is $b/8$.

For a theta, cutting the closed edge leaves one open cycle. A branch
with two equal external colours at a bracket gives zero. Otherwise
the coloured loop carries the adjoint quartic $48 T_1$ with its
orientation sign. The two closed edges of a box yield the product
of two open metric chains, hence $B$ on the diagonal. The momentum
degree is $3L+3c=9$ since no closed cubic survives. With only three
independent covectors, the invariant is a multiple of $D^3$. Its
alternation under permuting the four conserved momenta cancels the
exterior sign, leaving a symmetric four-linear colour tensor. The
diagonal at arbitrary $X$ therefore determines the entire coefficient.

The raw signed theta sums are $7/360$ and $1/60$ per adjoint
quartic. The box gives $4/5$ per $B$. The signs for geometric
orders one, two and three from the pure calculation are $+,-,-$.
In units of $b^3 D^3 B$ the new terms are consequently
$$
 -\frac38\left(\frac7{360}+\frac1{60}\right)
   =-\frac{13}{960},\qquad
 \frac{1}{8^2}\frac45=\frac1{80}.
$$
The old pure contribution is $-24 T_3/B=24/23040=1/960$.
The sum is $(1-13+12)/960=0$. More generally for a perfect metric
Lie algebra with factorized quartic the
[Jacobi identity calculation](../../explore/physics/anomalies/q2-insertion/README.md#factorized-quartics-and-the-exceptional-algebras)
gives $T_3=-a T_1/90$. In the same units the three terms are
$$
 a^2\left(\frac4{15}-\frac{52}{15}+\frac{16}5\right)=0.
$$
This generalized identity assumes the corresponding one-loop
calibration. It does not provide the other data of a string theory
for every such algebra.

## Scope of local corrections

One can also allow homogeneous, translation-invariant, holomorphic
local interaction corrections with the same grading and linear
symmetries. In the propagating primary fields both ghosts have
degree one and integration has degree minus three. The action vertices
are cubic. With $m$ vector fields at power $\lambda^r$ the scaling
in §II.I requires $3(r+1)-2m$ holomorphic derivatives. Higher corrections
to an open cubic ($r\ge0$) or a one-vector disk ($r\ge1$) have more
derivatives than vectors. In a linear invariant the surplus covectors
must supply a determinant of three momenta. It vanishes at three
conserved slots. The two-vector term is excluded by colour. A
correction to the closed cubic starts at $r=2$ and would need a
four-open graph with $L+(d+v)/2\le2$ and $v>0$. At $L=0$ a closed
cubic cannot occur on the one-edge graph, at $L=1$ all four vertices
have open flags, and at $L\ge2$ the inequality excludes $v>0$.
This argument assumes the fixed kinetic prescription and the
holomorphic integrated model.

## Assessment under B5

The [original audit](2026-12-12-score-audit.md#original-score-gates)
retained Kodaira–Spencer exchange as a distinct open item. The
calibrated exchange closes the specific four-open order-three
$\mathfrak{so}_8$ problem in §5(c) of the anomaly calculation,
including the previously unresolved squared-trace remainder.
It warrants credit under that item. The earlier pure quartic and
its two-loop Ward insertion have independent roles and should
receive no duplicate credit here. The audit does not assign a
numerical share to this item. The result by itself settles neither
amplitudes with external closed fields nor the twistor type-I,
closed BCOV and eleven-dimensional counterterm requirements.

To reproduce the receipt, run `python -B exchange.py` in
[the exchange directory](../../explore/physics/anomalies/ks-exchange).
