# Real Euler check of the eight historical ladder integrals

The [receipt](ladder_regulator.json) contains a rational identity for
every Laurent coefficient through degree zero of the eight integrals.
It gives all the coefficients in [49, 51, 53, 54 and 58](z5.json),
[66](case_66.json), [67](case_67.json) and [68](case_68.json) by
integrating the complete product in the two squared distances.
The [Euler reduction](ladder_regulator.py) does not call the complex
boundary or simple-pole programs. It shares the [path convolution](spectrum.md),
the [triangle](../three-stars/triangles.md), the formation of the plane
polynomials and the lower-level scalar data. Its independent scope is
the last integration, conditional on these inputs.

## Real moments

Use the coordinates $X,Y=\bar X,W=X-Y,A=XY,B=(1-X)(1-Y)$ and the
letters $F,G,K,g,k$ of [the convolution](spectrum.md). Set $L=\log A$,
$V=\log B$ and $D=4AB-(1-A-B)^2=-W^2$. The following three quotients
are even under conjugation,

$$
 T=F/W,\qquad H=K/W,\qquad h=k/W .
$$

Since the lower-case letters evaluate at $1-X$, we have
$g(A,B)=G(B,A)$ and $h(A,B)=-H(B,A)$. The two half-planes together give
$d^2X/\pi=dA\,dB/(\pi\sqrt D)$ on $A,B>0,D>0$. Indeed the absolute
Jacobian of $(A,B)$ with respect to $(\Re X,\Im X)$ is $4|\Im X|$.

For a monomial $P$ in $T,G,H,g,h$ and integer level $l$, use

$$
 I_{m,n}(P;l)=\int_{A,B,D>0} A^m B^n D^{l-1/2+s}
                 P\,\frac{dA\,dB}{\pi}.
$$

Here $s$ is a common complex parameter. Differentiating in $m,n$
inserts $L,V$. The plane polynomials have equal powers of $X-1,Y-1$,
which combine directly into a power of $B$. After extracting $W$ from
each $F,K,k$, let $\delta$ be its remaining net exponent. The code
checks that exchanging the exponents $a,c$ of $X,Y$ multiplies the
coefficient by $(-1)^\delta$. With $a>c$, strip $A^c$ and use

$$
 X^{a-c}+Y^{a-c}\quad(\delta\text{ even}),\qquad
 (X^{a-c}-Y^{a-c})/W\quad(\delta\text{ odd}).
$$

Each sequence satisfies $p_j=(1+A-B)p_{j-1}-A p_{j-2}$. The remaining
power of $W$ gives $(-D)^l$ for $l=\lceil\delta/2\rceil$. An equal
pair $a=c$ occurs only at even $\delta$ and contributes just $A^c$.

## Analytic continuation

The argument with the common shifts $A^u B^v D^s$ in the
[three-star calculation](../three-stars/regulator.md) applies with the
additional letters as follows. Close to zero, their convergent
polylogarithm series give analytic coefficients times powers of $L$.
The odd numerators $F,K$ can be divided by $W$ term by term. At one,
the only local logarithm of $\operatorname{Li}_j(X)$ has coefficient
$-(\log X)^{j-1}/(j-1)!$ multiplying $\log(1-X)$. This follows by
successive integration from $\operatorname{Li}_1$. Writing
$a=\log X,b=\log Y$ locally, the coefficients of $\log(1-X)$ and
$\log(1-Y)$ in each of $F,G,K$ are equal. For $K$, for example, their
difference vanishes by

$$
 a^3+b^3-\tfrac32(a+b)(a^2+b^2)+\tfrac12(a+b)^3=0 .
$$

Thus the logarithm combines into $V$, and each analytic coefficient
of an odd numerator is divisible by $W$. The same cancellation of
jumps gives regularity across the real axis away from the endpoints.

At infinity use the identities

$$
 F(1/X)=-F(X),\qquad
 G(1/X)=G(X)-L^3/6,\qquad K(1/X)=-K(X).
$$

To check these, put $t=\log(-X)$ on conjugate branches. The sum
$\operatorname{Li}_j(X)+(-1)^j\operatorname{Li}_j(1/X)$ for $j=1,2,3,4$
is respectively

$$
 -t,\quad -t^2/2+c,\quad -t^3/6+ct,\quad -t^4/24+ct^2/2+c'
$$

with constants fixed by evaluation at $X=-1$. This follows from the
derivative in $t$. Substitution in the [displayed letter formulas](spectrum.md)
cancels both constants since $t+\bar t=L$. In particular $H(1/X)=A H(X)$,
and similarly $T(1/X)=A T(X)$. The reflected letters follow using
$1-X$ in place of $X$. Consequently $T,H,h$ decay by two radial powers
up to logarithms at infinity. The other two letters grow at most cubically
in the logarithm. All these statements give convergent endpoint
expansions with polynomial logarithms.

For any finite list of shifted integrals, take $\Re s$ sufficiently
large and $\Re u,\Re v$ near $-3\Re s/4$. This gives absolute
convergence and zero boundary terms. Taylor subtraction in the endpoint
radius and the angular variable continues the identities meromorphically.
All possible boundary pole equations have nonzero $s$ coefficient, so
one can restrict to $u=v=0$ as meromorphic functions of $s$. For the
original unsplit sum, strict scalar convergence and the analytic
path and triangle factors remove the poles at $s=0$. In detail, after
clearing endpoint powers, negative powers of the transverse radius
cancel away from the endpoints by real analyticity. Near the endpoints
their coefficients are analytic Laurent series times polynomials in
the radial logarithm and hence vanish coefficient by coefficient.
Absolute convergence then forces the first surviving radial exponent,
with the measure included, to exceed $-1$. These strict bounds persist
in a neighborhood of the origin of parameter space. The common domain
and this neighborhood lie within the convex convergence region of the
unsplit products. The finite value of their continuation is therefore
the original integral.

## Integration by parts

Use the two vector fields

$$
 E_A=2A\partial_A+(A+B-1)\partial_B,\qquad
 E_B=(A+B-1)\partial_A+2B\partial_B .
$$

In $X,Y$ these are $X\partial_X+Y\partial_Y$ and
$(X-1)\partial_X+(Y-1)\partial_Y$. Applying the letter derivatives
gives

$$
\begin{aligned}
 E_A T&=-T-L/B,& E_B T&=-T-V/A,\\
 E_A G&=LV,& E_B G&=((A+B-1)LV-DT)/(2A),\\
 E_A H&=-H-LT/2,&
 E_B H&=-H+(3G/2-L^2V/4)/A-(A+B-1)LT/(4A).
\end{aligned}
$$

Use reflection with the sign above for $g,h$. Let $d$ count the factors
$T,H,h$ of $P$ with multiplicity and put

$$
 S_A=-B(E_A+d)P,\quad S_B=-A(E_B+d)P,\quad
 M=m+1,\quad N=n+1,\quad w=l+s-d/2.
$$

Both fields have divergence three and send $D$ to $2D$. Integrate
the divergence of $E_A$ times the integrand with $n$ increased by one,
and of $E_B$ times the integrand with $m$ increased by one. Suppressing
the common level, the equations are

$$
\begin{aligned}
 N I_{m+1,n}(P)+(2M+N+2w) I_{m,n+1}(P)
   &=N I_{m,n}(P)+I_{m,n}(S_A),\\
 (M+2N+2w) I_{m+1,n}(P)+M I_{m,n+1}(P)
   &=M I_{m,n}(P)+I_{m,n}(S_B).
\end{aligned}
$$

Elimination yields

$$
\begin{aligned}
 &(M+N+w)(M+N+2w)I_{m+1,n}(P)\\
 &= M(M+w)I_{m,n}(P)
    +\tfrac12 I_{m,n}\big((2M+N+2w)S_B-M S_A\big).
\end{aligned}
$$

The program differentiates the full equation in $m,n$ before fixing
the integers. Assign weights $1,2,3,4$ to a logarithm, $T$, either
of $G,g$, and either of $H,h$, respectively. The sources have lower
weight. A derivative applied to a coefficient also decreases the weight
of the remaining moment. At equal weight the equation moves one power
towards $(-1,-1)$, with nonzero pivot over $\mathbb Q(s)$. At these
exponents inserting the six terms of $D$ gives a triangular shift from
level $l+1$ to $l$. Its diagonal is nonzero. Indeed for $M=N=0$ all
positive shifts vanish in the equal-weight part, leaving just the
constant $-1$ of $D$. These shifts and their inverses return every
moment to level one. The final symmetry $A\leftrightarrow B$ exchanges
$G,g$ and $H,h$ with a sign for every $H,h$.

## Calibration and exact witnesses

At $m=n=-1,l=1$ any factor $T,H,h$ makes the moment regular near
$s=0$. Otherwise only infinity can diverge. With $i+j$ logarithms
and $p$ factors of $G,g$ the pole order is at most $1+i+j+3p$,
by the endpoint expansions. This bound specifies how many coefficients
of each complete rational multiplier are needed for every nonpositive
Laurent power. The unknowns are precisely the Laurent coefficients of
these level-one moments required by that extraction.

The inputs to elimination are the [gamma relation](../three-stars/regulator.md)
and scalar values from the [five-loop tables](../fiveloop/REPORT.md).
Each reference supplies its finite value and the vanishing of every
negative coefficient. The indices in the following table start at zero.

| Family | $q$ | Scalar references | Cumulative rational rank |
|---|---:|---|---:|
| Gamma relation | | | 1 |
| Z5 | 3 | all 74 | 49 |
| V7_3 | 3 | all 65 | 91 |
| V7_0 | 3 | all 64 | 109 |
| V7_2 | 3 | all 52 | 118 |
| V7_3 | 4 | 6 | 120 |
| V7_0 | 4 | 2, 4 | 123 |
| V7_2 | 4 | 7, 9 | 125 |

The [replay](ladder_regulator_check.py) builds the sparse row of each
requested power and verifies the rational combination in the receipt
against the original, unpivoted equations. Labels give family, $q$,
reference index and power. All five zigzag witnesses use at most the
first 91 pivots. The calculation needs neither uniqueness of all moment
coefficients nor rational independence of zeta values. After evaluating
the certificates every pole vanishes and all five finite channels
agree on each graph. No historical finite or pole value enters the
calibration.

Run from this directory with Python, python-flint and the archive
reconstruction dependencies.

~~~sh
python -B original_z5.py --output /tmp
python -B original_v7.py --output /tmp
python -B ladder_regulator_check.py --directory /tmp
~~~

The first two steps regenerate the inputs and can be skipped when the
archives are already present. The last command also accepts the option
--plane-cache with a directory of plane49.json through plane68.json
for the eight listed indices, optionally compressed with a .gz suffix.
In that mode only the plane input digests and downstream calculations
are checked. Both modes check SHA-256 on every sorted plane polynomial
before the Euler reduction.
