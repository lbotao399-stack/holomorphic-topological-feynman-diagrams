# The degree-seven plane group at every positive weight

For the Hamiltonians on the plane including translations, modulo constants, relative to the quadratics, the only positive weight in degree seven is eight. More precisely,
$$
 \dim H^7(\mathfrak{ham}_2,\mathfrak{sl}_2)_{2T}
   = \begin{cases}1&T=4,\\0&T\in\mathbb Z_{>0},\ T\ne4.\end{cases}
$$
The survivor is the [Gelfand–Kalinin–Fuks class](../../further-twist/coherence/scalar.md#the-planar-gelfandkalininfuks-class). The same statement holds absolutely. In fact the other row for the linear fields uses relative degree four and a differential into the relative degree-seven row could only start at relative degree three. Both vanish by the [collinear calculation](../planar-six.md). At odd weights the relative groups vanish by the central element of $SL_2$.

## Position systems at large weights

Assume $T\ge13$. Use the [Cartan-relative filtration](plane-witt.md) with $m$ inputs of $q$-degree at least two, $s$ horizontal tails and $b$ independent positions among the $m$ inputs. Including the translation leaves positive Witt degree
$$
                 q_0=6-m-b-s.
$$
The moment calculation has degree $e=T+s$ in $u$, and $1\le b<m$. This excludes $m<2$ and $m>5$. In a block of size $n$ and $u$ degree $v$ with internal position degree $d$, the [coefficient](plane-witt-blocks.md#the-full-collision-and-the-witt-ranks) is $2n+v+d-\binom n2$. Let $\delta$ be the total internal degree. The degree $D$ of the positive Witt chains, including polynomial degree in the remaining differences, is
$$
 D=T+2m-\binom m2-(b-1)-ms+\delta.
$$
Indeed the interblock divided differences complete the subtraction of all original pairs. A tail subtracts $m$ more and the $b+s-1$ difference distributions each cost one. These counts also hold for the [ordered filtration](plane-witt.md#separating-the-positions) at one position. For $m=5$ only $D>0$ is needed. The entire list is

| $m$ | Block sizes | $s$ | $q_0$ | $D$ |
|---:|---|---|---|---|
| 2 | 2 | $0,1,2,3$ | $3-s$ | $T+3-2s$ |
| 3 | 3 | $0,1,2$ | $2-s$ | $T+3-3s+\delta$ |
| 3 | 2 and 1 | $0,1$ | $1-s$ | $T+2-3s$ |
| 4 | 4 | $0,1$ | $1-s$ | $T+2-4s+\delta$ |
| 4 | 3 and 1, or 2 and 2 | 0 | 0 | $T+1+\delta$ |
| 5 | 5 | 0 | 0 | $T+\delta$ |

In the positive Witt algebra take $e_i=t^{i+1}\partial_t$, $i\ge1$. Use [Goncharova's theorem](https://doi.org/10.1007/BF01078879) on its trivial-coefficient homology, [continued here](https://doi.org/10.1007/BF01080696). The degree-$q$ weights are $q(3q\pm1)/2$, each distinct weight of multiplicity one. Passing from cohomology to homology at each weight uses finite-dimensional duality. In particular the lists at degrees zero through three are $0$, $1,2$, $5,7$ and $12,15$. When $b=1,s=0$, there is no variable in the coefficient module, and $D$ exceeds the last possible weight in every row. In the other systems use the [transferred differential](plane-witt.md#translation-and-the-small-witt-calculation) in characteristic zero. Its chain group at Witt weight $k$ uses coefficient polynomials of degree $D-k$. Transfer at fixed $D$ is finite since every coefficient action strictly decreases Witt weight.

## Alternating tails

At $b=1$ the action on $s$ tail variables $y_i$ is
$$
 \rho_j=\sum_{i\in\mathrm{tails}}
   \left(y_i^{j+1}\partial_{y_i}+(j+1+m)y_i^j\right).
$$
For arbitrary $s\ge1$ the degree-zero homology on alternating polynomials consists of the line of the Vandermonde $\Delta$, in degree $\binom s2$. To prove this write the polynomials as $\Delta g$, where $g$ is symmetric, and use its power sum coordinates $p_j=\sum_{i\in\mathrm{tails}} y_i^j$, $1\le j\le s$. The following expression times $\Delta$ lies in the sum of the images of the actions:
$$
 \begin{aligned}
 \frac1\Delta\sum_{\substack{1\le j\le s\\\mathrm{power\ sums}}}
       \rho_j\big(\Delta\,j\partial_{p_j}g\big)
  ={}&\sum_{i\in\mathrm{tails}}
      \big(y_i^2\partial_{y_i}^2+(m+2)y_i\partial_{y_i}\big)g\\
    &+\sum_{\substack{i<l\\\mathrm{tail\ pairs}}}
       \frac{y_i^2\partial_{y_i}-y_l^2\partial_{y_l}}{y_i-y_l}g .
 \end{aligned}
$$
Differentiate $\Delta$ to obtain the pair terms. The first-derivative terms coming from the change to power sums subtract $j(j-1)p_j\partial_{p_j}g$ from the multiplication terms. On the monomial symmetric basis the right side is triangular by dominance. Division of differences sends a pair of exponents to the same pair with coefficient their maximum and to more balanced pairs. In particular for equal exponents the coefficient is their common value. For a decreasing exponent list $\lambda$ the diagonal is
$$
      \sum_{\substack{1\le i\le s\\\mathrm{rows\ of}\ \lambda}}
                \lambda_i(\lambda_i+m+1+s-i).
$$
This is positive at positive degree of $g$. At degree zero of $g$ no positive action can reach $\Delta$. This proves the claim and removes all pure tail systems with $q_0=0$ in the table.

## Two positions with no positive Witt input

At $m=4,b=2$ take $x$ at the second block, with the first block at the center. For sizes $3,1$ the action of $e_1$ sends $x^{D-1}$ to $Dx^D$. For sizes $2,2$ let $v$ be the $u$ degree of the second pair. The actions of $e_1,e_2$ on $x^{D-1},x^{D-2}$ have coefficients $D-1-2v,D-4-3v$, which cannot vanish together. Vanishing on the ordered positions suffices also with block exchange.

At $m=3,b=2,s=1$ use coordinates $x$ for the singleton and $y$ for the tail. Let $c_i$ be the value of a functional annihilating the action images on $x^iy^{D-i}$. The two actions on $x^iy^{D-i-j}$, $j=1,2$, give respectively
$$
 \begin{aligned}
   (i+1)c_{i+1}+(D-i+4)c_i&=0 &&(0\le i<D),\\
   i c_{i+2}+c_{i+1}+(D-i+4)c_i&=0 &&(0\le i<D-1).
 \end{aligned}
$$
Here the divided differences with the center have coefficients two each, and the mixed divided difference has coefficient one. Subtracting at $i=1$ gives $c_3=c_2$. The first equation at $i=2$ forces both to be zero and the other coefficients vanish successively.

## One polynomial variable

Write the action as $\rho_j y^i=(i+A(j+1)+B)y^{i+j}$. The [rational transfer](plane-seven.py) gives the entries below. The arrows refer to the Witt weights before and after applying the transferred boundary, at fixed total degree $D$.

| $(A,B)$ | $5\to2$ | $12\to7$ when needed |
|---|---|---|
| $(1,2)$ | $(D+1)(D+2)(D+3)/2$ | $(D-4)(D-2)(D+1)(D+2)(D+3)/330$ |
| $(1,3)$ | $(D+2)(D+3)(D+4)/2$ | |
| $(-1,2)$ | $(D-6)(D-1)(D+1)/2$ | |

The first two actions correspond to one tail at $m=2,3$, and the third to the singleton at $m=3$. For the degree-one homology in this table $D\ge13$. The map $1\to0$ has coefficient $D-1+2A+B$ and is nonzero. Together with $5\to2$ this exhausts both dimensions. For $m=2,s=1$, $D=T+1\ge14$ and $q_0=2$. The entries $5\to2$ and $12\to7$ exhaust both degree-two dimensions. We will also use degree-one vanishing at $(1,2)$ for every $D\ge5$ by the same entries.

## Two tails in positive Witt degree one

Only $m=2,s=2$ remains. Work with ordered tail variables $x,y$ at $D=T-1\ge12$. The subcomplex with exponent of $x$ at least $D-8$ is stable since all actions preserve or increase that exponent. On the quotient filter by this exponent $i$. Each associated quotient is the single tail with $(A,B)=(1,2)$ at degree $D-i>8$, so has zero homology in degree one. These arguments can be applied before transfer.

For the subcomplex use the same transfer. At Witt weight $k$ take $x^{D-k-r}y^r$, $0\le r\le8-k$, ordered by $k$ then $r$. The dimensions in degrees zero, one and two are $9,15,6$. Applying the words in the transfer to the two monomials separately at each step gives the two minors
$$
 \begin{aligned}
 \det(\text{first nine columns into degree zero})
  &=1663200(D+3)(D+6),\\
 \det(\text{first six rows into degree one})
  &=\tfrac{693}{2}D^2(D-3)(D-2)(D-1)^2(D+1)^2\\
  &\qquad\cdot(D+2)(D+3)(D+4)(D+5)(D+6)^2.
 \end{aligned}
$$
Both are nonzero. Thus degree one vanishes also on the alternating summand. This finishes all position systems for $T\ge13$.

## The first twelve positive even weights

Use the [two-translation row](../planar-chains.md#keeping-both-translations) of dimensions $M_n$. By vanishing through degree six the incoming rank at degree seven is $M_6-M_5$. The outgoing ranks below are certified on [conserving waves](../planar-chains.md#conserving-waves) modulo $31$.

| Weight | $M_7$ | Incoming | Outgoing |
|---:|---:|---:|---:|
| 2, 4, 6 | 0 | 0 | 0 |
| 8 | 4 | 1 | 2 |
| 10 | 2 | 1 | 1 |
| 12 | 11 | 2 | 9 |
| 14 | 9 | 2 | 7 |
| 16 | 23 | 3 | 20 |
| 18 | 23 | 3 | 20 |
| 20 | 44 | 5 | 39 |
| 22 | 43 | 4 | 39 |
| 24 | 75 | 6 | 69 |

At weight eight $M_8=2$ also gives the upper bound on the outgoing rank. The other ranks exhaust $M_7$. The [cubic restriction](../planar-soft.md) gives an independent injection on cocycles at all these weights.

The Vandermonde proof and the filtration by the first exponent were found by `mt_orbit_review`. Run `python3 -IB origin/plane-seven.py | cmp - origin/plane-seven.log` from the quantization directory for the [exact checks](plane-seven.log), including both polynomial identities for the minors.
