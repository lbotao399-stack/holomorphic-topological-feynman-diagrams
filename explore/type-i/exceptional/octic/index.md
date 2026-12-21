# The heterotic degree-eight tensors as a disk test

At zero tangent argument use the [exceptional index](../../heterotic/README.md#what-is-counted) $Z$ and its nome $q$. At Fourier level $n$, take the homogeneous degree-eight gauge polynomial $8![q^n][Z]_8$ as the colour of the [first disk](README.md). The factorial undoes the exponential Taylor denominator. The [normalized projection](colour.md#root-evaluation) of the third-order residual on **either** factor is
$$
           \boxed{40320(1-\mathrm i)\,[q^n]E_4},
   \qquad E_4=1+240\sum_{\substack{n\ge1\\\text{Fourier levels}}}
                         \sigma_3(n)q^n,
   \qquad
   \sigma_3(n)=\sum_{\substack{m>0\\m\mid n}}m^3.
$$
Here $\mathrm i^2=-1$. Every $n\ge0$ gives a nonzero result. The index supplies candidate colours. No identification of that index with an interaction required by heterotic string theory is assumed.

## The two invariants

In the Euclidean Cartan coordinates $X_j$ of one block use the [power sums](../top.md#the-sextic) $p_k$ of the eight coordinates. The quadratic $a=p_2$ agrees with half the kinetic form. Permutations and even sign reversals leave just six candidates at degree eight,
$$
              p_8,\quad p_6p_2,\quad p_4^2,\quad p_4p_2^2,\quad
              p_2^4,\quad X_1\cdots X_8.
$$
Indeed all exponents must have equal parity. Reflection in the positive half-root subtracts one fourth of the coordinate sum from each coordinate. On vectors with $1,2,3,5$ initial ones and all other entries zero, the first four columns, reflected minus original, have determinant
$$
 \det\begin{pmatrix}
 -7371/8192&-105/128&-903/1024&-21/32\\
 -63/32&-15/4&-15/4&-6\\
 -20475/8192&-405/64&-6615/1024&-405/32\\
 105525/8192&4125/128&29625/1024&1875/32
 \end{pmatrix}=-\frac{1913625}{262144}.
$$
This leaves at most two invariants. The adjoint octic $P_8$ and $a^4$ are independent. The difference under one coordinate reversal has $X_1\cdots X_8$ coefficient $2\cdot 8!\,128/2^8=8!$ for $P_8$ and zero for $a^4$. Restriction to the Cartan is injective by density. Through degree six the only invariants are powers of $a$ by [the lower reflection tests](../top.md#the-sextic). This also proves the decomposition on the pair.

The [spinor product](../../heterotic/spin.md) gives $\Delta$ for that same coefficient in the difference of a single block theta function, where $\Delta=q\prod_{m\ge1}(1-q^m)^{24}$. The neutral block gives $E_4$. Dividing by $\Delta$ leaves $E_4$ in the difference of $Z$. Consequently the two adjoint coefficients of $8![Z]_8$ are both $E_4$. The obstruction now follows from [the two graph contributions](insertion.md#the-iterated-contribution).

## The part that extends

For the radial coefficients let $D=q\,d/dq$. For a charge $w$ on the shell $(w,w)=2n$, the spherical average over Cartan directions of $(w,X)^{2j}$ is
$$
        \frac{1\cdot3\cdots(2j-1)}{8\cdot10\cdots(8+2j-2)}(2n a)^j .
$$
This follows by integrating a standard eight-dimensional Gaussian first along $w$ and then in polar coordinates. The numerator is its one-dimensional moment and the denominator its radius moment. For $j=1,2,3,4$ the multipliers of $(na)^j$ are $1/4,3/20,1/8,1/8$. The average of $P_8$ is $240a^4/8=30a^4$.

With $\Theta$ the single-block theta function, the unflavoured shell counts give $E_4$. The lower invariants and the reflected coefficient fix all terms,
$$
 \begin{aligned}
  2![\Theta]_2 &= a\,D E_4/4, &
  4![\Theta]_4 &= 3a^2 D^2 E_4/20,\\
  6![\Theta]_6 &= a^3 D^3 E_4/8, &
  8![\Theta]_8 &= \Delta(P_8-30a^4)+a^4D^4 E_4/8.
 \end{aligned}
$$
Multiplying the two blocks and removing the primitive traces gives
$$
 \begin{aligned}
 8![Z]_8-E_4\big(P_8(X_1)+P_8(X_2)\big)
  ={}&\left(\frac{E_4D^4 E_4}{8\Delta}-30E_4\right)(a_1^4+a_2^4)\\
   &+\frac{7(D E_4)(D^3 E_4)}{8\Delta}(a_1a_2^3+a_1^3a_2)\\
   &+\frac{63(D^2 E_4)^2}{40\Delta}a_1^2a_2^2 .
 \end{aligned}
$$
Here $X_1,X_2$ label the two whole block arguments and $a_1,a_2$ their quadratics. Each remaining coefficient extends by [marked variation](../descent.md#an-explicit-primitive). At $q^0$ the entire remainder vanishes. At $q^1$ it is
$$
        5040(a_1^4+a_2^4)+50400(a_1a_2^3+a_1^3a_2)+90720a_1^2a_2^2 .
$$
The mixed terms are exactly the previously chosen virtual adjoint tensor product since $28\cdot60\cdot30=50400$ and $70\cdot36^2=90720$. Its two [ten-wave readings](waves.md) are $50,36$. Higher Fourier levels distinguish the relative coefficients of the two mixed terms.

[Direct lattice check](index.py) and [results](index.log). The shell sums test 700 one-block and 1400 paired moments, including the polar coefficient and every level through $q^{12}$.
