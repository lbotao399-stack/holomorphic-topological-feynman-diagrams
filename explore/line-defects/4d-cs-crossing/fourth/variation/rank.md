# Exactly two rank drops at fourth order

Use the [quantum straight-line answer](README.md) for $0<x=\theta/\pi<1$, rank $N\ge2$ and nonzero spectral separation. This result concerns the coefficient $z^4[\hbar^4]R$ alone. Write $p$ for its exchange coefficient and $a$ for its identity coefficient. On symmetric tensors the eigenvalue is $a+p$ with multiplicity $N(N+1)/2$. On alternating tensors the eigenvalue is $a-p$ with multiplicity $N(N-1)/2$. This follows by interchanging the two factors.

**Theorem.** Each of $p,a,a+p,a-p$ has exactly one zero in the open interval. The four zeros are distinct. In increasing order the vanishing quantities are

| Rank | First | Second | Third | Fourth |
|---|---|---|---|---|
| $2$ | $a+p$ | $p$ at $1/2$ | $a-p$ | $a$ |
| $N\ge3$ | $a$ | $a-p$ | $p$ | $a+p$ |

Thus the matrix has full rank $N^2$ except at two angles. In increasing angular order the exceptional ranks are $1,3$ at $N=2$ and $N(N+1)/2,N(N-1)/2$ at $N\ge3$. Its determinant has the exact factorization
$$
 (a+p)^{N(N+1)/2}(a-p)^{N(N-1)/2}.
$$
Both eigenvalue zeros are simple, so these exponents are exactly the vanishing orders.

**Proof.** Substitute $x=t/(1+t)$ and multiply all four polynomials by $24N^4(1+t)^3$. The table gives the signs of their four coefficients in increasing powers of $t$.

| Polynomial | $N=2$ | $N\ge3$ |
|---|---|---|
| $p$ | $-,-,+,+$ | $-,+,+,+$ |
| $a$ | $+,-,-,-$ | $+,-,-,-$ |
| $a+p$ | $-,-,-,+$ | $-,-,-,+$ |
| $a-p$ | $+,+,-,-$ | $+,-,-,-$ |

The [finite expansions](rank.json) record the integer coefficient at rank two and all integer coefficients in powers of $N-3$ for each position. In every latter list the constant has the indicated sign and every other nonzero entry has the same sign. Descartes' rule of signs bounds the number of positive zeros by one including multiplicity, and the two endpoint signs force existence.

At $N=2$, $p(1/2)=0$ and $a(1/2)=3/128$. The sign table puts the symmetric zero before $1/2$ and the alternating zero between $1/2$ and the identity zero. At $N\ge3$ both entries are negative at $1/N$. In fact, in ascending powers of $N-3$ the coefficients of $24N^4p(1/N)$ and $24N^4a(1/N)$ are respectively
$$
 (-39,-166,-234,-142,-39,-4),\qquad
 (-251,-675,-656,-303,-68,-6).
$$
Hence the identity zero precedes $1/N$ and the exchange zero follows it. At those two zeros $a-p$ has opposite signs, positive then negative. The value of $a+p$ at the exchange zero is still negative. This proves the remaining order and the rank statements.

[Exact polynomial calculation](rank.py)

~~~sh
python -B rank.py | cmp - rank.json
~~~
