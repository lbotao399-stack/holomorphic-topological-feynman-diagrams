# The two screenings of a fractional Miura product

Use the [line normalization and screening convention](screening.md). With $c,\kappa\ne0$, choose one incoming charge $c$ and let $c'=-\kappa/c$ be the other. Set
$$
 C=\frac{c}{\kappa},\qquad a=\frac{c^2}{\kappa}-1,\qquad
 \frac{a}{C}=c-\frac{\kappa}{c}=d .
$$
In increasing sheet order take the product of the operators
$$
 :\!\exp(-C\varphi_j)\,\partial^a\exp(C\varphi_j)\!:\, .
$$
Every coefficient of $\partial^{Q_5a-n}$ for integers $n\ge0$ is killed by both screening residues for every simple root. The argument includes negative, integral and nonintegral orders. At $a=0$ each factor is the identity.

For $c=-2\lambda_0 y$, one has $a=(-x-y)/x$ and $C\varphi_j=-y\varphi_j^{(3)}$, with $\varphi_j^{(3)}=(2\pi i)^2\varphi_j/(bxy)$. This is the factor of [Gaiotto–Rapčák (3.20), (3.26)–(3.28)](https://arxiv.org/abs/2012.04118v1) after permuting $(\epsilon_1,\epsilon_2,\epsilon_3)$ there to $(-x-y,y,x)$ and removing the common scalar from $(x\partial)^a$. Exchanging $x,y$ gives the other transverse choice.

## Wick substitution

Use ordinary multiplication of the elementary fields inside a common Wick ordering. The sheets are distinct. For any exponent $h$ the product rule is
$$
 \partial^h f=
 \sum_{\substack{k\ge0\\\text{Leibniz orders}}}
 \binom hk (\partial^k f)\,\partial^{h-k}.
$$
All products at a fixed drop $n$ in order are finite. For the adjacent pair $i,i+1$ let $H(z)=\exp(C(\varphi_i-\varphi_{i+1})(z))$ inside this Wick ordering. Write $t=w-z$, $r=q/c$ and $s=cq/\kappa$ for the testing charge $q$. Contractions of $V_q(w)$ shift $C J_i$ by $-s/t$ and $C J_{i+1}$ by $s/t$. They therefore shift the two potentials $C\varphi_j$ by $s\log t,-s\log t$. The logarithms cancel after differentiation. The pair, with regular outside multipliers $\exp(-C\varphi_i)$ and $\exp(C\varphi_{i+1})$ omitted, gives
$$
 H(w)^r\,t^{-s}\partial^a t^{2s}H(z)\partial^a t^{-s}.
$$
The rightmost $t^{-s}$ is a multiplication operator. Derivatives are taken at fixed $w$. The residue commutes with $\partial_z$ since the derivative in $t$ has zero residue. Consequently a zero residue of this middle operator suffices even with the outside multipliers, all other sheets and all their Leibniz derivatives.

## The charge $c'$

Here $s=-1$, $r=-1/(a+1)$. The identities $t\partial^a=\partial^a t+a\partial^{a-1}$ and $\partial^a t=t\partial^a-a\partial^{a-1}$ give exactly
$$
 \begin{aligned}
 t\partial^a t^{-2}H\partial^a t
 &=\partial^a H\partial^a
   +a\partial^{a-1}\left(\frac{H}{t}\partial-\partial\frac{H}{t}
     -\frac{aH}{t^2}\right)\partial^{a-1}\\
 &=\partial^a H\partial^a
   -a\partial^{a-1}\left(\frac{H'}{t}
                   +\frac{(a+1)H}{t^2}\right)\partial^{a-1}.
 \end{aligned}
$$
A prime denotes the line derivative of a coefficient. Multiplying by $H(w)^r$ and taking the residue gives
$$
 -a\partial^{a-1}\big[(1+(a+1)r)\,H^r H'\big]\partial^{a-1}=0 .
$$

## The charge $c$

Now $s=a+1$, $r=1$. At fixed $n$ the residue coefficient is polynomial in $a$, holding $C$ fixed. Indeed differentiating any $t^\gamma$ contributes falling factorials of $\gamma$ and the three undifferentiated powers cancel. Only the first $n$ Taylor coefficients of $H(w)$ can enter. It therefore suffices to prove the identity at $a=-p-1$ for every positive integer $p$. These are polynomial tests and require no choice of physical chamber.

At such an order use the formal integral kernel of $\partial^{-p-1}$ from a right endpoint $v$ to a left endpoint $z$,
$$
 \frac{(z-v)^p}{p!}.
$$
This rule for negative powers is faithful. For a right multiplier $f(v)$ its Taylor expansion at $z$ gives coefficients
$$
 \frac{(-1)^k}{p!\,k!}
 =\frac{\binom{-p-1}{k}}{(p+k)!}
$$
of $(z-v)^{p+k}f^{(k)}(z)$. Composing two kernels integrates the product over the intervening point, by the integer beta integral. Thus the rule realizes exactly the formal Leibniz product. Distinct right-ordered powers $\partial^{-2p-2-n}$ give distinct powers $(z-v)^{2p+1+n}/(2p+1+n)!$.

With $f(h)=(z-h)^p(h-v)^p H(h)$, the kernel of the screened middle operator is
$$
 \frac{(-1)^p}{(p!)^2}
 \int_v^z \frac{f(l)f(w)}{(w-l)^{2p}}\,dl .
$$
The sign comes from $(w-z)^p=(-1)^p(z-w)^p$. Expand in $l-z$ before taking the residue in $w-z$. The binomial formula gives
$$
 \operatorname{Res}_{w=z}\frac{f(w)}{(w-l)^{2p}}
 =\sum_{\substack{k\ge0\\\text{Taylor orders}}}
 \binom{2p+k-1}{k}
 \frac{f^{(2p+k-1)}(z)}{(2p+k-1)!}(l-z)^k
 =\frac{f^{(2p-1)}(l)}{(2p-1)!}.
$$
Here the derivative acts on the argument of $f$, holding its two endpoints fixed. The equality is coefficientwise in $z-v$ after integration. Integrate by parts $2p-1$ times. Every endpoint product has derivative orders summing to $2p-2$, hence at least one below $p$ and zero there. Therefore
$$
 \int_v^z f(l)f^{(2p-1)}(l)\,dl
 =-\int_v^z f^{(2p-1)}(l)f(l)\,dl=0.
$$
Faithfulness and polynomiality prove the result at every order. No assertion about products of multiple charged contours is needed.

## Independent coefficient checks

For arbitrary testing charge $q$ the coefficient of $\partial^{2a-2}$ has residue
$$
 a s\big(1+r(a-s)\big)C:(J_i-J_{i+1})V_q: .
$$
Indeed both second derivatives carry the common coefficient $\binom a2$, and their additional ordered contribution is $a^2 C\partial J_{i+1}$. The mixed current product carries $a^2 C^2$. Together the substitutions give the simple pole $as C(J_i-J_{i+1})$ and double pole $as(a-s)$ before Taylor expansion. Thus for $Q_5\ge2$ with $a\ne0$ and $q\ne0$ the only possible screening charges are the two displayed ones, since
$$
 1+r(a-s)=(1-r)(1+(a+1)r).
$$
For a longer product this coefficient is unchanged in the residue since the first two terms of the adjacent symbol, the leading power and its first correction, already have zero residue for all $q$.

[Direct Wick expansion](fractional.py) differentiates the factors separately before composition. For the plain exponential derivatives use the product rule on $\partial^{k-1}[(\partial F)e^F]$ for $F=C\varphi_j$, then differentiate the resulting polynomial for each left factor's Leibniz term. Replace the order-$k$ derivative $F^{(k)}$ by its scalar test jet minus $s(k-1)!/t^k$ on the first sheet and plus on the second. [The replay](fractional.log) checks 338 residues through drop twelve with 1,460 nonzero pole contributions. All 24 reverse-charge controls at nonzero order fail at drop two.

Run `python3 -IB fractional.py | cmp - fractional.log`. Independent AI calculation by Codex `m5_sign_audit`, 2026-12-20.
