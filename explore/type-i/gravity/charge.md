# Charge factorization from the constrained wheels

In odd holomorphic dimension $d\ge3$, use the same wheel rule with $d+1$ vertices. Take the orthogonal defining bundle of rank $N$ with curvature argument $X$ and the holomorphic tangent representation $T$ with argument $R$ of trace zero. The closed internal species are divergence-free polyvectors of odd ranks $1,3,\ldots,d-2$ with the standard Lie action of the vector field and the primary divergence pairing. This computation concerns the hexagons for $d=5$ and their $(d+1)$-gon analogues with only gauge and vector inputs. No extra matter is included. In this file $d$ is the complex dimension.

Use ordinary Chern roots $x_1,\ldots,x_d$ of $R$ with their sum zero. The [cycle integral](README.md#integrating-the-currents) at length $m\ge2$ equals $-B_m/m!$, with $B_m$ the Bernoulli numbers in $z/(e^z-1)$. For example the kernel for one step is $1/2-t$ on the open unit interval. Repeated circle convolution takes the primitive with mean zero. This gives $-B_m(t)/m!$ with the Bernoulli polynomials. A permutation with $j_m$ cycles of each length has divisor $\prod_m m^{j_m}j_m!$ in the labelled exponential series. Thus the scalar moment series divided by the factorial of its arity is
$$
 \exp\left(-\sum_{\substack{m\ge2\\\mathrm{cycle\ lengths}}}
           \frac{B_m\operatorname{tr}R^m}{m\,m!}\right)
 =\prod_{\substack{i=1,\ldots,d\\\mathrm{tangent\ roots}}}
       \frac{x_i}{2\sinh(x_i/2)}
 =\operatorname{Td}(T).
$$
The heat integral itself supplies this Todd factor. The expression on the right is also the Dirac genus on the underlying real bundle, evaluated on these roots.

## Odd internal ranks

At an insertion of a vector $v$ of momentum $p$, put $R_v=v\otimes p$. For arity $r$ of a polyvector let $\rho_r(R_v)$ be the induced infinitesimal linear action on $\Lambda^r T$. It is exterior multiplication by $v$ after contraction by $p$. With $y'=y+p$ and $\alpha=y(v)=y'(v)$, the closed current map on $\ker\iota_y$ is the restriction of $\alpha\,1-\rho_r(R_v)$. Indeed it is the divergence of $v$ wedged into the input. On the full exterior powers,
$$
 \iota_{y'}(\alpha\,1-\rho_r(R_v))
      =(\alpha\,1-\rho_{r-1}(R_v))\iota_y .
$$
For nonzero $y$ the quotient by the kernel is the kernel one rank lower. Taking a cyclic trace therefore subtracts the lower constrained trace at every step. The unconstrained trace gives the ordinary exterior-power character times the scalar moment series. This follows by expanding the product. The scalar factors integrate independently of the order of the remaining explicit matrices. The latter have symmetric order and only an even number of them survives in even total degree. This removes the minus in front of $\rho_r$. Continuation gives the same formula at degenerate currents. [Matrix replay](closed.log).

Let $V$ be the defining gauge representation. Write $[\,]_{d+1}$ for homogeneous degree $d+1$ in Chern roots. With the same half for an unoriented wheel, the reduced characteristic coefficient is
$$
 \frac12\left[\operatorname{Td}(T)\left(
 \operatorname{ch}(\Lambda^2 V)+
 \sum_{\substack{1\le r\le d-2\\r\ \mathrm{odd\ ranks}}}
 \sum_{\substack{0\le j\le r\\\mathrm{exterior\ ranks}}}
        (-1)^{r-j}\operatorname{ch}(\Lambda^j T)
 \right)\right]_{d+1}.
$$
For $d=5$ the two constrained terms give the same degree-six contribution, reproducing the single rank-one loop. The coefficient here includes division by $(d+1)!$ and omits the common heat unit.

## Completing the square

To evaluate the alternating sum put
$$
 P(z)=\prod_{\substack{i=1,\ldots,d\\\mathrm{tangent\ roots}}}(1+z e^{x_i}),
 \qquad \theta=z\frac{d}{dz}.
$$
The polynomial quotient $(P(z)-P(-1))/(1+z)$ has the constrained characters as its coefficients through degree $d-1$. Its odd coefficient sum is
$$
              \frac{P(1)-P(-1)}4-\frac{P'(-1)}2 .
$$
In fact $\operatorname{Td}(T)P(-1)=-\prod_i x_i$. The logarithmic derivative at $-1$ satisfies
$$
 \frac{(\theta P)(-1)}{P(-1)}
     =\frac d2+\frac12\sum_{\substack{i=1,\ldots,d\\\mathrm{tangent\ roots}}}
                           \coth(x_i/2).
$$
Its term of degree one is $\sum_{\substack{i=1,\ldots,d\\\mathrm{tangent\ roots}}}x_i/12=0$. These Laurent identities are used after multiplication by the product of all roots. Only $P(1)/4$ contributes in degree $d+1$.

Write $\operatorname{Td}(R/2)$ for evaluation at the halved tangent roots. Direct multiplication gives
$$
 \begin{aligned}
 \operatorname{ch}(\Lambda^2 V)
   &=\tfrac12\big((\operatorname{tr}e^X)^2-\operatorname{tr}e^{2X}\big),\\
 [\operatorname{Td}(T)\operatorname{tr}e^{2X}]_{d+1}
   &=2^{d+1}[\operatorname{Td}(R/2)\operatorname{tr}e^X]_{d+1},\\
 \frac{\operatorname{Td}(R/2)^2}{\operatorname{Td}(T)}
   &=\prod_{\substack{i=1,\ldots,d\\\mathrm{tangent\ roots}}}
         \frac{x_i/4}{\tanh(x_i/4)}=L(R/4),\\
 [\operatorname{Td}(T)P(1)]_{d+1}
   &=2^{2d+1}[L(R/4)]_{d+1}.
 \end{aligned}
$$
Here $L$ is the Hirzebruch genus. The last equality uses $x\coth(x/2)$ for each root and doubles all roots in the homogeneous term. Substitution gives
$$
 \boxed{\displaystyle
    \frac14\left[
       \left(\sqrt{\operatorname{Td}(T)}\,\operatorname{tr}e^X
                  -2^d\sqrt{L(R/4)}\right)^2
             \right]_{d+1}.}
$$
The two square roots have constant term one. The zeroth charge is $N-2^d$. The coefficient of the single defining gauge trace at degree $d+1$ is $(N-2^d)/(2(d+1)!)$.

## Fivefold

At $d=5$ these are precisely the D9 and O9 charge factors of [Morales–Scrucca–Serone, (1.1), (1.3), (5.6)–(5.12)](https://arxiv.org/pdf/hep-th/9812071#page=18). The trace on the real tangent bundle at even powers is twice the holomorphic trace. At $N=32$ the degree-two and degree-four components of the charge inside the square are
$$
 \begin{aligned}
 &\tfrac12\operatorname{tr}X^2-\operatorname{tr}R^2,\\
 &\tfrac1{24}\operatorname{tr}X^4
 -\tfrac1{96}\operatorname{tr}X^2\operatorname{tr}R^2
 +\tfrac1{96}\operatorname{tr}R^4+\tfrac1{192}(\operatorname{tr}R^2)^2 .
 \end{aligned}
$$
Their product times $6!/2$ is the [polarized result](README.md). This compares characteristic polynomials with the curvature and heat factors separated. It does not compute an untwisted string amplitude.

[charge.py](charge.py) evaluates the scalar convolutions by integration and the constrained characters by Newton recursion. In dimensions $3,5,7,9,11$ it checks the formula in power sums with the rank-$d$ relation $e_{d+1}=0$ for the elementary symmetric polynomial. [Replay](charge.log).
