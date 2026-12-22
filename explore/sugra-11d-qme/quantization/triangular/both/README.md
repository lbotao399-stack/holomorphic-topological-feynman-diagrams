# The fourth-order current with two independent mixed fields

In an arbitrary volume frame use planar coordinates $x$, transverse coordinates $y$ and commuting parameters $\epsilon_i$ with $\epsilon_i^2=0$. Keep the previously fixed tree action and the calibrated third primitive with the simultaneous derivative bounds. On the vector fields
$$
 X=X_{(2)}(x)+X_{(3)}(y)
   +\epsilon_1 f_1(y)Z_1(x)+\epsilon_2 f_2(y)Z_2(x),
$$
take independent transverse functions $f_i$ and independent planar Hamiltonian fields $Z_i$. The ordinary fields are divergence free on their respective blocks. Allow linear combinations of these perturbations. The potential is arbitrary in the five coordinates.

**The single-field-strength component of the fourth-order residual is exact through $\epsilon_1\epsilon_2$ with a field-strength primitive in this restriction.** The statement includes all two-mark polarizations. The primitive is relative to the block linear algebras, allowing the linear shear. The unrestricted five-dimensional equation, including the higher form counts and all ten Ward conditions on a common primitive, remains separate.

First subtract the full differential of an extension of the [zero- and one-mark primitive](../) using the previously obtained bivector. The remainder has at least two marks and is still divergence free. The [symmetric transverse projection](../pair/) treats the component alternating in the Hamiltonians. Here take the complementary component, symmetric in the Hamiltonians and alternating in the functions. The associated differential acts on each mark. Brackets between marked inputs only act on coefficients with fewer marks. Both projections commute with divergence on the two-mark quotient.

## Planar divergence

Use the same notation $A_i$ for the planar cochains of Euler weight $8-i$ with exterior output of degree $i$, now with two symmetric marked Hamiltonians. The mark exchange carries positive sign in the [planar calculation](planar.py). The outgoing ranks are for chains. The two primes are 251 and 1009.

| Weight | First arity | Dimensions | Outgoing ranks |
|---|---:|---|---|
| 6 | 3 | 11,47,62,37,11,1 | 0,11,35,27,10,1 |
| 7 | 2 | 1,24,120,220,177,61,7 | 0,1,23,96,123,54,7 |
| 8 | 2 | 1,13,79,193,193,79,13,1 | 0,1,12,67,125,67,12,1 |

At weight six Euler characteristic gives the single degree-four class. The derivative in the first axis, stacked with the outgoing weight-seven boundary modulo the incoming weight-six boundaries, has rank 24 at degree four. The outgoing rank is at most $24-1=23$, the incoming weight-six rank is 35. Hence the planar curl induces a nonzero map $H^4(A_2)\to H^4(A_1)$. The upper bounds and Euler characteristic now force one class in degrees four and five of $A_1$ and no others.

Write $E=x_1\partial_{x_2}$ and $L=x_2\partial_{x_1}$ acting on all Hamiltonian slots. Let $D_i$ act by differentiation in axis $i$, dropping quadratic results on ordinary Hamiltonians and constants on the marked ones. On charge zero the operation dual to divergence, up to the common scalar factor two, is
$$
 2D_2-D_1E .
$$
Indeed $D_1$ commutes with $L$, $[D_2,L]=D_1$, and $[E,L]$ on a charge-two input is twice the identity. Thus the displayed operator carries lowering images into lowering images. On a singlet it is twice $D_2$, selecting the charge-one component paired with the vector output. The omitted linear actions cancel by invariance as in the [one-mark derivative](../).

The outgoing weight-eight boundary combined with this operator modulo incoming degree-five weight-seven boundaries has rank 68. Its two base ranks are 67 and 123. Thus divergence induces an isomorphism $H^5(A_1)\to H^5(A_0)$, and $A_0$ has one class in each of degrees five and six. In both augmented tests, reducing modulo an incoming image uses the previously fixed rank of that image, so the stacked minor gives a lower bound over the rationals.

Let $D_x$ be the image of planar divergence in $A_0$. Exactness of
$$
 0\longrightarrow A_2\longrightarrow A_1\longrightarrow D_x\longrightarrow0
$$
follows from planar momentum depth with two marked slots. The two isomorphisms just proved imply
$$
 H^j(A_0/D_x)=
 \begin{cases}\mathbb C&j=6,\\0&j\ne6.\end{cases}
$$

## Transverse divergence

For $B_i$ take alternating positive-degree function marks, weight $12-i$, and an exterior output of degree $i$ in the transverse block. Count only ordinary transverse vector slots in $q$. For function degrees $s<t$ use the tensor product. For $s=t$ use the exterior square. Include the exterior covector test before [Weyl alternation](characters.py) at the input determinant character $\det_3^{-4}$. The cochain dimensions and outgoing rank lower bounds are

| Output | First $q$ | Dimensions | Ranks to next degree |
|---|---:|---|---|
| $B_0$ | 2 | 35,352,1346,2444,2316,1174,311 | 34,318,1028,1414,901,273 |
| $B_1$ | 3 | 637,1876,2608,1848,667 | 556,1319,1287,561 |

Consequently $H^4(B_0)=H^7(B_0)=H^6(B_1)=0$. To evaluate the divergence of a current on the divided powers of the [one-mark calculation](../), lower one Taylor order by one and use its momentum in the covector test. Sum over every ordinary slot and both functions. Drop ordinary orders below two and function orders below one. The coefficient is one because the waves use divided powers. Sort each group of slots with its exterior sign. The [matrix replay](transverse.cpp) checks the successive differentials and commutation with divergence at 127 and 257, using the two arithmetic methods of the [single-mark replay](../). The joint rank at degree five is
$$
 B_1^5\oplus B_0^4\longrightarrow B_0^5\oplus B_1^6,
 \qquad (C,H)\longmapsto(\operatorname{div}_y C+dH,dC),
 \qquad \operatorname{rank}\ge2317 ,
$$
where $d$ is the transverse cochain differential. Its kernel has dimension at most $2608+1346-2317=1637$. Current boundaries lifted with their compensating scalar terms give dimension at least 1319 after projection to $C$. In the kernel of this projection the scalar boundaries give at least 318 more. Since $1637=1319+318$, the induced map $H^5(B_1)\to H^5(B_0)$ is injective.

Let $D_y$ be the image of transverse divergence in $B_0$. In ordinary degrees two through four the independent-slot Koszul argument gives the quotient dimension by the alternating sum of exterior-output dimensions. There are two function slots besides the ordinary ones.

| $q$ | Exterior degrees $0,1,2,3$ | Quotient | Divergence rank | Rank with scalar boundaries |
|---|---|---:|---:|---:|
| 2 | 35,84,71,21 | 1 | 34 | |
| 3 | 352,637,391,80 | 26 | 326 | 327 |
| 4 | 1346,1876,863,126 | 207 | 1139 | 1164 |

Thus $H^3(B_0/D_y)=0$ since $26-(327-326)-(1164-1139)=0$.

## Imposing divergence before taking the primitive

Write $C=(A_1\otimes B_0)\oplus(A_0\otimes B_1)$ for the currents, $S=A_0\otimes B_0$ for scalars and $D\subset S$ for the image of divergence. All tensor products use the total cochain degree.

* The only surviving degree-ten summand of $S$ is $H^5(A_0)\otimes H^5(B_0)$. Planar divergence makes $H^{10}(C)\to H^{10}(S)$ onto.
* At degree eleven the possible current terms are $H^5(A_1)\otimes H^6(B_0)$ and $H^6(A_0)\otimes H^5(B_1)$. Their divergences are injective into distinct planar degrees. Hence $H^{11}(C)\to H^{11}(S)$ is injective.
* The quotient $S/D$ is $(A_0/D_x)\otimes(B_0/D_y)$. Its degree-nine cohomology vanishes by the two quotient calculations. Therefore $H^{10}(D)\to H^{10}(S)$ is injective.

It follows that $H^{10}(C)\to H^{10}(D)$ is onto and $H^{11}(C)\to H^{11}(D)$ is injective. The long exact sequence for $C\to D$ gives
$$
 H^{11}(\ker\operatorname{div})=0.
$$
The [bivector lift](../#returning-to-field-strengths) commutes with projection to the required slot symmetries by averaging. This gives a field-strength primitive for the complementary projection and therefore for arbitrary pairs.

Run the adjacent replay script with Python 3 and Clang C++17 and compare its output with [the log](verify.log).
