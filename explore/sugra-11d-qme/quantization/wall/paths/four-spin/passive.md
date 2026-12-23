# The remaining passive types through four vectors

Let $W$ be a spatially graded coefficient of the point transport complex, with polynomial $GL_5$ types in each degree. The [gauge cohomology of the bundle](descent.md#the-section-of-the-gauge-cohomology-sheaf) is one such coefficient at each fixed gauge degree. Nonlinear transport lowers the spatial degree, so on the associated graded only the linear fields act. Let $E$ be the space of spatial derivatives and $S_\mu E$ a summand. At determinant nine use the complementary weight
$$
       \lambda=(9-\mu_5,\ldots,9-\mu_1),\qquad e=|\lambda|=45-|\mu|,
$$
where the size of a signed weight is the sum of its entries. Relative to $\mathfrak{sl}_5$, in degrees $h=2,3,4$ **the only passive cohomology is at $e=h$**. This holds for every such coefficient regardless of how many current jets it contains.

## Removing higher vector orders

The weight $e$ is the sum of the Taylor orders minus the number of nonlinear fields. Thus $e\ge h$, with equality precisely on quadratics. We first prove vanishing for $e>h$. A cochain requires at most $h$ positive entries of $\lambda$, negative entries of total absolute size at most $h$ and $\lambda_1\le9$. The first two bounds follow from the momentum and polarization factors of the [point test](../../compatibility.md#reducing-to-a-point).

For $h=2$ there is no double quadratic value. Extract all five rows of $\mu$ as passive symmetric powers by horizontal Pieri. In the single restriction one ordinary vector and five passive momenta remain. Freeze one passive row at its given degree, taking the vector as row five of the [ordered single test](../seven-transport/#removing-the-single-contraction). The active order is at least three, so the spectator fifth weight is at least two. It is at most nine since the frozen row contributes only lower indices. The leading test gives the action on an array of active order at least four. In the pole calculation of that test only the active row contributes, yielding $c_5^2 p_5$ on the rank-four determinant divisor. Here $p_5$ is the active momentum and the $c_j$ give the relation on the five rows. This covector is generically nonzero. The incidence variety of one active momentum with its polarization times four free covectors is normal, and zero momentum has codimension at least four. Thus the primitive extends polynomially. Keep the passive degrees and project to $S_\mu E$. Its differential reproduces the single restriction since it vanishes on quadratic fields. Generation removes the rest.

For $h=3,4$, [extract passive rows](transport.md#the-passive-coefficient) until there are five or six momentum rows. The corresponding tests apply at $\lambda_h\ge2$ or $\lambda_{h-1}\ge3$ respectively. The triple qualification at $h=3$ follows from $e>3$.

At $h=4$ and $\lambda_2\ge5$ extract three passive rows, giving seven rows and effective exponent $n=\lambda_2$. Four quadratics are absent. The triple restriction leaves a single active vector of order at least three, with three passive momenta. Use a completing row and apply the [leading triple test](../spin-ten/transport.md#fewer-than-five-independent-rows) on the active vector. Its ordinary weight is between five and nine. An incoming array on two quadratics has at most four lower labels in the missing direction, fewer than $n$. Thus only the term factoring through the alternating bracket sum can occur. As in the [ordered bracket argument](../spin-ten/transport.md#six-rows), subtract these terms on the chart at successive leading weights. They preserve the compatibility equation on the bracket kernel, and membership in the bracket image holds polynomially by density. Choose an equivariant section on the inserted arguments. In the resulting cubic and quadratic primitive the ordinary vector order $l$ satisfies $5+l\ge2n$ since fixing that slot leaves three momentum strips. It is at least five, so the primitive extends without overlap and removes the triple restriction. The [double and single tests with seven rows](seven.md#seven-momentum-rows) apply unchanged. For the double restriction there are two active and three passive rows. For the single restriction freeze one passive row, leaving three active and two passive rows. The active rows are independent on the generic determinant divisor. The pole and constant-field arguments therefore still apply.

## The remaining exact ranks

The [enumeration](passive.py) uses all signed weights in the above bounds with $e>h$ and
$$
                  \lambda_h\le1,\quad \lambda_{h-1}\le2,
           \qquad \lambda_2\le4\ \text{if }h=4 .
$$
At each weight take the dimension of the middle cochain multiplicity by the [Weyl determinant computation](../../compatibility.md#dimension-independent-of-the-differential), independently of both differentials. The [rank sums](passive.log) are
$$
\begin{array}{c|c|r|r|r|r}
 h&\text{negative rows}&\text{weights}&\dim C^h&
    \operatorname{rank}d_{h-1}&\operatorname{rank}d_h\\ \hline
 3&0\text{ through }3&182&4591&218&4373\\
 4&0\text{ through }2&780&458403&14941&443462\\
 4&3,4&36&1611&143&1468
\end{array}
$$
The three-slot test is the [highest polynomial calculation](../spin-three.md#relative-differential) at prime 1009. For four slots with up to two negative rows use the [contraction graphs](../../compatibility.md#highest-polynomials-and-the-vector-bracket) at prime 127, including the independent momentum option with one external coordinate as in the [spinor test](../spin-kernel.md). Each rank is a lower bound. Equality of their sum with the middle dimension is tested separately at every weight.

For the last 36 weights extend the highest polynomial test to four slots and five output arguments. The script changes only the array lengths and the integer encodings of the minors and contractions. The negative rows, reversed and negated, are $(1,1,1,1),(2,1,1)$ or $(1,1,1)$. In four slots use respectively the full trailing polarization minor, the trailing minor on the first three times the last component of the fourth polarization, or the same three-column minor times the contraction of the fourth polarization with the first momentum. In three slots only the three-column minor occurs. Multiply by the leading momentum minors on all semistandard tableaux of the positive part. Retain degree at least two in every momentum and use the same alternating substitutions and first-jet subtractions on each bracket. These are actual highest polynomials, so the rank lower bounds hold without assuming they span.

## The quadratic calculation

Let $Q$ here denote the space of divergence-free quadratic fields and $L_3$ the cubics. In the exterior power $\Lambda^h Q$ write $K_h$ for the kernel of the alternating bracket sum into $L_3\otimes\Lambda^{h-2}Q$. Put $K_1=Q$ and $K_0=\mathbb C$. At $e=h$ there is no outgoing nonlinear cochain. The relative point cohomology on the passive coefficient is the equivariant pairing with $K_h$, since the bracket sum is precisely the incoming differential transposed.

At fixed $e=h\le5$ all smaller nonlinear degrees have just been proved exact, with degree one given by generation. Thus the multiplicity of the required weight in the top cohomology is
$$
        \sum_{j=1}^h (-1)^{h-j}\dim C^j_\lambda .
$$
Here $C^j_\lambda$ counts the highest weight in the $j$-argument calculation. Enumerate the possible weights from the exterior character of the [seventy quadratic fields](pairs.md). The [complete list](passive.log) gives the following numbers of passive spatial types and sums of multiplicities.
$$
\begin{array}{c|r|r|r}
 h&|\mu|&\text{types}&\text{multiplicity}\\ \hline
 2&43&5&5\\
 3&42&19&21\\
 4&41&55&90\\
 5&40&109&283
\end{array}
$$
The last row is only the value at $e=5$. No absence claim at $h=5,e>5$ follows from this table. For absolute cohomology through degree four one must also include the degree-three generator of linear-field cohomology times the relative degree zero or one term. Their passive types are $(9^5)$ and $(10,9,9,9,7)$ respectively.

## Consequence for nonlinear coefficients

At a fixed gauge degree take the invariant relative cochains on $K_h$ with values in $W_{45-h}$, pairing spatial types against the ninth determinant. The first differential between them is the alternating action of a single quadratic field on the coefficient. The bracket part has already been taken on the passive page. Restriction to $K_{h+1}$ is well defined since deleting one inserted quadratic sends $K_{h+1}$ into $Q\otimes K_h$ by the exterior coproduct and the bracket-kernel identity. For $h=2,3$ the resulting homology computes the relative transport group exactly. Indeed a higher differential changes $e$ by at least two while increasing $h$ by one, and both neighboring terms are concentrated at $e=h$ in their respective degrees. At $h=4$ this gives an upper bound because higher outgoing tests can enter $h=5,e>5$. Thus the passive exceptions are precisely where the nonlinear action still needs to be tested. They do not themselves furnish classes of the bundle.

Run
~~~sh
python3 -IB passive.py | cmp - passive.log
~~~
