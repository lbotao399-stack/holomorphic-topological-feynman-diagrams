# Integrated response of composite multi-terminal stars

At $T=0$, a collection of source-free three-leg stars and direct edges on any set of terminals admits an exact local integral for every finite word in the original currents. Stars may use overlapping triples. Multiple stars and direct edges may use the same terminal pair. The exterior graph, its sources and its differential forms can be retained as parameters. The [evaluator](fibres.py) gives each coefficient of the integrated form on arbitrary ordered exterior tangent vectors.

## Conductance fractions

For one star of arm conductances $g_i,g_j,g_k>0$, the eliminated central potential is the conductance-weighted mean of its three terminal potentials. Substitution gives a private triangle with conductances
$$
c_{ij}=\frac{g_i g_j}{g_i+g_j+g_k},\qquad
g_i=c_{ij}+c_{ik}+\frac{c_{ij}c_{ik}}{c_{jk}} .
$$
The other two inverse formulas are obtained by cycling the terminals. This is a bijection of positive orthants. A direct edge contributes its own conductance to its terminal pair. For each pair let $c_{ij}^{(s)}$ be the conductance supplied by occurrence $s$. Then
$$
c_{ij}=\sum_{\substack{s\\\mathrm{occurrences\ of}\ ij}}c_{ij}^{(s)},
\qquad x_{ij}^{(s)}=c_{ij}^{(s)}/c_{ij}.
$$
At fixed $c_{ij}$, the shares are an open unit simplex for each pair, independently. In each simplex eliminate its last share using their sum one. For the exterior solution, denote the oriented pair current in holomorphic component $\mu$ by $Y_{ij}^{\mu}=c_{ij}(\phi_i^\mu-\phi_j^\mu)$, where $\phi_i^\mu$ is the terminal potential. Thus $Y_{ji}^\mu=-Y_{ij}^\mu$. At a star on $i,j,k$, the original current from $i$ into its centre is
$$
y_{i s}^\mu=x_{ij}^{(s)}Y_{ij}^\mu+x_{ik}^{(s)}Y_{ik}^\mu .
$$
The current of a direct branch $i\to j$ is $x_{ij}^{(s)}Y_{ij}^\mu$. Exterior currents and potentials are independent of the shares.

## Local integration

The holomorphic density is the signed exterior product of the differentials of the original chord currents. Take any ordered selection of internal current differentials from that product. In each row insert the preceding linear expression and differentiate it, keeping both $Y\,dx$ and $x\,dY$. The columns of the determinant are the independent shares in order followed by the specified exterior tangent vectors. Multiply by the requested current word. For a pair with $m$ independent shares, integrate every monomial by
$$
\int_{\Delta^m}\prod_{h=1}^{m}x_h^{p_h}\,d^mx
=\frac{\prod_{h=1}^{m}p_h!}{(m+\sum_{\substack{1\le h\le m\\\mathrm{simplex\ coordinates}}}p_h)!}.
$$
Iterating the elementary beta integral proves this identity. Multiplying one factor per terminal pair integrates the entire fibre. Pullback commutes with exterior differentiation and the move above is a positive bijection, so this calculation gives the original current form with the indicated fibre-first orientation. The global projective sign is the sign of the original resistance chart times the [chord orientation](../../../code/htk/CONVENTIONS.md). Moving any exterior differentials to the end contributes their ordinary permutation sign. The formula also covers zero-dimensional fibres and repeated current factors.

The result is a polynomial differential form in the effective pair currents. It can therefore be substituted into another such reduction. Subject to absolute integrability of the final graph, successive local integrations give the same result as the product integration by Fubini's theorem. The Gaussian contacts at $T=1$ require their own calculation. [Three-terminal prism with contacts](../integrated-topological-locality/README.md)

## Three-loop kernel with all original edges

Take two stars on $0,1,2$, centred at $3,4$, and a direct edge $0\to1$. In the [archived edge order](integrals.json), let the sources at $0,1$ be $\lambda_0,\lambda_1$, at $2$ their negative sum, and at each centre zero. Give the aggregate triangle resistances $1-u-v,u,v$ on $01,02,12$. Its total $01$ current is $X=u\lambda_0-v\lambda_1$ by the three vertex and loop equations. For $0<w<1$ the direct edge carries $(1-w)X$. The pair currents entering the two-star subnetwork are therefore
$$
Y_{01}=wX,\qquad Y_{02}=\lambda_0-X,\qquad Y_{12}=\lambda_1+X .
$$
If $a,b,c$ are the first star's shares on pairs $01,02,12$, its first two arms carry $aY_{01}+bY_{02}$ and $-aY_{01}+cY_{12}$. Together with the direct current these arms are the three original chord currents. The complete six-variable integration consists of the local cube in $a,b,c$, the triangle in $u,v$, and the interval in $w$.

The bare value vanishes. Exchanging the two stars transposes three pairs of edges, which reverses the kernel orientation in two holomorphic dimensions. For the positive first moment of the arm $0\to3$, the exact result is
$$
\int D_\Gamma y_{0\,3}^{\mu}\,\Omega
=-\det(\lambda_0,\lambda_1)^3
\left(\frac{\lambda_0^\mu}{2880}+\frac{\lambda_1^\mu}{4320}\right).
$$
The determinant is taken in the ordered holomorphic coordinates. A linear change of the two unit sources acts on each chord-area form by its determinant and on each inserted current by the same linear map. Polynomiality includes dependent sources. In the unit frame all **14 first components** and **105 symmetric second components** are stored. At $\lambda_0=(3/2,-2),\lambda_1=(1,5/3)$ an independent seven-edge scalar-period calculation gives $-351/5120$ for the first component on $0\to3$, and $171/10240$ for the product of the second component on $2\to4$ and the first on $0\to3$. [Exact coefficients](integrals.json)

A separate four-terminal test uses stars on $0,1,2$ and $0,2,3$, and a direct branch $2\to0$. Three occurrences of pair $02$ give a two-dimensional simplex. Evaluation of a three-form with two current insertions gives $-5913/16$. Solving the two original star-centre equations at 25 rational quadrature nodes reproduces this value, including the derivatives of the terminal potentials and the simplex Jacobian. The integrand in the two interval coordinates has degree at most four in each, within the checked degree-five rule.

From the repository root, with Python, python-flint, NetworkX, NumPy and SymPy, run

```sh
python3 explore/circuit-general/multi-terminal-fibres/verify.py
```
