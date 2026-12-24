
# Full definite four-terminal fan: physical GKZ system and certified positive series

This is a direct parametric representation of the **full Euclidean definite integral** of the four-terminal mixed fan, not an integration restricted to its analytically continued cut. It supplies a reproducible finite differential system, exact solution data, and computable analytic error bars. It does not claim a minimal scalar ordinary differential equation after restricting to a one-variable pin path, or a finite elliptic period evaluation.

Keep the mixed graph with direct edges \(xA,yA\), one two-edge path to \(r\), two to \(z_4\), all real/topological pins zero. Set \((p_0,p_1,p_2,p_3)=(p,q,s,t)\) and \(\alpha=(3/2,3/2,1/2,1)\); all finite source Taylor moments increase the entries of \(\alpha\) by nonnegative integers. Let \(\mathfrak a_{ij}=|z_i-z_j|^2\), \(i<j\), and
\[
Q_{\mathfrak a}(p)=\sum_{i<j}\mathfrak a_{ij} p_ip_j,\qquad
J(\mathfrak a)=\int_{\Delta_3}\frac{\prod p_i^{\alpha_i-1}}{Q_{\mathfrak a}(p)}\,dp .
\]
The actual leading coefficient \([\lambda_1\lambda_2\lambda_3]\mathcal A\) is \(-3\pi(\bar x-\bar y)J/64\) in the earlier canonical normalization, independent of any definitions below.

## Direct physical off-diagonal GKZ system

For general powers take \(\lambda>0,\mu=\alpha_0+\alpha_1+\alpha_2+\alpha_3-2\lambda>0\), and add independent linear variables \(b_i>0\). Define \(\nu=\sum_i\alpha_i\) and
\[
\begin{aligned}
F(\mathfrak a,b)
&=\frac1{\Gamma(\lambda)}
  \int_{x_i>0,\,\tau>0}\prod x_i^{\alpha_i-1}\,\tau^{\lambda-1}
   e^{-\sum_i b_ix_i-\tau\sum_{i<j}\mathfrak a_{ij}x_ix_j}\,d^4x\,d\tau\\
&=\Gamma(\mu)\int_{\Delta_3}
   \frac{\prod p_i^{\alpha_i-1}}
        {Q_{\mathfrak a}(p)^\lambda(\sum b_i p_i)^\mu}\,dp .
\end{aligned}
\]
The second equality is first the positive \(\tau\) integral, then \(x_i=\rho p_i\) radial integration (overall \(\rho^{\nu-1-2\lambda}\)). In the physical case \(\lambda=1,b_i=1\), \(F/\Gamma(\nu-2)=J\). The necessary extra endpoint condition \(\nu-\alpha_i>\lambda\) follows for the physical shape and all its Taylor shifts; assume this if using general powers. In fact all \(\mathfrak a_{ij}\) derivatives remain integrable on the strictly positive off-diagonal domain: each factor \(p_ip_j/Q\) is bounded by \(1/\mathfrak a_{ij}\), and \(b_i\) derivatives are bounded via the positive linear denominator. The same inequalities give local complex analytic continuation near any such positive point. Thus there is **no** need to retain artificial diagonal invariants to justify the differential equations on the physical domain.

The homogeneous integer configuration has ten columns in \(\mathbb Z^5\):
\(e_i\) for \(b_i\), and \(e_i+e_j+e_4\) for \(\mathfrak a_{ij}\), with \(i,j=0,1,2,3\). The linear functional \((1,1,1,1,-1)\) takes value one on all columns. Scaling one \(x_i\) or \(\tau\) in the exponential integral gives the five Euler equations
\[
\left(b_i\partial_{b_i}+\sum_{j\ne i}\mathfrak a_{ij}\partial_{\mathfrak a_{ij}}\right)F=-\alpha_iF,\qquad
\left(\sum_{i<j}\mathfrak a_{ij}\partial_{\mathfrak a_{ij}}\right)F=-\lambda F .
\]
Every toric binomial of the config columns gives the corresponding constant-coefficient box equation by differentiation under the integral. Signs agree because the column configuration is homogeneous. For explicit finite generators, denote \(D_0,\ldots,D_5\) the \(\mathfrak a\)-derivatives in order \(01,02,03,12,13,23\), and \(E_i=\partial_{b_i}\). Exact lex elimination of \(\{D_{ij}-z E_i E_j\}\) gives the following ten quadrics, each annihilating \(F\):
\[
\begin{gathered}
D_0D_5-D_2D_3,\quad D_1D_4-D_2D_3,\\
D_0E_2-D_3E_0,\quad D_0E_3-D_4E_0,\quad
D_1E_1-D_3E_0,\quad D_1E_3-D_5E_0,\\
D_2E_1-D_4E_0,\quad D_2E_2-D_5E_0,\quad
D_3E_3-D_5E_1,\quad D_4E_2-D_5E_1 .
\end{gathered}
\]
They generate the toric ideal because this is the kernel of the polynomial map \(D_{ij}\mapsto zE_iE_j\), computed by eliminating \(z\). This is the regular holonomic homogeneous GKZ system, with parameter \((-\alpha,-\lambda)\). The holonomicity is the standard A-hypergeometric theorem; see Gelfand–Kapranov–Zelevinsky, [Generalized Euler integrals and A-hypergeometric functions](https://inspirehep.net/literature/2725150). Here the solution is specified by the stated **real simplex cycle** and the exact positive expansion below, not inferred from equations alone. If desired one can augment the columns by \(2e_i+e_4\) and linear terms \(\mathfrak a_{ii}p_i^2\): the physical period is a continuous limit, but some high diagonal derivatives need not have limits there. The ten-generator system above avoids that issue entirely.

## Exact positive expansion of the physical definite solution

Let \(D_\alpha=\prod_i\Gamma(\alpha_i)/\Gamma(\nu)\). Fix a rational \(\mathscr A\ge\frac12\max_{i<j}\mathfrak a_{ij}\) for rational squared distances. On the simplex
\[
R(p)=1-Q_{\mathfrak a}(p)/\mathscr A
 =\sum_i p_i^2+\sum_{i<j}\left(2-\mathfrak a_{ij}/\mathscr A\right)p_ip_j ,
\qquad 0\le R<1
\]
away from vertices. All coefficients of this polynomial are nonnegative with the indicated choice; even a smaller \(\mathscr A\ge \sup_\Delta Q\) is valid **when the exact sums are grouped by total series degree**, because the value \(R^k\) is nonnegative, though its polynomial can then have signed coefficients. With \(c_{ii}=1,c_{ij}=2-\mathfrak a_{ij}/\mathscr A\), auxiliary variable counts \(m_{ij}\), \(N=\sum m_{ij}\), and \(\kappa_i=2m_{ii}+\sum_{j\ne i}m_{ij}\), the full \(b=1\) integral is exactly
\[
J_\lambda
=D_\alpha\mathscr A^{-\lambda}
 \sum_{N=0}^\infty\ \sum_{\sum m_{ij}=N}
 \frac{(\lambda)_N}{\prod m_{ij}!}
 \left(\prod c_{ij}^{m_{ij}}\right)
 \frac{\prod_i(\alpha_i)_{\kappa_i}}{(\nu)_{2N}} .
\]
This is a convergent coefficient formula for the definite solution, not a formal expansion: expand \((1-R)^{-\lambda}\) termwise by monotone convergence, then use the elementary Dirichlet moments. It also supplies analytic Taylor data at the augmented reference \(Q=\mathscr A(\sum p_i)^2\), where all \(c_{ij}=0\) after allowing positive diagonals. At the physical zero diagonals the series remains valid in the stated convergence range. Polynomial numerator/source shifts only alter the \(\alpha_i\)'s.

### Rigorous tail for the physical \(\lambda=1\) coefficient

Normalize by \(D_\alpha\). At degree cutoff \(N\), the exact tail is \(E[R^{N+1}/Q]\). With \(q_*=\min_{i<j}\mathfrak a_{ij}\), \(v=1-\max_i p_i\) one has
\[
Q\ \ge\ q_*\sum_{i<j}p_ip_j\ \ge\ q_*v/2 .
\]
Put \(\delta=q_*/(2\mathscr A)\), \(B_i=\nu-\alpha_i\). Summing the upper bound over the four sectors where \(p_i\) is maximal and enlarging each \(v\) interval to \([0,1]\) gives the elementary rational bound
\[
\frac{2}{q_*}\sum_i\frac{\nu-1}{B_i-1}
\sum_{j=0}^{N+1}\binom{N+1}{j}(1-\delta)^{N+1-j}\delta^j
\frac{(\alpha_i)_j}{(\nu-1)_j}.
\]
Indeed \(v=1-p_i\) has beta law \(\operatorname{B}(B_i,\alpha_i)\); divide by \(v\) and expand
\((1-\delta v)^{N+1}=[(1-\delta)+\delta(1-v)]^{N+1}\). These are positive terms; no cancellation is used in the error bar.

A sharper bound uses actual distances incident to each vertex. On \(v\le v_0<1\), write \(p_j=v w_j\) for \(j\ne i\), \(D_i(w)=\sum_{j\ne i}\mathfrak a_{ij}w_j\), so \(Q\ge(1-v_0)vD_i(w)\). The proportions \(w\) have independent Dirichlet distribution with shapes \(\alpha_j\) for \(j\ne i\). Integrating \(v^{B_i-2}e^{-(N+1)(1-v_0)vD_i/\mathscr A}\) up to infinity, bounding \((1-v)^{\alpha_i-1}\) by \(M_i=\max(1,(1-v_0)^{\alpha_i-1})\), and using the exact identity
\[
E_w[D_i(w)^{-B_i}]=\prod_{j\ne i}\mathfrak a_{ij}^{-\alpha_j}
\]
gives the near-tail bound
\[
\sum_i
\frac{M_i\Gamma(\nu)}{(B_i-1)\Gamma(\alpha_i)(1-v_0)^{B_i}}
 \left(\frac{\mathscr A}{N+1}\right)^{B_i-1}
 \prod_{j\ne i}\mathfrak a_{ij}^{-\alpha_j}.
\]
The identity follows by separating out the total radial coordinate in the product Laplace integral with coefficients \(\mathfrak a_{ij}\), or independently by scaling each positive Laplace variable. Add the far-tail bound \(\frac{2}{q_*v_0}(1-\delta v_0)^{N+1}\). In the leading four-terminal case \(\min(B_i-1)=2\). No optimality claim is made for the error bounds.

## Exact symmetric physical value as a rapidly reusable rational series

At \(x=-1,y=1,r=0,z_4=i\), use \(\mathscr A=1\). The Euclidean variance expression gives
\[
Q=1-s-t^2-(p-q)^2,\qquad R=s+t^2+(p-q)^2 .
\]
In the Dirichlet law of the benchmark, \((U,s,t)=(p+q,s,t)\) has shapes \((3,\tfrac12,1)\), and \(p/U\) is independent and symmetric beta \((3/2,3/2)\). The moment of \((2p/U-1)^{2k}\) is \(\mathrm{Cat}_k/4^k\) by the semicircle density. Consequently the actual oriented coefficient is the positive rational series times \(\pi^2/280\):
\[
[\lambda_1\lambda_2\lambda_3]\mathcal A
=\frac{\pi^2}{280}\sum_{N=0}^\infty
\sum_{i+j+k=N}
 \binom N{i,j,k}
 \frac{(1/2)_i(1)_{2j}(3)_{2k}}{(9/2)_{i+2j+2k}}\frac{\mathrm{Cat}_k}{4^k}.
\]
Here \(D_\alpha=4\pi/105\) and the graph prefactor is \(3\pi/32\). The exact 480th partial sum with the incident-distance tail bound certifies, for the dimensionless factor multiplying \(\pi^2/280\),
\[
1.59347863848<\frac{280}{\pi^2}[\lambda_1\lambda_2\lambda_3]\mathcal A<1.59348452993 .
\]
The inner \(j+k\) convolution can be precomputed so exact evaluation through any \(N\) uses \(O(N^2)\) elementary rational operations (without claiming bit-complexity \(O(N^2)\)).

Asymmetric check: for physical \((x,y,r,z_4)=(-1,0,2,i)\), lex squared distances are \((1,9,2,4,1,5)\). All positions lie in the closed disk centered at \(1/2\) of radius \(3/2\), so \(\mathscr A=9/4\) is valid using nonnegative powers of \(R\) grouped by total degree. The 45th partial sum and simple beta tail certify \(1.79391853085<J/D_\alpha<2.03575374623\). Independent tensor Gauss–Jacobi evaluation gives \(J/D_\alpha\approx1.806261758552\) at 112 nodes per variable (deterministic numerical check, not an interval). The graph factor in this geometry is \(3\pi/64\), not \(3\pi/32\).

## Replays

Exact toric ideal generator check (prints the ten symbols displayed above):

```python
import sympy as s
z=s.symbols('z'); b=s.symbols('b0:4'); a=s.symbols('a0:6')
pairs=[(i,j) for i in range(4) for j in range(i+1,4)]
G=s.groebner([v-z*b[i]*b[j] for v,(i,j) in zip(a,pairs)],z,*a,*b,order='lex')
L=[p.as_expr() for p in G.polys if not p.as_expr().has(z)]
assert len(L)==10 and all(s.Poly(P,*a,*b).total_degree()==2 for P in L)
print(*L,sep='\n')
```

Exact partial sums and certified rational brackets (decimal enclosure endpoints in the assertions are exact rationals; Γ and half-power upper bounds are replaced by proved rational ones):

```python
from fractions import Fraction as F
from math import factorial,comb,prod
import time
alpha=(F(3,2),F(3,2),F(1,2),F(1))
tot=sum(alpha)
def rising(x,n):
 out=F(1)
 for d in range(n):out*=x+d
 return out
def tail(N,qmin,A):
 delta=F(qmin,1)/(2*A)
 z=F(0)
 for ai in alpha:
  B=tot-ai
  z+=(tot-1)/(B-1)*sum(F(comb(N+1,j))*(1-delta)**(N+1-j)*delta**j*
                    rising(ai,j)/rising(tot-1,j) for j in range(N+2))
 return 2*z/F(qmin)
def sym(N):
 fac=[factorial(j) for j in range(2*N+3)]
 l=[F(fac[2*j],fac[j]) for j in range(N+1)]
 r=[F(fac[2*j+2],2*fac[j])*F(comb(2*j,j),(j+1)*4**j) for j in range(N+1)]
 G=[sum(l[j]*r[m-j] for j in range(m+1)) for m in range(N+1)]
 small=[F(1)]; big=[F(1)]
 for i in range(N):small.append(small[-1]*(F(1,2)+i)/(i+1))
 for i in range(2*N):big.append(big[-1]*(tot+i))
 return sum(fac[n]*sum(small[i]*G[n-i]/big[2*n-i] for i in range(n+1)) for n in range(N+1))
N=480
q=sym(N); rem=tail(N,1,F(1))
sym_partial=q
def generic(N,lengths,A=F(9,4)):
 M=9
 pin_pairs=[(i,j) for i in range(4) for j in range(i+1,4)]
 cfg=[(i,i,M) for i in range(4)]+[(i,j,M*(2-F(v)/A)) for (i,j),v in zip(pin_pairs,lengths)]
 def row(x):
   out=[1]
   for k in range(2*N):out.append(out[-1]*(int(2*x)+2*k))
   return out
 rows=list(map(row,alpha)); dr=row(tot)
 P={(0,0,0,0):1}; moment=F(1)
 for n in range(1,N+1):
  Q={}
  for m,a in P.items():
   for i,j,b in cfg:
    if b:
      z=list(m);z[i]+=1;z[j]+=1;z=tuple(z)
      Q[z]=Q.get(z,0)+a*b
  moment+=F(sum(a*prod(R[j] for R,j in zip(rows,m)) for m,a in Q.items()),M**n*dr[2*n])
  P=Q
 return moment/A,A
N=45
g,A=generic(N,[1,9,2,4,1,5]);r=tail(N,1,A)
assert F('1.79391853085')<g<g+r<F('2.03575374623')
print('asymmetric exact certified interval',float(g),float(g+r))

from math import isqrt
def pow_upper(x,e):
    x,e=F(x),F(e)
    if e.denominator==1:return x**int(e)
    assert e.denominator==2
    y=x**int(2*e);K=10**22
    return F(isqrt((y.numerator*K*K)//y.denominator)+1,K)
def local_tail(N,A,lengths,v0):
    pairs=[(i,j)for i in range(4)for j in range(i+1,4)]
    edges=dict(zip(pairs,lengths));qmin=min(lengths)
    gamma=[F(105,8),F(105,8),F(105,16),F(105,8)]
    v=F(v0);bound=F(0)
    for i,ai in enumerate(alpha):
      B=tot-ai
      M=F(1) if ai>=1 else pow_upper(1-v,ai-1)
      bound+= M*gamma[i]/(B-1)*pow_upper(1-v,-B)*pow_upper(A/(N+1),B-1)*prod(pow_upper(edges[tuple(sorted((i,j)))],-alpha[j]) for j in range(4) if j!=i)
    bound+=2/(qmin*v)*(1-qmin*v/(2*A))**(N+1)
    return bound
e=local_tail(480,F(1),[4,1,2,1,2,1],F(1,7))
assert F('1.59347863848')<sym_partial<sym_partial+e<F('1.59348452993')
print('symmetric exact certified interval',float(sym_partial),float(sym_partial+e))

```

Independent positive full-simplex quadrature using the three nested Dirichlet-beta variables:

```python
import numpy as np
from scipy.special import roots_jacobi
def rule(a,b,n):
 x,w=roots_jacobi(n,b-1,a-1)
 return (x+1)/2,w/w.sum()
def eval(lengths,n):
 t,wt=rule(1,3.5,n); r,wr=rule(.5,3,n); v,wv=rule(1.5,1.5,n)
 t=t[:,None,None];r=r[None,:,None];v=v[None,None,:]
 P=[(1-t)*(1-r)*v,(1-t)*(1-r)*(1-v),(1-t)*r,t]
 Q=sum(c*P[i]*P[j] for c,(i,j) in zip(lengths,[(i,j) for i in range(4) for j in range(i+1,4)]))
 return np.einsum('i,j,k,ijk',wt,wr,wv,1/Q)
for d in ([4,1,2,1,2,1],[1,9,2,4,1,5]):
 print(d,[format(eval(d,n),'.13g') for n in (24,48,80,112)])

```


## Exact rank of the full coefficient-coordinate system: 11

The given ten-column physical configuration (no diagonal terms) is lattice-isomorphic to the incidence configuration of the complete graph on five vertices. Apply the linear map leaving the first four coordinates fixed and replacing the last coordinate by their sum minus twice the old last coordinate. Each \(b_i\) column becomes \(e_i+e_4\), and each \(\mathfrak a_{ij}\) column becomes \(e_i+e_j\). The image lattice is the even-total lattice: all incidence columns have even total, and their differences \(e_i-e_j\), together with one incidence vector of total two, generate it. Thus the map preserves normalized lattice volume even though its ambient determinant in standard coordinates is \(-2\).

The cone in incidence coordinates consists of nonnegative degree vectors with sum \(2m\) and every degree at most \(m\). For integral members of the column lattice these conditions exactly characterize the semigroup: if \(m>0\), subtract the edge joining the two largest positive degrees. Every degree equal to \(m\) was among those two (three such entries would exceed total \(2m\)), so the residual degrees satisfy the same conditions for \(m-1\). Induction decomposes the vector into incidence columns. This proves normality. By Hochster's normal-semigroup Cohen–Macaulay theorem and Matusevich–Miller–Walther's [Homological methods for hypergeometric families](https://arxiv.org/abs/math/0406383), there are no rank jumps for any \(\beta\), including the resonant benchmark shapes or their Taylor shifts. The normalized volume of the column polytope is that of \(\Delta(2,5)\): drop the last coordinate to get the four-dimensional unit cube slab \(1\le\sum_{i=0}^3 x_i\le2\), whose normalized volume is \(2^4-4\cdot1^4-1^4=11\) by inclusion–exclusion. Thus the holonomic rank is exactly **11**. This describes the full coefficient-coordinate GKZ system before the physical one-parameter pullback and does not imply that a minimal scalar ODE along a particular fixed geometry has order eleven.


## Important physical principal-discriminant caveat

The exact ambient rank 11 is **not** a directly restrictable generic Pfaffian frame on the planar coefficient locus. Under the \(K_5\) incidence description, the coefficient polynomial of the \(A\)-discriminant is the homogeneous quadric with zero-diagonal symmetric matrix of squared distances and the added \(b\)-vertex. At \(b_i=1\) this is the Cayley–Menger matrix with the added vertex last:
\[
C=\begin{pmatrix} (|z_i-z_j|^2)_{0\le i,j\le3}&\mathbf1\\
\mathbf1^{\mathsf T}&0\end{pmatrix}.
\]
Let \(c\) be an affine dependence of four planar pins, so \(\sum c_i=\sum c_i z_i=0\) as a real vector equation. If \(\kappa=\sum c_i|z_i|^2\), then \(\sum_j |z_i-z_j|^2 c_j=\kappa\) for every \(i\), hence \(C(c,-\kappa)=0\). For generic nonconcyclic pins with no three collinear, every \(c_i\) and \(\kappa\) is nonzero: any vanishing \(c_i\) would give three collinear pins, and \(\kappa=0\) would place \(|z|^2\) on an affine function of the planar coordinates on the four pins, i.e. on a circle. Thus the corresponding quadric has a torus critical point and zero value there (Euler homogeneity). These physical parameters are on the \(A\)-discriminant, not off it. The remaining planar configurations considered here are limits of such generic ones, so the vanishing discriminant persists by closure.

More explicitly, for the actual three-collinear-base four-terminal graph, choose its affine relation supported on the three base pins. Its three coefficients are nonzero, and its \(\kappa\ne0\) by the univariate Vandermonde determinant of the three distinct collinear positions. Hence the face polynomial on those three pins plus the added \(b\)-vertex already has an all-nonzero torus critical point. It yields the corresponding face factor of the principal \(A\)-determinant; the direct torus-critical and closure arguments here do not need a formula for its multiplicity.

This caveat does **not** obstruct the positive physical solution or invalidate the directly derived quadratic box and Euler identities: the simplex integral itself is analytic at all strictly positive distances by the earlier dominated differentiation estimate. It does obstruct naively specializing an arbitrary generic Pfaffian matrix whose denominators include the principal discriminant. The exact full positive series and the separately constructed cut connection do not assume such a specialization. A minimal Euclidean one-parameter ODE on the planar physical locus remains distinct from the ambient rank statement.

```python
import sympy as s
def CM(points):
    N=len(points)
    return s.Matrix([[sum((points[i][k]-points[j][k])**2 for k in range(2))
        if i<N and j<N else int(i!=j) for j in range(N+1)] for i in range(N+1)])
C=CM([(0,0),(1,0),(0,1),(2,2)])
u=s.Matrix([3,-2,-2,1,-4])
assert C*u==s.zeros(5,1) and all(u) and C.rank()==4
C=CM([(-1,0),(0,0),(2,0),(0,1)])
v=s.Matrix([-2,3,-1,0,6])
assert C*v==s.zeros(5,1)
face=[0,1,2,4];u=v.extract(face,[0]);D=C.extract(face,face)
assert all(u) and D*u==s.zeros(4,1) and D.rank()==3
print('all-nonzero full torus critical vector, and exact collinear base face critical vector verified')

```
