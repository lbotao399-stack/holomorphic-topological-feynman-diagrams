# Two cycles distinguish the heat anomaly from tensor exchange

Codex `m5_ward`, independent check, 2026-12-20. Use the wave and bracket conventions of the signed Ward calculation. Write $P,Q$ for the two integer columns of `currents.txt`. Omit the common $(2\pi i)^{-3}$.

## Coplanar calculation and counterterms

Write $E,F,H$ for the raising, lowering and diagonal matrices of $\mathfrak{sl}_2$, with $[E,F]=H=\operatorname{diag}(1,-1)$. Use tangent covectors $e^1,e^2,e^3$. For $O^+,O^-$ use the common one-form $e^3$ and spinors $(1,0),(0,1)$. A subscript denotes the wave momentum.

The single configuration $H_{e^1},E_{e^2},O^-_{-e^1},O^-_{-e^2}$ gives

$$
P=(-4)(-72)+2(-192)=-96,\qquad Q=P/4=-24 .
$$

Both boundaries in the invariant frame calculation vanish there. A general translation-invariant background counterterm **can change this single value**. For example, set the $AOO$ primitive on $E_p,O^-_r,O^-_s$ to $p_1^2p_2^2$ and zero on the other basis components, extending by super-antisymmetry. Here $p_i$ are momentum coordinates. Its undoubled differential on the configuration is $2$, from $[H,E]=2E$.

An exact replacement uses momentum labels $0,1,2,3$ for $e^1,e^2,-e^1,-e^2$ respectively. A four-digit word means $E_p\wedge F_q\wedge O^+_r\wedge O^-_s$ in that momentum order. Since $e^3\wedge e^3=0$, the odd bracket is zero. The boundary of each word is

$$
H_{p+q}\wedge O^+_r\wedge O^-_s
+F_q\wedge O^+_{p+s}\wedge O^+_r
-E_p\wedge O^-_{q+r}\wedge O^-_s.
$$

In the combination

$$
0231-0321-1230+1320-2020+2130+3021-3131
$$

all twenty-four terms cancel in twelve pairs. In displayed word order, counting from one, the cancellations are

| Boundary current | Opposite pairs |
|---|---|
| $H$ | $(1,8),(2,7),(3,6),(4,5)$ |
| $F$ | $(1,3),(2,4),(5,7),(6,8)$ |
| $E$ | $(1,2),(3,4),(5,6),(7,8)$ |

Thus every Chevalley–Eilenberg coboundary defined on these inputs vanishes on the combination. Vector-field slots, differentiated or undifferentiated, cannot occur in its boundary. No covariance of the counterterm is required.

For each word put $D=\det(p,q,e^3)$. The antisymmetrized contractions reduce to

$$
P=4Q=144D^2+192D\bigl(\det(p,s,e^3)-\det(q,r,e^3)\bigr)
=-48D^2-192D\det(p+q,r,e^3).
$$

The two adjugate-transformed odd covectors in the independent four-input frame both equal $(\det(q,r,e^3),\det(r,p,e^3),D)^{\mathsf T}$. There is no division by a singular determinant. Using the first column of `frame.in` divided by $32$ for the Green–Schwarz exchange gives the following values before the word signs.

| Word | $P$ | $Q$ | exchange |
|---|---:|---:|---:|
| 0231 | 0 | 0 | 1 |
| 0321 | −240 | −60 | −2 |
| 1230 | −240 | −60 | −2 |
| 1320 | 0 | 0 | 1 |
| 2020 | 0 | 0 | 0 |
| 2130 | 144 | 36 | 1 |
| 3021 | 144 | 36 | 1 |
| 3131 | 0 | 0 | 0 |
| Signed sum | 768 | 192 | 8 |

Multiply this cycle by $-1/8$ to reproduce the single configuration's values. The signed sum on the four unscaled columns of `frame.in` is $(256,64,0,0)$.

## Commuting calculation

Take four $H$ currents with momenta $\lambda e^1,\lambda e^2,\lambda e^3,-\lambda(e^1+e^2+e^3)$ and extract the coefficient of $\lambda^3$. All brackets vanish. Before extraction,

$$
P=12\cdot4!\cdot\operatorname{tr}(H^2)^2\lambda^3
=1152\lambda^3,\qquad Q=0 .
$$

Both four-cycles also give ordinary formal seven-cycles by wedging the three tangent translations in front. In their boundary each mixed term sums to zero by momentum conservation and $[\partial_i,a(p)]=p_i a(p)$ for each of these waves $a(p)$. If finite polynomial jets are desired, scale all momenta of the coplanar cycle by $\lambda$ and extract the fourth coefficient.

| Cycle | $P$ | $Q$ | free tensor $P/1152-Q/288$ | exchange |
|---|---:|---:|---:|---:|
| Commuting | 1152 | 0 | 1 | 12 |
| Coplanar, scaled by $-1/8$ | −96 | −24 | 0 | −1 |

The two columns $P,Q$ span the ordinary degree-seven cohomology by the signed Ward calculation. At charge $Q_5$, inflow matching requires the class of $Q_5^3 P/1152-Q_5 Q/288$. The commuting and coplanar values are $Q_5^3$ and $-(Q_5^3-Q_5)/12$. Removing the centre subtracts one from the first value. Hence the stack class equals $Q_5$ free tensor classes plus $(Q_5^3-Q_5)/12$ times the exchange class. The exchange check here evaluates its specified frame column. The [linear shift](branch.md) and [tree calculation](M5_GS.md) derive the exchange in the holomorphic theory.

## All positive loop numbers

Take the flat local Dolbeault heat graphs of [the heat convention](../../../code/htk/CONVENTIONS.md) §§1–2,4 with four balanced background waves and constant-coefficient holomorphic differential vertices. For the decorated local anomaly, [Wang, Definition 16 and Theorem 6](https://arxiv.org/abs/2401.08113v4) gives $3|V|=2|I|+4$ on contributing graphs without self-loops. Thus $|I|-1=3n$ at loop number $n=|I|-|V|+1$. The diagonal heat forms of tadpoles vanish under holomorphic differentiation.

Let $M=(p_1,p_2,p_3)$ contain the first three momenta, with $p_4=-p_1-p_2-p_3$. At fixed positive edge times $t$, evaluate the same assignment of insertions at the identity momentum frame, writing $y_e(1)$ for the resulting current on edge $e$. Every vertex source is the sum of its assigned momenta. The scalar grounded Laplacian acts on vertex labels and therefore

$$
y_e(M)=M y_e(1).
$$

With $C$ the oriented cycle matrix, the heat one-forms of cycle $r$ and component $i$ satisfy

$$
\psi^i_r(M)=
\sum_{\substack{e\in I\\\text{internal edges}}}
 C_{re}\, y_e^i(M)\,dt_e,\qquad
\psi(M)=(M\otimes I_n)\psi(1).
$$

The ordered product of all $3n$ forms acquires the factor $\det(M\otimes I_n)=\det(M)^n$. The period determinant and Schwinger domain are independent of $M$. Holomorphic differential insertions multiply by polynomials in momenta and currents. In position space the holomorphic derivatives act on the Gaussian by barred coordinates, whose mutual connected covariances vanish. Consequently every integrated local graph retains the factor $\det(M)^n$ for every finite current word.

Every positive-loop term vanishes on the coplanar cycle. For $n\ge2$, even the commuting test vanishes because the smallest scaling degree is $3n>3$. Thus a separately closed sum of graphs of loop numbers at least two has zero ordinary class. Every closed positive-loop sum has class on the free tensor line. A one-loop graph with a vertex carrying a positive power of $\hbar$ remains a one-loop graph for this statement.

### Allowing undifferentiated vector fields

At most three vector inputs can all be included in a single determinant, since any three of the four conserving momenta give the determinant up to sign. In the four-vector component, factor out the determinant. In total degree at least four, each remaining monomial contains an extra momentum. Choose the determinant on the other three slots. This gives a representative with a derivative on each vector input. For $n\ge2$ two determinant factors already suffice.

The remaining possible term is the degree-three part on four vectors, the determinant times a momentum-independent polarization tensor. Project its closedness equation on three vectors and two odd inputs to total momentum degree three. Only the vector part of the odd-odd bracket has momentum degree zero there. All other applicable brackets have degree one and every graph starts at degree three. The vector part $-\epsilon(u,s)Z$, where $\iota_Z(dz^1\wedge dz^2\wedge dz^3)=\alpha\wedge\beta$, spans the tangent space as the two odd polarizations $\alpha\otimes u,\beta\otimes s$ vary. The other three momenta can be independent. The degree-three four-vector tensor therefore vanishes.

This places any closed positive-loop sum in the differentiated-vector quotient of the ordinary cohomology calculation, even if its vertices allowed bare vector inputs. Injectivity of the conserving specialization at four and five inputs, proved there before projection to invariants, transfers closedness. The two cycle pairings exclude any additional identification of the resulting two classes by arbitrary translation-invariant background coboundaries.

### Physical scope

The obstruction applies when the field-independent anomaly is exhausted by positive-loop heat graphs plus background Chevalley–Eilenberg coboundaries. In particular, if every vertex containing dynamical fields is at least quadratic in those fields, a connected field-independent graph with $v$ such vertices and $e$ internal field contractions has $2e\ge2v$, hence $e-v+1\ge1$. Pure background counterterms change the anomaly by the background differential for a fixed symmetry action. The coplanar pairing then excludes the matched stack for $Q_5\ge2$.

A tensor with linear sources permits a tree exchange, outside the determinant argument. Other exceptions requiring separate analysis include inflow, changes to the symmetry differential, derivatives with respect to external momenta and propagators outside the flat local heat prescription. This is a restriction on a perturbative realization of the stated anomaly.

## Replay

Run `python3 -B cycles.py ward/frame.in currents.txt ../../../code`. The final argument points to the directory containing `htk`. Omitting it runs only the exact cycle checks with the Python standard library. The full [replay](cycles.log) checks the [cycle evaluation](cycles.py) and the repository ladder densities at loop numbers one through six. The mixed-frame ratios are $(-5)^n$, the scaling ratios with $n$ current insertions are $(-2)^{4n}$, and all forty-eight coplanar evaluations vanish.

Signed by Codex `m5_ward`, independent derivation and exact replay.
