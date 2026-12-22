# The first two wall equations

Take the lower wall, the trace and the left derivatives of the [heat calculation](heat.md). Write $t$ for the wall action coefficient, $Y$ for the potential, $F=\partial Y$ and $X$ for the divergence-free vector. Let $M=JX$ be its Jacobian. The cubic bulk vertices are $X^a X^b F_{ab}/2$ and $gY\wedge F\wedge F/6$ with the prescribed volume in the first term. At determinant order $n=1$ include also the one-potential component of the [fourth Chern interaction](../../curvature-coupling/#the-flat-fourth-chern-form). Its density is $\lambda Y\wedge c_4(\partial M)$. There is no new wall vertex at this order.

## Order zero

Set $V=X^a\partial_a$, $Z=VX$. The vector cubic induces the negative Lie action on closed forms, with $Q_0 X=-Z$. Its square is zero. On the wall, Jacobi cancels the two gauge cubics. The gauge cubic is invariant under the volume-preserving transport of its three inputs. By the [endpoint calculation](../../walls/ward.md#an-endpoint-identity) the wall current half-bracket gives $-t D(X,X)/2$, cancelled by the positive bulk substitution with $D=\partial j$.

The remaining term is a multiple of the integral of $\operatorname{tr}((VM)^2)$. Here $M$ is odd. Thus $\operatorname{div} Z=-\operatorname{tr}(M^2)=0$ and $JZ=VM-M^2$. Graded cyclicity gives $\operatorname{tr}(M^4)=0$ and $V\operatorname{tr}(M^3)=3\operatorname{tr}((VM)M^2)$. Modulo total derivatives,
$$
 \int\operatorname{tr}((VM)^2)
 =\int\left[\operatorname{tr}((JZ)^2)+\tfrac23 V\operatorname{tr}(M^3)\right]
 =\int(\operatorname{div} Z)^2=0 .
$$

## Order one

The two bulk vertices at $n=1$ are $Q_0$-closed. For $YFF$ this follows by transport modulo gradients. For the curvature vertex it follows by taking the one-form part of $Q_g J=0$. Equivalently $Q_0 M=M^2-VM$, so $Q_0$ on $\partial M$ is transport plus a graded commutator inside invariant traces. Integration by parts in one exterior derivative writes this vertex with $F$ and only differentiated vectors. The one-loop interior operation vanishes by reflection.

For a wall loop at this order all input vertices have $n=0$. With $b$ bulk vertices every one of their $b$ potential flags is internal, so the number of real edges is $b$. No time differential is supplied by the real rows. The remaining five complex time differentials need six edges. A bridge current is constant in the times, and the five rows on a shorter cycle cannot have rank five. Thus the connected unicyclic graph is a hexagon. Each run of $r$ bulk vertices between two wall vertices would need $r+1$ bulk edges. There are only $b$ in total. Conversely on a wholly open hexagon there is no place for the pure vector wall vertex. The only possibilities are the gauge wheel with arbitrary gauge and transport insertions, and the pure vector bulk wheel.

On one $E_8$ write $a=B(U,U)/2$ for the quadratic polynomial of a gauge argument $U$, $p=\operatorname{tr}R^2$ and $u=\operatorname{tr}R^4$ for the tangent argument $R$. Put $L=a-p/2$, $c_4=(p^2-2u)/8$. In the [labelled polarization](../../../type-i/gravity/#ordered-wheel) on momenta $p_0,\ldots,p_5$ of sum zero, suppress their common determinant in the order $0,\ldots,4$. The [gauge wheel plus half the bulk wheel](../../walls/physical.md) gives
$$
 -\frac{15\hbar}{(2\pi i)^5}(L^3-Lc_4).
$$
The half is local at the lower endpoint by the [real heat supertrace](../../walls/half.md). In the half-line version the marginal is $2k_U(2x)dx$ at total heat time $U$, of mass $1/2$. The relative sign between this wheel and the open wheel is fixed by the absolute zero mode on the slab.

In the tree term the current and its exterior derivative have symbol $L$. Integration by parts equates every choice of undifferentiated entry of the six, since all six entries before exterior differentiation are odd. The determinant on the five differentiated entries in positions $1,\ldots,5$ is the negative of the one specified above. The [star substitution](heat.md#the-two-identities) therefore contributes
$$
 -6!\left(\frac{g t^3}{6}L^3+\lambda t Lc_4\right).
$$
These hold for simultaneous polarization, including unequal colours and arbitrary transverse inputs. The coefficients cancel separately for
$$
 \boxed{\displaystyle
 g t^3=-\frac{\hbar}{8(2\pi i)^5},\qquad
 \lambda=-\frac{g t^2}{6},\qquad
 \lambda^3=\frac{g\hbar^2}{14\,155\,776\,\pi^{10}} .}
$$
The last equality agrees with the independent [bulk two-loop detector](../../curvature-coupling/third-order/comparison.md). We use $g=1$ in solving the auxiliary wall equations. The final bulk equations restore $g$ directly by form count.
