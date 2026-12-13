"""Two exterior products for all tetrahedral contact depths."""
from functools import cache
from itertools import combinations
from pathlib import Path
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from base import T,z,r,pairing,geometry,wedge,plus
from original import require


def clear(form,columns,U):
    # Multiply all five time columns by U. The other four are offsets.
    form = {key:v*U**((key&31).bit_count()) for key,v in form.items()}
    return wedge(form,*columns)[511]


@cache
def pencils(index):
    rows,U,adj,W,columns = geometry(index)
    pair = [[pairing(a,b,adj) for b in rows] for a in rows]
    Z = T[2]*z
    R = T[3]*r
    N = W[0][2]-U*z+Z*pair[2][2]
    if index==55:
        require(N==-R*pair[2][3], 'Second arm voltage')
    A = [plus({4:rows[2][i]*U*z,32:rows[2][i]*U*T[2]},
              {1<<j:-Z*rows[j][i]*pair[2][j] for j in range(5)}) for i in range(3)]
    omega = [{(1<<a)|(1<<b):pair[a][b]*(rows[a][j]*rows[b][h]-rows[a][h]*rows[b][j])
              for a,b in combinations(range(5),2)} for j,h in ((1,2),(2,0),(0,1))]
    single = clear(plus(*(wedge(A[i],omega[i]) for i in range(3))),columns,U)
    triple = clear(wedge(*A),columns,U)
    require(single and not single%T[5] and not triple%T[5], 'Projective volume')
    single,triple = single//T[5],triple//T[5]
    q = 9
    while not single%U and not triple%U:
        single,triple=single//U,triple//U
        q-=1
    return single,triple,U,N,Z,R,q


def form(index,k,n):
    """Return numerator, monomial denominator, and power of U before its square root.

    The scale (k+n)!!, the Gaussian pair factors, the two tail determinants
    and the chart orientation are still outside this expression.
    """
    a,b,U,N,Z,R,q = pencils(index)
    h = (k+n-1)//2
    if h:
        top = (a*Z*N+2*h*b) * N**(h-1)
        bottom = Z**(h+2)
    else:
        top,bottom = a,Z
    if n:
        top *= (-Z)**n
        bottom *= R**n
    return top,bottom,q+h


def check_factors():
    # Adding two outer layers raises the scalar level by a spanning-tree complement.
    from base import c,s
    for i in (3,4,5,6,55):
        a,b,U,N,Z,R,q = pencils(i)
        trees = {t[:6] for t in U.monoms()}
        require(all(t[:6] in trees for t in N.monoms()), 'Parallel transport raises a tree')
        if i in (6,55):
            delta = T[0]*T[5]-T[1]*T[4]
            v,jac = (r,1) if i==55 else (c*(r-s),c)
            require(q==4 and N==T[3]*v*delta, 'Cross voltage')
            require(a==3*jac*T[2]**2*T[3]**2*Z*N and
                    b==jac*T[2]**2*T[3]**2*Z**2*N**2, 'Opposite arms')
            require(all(t[:6] in trees for t in (T[2]*delta).monoms()), 'Other arm raise')
        else:
            require(q==5 and len(a)>0 and len(b)>0, 'Separated sources')
