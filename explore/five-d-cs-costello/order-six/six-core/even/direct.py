"""Signed 25-edge eight-loop control before any local integration."""
from fractions import Fraction as Q
from math import prod
from values import common,family,layout,orientation,require
from original import net_and_cycles,parity,vcore

T = (1,2,3,5,7,11,13,17,19)
TAILS = (Q(4,5),Q(2,5),Q(3,4),Q(1,3))
LAYERS = ((Q(1,3),Q(1,5),Q(1,4)),(Q(2,5),Q(1,3),Q(3,7)),
          (Q(1,4),Q(1,6),Q(2,3)),(Q(2,7),Q(1,5),Q(1,3)))


def density(edges,t,sources):
    net,C = net_and_cycles(tuple(edges),18)
    currents = net.currents(t,[(0,0)]*14+list(sources[:3]))
    # Omit the last time, then eliminate the 16 one-forms on the remaining 24.
    matrix = [[C[i][e]*currents[e][j] for e in range(24)] for j in range(2) for i in range(8)]
    scale = Q(1,t[24])
    pivots = []
    for j in range(24):
        k = len(pivots)
        pos = next((i for i in range(k,16) if matrix[i][j]),None)
        if pos is None:
            continue
        if pos!=k:
            matrix[k],matrix[pos] = matrix[pos],matrix[k]
            scale *= -1
        pivots.append(j)
        p = matrix[k][j]
        scale *= p
        matrix[k] = [x/p for x in matrix[k]]
        for i,row in enumerate(matrix):
            if i!=k and row[j]:
                matrix[i] = [x-row[j]*y for x,y in zip(row,matrix[k])]
    require(len(pivots)==16,'Full holomorphic rank')
    free = [i for i in range(24) if i not in pivots]
    dt = [{} for _ in t]
    for j,pos in enumerate(pivots):
        dt[pos] = vcore.oneform([-matrix[j][i] for i in free])
    for j,pos in enumerate(free):
        dt[pos] = {1<<j:Q(1)}
    pf,U,_ = vcore.rho_forms(C,t,dt)
    return parity(pivots+free)*scale*pf.get(255,0)/U**2,U


def chart(index,geometry):
    paths,edges,_,_ = layout(index,2,geometry)
    lengths = []
    volume = metric = scale = R = beta = 1
    for i,(x,s,u) in enumerate(LAYERS):
        lengths.extend([R*(1-x-s),R*s,x*R/u])
        volume *= R**3*x/(u*(1-u))**2
        metric *= x*R/(u*(1-u))
        scale *= x*R/(u*(1-u))*beta*u**2*x**i
        beta *= 1-u
        R *= x/(1-u)
    lengths.extend((R,*T[1:]))
    t = {}
    for p,v in zip(paths,lengths,strict=True):
        volume *= v**(len(p)-2)
        grid = [1]+[TAILS[y-14] for y in p[1:-1]]+[0]
        for i,e in enumerate(zip(p,p[1:])):
            t[frozenset(e)] = v*(grid[i]-grid[i+1])
    require(len(t)==25 and min(t.values())>0,'Time substitution')
    return edges,[t[frozenset(e)] for e in edges],volume,metric,scale


def test(i,data):
    U,N,a,b,_ = data
    c,d = 3,5
    sources = ((1,0),(-1,1),(c,d),(-c,-1-d))
    m,n,r,s = TAILS
    z,y = m-n,n
    for x,g,u in reversed(LAYERS):
        z,y = x*z,g+x*y
    module = family(i)
    if module is common:
        v = c*(r-s)
        w = z*(d*(r-s)-s)-y*v
        ordinary = c*T[1]**2
    else:
        v,w,ordinary = c,z*d-y*c,-T[1]*T[2]
    transfer = v*sum(int(p(*T))*r**g*s**l for (g,l),p in N.items())
    def evaluate(row):
        return sum(int(p(*T))*z**x*v**j*w**k*r**g*s**l for (x,j,k,g,l),p in row.items())
    det = int(U(*T))
    val = transfer*(transfer*evaluate(a)+4*evaluate(b))
    val *= Q(15*ordinary,16*det**7)*(m-n)**4/z**2
    answers = []
    for index in (i,module.SPLIT[i]):
        edges,t,vol,metric,scale = chart(index,module.geometry)
        signed,root = density(edges,t,sources)
        sign = orientation(index,2,module.geometry)
        split = -(1-LAYERS[-1][2])/LAYERS[-1][2] if index!=i else 1
        require(root==det*metric and signed*vol==sign*val*scale*split,('Original 25-edge density',index))
        answers.append((index,str(signed*vol),str(root)))
    return answers
