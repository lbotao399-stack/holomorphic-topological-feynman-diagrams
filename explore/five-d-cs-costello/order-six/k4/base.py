"""Residual Pfaffian and current wedge on the tetrahedral core."""
from collections import defaultdict
from functools import cache
from itertools import combinations
import sys

from flint import fmpz_mpoly_ctx
from original import GRAPHS, require

NAMES = ('t0','t1','t2','t3','t4','t5','z','y','r','s','c','d')
CTX = fmpz_mpoly_ctx.get(NAMES)
T = CTX.gens()[:6]
z,y,r,s,c,d = CTX.gens()[6:]
ONE = CTX.constant(1)
ZERO = CTX.constant(0)


def plus(*forms):
    out = defaultdict(int)
    for g in forms:
        for i,x in g.items():
            out[i] += x
    return {k:v for k,v in out.items() if v}


def scale(g,t):
    return {k:v*t for k,v in g.items() if v and t}


@cache
def shuffle(a,b):
    return (-1)**sum((a>>(i+1)).bit_count() for i in range(9) if b>>i&1)


def wedge(*forms):
    out = {0:ONE}
    for g in forms:
        h = defaultdict(int)
        for i,u in out.items():
            for j,v in g.items():
                if not i&j:
                    h[i|j] += shuffle(i,j)*u*v
        out = {k:v for k,v in h.items() if v}
    return out


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def pairing(a,b,adj):
    return sum(a[i]*dot(adj[i],b) for i in range(3))


def geometry(index):
    double = index>=55
    labels = (2,5,6,7) if double else (3,4,5,6)
    edges = list(combinations(range(4),2))
    flip = 3 if double else 2
    edges[flip] = edges[flip][::-1]
    # Cycle rows on the three chords, with the star at zero as tree.
    cycles = []
    for i,(a,b) in enumerate(edges):
        if i<3:
            h = 1 if not a else -1
            cycles.append(tuple(h*(int(u==a+b)-int(v==a+b)) for u,v in edges[3:]))
        else:
            cycles.append(tuple(int(i==j) for j in range(3,6)))
    G = [[sum(t*e[i]*e[j] for t,e in zip(T,cycles)) for j in range(3)] for i in range(3)]
    adj = [[G[(j+1)%3][(i+1)%3]*G[(j+2)%3][(i+2)%3]
            -G[(j+1)%3][(i+2)%3]*G[(j+2)%3][(i+1)%3]
            for j in range(3)] for i in range(3)]
    U = dot(G[0],adj[0])
    require(len(U)==16 and set(map(int,U.coeffs()))=={1}, 'Kirchhoff determinant')
    # Orient each arm along its through current. Charges accrue to the far endpoint.
    axes = [[ZERO,ZERO] for _ in range(6)]
    offsets = [[ZERO,ZERO] for _ in range(6)]
    axes[2] = [ZERO,ONE]
    offsets[2] = [z,y]
    if double:
        axes[3] = [ZERO,-ONE]
        offsets[3] = [r,s]
    else:
        for path in GRAPHS[index]['chains']:
            for vertex in path[1:-1]:
                if vertex<12:
                    continue
                i=edges.index((labels.index(path[0]),labels.index(path[-1])))
                for a,p in enumerate([c,d] if vertex==12 else [-c,-1-d]):
                    axes[i][a] += p
                    offsets[i][a] += (r if vertex==12 else s)*p
    current = []
    columns = []
    for j in range(2):
        # Entering currents on the star tree, followed by particular voltage shifts.
        part = [ZERO]*6
        for i in range(3):
            part[i] = (1 if edges[i][0] else -1)*sum(axes[k][j] for k in range(6) if edges[k][1]==i+1)
        head = [part[i]+offsets[i][j] for i in range(6)]
        rhs = [sum(e[k]*t*v for e,v,t in zip(cycles,head,T)) for k in range(3)]
        v = [dot(row,rhs) for row in adj]
        current.append([U*head[i]-dot(e,v) for i,e in enumerate(cycles)])
        for k in range(3):
            col = {1<<i:e[k]*current[j][i] for i,e in enumerate(cycles[:5]) if e[k]}
            col.update({1<<(5+l):sum(e[k]*T[i]*offsets[i][j].derivative(var)
                         for i,e in enumerate(cycles)) for l,var in enumerate(('z','y','r','s'))})
            columns.append({key:value for key,value in col.items() if value})
    return cycles,U,adj,current,columns


def build(index, verbose=False):
    C,U,adj,Y,columns = geometry(index)
    pair = [[pairing(a,b,adj) for b in C] for a in C]
    def arm(edge,slot,coord):
        # U R coord times the row of connection one-forms.
        return [plus({1<<edge: C[edge][i]*U*coord,1<<slot:C[edge][i]*U*T[edge]},
                     {1<<j:-T[edge]*coord*C[j][i]*pair[edge][j] for j in range(5)})
                for i in range(3)]
    A,B = arm(2,5,z),arm(3,7,r)
    cyclic = [(0,1,2),(1,2,0),(2,0,1)]
    omega = [{(1<<a)|(1<<b):pair[a][b]*(C[a][j]*C[b][k]-C[a][k]*C[b][j])
              for a,b in combinations(range(5),2)} for _,j,k in cyclic]
    # Y[0][2] is U times the voltage per resistance, so subtract U*z.
    outside = Y[0][2]-U*z + T[2]*z*pair[2][2]
    if index<55:
        D = T[2]**3*z**3
        form = plus(*(scale(wedge(A[i],omega[i]),3*outside*T[2]*z) for i in range(3)),
                    scale(wedge(*A),6))
    else:
        D = T[2]**2*z**2*T[3]*r
        form = plus(*(scale(wedge(B[i],omega[i]),outside*T[2]*z) for i in range(3)),
                    *(scale(wedge(A[i],omega[i]),2*pair[2][3]*T[2]*z*T[3]*r) for i in range(3)),
                    *(scale(wedge(A[i],A[j],B[k]),2) for i,j,k in cyclic))
    # Scale the five time columns by U in the connection terms as in the current rows.
    form = {key: value*U**((key&31).bit_count()) for key,value in form.items()}
    if verbose: print('form',sum(map(len,form.values())),len(form),flush=True)
    for n,col in enumerate(columns):
        form = wedge(form,col)
        if verbose: print('row',n,sum(map(len,form.values())),len(form),flush=True)
    top = form[511]
    require(bool(top), "Unexpected zero core")
    # Three powers from the Pfaffian, five from time columns, two from dI.
    den=10
    while True:
        q,rem=divmod(top,U)
        if rem: break
        top=q
        den-=1
    require(not top % T[5], "Projective horizontal form")
    return top//T[5],D,U,den

if __name__=='__main__':
    for i in map(int,sys.argv[1:]):
        top,D,U,den=build(i,True)
        print(i,len(top),D,top.degrees(),den,[min(int(p[j]) for p in top.monoms()) for j in range(12)],flush=True)
