"""Independent checks of the three-dimensional K5 subdivisions, in small memory."""
import json
import os
import re
import subprocess
import tempfile
from fractions import Fraction
import sys
from hashlib import sha256
from itertools import combinations, permutations, product
from math import comb, factorial, prod
from pathlib import Path
from random import Random

P = 1000003
home = (Path(__file__).resolve().parents[2]
        / "explore/circuit-general/six-loop-three-dimensions/general")
edges = list(combinations(range(5), 2))


def connected(subset):
    reached = {0}
    for j in range(4):
        for u,v in subset:
            if u in reached or v in reached:
                reached.update([u,v])
    return len(reached)==5


def shapes():
    trees = [set(t) for t in combinations(edges,4) if connected(t)]
    assert len(trees)==125
    images = [[edges.index(tuple(sorted((p[u],p[v])))) for u,v in edges]
              for p in permutations(range(5))]
    tests = [(tuple(i for i,(u,v) in enumerate(edges) if mask>>u&1 and mask>>v&1),
              mask.bit_count()-1) for mask in range(32) if 2 <= mask.bit_count() < 5]
    def good(d,L):
        return min(L)>0 and max(L)<=d and all(
            sum(d-L[i] for i in ind) < d*k for ind,k in tests)
    out={}
    count=0
    for w in product((1,2,3),repeat=9):
        L=w+(19-sum(w),)
        if not good(3,L):
            continue
        count+=1
        first = min(tuple(L[i] for i in perm) for perm in images)
        if first!=L:
            continue
        stabilizer=sum(all(L[i]==L[j] for i,j in enumerate(perm)) for perm in images)
        parents=sum(good(2,[k-int(edge not in t) for edge,k in zip(edges,L)])
                    for t in trees)
        out[L]=(120//stabilizer,parents)
    assert count==sum(m for m,_ in out.values())==4680 and len(out)==54
    return out


def reduce(A):
    """Return determinant modulo P. If supplied, solve extra systems in place."""
    d=1
    n=len(A)
    for j in range(n):
        i=next((i for i in range(j,n) if A[i][j]%P),None)
        if i is None:
            return 0
        if i!=j:
            A[i],A[j]=A[j],A[i]
            d=-d
        d=d*A[j][j]%P
        inv=pow(A[j][j],-1,P)
        r=A[j]=[v*inv%P for v in A[j]]
        rows=range(n) if len(r)>n else range(j+1,n)
        for i in rows:
            if i!=j and (c:=A[i][j]):
                A[i]=[(x-c*y)%P for x,y in zip(A[i],r)]
    return d


def source(seed):
    rng=Random(840763+seed)
    if seed<0:
        points=[[int(k==9)-int(k==10),rng.randint(1,131),rng.randint(1,131)] for k in range(13)]
    else:
        points=[[rng.choice((-7,-5,-3,-2,-1,1,2,3,5,7)) for _ in range(3)] for _ in range(13)]
    rows=points[9:]+[[P*x for x in row] for row in points[:9]]
    rows.insert(4,[-sum(t) for t in zip(*rows)])
    if seed<0:
        assert [v[0] for v in rows]==[1,-1]+[0]*12
        assert all(a[1]*b[2]!=b[1]*a[2] for a,b in combinations(rows[5:],2))
        return rows
    for a,b,c in combinations(rows,3):
        assert sum(a[i]*(b[i-2]*c[i-1]-b[i-1]*c[i-2]) for i in range(3))
    return rows


def geometry(L,signed=True):
    segments,members=[],[]
    j=5
    for e,((u,v),n) in enumerate(zip(edges,L)):
        vertices=[u,*range(j,j+n-1),v]
        j+=n-1
        segments.extend(zip(vertices,vertices[1:]))
        members.extend([e]*n)
    assert len(segments)==19 and j==14
    incidence=[[int(u==i)-int(v==i) for u,v in segments] for i in range(13)]
    cycles=[]
    for u,v in combinations(range(1,5),2):
        tri=[(0,u),(u,v),(v,0)]
        cycles.append([int(edges[e] in tri)-int(edges[e][::-1] in tri) for e in members])
    assert all(sum(x*y for x,y in zip(a,b))==0 for a in incidence for b in cycles)
    order=reduce(incidence+cycles)
    assert min(order,P-order) <= comb(19,6) and order
    if not signed:
        return 1 if order<P//2 else -1
    if order>P//2:
        cycles[0]=[-a for a in cycles[0]]
    return incidence,cycles,members


def direct(L, data, g, shift, source_rows):
    incidence,cycles,members=data
    # Distinct integer weights within each chain. The total equals 1/g.
    t=[]
    for i,n in enumerate(L):
        weights=[1+(i+shift+3*j)%7 for j in range(n)]
        h=pow(sum(weights)*g[i],-1,P)
        t.extend([v*h%P for v in weights])
    basis=incidence+[[x*y%P for x,y in zip(t,r)] for r in cycles]
    # First solve separately for the bivalent input and the balanced branch part.
    src=[(r if i<=3 else [0]*3) for i,r in enumerate(source_rows)]
    src[4]=[-sum(v) for v in zip(*src)]
    rhs=[[(a-b)//P for a,b in zip(full,branch)]+branch
         for full,branch in zip(source_rows,src)]
    mat=[r+s for r,s in zip(basis,rhs[:13]+[[0]*6]*6)]
    U=reduce(mat)
    assert U
    currents=[r[-6:] for r in mat]
    def cofactor(h):
        y=[[a+h*b for a,b in zip(v[:3],v[3:])] for v in currents]
        psi=[[a[j]*b for a,b in zip(y,c)] for j in range(3) for c in cycles]
        m=shift%19
        return (-1)**m*reduce([r[:m]+r[m+1:] for r in psi])*pow(t[m],-1,P)%P
    D=[cofactor(j) for j in range(11)]
    num=sum((-1)**(9-j)*comb(9,j)*D[j] for j in range(10))
    assert sum((-1)**j*comb(10,j)*D[j] for j in range(11))%P==0
    mult=factorial(9)*prod(factorial(n-1) for n in L)
    return num * U**6 * prod(g)**5 * pow(mult,-1,P)%P


def check():
    # Import the tested Schur implementation only for its comparison outputs.
    os.environ['OPENBLAS_NUM_THREADS']='1'
    sys.path.insert(0,str(home))
    import rank
    import numpy as np
    cases=shapes()
    ref=rank.census()
    assert list(cases.items())==[(row['lengths'],(row['orbit'],row['parents'])) for row in ref]
    seeds=[3,20,21,-1,-2,-3]
    source_rows=[source(j) for j in seeds]
    assert source_rows==[rank.sources(j) for j in seeds]
    digs=np.array([[0]*9,[3,1,5,3,4,0,5,2,1],[1,1,2,0,1,1,1,0,2]],dtype=np.int8)
    test=np.empty((len(digs),37),dtype=np.uint32)
    out=np.empty(len(digs),dtype=np.uint32)
    dll=rank.lib()
    dll.prepare(len(digs),digs,test)
    result=[]
    for idx,L in enumerate(cases):
        data=geometry(L)
        for seed,rows in zip(seeds,source_rows):
            coeff,z=rank.blocks(L,seed)
            dll.values(len(digs),test,coeff,z,out)
            for i,row in enumerate(digs.tolist()):
                g=[1]+[v+1 for v in row]
                v=direct(L,data,g,idx+seed+i,rows)
                assert v==out[i],(idx,seed,i,v,out[i])
                result.append(v)
    details=dict(cases=len(cases),comparisons=len(result),nonzero=sum(bool(x) for x in result),
                 residues_sha256=sha256(json.dumps(result).encode()).hexdigest(),
                 no_parents=[i for i,(_,n) in enumerate(cases.values()) if not n])
    groups=[]
    for file,matrices in [('rank',source_rows[:3]),('dipole',source_rows[3:])]:
        recorded=json.loads((home/(file+'.json')).read_text())
        assert matrices==recorded['source_matrices']
        assert recorded['prime']==P and len(recorded['cases'])==54
        dets=[]
        for L,item in zip(cases,recorded['cases']):
            assert list(L)==item['lengths']
            d=reduce(item['coefficients_mod_p'])
            assert d and d==item['determinant']
            dets.append(d)
        groups.append(dict(minimum=min(dets),maximum=max(dets),checked=len(dets)))
    details['rank_tests']=groups
    return details


def integration():
    # Stream level-nine table to the independent cycle solver.
    path=home.parents[1]/'k5/tables/K5_q9.json'
    archive=json.loads((home/'rank.json').read_text())
    records=[]
    table=path.read_bytes()
    assert sha256(table).hexdigest()==archive['period_sha256']
    with tempfile.TemporaryDirectory() as work:
        exe=Path(work)/'cycle'
        subprocess.run(['c++','-O3','-std=c++17',str(Path(__file__).with_suffix('.cpp')),
                        '-o',str(exe)],check=True)
        with tempfile.TemporaryFile(mode='w+') as f:
            print(" "*1023,file=f)
            n=0
            for m in re.finditer(rb'\[\[[1-8](?:,[1-8]){9}\],"[^"]*",\{[^}]*\}\]',table):
                a,_,channels=json.loads(m[0])
                row=[]
                for ch in ('1','z3','z5'):
                    v=Fraction(channels.get(ch,0))
                    row.append(v.numerator*pow(v.denominator,-1,P)%P)
                print(*a,*row,file=f)
                n+=1
            assert n==136940
            del table
            for shape in archive['cases']:
                if shape['parents']:
                    continue
                L=shape['lengths']
                f.seek(0)
                print(geometry(L,False),*L,file=f)
                for seed in (3,20,21):
                    rows=source(seed)
                    for i,row in enumerate(rows):
                        if i!=4:
                            print(*(x if i<4 else x//P for x in row),file=f)
                assert f.tell()<1024
                print(' '*(1023-f.tell()),file=f)
                f.seek(0)
                out=subprocess.check_output([str(exe)],stdin=f,text=True)
                data=[list(map(int,s.split())) for s in out.strip().splitlines()]
                assert [x[0] for x in data]==shape['polynomial_nonzero_counts']
                assert [x[1:] for x in data]==shape['coefficients_mod_p']
                records.append(dict(index=shape['index'],lengths=L,rows=data))
    assert len(records)==4
    return dict(table_entries=n,records=records)


if __name__=='__main__':
    print(json.dumps(dict(exceptional=integration(),tests=check()),indent=2))
