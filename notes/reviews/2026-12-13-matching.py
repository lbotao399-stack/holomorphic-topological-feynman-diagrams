"""Independent matching audit using grounded positions and sign masks."""
from fractions import Fraction as F
from itertools import permutations
from math import comb,prod
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
from subprocess import check_output,run
import json
import runpy
import sys

from flint import fmpz_mat

HERE=Path(__file__).resolve()
old=runpy.run_path(str(HERE.with_name("2026-12-13-ternary.py")))
SRC=old["SRC"]
sys.path.insert(0,str(SRC))
from tri import tri,orientation,chord,diags,flips
from matching import assignments,forests,patterns,interiors


def matching():
    def choose(left):
        if not left:
            yield ()
            return
        i,*rest=left
        for j in rest:
            for q in choose([k for k in rest if k!=j]):
                yield ((i,j),)+q
    yield from choose(range(3,9))


def disk(T,rng):
    # Integer t and homogeneous harmonic positions after common denominator clearing.
    E=diags(T)
    t={e:rng.randrange(1,16384) for e in E}
    D={i:rng.randrange(1,16384) for i in range(3,9)}
    L=fmpz_mat(9,9)
    for (i,j),v in t.items():
        L[i,i]+=v
        L[j,j]+=v
        L[i,j]-=v
        L[j,i]-=v
    A=fmpz_mat([[L[i,j] for j in range(3,9)] for i in range(3,9)])
    X=fmpz_mat([[-L[i,j] for j in (1,2)] for i in range(3,9)])
    Z,det=A.solve(X),int(A.det())
    assert det>0
    points=[(0,0),(det,0),(0,det)]+[tuple(int(Z[i,r]*det) for r in (0,1)) for i in range(6)]
    def area(w):
        (x,y),(s,u),(a,b)=[points[i] for i in w]
        return (s-x)*(b-y)-(a-x)*(u-y)
    assert all(area(w)>0 for w in T)
    def jump(i,e,r):
        return points[sum(e)-i][r]-points[i][r] if i in e else 0
    eq=[[jump(i,e,r) for e in E] for r in (0,1) for i in range(3,9)]
    assert all(sum(b*t[e] for b,e in zip(row,E))==0 for row in eq)
    s=orientation(T)
    rows=list(assignments(T))
    inside=list(interiors(T))
    for mat in matching():
        if not t.keys()>=set(mat):
            continue
        mate=[next(j+i-a for i,j in mat if a in (i,j)) for a in range(3,9)]
        tight=[]
        for i,j in enumerate(mate,3):
            e=chord((i,j))
            tight.append([(int(L[i,i])+D[i])*(e==g)-t[e]*(i in g) for g in E])
        jac=-s*int(fmpz_mat(tight+eq).det())
        total=0
        for roots,sign,v,p in forests(T,mate,s,rows):
            total+=sign*prod(area(v[i])*(D[i+3] if i==j else t[chord((i+3,j+3))])
                             for i,j in enumerate(p))
        assert total==jac,(jac,total,T,mat)
        count,lines=patterns(T,mate,s,rows,inside)
        yield mat,count,lines,jac


def prepare(out):
    rng=Random(240313)
    n=terms=tests=plus=minus=zero=adjacent=0
    for T in tri(6):
        g=set(diags(T))
        if not any(set(mat)<=g for mat in matching()):
            continue
        s=orientation(T)
        for U in flips(T):
            h=set(diags(U))
            x,=g-h
            y,=h-g
            assert s*orientation(U)*(-1)**(sorted(g).index(x)+sorted(h).index(y))==-1
            adjacent+=1
        for mat,count,lines,jac in disk(T,rng):
            print(len(lines),*(i for v in T for i in v),*(i for e in mat for i in e),file=out)
            for root,sg,triples in lines:
                print(root,sg,*(i for t in triples for i in t),file=out)
            n+=1
            terms+=count
            tests+=len(lines)
            plus+=jac>0
            minus+=jac<0
            zero+=jac==0
    return dict(shapes=n,forests=terms,filtered=tests,signs=[plus,minus,zero],flips=adjacent)


def price_inputs():
    items=list(map(int,(SRC/"matching.txt").read_text().split()))
    perm=list(permutations(range(3)))
    shapes={"0"}
    for k in range(6):
        shapes={t[:j]+"1000"+t[j+1:] for t in shapes for j,b in enumerate(t) if b=="0"}
    group={t:min(old["turn"](t,p) for p in perm) for t in shapes}
    fees=dict(zip(sorted(set(group.values())),items[731:],strict=True))
    tree=sum(fees[g]*old["probability"](t) for t,g in group.items())*720
    costs=(F(sum(items[:720]),720),sum(a*b for a,b in zip(items[720:731],old["area"](6),strict=True)),tree)
    yield " ".join(map(str,items[:731])),costs
    for t,g in sorted(group.items()):
        yield f"{int(t,2)} {fees[g]}",None


def pair_square():
    # arctan(1/2)+arctan(1/3) = pi/4, even number of terms gives a lower bound.
    pi0=sum(F(4*(-1)**j,(2*j+1)*k**(2*j+1)) for k in (2,3) for j in range(28))
    head=coeff=H=F()
    last=F(1)
    for r in range(1,65):
        upper=6*r*r+3*r+1-r**3*(pi0*pi0-6*H)
        assert 0<upper<last
        last=upper
        H+=F(1,r*r)
        a=F(2*4**r,r*r*comb(2*r,r))
        head+=a*upper
        coeff+=a
    assert head>coeff*last
    return (head-coeff*last)/(pi0*pi0)+last


def run_check():
    with TemporaryDirectory() as temp:
        exe=Path(temp)/"pack"
        inp=Path(temp)/"terms"
        source=HERE.with_name("2026-12-13-ternary.cpp").read_text()
        header,main,_=source.partition("int main()")
        assert main
        (Path(temp)/"orientation.hpp").write_text(header)
        run(["g++","-O3","-std=c++17","-I",temp,"-fsanitize=signed-integer-overflow","-fno-sanitize-recover=all",
             str(HERE.with_suffix(".cpp")),"-o",str(exe)],check=True)
        with inp.open("w") as out:
            for txt,value in price_inputs():
                if value is not None:
                    costs=value
                print(txt,file=out)
            data=prepare(out)
        with inp.open() as stream:
            report=list(map(int,check_output([str(exe)],stdin=stream,text=True).split()))
    saved=json.loads((SRC/"matching.json").read_text())
    assert report[:4]==[saved[k] for k in ("labelled_candidates","orbits","largest_square_sum","gap")]
    assert list(map(str,costs))==saved["prices"]
    mean=(F(report[3],6)+sum(costs))/100
    assert mean==F(saved["mean_square_sum_bound"])
    second=pair_square()
    top=F(409,250)
    assert 15*mean*second**3<top**2
    return dict(local=data,counts=report,costs=list(map(str,costs)),mean=str(mean),
                pair_second_ceiling_1e9=-((-second*10**9)//1),upper=str(top))


if __name__=="__main__":
    print(json.dumps(run_check(),indent=2))
