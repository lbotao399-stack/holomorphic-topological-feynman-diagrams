"""Cross-check all shortened orientation tests and the weighted square estimates."""
from collections import Counter
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import json
import runpy
from subprocess import run, check_output
import sys
from tempfile import TemporaryDirectory

HERE=Path(__file__).resolve()
MATCH=HERE.with_name("2026-12-13-matching.py")
mat=runpy.run_path(str(MATCH))
SRC=mat["SRC"]
sys.path.insert(0,str(SRC))
import star_bounds as stars


old=mat['old']
def price_inputs():
    items=list(map(int,(SRC/"star_bounds.txt").read_text().split()))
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


def compile_at(temp,exe):
    old=HERE.with_name("2026-12-13-ternary.cpp").read_text().partition("int main()")[0]
    (temp/"orientation.hpp").write_text(old)
    code=MATCH.with_suffix(".cpp").read_text().partition("    map<Mask,vector<Disk>> pool;")[0]
    code=code.replace("int main(){","vector<long long> derive_masks(){")+"    return price;\n}\n"
    (temp/"order-masks.hpp").write_text(code)
    run(["g++","-O3","-std=c++17","-I",str(temp),"-fsanitize=signed-integer-overflow",
         "-fno-sanitize-recover=all",str(HERE.with_suffix(".cpp")),"-o",str(exe)],check=True)


def angular_square(r):
    # Upper bound for the uniformly averaged caps. All omitted binomial terms are negative.
    p=sum(F(4*(-1)**j,(2*j+1)*k**(2*j+1)) for k in (2,3) for j in range(31))
    width=b=F(1)
    for k in range(1,1025):
        b*=F(r*(k-1)-1,r*k)
        width+=b/(2*k+1)
    a=F(2*r*r,(r+1)*(2*r+1))**r
    e=F(r,r+1)**r
    d=e*width**r/4
    u=F(r*r,(r+1)*(r+2))**r
    def extra(z):
        return -F(7,2)*z**(r+2)/(r+2)+4*z**(r+1)/(r+1)-z**r/r
    gain=r*(F(1,2)**(r+3)/(r+2)+extra(F(3,4))-extra(F(1,2)))
    assert 0<gain<F(r,2*(r+2))
    value=1-F(6*r,r+1)*a+F(3*r,r+2)*(d-e/2+2*e*e)-gain*(3*e-12*e*e+6*u+6*d)
    return value*F(1 if r==3 else 9,r**r)*p**(r-1)/2**(3*r-1)


def replay():
    with TemporaryDirectory() as tmp:
        temp=Path(tmp)
        exe=temp/"pack"
        compile_at(temp,exe)
        terms=temp/"cases"
        with terms.open("w") as f:
            for text,c in price_inputs():
                if c is not None:
                    costs=c
                print(text,file=f)
            raw=stars.conditions
            counts=Counter()
            def check(*args):
                groups=raw(*args)
                for t in groups or []:
                    for sign,vs in t:
                        counts[len(vs)]+=1
                return groups
            stars.conditions=check
            sizes=[stars.emit(f,r) for r in (3,5)]
        with terms.open() as f:
            out=check_output([str(exe)],stdin=f,text=True)
    rows=[list(map(int,row.split())) for row in out.splitlines()]
    saved=json.loads((SRC/"star_bounds.json").read_text())
    assert sizes==saved["layouts"]
    assert [row[1] for row in rows[:2]]==saved["assignments"]
    assert [row[-1] for row in rows[:2]]==saved["maxima"]
    assert rows[2]==[saved["orbits"],saved["gap"]]
    mean=(F(rows[2][1],6)+sum(costs))*F(3,100)
    assert str(mean)==saved["three_leaf_mean_square_sum"]
    assert list(map(str,costs))==saved["prices"]
    b,c=map(angular_square,(3,5))
    pair=mat["pair_square"]()
    ceil=[-((-m*10**12)//1) for m in [pair,b,c]]
    high3=F(1465334,10**6)
    high5=F(32422,10**6)
    assert 0<60*mean*F(ceil[0]*ceil[1],10**24)<high3**2
    assert 0<6*rows[1][-1]*F(ceil[2],10**12)<high5**2
    return dict(rows=rows,sizes=sizes,triples=sorted(counts.items()),prices=list(map(str,costs)),
                mean=str(mean),ceilings_1e12=ceil,tops=list(map(str,(high3,high5))))


if __name__=="__main__":
    print(json.dumps(replay(),indent=2))
