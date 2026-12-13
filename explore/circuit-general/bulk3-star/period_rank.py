"""The period coefficient rank for a single, fixed holomorphic index."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import combinations
import json
from math import comb

from flint import fmpq_mat, fmpq, nmod_mat
import sympy as sp

from solve import HERE, ROWS, STARS, W5, check

FRAME = ((1,2,3),(1,3,2),(2,1,3))
X = sp.symbols('x y z')
x,y,z = X


def reduction(frac,p):
    return int(frac.p)*pow(int(frac.q),-1,p)%p


def projective(p):
    yield from ((1,a,b) for a in range(p) for b in range(p))
    yield from ((0,1,a) for a in range(p))
    yield 0,0,1


def modular(data,d):
    # A primitive integral representative of a rational point stays
    # nonzero over every prime field. One successful prime suffices.
    for p in sp.primerange(29,132):
        try:
            first,second,third = [nmod_mat([[reduction(t,p) for t in row]
                                            for row in array],p) for array in data]
        except ValueError:
            continue
        count = 0
        for a,b,c in projective(p):
            if (a*first+b*second+c*third).rank() < d:
                break
            count += 1
        else:
            check(count==p*p+p+1, "Projective field coverage")
            return dict(prime=p, full_rank_points=count)


def coefficient_matrix(data,d):
    # Constant row operations preserve the rank of every specialization.
    m = sp.Matrix(16,3*d,lambda e,j:sp.Rational(str(data[j%3][e][j//3])))
    reduced,pivots = m.rref()
    return sp.Matrix(len(pivots),d,lambda i,j:sum(X[a]*reduced[i,3*j+a] for a in range(3)))


def basis(m,k):
    # The row-reduced coefficient vectors generate exactly the same
    # vector space of homogeneous polynomials as all k-by-k minors.
    polys = [sp.Poly(m.extract(a,b).det(),*X,domain=sp.QQ)
             for a in combinations(range(m.rows),k) for b in combinations(range(m.cols),k)]
    mons = [x**i*y**j*z**(k-i-j) for i in range(k+1) for j in range(k-i+1)]
    matrix = sp.Matrix([[p.coeff_monomial(v) for v in mons] for p in polys])
    reduced, pivots = matrix.rref()
    return list(reduced[:len(pivots),:]*sp.Matrix(mons))


def primitive(polynomial):
    p = sp.Poly(polynomial,*X,domain=sp.QQ)
    return sp.factor(p.clear_denoms(convert=True)[1].primitive()[1].as_expr())


def locus(data,d):
    m = coefficient_matrix(data,d)
    report = []
    for k in reversed(range(1,d+1)):
        forms = basis(m,k)
        row = dict(rank_below=k, dimension=len(forms))
        if len(forms)==comb(k+2,2):
            row["all_degree_k_monomials"] = True
            report.append(row)
            break
        row["forms"] = [str(primitive(f)) for f in forms]
        # Rational points have exactly one of the three listed chart types.
        for label,sub,free in (("x_one",{x:1},(y,z)),("x_zero_y_one",{x:0,y:1},(z,))):
            gb = sp.groebner([f.subs(sub) for f in forms],*free,domain=sp.QQ,order='lex')
            row[label] = [str(primitive(g)) for g in gb]
        row["point_001"] = all(f.subs({x:0,y:0,z:1})==0 for f in forms)
        report.append(row)
    return report


def check_graph(i):
    file = HERE/f"graph_{i:03}.json"
    graph = json.loads(file.read_text())
    check(graph["index"]==i and graph["original"]==ROWS[i],"Input")
    channels = ('1','z3','z5')+(('z7',) if i in W5 else ())
    d = len(channels)
    tensor = graph["first_current_coefficients"]
    check(len(tensor)==16 and all(len(edge)==3 for edge in tensor),"All entries required")
    check(all(set(c)<=set(channels) for edge in tensor for c in edge),"Channel outside bound")
    data = [[[fmpq(tensor[e][a].get(w,"0")) for w in channels] for e in range(16)] for a in range(3)]
    mats = [fmpq_mat(a) for a in data]
    check(all(m.rank()>0 for m in mats),"Missing first-index slice")
    cert = modular(data,d)
    row = dict(index=i, weights=[0,3,5,7][:d], input_sha256=sha256(file.read_bytes()).hexdigest())
    if cert:
        row.update(cert)
    else:
        row["rank_loci"] = locus(data,d)
    # The columns of a single invertible source frame work on every graph.
    for direction in FRAME:
        a,b,c = direction
        M = a*mats[0]+b*mats[1]+c*mats[2]
        check(M.rank()==d,("Common frame failure",i,direction))
    M = mats[0]+2*mats[1]+3*mats[2]
    check(M.rank()==d,("Common direction",i))
    ids = []
    for j in range(16):
        block = fmpq_mat([[M[e,h] for h in range(d)] for e in ids+[j]])
        if block.rank()>len(ids):
            ids.append(j)
        if len(ids)==d:
            break
    check(block.det()!=0, "No period basis")
    row.update(edges=ids, determinant=str(block.det()))
    return row


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("indices",nargs='*',type=int)
    args = parser.parse_args()
    check(sp.Matrix.hstack(*(sp.Matrix(v) for v in FRAME)).det()==-6,"Source determinant")
    cubic = 609644414366080875*z**3+1949853722362525575*z**2-3460240305958916990*z-275883806594585912
    check(sp.Poly(cubic,z).LC()%59 and all(cubic.subs(z,i)%59 for i in range(59)),"Graph 242 cubic")
    conic = (844181044882929603*x**2+1094042894183184810*x*y-229573171013940825*x*z
             +60549265175141100*y**2+887100832070401160*y*z)
    hessian = sp.hessian(conic,X).det()
    check(hessian!=0,"Singular conic")
    rows = [check_graph(i) for i in (args.indices or sorted(STARS))]
    print(json.dumps(dict(frame_columns=FRAME, hessian_218=str(hessian), cubic_prime_242=59, direction=[1,2,3], full_everywhere=[r["index"] for r in rows if "prime" in r],
                         by_chart=[r["index"] for r in rows if "rank_loci" in r], graphs=rows),indent=2))
