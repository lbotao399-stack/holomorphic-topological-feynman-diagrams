"""Tree map on symmetric transverse fields and one elliptic leg."""

from collections import Counter
from itertools import combinations_with_replacement, permutations, product
import json

from sympy import Matrix, Rational, diag, diff, eye, expand, factor, symbols

from cubic import physical


def check(test, why):
    if not test:
        raise ArithmeticError(why)


def allowed():
    """Count possible targets by charge before imposing tensor symmetries."""
    result = Counter()
    entries = list(physical())
    for field, twice_mass, q, _ in entries:
        if twice_mass < 0 or twice_mass % 2:
            continue
        # c has charge zero, X has charge four. Each derivative
        # has charge +2, 0 or -2. No upper truncation is needed.
        for extra in range(-twice_mass,twice_mass+1,2):
            n, rem = divmod(q-extra,4)
            if not rem and n>=0:
                result[field,n,extra]+=1
    check(len(entries)==1386 and {name for name,_,_ in result}==
          {'metric','C','spinor_ghost','psi*'},'Physical target list')
    check([(n,extra,m) for (name,n,extra),m in result.items()
           if name=='psi*' and n>0]==[(1,-2,5)],'Top spinor')
    check(max(n for _,n,_ in result)==2,'Metric powers')
    return [[*key,n] for key,n in sorted(result.items())]


def contractions():
    """All ordinary index pairings with the elliptic endomorphism."""
    V = range(5)
    J = diag(0,0,0,0,1)
    fields = [eye(5)[:,i]*eye(5)[:,j].T+eye(5)[:,j]*eye(5)[:,i].T
              for i,j in combinations_with_replacement(range(4),2)]
    for X in fields:
        check(X*J==J*X==0*J and X.T==X,'Matrix action')
        for Y in fields:
            for i in V:
                rest = [k for k in V if k!=i]
                check(sum((-1)**sum(u>v for a,u in enumerate(p) for v in p[a+1:])
                          *X[p[0],p[1]]*Y[p[2],p[3]] for p in permutations(rest))==0,
                      'Four antisymmetric slots')
    # Three upper slots on X and J. Assign two to the derivative
    # and to the lower slot of J. The last slot is the output.
    rows = []
    for order in permutations(range(3)):
        images = []
        for X,d in product(fields,range(4)):
            out = [0]*5
            for i,j in product(V,repeat=2):
                k,l,m = [(i,j,4)[a] for a in order]
                out[m]+=X[i,j]*(k==d)*(l==4)
            images.append(out)
        rows.append(Matrix(images).T)
    divergence = Matrix.hstack(*(X[:,d] for X,d in product(fields,range(4))))
    check(all(r==divergence or r.is_zero_matrix for r in rows),'All derivative pairings')
    check(divergence.rank()==4 and sum(r==divergence for r in rows)==2,'Trace coefficients')
    return dict(rank=4,kernel=divergence.cols-4,images=[int(r==divergence) for r in rows])


def bracket():
    u,v,b,c,k,z,y = symbols('u v b c k z y')
    x = diag(u,v*(z-u*y))
    g = Matrix.vstack(Matrix.hstack(0*eye(2),eye(2)),Matrix.hstack(eye(2),-2*b*x))
    lift = Matrix.vstack(b*x,eye(2))
    check((lift.T*g*lift).is_zero_matrix,'Null frame')
    curvature = diff(b*x[1,1],y)+b*x[0,0]*diff(b*x[1,1],z)
    check(expand(curvature-u*v*b*(b-1))==0,'Commutator')
    mixed = curvature.subs(b,1+k*c).expand().coeff(c,1)
    check(mixed==u*v*k,'Absent first variation')
    # Verify the three metric averages independently by interpolation.
    lengths = [Rational(1),Rational(2),Rational(1,2)]
    matrix = Matrix([[x**s for x in lengths] for s in (-8,0,8)])
    weights = matrix.inv()[:,1]
    check(list(weights)==[Rational(i,65025) for i in (65537,-256,-256)],'Three metrics')
    return dict(commutator=str(factor(curvature)),elliptic=str(mixed),
                interpolation=list(map(str,weights)))


if __name__=='__main__':
    print(json.dumps(dict(targets=allowed(),derivatives=contractions(),tree=bracket()),
                     sort_keys=True,indent=1))
