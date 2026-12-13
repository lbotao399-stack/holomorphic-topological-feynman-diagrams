"""Local exterior coefficients for odd numbers of nested layers on K4.

The sign conversion from a labelled graph is separate. Run this file to
check the finite signed Pfaffians and the reduction to the two tensors.
"""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import factorial, prod
from pathlib import Path
import json

# Tensor name and number of mixed entries from the first and second arms.
MIXED = (('AO',1,0),('BO',0,1),('AAA',3,0),('AAB',2,1),('ABB',1,2),('BBB',0,3))


def require(condition,*info):
    if not condition:
        raise ArithmeticError(info)


def depth(k,n):
    if type(k) is not int or type(n) is not int or k<1 or n<0 or (k+n)%2==0:
        raise ValueError('Expected a positive depth k and nonnegative n with k+n odd')
    return k+n


def terms(k,n):
    """Yield (tensor, power of Phi, power of Psi, power of J, multiplicity).

    AO, BO, AAB and ABB include their three cyclic terms once, as in
    pfaffian.md. The universal factor and graph orientation are separate.
    """
    depth(k,n)
    for label,u,v in MIXED:
        for j in range((k-u)%2,min(k-u,n-v)+1,2):
            a,b = (k-u-j)//2,(n-v-j)//2
            count = factorial(k)*factorial(n)//(2**(a+b)*factorial(a)*factorial(b)*factorial(j))
            yield label,a,b,j,count


def factor(k,n):
    """Local Gaussian and ordering factor before the labelled graph sign."""
    return Q(1,2**((depth(k,n)+3)//2))


def canonical_sign(k,n):
    """Use only with the vertex and edge conventions specified in pfaffian.md."""
    depth(k,n)
    return -1 if n else 1


def orientation(k,n):
    """Read every differential in its original block order, before shuffling."""
    m = depth(k,n)
    # Chart order is T[0:5], all (X,S,u) triples, then four tails.
    tail = 5+3*m
    du = [7+3*j for j in range(m)]
    core = [0,1,2,3,4,5,6]+([5+3*k,6+3*k] if n else [tail+2,tail+3])
    x,y = [],[]
    for j in range(m):
        if j+1==k:
            h = tail
        elif j+1==m:
            h = tail+2
        else:
            h = 8+3*j
        x.append(h)
        y.append(h+1)
    # Isolate one coefficient of the nine-form. Its three residual
    # differentials come first, followed by the six chord differentials.
    slots = du+core[:3]+x+core[3:6]+y+core[6:]
    require(sorted(slots)==list(range(3*m+9)), 'chart order',k,n)
    inversions = sum(a>b for a,b in combinations(slots,2))
    require((-1)**inversions*Q(-1,2)**((m+3)//2)==factor(k,n), 'orientation',k,n)
    return inversions


def wedge_sign(i,j):
    return (-1)**sum((i>>(b+1)).bit_count() for b in range(j.bit_length()) if (j>>b)&1)


def direct_pfaffian(k,n):
    """Unsigned monomials in Phi,Psi,J with signed exterior coefficients.

    A mask encodes the ordered one-forms du, A, B and three independent
    pairs for Omega. The recursion keeps every Pfaffian and shuffle sign.
    """
    m = depth(k,n)
    A = [1<<(m+i) for i in range(3)]
    B = [1<<(m+3+i) for i in range(3)]
    O = [3<<(m+6+2*i) for i in range(3)]

    def entry(i,j):
        if j<m:
            a,b = i>=k,j>=k
            return (1<<i)|(1<<j),int(not b),int(a),int(a!=b),1
        if i<m:
            return (1<<i)|(A if i<k else B)[j-m],0,0,0,1
        h = 3-(i-m)-(j-m)
        return O[h],0,0,0,(-1)**h

    @cache
    def pf(rows):
        if not rows:
            return {(0,0,0,0):1}
        out = Counter()
        for j in range(1,len(rows)):
            mask,a,b,c,t = entry(rows[0],rows[j])
            for (v,x,y,z),s in pf(rows[1:j]+rows[j+1:]).items():
                if not mask&v:
                    out[mask|v,a+x,b+y,c+z]+=(-1)**(j-1)*t*s*wedge_sign(mask,v)
        return {g:w for g,w in out.items() if w}
    actual = pf(tuple(range(m+3)))
    pf.cache_clear()

    masks = {
        'AO':[a|o for a,o in zip(A,O)],
        'BO':[b|o for b,o in zip(B,O)],
        'AAA':[sum(A)],'BBB':[sum(B)],
        'AAB':[sum(A)-a+b for a,b in zip(A,B)],
        'ABB':[a+sum(B)-b for a,b in zip(A,B)],
    }
    expected = Counter()
    for label,a,b,j,count in terms(k,n):
        for idx,v in enumerate(masks[label]):
            canonical = (-1)**idx if label in ('AAB','ABB') else 1
            expected[v+2**m-1,a,b,j]+=canonical*count
    require(actual==expected, 'signed exterior coefficients',k,n)
    require(sum(map(abs,actual.values()))==prod(range(1,m+3,2)), 'pairing count',k,n)
    return len(actual)


def collapse(k,n):
    """Substitute B=w A, J=w Phi and Psi=w² Phi, including each cyclic summand."""
    m = depth(k,n)
    result = Counter()
    for label,a,b,j,count in terms(k,n):
        tensor = 'AO' if label.endswith('O') else 'AAA'
        result[tensor,a+b+j,2*b+j+label.count('B')]+=count*(3 if label in ('AAB','ABB') else 1)
    odd = prod(range(1,m+1,2))
    expected = {('AO',(m-1)//2,n):odd}
    if m>=3:
        expected['AAA',(m-3)//2,n] = (m-1)*odd
    require(result==expected, 'two-tensor reduction',k,n)
    return list(map(list,sorted([*key,value] for key,value in expected.items())))

def metric(k,n):
    """Direct D M^-1 D with exact rational coefficients and formal differentials.

    Only the logarithmic X derivatives are substituted. The initial arm
    blocks, mixed rows and core block are all assembled from D itself.
    """
    def plus(*forms):
        out = Counter()
        for form in forms:
            out.update(form)
        return {i:a for i,a in out.items() if a}

    def scale(c,form):
        return {i:c*a for i,a in form.items() if c}

    def pair(first,second):
        out = Counter()
        for i,a in first.items():
            for j,b in second.items():
                if i!=j:
                    out[min(i,j),max(i,j)] += (1 if i<j else -1)*a*b
        return {key:a for key,a in out.items() if a}

    m = depth(k,n)
    # Independent variables du_i, dlog(R X_1) on the two arms, and
    # the six differentials of a symmetric three by three Gram matrix.
    du = [{i:1} for i in range(m)]
    tau = [{m:1},{m+1:1}]
    Ginv = ((2,1,1),(1,3,0),(1,0,4))
    rows = ((1,-2,1),(2,1,1))
    dG = [[{m+2+min(i,j)*3+max(i,j):1} for j in range(3)] for i in range(3)]
    L = (Q(3,2),Q(7,3))
    K = (Q(-4,7),Q(5,8))
    S = (Q(11,5),Q(-4,3))
    through = list(S)
    fam = [0]*k+[1]*n
    u = [Q(2*i+3,5*i+11) for i in range(m)]
    x = [Q(3*i+4,8*i+9) for i in range(m)]
    b = [prod((1-u[j] for j in range(i) if fam[j]==fam[i]),start=Q(1)) for i in range(m)]
    g = [prod((x[j] for j in range(i+1,m) if fam[j]==fam[i]),start=Q(1)) for i in range(m)]
    h = [1/(L[t]*g[i]*b[i]*u[i]*(1-u[i])) for i,t in enumerate(fam)]
    norm = [h[i]*b[i] for i in range(m)]+[Q(1)]*3
    D = [[{} for j in range(m+3)] for i in range(m+3)]
    inverse = [(i,i,1/h[i]) for i in range(m)]
    for a in range(3):
        for c in range(3):
            D[m+a][m+c] = dG[a][c]
            inverse.append((m+a,m+c,Ginv[a][c]))
    for i,t in enumerate(fam):
        start = k if t else 0
        q = through[t]+K[t]*g[i]
        through[t] -= u[i]*q
        dlog_g = {} if i+1 in (k,m) else scale(-q/(u[i]*K[t]*g[i]),du[i])
        D[i][i] = scale(h[i],plus(tau[t],scale(-1,dlog_g),scale(1/(1-u[i])-1/u[i],du[i]),
                                  *(scale(1/(1-u[j]),du[j]) for j in range(start,i))))
        for j in range(start,i):
            D[i][j] = D[j][i] = scale(norm[i]/b[j+1],du[i])
        for a in range(3):
            D[i][a+m] = D[a+m][i] = scale(-norm[i]*rows[t][a],du[i])

    def expected(i,j):
        if i>=m:
            return plus(*(scale(Ginv[r][s],pair(dG[i-m][r],dG[s][j-m]))
                          for r in range(3) for s in range(3)))
        t = fam[i]
        left = [sum(rows[t][a]*Ginv[a][c] for a in range(3)) for c in range(3)]
        if j>=m:
            A = plus(scale(rows[t][j-m],tau[t]),*(scale(-left[a],dG[a][j-m]) for a in range(3)))
            return pair(du[i],A)
        value = sum(left[a]*rows[fam[j]][a] for a in range(3))
        if fam[j]==t:
            value += L[t]*S[t]/K[t]
        return scale(value,pair(du[i],du[j]))

    pairs = 0
    for i,j in combinations(range(m+3),2):
        raw = plus(*(scale(r,pair(D[i][a],D[c][j])) for a,c,r in inverse if r))
        actual = scale(1/(norm[i]*norm[j]),raw)
        require(actual==expected(i,j), 'metric',k,n,i,j)
        pairs+=1
    return pairs


def run():
    output = []
    for m in range(1,16,2):
        samples = []
        for k in range(1,m+1):
            n = m-k
            samples.append(dict(
                k=k,n=n, signed_coefficients=direct_pfaffian(k,n), metric_entries=metric(k,n),
                inversions=orientation(k,n), factor=str(factor(k,n)), conversion=canonical_sign(k,n),
                collapsed=collapse(k,n),
                terms_sha256=sha256(json.dumps(list(terms(k,n)),separators=(',',':')).encode()).hexdigest()))
        output.append(dict(loops=m+3,matchings_per_case=prod(range(1,m+3,2)),samples=samples))
        print(m+3,len(samples),sum(r['signed_coefficients'] for r in samples),flush=True)
    for m in (21,37,63,101):
        for k in range(1,m+1):
            orientation(k,m-k)
            collapse(k,m-k)
    return output


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    args = parser.parse_args()
    target = Path(__file__).with_suffix('.json')
    result = run()
    if args.write:
        target.write_text(json.dumps(result,indent=2)+'\n')
    else:
        require(result==json.loads(target.read_text()), 'receipt')
