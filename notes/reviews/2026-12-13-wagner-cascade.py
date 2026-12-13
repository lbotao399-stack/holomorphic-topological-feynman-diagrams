"""Independent checks for graph 337 and the spectator relations used in the cascade."""

import argparse
import importlib
import json
from itertools import combinations, product
from math import factorial, prod
from functools import cache
from collections import Counter
from pathlib import Path
from flint import fmpq as Q
from verify_20261213_bulk3_angular import check,digest

base = importlib.import_module('2026-12-13-wagner-bare')
import cascade

PAIRS = tuple(combinations(range(4),2))
LEFT = (3,4,4,4)
TOTAL = tuple(2*x for x in LEFT)


def shifts(c,d):
    """Read both charges and distance powers directly from the two ratios."""
    row = {}
    if c[3]!=c[0]:
        row[c,d] = c[3]-c[0]
    for i in (1,2):
        if not c[i]:
            continue
        for sign,reduced,lost in ((1,3,0),(-1,0,3)):
            C = list(c)
            C[i] += 1
            C[reduced] -= 1
            D = list(d)
            D[PAIRS.index(tuple(sorted((i,lost))))] -= 1
            D[2] += 1
            row[tuple(C),tuple(D)] = sign*c[i]
    return row


def embedded(c):
    """Embed the four spectator powers as a full convergent 7-point configuration."""
    r = tuple(16-x-y for x,y in zip(c,TOTAL))
    for x,y in product(range(-5,8),repeat=2):
        z = 9-r[3]-x-y
        d = (x,y,r[0]-x-y,z,r[1]-x-z,r[2]-y-z)
        if max(d)>7:
            continue
        if any(u+max(LEFT[i]+LEFT[j],c[i]+c[j])>=16 for (i,j),u in zip(PAIRS,d)):
            continue
        row = shifts(c,d)
        if all(max(v+e)<=7 and all(u+max(LEFT[i]+LEFT[j],v[i]+v[j])<16
                                   for (i,j),u in zip(PAIRS,e)) for v,e in row):
            return d,row
    raise ArithmeticError(('No strict embedding',c))


def ratio(c,d,row,T):
    """Compare the shifted integrands with the ordinary divergence before integration."""
    anchors = ((0,0,0),(1,0,0),(2,1,0))
    delta = lambda x,y: tuple(a-b for a,b in zip(x,y))
    dot = lambda x,y: sum(a*b for a,b in zip(x,y))
    norm = lambda x,y: dot(delta(x,y),delta(x,y))
    u = [norm(a,T) for a in anchors]+[1]
    v = [norm(anchors[i],anchors[j]) if j!=3 else 1 for i,j in PAIRS]
    direct = 16-2*sum(Q(c[i]*dot(delta(T,anchors[0]),delta(T,a)),u[i])
                      for i,a in enumerate(anchors))
    expanded = sum(k*prod(Q(s)**(a-b) for a,b,s in zip(c+d,C+D,u+v))
                   for (C,D),k in row.items())
    check(direct==expanded,(c,T))
    return str(direct)


def spectator():
    data = []
    for j,i,m in product(range(-5,8),range(-5,7),range(-5,7)):
        c = (j,i,m,16-j-i-m)
        if c[-1]>=8:
            continue
        d,row = embedded(c)
        margin = min(base.full_condition(LEFT,LEFT,v,e,1) for v,e in [(c,d),*row])
        check(margin>0,(c,d,'strict triples'))
        expected = {e:w for (v,e),w in row.items()}
        check(len(expected)==len(row),c)
        check(any(eq==expected for a,b,eq in cascade.spectator(TOTAL,d)
                  if a==b==LEFT),(c,d,'missing row'))
        tests = [ratio(c,d,row,t) for t in ((1,2,3),(-2,3,1))]
        data.append((c,d,sorted(row.items()),margin,tests))
    check(len(data)==286,'Spectator charge count')
    return dict(equations=len(data),nonzero_shifts=sum(len(t[2]) for t in data),
                least_margin=min(t[3] for t in data),digest=digest(data))


def harmonic_checks():
    """Exact finite tests of all radial coefficients before taking the infinite sums."""
    checked = 0
    for s in range(1,21):
        raw = Q(0)
        triangle = Counter()
        for n,m in product(range(1,s+1),repeat=2):
            l = 2*s-n-m
            if not 1<=l<=s:
                continue
            left = set(range(abs(n-m),n+m-1,2))
            right = set(range(abs(l-2),l+1,2))
            mult = len(left&right)
            check(mult==2-sum(u==s for u in (n,m,l)),(s,n,m,l))
            factors = [(Q(2,u**2),Q(1,u)) for u in (n,m,l)]
            for bits in product((0,1),repeat=3):
                k = sum(bits)
                raw += mult*prod(t[b] for t,b in zip(factors,bits))*Q(factorial(k),s**(k+1))
            for a,b in ((2,2),(1,2),(1,1)):
                triangle[a,b] += Q(mult,n**a*m**b)
            checked += 1
        H = [sum((Q(1,n**a) for n in range(1,s)),Q(0)) for a in range(5)]
        nested = [sum((Q(1,n**a*m) for n in range(1,s) for m in range(1,n)),Q(0))
                  for a in range(4)]
        check(triangle[1,1]==2*H[2],s)
        check(triangle[1,2]==2*H[3]-2*nested[2]-H[1]/s**2,s)
        check(triangle[2,2]==2*H[4]-8*nested[3]-4*H[1]/s**3,s)
        check(raw==12*Q(triangle[2,2])/s**3+36*Q(triangle[1,2])/s**4+36*Q(triangle[1,1])/s**5,s)
    return checked


def dual(t):
    word = letters(t)[::-1].translate(str.maketrans('01','10'))
    return charges(word)


def letters(t):
    return ''.join('0'*(x-1)+'1' for x in t)


def charges(s):
    return tuple(len(x)+1 for x in s[:-1].split('1'))


@cache
def mix(s,t,merge):
    if not s or not t:
        return Counter([s+t])
    out = Counter()
    for i,c in mix(s[1:],t,merge).items():
        out[s[:1]+i] += c
    for i,c in mix(s,t[1:],merge).items():
        out[t[:1]+i] += c
    if merge:
        for i,c in mix(s[1:],t[1:],merge).items():
            out[(s[0]+t[0],)+i] += c
    return out


def zeta_identity():
    """Prove four times the weight-seven relation using admissible sums only."""
    factors = (((2,),(2,3),216),((2,),(3,1,1),864),((2,),(3,2),462),
               ((2,),(4,1),-54),((2,),(5,),-63),((3,),(2,2),-216),
               ((3,),(3,1),-492),((3,),(4,),21))
    target = {(3,4):96,(3,3,1):-384,(4,3):288,(4,2,1):-288,
              (5,2):288,(6,1):-336,(7,):-42}
    rem = Counter(target)
    for a,b,c in factors:
        for t,n in mix(a,b,True).items():
            rem[t] -= c*n
        for w,n in mix(letters(a),letters(b),False).items():
            rem[charges(w)] += c*n
    for t,n in tuple(rem.items()):
        check(sum(t)==7 and t[0]>=2 and n+rem[dual(t)]==0,t)
    return dict(triangle_indices=harmonic_checks(),relations=factors,
                target=[[t,n] for t,n in sorted(target.items())],
                coefficients_checked=len(rem))


def calibration():
    bank,source = base.first.calibrate()
    unit = base.integrate([[0,0,0,0,1,3,0,0,'','-1/2']],(bank,source),'unit')
    check(unit['channels']=={'z3*z3':'36'},unit)
    extra = zeta_identity()
    source['cubic'] = {(3,0,0,0):Q(1)}
    bank.insert('cubic',source['cubic'],{'z3*z3':144,'z7':-42})
    check(len(bank.rows)==126,'Cubic control')
    return (bank,source),dict(unit=unit,fourier=extra)


def build(row,proof,master):
    check(proof['index']==337 and proof['channels']==row['channels'],'Wagner total')
    check(row['terminals']['terms']==proof['terminal_terms'],'Count')
    check(proof['endpoint_plane_sha256']==row['endpoints']['digest'],'Endpoint shape')
    check(proof['products_sha256']==row['products']['digest'],'Product shape')
    check(proof['terminal_sha256']==
          '305299ade5409ce7bc9854c92062b95b61dc9296231536a9056fa876a7c1fec2',
          'Term stream')
    return dict(master=master,spectator=spectator(),contacts=proof['endpoint']['contacts'],
                stream=proof['terminal_sha256'],row=row,bounds=base.path.distances([row]))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive',type=Path)
    root = parser.parse_args().archive
    proof = json.loads((root/'337.wagner.json').read_text())
    bank,master = calibration()
    row = base.audit(337,root,bank)
    print(json.dumps(build(row,proof,master),sort_keys=True,indent=1))


if __name__=='__main__':
    main()
