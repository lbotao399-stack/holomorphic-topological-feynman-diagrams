"""First surviving current on the opposite pair of chains for all arm depths."""
from argparse import ArgumentParser
from fractions import Fraction as Q
from math import comb, prod
import json

from classification import HERE, cases, orientation, require
from integrate_towers import share
from period import period


def weight(k,p,difference,square):
    # No longitudinal offsets remain. Integrate the ordered difference and the free leads.
    tail = Q((1+(-1)**difference) if square else 1,(difference+1)*(difference+2))
    require(difference>=0 and k+2*p>=0,'Difference and lead powers')
    for i in range(k):
        rho = Q(k+i,2)+p
        tail *= share(k-i)/((rho+1)*(rho+2))
    return tail*(-Q(1,3) if square else 1)


def transfer(k,n,first,second):
    """Return coefficients after removing pi^(L/2), with the second multiplying pi^2."""
    h = (k+n-1)//2
    loops = k+n+3
    sign = orientation(55 if n else 6,k,n,first,second)
    # When n>0 the second terminal determinant and its n Jacobian factors give (-1)^(n+1).
    prefactor = (-sign if n else sign)*Q(prod(range(1,2*h+4,2)),2**(loops//2))
    out = {}
    for raised in range(1+(h%2==0)):
        dz = int(raised and first and not second)
        dr = raised-dz
        both = int(raised and first and second)
        scale = prefactor*(-Q(1,2) if both else 1)
        scale *= weight(k,n-h+dz,h+1+dz+both,first)
        scale *= weight(n,h+1-n+dr,h+1+dr,second)
        values = [Q(),Q()]
        degree = h+1+raised
        for j in range(degree+1):
            a,b = degree-j+1,j+1
            pair = period((a,b,Q(n+7,2)+dz,Q(k+7,2)+dr,b,a),Q(2*h+9,2)+raised)
            for t,x in enumerate(pair):
                values[t] += (-1)**j*comb(degree,j)*x
        require(any(values)==(degree%2==0),'Alternating scalar sum')
        name = 'bare' if not raised else 'terminal_longitudinal_times_Y2x' if both else 'Y3x' if dz else 'Y2x'
        out[name] = [str(v*scale) for v in values]
    require(any(map(Q,out[name])),'First witness must survive')
    return out


def run():
    old = json.loads((HERE/'values.json').read_text())
    rows = []
    for loops in range(4,23,2):
        for case in cases(loops):
            if case[0] not in (6,55):
                continue
            result = transfer(*case[1:])
            if str(loops) in old:
                row, = [r for r in old[str(loops)] if r['case']==list(case)]
                require(result['bare']==(row['polynomial'][0][2:] if row['polynomial'] else ['0','0']),
                        'General formula')
            rows.append(dict(loops=loops,case=case,values=result))
    return rows


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--write',action='store_true')
    path = HERE/'opposite.json'
    rows = run()
    text = json.dumps(rows,indent=2)+'\n'
    if parser.parse_args().write:
        path.write_text(text)
    else:
        require(text==path.read_text(),'Opposite-arm archive')
    print('Graphs',len(rows),'nonzero bare',sum(len(r['values'])==1 for r in rows))
