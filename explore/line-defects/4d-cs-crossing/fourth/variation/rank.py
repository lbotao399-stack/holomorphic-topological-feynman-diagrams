"""Rational certificates for rank and sign changes in the fourth-order coefficient."""
import json
from pathlib import Path

import sympy as s

N, x, t = s.symbols('N x t')


def certificate():
    data = json.loads(Path(__file__).with_name('variation.json').read_text())
    p, a = (24*N**4*s.sympify(form, locals={'N':N,'x':x}) for form in data['quantum_P_I'])
    entries = dict(exchange=p, identity=a, symmetric=a+p, alternating=a-p)
    answer = {}
    for key,entry in entries.items():
        # Shift by three in rank. All nonzero coefficients must have one sign.
        poly = s.Poly(s.cancel((1+t)**3*entry.subs(x,t/(1+t))),t)
        assert poly.degree()==3
        rows = []
        for k in range(4):
            c = poly.nth(k)
            at_two = int(c.subs(N,2))
            shifted = s.Poly(c.subs(N,N+3),N).all_coeffs()
            assert at_two and shifted[-1] and all(u*shifted[-1]>=0 for u in shifted)
            rows.append(dict(power=k,at_two=at_two,from_three=list(map(int,reversed(shifted)))))
        for vals in ([r['at_two'] for r in rows],[r['from_three'][0] for r in rows]):
            assert sum(a*b<0 for a,b in zip(vals,vals[1:]))==1
        answer[key] = rows
    tests = {}
    for key,entry in [('exchange',p),('identity',a)]:
        value = s.cancel(entry.subs(x,1/N))
        coeff = s.Poly(value.subs(N,N+3),N).all_coeffs()
        assert all(c<0 for c in coeff)
        tests[key] = list(map(int,reversed(coeff)))
    assert p.subs({N:2,x:s.Rational(1,2)})==0
    assert a.subs({N:2,x:s.Rational(1,2)})==9
    assert s.expand(a+p-(a-p)-2*p)==0
    return dict(scale='24*N**4',increasing_powers=answer,at_reciprocal_rank=tests)


if __name__=='__main__':
    print(json.dumps(certificate(),indent=2))
