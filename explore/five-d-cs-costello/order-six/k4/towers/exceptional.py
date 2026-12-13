"""Exceptional split square. Exact polynomial identities for the voltage coordinates."""
from math import prod
import json

import sympy as sp

from classification import HERE, require
from core import pencils
from base import CTX,T,c,d,r,s,y,z


def check_coefficient():
    a,b,U,N,Z,R,level = pencils(3)
    require(level==5 and not b.degrees()[-1],'Level and longitudinal degree')
    t0,t1,t2,t3,t4,t5 = T
    A = t0*t3*t5
    B = t0*t1*(t3+t4+t5)
    C = t4*t5*(t0+t1+t3)
    D = t1*t3*t4
    G = (t0+t1)*(t4+t5)+t3*(t0+t1+t4+t5)
    require(U==A+B+C+D+G*t2,'Core determinant')
    M = (A-D)*r-(A+C)*(1-s)
    F = (A-D)*r-(A+C)*s+B+D
    require(N==M*c,'Ordinary voltage')
    part = CTX.from_dict({e:v for e,v in a.terms() if e[10:]==(2,1)})
    require(part.degrees()[7]<=1,'Longitudinal mean')
    centered = 2*part+(1-2*y)*part.derivative('y')
    require(centered==-2*c**2*d*t2**3*t3*t5*z*M*F,'Factored coefficient')

    a,b,U,N,Z,R,level = pencils(5)
    H = A+B+C+D
    W = H-(B+D)*(1-r)-(C+D)*s
    require(level==5 and U==H+t2*G and N==-c*W,'Placement 5 voltage')
    require((B+D)*(C+D)-D*H==t0*t1*t4*t5*G,'Strict quotient')
    part = CTX.from_dict({e:v for e,v in a.terms() if e[10:]==(2,0)})
    require(part.degrees()[7]<=1,'Second longitudinal mean')
    centered = 2*part+(1-2*y)*part.derivative('y')
    multiplier = t2**3*t1*t4
    V = D*U*(1-r)*s
    require(centered==c**2*multiplier*z*(4*V-W*(2*(C+D)*s+t2*G)),'First pencil')
    require(b==-c**3*z**2*multiplier*t2*V*W,'Second pencil')


def check_chart():
    p,q,x,w = sp.symbols('p q x w')
    f = 1-x-w
    den = x*(1-x)*f*(1-w)*w
    times = ((1-p)/x,(1-q)/(1-x),(q-p)/f,p/(1-w),q/w)
    a,b,e,g,h = times
    G = (a+b)*(g+h)+e*(a+b+g+h)
    A,B,C,D = a*e*h,a*b*(e+g+h),g*h*(a+b+e),b*e*g
    H = A+B+C+D
    require(all(sp.cancel(expr)==0 for expr in
                (H-G,C+D-p*H,A+C-q*H,G*den-x*w*(q-p)-f*q*(1-p))),
            'Ordered voltage identities')
    radial = sp.Matrix(times)
    jac = radial.row_join(radial.jacobian((p,q,x,w)))
    ratio = sp.cancel(jac.det(method='domain-ge')*den/G)
    require(ratio in (-1,1),'Projective voltage Jacobian')
    t,u = sp.symbols('t u')
    Q,P = u/(1+u),t*u/(1+t*u)
    W = Q*(1-P)
    require(sp.cancel(sp.Matrix((P,Q)).jacobian((t,u)).det()-W**2/u)==0,'Cross ratio Jacobian')
    return int(ratio)


def verify():
    check_coefficient()
    sign = check_chart()
    data = json.loads((HERE/'values.json').read_text())
    for loops in (6,10):
        h = (loops-4)//2
        row, = (v for v in data[str(loops)] if v['case']==[3,2*h+1,0,True,False])
        a,b = next((sp.Rational(v[2]),sp.Rational(v[3])) for v in row['polynomial']
                   if v[:2]==[h+2,1])
        # The elementary Archimedean bounds suffice to fix the exact sign.
        upper = max(a+b*sp.Rational(p,q)**2 for p,q in ((223,71),(22,7)))
        require(upper<0,'Signed polynomial')
        row, = (v for v in data[str(loops)] if v['case']==[5,2*h+1,0,True,False])
        a,b = next((sp.Rational(v[2]),sp.Rational(v[3])) for v in row['polynomial']
                   if v[:2]==[h+2,0])
        upper = max(a+b*sp.Rational(p,q)**2 for p,q in ((223,71),(22,7)))
        require(upper<0,'Signed placement 5 polynomial')
    return dict(placements=[3,5],radial_sign=sign,checked_loops=[6,10])


if __name__=='__main__':
    print(verify())
