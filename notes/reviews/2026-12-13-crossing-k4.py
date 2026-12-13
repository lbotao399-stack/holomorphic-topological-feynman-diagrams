"""Reciprocal odds evaluation of the t=z=0 face from its recorded normal."""
import json
from pathlib import Path

import sympy as S


def same(left, right):
    assert S.cancel(left-right) == 0, (left, right)


def second_trace(field,variables,G):
    x,y,z,s,v = variables
    trace = sum(S.Rational(value, field['scale']) *
                S.prod(a**int(b) for a,b in zip(variables, powers.split()))
                for powers,value in field['terms'][1].items())
    a,b,c,d = S.symbols('a b c d')
    sub = {x:1/a, y:0, z:1/b, s:1/c, v:1/d, t:0}
    mass = a*b*c*d
    den = G**3*(x+y+v)
    same(G.subs(sub)*mass,a+b+c+d)
    same(G.diff(y).subs(sub)*mass,(a+b)*(c+d))
    same(G.diff(t).subs(sub)*mass,(a+d)*(b+c))
    same(((a+b+c+d)**3*trace.subs(sub))/(mass*den.subs(sub)), 33*a+21*b-42*c)
    w = S.symbols('w')
    primitive = S.pi*w/2-w**2-(S.pi/4-w)*S.sin(2*w)+S.cos(2*w)/2
    assert S.simplify(primitive.diff(w)-2*S.sin(w)**2*(S.pi/2-2*w))==0
    return 24*(primitive.subs(w,S.pi/4)-primitive.subs(w,0))


def face():
    data = (Path(__file__).resolve().parents[2] /
            'explore/line-defects/4d-cs-crossing/fourth/k4/t-field.json')
    field = json.loads(data.read_text())
    assert field['variables'] == ['x', 'y', 'z', 's', 'v']
    variables = S.symbols('x y z s v')
    x,y,z,s,v = variables
    G = S.Matrix([[x+y+v,-v,-x],[-v,s+t+v,-t],[-x,-t,x+z+t]]).det()
    trace = sum(S.Rational(value, field['scale']) *
                S.prod(a**int(b) for a,b in zip(variables, powers.split()))
                for powers,value in field['terms'][2].items())
    sub = {t:0,z:0,y:1}
    D = (1+s)*(1+v)-1
    same(G.subs(sub), x*D)
    same(G.diff(y).subs(sub), x*(s+v))
    same(G.diff(t).subs(sub), D+(s+1)*x)
    normal = trace.subs(sub)/x**3
    same(normal, v**2*(8*s**2-s*v-15*s-v))
    w,h = S.symbols('w h')
    X = D*w**2/(1-(1+s)*w**2)
    same((X.diff(w)/(X+1+v))**2/(X*(D+(1+s)*X)), 4/(1+v-w**2)**2)
    sub = {s:1/r-1, v:1/h-1}
    # Coefficient of atanh(p) after the x integral and both substitutions.
    jac = 2*p/(r**3*h**2)
    density2 = (4*(normal*jac/D**3)**2/((s+v)*(1+v))).subs(sub).subs(h,p**2/r)
    W = (1-p**2/r)**2*(p**2*(8/r-30+23*r)-r)
    same(density2, (4*W/(p*C**3))**2 / Delta)
    return W, second_trace(field, variables, G)


def moments(W):
    A,B = S.symbols('A B')
    same(Delta.subs(r,p**2/r), p**2*Delta/r**2)
    same(Delta.subs(r,p**2), p**2*C)
    same(Delta.subs(r,1), C)
    same(Delta+r*Delta.diff(r)/2, 2*r**2-3*p**2*r+p**2)
    M = {0:A, 1:B*(1-p)+p**2*A}
    M[2] = ((1-p**3)*B+3*p**2*M[1]-p**2*A)/2
    for j in range(3):
        M[-j-1] = M[j]/p**(2*j+1)
    coefficients = {i:S.expand(W).coeff(r,i) for i in M}
    same(W, sum(a*r**i for i,a in coefficients.items()))
    value = 4*sum(a*M[i] for i,a in coefficients.items())/(p*C**3)
    U,V = 4*(8-5*p)/(1+p)**3, -4*(14+1/p)/(1+p)**3
    same(value, U*A+V*B)
    return U,V


def end(U,V,ty):
    R = (20*p-6)/(1+p)**2
    same(U, R.diff(p))
    u = S.symbols('u')
    q = (1-u**2)/(1+u**2)
    same(1-q**2, (2*u/(1+u**2))**2)
    same(q.diff(u), -4*u/(1+u**2)**2)
    same(-2*R.subs(p,q)/u, 13*u**3+6*u-7/u)
    same(-2*(R/p+V*C).subs(p,q)/(1+u**2), 39*u**2-27+20/(1-u**2))
    odd = (1-S.Rational(1,4))*S.zeta(2)
    log_part = -S.Rational(39,9)+27-20*odd
    hyperbolic = 13*S.Rational(1,3)+6*S.Rational(1,2)-7*odd
    tz = log_part+hyperbolic
    same(ty, 3*(4*odd-4))
    total = -ty-tz
    same(tz, 30-27*S.pi**2/8)
    same(total, 15*S.pi**2/8-18)
    return dict(log=log_part, artanh=hyperbolic, tz=tz, ty=ty, t=total)


def residual(values):
    # Scalar relation from the summed boundary and the swap calculation.
    w = S.pi**2
    z3 = S.zeta(3)
    xv = 15*w**2/16-4*w-49*z3/4-S.Rational(81,2)
    opposite = -(xv+values['t'])/6
    J,A,B,C,D,L = S.symbols('J A B C D L')
    u = -2*A+3*J/(16*w)-5*w/256-7*z3/(64*w)+S.Rational(23,384)+45/(32*w)
    v = 4*B-2*C-D+9*J/(16*w)-3*L/(8*w)-15*w/128+7*z3/(16*w)+S.Rational(1,3)+61/(8*w)
    swap = 5*w**2/48+7*z3/12-23*w/72-S.Rational(15,2)
    sub = {J:32*w*A/3+swap, B:(1/(4*w)-S.Rational(1,48)-2*A-2*C-D)/4,
           L:opposite-16*w*(-2*A+2*C+D)/3}
    same(u.subs(sub), 0)
    same(v.subs(sub), 0)
    values.update(opposite=opposite,u=0,v=0)


def ranks(values):
    n = S.symbols('N', positive=True)
    w = S.pi**2
    gamma = n**2/144+n**2/(48*w)+S.Rational(1,24)
    x = S.Rational(1,2)
    full = (n**2*(-x**3/8+3*x**2/8-x/4)+3*x**2/8-x+S.Rational(13,24)
            +(S.Rational(5,12)-x/4)/n**2+1/(24*n**4))/n**2
    raw = full-4*gamma*(1+1/n**2-x)/n**2
    low = -S.Rational(35,576)-1/(24*w)
    same(full,-S.Rational(3,64)+13/(96*n**2)+7/(24*n**4)+1/(24*n**6))
    same(raw,low+(S.Rational(7,288)-1/(12*w))/n**2+1/(8*n**4)+1/(24*n**6))
    assert full.subs(n,2) == S.Rational(3,512) and full.subs(n,3) < 0
    assert S.Rational(7,288)-S.Rational(1,108)>0
    assert raw.subs({n:2,S.pi:4})<0
    values.update(corrected_max=full.subs(n,2), corrected_next=full.subs(n,3),
                  ordinary_max=S.expand(raw.subs(n,2)), ordinary_inf=low)


if __name__ == '__main__':
    p,r,t = S.symbols('p r t')
    C = 1-p**2
    Delta = r**2-2*p**2*r+p**2
    W,ty = face()
    values = end(*moments(W),ty)
    residual(values)
    ranks(values)
    print(json.dumps({key:str(value) for key,value in values.items()},indent=2))
