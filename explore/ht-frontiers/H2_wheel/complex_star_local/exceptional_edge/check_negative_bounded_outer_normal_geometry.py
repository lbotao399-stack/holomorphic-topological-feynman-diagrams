import sympy as S
import sys,pickle
e,R,t,h=S.symbols("e R t h",real=True)
I=S.I; x=e*R*(1-t)/2;y=e*R*h;z=e*R*(1+t)/2;s=e*R;a=I;b=-(1+e)*(1+I)/2
U=lambda X,Y,Z:a*b*X*Y+a*X*Z+b*Y*Z
Q=-(1+e)*(t+I)*h/2+I*(1-t*t)/4
D=(1+e)*t*(1-s*h)/2+I*((1+e)*(1-s/2)*h-(1-e)/2-1/R+s*(1-t*t)/4)
assert S.cancel(U(x,y,z)-s**2*Q,extension=I)==0
assert S.cancel(U(1-x,1-y,1-z)-s*D,extension=I)==0
hU=(1-t*t)/(2*(1+e))
hV=((1-e)/2+1/R-s*(1-t*t)/4)/((1+e)*(1-s/2))
assert S.cancel(S.im(Q).subs(h,hU))==0
assert S.cancel(S.im(D).subs(h,hV))==0
assert S.cancel(hV-hU-1/(R*(1+e))-t*t/(2*(1+e)*(1-s/2)))==0
q0=Q.subs(e,0)
d0=t*(1-s*h)/2+I*((1-s/2)*h-S.Rational(1,2)+s*(1-t*t)/4)
assert S.cancel(D-d0-e*t*(1-s*h)/2-I*(e*(1-s/2)*h+e/2-1/R))==0
r=pickle.load(open(sys.argv[1],'rb'))
assert min(k[0]+k[1]+k[6] for k in r)==5
assert min(k[1]+k[2]+k[6] for k in r)==5
assert all(sum(k[:3])+2*k[6]+k[7]+k[8]+k[9] in (18,19) for k in r)
assert max(k[8]+k[9] for k in r)==7
print("PASS: exact finite-epsilon angular cut heights, same-point endpoint difference, and actual row margins")