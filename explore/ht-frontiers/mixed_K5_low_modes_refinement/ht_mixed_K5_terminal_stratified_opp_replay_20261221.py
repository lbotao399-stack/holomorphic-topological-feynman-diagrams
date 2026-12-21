from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from sys import argv
here=Path(__file__).parent
code=(here/'ht_mixed_K5_finite_spare_integer_replay_20261221.py').read_bytes()
assert sha256(code).hexdigest()=='375223870bc6a8f52dd7ae19047d360b813faee338c20366f0c889aad4ed4400'
raw=code.decode().split('for h,eta,d,elo in')[0]
exec(raw)
orig=upper
a0=F('.000255664'); b0=F('.00019175'); pi_hi=F('3.141592653589794')
p0=pi_hi/(2*64*128)
assert pi_hi/(2*48*128)<a0 and p0/(1-p0*p0/2)<b0
assert 1-(b0/a0)**2*(1-a0*a0)<F(4,9)
a,h,e=map(Q,[a0,b0,'.018'])
P=128*root(pi); Cb=2*fourth(Q('.45'),5)
bb=root(1-h*h)
prem=8*pi*root(pi)*h
B=Q('.013575737059226562'); K=Q('.15372523759298970')
far=(1+s3+pi/2)/(2*pi)
A=1/(2*s2); C=root(2/s3)/(2*s2); E=far/s2
hr=h*root(h); h25=hr*h
M=A*h+2*C*hr/3+E*h*h/2
W=2*A*h25/5+C*h**3/3+2*E*h25*h/7
Mfl=fourth(Q('1/2'))*2*hr/3
caOpp=1/(2*(1+bb/2)); c5Opp=1/(2*(1-s3/2)); kOpp=bb*(1-pi*pi/108)
lg=13*logInv(Q('.5'))+logInv(h*8192/3)
opNear=(2/pi)*caOpp*caOpp*c5Opp*(2/root(kOpp))*h**4/4*(lg+Q('.25'))
opFar=h**3/6
Wnew=opNear+opFar

cap=lambda one,two: one if one.h<=two.h else two

def Fh(e):return e*e*(logInv(e)+Q('.5'))
def Kw(e):return (3/(2*e)-2+e/2-logInv(e))/s2
def outside_low(eta):
    S0=Q('1/4')
    coef=[Q('1/2'),fourth(2/s3)/2,far]
    lp=Q(0); powers=[0,1,4]
    for a,k in zip(coef,powers):
        alpha=Q(2)+Q(k)/4
        z=fourth(eta,8+k)/alpha
        term=z*(logInv(S0)+coef[0]*(logInv(eta/S0)+1/alpha))
        for b,j in zip(coef[1:],powers[1:]):
            beta=Q(j)/4; ep=fourth(eta,j)
            term=term+b*z*((fourth(S0,j)-ep)/beta+ep/(alpha+beta))
        lp=lp+a*term
    return P*M*(pi*s2*lp/4+(eta*eta/2-eta**4/4)/(s2*pi))

def band_prep(l,u):
    fd=Fh(u)-Fh(l)
    kw=Kw(l)-Kw(u)
    rk=cap(K,fd/s2)
    rb=cap(B,fd/4)
    flank=cap(P*rk*Mfl,P*fourth(Q('1/2'))*2*s2*kw*fourth(Q(3),3)*h**3/3)
    opp=cap(cap(P*rk*M,P*2*s2*kw*W),P*2*s2*kw*Wnew)
    return kw,rk,rb,flank,opp
def band_trial(eta,d,prep):
    kw,rk,rb,flank,opp=prep
    c0=1/(2*(1+bb*(1-d*d/2)));kappa=bb*(1-d*d/12)
    r0=(h/eta)**2
    L=1/((1-2*r0)*(1-2*r0/(1-2*r0)**2))
    U=3/(2*eta)+1/(1-d)
    V=9/(2*eta**2)+1/(1-d)+1/(1-d)**2
    M2=expCap(U*d/8)**8*(U*U+V)
    c=2*root(c0)/root(kappa)*L*root(L)*(1+M2*h*h/(6*kappa))/(1-r0)
    excess=I(0,max(0,(c-1).h))*prem*rb
    ca=1/(2*(1+bb/2)); c5=1/(2*(1-s3/2)); ka=bb*(1-pi*pi/108)
    D=P*(2/pi)*fourth(ca,5)*fourth(1/ka,5)*c5
    Aold=D*rk*4/(3*d*root(d))*2*h25/5
    Anew=D*kw*2*s2*fourth(4/ka,3)*h**4/(6*d**3)
    return [excess,cap(Aold,Anew),flank,opp]

band=P*Cb*2*(a*root(a)-h*root(h))/3*(Fh(e)/s2)
band+=P*Cb*2*s2*fourth(Q(5),3)*Kw(e)*(a**3-h**3)/3
assert show(band,True)=='0.000000443803405614'
pin=F('20.124130058782959094')
old=F('.000130583773755414')

def one(l,u,d=None):
    eta=Q(F(l,1000)); upper=Q(F(u,1000)); prep=band_prep(eta,upper)
    if d:
        seq=(d,)
    else:
        seq=range(3,min(100,4*l)+1)
    seq=[j for j in seq if 3*j<12*l]
    vals=[(band_trial(eta,Q(F(j,1000)),prep),j) for j in seq]
    return min(vals,key=lambda z:sum(z[0],Q(0)).h)
if len(argv)>1 and argv[1]=='scan':
    tests=[[2,4,8,14,25,50,1000],[3,6,12,20,35,60,1000],[4,8,14,25,40,80,1000],
           [2,4,6,10,16,24,36,50,80,1000],[2,3,5,7,10,14,20,30,45,70,1000]]
    for S0 in tests:
        v=[one(l,u) for l,u in zip(S0,S0[1:])]
        full=prem*B+outside_low(Q(F(S0[0],1000)))+sum((sum(x,Q(0)) for x,j in v),Q(0))+band
        print(S0, [j for x,j in v],show(full,True),flush=True)
    raise SystemExit
S0=[2,4,8,14,25,50,1000]
ds=[4,8,16,28,50,80]
if len(argv)>1:
    S0=list(map(int,argv[1].split(',')));ds=list(map(int,argv[2].split(',')))
assert 2<=S0[0]<=30 and S0[-1]==1000 and all(a<b for a,b in zip(S0,S0[1:])) and len(ds)==len(S0)-1
v=[one(l,u,d) for l,u,d in zip(S0,S0[1:],ds)]
full=prem*B+outside_low(Q(F(S0[0],1000)))+sum((sum(x,Q(0)) for x,j in v),Q(0))+band
print("grid",S0,ds)
print("linear",show(prem*B,True),"low",show(outside_low(Q(F(S0[0],1000))),True),"band",show(band,True))
for (parts,d),l,u in zip(v,S0,S0[1:]):
    print(l,u,d,[show(p,True) for p in parts])
t=F(show(full,True))
print("terminal",show(full,True),"old-terminal gain",old-t)
print("public exact new upper",pin-old+t)
inter_F=F('20.124125926960406611')
inter_T=F('.000126451951202931')
assert pin-old+t==inter_F-inter_T+t
assert t<inter_T
print("accepted intermediate exact upper",inter_F,"further exact gain",inter_T-t)
