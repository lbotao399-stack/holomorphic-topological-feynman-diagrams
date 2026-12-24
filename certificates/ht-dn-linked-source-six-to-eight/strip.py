from base import *

def main():
    rows,masses=modes()
    assert F(124,122)*F(123,121)**3*F(18,123)<F(1,6)
    et=F(6,5)*(2*122*F(121,2)**3*3**121/f(60)+123*F(122,2)**3*3**122/f(61))
    assert et<F(1,10**12)
    etlo=F(8,7)*(2*42*F(41,2)**3/f(20)+43*F(42,2)**3/f(21))
    assert F(44,42)*F(43,41)**3*F(2,43)<F(1,8) and etlo<F(1,10**12)
    jt=F(8**62,f(62))/(1-F(64,63*64))
    assert jt<F(2,10**18)
    tails=[iv(-q*jt,q*jt) for q in (1,1,2,8)]
    h_cache={}; l_cache={}
    def cell(a,b,hl,hh):
        assert 6<=a<b<=8 and F(1,16384)<=hl<hh<=3
        if (a,b) not in l_cache:
            l_cache[a,b]=[iv(a**(2*j)/f(2*j),b**(2*j)/f(2*j)) for j in range(31)]
        if (hl,hh) not in h_cache:
            if hh<=1:
                hr=iv(hl,hh)
                h_cache[hl,hh]=[[add(horner(p[:41],hr),iv(-etlo,etlo)) for p in row] for row in rows]
            else:
                assert hl>=1
                m=(hl+hh)/2; w=(hh-hl)/2; h=iv(m)
                inc=iv(-2*w/m,2*w/m)
                block=[]
                for j,row in enumerate(rows):
                    center=[add(horner(p,h),iv(-et,et)) for p in row]
                    # D^3G bound needed only for the midpoint slope of D²G.
                    # |D^4 A|<=Fubini(4)=75 times modal mass.
                    center.append(iv(-75*masses[j],75*masses[j]))
                    block.append([add(add(v,mul(center[k+1],inc)),
                                      iv(-q*w*w*masses[j]/(2*hl*hl),q*w*w*masses[j]/(2*hl*hl)))
                                  for k,(v,q) in enumerate(zip(center,(14,58,326,2314)))])
                h_cache[hl,hh]=block
        out=list(tails)
        for u,r in zip(l_cache[a,b],h_cache[hl,hh]):
            out=[add(x,mul(u,y)) for x,y in zip(out,r)]
        H,G,DG,D2G=out
        return H,sub(mul(H,DG),mul(G,G)),sub(mul(H,D2G),mul(G,DG))
    visits=0; counts={'J+':0,'J-':0,'DJ-':0}
    def prove(a,b,x,y,d):
        nonlocal visits
        visits+=1
        if visits>40000:raise SystemExit('UNRESOLVED 40000-cell cap')
        H,J,DJ=cell(a,b,x,y)
        tag='J+' if J[0]>0 else 'J-' if J[1]<0 else 'DJ-' if DJ[1]<0 else None
        if H[0]>0 and tag:
            counts[tag]+=1
            print(tag,a,b,x,y,H,J,DJ,d,flush=True);return
        if d==12:raise SystemExit('UNRESOLVED '+str((a,b,x,y,H,J,DJ)))
        if b-a>=2*(y-x):
            m=(a+b)/2;prove(a,m,x,y,d+1);prove(m,b,x,y,d+1)
        else:
            m=(x+y)/2;prove(a,b,x,m,d+1);prove(a,b,m,y,d+1)
    for l in range(32):
        a,b=6+F(l,16),6+F(l+1,16)
        for k in range(16):prove(a,b,F(1,16384)+F(16383*k,262144),F(1,16384)+F(16383*(k+1),262144),0)
        for k in range(32):prove(a,b,1+F(k,16),1+F(k+1,16),0)
    print('PASS middle',visits,counts,'scale',S)
if __name__=='__main__':main()
