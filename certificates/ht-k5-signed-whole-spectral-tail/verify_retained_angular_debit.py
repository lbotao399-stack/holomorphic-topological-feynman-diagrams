"""Replay only the eligible retained positive envelope cells; not full k1 or graph cubature."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from runpy import run_path
from sys import argv

root=Path(argv[1])
src=root/"ht_mixed_K5_EA_whole_k1_refined_Haar_sides.py"
mask=root/"ht_mixed_K5_EA_shape_only_k1_archive_deletion.py"
assert sha256(src.read_bytes()).hexdigest()=="31a67092c990b6fd231a2e5a50e7d3c16802f95be9705e2a76b3920d1d14d886"
assert sha256(mask.read_bytes()).hexdigest()=="52bda8448c6922cf3fc060fabe1bfc9a2e8669e5c9bff27ab10f23183c64528f"
assert sha256(Path(__file__).with_name("WEIGHTED_ANGLE_BOUND.md").read_bytes()).hexdigest()==(
    "5c740043ca3ebf9d7d9fb055d8f00511a0e6532e9eb3bc9e8a0082656076095d")
z=run_path(str(src),run_name="k1_selected_only")
elo,ehi,ch,sc,rootlo,ceil,sin2=(z[k] for k in ("elo","ehi","ch","sc","sqrtlo","cei","sin2"))
T=18
dd=10**15
xs=[F(i,T) for i in range(T+1)]
vs=[sin2(s) for s in xs]
groups=[0,0]
units=[0,0]
for k in range(32):
    rl,ru=F(k,20),F(k+1,20)
    for i in range(T):
        tl,tu=xs[i:i+2]
        for l in range(T):
            sl,su=xs[l:l+2]
            v0,v1=vs[l:l+2]
            pu=ru*(1-tl*tl)
            qu=ru*(1-(1-tu*tu)*v0)
            M=max(pu,qu)
            if M>F(4,5):
                continue
            du=ru*(1-(1-tu*tu)*(1-v1))
            dl=rl*(1-(1-tl*tl)*(1-v0))
            pl=rl*(1-tu*tu)
            ql=rl*(1-(1-tl*tl)*v1)
            if F(5,2)*max(pu,qu,du)-2*min(pl,ql,dl)<=F(2,3):
                continue
            group=int(M>F(1,2))
            groups[group]+=1
            # All selected cells use the low-coefficient branch of the original cap.
            a=ru*(1+(1-tl*tl)*(1-v0))/2
            A=ch(a)
            assert A<=F(9,4)
            score=A-1
            j=min(F(2,15)+(1-elo(-2*du))/10,F(22,7)*(F(1,16)-elo(-2*du)/64))
            vals=(1-elo(-2*pu))*(1-elo(-2*qu))*(ehi(du/2)-elo(-3*du/2))/8
            # The source uses (1-v1) with (1-tu^2) in the fourth sinhc factor.
            denom=rootlo(sc(rl)*sc(rl*tl*tl)*sc(rl*(1-tu*tu)*v0)*sc(rl*(1-tu*tu)*(1-v1)))
            common=ehi(-2*rl)*vals*j*2/(1+sl*sl)/denom
            assert common>0 and score>0
            units[group]+=ceil(common*score*dd)
assert groups==[1432,2210]
assert units==[97675686161359,652764338877826]
scale=6*F(1773,1000)*F(32,120)*F(".8053")
old=[F(v,dd*20*T*T)*scale for v in units]
save=old[0]*(1-F(".738"))+old[1]*(1-F(".837"))
assert save>0
assert F(".007950") < F(".007997")-save < F(".007951")
print("selected counts",groups,"unscaled archive integers",units)
print("eligible positive units (current Haar scale)",*[float(o) for o in old])
print("exact angular debit",save,float(save))
print("updated upper diagnostic",float(F(".007997")-save))
