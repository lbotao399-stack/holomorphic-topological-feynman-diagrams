#!/usr/bin/env python3
"""Full ordinary evaluation of two individual bare q=4 eight-star graphs."""
import bz2,hashlib,json,re,subprocess
from concurrent.futures import ThreadPoolExecutor
from collections import Counter
from fractions import Fraction as F
import period_external_hoffman_rank_replay as Q
from period_ordinary_simple_pole_Fourier import master
from period_eight_star_cells_h0 import RAW as H0
from period_eight_star_cells_h1 import RAW as H1
from period_eight_star_cells_h2 import RAW as H2

def ordinary(rows):
    out=Counter()
    for (i,j,k,l,n,p,q),cs in rows:
        assert (i,j,k,l) in [(-1,0,-1,0),(-1,0,0,-1)]
        for word,c in master(n,p,q,l==-1).items():out[word]+=F(cs)*c
    return {k:v for k,v in out.items() if v}

def download(n,sz):
 u=f'https://www.nikhef.nl/~form/datamine/mzv/complete/mzv{n}.prc.bz2'
 def fetch(a):
  b=min(a+899999,sz-1)
  r=subprocess.check_output(['curl','-fsSL','--max-time','60','--retry','3','-r',f'{a}-{b}',u])
  assert len(r)==b-a+1,(a,b,len(r))
  return r
 with ThreadPoolExecutor(max_workers=6) as T:return b''.join(T.map(fetch,range(0,sz,900000)))

META=[("-228519844773103113299736952437157450590319621/11629258451583640819186428457022793976381440000000",{(1, 2, 0): F(-54123717603179107317739, 2555872279898050713600000), (1, 0, 1): F(-3154436555010599497353070299287, 82637229315347745087329280000000), (2, 1, 0): F(-17858771531996632943729, 1865748126800559665664000), (1, 1, 0): F(1483651804070559707791164989138996852707, 1923733216362684886910680665415680000000), (3, 0, 0): F(-693417203, 3598041807360), (2, 0, 0): F(1996597609461179604711080045608888236394979, 18936933806140187922055822353156605952000000), (1, 0, 0): F(2430579456164768444690718674817322392577, 863922650154371466240975224832000000000)}),("66847509617238987701723/47255414397965011049011200000",{(1, 2, 0): F(808997221, 1544690347200000), (1, 0, 1): F(-156962255224963, 154623503754720000000), (2, 1, 0): F(-190764757, 1771943803344000), (1, 1, 0): F(-248158079416719094289, 11144025162610179840000000), (3, 0, 0): F(19721, 11901391722000), (2, 0, 0): F(3640975414992541513033, 4026810101844706368192000000), (1, 0, 0): F(-7182557517061890871, 23379073767713664000000)}),("-516515379230358340373/1211677292255513103820800000",{(1, 2, 0): F(-1595727409, 12357522777600000), (1, 0, 1): F(-15263584304623, 47576462693760000000), (2, 1, 0): F(565021, 477061793208000), (1, 1, 0): F(2134156781205077357, 428616352408083840000000), (3, 0, 0): F(45479, 618872369544000), (2, 0, 0): F(-30487117367223913313, 309754623218823566784000000), (1, 0, 0): F(23275082879779091, 1027651594185216000000)})]
def evaluate(index):
    rc,mom=META[index+1] if index<2 else ("90018410694831907/542552193401599180800000",{(1, 2, 0): F(-938899459, 12357522777600000), (1, 0, 1): F(-6465716713723, 47576462693760000000), (2, 1, 0): F(3257167, 534309208392960), (1, 1, 0): F(55740143376147683, 18840279226728960000000), (3, 0, 0): F(-3581, 69872686884000), (2, 0, 0): F(-35573572267469783329, 333581901927963841152000000), (1, 0, 0): F(6644431431262003, 513825797092608000000)})
    RAW=(H0,H1,H2)[index]
    rat=F(rc)
    total={w:F(v) for w,v in RAW}
    assert len(total)==len(RAW)
    Q.FILES.update({'mzv14.prc.bz2':'20ccb929dd9f93953153f9da8af8a0c490d1877bc6ce641e6ba2a55393c1b6fd','mzv15.prc.bz2':'737ab40563ec6bcb0e64d7918de69588408c51428600d49a6a0677a355a8c747'})
    T=Q.load()
    asset=download(16,1610416)
    assert hashlib.sha256(asset).hexdigest()=='f6679fdf99501e55f5c895c9a46f14d384a79d4c1cba82e2d2e276ff51ee0245'
    for row in re.finditer(rb'Fill mzv16\(([^)]*)\)\s*=([^;]*);',bz2.decompress(asset)):
        x=tuple(map(int,row[1].split(b',')))
        T[x]=Q.parse(row[2].translate(None,b' \n\t\r'+bytes((92,))))
    V=ordinary([(wk,str(c)) for wk,c in total.items() if c])
    assert len(V)==1212 and max(map(sum,V))<=14
    wd=hashlib.sha256(json.dumps([(k,str(v)) for k,v in sorted(V.items())],separators=(',',':')).encode()).hexdigest()
    assert wd==('bb9976c1edd4e25aca5fda094297d17c27a7193dacf71e1c85ba646327576552','869bf4c1f4f036ace033f284366fd5a77a2dcead11d220ea909adff5eb553f54','ff36f8097f0a1516604a29243c0b0f0f3eb18f4ab6c8d5d948c524fe1a49dc7c')[index]

    U={(1,2,0):(12,'B120'),(1,0,1):(11,'B101'),(1,1,0):(10,'B11'),(2,0,0):(12,'B20'),(1,0,0):(8,'P64')}
    values=Q.values()
    E=Q.coords(Q.linear(*[(v,Q.z(*k)) for k,v in V.items()],*[(c,values[U[k][0]][U[k][1]]) for k,c in mom.items() if c and k in U]),T)
    for k,C in { (2,1,0):{(b'z2^3', b'z3', b'z5'): F(-5971968, 1), (b'z2^2', b'z3', b'z7'): F(62705664, 5), (b'z2', b'z3', b'z9'): F(470292480, 1), (b'z11', b'z3'): F(-819878436, 1), (b'z2^7',): F(109335829938176, 875875), (b'z2^3', b'z5z3'): F(15925248, 35), (b'z2', b'z5', b'z7'): F(79626240, 1), (b'z2', b'z9z3'): F(13271040, 1), (b'z3^3', b'z5'): F(8709120, 1), (b'z3', b'z5z3z3'): F(10450944, 1), (b'z5', b'z9'): F(-2301371808, 1), (b'z7^2',): F(-1753781794, 1), (b'z11z3',): F(-354162688, 1), (b'z9z5',): F(287731712, 3), (b'z5z3z3z3',): F(3981312, 1)}, (3,0,0):{(b'z2^8',): F(269919784280037408768, 9008374375), (b'z2^5', b'z3^2'): F(81489494016, 121), (b'z2^4', b'z3', b'z5'): F(67108995072, 11), (b'z2^4', b'z5z3'): F(150995238912, 275), (b'z2^3', b'z3', b'z7'): F(1206613573632, 77), (b'z2^3', b'z5^2'): F(-329267773440, 77), (b'z2^3', b'z7z3'): F(-72668233728, 77), (b'z2^2', b'z3', b'z9'): F(-5581135872, 1), (b'z2^2', b'z5', b'z7'): F(-8761076342784, 55), (b'z2^2', b'z9z3'): F(-21909749760, 1), (b'z11', b'z2', b'z3'): F(-6653326417920, 11), (b'z2', b'z5', b'z9'): F(-33044579389440, 11), (b'z2', b'z7^2'): F(-20239987415040, 11), (b'z11z3', b'z2'): F(-481670737920, 1), (b'z13', b'z3'): F(48803683936608, 55), (b'z11', b'z5'): F(38801088356256, 11), (b'z7', b'z9'): F(409548675170880, 121), (b'z13z3',): F(5988297703680, 11), (b'z11z5',): F(-7669867864320, 121), (b'z2', b'z9z5'): F(1178011607040, 11), (b'z3^3', b'z7'): F(-16311214080, 11), (b'z3^2', b'z5^2'): F(-27962081280, 11), (b'z3^2', b'z7z3'): F(6990520320, 11), (b'z3', b'z7z3z3'): F(31668019200, 11), (b'z3', b'z5z5z3'): F(-183570333696, 55), (b'z5', b'z5z3z3'): F(-43178655744, 11), (b'z7z3z3z3',): F(-115302113280, 11), (b'z5z5z3z3',): F(123666186240, 11), (b'z8z6z1z1',): F(48933642240, 11), (b'z3', b'z5', b'z5z3'): F(585252864, 1)}}.items():
     for mon,v in C.items(): E[mon]=E.get(mon,F(0))+mom[k]*v
    E={k:v for k,v in E.items() if v}
    E[()]=rat
    return E


def wt(mon):
    out=0
    for fac in mon:
        a,_,b=fac.partition(b'^')
        out+=sum(map(int,re.findall(rb'z(\d+)',a)))*int(b or b'1')
    return out

if __name__=="__main__":
    A,B,C=(evaluate(i) for i in range(3))
    for E,h in zip((A,B,C),('a5ad649a1aa8d00502ef54bbdae33821f2b449c7cfec622c6d18590ba4a22efc','a16c1421f9fe55668e53152b6fd2ad8dc41e6210acfae3e0ad58622cc09c12be','5252666c71adba920e8febf3834c0af7cf5cb98ec3896a40deb3c3b9ab41452d')):
        assert hashlib.sha256(json.dumps([(tuple(x.decode() for x in k),str(v)) for k,v in sorted(E.items())],separators=(',',':')).encode()).hexdigest()==h
        assert max(map(wt,E))==16 and not any(wt(k)==15 for k in E)
        print(h, len(E),flush=True)
    c0,c1=F(19721,11901391722000),F(45479,618872369544000)
    assert all(c1*A.get(k,0)==c0*B.get(k,0) for k in A.keys()|B.keys() if wt(k)==16)
    D14={(b'z2^3', b'z3', b'z5'): F(-5971968, 1), (b'z2^2', b'z3', b'z7'): F(62705664, 5), (b'z2', b'z3', b'z9'): F(470292480, 1), (b'z11', b'z3'): F(-819878436, 1), (b'z2^7',): F(109335829938176, 875875), (b'z2^3', b'z5z3'): F(15925248, 35), (b'z2', b'z5', b'z7'): F(79626240, 1), (b'z2', b'z9z3'): F(13271040, 1), (b'z3^3', b'z5'): F(8709120, 1), (b'z3', b'z5z3z3'): F(10450944, 1), (b'z5', b'z9'): F(-2301371808, 1), (b'z7^2',): F(-1753781794, 1), (b'z11z3',): F(-354162688, 1), (b'z9z5',): F(287731712, 3), (b'z5z3z3z3',): F(3981312, 1)}
    D16={(b'z2^8',): F(269919784280037408768, 9008374375), (b'z2^5', b'z3^2'): F(81489494016, 121), (b'z2^4', b'z3', b'z5'): F(67108995072, 11), (b'z2^4', b'z5z3'): F(150995238912, 275), (b'z2^3', b'z3', b'z7'): F(1206613573632, 77), (b'z2^3', b'z5^2'): F(-329267773440, 77), (b'z2^3', b'z7z3'): F(-72668233728, 77), (b'z2^2', b'z3', b'z9'): F(-5581135872, 1), (b'z2^2', b'z5', b'z7'): F(-8761076342784, 55), (b'z2^2', b'z9z3'): F(-21909749760, 1), (b'z11', b'z2', b'z3'): F(-6653326417920, 11), (b'z2', b'z5', b'z9'): F(-33044579389440, 11), (b'z2', b'z7^2'): F(-20239987415040, 11), (b'z11z3', b'z2'): F(-481670737920, 1), (b'z13', b'z3'): F(48803683936608, 55), (b'z11', b'z5'): F(38801088356256, 11), (b'z7', b'z9'): F(409548675170880, 121), (b'z13z3',): F(5988297703680, 11), (b'z11z5',): F(-7669867864320, 121), (b'z2', b'z9z5'): F(1178011607040, 11), (b'z3^3', b'z7'): F(-16311214080, 11), (b'z3^2', b'z5^2'): F(-27962081280, 11), (b'z3^2', b'z7z3'): F(6990520320, 11), (b'z3', b'z7z3z3'): F(31668019200, 11), (b'z3', b'z5z5z3'): F(-183570333696, 55), (b'z5', b'z5z3z3'): F(-43178655744, 11), (b'z7z3z3z3',): F(-115302113280, 11), (b'z5z5z3z3',): F(123666186240, 11), (b'z8z6z1z1',): F(48933642240, 11), (b'z3', b'z5', b'z5z3'): F(585252864, 1)}
    a0,a1=F(-190764757,1771943803344000),F(565021,477061793208000)
    assert {k:v for k,v in A.items() if wt(k)==16}=={k:c0*v for k,v in D16.items()}
    assert {k:v for k,v in B.items() if wt(k)==16}=={k:c1*v for k,v in D16.items()}
    assert {k:v for k,v in A.items() if wt(k)==14}=={k:a0*v for k,v in D14.items()}
    assert {k:v for k,v in B.items() if wt(k)==14}=={k:a1*v for k,v in D14.items()}
    assert c1/c0==F(45479,1025492)
    assert a1-c1/c0*a0==F(18347995663,3079109020443456000)
    print('Exact weight-16 cancellation, zero weight 15 and surviving weight-14 primitive verified.')

    u,v=F(18222125218583,353712660391314),F(-82101492929524,176856330195657)
    G=Q.linear((u,A),(v,B),(1,C))
    assert max(map(wt,G))==13
    w13={k:c for k,c in G.items() if wt(k)==13}
    assert w13[(b'z7z3z3',)]==F(-400855724192925275,137830170887405507511)
    assert w13[(b'z5z5z3',)]==F(3190811564575685189,689150854437027537555)
    ray={(b'z11',b'z2'):F(-2256,9295),(b'z13',):F(1145699777,1717716000),
         (b'z2^3',b'z7'):F(-72192,5010005),(b'z2^2',b'z9'):F(-266208,3578575),
         (b'z5',b'z5z3'):F(-15792,511225),(b'z5z5z3',):F(-448944,17892875),
         (b'z7z3z3',):F(2256,143143)}
    assert w13=={k:v*F(-400855724192925275,2172267351683189712) for k,v in ray.items()}
    assert len(G)==41
    print('All three bare graph evaluations and surviving weight-13 component passed.')
