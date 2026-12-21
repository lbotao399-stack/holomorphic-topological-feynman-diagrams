#!/usr/bin/env python3
"""Independent exact validation of directed receipt budgets and exact prerequisite chain."""
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import re,json,sys
from stage_directed import transform,BASELINE_NAME
MOM='moments-90-95-95-110'
TOTAL=17**4
TAGS=tuple(f'R4C{k}' for k in range(8))
ORDERS=[90,95,95,110]
NODES='b73f34aad4abf71d75c3227a1b438611badb519ae326ecec87bf0b42dbc1cceb'
MOMENTS='4ce27121fbef0da0f329fcdbcce5783bb89d17a0e122f0f7620afcfbca41ffbf'
BASE=Path(__file__).resolve().parent

def sha(p):return sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_bytes())
def verify_prepared(prep,shared):
    assert __debug__
    m=prep/'post_prepared.sha256'; entries=[s.split('  ') for s in m.read_text().splitlines()]
    need={f'newton{k}.json' for k in TAGS}|{'raw_preflight.json','off_grid_1000003.json','off_grid_1000033.json','input_pins.json','anchor.json','moments_eval_portable.py'}
    assert len(entries)==len(need) and {n for h,n in entries}==need
    for h,n in entries:assert re.fullmatch('[0-9a-f]{64}',h) and sha(prep/n)==h,n
    h=dict((n,h) for h,n in entries)
    raw=read(prep/'raw_preflight.json')
    assert raw['kind']=='r4-readonly-preflight' and raw['rows']==11**4 and raw['tiles']==916 and raw['sourcePowers']==[0,1,2]
    assert raw['workerSHA']=='2d49519886a3d78802c645054737d515e81d70f4abcaa8cf580f13d1563e587a'
    manifest=raw['rawManifestSHA']
    assert re.fullmatch('[0-9a-f]{64}',manifest)
    for p in (1000003,1000033):
        d=read(prep/f'off_grid_{p}.json')
        assert (d['kind'],d['p'],d['widths'],d['channels'],d['rawManifestSHA'])==('r4-off-grid-passed',p,['11','4','13','6'],[0,1,2],manifest)
        assert d['tensors']==[h[f'newtonR4C{k}.json'] for k in range(3)]
    anchor=read(prep/'anchor.json')
    assert anchor['count']==TOTAL and anchor['exact_zero'] is True
    assert anchor['highTensorSHA']=={n:h[n] for n in (f'newtonR4C{k}.json' for k in range(3,8))}
    static=read(BASE/'high_pins.json'); pins=read(prep/'input_pins.json')
    assert set(anchor['pins'])==set(pins)==set(static)|{f'grid/newtonR4C{k}.json' for k in range(3)}
    for n,v in pins.items():
        if n in static:
            assert v==static[n] and sha(shared/n)==v['sha256'],n
        else:
            assert n.startswith('grid/newtonR4C') and h[n.split('/')[1]]==v['sha256']
        assert anchor['pins'][n]==v['sha256']
    for k,tag in enumerate(TAGS):
        name=f'newton{tag}.json'; z=read(prep/name)
        assert (z['kind'],z['k'],z['degree'],z['rawManifestSHA'])==('r4-pure-integrated-source',tag,16,manifest)
        assert z['definition']=='10^28 * 4^(-7) * [z^k] Q(4,4z,0)' and z['denominator']=='a^(23/2)d^7'
        assert int(z['scale'])>0 and len(z['P'])==TOTAL
        if k<3: assert z['scale']==str(64*4**(7-k))
        else:assert z['exactAnchorClosure'] is True
    src=shared/'ht_all_even_subleading_sinf1_20261221/moments_eval.py'
    assert (prep/'moments_eval_portable.py').read_bytes()==transform(src.read_bytes())
    assert sha(shared/BASELINE_NAME)=='a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0'
    t1=shared/'ht_even_definite_newton_20261221'
    assert sha(t1/'nodes.json')==NODES and sha(prep/(MOM+'.npy'))==MOMENTS
    assert sha(prep/(MOM+'.receipt.json'))==sha(t1/(MOM+'.receipt.json'))
    mrec=read(prep/(MOM+'.receipt.json'))
    assert (mrec['nodeSHA'],mrec['momentSHA'],mrec['orders'],mrec['shape'],mrec['L'])==(NODES,MOMENTS,ORDERS,[17]*4,[45,39,39,29])
    return h,manifest,sha(m)

def error_budget(C):
    errors=[]
    for ell,rho,N,R in zip((45,39,39,29),map(F,('4/3','21/16','21/16','51/40')),ORDERS,(23,27,27,35),strict=True):
        s=(rho-1)**2/(4*rho)
        lo,hi=1-s*(R-1),1+s*(R+1)
        assert 0<lo<hi
        errors.append(576*C*ell*(hi/lo)**19/(rho**(2*N-1)*(rho-1)))
    extra=C*6**4/(2**41-1)+F(1,10**100)
    return errors,extra

def box(prep,shared,dst):
    h,manifest,prepared=verify_prepared(prep,shared)
    result=[]; pins={}
    for tag in TAGS:
        name=f'newton{tag}.json'
        en=dst/(name+'.envelope.json')
        rp=dst/(f'newton{tag}.moments.90-95-95-110.json')
        e=read(en); d=read(rp)
        assert (e['kind'],e['k'],e['inputSHA'])==('definite-newton-envelope',tag,h[name])
        z=read(prep/name)
        a=int(e['aStar']); r=int(e['sqrtLower'])
        assert a==min(int(v)*9**bin(i).count('1') for i,v in enumerate(z['determinantRawA']))
        assert r*r<=a<(r+1)**2 and r>0 and 0<=e['pairedIndex']<19**4
        C=F(*map(int,e['C']))
        assert C==F(int(e['coeffNum']),int(e['coeffDen'])*int(z['scale'])*9**8*r) and C>=0
        assert (d['kind'],d['k'],d['tensorSHA'],d['momentSHA'],d['nodeSHA'],d['orders'])==('directed-newton',tag,h[name],MOMENTS,NODES,ORDERS)
        errors,extra=error_budget(C)
        assert list(map(F,d['analytic']))==errors and F(d['arithmetic'])==extra
        mid=F(d['center']); err=sum(errors)+extra
        low,high=map(F,(d['lower'],d['upper']))
        assert (low,high)==(mid-err,mid+err) and low<high
        result.append([str(low),str(high)])
        pins.update({en.name:sha(en),rp.name:sha(rp),name:h[name]})
    return dict(coefficients=result,t='1/4',normalization='10^28 r^-7 Q(r,rz,0)',rawManifestSHA=manifest,
                postPreparedSHA=prepared,anchorSHA=h['anchor.json'],nodeSHA=NODES,momentSHA=MOMENTS,pins=pins)
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    print(json.dumps(box(*map(Path,sys.argv[1:])),sort_keys=True))
