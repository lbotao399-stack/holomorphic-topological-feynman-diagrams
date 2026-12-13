"""Fresh current checks for 286 and direction ranks using all edges of two cubes."""
from argparse import ArgumentParser
from itertools import combinations
import json
from pathlib import Path
import sys

from flint import fmpq as Q, fmpq_mat as Matrix
import verify_20261213_bulk3_angular as previous

COLUMNS = ['1','z3','z5','z3*z3','z7']


def load(label,i):
    data = json.loads((previous.BULK/f'{label}_{i}.json').read_text())
    previous.check(data['index']==i and data['original']==previous.DATA[i],i)
    return data


def vector(d):
    previous.check(set(d)<=set(COLUMNS),d)
    return [Q(d.get(k,0)) for k in COLUMNS]


def rank(rows):
    return Matrix(rows).rank()


def blocks(d):
    """Use separate coefficient slots for x+y, y+z, y−x in Q^15."""
    bare = vector(d['bare_coefficient'])
    by_axis = {k:[] for k in 'rst'}
    for row in d['first_current_coefficients']:
        a,b,c = map(vector,row)
        by_axis['r'].append([(u+v-w)/2 for u,v,w in zip(a,b,c)])
        by_axis['s'].append(c)
        by_axis['t'].append([(-u+v-w)/2 for u,v,w in zip(a,b,c)])
    for j in 'rst':
        for k,block in by_axis.items():
            block.append(bare if k==j else [Q(0)]*5)
    whole = [a+b+c for a,b,c in zip(*by_axis.values(),strict=True)]
    previous.check(len(whole)==19 and rank(whole)==sum(map(rank,by_axis.values())),
                   'Coefficient blocks do not split')
    return by_axis


def rows_for(blocks,axes):
    return [row for a in axes for row in blocks[a]]


def ranks(d286,d307):
    first,second = blocks(d286),blocks(d307)
    extra = [vector(load('bare',i)['bare_coefficient']) for i in (236,288)]
    result = {}
    for n in range(1,4):
        for support in combinations('rst',n):
            a,b = rows_for(first,support), rows_for(second,support)
            joint = a+b
            v = rank(joint+extra)
            previous.check(v==5,(support,'Incomplete joint span'))
            result[''.join(support)] = dict(first=rank(a),second=rank(b),joint=rank(joint),
                                          with236=rank(joint+extra[:1]),
                                          with288=rank(joint+extra[1:]),all=v)
    certificates = {}
    for axes,block in zip(('286','307'),(first,second)):
        whole = [a+b+c for a,b,c in zip(*block.values(),strict=True)]
        certificates[axes] = dict(rank=rank(whole),blocks=[rank(r) for r in block.values()])
    return dict(columns=COLUMNS,certificates=certificates,support=result)


def single_edge(d286,d307):
    """Certify beta exponents and a common integer family for each supported edge."""
    sys.path.insert(0,str(previous.BULK))
    from direct import SparseEngine,polynomial_record
    original,bare = {},[]
    for d in (load('bare',236),d286,load('bare',288),d307):
        i = d['index']
        obj = SparseEngine(d['original'],tree=tuple(d['cycle_tree']))
        previous.check(polynomial_record(obj._bare)==d['original_numerator'],i)
        previous.check(d['original']['edges'][14:]==[[8,9],[10,11]],i)
        indices = {tuple(int(p[j])+1 for j in (14,15)) for p,_ in obj._bare.terms()}
        previous.check(indices=={(5,5)},(i,indices))
        original[str(i)] = len(obj._bare)
        bare.append(vector(d['bare_coefficient']))
    T = d307['first_current_coefficients']
    f = vector(T[15][1])
    det = Matrix(bare+[f]).det()
    previous.check(det and vector(T[14][1])==[-x for x in f],'Opposite slopes')
    proof = {}
    for e,dip in ((14,[1,-1,0]),(15,[0,0,1])):
        columns = list(map(vector,T[e]))
        flow = [sum(t*a for t,a in zip(dip,col)) for col in zip(*columns)]
        previous.check(flow==[3*b/8 for b in bare[-1]],'Dipole normalization')
        increments = [[int(i==j)+2*int(j==1) for j in range(3)] for i in range(3)]
        for t in range(4):
            frame = [[a+t*b for a,b in zip(dip,row)] for row in increments]
            previous.check(Matrix(frame).det()==t*t*(3*t+sum(dip)),'Frame determinant')
        slopes = []
        for row in increments:
            coeff = [sum(t*a for t,a in zip(row,col)) for col in zip(*columns)]
            slopes.append(Matrix(bare+[coeff]).det()/det)
        previous.check(all(x>0 for x in slopes) or all(x<0 for x in slopes),'Mixed slopes')
        proof[str(e)] = dict(dipole=dip,slopes=list(map(str,slopes)))
    return dict(original=original,indices=[5,5],determinant=str(det),edges=proof)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--cache',type=Path,help='Verify regenerated scalar and plane archives')
    parser.add_argument('--quick',action='store_true',help='Skip the last real integral')
    args = parser.parse_args()
    data = load('direct',286)
    expected = load('bare',286)['integrations']
    previous.check(data['integrations'][:1]==expected,'Different bare archive')
    previous.check([r['slot'] for r in data['integrations']]==[None,17,34,35,46],
                   'Different integration slots')
    previous.check(data['independent_slots']==[17,34,35,46,47]
                   and data['original']['edges'][15]==[10,11], 'Different dipole')
    previous.check(data['original']['S0']==[8,9,10,11],'Wrong sources')
    d307 = load('direct',307)
    current = data['first_current_coefficients']
    k,a,c,d = map(vector,(data['bare_coefficient'],current[5][2],current[11][2],current[15][1]))
    previous.check(all(8*w+x==4*y+12*z for x,y,z,w in zip(k,a,c,d)), 'Dependence on 286')
    result = ranks(data,d307)
    result['single_edge'] = single_edge(data,d307)
    calibration = None if args.quick else previous.calibrate()
    result['original'] = previous.inspect(286,args.cache,calibration,label='direct')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main()
