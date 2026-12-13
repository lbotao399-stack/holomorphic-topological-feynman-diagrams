"""One pass through the three exterior forms, both integrations and the sign tests."""
from hashlib import sha256
import json
import sys

from flint import fmpq_mat
from controls import control,sector_data
from exterior import BASES,HERE,common,distinct,require
from nonzero import CASES,certificate
from single_sign import polynomial_exchange
from values import values
from direct import test


def summarize(eight):
    def rank(indices):
        rows = []
        for i in indices:
            sectors = eight[str(i)]['rows']
            require(polynomial_exchange(*sectors.values()),('Eight-loop exchange',i))
            for row in sectors.values():
                coefficients = {(a,b):(x,y) for a,b,x,y in row}
                labels = [(3,0),(3,1),(3,2),(4,0),(4,1),(5,0)]
                require(set(coefficients)<=set(labels),'Common pair factors')
                rows.append([z for k in labels for z in coefficients.get(k,('0','0'))])
        return fmpq_mat(rows).rank()
    require(rank(common.BASES)==6 and rank(distinct.BASES)==12,'Eight-loop ranks')
    require([j for v in eight.values() for j,row in v['rows'].items() if not row]==['54'],
            'Only the reflected split vanishes')
    print('eight-loop scalar orbits',sum(v['orbits'] for v in eight.values()))


def check(filename,data):
    text = json.dumps(data,indent=2)+'\n'
    require(text==(HERE/filename).read_text(),filename)
    print(filename,sha256(text.encode()).hexdigest())


def replay():
    controls,eight,signs = {},{},{}
    direct = []
    for i in BASES:
        sector = sector_data(i)
        def source(index):
            require(index==i,'Chart')
            return sector
        controls[str(i)] = control(i,source)
        if i in CASES:
            signs[str(i)] = certificate(i,source)
        direct.extend(test(i,sector))
        values(i,1,source)
        eight[str(i)] = values(i,2,source)
        print('complete',i,flush=True,file=sys.stderr)
    summarize(eight)
    check('controls.json',controls)
    check('nonzero.json',signs)
    check('eight.json',eight)
    check('direct.json',direct)


if __name__=='__main__':
    replay()
