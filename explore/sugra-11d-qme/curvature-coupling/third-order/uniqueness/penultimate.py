"""Verify the square minors of two incoming maps at principal weight 15."""
import json
import subprocess
import sys
from collections import Counter
from pathlib import Path

base = Path(__file__).resolve().parent
prime = 104729


def determinant(matrix):
    answer = 1
    for i,row in enumerate(matrix):
        j = next(k for k in range(i,len(matrix)) if matrix[k][i])
        if i != j:
            matrix[i],matrix[j] = matrix[j],matrix[i]
            answer = -answer
        row = matrix[i]
        answer = answer*row[i] % prime
        inv = pow(row[i],-1,prime)
        for x in matrix[i+1:]:
            t = x[i]*inv % prime
            if t:
                x[i:] = [(a-t*b) % prime for a,b in zip(x[i:],row[i:])]
    assert answer
    return answer


def test(e, size, binary):
    lines = (base/f"minor{e}.txt").read_text().splitlines()
    assert len(lines) == 2*size
    data = [f"{e} {size}"]
    for line in lines[:size]:
        mark,u,v,w,n,*rest = map(int,line.split())
        assert 0<n<=12 and len(rest)==4*n and u not in (v,w)
        assert all(0<=x<5 for x in [mark,u,v,w])
        exterior = Counter()
        for j,a,b,x in zip(rest[::4],rest[1::4],rest[2::4],rest[3::4]):
            assert all(0<=y<5 for y in (j,a,b)) and a!=b and 0<x<=13
            if j not in (a,b):
                exterior[tuple(sorted((j,a,b)))] += x*(-1)**((j>a)+(j>b)+(a>b))
        assert not any(exterior.values())
        data.append(line)
    for word in lines[size:]:
        labels = list(map(int,word))
        assert len(labels)==(30 if e==5 else 39)
        assert labels[0]==e and labels[3]==e+1 and max(labels[1:3]+labels[4:6])<e
        assert labels[1]!=labels[2] and labels[4]!=labels[5]
        assert Counter(labels)==Counter(list(range(e))*5+[e,e,e+1,e+1]+([e+2] if e==5 else []))
        assert all(x not in (y,z) for x,y,z in zip(labels[6::3],labels[7::3],labels[8::3]))
        data.append(' '.join(word))
    result = subprocess.check_output([binary],text=True,input='\n'.join(data)+'\n')
    rows = [list(map(int,line.split())) for line in result.splitlines()]
    assert len(rows)==size and all(len(row)==size for row in rows)
    return determinant(rows)


def replay(binary):
    census = json.loads((base/"bounds.json").read_text())
    upper = json.loads((base/"top.json").read_text())
    for e,name,degree,row in [(5,"M15",4,0),(7,"B20",9,1)]:
        dimension = census[name]["degrees"][str(degree)]
        out = upper[row]["rank"]
        assert dimension==upper[row]["source_profile"]
        r = dimension-out
        yield dict(volumes=e, prime=prime, minor=test(e,r,binary),
                   dimension=dimension, incoming=r, outgoing=out)


if __name__ == "__main__":
    print(json.dumps(list(replay(sys.argv[1])),indent=2))
