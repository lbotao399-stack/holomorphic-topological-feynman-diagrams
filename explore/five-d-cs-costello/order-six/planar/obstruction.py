"""Check that the sharp rank certificate uses only the remaining graphs."""
import json
from hashlib import sha256
from pathlib import Path
import sys
from phase import BASE,load
sys.path.insert(0,str(BASE/'tensor'))
import rank


def replay(stream):
    cert=load('tensor/rank.json')['witness']
    raw=Path(stream).read_bytes()
    assert sha256(raw).hexdigest()==load('links/repeated.json')['remaining_sha256']
    pending={json.loads(b)[0] for b in raw.splitlines()}
    labels=cert['graphs']
    assert set(labels)<=pending
    colors=load('census/six_loop_colors.json')
    data={i:rank.color(colors[i]['bare'],{0:1}) for i in labels}
    checked=rank.witness(data)
    assert json.loads(json.dumps(checked))==cert
    return dict(pending=len(pending),witness=cert)


if __name__=='__main__':
    print(json.dumps(replay(sys.argv[1]),indent=2))
