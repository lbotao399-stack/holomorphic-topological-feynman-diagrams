"""Replay an O or U midpoint portable compact input without a state archive."""
import argparse,contextlib,fnmatch,importlib.util,io,json,sys
from pathlib import Path

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("portable",type=Path);p.add_argument("--cold",type=Path,required=True,
        help="source-specific midpoint compact CRT module")
    a=p.parse_args();q=json.loads(a.portable.read_text())
    files={"projectors-div48.log":q["projectors"],"direct-double.json":json.dumps(q["direct_double"]),
           "midpoint-P0-W4.log":q["signed_midpoint_W4_log"]}
    for r in q["compact_checkpoint_receipts"]:
        assert len(r["payload"])==1
        k=next(iter(r["payload"]))
        f=f'by-node/{r["quantity"]}-{k}.json'
        assert f not in files;files[f]=json.dumps(r)
    class Virtual:
        def __init__(self,p):self.p=p
        def __truediv__(self,other):return Virtual(self.p+"/"+str(other))
        def __repr__(self):return self.p
        def _key(self):return self.p.removeprefix("/portable/")
        def read_text(self):return files[self._key()]
        def read_bytes(self):return self.read_text().encode()
        def exists(self):return self._key() in files
        def glob(self,pattern):
            pre=self._key().rstrip("/")+"/"
            return [Virtual("/portable/"+k) for k in files if fnmatch.fnmatch(k,pre+pattern)]
    sp=importlib.util.spec_from_file_location("midpoint_crt",a.cold)
    cold=importlib.util.module_from_spec(sp);sp.loader.exec_module(cold)
    cold.Path=Virtual
    sys.argv=[str(a.cold),"/portable","--sha256",q["source_archive_sha256"]]
    b=io.StringIO()
    with contextlib.redirect_stdout(b):assert cold.main()==0
    got=json.loads(b.getvalue())
    if "expected_exact_replay" in q and got!=q["expected_exact_replay"]:
        raise ValueError("portable compact replay diverges from expected receipt")
    print(json.dumps(got,sort_keys=True))
if __name__=="__main__":main()
