#!/usr/bin/env python3
"""Build the five q19 exact-seed label inputs and optionally the entire value bundle."""
from argparse import ArgumentParser
from base64 import b64decode
from hashlib import sha256
from pathlib import Path
from subprocess import run
import json
import sys
from zlib import decompress

# Values are (effective numerator degree, row count, sorted-label SHA256).
LABELS={
 "alt0":(0,22122,"bde5683c6c41603f4528f4a1a8fe03c172585d82563e8c26d3e6cc403a3777fd"),
 "res0":(0,12231,"a3c65f3c6d72ae21977414efcc5a0a59242394c9a781ee7dbbd95472c4909120"),
 "alt1":(1,4152,"c2e5f89fd4a9ee5c5c56d8fe6822de3a532ab379e3c88c8e02a45bf5626842d4"),
 "res1":(1,4350,"efc79fc51e3258722784b5716199d403dc1b897d6d876d15b979603e34b76739"),
 "res2":(2,1131,"faa108b378de975af78c0e844965fa342ded0dde6df59342ec54e5adb4d9fc9d"),
}
LOCK="f7de0c1dc34694cceb063375907d3e126bedafa3fab07c952914afe8b46f9c6b"
GEO={
 "alternate":"k5_q19_nonpositive_alternate_seed_census.py",
 "zero":"k5_q19_depth0_positive_anchor_closure_emit.py",
 "shallow":"k5_q19_negative_depth21_cost_closure_emit.py",
}
EVAL="k5_q19_nonpositive_seed_numeric.py"
VERIFY="k5_q19_nonpositive_seed_bundle_verify.py"
def launch(script,*args,quiet=True):
 raw=run([sys.executable,"-u",str(script),*map(str,args)],text=True,
         check=True,capture_output=quiet)
 return raw.stdout or ""
def extract(text,prefix):
 seq={}
 for line in text.splitlines():
  s=line.split()
  if len(s)==len(prefix)+2 and s[:len(prefix)]==prefix:
   i=int(s[-2]);assert i not in seq
   seq[i]=s[-1]
 assert sorted(seq)==list(range(len(seq))) and seq
 return decompress(b64decode("".join(seq[i] for i in sorted(seq)),validate=True))
def verify_labels(name,raw):
 _,N,H=LABELS[name]
 assert sha256(raw).hexdigest()==H and raw.endswith(b"\n"),name
 aa=raw.splitlines()
 assert len(aa)==N and aa==sorted(set(aa))
 assert all(len(a)==10 and all(49<=k<=57 for k in a) for a in aa)
 return set(aa)
def label_generator(path,out):
 print("BUILDING alternate labels",flush=True)
 alt=launch(path/GEO["alternate"])
 print("BUILDING depth-zero residual",flush=True)
 zero=launch(path/GEO["zero"],0,"--emit")
 print("BUILDING depth-one and depth-two residuals",flush=True)
 sh=launch(path/GEO["shallow"],2,1,"--emit")
 files={
  "alt0":extract(alt,["ALT","0"]), "alt1":extract(alt,["ALT","1"]),
  "res0":extract(zero,["RESIDUAL"]),
  "res1":extract(sh,["RESIDUAL","1"]), "res2":extract(sh,["RESIDUAL","2"]),
 }
 S=set()
 for name in LABELS:
  R=verify_labels(name,files[name]);assert not S&R;S.update(R)
  (out/f"{name}.txt").write_bytes(files[name])
  print("LABELS",name,*LABELS[name],flush=True)
 assert len(S)==43986
def evaluate(path,out):
 C=[]
 for name,(d,N,H) in LABELS.items():
  lab=out/f"{name}.txt";verify_labels(name,lab.read_bytes())
  step={0:4500,1:2200,2:1200}[d]
  for L in range(0,N,step):
   R=min(L+step,N);file=out/f"{name}-{L}-{R}.tsv"
   msg=launch(path/EVAL,lab,d,L,R,H,"--out",file)
   TX=msg.strip().splitlines()[-1].split()
   assert TX[:4]==["TABLE",str(d),str(L),str(R)]
   pin=TX[4];assert sha256(file.read_bytes()).hexdigest()==pin
   print(msg.strip(),flush=True)
   C.append((pin,d,L,R,str(file)))
 man=out/"value_manifest.json";man.write_text(json.dumps(C,indent=2)+"\n")
 file=out/"q19-nonpositive-exact-seeds.tsv"
 result=launch(path/VERIFY,man,"--out",file)
 print(result,end="",flush=True)
 assert sha256(file.read_bytes()).hexdigest()==LOCK
def main():
 p=ArgumentParser(description=__doc__)
 p.add_argument("out",type=Path)
 p.add_argument("--source-dir",type=Path,default=Path(__file__).resolve().parent)
 p.add_argument("--evaluate",action="store_true")
 p.add_argument("--labels-ready",action="store_true",help="Reuse five verified input label manifests.")
 a=p.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
 if not a.labels_ready:label_generator(a.source_dir.resolve(),out)
 else:
  S=set()
  for name in LABELS:
   R=verify_labels(name,(out/f"{name}.txt").read_bytes());assert not S&R;S.update(R)
  assert len(S)==43986
 if a.evaluate:evaluate(a.source_dir.resolve(),out)
if __name__=="__main__":main()
