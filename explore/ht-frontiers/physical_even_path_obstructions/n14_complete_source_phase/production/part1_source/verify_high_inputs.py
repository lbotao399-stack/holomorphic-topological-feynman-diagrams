from pathlib import Path
import gzip,hashlib,json,sys
root=Path(sys.argv[1])
M=json.loads(Path(__file__).with_name('high_input_digests.json').read_text())
def sha(b):return hashlib.sha256(b).hexdigest()
for f,m in M.items():
 b=(root/f).read_bytes()
 if f.endswith('.gz'):
  assert sha(gzip.decompress(b))==m['inflated_sha256'],f
 else:assert sha(b)==m['raw_sha256'],f
print(json.dumps(dict(all_verified=True,n=len(M),manifest_sha=sha(Path(__file__).with_name('high_input_digests.json').read_bytes()))))
