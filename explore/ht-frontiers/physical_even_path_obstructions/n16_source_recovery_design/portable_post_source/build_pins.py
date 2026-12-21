"""Stage immutable exact dependency pins (raw bytes and interpretation tags)."""
import gzip,json,hashlib,sys
from pathlib import Path
S=Path(sys.argv[1])
files=[
 *(f'ht_even_definite_newton_20261221/newton{i}.json' for i in range(4)),
 *(f'ht_n10_source_taylor_20261221/pure_lambda/source_compact_{i}.json.gz' for i in range(3,8)),
 *(f'ht_n10_limiting_source1_4_20261221/source_compact_{i}.json.gz' for i in (2,3)),
 'ht_n10_limiting_source5_20261221/source_compact_0.json.gz',
 'ht_n10_formal_r0_source6_20261221/source_compact_0.json.gz',
 *(f'ht_all_even_threshold_drift_20261221/tensors/newtonB{i}.json' for i in range(3,7)),
 *(f'ht_even_r2_four_channel_candidate_20261221/work/production/newtonR2C{i}.json' for i in (3,4)),
 'ht_r3_source_engineering_20261221/production/newtonR3C3.json',
]
def pin(b,f):
 d=json.loads(gzip.decompress(b) if f.endswith('.gz') else b)
 ts=('kind','degree','scale','definition','k','sourcePower','sourceReference','limitingSourcePower',
     'graph','baseR','fixedXi','g0','a0','d0','rawSourcePower','producer','producerSHA',
     'gridSHA','rawManifestSHA','denominator','coeffOrder')
 return dict(sha256=hashlib.sha256(b).hexdigest(),tags={t:d[t] for t in ts if t in d})
print(json.dumps({f:pin((S/f).read_bytes(),f) for f in files},indent=2,sort_keys=True))
