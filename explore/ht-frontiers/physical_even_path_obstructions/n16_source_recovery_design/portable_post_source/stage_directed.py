"""Prepare the pinned predecessor evaluator with only its baseline path parameterized."""
from hashlib import sha256
from pathlib import Path
import re,sys

ORIGINAL_SHA='a0fb91d2533f9d7098a947b75c1483fc9993c3a633f9ddead842f60b9a3ecfb0'
BASELINE_ENV='HT_R4_BASELINE_COMPACT'
BASELINE_NAME='ht_n10_signed_compact_controls_20261221.json'
BASELINE_PATTERN=rf"(?m)^old=Path\('[^'\r\n]*/{re.escape(BASELINE_NAME)}'\)$"
REPLACEMENT="old=Path(os.environ['HT_R4_BASELINE_COMPACT'])"

def transform(raw):
    if sha256(raw).hexdigest()!=ORIGINAL_SHA:
        raise ValueError('pinned original evaluator SHA changed')
    replaced,n=re.subn(BASELINE_PATTERN,REPLACEMENT,raw.decode('utf-8'))
    if n!=1:raise ValueError('exactly one baseline assignment required')
    return replaced.encode('utf-8')

if __name__=='__main__':
    src,out=map(Path,sys.argv[1:])
    with out.open('xb') as f:f.write(transform(src.read_bytes()))
