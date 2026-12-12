#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
for required in pdflatex pdfinfo python3; do
  command -v "$required" >/dev/null || { printf 'Missing executable: %s\n' "$required"; exit 1; }
done
mkdir -p verification
for pass in 1 2 3; do
  if ! pdflatex -halt-on-error -interaction=nonstopmode -file-line-error -no-shell-escape paper.tex > verification/latex-build.log 2>&1; then
    tail -65 verification/latex-build.log
    exit 1
  fi
done
python3 - <<'PY'
import hashlib,json,re,subprocess
from pathlib import Path
log=Path('paper.log').read_text()
result={
    'date':'2026-12-09',
    'errors':len(re.findall(r'^! |^[^\n:]+:[0-9]+: ',log,re.M)),
    'overfull':log.count('Overfull'),
    'undefined':len(re.findall(r'LaTeX Warning: (?:Reference|Citation).*?undefined',log)),
    'multiply_defined':log.count('multiply defined'),
    'missing_characters':log.count('Missing character:')}
info=subprocess.check_output(['pdfinfo','paper.pdf'],text=True)
result['pages']=int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1))
result['pdf_sha256']=hashlib.sha256(Path('paper.pdf').read_bytes()).hexdigest()
assert not any(result[k] for k in ('errors','overfull','undefined','multiply_defined','missing_characters')),result
assert result['pages']<=50,result
Path('verification/source-claim-build.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps(result,indent=2))
PY
