#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export BIBINPUTS=".:..:${BIBINPUTS:-}"
for required in pdflatex bibtex pdfinfo python3; do
  command -v "$required" >/dev/null || { printf 'Missing executable: %s\n' "$required"; exit 1; }
done
python3 - <<'PYPREAMBLE'
from pathlib import Path
s=Path('main.tex').read_text()
Path('preamble_common.tex').write_text(s.split('%% ---- END SHARED PREAMBLE')[0])
PYPREAMBLE
labels() { python3 - <<'PYLABELS'
from pathlib import Path
p=Path('main.aux')
Path('mainlabels.aux').write_text(''.join(s+'\n' for s in p.read_text().splitlines() if s.startswith('\\newlabel')) if p.exists() else '')
PYLABELS
}
run_tex() {
  if ! pdflatex -halt-on-error -interaction=nonstopmode -file-line-error "$1.tex" >/dev/null 2>&1; then
    tail -65 "$1.log"
    return 1
  fi
}
run_bib() {
  if ! bibtex "$1" >"$1.bibtex.out" 2>&1; then
    cat "$1.blg"
    return 1
  fi
}
run_tex main
labels
run_tex supplement
run_bib supplement
run_tex supplement
run_tex main
run_bib main
run_tex main
run_tex main
labels
run_tex supplement
run_tex supplement
run_tex main
python3 - <<'PYBUILD'
import json,re,subprocess
from pathlib import Path
results={}
for name in ('main','supplement'):
    log=Path(name+'.log').read_text()
    result={
        'errors':len(re.findall(r'^! |^[^\n:]+:[0-9]+: ',log,re.M)),
        'overfull':log.count('Overfull'),
        'undefined':len(re.findall(r'LaTeX Warning: (?:Reference|Citation).*?undefined',log)),
        'multiply_defined':log.count('multiply defined'),
        'unresolved_pointers':log.count('Unresolved pointer'),
        'unknown_repository_keys':log.count('Unknown repository key'),
        'missing_characters':log.count('Missing character:')}
    info=subprocess.check_output(['pdfinfo',name+'.pdf'],text=True)
    result['pages']=int(re.search(r'^Pages:\s*(\d+)',info,re.M).group(1))
    results[name]=result
    assert not any(v for k,v in result.items() if k!='pages'),(name,result)
    assert 'Warning--' not in Path(name+'.blg').read_text(),name
assert results['main']['pages']<=50,results
Path('verification').mkdir(exist_ok=True)
Path('verification/build.json').write_text(json.dumps(results,indent=2)+'\n')
print(json.dumps(results,indent=2))
PYBUILD
