#!/usr/bin/env bash
# Portable serial build of the manuscript and its cross-referenced supplement.
set -euo pipefail
cd "$(dirname "$0")"
export BIBINPUTS=".:..:${BIBINPUTS:-}"
for required in pdflatex bibtex pdfinfo python3; do
  command -v "$required" >/dev/null || { printf 'Missing executable: %s\n' "$required"; exit 1; }
done
python3 - <<'PYPREAMBLE'
from pathlib import Path
source = Path('main.tex').read_text()
marker = '%% ---- END SHARED PREAMBLE'
assert source.count(marker) == 1
Path('preamble_common.tex').write_text(source.split(marker)[0] + marker + '\n')
PYPREAMBLE
labels() {
  python3 - <<'PYLABELS'
from pathlib import Path
source = Path('main.aux')
text = source.read_text() if source.exists() else ''
Path('mainlabels.aux').write_text(''.join(line + '\n' for line in text.splitlines()
                                      if line.startswith('\\newlabel')))
PYLABELS
}
run_tex() {
  if ! pdflatex -halt-on-error -interaction=nonstopmode -file-line-error "$1" >/dev/null 2>&1; then
    tail -65 "${1%.tex}.log"
    return 1
  fi
}
run_bib() {
  if ! bibtex "$1" >/dev/null 2>&1; then
    cat "$1.blg"
    return 1
  fi
}
labels
run_tex supplement.tex
run_bib supplement
run_tex main.tex
run_bib main
run_tex main.tex
run_tex main.tex
labels
run_tex supplement.tex
run_tex supplement.tex
run_tex main.tex
labels
run_tex supplement.tex
run_tex main.tex
python3 - <<'PYBUILD'
import json
from pathlib import Path
import re
import subprocess

results = {}
for name in ('main', 'supplement'):
    log = Path(name + '.log').read_text()
    result = {
        'errors': len(re.findall(r'^! |^[^\n:]+:[0-9]+: ', log, re.M)),
        'overfull': log.count('Overfull'),
        'underfull': log.count('Underfull'),
        'undefined': len(re.findall(r'LaTeX Warning: (?:Reference|Citation).*?undefined', log)),
        'multiply_defined': log.count('multiply defined'),
        'unresolved_supplement': log.count('Unresolved pointer'),
        'unknown_repository_key': log.count('Unknown repository key'),
    }
    information = subprocess.check_output(['pdfinfo', name + '.pdf'], text=True)
    result['pages'] = int(re.search(r'^Pages:\s*(\d+)', information, re.M).group(1))
    assert not any(result[key] for key in ('errors', 'overfull', 'undefined',
                   'multiply_defined', 'unresolved_supplement', 'unknown_repository_key')), (name, result)
    assert 'Warning--' not in Path(name + '.blg').read_text(), name
    if name == 'main':
        assert result['pages'] <= 50, result
    results[name] = result
Path('verification').mkdir(exist_ok=True)
Path('verification/build.json').write_text(json.dumps(results, indent=2) + '\n')
print(json.dumps(results, indent=2))
PYBUILD
