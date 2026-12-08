#!/usr/bin/env bash
# Portable serial build; stop on an actual TeX or bibliography failure.
set -euo pipefail
cd "$(dirname "$0")"
export BIBINPUTS=".:..:${BIBINPUTS:-}"
for required in pdflatex bibtex pdfinfo python3; do
  command -v "$required" >/dev/null || { printf 'Missing executable: %s\n' "$required"; exit 1; }
done
run_tex() {
  if ! pdflatex -halt-on-error -interaction=nonstopmode -file-line-error "$1" >/dev/null 2>&1; then
    tail -60 "${1%.tex}.log"
    return 1
  fi
}
run_tex main.tex
if ! bibtex main >/dev/null 2>&1; then
  cat main.blg
  exit 1
fi
run_tex main.tex
run_tex main.tex
run_tex main.tex
run_tex supplement.tex
run_tex supplement.tex
run_tex supplement.tex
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
        'undefined': len(re.findall(r'LaTeX Warning: (?:Reference|Citation).*?undefined', log)),
        'multiply_defined': log.count('multiply defined'),
    }
    information = subprocess.check_output(['pdfinfo', name + '.pdf'], text=True)
    result['pages'] = int(re.search(r'^Pages:\s*(\d+)', information, re.M).group(1))
    assert not any(result[key] for key in ('errors', 'overfull', 'undefined', 'multiply_defined')), (name, result)
    if name == 'main':
        assert result['pages'] <= 50, result
    results[name] = result
assert 'Warning--' not in Path('main.blg').read_text()
Path('verification').mkdir(exist_ok=True)
Path('verification/build.json').write_text(json.dumps(results, indent=2) + '\n')
print(json.dumps(results, indent=2))
PYBUILD
