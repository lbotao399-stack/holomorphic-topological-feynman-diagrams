#!/usr/bin/env python3
"""Build one paper's reader into ~/Documents/Codex/Reader Files/<slug> from a tex2reader.py output folder.

usage: READER_WORK=/scratch/reader_work finalize_reader.py I|II|III
  READER_WORK/<folder>/   tex2reader.py output (document.json, figures/, source-snapshot.tex, coverage.json, ...)
  READER_WORK/runtime.json  reader runtime (node/python/model/voices/speech services), derived from an existing reader
  READER_WORK/plans_<folder>.json  optional reviewed narration plans; without it the scaffold's default narration
                                   (direct formula readings) is used.
Steps (one heavy process at a time): build_reader.py (sentence split; never overwrites an existing path) ->
import records into qa/import/ -> sync_to_cloud.py from sync_to_cloud_template.py -> validate_reader.py.
Hosted synchronization is a separate step: run <reader>/sync_to_cloud.py with the CloudDeployment interpreter.
"""
import hashlib, json, os, shutil, subprocess, sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
PY = os.environ.get('READER_PY', str(Path.home() / 'Library/Application Support/AcademicAudio/EnglishGuidePython/bin/python'))
NODE_DIR = os.environ.get('READER_NODE', str(Path.home() / '.cache/codex-runtimes/codex-primary-runtime/dependencies/node'))
SKILL = Path.home() / '.codex/skills/academic-audio-lecture/scripts'
SP = Path(os.environ['READER_WORK'])
FOLDER = {'I': 'I_circuits', 'II': 'II_supercharges', 'III': 'III_holography'}
SLUG = {'I': 'htfd-paper-i-circuits-reader', 'II': 'htfd-paper-ii-supercharges-reader',
        'III': 'htfd-paper-iii-holography-reader'}
DEST = Path(os.environ.get('READER_DEST', str(Path.home() / 'Documents/Codex/Reader Files')))
ENV = dict(os.environ, PATH=NODE_DIR + '/bin:' + os.environ['PATH'])


def run(*cmd):
    print('$', ' '.join(map(str, cmd)), flush=True)
    r = subprocess.run(['/usr/bin/time', '-l', *map(str, cmd)], env=ENV, capture_output=True, text=True)
    rss = next((int(l.split()[0]) for l in r.stderr.splitlines() if 'maximum resident set size' in l), 0)
    print(r.stdout[-3000:]); print(f'   rc={r.returncode} maxRSS={rss/2**20:.0f} MB', flush=True)
    if r.returncode:
        print(r.stderr[-3000:]); sys.exit(r.returncode)
    return r.stdout


P = sys.argv[1]; f = FOLDER[P]; out = DEST / SLUG[P]; src = SP / f
assert not out.exists(), f'{out} exists'
cov = json.loads((src / 'coverage.json').read_text())
bad = [r['object'] for r in cov['comparison'] if r.get('match') is False]
assert not bad and not cov['labelNumberMismatches'], f'coverage mismatches: {bad}'
assert json.loads((src / 'katex-check.json').read_text())['passed'], 'KaTeX check failed'
(src / 'figures').mkdir(exist_ok=True)
cmd = [PY, SKILL / 'build_reader.py', '--document', src / 'document.json', '--output', out, '--runtime', SP / 'runtime.json',
       '--figures', src / 'figures', '--source', src / 'source-snapshot.tex']
plans = SP / f'plans_{f}.json'
if plans.exists():
    cmd += ['--plans', plans]
run(*cmd)
imp = out / 'qa/import'
imp.mkdir(parents=True, exist_ok=True)
for name in ('coverage.json', 'katex-check.json', 'conversion-report.json'):
    shutil.copy2(src / name, imp / name)
cid = hashlib.sha256(str((out / 'notion-reader').resolve()).encode()).hexdigest()[:16]
(out / 'sync_to_cloud.py').write_text((HERE / 'sync_to_cloud_template.py').read_text().replace('__IDENTITY__', cid))
(out / 'sync_to_cloud.py').chmod(0o755)
print('catalog id', cid)
run(PY, SKILL / 'validate_reader.py', out, '--report', out / 'qa/validation-report.json')
