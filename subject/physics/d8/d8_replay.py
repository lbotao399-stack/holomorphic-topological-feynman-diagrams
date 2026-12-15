"""d8_replay.py SCRIPT [args...]: run explore/taxonomy/cs-class/SCRIPT unchanged, with its Log redirected to
subject/physics/d8/ (name SCRIPT + LOG_SUFFIX, default '_d8') and no bytecode written."""
import os
import sys
import runpy
sys.dont_write_bytecode = True
ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
CS = os.path.join(ROOT, 'explore', 'taxonomy', 'cs-class')
HERE = os.path.dirname(os.path.abspath(__file__))
os.environ.setdefault('LOG_SUFFIX', '_d8')
sys.path.insert(0, CS)
import common
common.HERE = HERE
script = os.path.join(CS, sys.argv[1])
sys.argv = [script] + sys.argv[2:]
runpy.run_path(script, run_name='__main__')
