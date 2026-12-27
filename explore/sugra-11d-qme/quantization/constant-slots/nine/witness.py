"""Extra strict highest weight at first part nine."""
from runpy import run_path
from pathlib import Path
d = run_path(str(Path(__file__).resolve().parents[1]/'normal'/'five-witness.py'))
d['detect'](4,1,(9,0,-4),True)
