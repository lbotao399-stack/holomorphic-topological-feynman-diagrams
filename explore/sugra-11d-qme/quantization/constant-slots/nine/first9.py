"""Strict five-argument tests at first part nine."""
from runpy import run_path
from pathlib import Path
import subprocess
source=Path(__file__).resolve().parents[1]/'normal/five.py'
f=run_path(str(source))
def widths(h):
    groups=f['candidates'](f['PREVIOUS'][h],0,9,9)
    r=5-h
    for a in sorted(groups,key=lambda x:(sum(x),x)):
        cap=sum(a)+1
        if h==4 and sum(a)>=9: cap=sum(a)-1
        start=min(max(groups[a]),cap)
        yield a,r,start,cap
