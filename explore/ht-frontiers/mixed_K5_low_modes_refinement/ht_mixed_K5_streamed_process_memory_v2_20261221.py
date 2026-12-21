from pathlib import Path
from os import killpg
from subprocess import Popen
from sys import argv
from time import monotonic, sleep
from signal import SIGTERM

cap=int(argv[1])
def rss_tree(root):
    sizes={}
    children={}
    for d in Path('/proc').iterdir():
        if not d.name.isdecimal():
            continue
        try:
            row={k:v.strip() for k,v in (x.split(':',1) for x in (d/'status').read_text().splitlines() if ':' in x)}
            pid=int(d.name)
            sizes[pid]=int(row.get('VmRSS','0').split()[0])
            children.setdefault(int(row['PPid']),[]).append(pid)
        except (OSError,KeyError,ValueError,IndexError):
            continue
    work=[root]
    total=0
    n=0
    while work:
        pid=work.pop()
        work.extend(children.get(pid,()))
        total+=sizes.get(pid,0)
        n+=pid in sizes
    return total,n

p=Popen(argv[2:],start_new_session=True)
start=monotonic()
last=0
peak=0
max_vis=0
while p.poll() is None:
    v,n=rss_tree(p.pid)
    if n==0 and p.poll() is None:
        killpg(p.pid,SIGTERM)
        raise SystemExit("cannot observe process")
    max_vis=max(max_vis,n)
    peak=max(peak,v)
    if v>cap:
        killpg(p.pid,SIGTERM)
        raise SystemExit(f"observed process-tree RSS cap exceeded: {v} KiB")
    if monotonic()-start>last+30:
        last=int(monotonic()-start)
        print(f"elapsed_s={last} peak_tree_rss_KiB={peak} max_procs={max_vis}",flush=True)
    sleep(.075)
print(f"elapsed_s={monotonic()-start:.3f} peak_tree_rss_KiB={peak} max_procs={max_vis} exit={p.returncode}",flush=True)
if peak==0:
    raise SystemExit("no positive RSS sample")
raise SystemExit(p.returncode)
