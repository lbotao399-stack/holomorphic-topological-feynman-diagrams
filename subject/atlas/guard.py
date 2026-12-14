"""guard.py [--rss MB] [--wall S] -- cmd ... : run cmd, kill its process group if RSS > MB or wall > S."""
import os
import signal
import subprocess
import sys
import time


def tree_rss_mb(pid):
    out = subprocess.run(["ps", "-A", "-o", "pid=,ppid=,rss="], capture_output=True, text=True).stdout
    kids, rss = {}, {}
    for line in out.split("\n"):
        parts = line.split()
        if len(parts) == 3:
            p, pp, r = map(int, parts)
            kids.setdefault(pp, []).append(p)
            rss[p] = r
    total, stack = 0, [pid]
    while stack:
        p = stack.pop()
        total += rss.get(p, 0)
        stack.extend(kids.get(p, []))
    return total / 1024


def main():
    args = sys.argv[1:]
    rss_max, wall_max = 3000.0, 1200.0
    while args and args[0] != "--":
        if args[0] == "--rss":
            rss_max = float(args[1])
        elif args[0] == "--wall":
            wall_max = float(args[1])
        args = args[2:]
    cmd = args[1:]
    t0 = time.time()
    proc = subprocess.Popen(cmd, start_new_session=True)
    peak = 0.0
    while proc.poll() is None:
        mb = tree_rss_mb(proc.pid)
        peak = max(peak, mb)
        if mb > rss_max or time.time() - t0 > wall_max:
            os.killpg(proc.pid, signal.SIGKILL)
            proc.wait()
            print("GUARD KILL: rss %.0f MB, wall %.0f s" % (mb, time.time() - t0), file=sys.stderr)
            sys.exit(137)
        time.sleep(0.5)
    print("GUARD: exit %d, peak rss %.0f MB, wall %.1f s" % (proc.returncode, peak, time.time() - t0), file=sys.stderr)
    sys.exit(proc.returncode)


if __name__ == "__main__":
    main()
