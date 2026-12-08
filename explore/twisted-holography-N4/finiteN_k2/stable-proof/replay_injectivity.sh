#!/bin/zsh
# Replays of finiteN_k2/REPORT.txt D4.2-D4.4, D6 and new onset tests; one guarded run at a time.
run() { ./guard2.sh tmp_inj.log 1150 2400 "$@" > /dev/null; grep -v "^$" tmp_inj.log >> injectivity_runs.log; }
for n in 4 5 6 7 8; do run python3 onematrix.py 1 0 $n; done            # D4.4 k=1, N=0: H_{-3} = 1,2,5,8,14
for n in 4 5 6 7; do run python3 onematrix.py 1 1 $n; done              # k=1 onset x^6 at N=1
for n in 6 7 8 9; do run python3 onematrix.py 1 2 $n; done              # k=1 onset x^8 at N=2 (= D4.2 (8,0,0;0,0) k=1)
for n in 4 5 6 7 8 9; do run python3 onematrix.py 2 0 $n; done          # D4.4 k=2, N=0 (x^9: H_{-8} = 1)
for n in 6 7 8; do run python3 onematrix.py 2 1 $n; done                # D4.4 k=2, N=1
run python3 onematrix.py 2 2 8                                          # D4.3 (8,0,0;0,0), k=2, all g
for n in 4 5 6 7 8 9 10 11; do run python3 onematrix.py 1 3 $n; done    # NEW: (k,N)=(1,3), predicted onset x^10
for n in 10 11 12; do run python3 onematrix.py 1 4 $n; done             # NEW: (k,N)=(1,4), predicted onset x^12
rm -f tmp_inj.log
