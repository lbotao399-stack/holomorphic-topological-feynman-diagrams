# Frozen exact low-p adaptive cover, not yet run

Target: strict J>0 on the whole lambda=[1,2], h=sqrt(p)=[1/30,1/5]
rectangle. A pass would combine with the previously proved analytic
0<h<=1/30 result to give strict increase for 0<p<=1/25 on this
source interval. No other p, nor uniqueness, follows. The old
small box pass is provenance only.

Initial 16x16 cells have rational endpoints; unsolved parent cells
are bisected only, along the dimension with the greater scaled width.
Every accepted leaf needs both H>0 and J>0 as directed whole-cell
inequalities; a DJ test cannot substitute. Depth 8 and 8192 total
visits are hard caps. An unresolved leaf or cap stops at once; no
inference from finite points or partially passed covers. Per-leaf
receipts record both rational inequalities in common scale 2^48.
Positive mass source pins and the independent finite-difference route
are unchanged. Taylor tails are unchanged since h<=1/5 exactly.

After explicit Go, one local process only, with a fresh output log:
  sha256sum -c SHA256SUMS
  (ulimit -v 524288; TIMEFORMAT='elapsed=%R'; time timeout -k 1s 20s python3 -I check.py)
No retry, no wider cells, and no public write.
