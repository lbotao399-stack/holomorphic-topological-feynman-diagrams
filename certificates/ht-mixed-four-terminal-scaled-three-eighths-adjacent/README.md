# Adjacent scaled three-eighths strips

For the same corrected actual four-terminal phase and coordinates as the preceding scaled certificates, the two additional closed density rectangles have delta in [1/200, 1/100] and [1/100, 7/400], and t in [1/3, 3/8]. The three directed source panels certify a strictly positive witness at the genuine moving source xi = 7/(4 delta). Combined with the prior strip and the all-ratio one-third certificate, there are exactly two simple positive real roots and no other real roots for 1 < b <= 400/393 and 0 < t <= 3/8. This does not improve the global lower bound for the earliest event over all b.

Cold replay: `bash runner.sh /tmp/new-adjacent-log` then `python coverage.py /tmp/new-adjacent-log`. The runner pins logical CPU 7 and uses 768 MiB with a 65-second timeout; adjust CPU affinity if hardware differs. Directed bounds and coverage use exact rational calculations. An independent cold replay passed both stages and exact coverage in 31 seconds.
