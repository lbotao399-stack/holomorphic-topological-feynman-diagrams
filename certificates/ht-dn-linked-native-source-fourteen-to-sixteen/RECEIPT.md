# Mixed end-of-run receipt: full PASS line and timeout exit

The untouched frozen checker emitted all 128 closed source boxes,
all X-leaf guards, and the final checker line
PASS native activating-branch curvature λ=[14,16] 896 {'V+': 128, 'C-': 384}
at the fixed scale 2^384. There were 512 accepted leaves and no
UNRESOLVED. In this code that line is emitted after the final loop
and no subsequent mathematical check exists.

Nevertheless the bounded command returned exit 124 (timeout),
elapsed 25.003s; this is not a clean replay receipt. Keep together
the mathematical output and observed timeout, rather than recoding
the latter as exit 0. This artifact is preservation/review, not a
claim of independently clean process success.

- Original exact log SHA256 d78d1594a3ac3c1bde8076f606f47c5bf4a571d11cd9f685c0e45a4c7e0b8b2e.
- Exact timeout exit receipt SHA256 d761ef4f906d2ea9bb84212b741cbabd90587d506bd35ec999d8b4f103d288a3.
- Frozen checker SHA256 54a9b0e4c7264c195b33a9630ecf8ec4d43b41b51d1a9aae38f687cde966dccc.
- Original input manifest all PASS.
No fallback or rerun was executed.
