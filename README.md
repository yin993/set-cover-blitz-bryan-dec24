# Set Cover Blitz (Python)

`main.py` reads a batch of exact set-cover instances and writes, per case,
the minimum number of subsets covering {0..U-1}, or -1 if impossible.
Graders provide `/input/<id>.in` and read `/output/<id>.out`
(`MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` under grade-local); with no
input file it falls back to stdin/stdout.

Method: bitmask subsets with empty/duplicate/dominated subsets dropped;
deterministic greedy variants with redundant-subset elimination give an
incumbent; branch and bound then proves no smaller cover exists, using
forced moves, exact-cover style sibling banning, packing and
generalized-packing dual-weight lower bounds, and a visited-state memo.
Exact optimum only, Python standard library only, no network.
