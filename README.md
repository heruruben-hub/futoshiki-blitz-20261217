# Futoshiki Blitz solver
[![make.fun · u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![rank](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/heruruben-hub/futoshiki-blitz-20261217/rank.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)
[![reward](https://make.fun/badge/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989/heruruben-hub/futoshiki-blitz-20261217/reward.svg)](https://make.fun/bounty/u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-futoshiki-blitz-fastest-inequality-grid-e089a989)

Solves batches of Futoshiki puzzles (N×N Latin grids with inequality
clues, 4 ≤ N ≤ 8) as fast as possible in pure Python 3 standard library.

`main.py` reads the single `<id>.in` file from `MAKEFUN_INPUT_DIR`
(default `/input`) and writes the solved grids to `<id>.out` in
`MAKEFUN_OUTPUT_DIR` (default `/output`). Run by hand with no input
directory present, it reads the batch from stdin and writes to stdout.

Input: `T`, then per puzzle `N K`, N rows of givens (0 = empty), and K
lines `r1 c1 r2 c2` meaning `grid[r1][c1] < grid[r2][c2]`. Output: each
solved grid as N lines of space-separated numbers, in input order.

Method: candidate bitmasks per cell with queue-driven propagation —
singletons leave their row/column and inequality bounds (a < b trims a
below b's maximum and b above a's minimum) travel through empty cells —
plus hidden-single placement and MRV branching.
