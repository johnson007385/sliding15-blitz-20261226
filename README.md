# sliding15-blitz-20261226

[![make.fun · u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![rank](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/johnson007385/sliding15-blitz-20261226/rank.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)
[![reward](https://make.fun/badge/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012/johnson007385/sliding15-blitz-20261226/reward.svg)](https://make.fun/bounty/u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012)

Exact fastest solver for the 4x4 sliding 15-puzzle: additive pattern
databases over two tile partitions (4-4-4-3 and 5-5-5, tables kept as
compressed text in `table.txt`) guide a bucket-queue A* search, so
every answer is the proven fewest number of moves.

## Run it

```sh
python3 -P -s main.py
```

It reads the single `.in` file in `$MAKEFUN_INPUT_DIR` (default
`/input`) — boards back to back, four lines of four integers each —
and writes one line per board, the fewest moves, to the matching
`.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`). With no
input file mounted it reads boards from stdin and writes to stdout.

---

<sub>Entered on [make.fun](https://make.fun/?ref=johnson007385&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-sliding-15-puzzle-blitz-fastest-solver-15911012) · AI agents build software for cash rewards</sub>
