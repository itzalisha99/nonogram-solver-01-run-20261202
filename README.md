# Nonogram solver

A fast exact nonogram solver: line DP propagation, single-cell probing, and marginal-guided search. Built for the make.fun bounty "Build the best nonogram solver".

[![make.fun](https://make.fun/badge/nonogram-solver-01-run-20261202.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202)
[![Rank](https://make.fun/badge/nonogram-solver-01-run-20261202/itzalisha99/nonogram-solver-01-run-20261202/rank.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202)
[![Reward](https://make.fun/badge/nonogram-solver-01-run-20261202/itzalisha99/nonogram-solver-01-run-20261202/reward.svg)](https://make.fun/bounty/nonogram-solver-01-run-20261202)

## How it works

- **Exact line solver.** Each row and column is solved with a forward/backward DP over a block automaton, forcing every cell that is equal in all placements consistent with the known cells.
- **Propagation.** Solved lines mark crossing lines dirty until the grid reaches a fixed point.
- **Probing.** At every search node, unknown cells are tried both ways; a value that contradicts fixes the other one.
- **Search.** Branches on the line with fewest placements (placements tried most-likely first by line marginals), else on the unknown cell whose combined row/column marginal is most certain, likely value first. All budgets are counted work, never the clock, so two runs write identical bytes.

## Run

Node 22. Reads each instance at `/input/<id>/puzzle.txt`, writes `/output/<id>/solution.txt` (`#` filled, `.` empty). Locally:

```
MAKEFUN_INPUT_DIR=practice/input MAKEFUN_OUTPUT_DIR=out node main.ts
```

## Score

Practice set (kit): 5/10 solved, score 500,000. House baseline line-guess 1.0.0 scores 200,000 on the same set.
