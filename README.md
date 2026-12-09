# 64-Maze Blitz — Fast Exact Python Solver

[![make.fun · u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![rank](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/ifulchina-ops/maze-blitz-64-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)
[![reward](https://make.fun/badge/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142/ifulchina-ops/maze-blitz-64-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142)

Entry for the make.fun bounty: https://make.fun/bounty/u-bryanphan-64-maze-blitz-fastest-python-solver-wins-c2420142

## Solver

`main.py` computes, for each maze in a batch, the exact minimum number of
4-directional steps from `S` to `E` (or `-1` when unreachable). It reads the
batch from `/input/<id>.in` and writes one answer per line to
`/output/<id>.out`.

The search strategy is picked per maze from its wall density, counted at C
speed while parsing:

- **Open grids, caves, rooms** (under 22% walls): A* with a Manhattan
  heuristic and depth-preferring tie-breaks, preceded by a capped reverse
  BFS from `E` that proves `-1` immediately when `E` sits in a small walled
  pocket.
- **Serpentine corridors** (rows almost all-open or almost all-wall): plain
  breadth-first search, the cheapest option for a single long corridor.
- **Perfect/braided mazes and dense walls**: bidirectional BFS expanding
  the smaller frontier level by level.

All searches run on a flat wall-padded grid with integer cell indices and
list-based distance arrays, so neighbour checks are plain integer offsets.

## License

MIT — see `LICENSE`.
