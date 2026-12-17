# Fastest Python 3.13 Maze Shortest-Path Solver

[![make.fun](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447.svg)](https://make.fun/c/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![rank](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Kikuk00/makefun-u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/rank.svg)](https://make.fun/c/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)
[![reward](https://make.fun/badge/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/Kikuk00/makefun-u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447/reward.svg)](https://make.fun/c/u-anhtan7d123-fastest-python-3-13-maze-shortest-path-8cffe447)

Adaptive hybrid BFS, stdlib only. Each maze is routed by size and sampled
wall share:

- **Small mazes** (≤3000 cells): tight unidirectional level BFS on a padded
  byte grid.
- **Corridor/dense mazes** (sampled wall share ≥0.44 — perfect mazes,
  serpentines, dense random) **and thin grids** (short side ≤32, where the
  frontier is width-bounded and bitset levels priced by total grid bits
  never pay): bidirectional cell BFS expanding the smaller
  frontier, with side B frozen after a claimed-cell cap so side A finishes
  alone in a tight loop; pure corridors (both frontiers ≤2 sustained)
  restart as plain cell BFS. Exactness needs no distance array: a meeting
  records `da+db+1`, and for the shortest path's region-crossing edge the
  endpoint that expands first always sees the other on its frontier, so
  stopping when `da+db >= best` is exact for any expansion schedule.
- **Everything else**: packed-bitset level BFS over the padded grid — the
  whole frontier expands with a few big-int ops per level
  (`((f<<1)|(f>>1)|(f<<W)|(f>>W)) & unseen`), unbeatable while the frontier
  is wide (open grids, random walls, rooms, pillar lattice). Two guards
  cover its weak spots:
  - an **E-pocket probe**: at 28–48% wall share, a capped bitset BFS from E
    runs first; below 28%, a capped cell BFS from E runs before bitset
    setup (claimed-cell cap ~cells/64, fast-growth abort, so wasted work
    when E is not sealed stays a fraction of a millisecond). An exhausted
    E frontier proves unreachable in ~1 ms instead of exploring a huge S
    component (random-37% unreachable case; sealed room in a 565×565 rooms
    maze: 0.2 ms vs 145 ms reference-style);
  - an **adaptive switch**: if the frontier stays narrow relative to the
    level reached, was never wide, and is not still growing (long
    corridors), the bitset state converts once to a byte grid (mask
    expansion via a 256-entry table) and bidirectional BFS finishes —
    avoiding the pure-bitset `path_length × grid_size` blow-up.

Measured locally (Python 3.12, median of interleaved runs, ~320k-cell
mazes) against a reference-style deque+dist-list BFS: 1.99× faster in total
over 29 generated category mazes (open, random 12–55% walls, perfect,
looped, serpentine, pillars, wall-line, staircase, rooms, edge traps, thin
grids), winning 26 of 29; e.g. open 565×565 56 ms vs 150 ms, random-25%
11 ms vs 36 ms, perfect maze 47 ms vs 73 ms, serpentine (path 159999)
74 ms vs 85 ms, random-37% unreachable 1.1 ms vs 119 ms. On the practice
test, whole-process net of a null control: 35 ms vs 95 ms reference-style.
Verified exact against the provided examples and fuzzed against a plain
BFS oracle (thousands of mazes across all engines, including forced
bitset→bidirectional switches).
