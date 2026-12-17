"""Fastest maze shortest-path solver (make.fun bounty entry).

Adaptive hybrid:
  * small mazes  -> tight unidirectional level BFS on a padded byte grid
  * large mazes  -> packed-bitset level BFS (the whole frontier expands with
                    a handful of big-int ops per level), unbeatable while
                    the frontier is wide (open grids, random walls, rooms)
  * switch       -> if the bitset frontier stays narrow relative to the
                    level reached (long corridors, perfect mazes), convert
                    once to a byte grid and finish with bidirectional BFS
                    expanding the smaller frontier.  This avoids the pure
                    bitset blow-up of path_length x grid_size on corridors,
                    and the E-side search kills unreachable mazes whose
                    E pocket is small.  Thin grids (short side <= 32) go
                    straight to bidirectional cell BFS, and low-wall
                    mazes first get a capped cell-BFS probe from E so a
                    sealed E pocket (e.g. in a rooms maze) is proven
                    unreachable without exploring the whole S component.

Bidirectional exactness without a distance array: side-A cells carry byte
1, side-B cells byte 2, and a meeting records candidate da+db+1.  Meetings
against interior cells may overestimate, but for the shortest path's
region-crossing edge, whichever endpoint expands first sees the other
still on its frontier (exact level), so a candidate <= optimum is recorded
by the time da+db reaches the optimum; stopping when da+db >= best is
therefore exact.

Input : the only *.in file in $MAKEFUN_INPUT_DIR (default /input)
Output: <id>.out in $MAKEFUN_OUTPUT_DIR (default /output), one answer per
        maze: fewest 4-direction moves S->E, or -1 when unreachable.
Stdlib only, deterministic.
"""
import os

# --- tuning knobs (bench-adjusted) -------------------------------------------
SMALL_CELLS = 3000      # <= this many cells: plain cell BFS
SWITCH_MIN_LEVEL = 48   # don't consider switching before this bitset level
SWITCH_EVERY = 16       # check frontier width every this many levels
SWITCH_STREAK = 3       # consecutive narrow checks required to switch
# switch when the frontier is narrow (see _bitset_bfs: width threshold scaled
# by aspect ratio, frontier << level, never wide before, not still growing)
SWITCH_DIV = 2400
SWITCH_MIN_FRONTIER = 12
# E-pocket probe: if sampled wall share is in [PROBE_WALL_LO, PROBE_WALL_HI],
# run bitset BFS from E for up to PROBE_LEVELS levels before the main search;
# an exhausted E frontier proves unreachable (or finds S) almost for free.
PROBE_WALL_LO = 0.28
PROBE_WALL_HI = 0.48
PROBE_LEVELS = 48
PROBE_MAX_FRONTIER = 256
# Low-wall mazes get a capped cell-BFS E-probe instead (sealed E pocket in
# a rooms/open maze would otherwise make bitset BFS explore the whole S
# component): abort once the pocket claims more than ~cells/64 cells
# (clamped), or the frontier grows fast early (giant E component), so the
# wasted work when E is not sealed stays a fraction of a millisecond.
CELL_PROBE_MAX_CLAIMED = 700
CELL_PROBE_MIN_CLAIMED = 64
CELL_PROBE_FAST_FRONTIER = 40
CELL_PROBE_FAST_LEVEL = 16
# Thin grids: frontier width is bounded by the short side, so bitset levels
# (priced by total grid bits) never pay; bidirectional cell BFS directly.
THIN_MAX_DIM = 32
# sampled wall share >= this: corridors/dense, cell bidirectional wins outright
CELL_WALL_SHARE = 0.44
# bidirectional: freeze side B once it has claimed B_MAX_CLAIMED cells
# (exactness holds for any expansion schedule; see docstring).  Keeps the
# E-pocket win without paying two-sided search on perfect mazes / corridors
# where side A alone is cheaper.
B_MAX_CLAIMED = 20000
B_FREEZE_FRONTIER = 96

# byte -> 8 grid bytes for mask expansion (bit 1 = blocked '#', 0 = open '.')
_EXPAND = [bytes(35 if (i >> (7 - j)) & 1 else 46 for j in range(8))
           for i in range(256)]
# maze byte -> bit char: '#'->'0', '.'/'S'/'E'->'1', '\n' stays (replaced later)
_TO_BIT = bytes.maketrans(b"#\n.SE", b"0\n111")


def _cell_bfs(maze, R, C):
    """Unidirectional level BFS on a padded bytearray grid (walls = 35)."""
    W = C + 2
    border = b"#" * W
    grid = bytearray(border + b"#" + maze.replace(b"\n", b"##") + b"#" + border)
    s = maze.find(83)                       # 'S' in raw maze bytes
    start = (s // (C + 1) + 1) * W + (s % (C + 1)) + 1
    grid[start] = 35
    frontier = [start]
    level = 0
    while frontier:
        level += 1
        nxt = []
        append = nxt.append
        for p in frontier:
            n = p - 1
            b = grid[n]
            if b == 46:
                grid[n] = 35
                append(n)
            elif b == 69:                   # 'E'
                return level
            n = p + 1
            b = grid[n]
            if b == 46:
                grid[n] = 35
                append(n)
            elif b == 69:
                return level
            n = p - W
            b = grid[n]
            if b == 46:
                grid[n] = 35
                append(n)
            elif b == 69:
                return level
            n = p + W
            b = grid[n]
            if b == 46:
                grid[n] = 35
                append(n)
            elif b == 69:
                return level
        frontier = nxt
    return -1


def _bidir(grid, W, fa, da, fb, db, restart=None):
    """Bidirectional level BFS.  Grid bytes: 35 blocked, 46 open, 1 = side
    A, 2 = side B.  fa/fb are the unexpanded frontiers at exact levels
    da/db.  Expands the smaller frontier one whole level at a time; side B
    freezes after claiming B_MAX_CLAIMED cells and side A finishes alone.
    See module docstring for exactness."""
    best = 1 << 62
    b_claimed = len(fb)
    narrow = restart is not None
    da0 = da
    while fa and fb:
        if da + db >= best:
            return best
        if narrow:
            if len(fa) > 2 or len(fb) > 2:
                narrow = False
            elif da + db >= 2000 and (da + db) * 4 < restart[1] * restart[2]:
                # pure corridor with most of the maze still ahead: plain
                # cell BFS beats two-sided overhead (but never restart a
                # search that is already a large fraction done, e.g. a
                # thin 2-row maze whose whole path is ~2000)
                return _cell_bfs(restart[0], restart[1], restart[2])
        if len(fa) <= 2 and da - da0 > 4000:
            break                       # A alone in a corridor: tight loop
        if len(fb) <= len(fa):
            if (b_claimed > B_MAX_CLAIMED and len(fb) < B_FREEZE_FRONTIER) \
                    or (b_claimed > 3000 and len(fb) <= 2):
                break                   # freeze B; finish with A alone
            cand = da + db + 1
            nxt = []
            append = nxt.append
            for p in fb:
                n = p - 1
                b = grid[n]
                if b == 46:
                    grid[n] = 2
                    append(n)
                elif b == 1 and cand < best:
                    best = cand
                n = p + 1
                b = grid[n]
                if b == 46:
                    grid[n] = 2
                    append(n)
                elif b == 1 and cand < best:
                    best = cand
                n = p - W
                b = grid[n]
                if b == 46:
                    grid[n] = 2
                    append(n)
                elif b == 1 and cand < best:
                    best = cand
                n = p + W
                b = grid[n]
                if b == 46:
                    grid[n] = 2
                    append(n)
                elif b == 1 and cand < best:
                    best = cand
            fb = nxt
            db += 1
            b_claimed += len(nxt)
        else:
            cand = da + db + 1
            nxt = []
            append = nxt.append
            for p in fa:
                n = p - 1
                b = grid[n]
                if b == 46:
                    grid[n] = 1
                    append(n)
                elif b == 2 and cand < best:
                    best = cand
                n = p + 1
                b = grid[n]
                if b == 46:
                    grid[n] = 1
                    append(n)
                elif b == 2 and cand < best:
                    best = cand
                n = p - W
                b = grid[n]
                if b == 46:
                    grid[n] = 1
                    append(n)
                elif b == 2 and cand < best:
                    best = cand
                n = p + W
                b = grid[n]
                if b == 46:
                    grid[n] = 1
                    append(n)
                elif b == 2 and cand < best:
                    best = cand
            fa = nxt
            da += 1
    if not fb or not fa:
        # a side exhausted its component: best is final
        return best if best < (1 << 62) else -1
    # A-only finish against the frozen B region (byte 2, exact level db).
    # With no candidate yet, the first level that records a meeting also
    # satisfies the termination condition, so no per-level check is needed.
    if best >= (1 << 62):
        while fa:
            nxt = []
            append = nxt.append
            found = False
            for p in fa:
                n = p - 1
                b = grid[n]
                if b == 46:
                    grid[n] = 1
                    append(n)
                elif b == 2:
                    found = True
                n = p + 1
                b = grid[n]
                if b == 46:
                    grid[n] = 1
                    append(n)
                elif b == 2:
                    found = True
                n = p - W
                b = grid[n]
                if b == 46:
                    grid[n] = 1
                    append(n)
                elif b == 2:
                    found = True
                n = p + W
                b = grid[n]
                if b == 46:
                    grid[n] = 1
                    append(n)
                elif b == 2:
                    found = True
            if found:
                return da + db + 1
            fa = nxt
            da += 1
        return -1
    while fa:
        if da + db >= best:
            return best
        cand = da + db + 1
        nxt = []
        append = nxt.append
        for p in fa:
            n = p - 1
            b = grid[n]
            if b == 46:
                grid[n] = 1
                append(n)
            elif b == 2 and cand < best:
                best = cand
            n = p + 1
            b = grid[n]
            if b == 46:
                grid[n] = 1
                append(n)
            elif b == 2 and cand < best:
                best = cand
            n = p - W
            b = grid[n]
            if b == 46:
                grid[n] = 1
                append(n)
            elif b == 2 and cand < best:
                best = cand
            n = p + W
            b = grid[n]
            if b == 46:
                grid[n] = 1
                append(n)
            elif b == 2 and cand < best:
                best = cand
        fa = nxt
        da += 1
    return best if best < (1 << 62) else -1


def _bidir_from_scratch(maze, R, C):
    """Pure bidirectional cell BFS from S and E (no bitset phase)."""
    W = C + 2
    border = b"#" * W
    # no full-grid translate: S/E are unique, stamp their side bytes after
    grid = bytearray(border + b"#" + maze.replace(b"\n", b"##") +
                     b"#" + border)
    s = maze.find(83)
    e = maze.find(69)
    start = (s // (C + 1) + 1) * W + (s % (C + 1)) + 1
    goal = (e // (C + 1) + 1) * W + (e % (C + 1)) + 1
    grid[start] = 1
    grid[goal] = 2
    return _bidir(grid, W, [start], 0, [goal], 0, restart=(maze, R, C))


def _wall_share(maze):
    """Sampled wall fraction via an odd-stride slice (~8192 bytes)."""
    n = len(maze)
    if n <= 8192:
        return maze.count(35) / n
    sample = maze[::(n // 8192) | 1]
    return sample.count(35) / len(sample)


def _cell_probe_e(maze, R, C):
    """Capped cell BFS from E for low-wall mazes.  Returns the answer if
    E's component is exhausted (-1) or S is reached (distance), else None
    once the claimed-cell cap or fast-growth abort proves the E component
    is large.  Work when it aborts is bounded by the cap, independent of
    maze size, unlike a bitset probe priced by total grid bits."""
    cap = (R * C) >> 6
    if cap > CELL_PROBE_MAX_CLAIMED:
        cap = CELL_PROBE_MAX_CLAIMED
    elif cap < CELL_PROBE_MIN_CLAIMED:
        cap = CELL_PROBE_MIN_CLAIMED
    W = C + 2
    border = b"#" * W
    grid = bytearray(border + b"#" + maze.replace(b"\n", b"##") +
                     b"#" + border)
    e = maze.find(69)
    start = (e // (C + 1) + 1) * W + (e % (C + 1)) + 1
    grid[start] = 35
    frontier = [start]
    claimed = 1
    level = 0
    while frontier:
        level += 1
        nxt = []
        append = nxt.append
        for p in frontier:
            n = p - 1
            b = grid[n]
            if b == 46:
                grid[n] = 35
                append(n)
            elif b == 83:                   # 'S'
                return level
            n = p + 1
            b = grid[n]
            if b == 46:
                grid[n] = 35
                append(n)
            elif b == 83:
                return level
            n = p - W
            b = grid[n]
            if b == 46:
                grid[n] = 35
                append(n)
            elif b == 83:
                return level
            n = p + W
            b = grid[n]
            if b == 46:
                grid[n] = 35
                append(n)
            elif b == 83:
                return level
        claimed += len(nxt)
        if claimed > cap or (level < CELL_PROBE_FAST_LEVEL
                             and len(nxt) > CELL_PROBE_FAST_FRONTIER):
            return None
        frontier = nxt
    return -1


def _bitset_bfs(maze, R, C, allow_switch=True):
    """Packed-bitset level BFS over the padded grid (MSB = first cell),
    with an adaptive switch to bidirectional cell BFS on narrow frontiers."""
    W = C + 2
    total = (R + 2) * W
    share = -1.0
    if allow_switch:
        share = _wall_share(maze)
        if share < PROBE_WALL_LO:
            # before bitset setup: a sealed E pocket skips it entirely
            ans = _cell_probe_e(maze, R, C)
            if ans is not None:
                return ans
    bits = (b"0" * W + b"0" +
            maze.translate(_TO_BIT).replace(b"\n", b"00") +
            b"0" + b"0" * W)
    unseen = int(bits, 2)
    s = maze.find(83)
    e = maze.find(69)
    spos = (s // (C + 1) + 1) * W + (s % (C + 1)) + 1
    epos = (e // (C + 1) + 1) * W + (e % (C + 1)) + 1
    frontier = 1 << (total - 1 - spos)
    tbit = 1 << (total - 1 - epos)
    unseen ^= frontier
    if PROBE_WALL_LO <= share <= PROBE_WALL_HI:
        ans = _probe_e(unseen, frontier, tbit, W)
        if ans is not None:
            return ans
    if allow_switch:
        thr = total // SWITCH_DIV
        # wide grids spread the frontier over more big-int digits, making
        # each bitset level pricier: switch earlier there, later on tall ones
        aspect = (C / R) ** 0.5
        if aspect > 2.0:
            aspect = 2.0
        elif aspect < 0.5:
            aspect = 0.5
        thr = int(thr * aspect)
        if thr < SWITCH_MIN_FRONTIER:
            thr = SWITCH_MIN_FRONTIER
        narrow = 5.0 / aspect   # switch when fc * narrow < level
        next_check = SWITCH_MIN_LEVEL
    else:
        thr = -1
        narrow = 5.0
        next_check = 1 << 62
    level = 0
    streak = 0
    streak_fc0 = 0
    max_fc = 0
    while frontier:
        level += 1
        nf = ((frontier << 1) | (frontier >> 1) |
              (frontier << W) | (frontier >> W)) & unseen
        if nf & tbit:
            return level
        unseen ^= nf
        frontier = nf
        if level >= next_check:
            next_check = level + SWITCH_EVERY
            fc = frontier.bit_count()
            if fc > max_fc:
                max_fc = fc
            if fc < thr and fc * narrow < level and max_fc < thr * 3:
                if streak and fc > streak_fc0 + max(8, streak_fc0 // 4):
                    streak = 0          # frontier still growing: not a corridor
                if not streak:
                    streak_fc0 = fc
                streak += 1
                if streak >= SWITCH_STREAK and frontier:
                    return _switch_to_bidir(unseen, frontier, level,
                                            total, W, epos)
            else:
                streak = 0
    return -1


def _probe_e(unseen, sbit, tbit, W):
    """Bitset BFS from E, capped.  Returns the answer if E's component is
    exhausted (-1) or S is reached (distance), else None to continue with
    the main search."""
    rest = (unseen | sbit) ^ tbit
    frontier = tbit
    for level in range(1, PROBE_LEVELS + 1):
        nf = ((frontier << 1) | (frontier >> 1) |
              (frontier << W) | (frontier >> W)) & rest
        if nf & sbit:
            return level
        if not nf:
            return -1
        rest ^= nf
        frontier = nf
        if frontier.bit_count() > PROBE_MAX_FRONTIER:
            return None
    return None


def _switch_to_bidir(unseen, frontier, level, total, W, epos):
    """Convert bitset state to a byte grid and finish bidirectionally.
    Blocked = walls + A-visited interior; frontier cells become side A at
    exact level `level`; E becomes side B at level 0.  Any cell outside the
    A region that touches it touches the frontier, so meetings stay exact."""
    blocked = ~unseen & ((1 << total) - 1)      # walls + visited (incl. S)
    blocked ^= frontier                         # frontier is not blocked
    nbytes = (total + 7) // 8
    raw = blocked.to_bytes(nbytes, "big")
    grid = bytearray(b"".join(map(_EXPAND.__getitem__, raw)))
    pad = nbytes * 8 - total
    if pad:
        del grid[:pad]
    fa = []
    f = frontier
    while f:
        lsb = f & -f
        pos = total - lsb.bit_length()         # bit index -> cell index
        grid[pos] = 1
        fa.append(pos)
        f ^= lsb
    grid[epos] = 2
    return _bidir(grid, W, fa, level, [epos], 0)


def solve_maze(maze, mode="auto"):
    """maze: bytes of R lines joined by b'\\n' (no trailing newline)."""
    nl = maze.find(10)
    C = nl if nl >= 0 else len(maze)
    R = (len(maze) + 1) // (C + 1)
    if mode == "cell":
        return _cell_bfs(maze, R, C)
    if mode == "bidir":
        return _bidir_from_scratch(maze, R, C)
    if mode == "bitset":
        return _bitset_bfs(maze, R, C, allow_switch=False)
    if mode == "hybrid":
        return _bitset_bfs(maze, R, C, allow_switch=True)
    # auto
    if R * C <= SMALL_CELLS:
        return _cell_bfs(maze, R, C)
    if R <= THIN_MAX_DIM or C <= THIN_MAX_DIM:
        return _bidir_from_scratch(maze, R, C)
    if _wall_share(maze) >= CELL_WALL_SHARE:
        return _bidir_from_scratch(maze, R, C)
    return _bitset_bfs(maze, R, C, allow_switch=True)


def main():
    indir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outdir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for entry in os.listdir(indir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(indir)[0]
    with open(os.path.join(indir, name), "rb") as fh:
        data = fh.read()
    if data.endswith(b"\n"):
        data = data[:-1]
    answers = [str(solve_maze(maze)) for maze in data.split(b"\n\n")]
    os.makedirs(outdir, exist_ok=True)
    out_name = (name[:-3] if name.endswith(".in") else name) + ".out"
    with open(os.path.join(outdir, out_name), "wb") as fh:
        fh.write(("\n".join(answers) + "\n").encode())


if __name__ == "__main__":
    main()
