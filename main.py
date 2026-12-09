# SPDX-License-Identifier: MIT
"""64-Maze Blitz: exact shortest path (4-directional) for a batch of grid mazes.

Strategy per maze (chosen by wall density, counted at C speed during parse):
  - Low wall density (open grids, caves, rooms): A* with Manhattan heuristic
    and depth-preferring tie-breaks, preceded by a capped reverse BFS from E
    that proves "-1" fast when E sits in a small walled pocket.
  - Higher wall density (corridors, perfect/braided mazes, dense walls):
    bidirectional BFS expanding the smaller frontier level by level.
Both searches run on a flat wall-padded grid with integer indices.
"""
import os
import sys
from heapq import heappush, heappop

_TRANS = bytes(1 if i == 35 else 0 for i in range(256))  # '#' -> 1 (wall), else 0
_INF = 1 << 30


def _plain_bfs(grid, W, s, e, n):
    dist = [-1] * n
    dist[s] = 0
    queue = [s]
    head = 0
    g = grid
    append = queue.append
    while head < len(queue):
        node = queue[head]
        head += 1
        nd = dist[node] + 1
        nb = node - W
        if not g[nb] and dist[nb] < 0:
            if nb == e:
                return nd
            dist[nb] = nd
            append(nb)
        nb = node + W
        if not g[nb] and dist[nb] < 0:
            if nb == e:
                return nd
            dist[nb] = nd
            append(nb)
        nb = node - 1
        if not g[nb] and dist[nb] < 0:
            if nb == e:
                return nd
            dist[nb] = nd
            append(nb)
        nb = node + 1
        if not g[nb] and dist[nb] < 0:
            if nb == e:
                return nd
            dist[nb] = nd
            append(nb)
    return -1


def _bidir_bfs(grid, W, s, e, n):
    df = [-1] * n
    db = [-1] * n
    df[s] = 0
    db[e] = 0
    ff = [s]
    fb = [e]
    depth_f = 0
    depth_b = 0
    best = _INF
    g = grid
    while ff and fb:
        if len(ff) <= len(fb):
            depth_f += 1
            nd = depth_f
            nf = []
            append = nf.append
            for node in ff:
                nb = node - W
                if not g[nb] and df[nb] < 0:
                    df[nb] = nd
                    append(nb)
                    ob = db[nb]
                    if ob >= 0 and nd + ob < best:
                        best = nd + ob
                nb = node + W
                if not g[nb] and df[nb] < 0:
                    df[nb] = nd
                    append(nb)
                    ob = db[nb]
                    if ob >= 0 and nd + ob < best:
                        best = nd + ob
                nb = node - 1
                if not g[nb] and df[nb] < 0:
                    df[nb] = nd
                    append(nb)
                    ob = db[nb]
                    if ob >= 0 and nd + ob < best:
                        best = nd + ob
                nb = node + 1
                if not g[nb] and df[nb] < 0:
                    df[nb] = nd
                    append(nb)
                    ob = db[nb]
                    if ob >= 0 and nd + ob < best:
                        best = nd + ob
            ff = nf
        else:
            depth_b += 1
            nd = depth_b
            nf = []
            append = nf.append
            for node in fb:
                nb = node - W
                if not g[nb] and db[nb] < 0:
                    db[nb] = nd
                    append(nb)
                    of = df[nb]
                    if of >= 0 and nd + of < best:
                        best = nd + of
                nb = node + W
                if not g[nb] and db[nb] < 0:
                    db[nb] = nd
                    append(nb)
                    of = df[nb]
                    if of >= 0 and nd + of < best:
                        best = nd + of
                nb = node - 1
                if not g[nb] and db[nb] < 0:
                    db[nb] = nd
                    append(nb)
                    of = df[nb]
                    if of >= 0 and nd + of < best:
                        best = nd + of
                nb = node + 1
                if not g[nb] and db[nb] < 0:
                    db[nb] = nd
                    append(nb)
                    of = df[nb]
                    if of >= 0 and nd + of < best:
                        best = nd + of
            fb = nf
        if depth_f + depth_b + 1 >= best:
            return best
    return best if best != _INF else -1


def _astar(grid, W, s, e, n, er, ec):
    gscore = [-1] * n
    closed = bytearray(n)
    gscore[s] = 0
    sr, sc = divmod(s, W)
    heap = [(abs(sr - er) + abs(sc - ec), 0, s)]
    g = grid
    push = heappush
    pop = heappop
    while heap:
        _f, negg, node = pop(heap)
        if closed[node]:
            continue
        closed[node] = 1
        if node == e:
            return -negg
        ng = -negg + 1
        nb = node - W
        if not g[nb] and not closed[nb]:
            old = gscore[nb]
            if old < 0 or ng < old:
                gscore[nb] = ng
                r, c = divmod(nb, W)
                push(heap, (ng + abs(r - er) + abs(c - ec), -ng, nb))
        nb = node + W
        if not g[nb] and not closed[nb]:
            old = gscore[nb]
            if old < 0 or ng < old:
                gscore[nb] = ng
                r, c = divmod(nb, W)
                push(heap, (ng + abs(r - er) + abs(c - ec), -ng, nb))
        nb = node - 1
        if not g[nb] and not closed[nb]:
            old = gscore[nb]
            if old < 0 or ng < old:
                gscore[nb] = ng
                r, c = divmod(nb, W)
                push(heap, (ng + abs(r - er) + abs(c - ec), -ng, nb))
        nb = node + 1
        if not g[nb] and not closed[nb]:
            old = gscore[nb]
            if old < 0 or ng < old:
                gscore[nb] = ng
                r, c = divmod(nb, W)
                push(heap, (ng + abs(r - er) + abs(c - ec), -ng, nb))
    return -1


def _pocket_check(grid, W, s, e, n, cap=1200):
    """Reverse BFS from E, capped. Returns exact distance if S reached,
    -1 if E's component exhausts, or None if the cap is hit."""
    seen = bytearray(n)
    seen[e] = 1
    frontier = [e]
    depth = 0
    used = 0
    g = grid
    while frontier:
        depth += 1
        nf = []
        append = nf.append
        for node in frontier:
            used += 1
            if used > cap:
                return None
            nb = node - W
            if not g[nb] and not seen[nb]:
                if nb == s:
                    return depth
                seen[nb] = 1
                append(nb)
            nb = node + W
            if not g[nb] and not seen[nb]:
                if nb == s:
                    return depth
                seen[nb] = 1
                append(nb)
            nb = node - 1
            if not g[nb] and not seen[nb]:
                if nb == s:
                    return depth
                seen[nb] = 1
                append(nb)
            nb = node + 1
            if not g[nb] and not seen[nb]:
                if nb == s:
                    return depth
                seen[nb] = 1
                append(nb)
        frontier = nf
    return -1


def solve(data):
    lines = data.split(b"\n")
    t = int(lines[0])
    idx = 1
    out = []
    trans = _TRANS
    for _ in range(t):
        head = lines[idx].split()
        idx += 1
        R = int(head[0])
        C = int(head[1])
        W = C + 2
        n = W * (R + 2)
        grid = bytearray(b"\x01") * n
        s = e = -1
        er = ec = 0
        walls = 0
        extreme_rows = 0
        for r in range(R):
            row = lines[idx]
            idx += 1
            base = (r + 1) * W + 1
            grid[base:base + C] = row[:C].translate(trans)
            rw = row.count(35)
            walls += rw
            if rw * 20 <= C or rw * 10 >= C * 9:
                extreme_rows += 1
            if s < 0:
                p = row.find(83)  # 'S'
                if p >= 0:
                    s = base + p
            if e < 0:
                p = row.find(69)  # 'E'
                if p >= 0:
                    e = base + p
                    er = r + 1
                    ec = p + 1
        cells = R * C
        if walls * 100 < cells * 22:
            ans = _pocket_check(grid, W, s, e, n)
            if ans is None:
                ans = _astar(grid, W, s, e, n, er, ec)
        elif extreme_rows * 5 >= R * 4:
            # Serpentine-style: rows are almost all-open or almost all-wall,
            # so the search is one long corridor; plain BFS is cheapest.
            ans = _plain_bfs(grid, W, s, e, n)
        else:
            ans = _bidir_bfs(grid, W, s, e, n)
        out.append(str(ans))
    return "\n".join(out) + "\n"


def main():
    inp = None
    outp = None
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    for name in names:
        if name.endswith(".in"):
            inp = os.path.join("/input", name)
            outp = os.path.join("/output", name[:-3] + ".out")
            break
    if inp is not None:
        with open(inp, "rb") as fh:
            data = fh.read()
        result = solve(data)
        os.makedirs("/output", exist_ok=True)
        with open(outp, "w") as fh:
            fh.write(result)
    else:
        data = sys.stdin.buffer.read()
        if data.strip():
            sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
