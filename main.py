import os
import sys
from heapq import heappush, heappop

# bytes -> '0'/'1' translation: '#' becomes '0', everything else '1'
_TBL = bytes(48 if i == 35 else 49 for i in range(256))


def _bidir_bit(open_bits, s, e, shift, not_left, not_right):
    """Bidirectional bit-parallel BFS on a bitset grid.

    not_left / not_right kill bits wrapping across rows; pass None for a
    padded bitset (wall borders make wraps land on walls instead).
    """
    vf = 1 << s
    vb = 1 << e
    ff = vf
    fb = vb
    df = 0
    db = 0
    # avail_x = open cells not yet visited from side x. A layer expansion
    # costs the same whatever the frontier size (fixed-width big ints),
    # so the sides simply alternate; af ^= ff removes the new layer.
    af = open_bits & ~vf
    ab = open_bits & ~vb
    if not_left is None:
        while True:
            df += 1
            ff = ((ff << 1) | (ff >> 1) | (ff << shift) | (ff >> shift)) & af
            if not ff:
                return -1
            if ff & vb:
                return df + db
            vf |= ff
            af ^= ff
            db += 1
            fb = ((fb << 1) | (fb >> 1) | (fb << shift) | (fb >> shift)) & ab
            if not fb:
                return -1
            if fb & vf:
                return df + db
            vb |= fb
            ab ^= fb
    else:
        while True:
            df += 1
            ff = (((ff << 1) & not_left) | ((ff >> 1) & not_right)
                  | (ff << shift) | (ff >> shift)) & af
            if not ff:
                return -1
            if ff & vb:
                return df + db
            vf |= ff
            af ^= ff
            db += 1
            fb = (((fb << 1) & not_left) | ((fb >> 1) & not_right)
                  | (fb << shift) | (fb >> shift)) & ab
            if not fb:
                return -1
            if fb & vf:
                return df + db
            vb |= fb
            ab ^= fb


def _bidir_cell(grid, width, s, e, npad):
    """Bidirectional BFS over individual cells of a padded byte grid."""
    dist_f = [0] * npad
    dist_b = [0] * npad
    seen_f = bytearray(npad)
    seen_b = bytearray(npad)
    seen_f[s] = 1
    seen_b[e] = 1
    front_f = [s]
    front_b = [e]
    df = 0
    db = 0
    w = width
    while front_f and front_b:
        if len(front_f) <= len(front_b):
            df += 1
            nxt = []
            ap = nxt.append
            for x in front_f:
                y = x - 1
                if grid[y] != 35 and not seen_f[y]:
                    if seen_b[y]:
                        return df + dist_b[y]
                    seen_f[y] = 1; dist_f[y] = df; ap(y)
                y = x + 1
                if grid[y] != 35 and not seen_f[y]:
                    if seen_b[y]:
                        return df + dist_b[y]
                    seen_f[y] = 1; dist_f[y] = df; ap(y)
                y = x - w
                if grid[y] != 35 and not seen_f[y]:
                    if seen_b[y]:
                        return df + dist_b[y]
                    seen_f[y] = 1; dist_f[y] = df; ap(y)
                y = x + w
                if grid[y] != 35 and not seen_f[y]:
                    if seen_b[y]:
                        return df + dist_b[y]
                    seen_f[y] = 1; dist_f[y] = df; ap(y)
            front_f = nxt
        else:
            db += 1
            nxt = []
            ap = nxt.append
            for x in front_b:
                y = x - 1
                if grid[y] != 35 and not seen_b[y]:
                    if seen_f[y]:
                        return db + dist_f[y]
                    seen_b[y] = 1; dist_b[y] = db; ap(y)
                y = x + 1
                if grid[y] != 35 and not seen_b[y]:
                    if seen_f[y]:
                        return db + dist_f[y]
                    seen_b[y] = 1; dist_b[y] = db; ap(y)
                y = x - w
                if grid[y] != 35 and not seen_b[y]:
                    if seen_f[y]:
                        return db + dist_f[y]
                    seen_b[y] = 1; dist_b[y] = db; ap(y)
                y = x + w
                if grid[y] != 35 and not seen_b[y]:
                    if seen_f[y]:
                        return db + dist_f[y]
                    seen_b[y] = 1; dist_b[y] = db; ap(y)
            front_b = nxt
    return -1


def _corridor_dijkstra(grid, width, s, e, special, is_special):
    """Compress degree-2 corridors into weighted edges, then Dijkstra.

    special holds the padded cell indexes that stay as graph nodes (S, E
    and every open cell whose degree is not 2). A walk along a corridor
    is forced, so each walk yields one exact weighted edge. Each corridor
    is walked once (its cells are marked) and linked both ways.
    """
    ids = {cell: i for i, cell in enumerate(special)}
    adj = [[] for _ in special]
    walked = bytearray(len(grid))
    w = width
    g = grid
    isp = is_special
    wk = walked
    for cell in special:
        ci = ids[cell]
        for first in (cell - 1, cell + 1, cell - w, cell + w):
            if grid[first] == 35:
                continue
            if is_special[first]:
                adj[ci].append((1, ids[first]))
                continue
            if walked[first]:
                continue
            prev = cell
            cur = first
            steps = 1
            while not isp[cur]:
                wk[cur] = 1
                # corridors run straight far more often than they turn:
                # try continuing in the same direction first
                y = cur + (cur - prev)
                if g[y] != 35:
                    prev = cur; cur = y; steps += 1; continue
                y = cur - 1
                if y != prev and g[y] != 35:
                    prev = cur; cur = y; steps += 1; continue
                y = cur + 1
                if y != prev and g[y] != 35:
                    prev = cur; cur = y; steps += 1; continue
                y = cur - w
                if y != prev and g[y] != 35:
                    prev = cur; cur = y; steps += 1; continue
                y = cur + w
                if y != prev and g[y] != 35:
                    prev = cur; cur = y; steps += 1; continue
                break
            if isp[cur] and cur != cell:
                adj[ci].append((steps, ids[cur]))
                adj[ids[cur]].append((steps, ci))
    src = ids[s]
    dst = ids[e]
    dist = [-1] * len(special)
    dist[src] = 0
    heap = [(0, src)]
    while heap:
        d, u = heappop(heap)
        if d != dist[u]:
            continue
        if u == dst:
            return d
        for w, v in adj[u]:
            nd = d + w
            if dist[v] < 0 or nd < dist[v]:
                dist[v] = nd
                heappush(heap, (nd, v))
    return -1


def _solve_maze(rows_b, rows, cols):
    raw = b"".join(rows_b)
    s = raw.find(b"S")
    e = raw.find(b"E")
    n = rows * cols
    sr, sc = divmod(s, cols)
    er, ec = divmod(e, cols)

    # degree-0 shortcut: a boxed-in S or E can never be reached
    def has_open_neighbor(r, c, i):
        return ((c > 0 and raw[i - 1] != 35)
                or (c + 1 < cols and raw[i + 1] != 35)
                or (r > 0 and raw[i - cols] != 35)
                or (r + 1 < rows and raw[i + cols] != 35))

    if not has_open_neighbor(sr, sc, s) or not has_open_neighbor(er, ec, e):
        return -1

    wall_density = raw.count(35) / n
    width = cols + 2
    ps = (sr + 1) * width + sc + 1
    pe = (er + 1) * width + ec + 1

    def padded_bits():
        # '##' between rows translates to the '00' wall border pair, so
        # one join + one translate builds the whole padded bitstring
        border = b"0" * width
        body = b"##".join(rows_b).translate(_TBL)
        return int((border + b"0" + body + b"0" + border)[::-1], 2)

    def padded_grid():
        grid = bytearray(b"#" * width)
        for r in rows_b:
            grid += b"#"
            grid += r
            grid += b"#"
        grid += b"#" * width
        return grid

    if wall_density < 0.42:
        return _bidir_bit(padded_bits(), ps, pe, width, None, None)

    # dense maze: route by junction ratio (cells with >=3 open neighbors)
    bits = int(raw.translate(_TBL)[::-1], 2)
    open_count = bits.bit_count()
    left_mask = ((1 << n) - 1) // ((1 << cols) - 1)
    a = (bits << 1) & ~left_mask                      # left neighbor open
    b = (bits >> 1) & ~(left_mask << (cols - 1))      # right neighbor open
    cu = bits << cols                                 # neighbor above open
    d = bits >> cols                                  # neighbor below open
    junction = ((a & b & cu) | (a & b & d) | (a & cu & d) | (b & cu & d)) & bits
    ratio = junction.bit_count() / open_count if open_count else 0.0

    if ratio < 0.04:
        ge2 = ((a & b) | (a & cu) | (a & d) | (b & cu) | (b & d) | (cu & d)) & bits
        deg2 = ge2 & ~junction
        grid = padded_grid()
        is_special = bytearray(len(grid))
        special = []
        m = bits & ~deg2
        while m:
            lsb = m & -m
            i = lsb.bit_length() - 1
            m ^= lsb
            r, c = divmod(i, cols)
            p = (r + 1) * width + c + 1
            is_special[p] = 1
            special.append(p)
        for p in (ps, pe):
            if not is_special[p]:
                is_special[p] = 1
                special.append(p)
        return _corridor_dijkstra(grid, width, ps, pe, special, is_special)

    # everything else (perfect/braided included): bit-parallel layers on
    # fixed-width ints beat per-cell work once corridors branch this much
    return _bidir_bit(padded_bits(), ps, pe, width, None, None)


def solve(data):
    toks = data.split()
    if not toks:
        return ""
    t = int(toks[0])
    idx = 1
    out = []
    for _ in range(t):
        rows = int(toks[idx])
        cols = int(toks[idx + 1])
        idx += 2
        rows_b = toks[idx:idx + rows]
        idx += rows
        out.append(str(_solve_maze(rows_b, rows, cols)))
    return "\n".join(out) + "\n"


def main():
    if os.path.isdir("/input"):
        names = os.listdir("/input")
        if names:
            name = names[0]
            with open(os.path.join("/input", name), "rb") as fh:
                data = fh.read()
            result = solve(data)
            os.makedirs("/output", exist_ok=True)
            stem = name[:-3] if name.endswith(".in") else name
            with open(os.path.join("/output", stem + ".out"), "w") as fh:
                fh.write(result)
            return
    data = sys.stdin.buffer.read()
    sys.stdout.write(solve(data))


if __name__ == "__main__":
    main()
