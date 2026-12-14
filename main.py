import os

BITS = [1 << i for i in range(40)]


def _tomita(mask, cadj, best):
    # Maximum clique in the complement graph (= maximum independent set in
    # the original), Tomita-style branch and bound with greedy colouring.
    def expand(r, p):
        nonlocal best
        bits = BITS  # local alias: expand is the hot loop
        verts = []
        colors = []
        color = 0
        rest = p
        while rest:
            color += 1
            avail = rest
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                verts.append(v)
                colors.append(color)
                rest &= ~lsb
                avail &= ~lsb
                avail &= ~cadj[v]
        for i in range(len(verts) - 1, -1, -1):
            if r + colors[i] <= best:
                return
            v = verts[i]
            new_p = p & cadj[v]
            if new_p:
                expand(r + 1, new_p)
            elif r + 1 > best:
                best = r + 1
            p &= ~bits[v]

    if mask:
        expand(0, mask)
    return best


def _greedy_dyn(adj, mask):
    # Greedy independent set, always taking a minimum-degree vertex.
    count = 0
    while mask:
        m = mask
        bv = -1
        bd = 99
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & mask).bit_count()
            if d < bd:
                bd = d
                bv = v
                if bd == 0:
                    break
        count += 1
        mask &= ~(BITS[bv] | adj[bv])
    return count


def _bip_matching(adj, mask, n):
    # Size of a maximum matching if the induced subgraph is bipartite
    # (then min vertex cover = that size, by Koenig), else None.
    color0 = 0
    color1 = 0
    seen = 0
    remaining = mask
    while remaining:
        seed = remaining & -remaining
        frontier = seed
        parity = 0
        seen |= seed
        color0 |= seed
        while frontier:
            nb = 0
            fm = frontier
            while fm:
                b = fm & -fm
                fm ^= b
                nb |= adj[b.bit_length() - 1]
            nb &= mask
            if nb & (color0 if parity == 0 else color1):
                return None
            nxt = nb & ~seen
            if parity == 0:
                color1 |= nxt
            else:
                color0 |= nxt
            seen |= nxt
            frontier = nxt
            parity ^= 1
        remaining = mask & ~seen
    left = []
    m = color0
    while m:
        lsb = m & -m
        left.append(lsb.bit_length() - 1)
        m ^= lsb
    left.sort(key=lambda v: (adj[v] & color1).bit_count())
    match_r = [-1] * n
    stamp = [0] * n
    cur = [0]

    def try_k(v):
        nb = adj[v] & color1
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            if stamp[u] == cur[0]:
                continue
            stamp[u] = cur[0]
            if match_r[u] < 0 or try_k(match_r[u]):
                match_r[u] = v
                return True
        return False

    result = 0
    for v in left:
        cur[0] += 1
        if try_k(v):
            result += 1
    return result


def solve_one(n, adj):
    """Exact minimum vertex cover size via maximum independent set."""
    if n == 0:
        return 0
    degs = [a.bit_count() for a in adj]
    full = (1 << n) - 1
    # Dense graphs: colouring bound is already strong; skip reductions.
    if sum(degs) > 12 * n and min(degs) >= 2:
        cadj = [full ^ adj[v] ^ BITS[v] for v in range(n)]
        return n - _tomita(full, cadj, _greedy_dyn(adj, full))
    total = 0  # independent-set vertices fixed by reductions / components
    stack = [full]
    cadj_full = None
    while stack:
        mask = stack.pop()
        # Reduction: an isolated vertex, or a leaf, can always be taken
        # into some maximum independent set (removing it and its neighbour).
        while mask:
            m = mask
            leaf = -1
            while m:
                lsb = m & -m
                v = lsb.bit_length() - 1
                m ^= lsb
                if (adj[v] & mask).bit_count() <= 1:
                    leaf = v
                    break
            if leaf < 0:
                break
            total += 1
            mask &= ~(BITS[leaf] | adj[leaf])
        if not mask:
            continue
        # Split into connected components (solved independently).
        seed = mask & -mask
        comp = seed
        frontier = seed
        while frontier:
            nb = 0
            fm = frontier
            while fm:
                b = fm & -fm
                fm ^= b
                nb |= adj[b.bit_length() - 1]
            frontier = nb & mask & ~comp
            comp |= frontier
        if comp != mask:
            stack.append(comp)
            stack.append(mask & ~comp)
            continue
        k = mask.bit_count()
        if k <= 2:
            total += 1
            continue
        verts = []
        m = mask
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        regular = True
        d0 = degs[verts[0]]
        for v in verts:
            if degs[v] != d0:
                regular = False
                break
        if not regular and k >= 12:
            bm = _bip_matching(adj, mask, n)
            if bm is not None:
                total += k - bm
                continue
        if regular:
            if cadj_full is None:
                cadj_full = [full ^ adj[v] ^ BITS[v] for v in range(n)]
            total += _tomita(mask, cadj_full, _greedy_dyn(adj, mask))
            continue
        # Relabel by ascending degree: low-degree vertices first makes the
        # greedy colouring bound much tighter on sparse/medium graphs.
        order = sorted(verts, key=lambda v: degs[v])
        pos = {v: i for i, v in enumerate(order)}
        adj2 = [0] * k
        for i, v in enumerate(order):
            mm = adj[v] & mask
            nm = 0
            while mm:
                lsb = mm & -mm
                u = lsb.bit_length() - 1
                mm ^= lsb
                nm |= BITS[pos[u]]
            adj2[i] = nm
        full2 = (1 << k) - 1
        cadj = [full2 ^ adj2[v] ^ BITS[v] for v in range(k)]
        blocked = 0
        greedy = 0
        for v in range(k):
            if not blocked >> v & 1:
                greedy += 1
                blocked |= BITS[v] | adj2[v]
        total += _tomita(full2, cadj, greedy)
    return n - total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    nums = list(map(int, data.split()))
    answers = []
    idx = 0
    t = nums[idx]
    idx += 1
    bits = BITS
    for _ in range(t):
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            adj[u] |= bits[v]
            adj[v] |= bits[u]
        answers.append(str(solve_one(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers))
        fh.write("\n")


if __name__ == "__main__":
    main()
