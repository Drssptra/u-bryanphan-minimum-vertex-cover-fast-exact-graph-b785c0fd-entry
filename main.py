"""Exact minimum vertex cover for graphs up to 40 vertices.

Per connected component: bipartite components are solved in polynomial
time via Koenig's theorem (size of a maximum matching).  Other components
are kernelised (isolated vertices dropped, leaf neighbours forced into
the cover) and then solved as a maximum independent set, i.e. a maximum
clique in the complement graph, with a Tomita-style branch and bound
using a greedy colouring bound over integer bitmasks.  Answer for a
component is n - alpha, where alpha is the independence number.
"""
import os
import sys

sys.setrecursionlimit(10000)


def _components(mask, adj):
    comps = []
    rest = mask
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        rest ^= seed
        while frontier:
            nbrs = 0
            f = frontier
            while f:
                b = f & -f
                nbrs |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nbrs & rest
            comp |= frontier
            rest ^= frontier
        comps.append(comp)
    return comps


def _bipartite_matching(mask, adj):
    """Max matching size if the induced subgraph is bipartite, else -1."""
    color = {}
    left = []
    rest = mask
    while rest:
        seed = (rest & -rest).bit_length() - 1
        color[seed] = 0
        left.append(seed)
        queue = [seed]
        rest &= ~(1 << seed)
        head = 0
        while head < len(queue):
            v = queue[head]
            head += 1
            nbrs = adj[v] & mask
            while nbrs:
                b = nbrs & -nbrs
                u = b.bit_length() - 1
                nbrs ^= b
                cu = color.get(u)
                if cu is None:
                    color[u] = color[v] ^ 1
                    if color[u] == 0:
                        left.append(u)
                    queue.append(u)
                    rest &= ~b
                elif cu == color[v]:
                    return -1
    match_r = {}
    matched_l = set()
    for v in left:  # greedy pre-matching
        nbrs = adj[v] & mask
        while nbrs:
            b = nbrs & -nbrs
            u = b.bit_length() - 1
            nbrs ^= b
            if u not in match_r:
                match_r[u] = v
                matched_l.add(v)
                break

    def augment(v, seen):
        nbrs = adj[v] & mask
        while nbrs:
            b = nbrs & -nbrs
            u = b.bit_length() - 1
            nbrs ^= b
            if u in seen:
                continue
            seen.add(u)
            w = match_r.get(u)
            if w is None or augment(w, seen):
                match_r[u] = v
                return True
        return False

    size = len(matched_l)
    for v in left:
        if v not in matched_l and augment(v, set()):
            size += 1
    return size


def _kernel(mask, adj):
    """Drop isolated vertices; force leaf neighbours into the cover.

    Returns (forced_count, reduced_mask)."""
    forced = 0
    while mask:
        changed = False
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            if not mask & b:
                continue
            nbrs = adj[v] & mask
            if not nbrs:
                mask ^= b
                changed = True
            elif nbrs & (nbrs - 1) == 0:
                forced += 1
                mask &= ~nbrs
                changed = True
        if not changed:
            break
    return forced, mask


def _max_clique_size(adj_c, n):
    """Tomita-style branch and bound with greedy colouring bound.

    adj_c[i] is the neighbour bitmask of local vertex i."""
    best = 0
    order = sorted(range(n), key=lambda i: -adj_c[i].bit_count())
    for start in order[:6]:  # greedy clique lower bounds
        cand = adj_c[start]
        size = 1
        for v in order:
            if cand >> v & 1:
                size += 1
                cand &= adj_c[v]
        if size > best:
            best = size
    if best == n:
        return best

    adj = adj_c

    def expand(depth, cand):
        nonlocal best
        # Greedy colouring: partition cand into independent sets; the
        # colour number of a vertex bounds any clique through it.
        verts = []
        bounds = []
        vappend = verts.append
        bappend = bounds.append
        colour = 0
        p = cand
        while p:
            colour += 1
            avail = p
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                avail ^= b
                p ^= b
                vappend(v)
                bappend(colour)
                avail &= ~adj[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return
            v = verts[i]
            new_cand = cand & adj[v]
            if new_cand:
                expand(depth + 1, new_cand)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~(1 << v)

    expand(0, (1 << n) - 1)
    return best


def _solve_component(mask, adj):
    matching = _bipartite_matching(mask, adj)
    if matching >= 0:
        return matching
    forced, mask = _kernel(mask, adj)
    if not mask:
        return forced
    comps = _components(mask, adj)
    if len(comps) > 1:
        return forced + sum(_solve_component(c, adj) for c in comps)
    verts = []
    m = mask
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    # Low original degree first == high complement degree first, which
    # makes the greedy colouring bound tighter.
    verts.sort(key=lambda v: (adj[v] & mask).bit_count())
    n = len(verts)
    pos = [-1] * (max(verts) + 1)
    for i, v in enumerate(verts):
        pos[v] = i
    full = (1 << n) - 1
    adj_c = [0] * n
    for i, v in enumerate(verts):
        nbrs = adj[v] & mask
        mapped = 0
        while nbrs:
            b = nbrs & -nbrs
            mapped |= 1 << pos[b.bit_length() - 1]
            nbrs ^= b
        adj_c[i] = full & ~mapped & ~(1 << i)
    return forced + n - _max_clique_size(adj_c, n)


def solve_graph(n, adj, loop_mask):
    total = loop_mask.bit_count()
    mask = ((1 << n) - 1) & ~loop_mask
    for comp in _components(mask, adj):
        if comp & (comp - 1):
            total += _solve_component(comp, adj)
    return total


def solve_bytes(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    t = nums[0]
    idx = 1
    answers = []
    cache = {}
    for _ in range(t):
        if idx + 1 >= len(nums):
            break
        n = nums[idx]
        m = nums[idx + 1]
        idx += 2
        adj = [0] * n
        loop_mask = 0
        for _ in range(m):
            if idx + 1 >= len(nums):
                break
            u = nums[idx]
            v = nums[idx + 1]
            idx += 2
            if u == v:
                if 0 <= u < n:
                    loop_mask |= 1 << u
            elif 0 <= u < n and 0 <= v < n:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        key = (n, loop_mask, tuple(adj))
        ans = cache.get(key)
        if ans is None:
            ans = solve_graph(n, adj, loop_mask)
            cache[key] = ans
        answers.append(ans)
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    try:
        names = sorted(f for f in os.listdir(in_dir) if f.endswith(".in"))
    except OSError:
        names = []
    if names:
        os.makedirs(out_dir, exist_ok=True)
        for name in names:
            with open(os.path.join(in_dir, name), "rb") as fh:
                answers = solve_bytes(fh.read())
            with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
                fh.write("".join("%d\n" % a for a in answers))
    else:
        answers = solve_bytes(sys.stdin.buffer.read())
        sys.stdout.write("".join("%d\n" % a for a in answers))


if __name__ == "__main__":
    main()
