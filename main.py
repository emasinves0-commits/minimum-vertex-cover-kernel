import os
import sys


def mcq_mis(k, adj, cand):
    """Maximum independent set size in the subgraph induced by cand.

    Tomita-style maximum-clique branch and bound on the complement graph:
    greedy colouring of the complement (each colour class is a clique of
    the original graph, so the colour count bounds any independent set)
    gives the pruning bound, vertices are branched in reverse colour order.
    """
    full = (1 << k) - 1
    comp = [full & ~adj[v] & ~(1 << v) for v in range(k)]
    # greedy independent set (smallest degree first) as the incumbent
    c = cand
    best = 0
    while c:
        m = c
        bv = -1
        bd = 99
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            d = (adj[v] & c).bit_count()
            if d < bd:
                bd = d
                bv = v
        best += 1
        c &= ~((1 << bv) | adj[bv])

    def expand(P, depth):
        nonlocal best
        verts = []
        colors = []
        p = P
        color = 0
        while p:
            color += 1
            avail = p
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                verts.append(v)
                colors.append(color)
                p &= ~b
                avail &= ~b
                avail &= ~comp[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            new_p = P & comp[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            P &= ~(1 << v)

    if cand:
        expand(cand, 0)
    return best


def bipartite_mis(k, adj, cand):
    """MIS size if the induced subgraph is bipartite, else -1.

    Koenig's theorem: min vertex cover = max matching, so
    MIS = |cand| - size of a maximum matching (Kuhn's algorithm).
    """
    color = [-1] * k
    for s in range(k):
        if not (cand >> s) & 1 or color[s] >= 0:
            continue
        color[s] = 0
        stack = [s]
        while stack:
            v = stack.pop()
            nb = adj[v] & cand
            cv = color[v] ^ 1
            while nb:
                b = nb & -nb
                u = b.bit_length() - 1
                nb ^= b
                if color[u] < 0:
                    color[u] = cv
                    stack.append(u)
                elif color[u] != cv:
                    return -1
    match_r = [-1] * k

    def try_k(u, seen):
        nb = adj[u] & cand
        while nb:
            b = nb & -nb
            v = b.bit_length() - 1
            nb ^= b
            if seen[v]:
                continue
            seen[v] = True
            if match_r[v] < 0 or try_k(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    matching = 0
    for u in range(k):
        if (cand >> u) & 1 and color[u] == 0:
            if try_k(u, [False] * k):
                matching += 1
    return cand.bit_count() - matching


def component_mis(k, adj):
    """Exact MIS size of one connected component (vertices 0..k-1)."""
    cand = (1 << k) - 1
    # Leaf reduction with a degree queue: a vertex of degree <= 1 can
    # always join some maximum independent set; take it and drop its
    # (at most one) neighbour.  This collapses trees and trims cores.
    deg = [adj[v].bit_count() for v in range(k)]
    queue = [v for v in range(k) if deg[v] <= 1]
    taken = 0
    qi = 0
    while qi < len(queue):
        v = queue[qi]
        qi += 1
        if not (cand >> v) & 1 or deg[v] > 1:
            continue
        taken += 1
        drop = (1 << v) | (adj[v] & cand)
        cand &= ~drop
        m = drop
        while m:
            b = m & -m
            u = b.bit_length() - 1
            m ^= b
            nb = adj[u] & cand
            while nb:
                b2 = nb & -nb
                w = b2.bit_length() - 1
                nb ^= b2
                deg[w] -= 1
                if deg[w] <= 1:
                    queue.append(w)
    if not cand:
        return taken
    # Sparse cores are often bipartite (grids, crowns, random bipartite):
    # Koenig matching settles those without search.  Dense cores go
    # straight to the colouring-bound search, where a bipartiteness scan
    # would only add overhead.
    core = cand.bit_count()
    edges2 = 0
    m = cand
    while m:
        b = m & -m
        edges2 += (adj[b.bit_length() - 1] & cand).bit_count()
        m ^= b
    if edges2 <= 10 * core:
        r = bipartite_mis(k, adj, cand)
        if r >= 0:
            return taken + r
    return taken + mcq_mis(k, adj, cand)


def cover_size(n, adj):
    active = 0
    for v in range(n):
        if adj[v]:
            active |= 1 << v
    if not active:
        return 0
    total_mis = 0
    rest = active
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        verts = []
        m = comp
        while m:
            b = m & -m
            verts.append(b.bit_length() - 1)
            m ^= b
        k = len(verts)
        # Renumber by ascending degree: the colouring bound in mcq_mis
        # then meets high-complement-degree vertices first, which makes
        # its greedy colour classes (cliques here) far tighter.
        verts.sort(key=lambda v: adj[v].bit_count())
        pos = {v: i for i, v in enumerate(verts)}
        sub = []
        for v in verts:
            mask = 0
            mm = adj[v] & comp
            while mm:
                b = mm & -mm
                mask |= 1 << pos[b.bit_length() - 1]
                mm ^= b
            sub.append(mask)
        total_mis += component_mis(k, sub)
    return active.bit_count() - total_mis


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    i = 1
    out = []
    for _ in range(t):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(cover_size(n, adj)))
    return ("\n".join(out) + "\n").encode()


def main():
    try:
        names = os.listdir("/input")
    except OSError:
        names = []
    if names:
        name = names[0]
        with open("/input/" + name, "rb") as fh:
            data = fh.read()
        result = solve(data)
        stem = name[:-3] if name.endswith(".in") else name
        os.makedirs("/output", exist_ok=True)
        with open("/output/" + stem + ".out", "wb") as fh:
            fh.write(result)
    else:
        sys.stdout.buffer.write(solve(sys.stdin.buffer.read()))


if __name__ == "__main__":
    main()
