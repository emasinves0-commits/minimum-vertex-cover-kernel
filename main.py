import os
import sys

BIT = [1 << i for i in range(64)]


def mcq_mis(k, adj, cand):
    """Maximum independent set size in the subgraph induced by cand.

    Tomita-style maximum-clique branch and bound on the complement graph:
    greedy colouring of the complement (each colour class is a clique of
    the original graph, so the colour count bounds any independent set)
    gives the pruning bound, vertices are branched in reverse colour order.
    Vertices arrive renumbered by ascending degree, so the colouring meets
    high-complement-degree vertices first and its classes stay tight.
    """
    full = (1 << k) - 1
    comp = [full & ~adj[v] for v in range(k)]  # complement neighbours + v itself
    # greedy independent set in renumbered (ascending-degree) order
    blocked = 0
    best = 0
    m = cand
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        if not blocked & b:
            best += 1
            blocked |= b | adj[v]

    def expand(P, depth):
        nonlocal best
        verts = []
        colors = []
        va = verts.append
        ca = colors.append
        p = P
        color = 0
        while p:
            color += 1
            avail = p
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                va(v)
                ca(color)
                p &= ~b
                avail &= ~comp[v]
        for i in range(len(verts) - 1, -1, -1):
            if depth + colors[i] <= best:
                return
            v = verts[i]
            new_p = P & comp[v] & ~BIT[v]
            if new_p:
                expand(new_p, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            P &= ~BIT[v]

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
        if not cand & BIT[s] or color[s] >= 0:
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
        if cand & BIT[u] and color[u] == 0:
            if try_k(u, [False] * k):
                matching += 1
    return cand.bit_count() - matching


def component_mis(k, adj):
    """Exact MIS size of one connected component (vertices 0..k-1)."""
    cand = (1 << k) - 1
    # Leaf reduction with a degree queue: a vertex of degree <= 1 can
    # always join some maximum independent set; take it and drop its
    # (at most one) neighbour.  This collapses trees and trims cores.
    deg = [a.bit_count() for a in adj]
    queue = [v for v in range(k) if deg[v] <= 1]
    taken = 0
    qi = 0
    while qi < len(queue):
        v = queue[qi]
        qi += 1
        if not cand & BIT[v] or deg[v] > 1:
            continue
        taken += 1
        drop = BIT[v] | (adj[v] & cand)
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
    # Domination: if the closed neighbourhood of u sits inside that of v,
    # some maximum independent set excludes v, so v can leave the core.
    # Only near-universal vertices are tested as the dominated side --
    # that is where this fires (wheel hubs, complements of trees) and it
    # keeps the scan off ordinary cores.
    core_n = cand.bit_count()
    cand_v = [v for v in range(k) if cand & BIT[v] and deg[v] >= core_n - 3]
    if 0 < len(cand_v) <= 3:
        closed = {v: (adj[v] & cand) | BIT[v] for v in range(k) if cand & BIT[v]}
        for v in cand_v:
            if not cand & BIT[v]:
                continue
            cv = closed[v]
            for u, cu in closed.items():
                if u != v and cand & BIT[u] and cu | cv == cv and (cu != cv or u < v):
                    cand &= ~BIT[v]
                    break
        if not cand:
            return taken
    # Sparse cores are often bipartite (grids, crowns, random bipartite):
    # Koenig matching settles those without search.  Dense cores go
    # straight to the colouring-bound search, where a bipartiteness scan
    # would only add overhead.  deg[] still holds core degrees here.
    core = cand.bit_count()
    edges2 = 0
    maxdeg = 0
    m = cand
    while m:
        b = m & -m
        d = (adj[b.bit_length() - 1] & cand).bit_count()
        edges2 += d
        if d > maxdeg:
            maxdeg = d
        m ^= b
    if maxdeg <= 2:
        # disjoint paths and cycles: ceil(L/2) / floor(L/2) per piece
        total = taken
        rest = cand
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
            length = comp.bit_count()
            # a cycle piece has as many edges as vertices
            piece_edges = 0
            mm = comp
            while mm:
                b = mm & -mm
                piece_edges += (adj[b.bit_length() - 1] & comp).bit_count()
                mm ^= b
            total += length // 2 if piece_edges == 2 * length else (length + 1) // 2
        return total
    if edges2 <= 8 * core:
        r = bipartite_mis(k, adj, cand)
        if r >= 0:
            return taken + r
    return taken + mcq_mis(k, adj, cand)


def cover_size(n, adj):
    verts = [v for v in range(n) if adj[v]]
    if not verts:
        return 0
    # Renumber active vertices by ascending degree (see mcq_mis), then
    # solve each connected component apart.
    deg = [a.bit_count() for a in adj]
    verts.sort(key=deg.__getitem__)
    k = len(verts)
    if k == n and verts == list(range(k)):
        radj = adj
    else:
        pos = {v: i for i, v in enumerate(verts)}
        radj = []
        for v in verts:
            mask = 0
            mm = adj[v]
            while mm:
                b = mm & -mm
                mask |= BIT[pos[b.bit_length() - 1]]
                mm ^= b
            radj.append(mask)
    total_mis = 0
    rest = (1 << k) - 1
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= radj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & rest & ~comp
            comp |= frontier
        rest &= ~comp
        if comp == (1 << k) - 1:
            total_mis += component_mis(k, radj)
        else:
            cverts = []
            m = comp
            while m:
                b = m & -m
                cverts.append(b.bit_length() - 1)
                m ^= b
            cpos = {v: i for i, v in enumerate(cverts)}
            sub = []
            for v in cverts:
                mask = 0
                mm = radj[v] & comp
                while mm:
                    b = mm & -mm
                    mask |= BIT[cpos[b.bit_length() - 1]]
                    mm ^= b
                sub.append(mask)
            total_mis += component_mis(len(cverts), sub)
    return k - total_mis


def solve(data):
    nums = list(map(int, data.split()))
    if not nums:
        return b""
    t = nums[0]
    i = 1
    out = []
    bit = BIT
    for _ in range(t):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        seg = nums[i:i + 2 * m]
        i += 2 * m
        for u, v in zip(seg[0::2], seg[1::2]):
            adj[u] |= bit[v]
            adj[v] |= bit[u]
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
