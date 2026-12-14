import os


def max_clique(verts, adj, comp):
    """Size of a maximum clique of the complement of G[comp].

    verts: vertices of one connected component of G, adj: G adjacency
    bitmasks, comp: bitmask of the component.  A maximum clique of the
    complement is a maximum independent set of G.  Tomita-style
    branch and bound with greedy-colouring upper bounds over bitmasks.
    """
    # Order by ascending G-degree (= descending complement degree):
    # better colourings and earlier pruning.
    verts.sort(key=lambda v: (adj[v] & comp).bit_count())
    n = len(verts)
    pos = {v: i for i, v in enumerate(verts)}
    hadj = [0] * n
    for i, v in enumerate(verts):
        m = comp & ~adj[v] & ~(1 << v)
        h = 0
        while m:
            lsb = m & -m
            h |= 1 << pos[lsb.bit_length() - 1]
            m ^= lsb
        hadj[i] = h

    best = 0
    # Greedy clique lower bounds from a few starting offsets.
    full = (1 << n) - 1
    for start in range(min(n, 6)):
        cand = full & ~((1 << start) - 1)
        c = 0
        while cand:
            lsb = cand & -cand
            v = lsb.bit_length() - 1
            c += 1
            cand &= hadj[v]
        if c > best:
            best = c

    def expand(P, depth):
        nonlocal best
        # Greedy colouring of P in the complement graph: order[i] got
        # colour bounds[i], so depth + bounds[i] bounds any clique
        # reachable through order[i] or earlier vertices.
        order = []
        bounds = []
        color = 0
        rest = P
        while rest:
            color += 1
            cand = rest
            while cand:
                lsb = cand & -cand
                v = lsb.bit_length() - 1
                order.append(v)
                bounds.append(color)
                rest ^= lsb
                cand &= ~hadj[v]
                if cand & lsb:
                    cand ^= lsb
        for i in range(len(order) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return
            v = order[i]
            newP = P & hadj[v]
            if newP:
                expand(newP, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            P &= ~(1 << v)

    expand(full, 0)
    return best


def cover_size(n, adj):
    """Size of a minimum vertex cover of the graph (n, adj bitmasks)."""
    # Reductions: an isolated vertex is in some maximum independent
    # set; for a leaf, some maximum independent set contains the leaf
    # (so drop the leaf and its neighbour).  Repeat until the core
    # has minimum degree >= 2.
    mask = (1 << n) - 1
    add = 0
    while True:
        m = mask
        acted = False
        while m:
            lsb = m & -m
            m ^= lsb
            if not mask & lsb:
                continue
            v = lsb.bit_length() - 1
            nb = adj[v] & mask
            if not nb:
                add += 1
                mask ^= lsb
                acted = True
            elif nb & (nb - 1) == 0:
                add += 1
                mask &= ~(lsb | nb)
                acted = True
        if not acted:
            break
    if not mask:
        return n - add
    if add:
        # Relabel the core compactly.
        verts = []
        m = mask
        while m:
            lsb = m & -m
            verts.append(lsb.bit_length() - 1)
            m ^= lsb
        pos = {v: i for i, v in enumerate(verts)}
        cadj = [0] * len(verts)
        for i, v in enumerate(verts):
            mm = adj[v] & mask
            h = 0
            while mm:
                lsb = mm & -mm
                h |= 1 << pos[lsb.bit_length() - 1]
                mm ^= lsb
            cadj[i] = h
        return n - add - len(verts) + cover_core(len(verts), cadj)
    return cover_core(n, adj)


def mis_bb(adj, comp):
    """Maximum independent set size of G[comp] by branch and bound.

    Branches on a maximum-degree vertex (take it, or drop it), with
    leaf/isolated reductions and a greedy clique-cover upper bound:
    an independent set meets each clique of a clique cover at most
    once.  This bound is near-tight on crown/planted/Kneser-style
    graphs where colouring the complement is weak, so cover_core
    routes such components here.
    """
    # Greedy minimum-degree independent set: lower bound.
    mask = comp
    best = 0
    while mask:
        m = mask
        bv = -1
        bd = 100
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            d = (adj[v] & mask).bit_count()
            if d < bd:
                bd = d
                bv = v
        best += 1
        mask &= ~((1 << bv) | adj[bv])

    def rec(mask, cur):
        nonlocal best
        while True:
            m = mask
            acted = False
            while m:
                lsb = m & -m
                m ^= lsb
                if not mask & lsb:
                    continue
                v = lsb.bit_length() - 1
                nb = adj[v] & mask
                if not nb:
                    cur += 1
                    mask ^= lsb
                    acted = True
                elif nb & (nb - 1) == 0:
                    cur += 1
                    mask &= ~(lsb | nb)
                    acted = True
            if not acted:
                break
        if not mask:
            if cur > best:
                best = cur
            return
        # Clique-cover upper bound on what is still reachable.
        cnt = 0
        mm = mask
        while mm:
            cnt += 1
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            cand = mm & adj[v]
            mm ^= lsb
            while cand:
                l2 = cand & -cand
                u = l2.bit_length() - 1
                mm ^= l2
                cand &= adj[u]
        if cur + cnt <= best:
            return
        m = mask
        bv = -1
        bd = -1
        bnb = 0
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            nb = adj[v] & mask
            d = nb.bit_count()
            if d > bd:
                bd = d
                bv = v
                bnb = nb
        rec(mask & ~((1 << bv) | bnb), cur + 1)
        rec(mask & ~(1 << bv), cur)

    rec(comp, 0)
    return best


def tight_bound(adj, comp, size):
    """True when the clique-cover bound nearly meets a greedy
    independent set that is already a quarter of the component, the
    regime where mis_bb beats max_clique (crowns, planted covers,
    Kneser graphs; not symmetric/regular graphs, where the bound is
    also tight but colouring the complement is faster)."""
    verts = []
    m = comp
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    verts.sort(key=lambda v: (adj[v] & comp).bit_count())
    blocked = 0
    lb = 0
    for v in verts:
        if not (blocked >> v) & 1:
            lb += 1
            blocked |= (1 << v) | adj[v]
    if lb * 4 < size:
        return False
    cnt = 0
    mm = comp
    while mm:
        cnt += 1
        if cnt > lb + 1:
            return False
        lsb = mm & -mm
        v = lsb.bit_length() - 1
        cand = mm & adj[v]
        mm ^= lsb
        while cand:
            l2 = cand & -cand
            u = l2.bit_length() - 1
            mm ^= l2
            cand &= adj[u]
    return True


def cover_core(n, adj):
    """Minimum vertex cover via maximum independent set per component."""
    alpha = 0
    seen = 0
    for s in range(n):
        if seen >> s & 1:
            continue
        if adj[s] == 0:
            seen |= 1 << s
            alpha += 1
            continue
        comp = 0
        stack = 1 << s
        while stack:
            lsb = stack & -stack
            v = lsb.bit_length() - 1
            stack ^= lsb
            if comp >> v & 1:
                continue
            comp |= lsb
            stack |= adj[v] & ~comp
        seen |= comp
        verts = []
        m = comp
        degsum = 0
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            verts.append(v)
            degsum += (adj[v] & comp).bit_count()
            m ^= lsb
        if degsum < 20 * len(verts) and tight_bound(adj, comp, len(verts)):
            alpha += mis_bb(adj, comp)
        else:
            alpha += max_clique(verts, adj, comp)
    return n - alpha


def main():
    name = os.listdir('/input')[0]
    with open('/input/' + name, 'rb') as f:
        data = f.read()
    it = iter(map(int, data.split()))
    t = next(it)
    out = []
    for _ in range(t):
        n = next(it)
        m = next(it)
        adj = [0] * n
        for _ in range(m):
            u = next(it)
            v = next(it)
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        out.append(str(cover_size(n, adj)))
    stem = name[:-3] if name.endswith('.in') else name
    os.makedirs('/output', exist_ok=True)
    with open('/output/' + stem + '.out', 'w') as f:
        f.write('\n'.join(out) + '\n')


if __name__ == '__main__':
    main()
