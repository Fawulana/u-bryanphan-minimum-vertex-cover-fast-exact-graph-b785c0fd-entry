"""Exact minimum vertex cover sizes for a batch of undirected graphs.

Reads the batch from the only file in the input directory
($MAKEFUN_INPUT_DIR, default /input) and writes one integer per graph
to the matching file in the output directory ($MAKEFUN_OUTPUT_DIR,
default /output).

Method: minimum vertex cover = N - (maximum independent set size).
Each graph is split into connected components (bitmask BFS, which
also 2-colours each component).  Bipartite components are solved by
Koenig's theorem (alpha = |V| - maximum matching, augmenting paths
seeded by a greedy matching).  A component with a vertex of degree
<= 1 is leaf-peeled: such a vertex can always be taken into a
maximum independent set together with the removal of its neighbour,
which solves trees and forests outright.  The remaining core is
solved exactly as a maximum clique problem on the complement graph
with a bitset branch-and-bound (Tomita-style): greedy colouring of
the candidate set (colour classes are cliques of the original
graph, built by intersecting adjacency masks) gives an upper bound
per vertex, vertices are branched on in reverse colour order, and
greedy independent sets seed the lower bound.  For a single sparse
component the vertices are first relabelled in reverse greedy
independent-set peeling order, which measurably shrinks the search
tree on regular graphs.
"""

import os

BIT = [1 << i for i in range(40)]


def max_clique(adj, s):
    """Size of a maximum independent set inside vertex mask s.

    Equivalently a maximum clique of the complement graph restricted
    to s, found by colouring branch-and-bound over bitmasks.
    """
    cadj = [s & ~adj[v] & ~BIT[v] for v in range(len(adj))]

    # Lower bound: greedy independent sets from a few starting vertices.
    best = 0
    starts = s
    for _ in range(4):
        if not starts:
            break
        b = starts & -starts
        starts ^= b
        p = s
        d = 0
        while True:
            d += 1
            p &= cadj[b.bit_length() - 1]
            if not p:
                break
            b = p & -p
        if d > best:
            best = d
    if best == s.bit_count():
        return best  # s itself is independent; nothing to prove
    bb = [best]

    def expand(p, depth, adj=adj, cadj=cadj, bb=bb):
        # Greedy colouring of p in the complement graph: each colour
        # class is a clique in the original graph (built by keeping
        # only common neighbours), so an independent set meets each
        # class at most once and depth + (class index + 1) bounds any
        # independent set through a vertex of that class.
        classes = []
        rest = p
        while rest:
            avail = rest
            cls = 0
            while avail:
                b = avail & -avail
                cls |= b
                avail &= adj[b.bit_length() - 1]
            classes.append(cls)
            rest &= ~cls
        ci = len(classes)
        while ci:
            ci -= 1
            if depth + ci + 1 <= bb[0]:
                return
            cls = classes[ci]
            while cls:
                b = cls & -cls
                cls ^= b
                np_ = p & cadj[b.bit_length() - 1]
                if np_:
                    expand(np_, depth + 1)
                elif depth + 1 > bb[0]:
                    bb[0] = depth + 1
                p &= ~b
                if depth + ci + 1 <= bb[0]:
                    return

    expand(s, 0)
    return bb[0]


def peel(adj, s):
    """Take every vertex of degree <= 1 into the independent set.

    Returns (taken, remaining core mask).  Taking such a vertex and
    deleting it and its neighbour preserves the optimum.
    """
    taken = 0
    while s:
        m = s
        leaf = -1
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            if (adj[v] & s).bit_count() <= 1:
                leaf = v
                break
        if leaf < 0:
            break
        taken += 1
        s &= ~(BIT[leaf] | adj[leaf])
    return taken, s


def bipartite_alpha(adj, comp, left):
    """Alpha of a bipartite component via Koenig: |V| - max matching."""
    match_r = {}
    unmatched = []
    m = left
    while m:
        b = m & -m
        u = b.bit_length() - 1
        m ^= b
        free = adj[u] & comp
        placed = False
        while free:
            bb = free & -free
            v = bb.bit_length() - 1
            free ^= bb
            if v not in match_r:
                match_r[v] = u
                placed = True
                break
        if not placed:
            unmatched.append(u)

    def augment(u, seen):
        mm = adj[u] & comp
        while mm:
            bb = mm & -mm
            v = bb.bit_length() - 1
            mm ^= bb
            if v in seen:
                continue
            seen.add(v)
            if v not in match_r or augment(match_r[v], seen):
                match_r[v] = u
                return True
        return False

    matching = len(match_r)
    for u in unmatched:
        if augment(u, set()):
            matching += 1
    return comp.bit_count() - matching


def relabelled_alpha(adj, n, us, vs):
    """Alpha of a single sparse component, or None to use the plain
    search.  Vertices are relabelled in reverse greedy independent-set
    peeling order; skipped when the first peeled independent set is
    large (alpha is then large and the plain search is already fast).
    """
    rest = (1 << n) - 1
    order = []
    first_class = -1
    while rest:
        avail = rest
        cls = 0
        while avail:
            b = avail & -avail
            cls |= b
            avail &= ~adj[b.bit_length() - 1] & ~b
        if first_class < 0:
            first_class = cls.bit_count()
            if first_class > n // 3:
                return None
        m = cls
        while m:
            b = m & -m
            order.append(b.bit_length() - 1)
            m ^= b
        rest &= ~cls
    order.reverse()
    pos = [0] * n
    for i, v in enumerate(order):
        pos[v] = i
    adj2 = [0] * n
    for u, v in zip(us, vs):
        pu = pos[u]
        pv = pos[v]
        adj2[pu] |= BIT[pv]
        adj2[pv] |= BIT[pu]
    return max_clique(adj2, (1 << n) - 1)


def independence_number(adj, n, us=None, vs=None):
    """Maximum independent set size of the graph given by adj masks."""
    rest = (1 << n) - 1
    total = 0
    first = True
    while rest:
        # One connected component by bitmask BFS, 2-colouring it.
        b = rest & -rest
        comp = b
        frontier = b
        colour = [b, 0]
        parity = 0
        bipartite = True
        while frontier:
            nb = 0
            m = frontier
            while m:
                bb = m & -m
                nb |= adj[bb.bit_length() - 1]
                m ^= bb
            if nb & colour[parity]:
                bipartite = False
            frontier = nb & ~comp
            comp |= frontier
            parity ^= 1
            colour[parity] |= frontier
        rest &= ~comp
        if comp & (comp - 1) == 0:
            total += 1  # isolated vertex
            first = False
            continue
        degsum = 0
        mindeg = 99
        m = comp
        while m:
            bb = m & -m
            d = (adj[bb.bit_length() - 1] & comp).bit_count()
            degsum += d
            if d < mindeg:
                mindeg = d
            m ^= bb
        if bipartite and degsum < 12 * comp.bit_count():
            left = colour[0] if colour[0].bit_count() <= colour[1].bit_count() else colour[1]
            total += bipartite_alpha(adj, comp, left)
        elif mindeg <= 1:
            taken, core = peel(adj, comp)
            total += taken + (max_clique(adj, core) if core else 0)
        elif first and not rest and us is not None and n >= 24 and len(us) <= 7 * n:
            r = relabelled_alpha(adj, n, us, vs)
            total += r if r is not None else max_clique(adj, comp)
        else:
            total += max_clique(adj, comp)
        first = False
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = list(map(int, fh.read().split()))

    answers = []
    i = 1
    for _ in range(data[0]):
        n = data[i]
        m = data[i + 1]
        i += 2
        seg = data[i:i + 2 * m]
        i += 2 * m
        us = seg[::2]
        vs = seg[1::2]
        adj = [0] * n
        for u, v in zip(us, vs):
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(n - independence_number(adj, n, us, vs)))

    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


main()
