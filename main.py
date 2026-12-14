"""Exact minimum vertex cover sizes for a batch of undirected graphs.

Reads the batch from the only file in the input directory
($MAKEFUN_INPUT_DIR, default /input) and writes one integer per graph
to the matching file in the output directory ($MAKEFUN_OUTPUT_DIR,
default /output).

Method: minimum vertex cover = N - (maximum independent set size).
Each graph is split into connected components (bitmask BFS).  Sparse
components are leaf-peeled first: a vertex of degree <= 1 can always
be taken into a maximum independent set together with the removal of
its neighbour, which solves trees and forests outright and shrinks
irregular sparse graphs to a small core.  The remaining core is solved
exactly as a maximum clique problem on the complement graph with a
bitset branch-and-bound (Tomita-style): greedy colouring of the
candidate set gives an upper bound per vertex, vertices are branched
on in reverse colour order, and a greedy independent set seeds the
lower bound.  This is fast both for dense graphs (small independent
sets) and for the sparse regular graphs where plain branching on a
maximum-degree vertex explodes.
"""

import os

BIT = [1 << i for i in range(40)]


def max_clique(adj, s):
    """Size of a maximum independent set inside vertex mask s.

    Equivalently a maximum clique of the complement graph restricted
    to s, found by colouring branch-and-bound over bitmasks.
    """
    # Complement adjacency, restricted to s.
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
        while p:
            d += 1
            p &= cadj[b.bit_length() - 1]
            if not p:
                break
            b = p & -p
        if d > best:
            best = d
    best_box = [best]

    def expand(p, depth, cadj=cadj, best_box=best_box):
        # cadj/best_box are bound as defaults so the hot recursion reads
        # them as locals instead of closure cells.
        # Greedy colouring of p in the complement graph: each colour
        # class is an independent set there (a clique in the original
        # graph), so a clique meets each class at most once and
        # depth + (class index + 1) bounds any clique through a vertex
        # of that class.
        classes = []
        rest = p
        while rest:
            avail = rest
            cls = 0
            while avail:
                b = avail & -avail
                cls |= b
                rest ^= b
                avail &= ~b & ~cadj[b.bit_length() - 1]
            classes.append(cls)
        for ci in range(len(classes) - 1, -1, -1):
            if depth + ci + 1 <= best_box[0]:
                return
            cls = classes[ci]
            while cls:
                b = cls & -cls
                cls ^= b
                np_ = p & cadj[b.bit_length() - 1]
                if np_:
                    expand(np_, depth + 1)
                elif depth + 1 > best_box[0]:
                    best_box[0] = depth + 1
                p &= ~b
                if depth + ci + 1 <= best_box[0]:
                    return

    expand(s, 0)
    return best_box[0]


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


def independence_number(adj, n):
    """Maximum independent set size of the graph given by adj masks."""
    rest = (1 << n) - 1
    total = 0
    while rest:
        # One connected component by bitmask BFS.
        b = rest & -rest
        comp = b
        frontier = b
        while frontier:
            nb = 0
            m = frontier
            while m:
                bb = m & -m
                nb |= adj[bb.bit_length() - 1]
                m ^= bb
            frontier = nb & ~comp
            comp |= frontier
        rest &= ~comp
        if comp & (comp - 1) == 0:
            total += 1  # isolated vertex
            continue
        # Peel sparse components; dense ones go straight to search.
        degsum = 0
        m = comp
        while m:
            bb = m & -m
            degsum += (adj[bb.bit_length() - 1] & comp).bit_count()
            m ^= bb
        if degsum < 6 * comp.bit_count():
            taken, core = peel(adj, comp)
            total += taken + (max_clique(adj, core) if core else 0)
        else:
            total += max_clique(adj, comp)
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
        adj = [0] * n
        for _ in range(m):
            u = data[i]
            v = data[i + 1]
            i += 2
            adj[u] |= BIT[v]
            adj[v] |= BIT[u]
        answers.append(str(n - independence_number(adj, n)))

    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


main()
