# Minimum Vertex Cover: Fast Exact Graph Kernel

![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)
![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Fawulana/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-entry/rank.svg)
![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Fawulana/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd-entry/reward.svg)

Entry for the make.fun bounty
[u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd):
compute the exact minimum vertex cover size for a batch of up to 64
undirected graphs of up to 40 vertices, in pure Python (standard
library only), least CPU wins.

## Approach

Minimum vertex cover = N − (maximum independent set size), so the
solver computes the independence number of each graph:

1. **Connected components** by bitmask BFS — disjoint pieces (forests,
   unions of cycles or cliques) are solved separately and summed.
2. **Leaf peeling** on sparse components: a vertex of degree ≤ 1 can
   always be taken into a maximum independent set, deleting it and its
   neighbour. This solves trees and forests outright and shrinks
   irregular sparse graphs to a small core.
3. **Colouring branch-and-bound** on the remaining core, as a maximum
   clique problem on the complement graph (Tomita-style): greedy
   colouring of the candidate bitmask bounds every branch, vertices
   are tried in reverse colour order, and greedy independent sets seed
   the lower bound. This stays fast on dense graphs (tiny independent
   sets) and on sparse regular graphs alike.

Adjacency is stored as Python integer bitmasks throughout; input is
parsed with a single `map(int, data.split())` pass.

## I/O

Reads the batch from the only file in `$MAKEFUN_INPUT_DIR`
(default `/input`) and writes one integer per graph, in input order,
to the matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default
`/output`).

## License

MIT — see [LICENSE](LICENSE).
