# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun bounty](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/akdeaso/minimum-vertex-cover/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/akdeaso/minimum-vertex-cover/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the [make.fun bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).

Exact minimum vertex cover size for batches of up to 64 undirected
graphs (N <= 40), least CPU wins. Pure Python 3 standard library.

## How it works

- Edge lines repeat across a batch, so each distinct line is parsed
  once and cached as `(u, bit(v), v, bit(u))`; duplicate and reversed
  edges fold into adjacency bitmasks at parse time.
- Kernel reductions first: isolated and leaf vertices are peeled
  (a leaf goes into the independent set, its neighbour into the
  cover), then the graph splits into connected components.
- Bipartite components are solved exactly by Koenig's theorem with
  a greedy-first maximum matching (augmenting paths only for
  vertices greedy left unmatched).
- Hard cores go to a bit-parallel maximum-clique search on the
  complement graph (a minimum cover is the complement of a maximum
  independent set), with a greedy colouring bound that only records
  colour classes able to beat the incumbent.

Verified locally against brute force on 6,000 random graphs
(N <= 16, densities 0 to 1, 0 mismatches) and against the kit's
three public examples.

## License

MIT — see [LICENSE](LICENSE).
