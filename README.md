# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/emasinves0-commits/minimum-vertex-cover-kernel/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/emasinves0-commits/minimum-vertex-cover-kernel/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected graphs
of up to 40 vertices, in pure Python (standard library only), built for the
[make.fun bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
where the least CPU time among exact solvers wins.

## How it works

`main.py` reads the batch from the single file in `/input` and writes one
integer per graph to the matching file in `/output` (with a stdin/stdout
fallback for local checks). Duplicate edges fold into adjacency bitmasks at
parse time. Each graph is split into connected components, renumbered by
ascending degree, and reduced by repeatedly taking degree-<=1 vertices into
a maximum independent set. Sparse cores that turn out bipartite are settled
by Koenig's theorem (maximum matching); the remaining hard core is solved by
a Tomita-style maximum-clique branch and bound on the complement graph,
where greedy colouring of the complement — each colour class a clique of
the original graph — bounds the independent set. The cover size is the
active vertex count minus the maximum independent set size.

## Run

```sh
python3 main.py < sample.txt
```

## License

MIT
