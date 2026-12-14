[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ruofanliu2027-cyber/makefun-vertex-cover/rank.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/ruofanliu2027-cyber/makefun-vertex-cover/reward.svg)](https://make.fun/c/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for batches of up to 64 graphs of up to 40
vertices, in pure Python 3.13 (standard library only).

`main.py` reads the single input file in `/input`, and writes one integer per
graph (the size of a minimum vertex cover) to the matching file in `/output`.

## Approach

The answer is `N` minus the size of a maximum independent set, i.e. a maximum
clique in the complement graph. The solver is a bitmask branch-and-bound
maximum-clique search (Tomita-style) with greedy-colouring upper bounds,
degree ordering, and a greedy lower bound, with connected-component splitting
and isolated-vertex removal as preprocessing. Input is parsed directly from
bytes with `map(int, data.split())`.
