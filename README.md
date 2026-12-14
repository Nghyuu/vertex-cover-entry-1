# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Nghyuu/vertex-cover-entry-1/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Nghyuu/vertex-cover-entry-1/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for up to 64 graphs of up to 40 vertices,
in pure Python 3.13 (standard library only). Adjacency is stored as
Python-int bitmasks, so duplicate/reversed edges dedupe for free.

Each graph is split into connected components (2-colouring them on the
way), and each component is solved by the method that suits it:

- **Bipartite components** — Koenig's theorem: the answer is the size
  of a maximum matching (Kuhn's augmenting-path algorithm).
- **Very sparse non-bipartite components** — branch-and-bound on the
  cover itself, with isolated-vertex and leaf-neighbour reductions,
  a greedy maximal-matching lower bound, memoisation on the remaining
  vertex mask, and branching on a maximum-degree vertex
  (include it, or exclude it and take all its neighbours).
- **Everything else** — maximum independent set via maximum clique of
  the complement graph, using bit-parallel BBMC-style greedy colouring
  for the bound (same-colour vertices form a clique in the original
  graph), seeded with a degree-ordered greedy independent set. The
  cover size is `n - alpha`.

Input is read from the single file in `/input`, answers are written to
the matching `.out` file in `/output`, one integer per line.
