[![make.fun](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=makefun)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/2402881618/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=makefun)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/2402881618/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=makefun)

# Minimum Vertex Cover — fast exact graph kernel

An exact minimum vertex cover solver in Python 3.13 (standard library
only, no network). It reads a batch of up to 64 undirected graphs
(each up to 40 vertices, repeated edges allowed) from
`/input/<id>.in` and writes the exact minimum vertex cover size of
each graph, one integer per line, to `/output/<id>.out` (the
directories come from `MAKEFUN_INPUT_DIR` / `MAKEFUN_OUTPUT_DIR` when
set, defaulting to `/input` and `/output`).

[View this bounty on make.fun](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=makefun)

## How it works

Minimum vertex cover is solved through its complement: the answer is
`N` minus the size of a maximum independent set, found exactly with
bitmask branch and bound.

- **Reductions first**: isolated vertices and leaves can always be
  taken into some maximum independent set, so they are fixed and
  removed (with their neighbour) before searching; the remaining
  graph is split into connected components, solved independently.
- **Bipartite shortcut**: an irregular component that turns out to be
  bipartite is answered directly by Koenig's theorem — minimum vertex
  cover equals maximum matching (Kuhn's algorithm on bitmask
  adjacency).
- **Tomita branch and bound**: otherwise the component is searched as
  a maximum clique in the complement graph with greedy-colouring
  bounds, seeded by a greedy independent set. Vertices are relabelled
  by ascending degree first, which makes the colouring bound much
  tighter on sparse and medium graphs; regular components keep their
  original labels, and dense graphs (average degree above 12) go
  straight to the search.
- **Fast parsing**: one `map(int, data.split())` pass over the input
  bytes; adjacency is one Python int bitmask per vertex, so repeated
  edges collapse naturally.

## Local check

```sh
mkdir -p /input /output
cp <case>.in /input/
python3 main.py
cat /output/<case>.out
```

All 3 public examples in the kit (brief sample, 64 edge cases, and
the 38-graph random-regular practice test) reproduce the reference
outputs exactly, the practice test in about 60 ms wall time including
Python start. 800 randomized small graphs (N up to 16, densities
0–1) checked against an independent brute-force reference agree with
0 mismatches, and stress batches of 64 hard 40-vertex graphs
(random regular of degree 3–13, random, triangle-free, bipartite,
planted-cover) each solve in roughly 10–95 ms, well inside the
1.9 s per-test cap.
