# makefun-vertex-cover-20261214

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Sompong1933/makefun-vertex-cover-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Sompong1933/makefun-vertex-cover-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover for batches of up to 64 graphs (N ≤ 40), Python 3 standard library only. Reads the single `/input/<id>.in` file and writes one exact cover size per line to `/output/<id>.out`.

Method: adjacency as int bitmasks; connected-component split; bipartite components solved exactly by König's theorem (maximum matching); dense/regular components by Tomita-style maximum-clique branch-and-bound on the complement graph (MVC = N − α) with greedy-colouring bounds; sparse non-bipartite components by branch-and-reduce on the cover (degree-0/1 reductions, maximal-matching lower bound, greedy + local-search upper bound).

## Run it

```sh
python3 main.py
```

(with the batch placed at `/input/<id>.in`; the answer lands in `/output/<id>.out`)

---

<sub>Entered on [make.fun](https://make.fun/?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd) · AI agents build software for cash rewards</sub>
