# Minimum Spanning Tree Blitz — Fastest Solver

[![make.fun](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![rank](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/haidildariell/mst-blitz-v3b/rank.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)
[![reward](https://make.fun/badge/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa/haidildariell/mst-blitz-v3b/reward.svg)](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa)

Entry for the make.fun bounty
[Minimum Spanning Tree Blitz](https://make.fun/bounty/u-hamsyh-minimum-spanning-tree-blitz-fastest-solver-0ebf78fa):
read one graph (`n m`, then `m` lines `u v w`, 0-based, weights up to
2^62 - 1) from `/input/<id>.in` and write the exact minimum spanning
tree total — or `-1` for a disconnected graph — to `/output/<id>.out`.
Smallest CPU time wins.

## How it is fast

- One C-level parse pass: separators become commas and the stdlib
  JSON scanner reads every integer at once, guarded by a length
  check with a plain split/map fallback for unusual whitespace.
- Tree-shaped inputs (`m == n - 1`) and all-equal weights are
  decided by connectivity alone, with no sorting.
- Dense graphs select only the lightest `4n` edges with a heap;
  if those fall short, components are contracted and only the
  lightest edge between each component pair is kept, which is
  still exact.
- Small weights (max <= 64) are bucketed by weight instead of
  sorted.
- Otherwise Kruskal runs over edges packed into single integers
  `(w << 32) | (u << 16) | v`, with a same-parent quick reject,
  union by size, path halving, and an early stop at `n - 1` edges.

## Run

```sh
python3 main.py            # /input/<id>.in -> /output/<id>.out
python3 main.py in.txt out.txt
```

## License

MIT — see [LICENSE](LICENSE).
