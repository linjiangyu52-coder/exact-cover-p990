# Dual-Weighted Branch and Bound: Exact Set Cover

[![make.fun competition](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/linjiangyu52-coder/exact-cover-p990/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/linjiangyu52-coder/exact-cover-p990/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

An entry for the make.fun competition
[Exact Set Cover Benchmark (Python)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918):
`main.py` reads a batch of exact set-cover instances (universe up to
40 elements, up to 64 subsets, up to 64 instances) from the input
file and writes the minimum number of subsets covering the universe
for each instance, or -1 when no cover exists.

## Method

Everything is bitmasks in Python integers. Before searching, the
solver drops duplicate and dominated subsets, forces the unique set
covering any essential element (repeatedly), and relabels elements
by ascending degree so the lowest set bit is always a rare element.

The search is iterative deepening from a lower bound to the greedy
upper bound. Three bounds prune every node:

- a fractional packing (dual) bound: element weights from a
  water-filling maximal packing, where every subset's weights sum
  to at most 1, so the ceiling of the uncovered weight bounds the
  sets still needed;
- a packing bound: a greedy clique in the element-conflict graph
  (elements no single subset covers together each need their own
  subset);
- the counting bound from the largest subset size.

Branching picks a rare uncovered element and tries its covering
subsets largest-gain first, skipping any candidate whose uncovered
part is contained in an earlier candidate's. Failed uncovered masks
are memoised with the largest slot count that already failed.

## Run it

The grader mounts one input file and expects one output file:

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

With no input directory present it reads standard input and writes
standard output, so the brief's sample also works:

```sh
printf '2\n5 4\n3 0 1 2\n2 2 3\n2 3 4\n3 0 2 4\n4 3\n2 0 1\n2 1 2\n1 0\n' | python3 main.py
# 2
# -1
```

Verified against all four public examples in the competition kit and
against brute force on 3000 random small instances.

## License

MIT — see [LICENSE](LICENSE).
