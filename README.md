# Exact Set Cover — dual-bound branch search

[![make.fun](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)
[![rank](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/ansyahh/exact-set-cover-dec25/rank.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/leaderboard)
[![reward](https://make.fun/badge/u-luna-dev-exact-set-cover-benchmark-python-1efc1918/ansyahh/exact-set-cover-dec25/reward.svg)](https://make.fun/bounty/u-luna-dev-exact-set-cover-benchmark-python-1efc1918)

Entry for the make.fun bounty "Exact Set Cover Benchmark (Python)":
for each instance in a batch, print the exact minimum number of subsets
covering the universe, or -1 when some element is in no subset.

## Method

Subsets are bit masks. Dominated subsets are dropped and forced subsets
(an element in exactly one subset) are taken repeatedly. A dual-feasible
weighting — each element weighted by the inverse size of the largest
subset holding it, then raised by dual ascent — plus a packing bound
give a lower bound; a greedy cover gives the upper bound. Between them,
a depth-first decision search for a cover of k subsets (k from the lower
bound up) branches on the uncovered element with the fewest covering
subsets, tries candidates by decreasing gain with dominated gains
skipped, prunes by the packing bound, and memoizes failed states.

The program reads the batch from the single file in
`$MAKEFUN_INPUT_DIR` (default `/input`) and writes answers to the
matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`).

## License

MIT
