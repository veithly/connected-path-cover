# Connected Path Cover

Compute the exact coverage optimum for three congruence families that
share two different interfaces. The solver uses Python integers, no
runtime dependencies, and at most four positive weight breakpoints.

## Use

Copy `connected_path_cover.py` onto your import path, or install this
directory with `python -m pip install .`.

```python
from connected_path_cover import minimum_holes, maximum_coverage

# Moduli (2, 30, 3), exact phase quotas (1, 4, 2), common period 30.
assert minimum_holes(2, 3, 1, 5, 1, 1, 4, 2) == 1
assert maximum_coverage(2, 3, 1, 5, 1, 1, 4, 2) == 29
assert minimum_holes(2, 3, 1, 5, 1, 1, 4, 2, periods=3) == 3
```

## Inputs and scope

The positional factors `l, r, A, B, C` must be positive, pairwise coprime
integers; factors of 1 are allowed. The three moduli are `l*A`, `l*r*B`,
and `r*C`. Integers `a, b, c` give the exact numbers of distinct residues
selected for those moduli. Each quota is between zero and its modulus.
The keyword `periods` is a nonnegative integer, defaulting to one; the
common period is `l*r*A*B*C`.

The return value is an attainable optimum over all choices of phases
with those quotas, not a phase assignment. Arbitrary overlap graphs,
arbitrary weights, and partial periods are outside the model. Counts
are exact even when a common period is far too large to enumerate.

## How it works

Split each common period into cells indexed by the two shared
remainders. A cell's uncovered size is the product of the three
unselected local counts. For fixed selections of the other families,
moving left-side selections between rows changes the total linearly.
An optimum can therefore fill rows, leaving at most one partly filled
row. The same argument applies to the right-side columns. The exact
side quotas determine the two remaining-count profiles.

Multiply the nonzero row and column deficits. That gives at most four
different weights. Each cell contributes `B` middle choices of the
same weight. Selecting the greatest weights first is optimal; the
solver computes the same value by counting, between successive
weights, how many active choices remain after the middle quota. It
never constructs the grid or scans the common period.

## Verify

Run `python -m unittest discover -s tests -v`. The tests compare against
independent literal residue masks for every quota in several small
systems and exercise cases with overlapping interfaces, boundary
quotas, multiple periods, and large integers.
