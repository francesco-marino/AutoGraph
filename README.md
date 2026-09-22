# AutoGraph

## Exponential Operators

`ExponentialOperator` expands products of the listed cluster vertices. The
optional `include_3n` setting selects terms through fourth order (`false`) or
sixth order (`true`). When omitted, it inherits `Options.include_3n`, which
defaults to `false`.

`max_number` optionally limits copies of the highest-level listed cluster
vertex. Its default is 50, so the fourth- or sixth-order limit normally
controls the expansion.
