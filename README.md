# AutoGraph

AutoGraph generates connected many-body diagrams and their LaTeX expressions
for coupled-cluster equations. It reads a compact text input describing
Hamiltonian, cluster, and external vertices, expands the requested products,
prunes impossible combinations, and evaluates the surviving contractions with
Wick's theorem.

## Main Features

- Coupled-cluster diagram enumeration from one- and two-body vertices, with
  optional three-body interactions.
- Named vertex groups and product expansion for concise input files.
- `ExponentialOperator` support for CCSD, CCSDT, and higher truncations.
- Wick contraction, fermionic signs, permutation operators, symmetry factors,
  and LaTeX output.
- Early excitation-level pruning before adjacency-matrix enumeration.
- Optional connected-only generation and self-loop-aware connection filtering.

## Build And Run

The WSL build uses an MPI C++ compiler, Armadillo, BLAS, and LAPACK.

```bash
make -f Makefile_WSL
./Main.exe Examples/CCSDT1.in
```

The program writes generated LaTeX equations and a final diagram count to
standard output. Input examples are available in [`Examples`](Examples/).
The examples include general EOM, one-particle-attached/removed, and
two-particle-attached/removed EOM cases.

## Input Model

`Vertex` blocks define Hamiltonian, cluster, and external operators. The
`type` may be a numerical line count such as `(2,2)` or a particle/hole
signature such as `pp,hh`.

```text
Vertex {
    name = T2
    type = pp,hh
    symbol = t
    Hvertex = false
    external = false
}
```

`Diagram` blocks combine output, Hamiltonian, and amplitude choices. Lists
are expanded into all requested combinations.

```text
Diagram {
    out = [S, D]
    H = [F, V]
    ampl = Cluster
    include_disconnected = false
}
```

## Exponential Operators

`ExponentialOperator` expands products of the listed cluster vertices. The
product limit is selected automatically from the requested Hamiltonian vertex:
AutoGraph uses the two-body limit for one- and two-body vertices and the
three-body limit when a three-body Hamiltonian vertex is selected.

`max_number` optionally limits copies of the highest-level listed cluster
vertex. Its default is 50, so the fourth- or sixth-order limit normally
controls the expansion.

`Diagram.include_disconnected` is optional and defaults to `false`. To include
three-body forces, define a three-body Hamiltonian vertex and add it to the
Hamiltonian group, as shown in [`Examples/CCSD_3N.in`](Examples/CCSD_3N.in).
