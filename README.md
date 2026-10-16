# AutoGraph

AutoGraph generates connected many-body diagrams for coupled-cluster
equations.  It represents operator contractions as directed graphs, enumerates
the valid connected topologies, and evaluates them with Wick's theorem.  The
resulting expressions can be written as LaTeX, `opt_einsum`-compatible Python,
or AMC input.

The project is intended to make high-order coupled-cluster derivations
reproducible while leaving numerical solvers independent of the diagram
generator.  The accompanying paper describes the formalism and algorithms in
detail.

## Build

AutoGraph requires a C++20 MPI compiler, Armadillo, BLAS, and LAPACK.  Adjust
the Armadillo settings in the chosen makefile if necessary, then build on a
GNU/OpenMPI system with:

```bash
make -f Makefiles/makefile_GNU
```

This creates `Main.exe`.

## Use

Run an input file with the default LaTeX output:

```bash
./Main.exe Examples/CCSD.in
```

Select an output format with `--format=latex`, `--format=einsum`, or
`--format=amc`:

```bash
./Main.exe Examples/CCSD.in --format=einsum
./Main.exe Examples/Eom_Ccsd.in --format=amc > Examples/Eom_Ccsd.amc
```

Use `./Main.exe --help` for the command summary.  Input files define vertices
and diagram requests; [`Examples`](Examples/) contains CCSD, EOM, and
angular-momentum-coupled examples.
