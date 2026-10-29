<p align="center">
  <img src="Logo_AutoGraph.png" alt="AutoGraph handwritten logo with a directed many-body diagram" width="760">
</p>

# AutoGraph

AutoGraph generates connected many-body diagrams and their algebraic expressions.
It enumerates allowed directed graphs from operator vertices, then evaluates their
contractions with Wick's theorem. The project supports coupled-cluster, many-body
perturbation theory, and self-energy examples.

AutoGraph writes LaTeX expressions, Python contractions compatible with
`opt_einsum`, or input for the AMC angular-momentum-coupling code. Its Python
output is a fragment for a numerical implementation rather than a solver.

## Build

A C++20 compiler, Armadillo, BLAS, and LAPACK are required. On GNU/Linux or
WSL, adjust the Armadillo settings in the makefile if needed, then run:

```bash
make -f Makefiles/makefile_GNU
```

This builds `Main.exe`.

## Quick start

Generate the default LaTeX output for the CCSD example:

```bash
./Main.exe Examples/CCSD.in
```

Choose a different output format with `--format=latex`, `--format=einsum`,
or `--format=amc`. For example:

```bash
./Main.exe Examples/CCSD.in --format=einsum
```

Run `./Main.exe --help` for the command summary. Input files define the
operator vertices and the diagrams to generate.

## Examples and paper

The [Examples](Examples/) folder includes [CCSD](Examples/CCSD.in),
[time-ordered MBPT](Examples/Mbpt.in), [self-energy](Examples/SelfEnergy.in),
and [equation-of-motion CC](Examples/Eom_Ccsd.in) inputs. 
The
[manuscript](diagram_generation_manuscript.tex) describes the formalism and
algorithm in detail.
