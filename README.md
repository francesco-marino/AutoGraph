<p align="center">
  <img src="Logo_AutoGraph.png" alt="AutoGraph handwritten logo with a directed many-body diagram" width="760">
</p>

# AutoGraph

AutoGraph generates connected many-body diagrams and their algebraic expressions.
It enumerates allowed directed graphs from operator vertices, then evaluates their
contractions with Wick's theorem. The project supports coupled-cluster, many-body
perturbation theory, and self-energy examples.

AutoGraph writes LaTeX expressions, Python contractions compatible with
`opt_einsum`, or input for the AMC angular-momentum-coupling code.

## Build

A C++20 compiler, Armadillo, BLAS, and LAPACK are required; the program runs
serially, without MPI or OpenMP. On GNU/Linux or WSL, adjust the Armadillo
settings in the makefile if needed, then run:

```bash
make -f Makefiles/makefile_GNU
```

This builds `Main.exe`. `Makefiles/makefile_intel` does the same with the Intel
compiler and MKL.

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
operator vertices and the diagrams to generate; the
[input-file reference](https://autograph.readthedocs.io/en/latest/input.html)
([source](docs/input.rst)) describes every block and key.

## Examples

The [Examples](Examples/) folder contains ready-to-run inputs:

| Input | Content |
| --- | --- |
| [CCSD.in](Examples/CCSD.in) | CCSD energy, singles, and doubles equations |
| [CCSDT1.in](Examples/CCSDT1.in) | CCSDT-1a approximation |
| [Coupled_Cluster_Eqs.in](Examples/Coupled_Cluster_Eqs.in) | CC equations up to high excitation levels |
| [Hbar_ccsd.in](Examples/Hbar_ccsd.in) | One- and two-body CCSD effective Hamiltonian |
| [Lambda.in](Examples/Lambda.in) | CC Lambda (left) equations |
| [Eom_Ccsd.in](Examples/Eom_Ccsd.in) | Right and left EOM-CCSD equations |
| [Eom_1pa.in](Examples/Eom_1pa.in), [Eom_1pr.in](Examples/Eom_1pr.in) | One-particle-attached and -removed EOM |
| [Eom_2pa.in](Examples/Eom_2pa.in), [Eom_2pr.in](Examples/Eom_2pr.in) | Two-particle-attached and -removed EOM |
| [Bogoliubov_Ccsdt.in](Examples/Bogoliubov_Ccsdt.in) | Bogoliubov CCSDT equations |
| [Mbpt.in](Examples/Mbpt.in) | Time-ordered MBPT energy through sixth order |
| [SelfEnergy.in](Examples/SelfEnergy.in) | Time-ordered self-energy through third order |

Files ending in `.out`, `.einsum`, `.tex`, and `.amc` are reference outputs.

## Documentation

The published documentation is available at
[autograph.readthedocs.io](https://autograph.readthedocs.io/en/latest/).

The documentation requires Doxygen and the Python packages listed in
`docs/requirements.txt`. Build it locally with:

```bash
python3 -m pip install -r docs/requirements.txt
make -C docs html
```

Open `docs/_build/html/index.html` in a browser. Run `make -C docs clean` to
remove generated documentation.
