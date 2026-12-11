<p align="center">
  <img src="Logo_AutoGraph.png" alt="AutoGraph handwritten logo with a directed many-body diagram" width="760">
</p>

# AutoGraph

AutoGraph generates many-body diagrams and their algebraic expressions. It
enumerates all contraction patterns of a set of operator vertices as adjacency
matrices, then evaluates each one with Wick's theorem. The same engine covers
coupled-cluster theory (including its Bogoliubov generalization and three-body
Hamiltonians), equation-of-motion coupled cluster, many-body perturbation theory,
and self-energy diagrams.

AutoGraph writes LaTeX expressions, Python contractions compatible with
`opt_einsum`, or input for the AMC angular-momentum-coupling code.

## Build

A C++20 compiler, Armadillo, BLAS, and LAPACK are required; the program runs
serially, without MPI or OpenMP. On GNU/Linux or WSL, adjust the Armadillo
settings in the makefile if needed, then run:

```bash
git clone https://github.com/francesco-marino/AutoGraph.git
cd AutoGraph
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

The [Examples](Examples/) folder contains the inputs and reference outputs for
the applications discussed in the AutoGraph paper, together with a few
additional examples. All reference outputs were produced by the current version
of the code.

| Application | Input | Reference output | Diagrams |
| --- | --- | --- | --- |
| Coupled cluster, two-body Hamiltonian | [CCSD.in](Examples/CCSD.in), [Coupled_Cluster_Eqs.in](Examples/Coupled_Cluster_Eqs.in) | [CCSD.out](Examples/CCSD.out), [CCSDT.out](Examples/CCSDT.out), [CCSDTQ.out](Examples/CCSDTQ.out), [CCSDTQP.out](Examples/CCSDTQP.out), [CCSDTQPH.out](Examples/CCSDTQPH.out) | 48, 102, 183, 289, 431 |
| Coupled cluster, three-body Hamiltonian | [Coupled_Cluster_Eqs.in](Examples/Coupled_Cluster_Eqs.in) | [CCSD_3B.out](Examples/CCSD_3B.out), [CCSDT_3B.out](Examples/CCSDT_3B.out), [CCSDTQ_3B.out](Examples/CCSDTQ_3B.out) | 116, 376, 822 |
| Similarity-transformed Hamiltonian (CCSD) | [Hbar_ccsd.in](Examples/Hbar_ccsd.in) | [Hbar_ccsd.out](Examples/Hbar_ccsd.out) | 94 |
| Bogoliubov coupled cluster | [Bogoliubov_Ccsdt.in](Examples/Bogoliubov_Ccsdt.in) | [BCCSD.out](Examples/BCCSD.out), [BCCSDT.out](Examples/BCCSDT.out), [BCCSDTQ.out](Examples/BCCSDTQ.out), [BCCSDTQP.out](Examples/BCCSDTQP.out) | 27, 50, 81, 120 |
| Time-ordered MBPT energy, 2nd to 6th order | [Mbpt.in](Examples/Mbpt.in) | [Mbpt.out](Examples/Mbpt.out) | 28183 |
| Time-ordered self-energy, 2nd and 3rd order | [SelfEnergy.in](Examples/SelfEnergy.in) | [SelfEnergy.out](Examples/SelfEnergy.out) | 20 |
| EOM-CCSD, right and left | [Eom_Ccsd.in](Examples/Eom_Ccsd.in) | [Eom_Ccsd.out](Examples/Eom_Ccsd.out), [Eom_Ccsd.amc](Examples/Eom_Ccsd.amc), [Eom_Ccsd.tex](Examples/Eom_Ccsd.tex) | 26 |
| Particle-attached and -removed EOM (EA, IP, DEA, DIP) | [Eom_1pa.in](Examples/Eom_1pa.in), [Eom_1pr.in](Examples/Eom_1pr.in), [Eom_2pa.in](Examples/Eom_2pa.in), [Eom_2pr.in](Examples/Eom_2pr.in) | [Eom_1pa.out](Examples/Eom_1pa.out), [Eom_1pr.out](Examples/Eom_1pr.out), [Eom_2pa.out](Examples/Eom_2pa.out), [Eom_2pr.out](Examples/Eom_2pr.out) | 8, 8, 19, 19 |
| `opt_einsum` contractions (NuLattice demonstration) | [CCSD.in](Examples/CCSD.in), [Coupled_Cluster_Eqs.in](Examples/Coupled_Cluster_Eqs.in) | [CCSD.einsum](Examples/CCSD.einsum), [CCSDT.einsum](Examples/CCSDT.einsum) | 48, 102 |
| Coupled-cluster Lambda equations | [Lambda.in](Examples/Lambda.in) | [Lambda.out](Examples/Lambda.out) | 29 |
| CCSDT-1a approximation | [CCSDT1.in](Examples/CCSDT1.in) | [CCSDT1.out](Examples/CCSDT1.out) | 57 |

`Coupled_Cluster_Eqs.in` and `Bogoliubov_Ccsdt.in` cover several truncations:
edit their final `Diagram` block to choose one (the files list the settings).
Each `.out` and `.einsum` file starts with a short comment header that describes
its content and gives the command, and any `Diagram` settings, that reproduce
it. `Eom_Ccsd.tex` is the angular-momentum-coupled form of the EOM-CCSD
equations, obtained by running AMC on `Eom_Ccsd.amc`:

```bash
./Main.exe Examples/Eom_Ccsd.in --format=amc > Examples/Eom_Ccsd.amc
amc -o Examples/Eom_Ccsd.tex Examples/Eom_Ccsd.amc
```

The scripts that use the `opt_einsum` output to solve the CCSD and CCSDT
equations with NuLattice are available at
[francesco-marino/NuLattice](https://github.com/francesco-marino/NuLattice).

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

## Citation

If you use AutoGraph, please cite:

F. Marino, W. Jiang, and S. Bacca, *AutoGraph: Automatic generation of
many-body graphs* (in preparation).

## License

AutoGraph is released under the [MIT License](LICENSE).
