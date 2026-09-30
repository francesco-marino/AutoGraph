# EPJ A plan: CCSD input example

## Aim and presentation style

This is a plan for a compact manuscript subsection, tentatively titled
`A CCSD input example`. Its aim is to show how a familiar CCSD calculation is
specified in AutoGraph, not to rederive coupled-cluster theory. Limit the
theory introduction to

\[
T = T_1 + T_2, \qquad \bar H = (H_N e^T)_C, \qquad H_N = F + V,
\]

and state that the example generates connected singles and doubles
projections. The energy projection is obtained by adding `0` to the output
list and can be mentioned in one sentence.

Follow the NuLattice example pattern: use a short, numbered code listing with
a caption, then immediately explain the relevant lines in prose. Use three
small listings rather than one long configuration file. In the final paper,
place the exact input text in `lstlisting` environments (not in manually
formatted `verbatim` blocks), with a concise descriptive caption. The
repository should contain the full, runnable version of the concatenated
listings.

Suggested preamble support, if it is not already present:

```latex
\usepackage{listings}
\lstset{basicstyle=\ttfamily\small,columns=fullflexible,
        frame=single,breaklines=true}
```

`language={}` is intentional below: the AutoGraph input language is neither
C++ nor Python, and it is better to show it without misleading syntax
highlighting.

## Draft manuscript subsection in LaTeX

The following is intended to be copied and refined in the manuscript source.
The three listings use the current, implemented AutoGraph configuration
syntax.

```latex
\subsection{A CCSD input example}\label{sec:ccsd-example}

As a basic example, we generate the connected CCSD contributions to the
singles and doubles projections of
\begin{equation}
  \bar H = \left(H_N e^T\right)_C, \qquad
  H_N = F + V, \qquad T = T_1 + T_2 .
\end{equation}
Here, $F$ and $V$ denote the one- and two-body components of the
normal-ordered Hamiltonian. AutoGraph represents each operator factor by a
\texttt{Vertex} input block. Listing~\ref{lst:ccsd-vertices} defines the
Hamiltonian and cluster-amplitude vertices used below.
```

### Listing 1 — operator vertices

```latex
\begin{lstlisting}[language={},caption={Hamiltonian and cluster vertices for
the CCSD example.},label={lst:ccsd-vertices}]
Vertex {
    name = F
    type = (1,1)
    symbol = f
    Hvertex = true
    external = false
}
Vertex {
    name = V
    type = (2,2)
    symbol = v
    Hvertex = true
    external = false
}

Vertex {
    name = T1
    type = p,h
    symbol = t
    Hvertex = false
    external = false
}
Vertex {
    name = T2
    type = pp,hh
    symbol = t
    Hvertex = false
    external = false
}
\end{lstlisting}
```

### Text immediately after Listing 1

```latex
The fields \texttt{name} and \texttt{symbol} specify, respectively, the
identifier used in the input and the tensor symbol used in the generated
expressions. The numerical signatures \texttt{(1,1)} and \texttt{(2,2)}
specify the numbers of outgoing and incoming lines of the Hamiltonian
vertices. The particle--hole signatures \texttt{p,h} and \texttt{pp,hh}
define the singles and doubles cluster amplitudes. In these signatures, the
substring before (after) the comma denotes the outgoing (incoming) lines.
The flag \texttt{Hvertex = true} identifies a Hamiltonian vertex in an
individual diagram specification.
```

### Listing 2 — external projection lines

```latex
\begin{lstlisting}[language={},caption={External vertices selecting the
singles and doubles CCSD projections.},label={lst:ccsd-external}]
Vertex {
    name = S
    type = p,h
    symbol = S
    Hvertex = false
    external = true
}
Vertex {
    name = D
    type = pp,hh
    symbol = D
    Hvertex = false
    external = true
}
\end{lstlisting}
```

### Text immediately after Listing 2

```latex
The external vertices in Listing~\ref{lst:ccsd-external} select the
projected equation. The vertex \texttt{S} has the singles signature and
\texttt{D} the doubles signature. Setting \texttt{external = true} marks
these factors as external vertices rather than cluster amplitudes. The
special output choice \texttt{0}, used without an external vertex, requests
the energy projection; it can therefore be added to the output list when the
energy equation is required.
```

### Listing 3 — Hamiltonian group, exponential, and diagram request

```latex
\begin{lstlisting}[language={},caption={Assembly of the CCSD Hamiltonian,
cluster exponential, and connected diagram request.},label={lst:ccsd-request}]
Vertex {
    name = Ham
    vertices = [F, V]
}

ExponentialOperator {
    name = Ccsd
    vertices = [T1, T2]
    include_3n = false
}

Diagram {
    out = [S, D]
    H = Ham
    ampl = Ccsd
}
\end{lstlisting}
```

### Text immediately after Listing 3

```latex
The block named \texttt{Ham} is a vertex group that selects either $F$ or
$V$ as the Hamiltonian vertex. The \texttt{ExponentialOperator} named
\texttt{Ccsd} generates products of the ordered cluster-vertex list
\texttt{[T1, T2]}, including the empty product. Thus, the CCSD truncation is
defined by the presence of $T_1$ and $T_2$ only. The option
\texttt{include\_3n = false} selects the two-body-Hamiltonian product limit
implemented by AutoGraph; it does not itself define the CCSD truncation.

Finally, the \texttt{Diagram} block combines the output, Hamiltonian, and
amplitude choices. AutoGraph expands these choices, enumerates valid
connected contractions as directed adjacency matrices, and evaluates their
Wick contractions. The program prints the resulting \LaTeX{} expressions
and writes an \texttt{opt\_einsum} representation beside the input file.
```

## Short implementation note for the methods section

The paper should use **"`Diagram` input block"** in the captions and prose.
If an implementation-level clarification is needed elsewhere, use the
following sentence:

```latex
At the implementation level, a \texttt{Diagram} input block is expanded into
diagram specifications; for each admissible adjacency matrix, AutoGraph
constructs a \texttt{CoupledClusterDiagram}, derived from \texttt{Diagram},
and processes its Wick contraction.
```

This avoids incorrectly stating that the input block itself directly
instantiates a C++ `Diagram` object.

## Minimal accompanying figure

Use one compact figure only if it can include a real, versioned output:

- Left: `F,V`, `T1,T2`, and `S,D` mapped to the three input blocks above.
- Right: one generated doubles-residual contraction and its directed adjacency
  matrix.

Caption proposal:

```latex
Mapping of the CCSD operator factors to AutoGraph input objects and an example
of the directed adjacency-matrix representation used for a valid connected
contraction.
```

## Final checks before manuscript use

- Freeze the three blocks as a complete example under a versioned
  reproduction directory.
- Run that exact file and retain its generated LaTeX and `opt_einsum` output.
- Confirm one displayed diagram, including its sign and symmetry factor,
  independently before using it as the figure.

## Interfaces verified in the current repository

- `Vertex.h` / `Vertex.cpp`: vertex signatures, `Hvertex`, and external
  (`IsVirtual`) flags.
- `CoupledClusterDiagram.h` / `.cpp`: `ExponentialOperator`, connectedness,
  and coupled-cluster diagram processing.
- `Config.cpp`: supported `Vertex`, `ExponentialOperator`, and `Diagram`
  blocks, group expansion, and defaults.
- `Main.cpp`: LaTeX standard output and `<input-stem>_einsum.py` generation.
