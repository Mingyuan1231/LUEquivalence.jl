# Local-unitary equivalence and CSS representatives

The [paper](https://arxiv.org/abs/2612.11944) asks two related questions
about stabilizer code spaces on labeled physical qubits.

* **Theorem II.2** gives a constructive test for local-unitary equivalence.
  Use `lu_equivalence(source, target)` when both codes are specified.
* **Theorem II.3** decides whether the LU orbit intersects the CSS family.
  Use `lu_to_css(source)` when the algorithm should find a CSS target.

Theorem II.1 connects these questions to local Clifford (LC) equivalence.
All CSS codes in a given LU orbit belong to one LC class. Reaching that
class from a non-CSS source can require non-Clifford gates. When the
allowed gates must be Clifford, use
[LCToCSS.jl](https://github.com/Mingyuan1231/LCToCSS.jl).

## The three distance-three codes

Run `julia --project=. examples/seed_codes.jl`. The example constructs
the generators in Julia, then solves both problems for each code.

| Source | Logical qubits | Independent checks |
| --- | ---: | ---: |
| `[[27,1,3]]` | 1 | 26 |
| `[[30,2,3]]` | 2 | 28 |
| `[[34,5,3]]` | 5 | 29 |

The known CSS target in `seed_code(n)` is obtained by applying T† to the
first 27 qubits. A code-space map does not prescribe the logical gate.
The solver can choose a different transformation, so a particular logical
action needs a separate check for the chosen encodings.

## From a code to a graph state

The implementation reduces signed generators before solving. For a code
encoding k > 0 qubits, it uses the normalized vectorization
2^(−k/2) vec(Π) of the code projector Π. The doubled stabilizer includes
conjugate checks and paired logical Pauli operators. A pure input skips
this doubling. Only the physical part of the resulting map is returned.

The graph reduction separates connected components, identifies the axes
fixed by minimal supports and computes the admissible edge changes using
modular incidence equations. The pair solver imposes the specified target.
The CSS solver imposes the local projector constraints and extracts signed
checks from the physical marginal. Both reconstruct the exact local gates.

| Implementation | Source |
| --- | --- |
| Signed reduction and purification | [stabilizers.jl](../src/stabilizers.jl) |
| Graph conversion and support cover | [graphs.jl](../src/graphs.jl) |
| Modular incidence closure and phase gates | [incidence.jl](../src/incidence.jl) |
| Specified target | [equivalence.jl](../src/equivalence.jl) |
| CSS representative | [conversion.jl](../src/conversion.jl) |
