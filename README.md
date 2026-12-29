# LUEquivalence.jl — Local-unitary equivalence and LU-to-CSS conversion for stabilizer codes

**LUEquivalence.jl** implements two deterministic polynomial-time algorithms in Julia.
Given two stabilizer codes, it decides whether a product of single-qubit unitaries
maps one onto the other. Given one code, it finds a Calderbank–Shor–Steane (CSS)
representative in its local-unitary (LU) orbit whenever one exists.

The algorithms are from Mingyuan Wang’s
[*Local-unitary equivalence and CSS representatives of stabilizer codes*](https://arxiv.org/abs/2612.11944).
[LUtoCSS](https://github.com/Mingyuan1231/LUtoCSS) is the Python implementation
of the same two algorithms. The Julia package works directly with
[QuantumClifford.jl](https://github.com/QuantumSavory/QuantumClifford.jl)
and runs without Python.

| Problem | Julia | Python | Result on success |
| --- | --- | --- | --- |
| LU equivalence (Theorem II.2) | `lu_equivalence(source, target)` | `lu_equivalence(source, target)` | Exact gates mapping the source code space onto the specified target |
| LU-to-CSS conversion (Theorem II.3) | `lu_to_css(source)` | `to_css(source)` | Exact gates, a signed CSS tableau and binary X and Z check matrices |

Both Julia functions return `nothing` when no solution exists. The Boolean
forms are `is_lu_equivalent(source, target)` and `is_lu_css(source)`.

## Installation

Use Julia 1.12 or later. Install from GitHub in the Julia environment where
you plan to use the package.

```julia
using Pkg
Pkg.add("QuantumClifford")
Pkg.add(url="https://github.com/Mingyuan1231/LUEquivalence.jl")
```

To run the examples and tests from a local checkout, use

```sh
git clone https://github.com/Mingyuan1231/LUEquivalence.jl.git
cd LUEquivalence.jl
julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.test()'
julia --project=. examples/basic.jl
```

## Test local-unitary equivalence

The two-qubit graph state below becomes a Bell state after a Hadamard on
the second qubit.

```julia
using QuantumClifford, LUEquivalence

source = Stabilizer([P"XZ", P"ZX"])
target = Stabilizer([P"XX", P"ZZ"])
pair = lu_equivalence(source, target)

if pair !== nothing
    pair.unitary.gates     # one exact gate sequence per qubit
    gate_matrices(pair.unitary)    # numerical 2×2 matrices
end
```

For this Clifford example, `apply!(copy(source), pair.unitary)` produces
a tableau for the target. Equivalent generating sets can have different rows.

## Convert a stabilizer code to CSS form

```julia
css = lu_to_css(source)
if css !== nothing
    css.checks          # signed QuantumClifford.Stabilizer, here +XX and +ZZ
    css.hx              # binary X checks
    css.hz              # binary Z checks
    css.unitary         # maps the original code space onto the CSS code
end
```

The inputs may contain redundant signed generators and any number of logical
qubits. Both algorithms preserve physical qubit labels. A witness can induce
a nontrivial logical gate. See the
[QuantumClifford guide](docs/quantumclifford-integration.md) for sign
conventions, gate order, supported input types and invalid inputs.

## When does LU-to-CSS conversion need non-Clifford gates?

The paper’s `[[27,1,3]]` code admits a CSS representative under LU, but none
under local Clifford (LC) operations. Applying a
[transversal T† layer](https://mingyuanwang.org/publications/lu-to-css/#example)
gives one such representative. The solver can find a different valid map.

```julia
using QuantumClifford, LUEquivalence
include(joinpath(pkgdir(LUEquivalence), "examples", "seed_codes.jl"))
source, target = seed_code(27)
pair = lu_equivalence(source, target)
css = lu_to_css(source)
@assert pair !== nothing && css !== nothing
pair.unitary.gates
```

For non-Clifford witnesses, use the exact gates or `gate_matrices`.
The tableau operations `apply!` and `clifford_circuit` require Clifford
witnesses. A general LU can map the code space onto a stabilizer code
even when it sends individual Pauli generators outside the Pauli group.

The script [examples/seed_codes.jl](examples/seed_codes.jl) includes the
`[[30,2,3]]` and `[[34,5,3]]` codes as well. See the
[paper examples](docs/paper-applications.md) for how these cases relate to
[LCToCSS.jl](https://github.com/Mingyuan1231/LCtoCSS.jl).

## Tests and citation

[Validation](docs/validation.md) describes the independent phase checks and
the optional comparison against the Python implementation.

If you use this package, please cite Mingyuan Wang,
*Local-unitary equivalence and CSS representatives of stabilizer codes*,
[arXiv:2612.11944](https://arxiv.org/abs/2612.11944) (2026).
See [CITATION.cff](CITATION.cff) and the [MIT license](LICENSE).
