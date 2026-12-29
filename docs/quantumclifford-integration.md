# Using LUEquivalence.jl with QuantumClifford.jl

## States and codes

Pass a `Stabilizer`, `Destabilizer`, `MixedStabilizer` or
`MixedDestabilizer` to either algorithm. The solver reads the stabilizer
rows exposed by `QuantumClifford.stabilizerview`. It leaves the input,
including any destabilizers or logical operators, unchanged.

A tableau on `n` qubits with `r` independent commuting checks describes
a code with `k = n - r` logical qubits. A full-rank tableau describes a
state. The zero-row tableau `zero(Stabilizer, 0, n)` represents the entire
Hilbert space. The input may contain redundant checks.

Each signed row specifies a +1 eigenspace of the signed Pauli operator.
For example, `+XX` and `+ZZ` imply `-YY`. Including `+YY` as a third
row makes this input inconsistent. The solver raises `ArgumentError` for
a group containing `-I`, imaginary generator phases or anticommuting rows.

```julia
using QuantumClifford, LUEquivalence

s = Stabilizer([P"-YXI", P"ZZI"])
css = lu_to_css(s)
@assert css !== nothing
@assert size(css.checks) == (2, 3)
@assert is_lu_equivalent(s, css.checks)
```

## Reading a result

`lu_equivalence(a,b)` returns an `LUResult` if a product unitary U exists
with U Πₐ U† = Πᵦ. The target is fixed, including its stabilizer signs.
Qubits cannot be permuted. Inputs of different widths or stabilizer ranks
return `nothing`.

`lu_to_css(a)` returns an `LUToCSSResult`. Its `checks` tableau is an
independent generating set of the image. The first `size(result.hx,1)`
rows contain only X and identity factors. The remaining rows contain only
Z and identity factors. Read signs from
`QuantumClifford.phases(result.checks)`, where `0x00` means positive and
`0x02` means negative. The binary matrices alone omit these signs.

An input that is already CSS receives the identity unitary, even when its
supplied rows mix X and Z. Finding a pure generating set may require row
products. Each solver returns `nothing` if the requested transformation
does not exist.

## Exact local gates

Both result types store a `LocalUnitary` in `.unitary`. For each Julia
qubit index `i`, apply the gates in `u.gates[i]` from first to last.
`inv(u)` reverses a transformation. In `v * u`, the map `u` acts first.
Global phases are immaterial.

| Gate | Operator |
| --- | --- |
| `LocalGate(:H)` | Hadamard |
| `LocalGate(:Z, t)` | Z(t) = diag(1, exp(iπt)) |
| `LocalGate(:X, t)` | H Z(t) H |

Angles are exact dyadic rationals in units of π, reduced modulo two.
For instance, `LocalGate(:Z, -1//4)` represents T† and stores `7//4`.
`gate_matrices(u)` returns one numerical 2×2 matrix per qubit. The
algorithms use binary and modular arithmetic throughout.

## Applying a Clifford witness

For an all-Clifford witness, the following two operations agree.

```julia
a = Stabilizer([P"XZ", P"ZX"])
b = Stabilizer([P"XX", P"ZZ"])
u = lu_equivalence(a,b).unitary
first_image = apply!(copy(a), u)
second_image = copy(a)
for gate in clifford_circuit(u)
    apply!(second_image, gate)
end
@assert first_image == second_image
```

The direct `apply!` overload accepts a `Stabilizer` and checks its width.
If the word contains a non-Clifford phase, both interfaces throw
`ArgumentError` before the tableau changes. Use the exact gate list for
such a transformation. For CSS conversion the final signed stabilizer is
already available as `css.checks` without tableau simulation.
