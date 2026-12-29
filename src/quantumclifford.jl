const _QCInput = Union{QC.Stabilizer, QC.Destabilizer, QC.MixedStabilizer, QC.MixedDestabilizer}

function _from_qc(input::_QCInput)
    s = QC.stabilizerview(input)
    n = QC.nqubits(s)
    signs = QC.phases(s)
    isempty(signs) && return _Code(n,_Pauli[])
    all(p -> p == 0x00 || p == 0x02, signs) ||
        throw(ArgumentError("stabilizer phases must be real (+1 or -1)"))
    bits = n == 0 ? falses(length(signs),0) : QC.stab_to_gf2(s)
    rows = _Pauli[]
    for i in eachindex(signs)
        x = BitVector(@view bits[i,1:n])
        z = BitVector(@view bits[i,n+1:2n])
        push!(rows, _Pauli(x,z,(Int(signs[i])+count(x .& z)) & 3))
    end
    _basis(n,rows)
end

"""
    LUToCSSResult

A local unitary and a signed CSS generating set for its image. The rows of
`checks` are ordered X first, then Z. The binary matrices `hx` and `hz` omit
the signs. Use `QuantumClifford.phases(result.checks)` to recover them.
"""
struct LUToCSSResult{S<:QC.Stabilizer}
    unitary::LocalUnitary
    checks::S
    hx::BitMatrix
    hz::BitMatrix
end

function _css_result(unitary, rows)
    n, r = length(unitary.gates), length(rows)
    x, z = falses(r,n), falses(r,n)
    nx = count(a -> any(a.x),rows)
    for (i,a) in pairs(rows)
        x[i,:] = a.x
        z[i,:] = a.z
    end
    checks = r == 0 ? zero(QC.Stabilizer,0,n) :
        QC.Stabilizer(UInt8[_phase(a) for a in rows], x, z)
    LUToCSSResult(unitary,checks,x[1:nx,:],z[nx+1:end,:])
end

"""
    lu_equivalence(source, target) -> Union{LUResult, Nothing}

Decide local-unitary equivalence of two signed QuantumClifford stabilizer
codes on fixed qubit labels. On success, `result.unitary` maps the source
code space onto the target. Neither input is modified. Inconsistent signs,
imaginary phases and anticommuting generators raise `ArgumentError`.
"""
lu_equivalence(source::_QCInput, target::_QCInput) =
    _equivalence(_from_qc(source),_from_qc(target))

"""Return whether the two stabilizer code spaces are locally unitarily equivalent."""
is_lu_equivalent(source::_QCInput, target::_QCInput) =
    !isnothing(lu_equivalence(source,target))

"""
    lu_to_css(source) -> Union{LUToCSSResult, Nothing}

Find a local unitary taking the signed QuantumClifford stabilizer code to
a CSS code. Return `nothing` if the orbit contains no CSS code.
"""
function lu_to_css(source::_QCInput)
    result = _convert_css(_from_qc(source))
    isnothing(result) ? nothing : _css_result(result...)
end

"""Return whether the local-unitary orbit of the input contains a CSS code."""
is_lu_css(source::_QCInput) = !isnothing(lu_to_css(source))

"""
    clifford_circuit(unitary::LocalUnitary)

Export a Clifford witness in execution order for `QuantumClifford.apply!`.
Throw `ArgumentError` if its word contains a non-Clifford phase. For a
general LU witness use `unitary.gates` or [`gate_matrices`](@ref).
"""
function clifford_circuit(u::LocalUnitary)
    circuit = QC.SingleQubitOperator[]
    for (i,word) in enumerate(u.gates), g in _compact(word)
        _isclifford(g) || throw(ArgumentError("non-Clifford rotation on qubit $i"))
        gate = g.kind == :H ? QC.sHadamard(i) : QC.sPhase(i)
        push!(circuit,QC.SingleQubitOperator(gate))
    end
    circuit
end

"""
    QuantumClifford.apply!(s::QuantumClifford.Stabilizer, u::LocalUnitary)

Apply a Clifford witness directly to a signed tableau. The width and the
entire gate list are checked before any mutation. A general LU can map a
code to another stabilizer code without preserving the Pauli group.
"""
function QC.apply!(s::QC.Stabilizer, u::LocalUnitary)
    QC.nqubits(s) == length(u.gates) || throw(DimensionMismatch("different widths"))
    circuit = clifford_circuit(u)
    isempty(s) && return s
    for gate in circuit
        QC.apply!(s,gate)
    end
    s
end
