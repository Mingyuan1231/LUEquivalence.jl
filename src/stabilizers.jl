# Internal phase convention i^p X^x Z^z. Public QuantumClifford phases are
# relative to Hermitian Pauli words, so one factor of i per Y is restored.
mutable struct _Pauli
    x::BitVector
    z::BitVector
    p::Int
end
Base.copy(a::_Pauli) = _Pauli(copy(a.x), copy(a.z), a.p)
_phase(a::_Pauli) = (a.p - count(a.x .& a.z)) & 3
_negative(a::_Pauli) = _phase(a) == 2
_commutes(a::_Pauli,b::_Pauli) = _parity(a.x,b.z) == _parity(a.z,b.x)

function _multiply!(a::_Pauli, b::_Pauli)
    a.p = (a.p + b.p + 2*_parity(a.z,b.x)) & 3
    a.x .⊻= b.x
    a.z .⊻= b.z
    a
end

function _product(rows, c, n)
    out = _Pauli(falses(n), falses(n), 0)
    for i in _SetBits(c)
        _multiply!(out, rows[i])
    end
    out
end

struct _Code
    n::Int
    rows::Vector{_Pauli}
end
_k(code::_Code) = code.n - length(code.rows)

# Keep an independent signed basis. In particular a dependent label can
# still impose a contradictory sign, so row reduction must retain phases.
function _basis(n, input)
    pivots = Vector{Union{Nothing,_Pauli}}(nothing, 2n)
    for raw in input
        a = copy(raw)
        isodd(_phase(a)) && throw(ArgumentError("non-Hermitian generator"))
        for b in pivots
            isnothing(b) || _commutes(a,b) || throw(ArgumentError("generators anticommute"))
        end
        while true
            z = findlast(a.z)
            p = isnothing(z) ? findlast(a.x) : n + z
            if isnothing(p)
                a.p == 0 || throw(ArgumentError("the stabilizer group contains -I"))
                break
            end
            b = pivots[p]
            if isnothing(b)
                pivots[p] = a
                break
            end
            _multiply!(a,b)
        end
    end
    _Code(n, _Pauli[r for r in pivots if !isnothing(r)])
end

# To isolate pure X checks, annihilate every Z column, and vice versa.
function _css_checks(c::_Code)
    out = _Pauli[]
    r = length(c.rows)
    for field in (:z, :x)
        system = _Echelon(r)
        for i in 1:c.n
            _insert!(system, BitVector(getfield(row,field)[i] for row in c.rows))
        end
        for v in _nullspace(system)
            push!(out, _product(c.rows, v, c.n))
        end
    end
    length(out) == r ? out : nothing
end

# vec(Pi_C) / sqrt(2^k), physical register followed by conjugate register.
# Any basis of S^perp/S suffices: the doubled logical operators P ⊗ P*
# commute regardless of which representatives of the quotient are chosen.
function _purify(c::_Code)
    n = c.n
    rows = _Pauli[]
    span = _Echelon(2n)
    central = _Echelon(2n)
    for a in c.rows
        push!(rows, _Pauli(vcat(a.x,falses(n)), vcat(a.z,falses(n)), a.p))
        push!(rows, _Pauli(vcat(falses(n),a.x), vcat(falses(n),a.z), (-a.p)&3))
        _insert!(span, vcat(a.x,a.z))
        _insert!(central, vcat(a.z,a.x))
    end
    for v in _nullspace(central)
        _insert!(span, copy(v)) == 1 || continue
        x, z = v[1:n], v[n+1:end]
        push!(rows, _Pauli(vcat(x,x), vcat(z,z), 0))
    end
    @assert length(rows) == 2n
    _basis(2n, rows)
end

function _physical_marginal(c::_Code, n)
    # Keep exactly the subgroup with identity on the second register.
    sys = _Echelon(length(c.rows))
    for j in n+1:c.n
        _insert!(sys, BitVector(a.x[j] for a in c.rows))
        _insert!(sys, BitVector(a.z[j] for a in c.rows))
    end
    rows = _Pauli[]
    for v in _nullspace(sys)
        a = _product(c.rows, v, c.n)
        push!(rows, _Pauli(a.x[1:n], a.z[1:n], a.p))
    end
    _basis(n, rows)
end
