"""
    LocalGate(:H)
    LocalGate(:Z, t)
    LocalGate(:X, t)

A Hadamard or dyadic phase in units of π. Z(t) = diag(1, exp(iπt)) and
X(t) = H Z(t) H. The stored angle is reduced modulo 2.
"""
struct LocalGate
    kind::Symbol
    angle::Rational{Int}
    function LocalGate(kind::Symbol, angle::Union{Integer,Rational}=0)
        kind in (:X,:Z,:H) || throw(ArgumentError("expected :X, :Z or :H"))
        ispow2(denominator(angle)) || throw(ArgumentError("expected a finite dyadic angle"))
        t = Rational{Int}(mod(angle,2))
        kind == :H && !iszero(t) && throw(ArgumentError("H has no angle"))
        new(kind, t)
    end
end

const _H = LocalGate(:H)
const _S = LocalGate(:Z,1//2)
const _Z = LocalGate(:Z,1)
_isclifford(g::LocalGate) = denominator(g.angle) <= 2
Base.inv(g::LocalGate) = LocalGate(g.kind, -g.angle)

function _hadamard!(a::_Pauli, i)
    a.p = (a.p + 2*(a.x[i] & a.z[i])) & 3
    a.x[i], a.z[i] = a.z[i], a.x[i]
end

function _conjugate!(a::_Pauli, gate::LocalGate, i)
    _isclifford(gate) || throw(ArgumentError("a general rotation cannot act on a Pauli tableau"))
    gate.kind != :Z && _hadamard!(a,i)
    if gate.kind != :H && a.x[i]
        r = Int(2 * gate.angle)
        a.p = (a.p + r) & 3
        a.z[i] ⊻= isodd(r)
    end
    gate.kind == :X && _hadamard!(a,i)
    a
end

# Enumerate the 24 single-qubit Clifford actions once, including their signs.
_signature(a::_Pauli) = Int(a.x[1]) + 2*Int(a.z[1]) + 4*a.p
function _clifford_words()
    x = _Pauli(trues(1),falses(1),0)
    z = _Pauli(falses(1),trues(1),0)
    table = Dict((1,2) => LocalGate[])
    todo = [(x,z)]
    for (a,b) in todo
        word = table[(_signature(a),_signature(b))]
        for g in (_H,_S)
            u = _conjugate!(copy(a),g,1)
            v = _conjugate!(copy(b),g,1)
            key = (_signature(u),_signature(v))
            if !haskey(table,key)
                table[key] = [word; g]
                push!(todo, (u,v))
            end
        end
    end
    @assert length(table) == 24
    table
end
const _WORDS = _clifford_words()

# Binary row action (x,z) ↦ (xa+zc, xb+zd). The sign is corrected later.
const _LIFTS = Dict(
    (true,false,false,true) => LocalGate[],
    (false,true,true,false) => [_H],
    (true,true,false,true) => [_S],
    (true,true,true,false) => [_S,_H],
    (false,true,true,true) => [_H,_S],
    (true,false,true,true) => [_H,_S,_H],
)
_lift(a,b,c,d) = copy(_LIFTS[(a,b,c,d)])

function _compact(word)
    out = LocalGate[]
    x = _Pauli(trues(1),falses(1),0)
    z = _Pauli(falses(1),trues(1),0)
    for g in word
        if _isclifford(g)
            _conjugate!(x,g,1)
            _conjugate!(z,g,1)
        else
            append!(out, _WORDS[(_signature(x),_signature(z))])
            push!(out,g)
            x = _Pauli(trues(1),falses(1),0)
            z = _Pauli(falses(1),trues(1),0)
        end
    end
    append!(out, _WORDS[(_signature(x),_signature(z))])
end

"""Product of single-qubit unitaries. Apply each word `gates[i]` in list order."""
struct LocalUnitary
    gates::Vector{Vector{LocalGate}}
    LocalUnitary(words::Vector{Vector{LocalGate}}) = new(_compact.(words))
end
_words(n) = [LocalGate[] for _ in 1:n]
_identity(n) = LocalUnitary(_words(n))
Base.inv(u::LocalUnitary) = LocalUnitary([inv.(reverse(w)) for w in u.gates])
function Base.:*(a::LocalUnitary, b::LocalUnitary)
    length(a.gates) == length(b.gates) || throw(DimensionMismatch("different widths"))
    LocalUnitary(vcat.(b.gates,a.gates))
end

function _transform(u::LocalUnitary, rows)
    result = copy.(rows)
    for (i,word) in enumerate(u.gates), g in word, a in result
        _conjugate!(a,g,i)
    end
    result
end

"""Return numerical 2×2 matrices in qubit order. The solvers use exact gates."""
function gate_matrices(u::LocalUnitary)
    h = ComplexF64[1 1; 1 -1] / sqrt(2)
    map(u.gates) do word
        m = ComplexF64[1 0; 0 1]
        for g in word
            z = ComplexF64[1 0; 0 cispi(Float64(g.angle))]
            m = (g.kind == :H ? h : g.kind == :Z ? z : h*z*h) * m
        end
        m
    end
end
