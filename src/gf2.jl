# Packed binary rows. Coordinates are one-based, with the largest index as pivot.
# A right hand side is kept separately so no augmented matrix needs to be built.
struct _Echelon
    rows::Vector{BitVector}
    rhs::BitVector
end
_Echelon(n::Int) = _Echelon([falses(0) for _ in 1:n], falses(n))

function _parity(x::BitVector, y::BitVector)
    # Use packed words only for the inner product. The unused bits are zero.
    s = UInt64(0)
    @inbounds for i in eachindex(x.chunks, y.chunks)
        s ⊻= x.chunks[i] & y.chunks[i]
    end
    isodd(count_ones(s))
end

function _unit(n::Int, i::Int)
    v = falses(n)
    v[i] = true
    v
end

# Consume a scratch row. Return 1 for a new pivot, 0 for a redundant equation,
# and -1 for a contradiction. Never modify an existing pivot (branches share it).
function _insert!(sys::_Echelon, row::BitVector, bit::Bool=false)
    p = findlast(row)
    while p !== nothing
        base = sys.rows[p]
        if isempty(base)
            sys.rows[p] = row
            sys.rhs[p] = bit
            return 1
        end
        row .⊻= base
        bit ⊻= sys.rhs[p]
        p = findprev(row, p-1)
    end
    bit ? -1 : 0
end

function _solve(sys::_Echelon, free::Int=0)
    x = falses(length(sys.rows))
    free == 0 || (x[free] = true)
    for (p, row) in pairs(sys.rows)
        isempty(row) || (x[p] = sys.rhs[p] ⊻ _parity(row, x))
    end
    x
end

# Test a small list of affine restrictions against the same reduced system.
function _branch(sys::_Echelon, constraints)
    branch = _Echelon(copy(sys.rows), copy(sys.rhs))
    for (row, bit) in constraints
        _insert!(branch, row, bit) < 0 && return nothing
    end
    _solve(branch)
end

_nullspace(sys::_Echelon) = [_solve(sys,i) for i in eachindex(sys.rows) if isempty(sys.rows[i])]

# Indices of set bits, without allocating a list of positions.
struct _SetBits
    v::BitVector
end
Base.IteratorSize(::Type{_SetBits}) = Base.SizeUnknown()
Base.eltype(::Type{_SetBits}) = Int
function Base.iterate(it::_SetBits, i=1)
    j = findnext(it.v, i)
    j === nothing ? nothing : (j, j+1)
end
