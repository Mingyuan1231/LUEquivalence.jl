const _Graph = Vector{BitVector}
_graph_rows(g::_Graph) = [_Pauli(_unit(length(g),i), copy(g[i]), 0) for i in eachindex(g)]

# Eliminate the X block by signed row operations. The first reduction may
# choose local frames. The pair witness check must use its prescribed frames.
function _reduce_x!(rows, words=nothing)
    for i in eachindex(rows)
        j = findnext(r -> r.x[i], rows, i)
        if isnothing(j) && !isnothing(words)
            push!(words[i],_H)
            for r in rows
                _hadamard!(r,i)
            end
            j = findnext(r -> r.x[i], rows, i)
        end
        isnothing(j) && error("graph reduction has singular X block")
        rows[i], rows[j] = rows[j], rows[i]
        for k in eachindex(rows)
            k != i && rows[k].x[i] && _multiply!(rows[k],rows[i])
        end
    end
    rows
end

function _graph_state(c::_Code)
    @assert _k(c) == 0
    words = _words(c.n)
    rows = _reduce_x!(copy.(c.rows), words)
    for (i,row) in pairs(rows)
        # The X block is now identity, so these phases only affect row i.
        if row.z[i]
            _conjugate!(row,_S,i)
            push!(words[i],_S)
        end
        _negative(row) && push!(words[i],_Z)
    end
    [row.z for row in rows], LocalUnitary(words)
end

function _components(g)
    result = Vector{Int}[]
    unseen = trues(length(g))
    for i in eachindex(g)
        unseen[i] || continue
        group = [i]
        unseen[i] = false
        for v in group, w in _SetBits(g[v])
            if unseen[w]
                unseen[w] = false
                push!(group,w)
            end
        end
        push!(result,sort!(group))
    end
    result
end
_induced(g, vs) = [g[i][vs] for i in vs]

function _odd(g, x)
    z = falses(length(g))
    for v in _SetBits(x)
        z .⊻= g[v]
    end
    z
end

struct _Label
    x::BitVector
    z::BitVector
end
struct _Support
    sites::BitVector
    basis::Vector{_Label}
end

function _supported(g, sites)
    # Ax vanishes off the support and x vanishes there as well.
    n = length(g)
    sys = _Echelon(n)
    for i in 1:n
        sites[i] || _insert!(sys, _unit(n,i))
    end
    for i in 1:n
        sites[i] || _insert!(sys, copy(g[i]))
    end
    [_Label(x,_odd(g,x)) for x in _nullspace(sys)]
end

function _supports(basis)
    out = [a.x .| a.z for a in basis]
    if length(basis) == 2
        a, b = basis
        push!(out, (a.x .⊻ b.x) .| (a.z .⊻ b.z))
    end
    out
end

function _partner(g, sites)
    sys = _Echelon(length(g))
    selected = falses(length(g))
    needed = count(sites)
    for i in eachindex(g)
        if !sites[i] && _insert!(sys, g[i] .& sites) > 0
            selected[i] = true
            needed -= 1
            needed == 0 && break
        end
    end
    needed == 0 ? selected : nothing
end

function _smaller(a,b)
    da, db = count(a), count(b)
    da != db && return da < db
    for i in reverse(eachindex(a))
        a[i] != b[i] && return b[i]
    end
    false
end

# Retain a full-cut-rank set across extractions (Appendix E).
function _cover(g)
    cover = _Support[]
    full = falses(length(g))
    covered = copy(full)
    for v in eachindex(g)
        covered[v] && continue
        if full[v]
            full = _partner(g,full)::BitVector
        end
        while true
            full[v] = true
            partner = _partner(g,full)
            isnothing(partner) && break
            full = partner
        end
        labels = _supported(g,full)
        @assert 1 <= length(labels) <= 2
        sites = reduce((a,b)->_smaller(a,b) ? a : b, _supports(labels))
        push!(cover, _Support(sites, _supported(g,sites)))
        covered .|= sites
        full[v] = false
    end
    cover
end

# An axis is fixed only if *all* nonzero labels there agree. 0 means
# perpendicular, 1=X, 2=Z, 3=Y. Rank-two supports need both basis rows.
function _types(cover, n)
    seen = zeros(Int,n)
    for block in cover, a in block.basis, v in _SetBits(block.sites)
        axis = a.x[v] + 2*a.z[v]
        axis == 0 || (seen[v] |= 1 << axis)
    end
    [ispow2(mask) ? trailing_zeros(mask) : 0 for mask in seen]
end

function _complement!(g,cover,words,v)
    neighbors = g[v]
    for block in cover, a in block.basis
        a.x[v] ⊻= a.z[v]
        a.z .⊻= a.x .& neighbors
    end
    push!(words[v],LocalGate(:X,1//2))
    for w in _SetBits(neighbors)
        push!(words[w],LocalGate(:Z,-1//2))
        g[w] .⊻= neighbors
        g[w][w] = false
    end
end

function _edge(g, types, second)
    for i in eachindex(g)
        types[i] == 1 || continue
        for j in _SetBits(g[i])
            types[j] == second && return (i,j)
        end
    end
    nothing
end

function _geometry(original)
    g = copy.(original)
    cover = _cover(g)
    words = _words(length(g))
    lc(v) = _complement!(g,cover,words,v)
    while true
        types = _types(cover,length(g))
        xx = _edge(g,types,1)
        xy = _edge(g,types,3)
        y = findfirst(==(3),types)
        xp = _edge(g,types,0)
        if !isnothing(xx)
            lc(xx[1]); lc(xx[2]); lc(xx[1])
        elseif !isnothing(xy)
            lc(xy[1])
        elseif !isnothing(y)
            lc(y)
        elseif !isnothing(xp)
            lc(xp[1]); lc(xp[2]); lc(xp[1])
        else
            return g, cover, types, LocalUnitary(words)
        end
    end
end
