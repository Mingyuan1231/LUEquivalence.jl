# Elimination modulo q = 2^l. Track V and V^-1 for column operations.
# Rows of the reduced module must be restored to the original coordinates
# before any coordinatewise incidence products are formed.
function _diagonalize(rows::Vector{Vector{Int}}, m, q)
    mask = q - 1
    a = [row .& mask for row in rows]
    # cols[j] is column j of V. back[j] is row j of V^-1.
    cols = [Int.((1:m) .== i) for i in 1:m]
    back = copy.(cols)
    rank = 0
    for k in 1:min(length(a), m)
        best, u, v = q, 0, 0
        for i in k:length(a)
            for j in k:m
                x = a[i][j]
                d = x & -x
                if 0 < d < best
                    best, u, v = d, i, j
                    best == 1 && break
                end
            end
            best == 1 && break
        end
        u == 0 && break
        a[k],a[u] = a[u],a[k]
        if v != k
            for row in a
                row[k],row[v] = row[v],row[k]
            end
            cols[k],cols[v] = cols[v],cols[k]
            back[k],back[v] = back[v],back[k]
        end
        pivot = a[k]
        scale = invmod(div(pivot[k],best), q)
        pivot .= (pivot .* scale) .& mask
        for i in k+1:length(a)
            factor = div(a[i][k],best)
            iszero(factor) && continue
            a[i] .= (a[i] .- factor .* pivot) .& mask
        end
        # Only the pivot row can still have a nonzero entry in column k.
        for j in k+1:m
            factor = div(pivot[j],best)
            iszero(factor) && continue
            pivot[j] = 0
            cols[j] .= (cols[j] .- factor .* cols[k]) .& mask
            back[k] .= (back[k] .+ factor .* back[j]) .& mask
        end
        rank = k
    end
    basis = [(back[j] .* a[j][j]) .& mask for j in 1:rank]
    kernel = Vector{Int}[]
    for j in 1:m
        # A nonunit pivot contributes a torsion generator.
        factor = j <= rank ? div(q,a[j][j]) : 1
        factor != q && push!(kernel,(cols[j] .* factor) .& mask)
    end
    basis,kernel
end

function _incidence_basis(incidence, m, level)
    q = 1 << level
    pairs = Vector{Int}[]
    r = length(incidence)
    for i in 1:r, j in i+1:r
        overlap = incidence[i] .& incidence[j]
        any(overlap) && push!(pairs,2 .* overlap)
    end
    basis = first(_diagonalize(pairs,m,q))
    # The first closure supplies triple constraints. Every additional
    # incidence factor carries weight two. No subset search is needed.
    for step in 0:min(level-2,r-3)
        seeds = copy(basis)
        weight = step == 0 ? 1 : 2
        for mask in incidence, row in basis
            seed = (weight .* row .* mask) .& (q-1)
            any(!iszero,seed) && push!(seeds,seed)
        end
        basis = first(_diagonalize(seeds,m,q))
    end
    basis
end

struct _EdgeSpace
    edges::Vector{_Graph}
    preimages::Vector{Vector{Int}}
    centers::Vector{Int}
    q::Int
end

function _edge_space(g, types)
    n = length(g)
    centers = findall(==(1),types)
    m = length(centers)
    level = max(1,ndigits(n,base=2))
    q = 1 << level
    space = _EdgeSpace(_Graph[], Vector{Int}[], centers, q)
    m == 0 && return space
    outside = findall(!=(1),types)
    incidence = [g[v][centers] for v in outside]
    basis = _incidence_basis(incidence, m, level)
    _, generators = _diagonalize(basis,m,q)
    # Pack the strict upper triangle in row order. Reduce the edge masks
    # over GF(2) but accumulate their multiplicity witnesses modulo q.
    pivots = Dict{Int,Tuple{BitVector,Vector{Int}}}()
    for s in generators
        image = falses(n*(n-1)÷2)
        for i in 1:length(outside), j in i+1:length(outside)
            a,b = outside[i],outside[j]
            total = 0
            for k in 1:m
                if incidence[i][k] && incidence[j][k]
                    total += s[k]
                end
            end
            @assert total % (q÷2) == 0
            image[_edgeindex(a,b,n)] = !iszero(total & (q÷2))
        end
        while any(image)
            t = findlast(image)::Int
            if !haskey(pivots,t)
                pivots[t] = (image,s)
                break
            end
            old,pre = pivots[t]
            image .⊻= old
            s .= (s .+ pre) .& (q-1)
        end
    end
    for t in sort!(collect(keys(pivots)))
        image,pre = pivots[t]
        delta = [falses(n) for _ in 1:n]
        for a in 1:n, b in a+1:n
            delta[a][b] = delta[b][a] = image[_edgeindex(a,b,n)]
        end
        push!(space.edges,delta)
        push!(space.preimages,pre)
    end
    space
end
_edgeindex(a,b,n) = ((a-1)*(2n-a))÷2 + (b-a)

function _phase_step(g, types, space, epsilon)
    changed = copy.(g)
    s = zeros(Int,length(space.centers))
    q = space.q
    for t in _SetBits(epsilon)
        for i in eachindex(g)
            changed[i] .⊻= space.edges[t][i]
        end
        s .= (s .+ space.preimages[t]) .& (q-1)
    end
    words = _words(length(g))
    for (x,value) in zip(space.centers,s)
        iszero(value) || push!(words[x],LocalGate(:X,value//q))
    end
    for z in eachindex(g)
        types[z] == 2 || continue
        value = 0
        for (x,t) in zip(space.centers,s)
            g[z][x] && (value -= t)
        end
        if !iszero(value % (2q))
            push!(words[z], LocalGate(:Z,value//q))
        end
    end
    changed, LocalUnitary(words)
end
