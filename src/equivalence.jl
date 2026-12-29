# Section IV. The unknowns are four n-bit blocks (d,c,b,a) of the local
# binary maps, followed by coefficients of legal changes to the first graph.
function _pair_affine(g, target, types, peer, edges)
    n, h = length(g), length(edges)
    width = 4n + h
    sys = _Echelon(width)
    xi = BitVector(types[i] == 2 && isodd(peer[i]) for i in 1:n)
    zeta = BitVector(types[i] == 2 && peer[i] >= 2 for i in 1:n)
    for u in 1:n
        masks = [edge[u] .& xi for edge in edges]
        for v in 1:n
            row = falses(width)
            row[n+1:2n] .= g[u] .& target[v]
            row[v] = g[u][v]
            row[3n+u] = target[u][v]
            row[2n+u] = u == v
            for t in 1:h
                row[4n+t] = _parity(masks[t],target[v]) ⊻ (edges[t][u][v] & zeta[v])
            end
            _insert!(sys,row)
        end
    end
    # Prescribed axis images supply two entries at each fixed vertex.
    anchor = findfirst(!iszero, types)
    if !isnothing(anchor)
        for v in eachindex(g)
            types[v] == 0 && continue
            a,b = types[v] == 1 ? (3n+v,2n+v) : (n+v,v)
            _insert!(sys,_unit(width,a),isodd(peer[v])) < 0 && return nothing
            _insert!(sys,_unit(width,b),peer[v] >= 2) < 0 && return nothing
        end
        v = anchor
        det = falses(width)
        tx,tz = isodd(peer[v]), peer[v] >= 2
        if types[v] == 1
            det[v],det[n+v] = tx,tz
        else
            det[3n+v],det[2n+v] = tz,tx
        end
        _insert!(sys,det,true) < 0 && return nothing
        return _solve(sys)
    end
    # On an all-perpendicular component the first local map has six choices.
    for d in (false,true), c in (false,true), b in (false,true), a in (false,true)
        ((a & d) ⊻ (b & c)) || continue
        block = (d,c,b,a)
        choice = ((_unit(width,1+j*n),block[j+1]) for j in 0:3)
        result = _branch(sys,choice)
        !isnothing(result) && return result
    end
    nothing
end

function _pair_lift(g,target,sol)
    n = length(g)
    lift = LocalUnitary([_lift(sol[3n+v],sol[2n+v],sol[n+v],sol[v]) for v in 1:n])
    rows = _reduce_x!(_transform(lift, _graph_rows(g)))
    words = _words(n)
    for (v,row) in pairs(rows)
        row.x == _unit(n,v) && row.z == target[v] || error("invalid graph map")
        _negative(row) && push!(words[v],_Z)
    end
    LocalUnitary(words) * lift
end

function _pair_component(original,target)
    n = length(original)
    n <= 2 && return _identity(n)
    g,cover,types,initial = _geometry(original)
    peer = _Support[]
    for block in cover
        other = _supported(target,block.sites)
        length(other) == length(block.basis) || return nothing
        all(==(block.sites),_supports(other)) || return nothing
        push!(peer,_Support(block.sites,other))
    end
    target_types = _types(peer,n)
    any(v -> iszero(types[v]) != iszero(target_types[v]), 1:n) && return nothing
    space = _edge_space(g,types)
    sol = _pair_affine(g,target,types,target_types,space.edges)
    isnothing(sol) && return nothing
    changed,phase = _phase_step(g,types,space,sol[4n+1:end])
    _pair_lift(changed,target,sol) * phase * initial
end

"""Exact product unitary mapping the supplied source code space to the target."""
struct LUResult
    unitary::LocalUnitary
end

function _equivalence(a::_Code,b::_Code)
    (a.n == b.n && _k(a) == _k(b)) || return nothing
    isempty(a.rows) && return LUResult(_identity(a.n))
    g,u = _graph_state(_k(a) == 0 ? a : _purify(a))
    target,v = _graph_state(_k(b) == 0 ? b : _purify(b))
    parts = _components(g)
    parts == _components(target) || return nothing
    words = _words(length(g))
    for vs in parts
        map = _pair_component(_induced(g,vs),_induced(target,vs))
        isnothing(map) && return nothing
        words[vs] = map.gates
    end
    # The second register is auxiliary. Restrict the result to physical wires.
    total = inv(v) * LocalUnitary(words) * u
    LUResult(LocalUnitary(total.gates[1:a.n]))
end
