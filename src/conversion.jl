# Section V. Unknowns a,u describe the local projectors. The final h
# coordinates select an edge change in the image of the incidence kernel.
function _css_affine(g,types,edges)
    n = length(g)
    width = 2n + length(edges)
    sys = _Echelon(width)
    for i in 1:n, j in i+1:n
        row = falses(width)
        row[i] = row[j] = g[i][j]
        row[n+1:2n] .= g[i] .& g[j]
        for t in eachindex(edges)
            row[2n+t] = edges[t][i][j]
        end
        _insert!(sys,row,g[i][j]) < 0 && return nothing
    end
    if !isempty(edges)
        for i in 1:n
            if types[i] == 2
                _insert!(sys,_unit(width,n+i)) < 0 && return nothing
            elseif types[i] == 1
                for j in _SetBits(g[i])
                    row = _unit(width,i)
                    row[j] = true
                    _insert!(sys,row,true) < 0 && return nothing
                end
            end
        end
        return _solve(sys)
    end
    # The two homogeneous anchors cover the idempotent solutions.
    sol = _branch(sys, [(_unit(width,n+1),false)])
    isnothing(sol) || return sol
    row = falses(width)
    row[n+1:2n] .= g[1]
    _branch(sys,[(row,false)])
end

function _projector_lift(g,sol)
    n = length(g)
    b = _odd(g,sol[n+1:2n])
    words = _words(n)
    for v in 1:n
        av,bv,uv = sol[v],b[v],sol[n+v]
        image = kernel = 0
        for p in 1:3
            x,z = isodd(p),p >= 2
            y = ((av & x) ⊻ (bv & z)) + 2*((uv & x) ⊻ (!av & z))
            y == p && (image = p)
            y == 0 && (kernel = p)
        end
        image != 0 && kernel != 0 || error("invalid CSS projector")
        words[v] = _lift(isodd(image),isodd(kernel),image>=2,kernel>=2)
    end
    LocalUnitary(words)
end

function _css_component(original)
    n = length(original)
    if n <= 2
        words = _words(n)
        n == 2 && push!(words[1],_H)
        u = LocalUnitary(words)
        return u,_transform(u,_graph_rows(original))
    end
    g,_,types,initial = _geometry(original)
    space = _edge_space(g,types)
    sol = _css_affine(g,types,space.edges)
    isnothing(sol) && return nothing
    changed,phase = _phase_step(g,types,space,sol[2n+1:end])
    final = _projector_lift(changed,sol)
    final * phase * initial, _transform(final,_graph_rows(changed))
end

function _convert_css(c::_Code)
    checks = _css_checks(c)
    isnothing(checks) || return (_identity(c.n),checks)
    g,initial = _graph_state(_k(c) == 0 ? c : _purify(c))
    n = length(g)
    words, rows = _words(n), _Pauli[]
    for vs in _components(g)
        result = _css_component(_induced(g,vs))
        isnothing(result) && return nothing
        u, component = result
        words[vs] = u.gates
        for row in component
            x,z = falses(n),falses(n)
            x[vs],z[vs] = row.x,row.z
            push!(rows,_Pauli(x,z,row.p))
        end
    end
    total = LocalUnitary(words) * initial
    target = _basis(n,rows)
    if _k(c) > 0
        total = LocalUnitary(total.gates[1:c.n])
        target = _physical_marginal(target,c.n)
    end
    checks = _css_checks(target)
    !isnothing(checks) && _k(c) == _k(target) || error("invalid CSS marginal")
    total,checks
end
