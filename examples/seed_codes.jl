using QuantumClifford, LUEquivalence

# Weight-four and weight-five columns of length six, in lexicographic
# order of their supports. The first column is supported on 1:4.
function incidence_columns()
    columns = [BitVector((mask >> (6-i)) & 1 == 1 for i in 1:6)
               for w in (4,5) for mask in 63:-1:0 if count_ones(mask) == w]
    reduce(hcat, columns)
end

"""The 27-qubit graph pair of the LU-to-CSS construction."""
function graph_pair()
    g = falses(27,27)
    g[1:6,7:27] = incidence_columns()
    g[7:27,1:6] = transpose(g[1:6,7:27])
    x = falses(27,27)
    for i in 1:27
        x[i,i] = true
    end
    bipartite = Stabilizer(x,copy(g))
    g[1:6,1:6] .= .!x[1:6,1:6]
    Stabilizer(x,g), bipartite
end

"""Return the paper's non-CSS code and a known CSS representative at n = 27, 30 or 34."""
function seed_code(n=27)
    n in (27,30,34) || throw(ArgumentError("choose 27, 30 or 34 qubits"))
    f = incidence_columns()
    edges = [(1,2),(2,3),(3,4),(4,5),(5,6),(6,1),(1,4)][1:n-27]
    xrows = falses(6,n)
    xrows[:,7:27] = f
    for i in 1:6
        xrows[i,i] = true
    end
    for (j,(a,b)) in enumerate(edges)
        xrows[a,27+j] = xrows[b,27+j] = true
    end

    # Take even combinations of the fifteen weight-four columns.
    h = falses(21,n)
    h[:,1:6] = transpose(f)
    for j in 1:21
        h[j,6+j] = true
    end
    zrows = [h[j,:] .⊻ h[1,:] for j in 2:15]
    append!(zrows,[h[j,:] for j in 16:21])
    for bit in 0:2
        row = falses(n)
        for (j,(a,b)) in enumerate(edges)
            if isodd(j >> bit)
                row[a] ⊻= true
                row[b] ⊻= true
                row[27+j] = true
            end
        end
        any(row) && push!(zrows,row)
    end
    x = vcat(xrows,falses(length(zrows),n))
    z = falses(size(x))
    for (j,row) in enumerate(zrows)
        z[6+j,:] = row
    end
    target = Stabilizer(x,copy(z))
    signs = zeros(UInt8,size(x,1))
    for i in 1:6
        z[i,1:6] .= true
        z[i,i] = false
        z[i,:] .⊻= h[1,:]
        # The source is specified as X^x Z^z. Restore the sign of each Y pair.
        signs[i] = mod(-count(x[i,:] .& z[i,:]),4)
    end
    Stabilizer(signs,x,z), target
end

function run_seed_examples()
    for n in (27,30,34)
        source, target = seed_code(n)
        pair = lu_equivalence(source,target)
        css = lu_to_css(source)
        @assert !isnothing(pair) && !isnothing(css)
        @assert any(denominator(g.angle) > 2 for word in pair.unitary.gates for g in word)
        println(n, " qubits, ", n-size(css.checks,1), " logical qubits, ",
                size(css.hx,1), " X checks and ", size(css.hz,1), " Z checks")
    end
end

if abspath(PROGRAM_FILE) == @__FILE__
    run_seed_examples()
end
