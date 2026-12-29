# Small graph oracle. Enumerate local-complementation orbits directly,
# independently of support covers, modular elimination and affine solving.
function small_graph(n,mask)
    g = falses(n,n)
    for i in 1:n, j in i+1:n
        g[i,j] = g[j,i] = isodd(mask)
        mask >>= 1
    end
    g
end

function graph_tableau(g)
    n = size(g,1)
    Stabilizer(BitMatrix(Matrix{Bool}(I,n,n)),g)
end

function bipartite(g)
    n = size(g,1)
    any(0:2^(n-1)-1) do mask
        all(!g[i,j] || isodd(mask >> (i-1)) != isodd(mask >> (j-1))
            for i in 1:n for j in i+1:n)
    end
end

function small_orbits(graphs,n)
    owner = Dict{BitMatrix,Int}()
    css = Bool[]
    for g in graphs
        haskey(owner,g) && continue
        id = length(css)+1
        orbit = [g]
        owner[g] = id
        for h in orbit, v in 1:n
            other = copy(h)
            for i in 1:n, j in i+1:n
                if h[i,v] && h[j,v]
                    other[i,j] = other[j,i] = !h[i,j]
                end
            end
            if !haskey(owner,other)
                push!(orbit,other)
                owner[other] = id
            end
        end
        push!(css,any(bipartite,orbit))
    end
    [owner[g] for g in graphs],css
end

@testset "All labeled graphs through five and ordered pairs through four qubits" begin
    for n in 1:5
        graphs = [small_graph(n,mask) for mask in 0:(1 << binomial(n,2))-1]
        ids,css = small_orbits(graphs,n)
        states = graph_tableau.(graphs)
        for i in eachindex(states)
            @test is_lu_css(states[i]) == css[ids[i]]
            if n <= 4
                for j in eachindex(states)
                    @test is_lu_equivalent(states[i],states[j]) == (ids[i] == ids[j])
                end
            end
        end
    end
end

function span_mod(rows,m,q)
    span = Set([Tuple(zeros(Int,m))])
    for row in rows
        span = Set(Tuple(mod.(x .+ t .* row,q)) for x in span for t in 0:q-1)
    end
    span
end

@testset "Torsion kernels and restored row modules" begin
    rng = MersenneTwister(261211944)
    for q in (2,4,8), m in 1:3, r in 0:3, _ in 1:3
        rows = [rand(rng,0:q-1,m) for _ in 1:r]
        basis, kernel = LU._diagonalize(rows,m,q)
        @test span_mod(rows,m,q) == span_mod(basis,m,q)
        solutions = Set(x for x in Iterators.product(ntuple(_ -> 0:q-1,m)...)
                        if all(row -> mod(sum(row .* x),q) == 0,rows))
        @test solutions == span_mod(kernel,m,q)
    end
end

@testset "Packed boundaries and disconnected factors" begin
    for n in (63,64,65,127,128,129)
        x = BitMatrix(Matrix{Bool}(I,n,n))
        z = falses(n,n)
        z[1,n] = z[n,1] = true
        s = Stabilizer(x,z)
        css = lu_to_css(s)
        check_css(css)
        @test is_lu_equivalent(s,css.checks)
        @test !is_lu_equivalent(s,Stabilizer(x,falses(n,n)))
        # A connected five-cycle on scattered labels prevents CSS conversion.
        cycle = [2,3,4,5,n-1]
        for (i,j) in zip(cycle,circshift(cycle,1))
            z[i,j] = z[j,i] = true
        end
        @test isnothing(lu_to_css(Stabilizer(x,z)))
    end
end
