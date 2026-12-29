include("../examples/seed_codes.jl")

# Independently check the returned physical unitary, even when the source
# encodes k>0. Split U as B D A with Clifford A,B and diagonal D, then test
# D on the computational support of A(source) against B†(target).
function diagonal_frames(u)
    before, after = Vector{LocalGate}[], Vector{LocalGate}[]
    angles = Rational{Int}[]
    for word in u.gates
        j = findfirst(g -> denominator(g.angle) > 2, word)
        if isnothing(j)
            push!(before,LocalGate[])
            push!(after,word)
            push!(angles,0)
        else
            h = word[j].kind == :X ? [LocalGate(:H)] : LocalGate[]
            push!(before,[word[1:j-1]; h])
            push!(after,[h; word[j+1:end]])
            push!(angles,word[j].angle)
        end
    end
    LocalUnitary(before), angles, LocalUnitary(after)
end

function canonical_frame(source, gates)
    s = copy(source)
    for op in clifford_circuit(gates)
        QC.apply!(s,op)
    end
    t, rx, rank = QC.canonicalize!(s; ranks=true)
    n = size(s,2)
    a = QC.stab_to_gf2(t)
    x, z = a[1:rank,1:n], a[1:rank,n+1:end]
    p = Int.(QC.phases(t)[1:rank]) + vec(sum(x .& z; dims=2))
    (; n, rx, rank, x, z, p)
end

function verify_exact(source, target, u)
    pre, angles, post = diagonal_frames(u)
    a = canonical_frame(source, pre)
    b = canonical_frame(target, inv(post))
    (a.rank,a.rx,a.x) == (b.rank,b.rx,b.x) || return false
    pure = a.rx+1:a.rank
    a.z[pure,:] == b.z[pure,:] && a.p[pure] == b.p[pure] || return false

    # The pure Z constraints are already in reduced row echelon form.
    pivots = [findfirst(a.z[i,:])::Int for i in pure]
    free = setdiff(1:a.n,pivots)
    @assert length(free) <= 11
    q = foldl(lcm, denominator.(angles); init=2)
    coeffs = Int.(q .* angles)
    v = falses(a.n)
    for mask in 0:(1 << length(free))-1
        fill!(v,false)
        for (j,i) in enumerate(free)
            v[i] = isodd(mask >> (j-1))
        end
        for (i,pivot) in zip(pure,pivots)
            v[pivot] = isodd(a.p[i]÷2 + sum(a.z[i,:] .& v))
        end
        # A signed Pauli i^p X^x Z^z shifts v to v ⊻ x with phase
        # π(p/2 + z⋅v). Compare each generator after diagonal conjugation.
        for i in 1:a.rx
            delta = (a.p[i]-b.p[i])*(q÷2)
            for j in eachindex(v)
                a.x[i,j] && (delta += v[j] ? -coeffs[j] : coeffs[j])
                v[j] && (delta += q*(a.z[i,j]-b.z[i,j]))
            end
            iszero(mod(delta,2q)) || return false
        end
    end
    true
end

@testset "Exact non-Clifford witnesses on the full code space" begin
    for (n,k) in ((27,0),(27,1),(30,2),(34,5))
        a,b = k == 0 ? graph_pair() : seed_code(n)
        @test size(a) == (n-k,n)
        pair = lu_equivalence(a,b)
        css = lu_to_css(a)
        @test pair isa LUResult
        @test css isa LUToCSSResult
        @test size(css.checks) == (n-k,n)
        check_css(css)
        for (u,t) in ((pair.unitary,b),(css.unitary,css.checks))
            @test_throws ArgumentError clifford_circuit(u)
            @test verify_exact(a,t,u)
            bad = copy(t)
            QC.phases(bad)[1] ⊻= 0x02
            @test !verify_exact(a,bad,u)
        end
    end
end
