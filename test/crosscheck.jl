# Batch interface for test/crosscheck.py. The package itself never reads JSON.
using JSON3, QuantumClifford, LUEquivalence

function tableau(data)
    n, words = data.n, data.generators
    isempty(words) && return zero(Stabilizer, 0, n)
    x, z = falses(length(words), n), falses(length(words), n)
    p = zeros(UInt8, length(words))
    for (i,w) in enumerate(words)
        @assert length(w) == n+1 && w[1] in "+-"
        p[i] = w[1] == '-' ? 2 : 0
        for j in 1:n
            x[i,j] = w[j+1] in "XY"
            z[i,j] = w[j+1] in "YZ"
        end
    end
    Stabilizer(p, x, z)
end

function signed_words(s)
    m, n = size(s)
    m == 0 && return String[]
    a = QuantumClifford.stab_to_gf2(s)
    p = QuantumClifford.phases(s)
    [string(p[i] == 0 ? '+' : '-', join("IXZY"[1+a[i,j]+2a[i,n+j]] for j in 1:n)) for i in 1:m]
end

function solve_case(case)
    source = tableau(case.source)
    result = isnothing(case.target) ? lu_to_css(source) :
             lu_equivalence(source,tableau(case.target))
    isnothing(result) && return nothing
    words = [[(String(g.kind), numerator(g.angle), denominator(g.angle))
              for g in word] for word in result.unitary.gates]
    checks = isnothing(case.target) ? signed_words(result.checks) : nothing
    (; words, checks)
end

function main(input, output)
    cases = JSON3.read(read(input,String))
    answers = Any[]
    for (i,case) in enumerate(cases)
        try
            push!(answers,solve_case(case))
        catch
            @error "Failed on case $i" case
            rethrow()
        end
    end
    open(io -> JSON3.write(io,answers), output, "w")
end

main(ARGS...)
