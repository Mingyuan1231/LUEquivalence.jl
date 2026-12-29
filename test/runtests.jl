using Test, Random, QuantumClifford, LUEquivalence
import LinearAlgebra: I, kron
const QC = QuantumClifford
const LU = LUEquivalence

function check_css(result)
    hx, hz = result.hx, result.hz
    m, n = size(result.checks)
    @test size(hx,2) == size(hz,2) == n
    @test size(hx,1) + size(hz,1) == m
    @test all(iseven, Int.(hx) * transpose(Int.(hz)))
    m == 0 && return
    @test QC.stab_to_gf2(result.checks) == [hx falses(size(hx)); falses(size(hz)) hz]
    @test last(QC.canonicalize!(copy(result.checks); ranks=true)) == m
end

@testset "LUEquivalence" begin
    include("test_interface.jl")
    include("test_oracles.jl")
    include("test_paper.jl")
end
