# Dense projectors give a small-system check independent of the graph reduction.
function projector(s)
    m,n = size(s)
    @assert n <= 6
    matrices = (ComplexF64[1 0; 0 1], ComplexF64[0 1; 1 0],
                ComplexF64[1 0; 0 -1], ComplexF64[0 -im; im 0])
    result = Matrix{ComplexF64}(I,2^n,2^n)
    for i in 1:m
        factors = [matrices[1+s[i,j][1]+2s[i,j][2]] for j in 1:n]
        row = reduce(kron,factors) * im^Int(QC.phases(s)[i])
        result = (result + row*result)/2
    end
    result
end

function check_clifford(source,target,u)
    before, after = projector(source), projector(target)
    matrix = reduce(kron,gate_matrices(u))
    @test matrix * before * matrix' ≈ after atol=1e-12
    evolved = copy(source)
    for gate in clifford_circuit(u)
        QC.apply!(evolved,gate)
    end
    @test projector(evolved) == after
    @test QC.apply!(copy(source),u) == evolved
    @test all(isempty,(inv(u)*u).gates)
end

@testset "Signed states, redundant rows and logical qubits" begin
    a = Stabilizer([P"XZ",P"ZX"])
    b = Stabilizer([P"-XX",P"ZZ",P"YY",P"II"])
    c = Stabilizer([P"-YXI",P"ZZI"])
    d = Stabilizer([P"XXX",P"ZZI"])
    @test !is_lu_equivalent(c,d)
    @test !is_lu_equivalent(a,c)
    @test !is_lu_equivalent(a,Stabilizer([P"XX"]))
    @test !is_lu_equivalent(a,Stabilizer([P"XI",P"IZ"]))
    @test is_lu_equivalent(a,b)
    check_clifford(a,b,lu_equivalence(a,b).unitary)
    for s in (a,b,c,d,Stabilizer([P"-Y"]),Stabilizer([P"-YXYX",P"ZZII",P"IIZZ"]))
        original = copy(s)
        result = lu_to_css(s)
        @test result isa LUToCSSResult
        check_css(result)
        check_clifford(s,result.checks,result.unitary)
        check_clifford(s,result.checks,lu_equivalence(s,result.checks).unitary)
        @test s == original
    end
    @test all(isempty,lu_to_css(b).unitary.gates)
    for s in (QC.MixedStabilizer(copy(c)), QC.MixedDestabilizer(copy(c)),
              QC.Destabilizer(copy(a)))
        @test is_lu_css(s)
        @test is_lu_equivalent(s,QC.stabilizerview(s))
    end
    # Empty stabilizer group, including the zero-qubit case.
    for n in (0,1,65)
        s = zero(Stabilizer,0,n)
        @test size(lu_to_css(s).checks) == (0,n)
        @test length(lu_equivalence(s,s).unitary.gates) == n
    end
end

@testset "Invalid generators" begin
    imaginary = Stabilizer([P"Z"])
    QC.phases(imaginary)[1] = 0x01
    for s in (Stabilizer([P"X",P"Z"]), Stabilizer([P"-I"]), imaginary,
              Stabilizer([P"XX",P"ZZ",P"YY"]), Stabilizer([P"Y",P"-Y"]))
        @test_throws ArgumentError lu_to_css(s)
        @test_throws ArgumentError lu_equivalence(s,s)
    end
end

@testset "Exact gate words and composition" begin
    @test LocalGate(:Z,-1//4).angle == 7//4
    @test_throws ArgumentError LocalGate(:X,1//3)
    @test_throws ArgumentError LocalGate(:Y,1)
    @test_throws ArgumentError LocalGate(:H,1)
    t = LocalUnitary([[LocalGate(:Z,1//4)]])
    h = LocalUnitary([[LocalGate(:H)]])
    @test only(gate_matrices(t*h)) ≈ only(gate_matrices(t))*only(gate_matrices(h))
    @test only(gate_matrices(inv(t)*t)) ≈ I
    @test_throws ArgumentError clifford_circuit(t)
    s = Stabilizer([P"XX",P"ZZ"])
    mixed = LocalUnitary([[LocalGate(:H)],[LocalGate(:Z,1//4)]])
    original = copy(s)
    @test_throws ArgumentError QC.apply!(s,mixed)
    @test s == original
    @test_throws DimensionMismatch QC.apply!(s,t)
    @test_throws DimensionMismatch t * LocalUnitary([LocalGate[],LocalGate[]])
end
