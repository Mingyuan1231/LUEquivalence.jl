using QuantumClifford, LUEquivalence

source = Stabilizer([P"XZ", P"ZX"])
target = Stabilizer([P"XX", P"ZZ"])

# The target is specified.
pair = lu_equivalence(source, target)
@assert !isnothing(pair)
println("Local gates for the Bell target")
display(pair.unitary.gates)
mapped = apply!(copy(source), pair.unitary)
@assert canonicalize!(mapped) == canonicalize!(copy(target))

# The algorithm chooses a CSS representative.
css = lu_to_css(source)
@assert !isnothing(css)
println("Signed CSS checks")
display(css.checks)
@assert css.hx == css.hz == Bool[1 1]

# A five-cycle has no CSS representative in its LU orbit.
cycle = Stabilizer([P"XZ__Z", P"ZXZ__", P"_ZXZ_", P"__ZXZ", P"Z__ZX"])
@assert lu_to_css(cycle) === nothing
