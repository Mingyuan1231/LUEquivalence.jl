# Validation

## Julia tests

Run from the package root.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(; workspace=true); Pkg.test()'
```

The native suite runs without Python. It checks both the existence of
a solution and the action of the returned gates.

- [QuantumClifford interface](../test/test_interface.jl) compares dense code
  projectors before and after conjugation on small signed examples. It also
  checks native tableau application, inverse maps, redundant checks, invalid
  generators, mixed inputs and empty stabilizer groups.
- [Graph and modular tests](../test/test_oracles.jl) enumerate independent
  local-complementation orbits for small graphs, where the LC and LU answers
  agree. They test all labeled graphs on one through five vertices for CSS
  conversion and all ordered pairs on one through four vertices for LU
  equivalence. Other tests exhaust small modules over powers of two and exercise
  disconnected inputs around the 64-bit and 128-bit boundaries.
- [Non-Clifford tests](../test/test_paper.jl) split each physical witness into
  Clifford gates, a diagonal phase layer and Clifford gates. After changing
  frames with QuantumClifford, the test compares the signed Z constraints
  and checks the phase acquired by every generator at every supported basis
  string. This verifies the whole code space using integer congruences.
  Flipping a target sign must cause the check to fail.

## Python cross-check

The comparison uses the [LUtoCSS reference revision](https://github.com/Mingyuan1231/LUtoCSS/commit/a9a3a7b24c95fe86d71d53a9279202e37471699b).
Provide a local checkout of that revision. Only this optional comparison
requires Python and NumPy. JSON3 is a test dependency.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate(; workspace=true)'
python -B test/crosscheck.py --reference ../LUtoCSS
```

Use `--julia /path/to/julia` for an executable outside the search path.
Add `--seeds-only` to run the eight non-Clifford cases. The driver imports
the reference directly, disables Python bytecode writes and exchanges data
with one Julia process in a temporary directory.

The following run used Julia 1.12.6, QuantumClifford 0.11.8, Python 3.13.11
and NumPy 2.3.5 on Windows. The random cases use a fixed seed.

| Input family | Decisions compared | Positive witnesses verified |
| --- | ---: | ---: |
| Graph states, CSS conversion | 1,099 | 967 |
| Ordered graph-state pairs | 4,165 | 485 |
| Signed random codes, CSS conversion | 360 | 282 |
| Signed random code pairs | 360 | 59 |
| Pairs related by known local Cliffords | 360 | 360 |
| Local Clifford images of CSS codes | 360 | 360 |
| 27-qubit graph pair and three code examples, both algorithms | 8 | 8 |
| **Total** | **6,712** | **2,521** |

All decisions agreed. For Clifford witnesses the Python code conjugates
the source by the gates returned from Julia and compares signed stabilizer
groups. For the eight non-Clifford cases it checks the reference phase
identities exhaustively and compares the exact gate words. CSS outputs
are also checked for pure rows, dimension and signed group equality.
The native phase test above verifies the non-Clifford maps independently
of the reference implementation.
