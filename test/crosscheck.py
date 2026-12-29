"""Compare a checkout of LUtoCSS with the local Julia package, without installing either."""
import argparse
from collections import Counter
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent


def cases(seeds_only):
    from examples.seed_codes import graph_pair, seed_code
    from tests.helpers import adjacency, graph_code, random_code, random_local
    for source, target in [graph_pair(), *(seed_code(n) for n in (27, 30, 34))]:
        yield "non-Clifford", source, None
        yield "non-Clifford", source, target
    if seeds_only:
        return
    for n in range(1, 6):
        graphs = [graph_code(adjacency(n, i)) for i in range(1 << (n * (n - 1) // 2))]
        for source in graphs:
            yield "graph CSS", source, None
        if n <= 4:
            for a, b in product(graphs, repeat=2):
                yield "graph pair", a, b
    rng = random.Random(261211944)
    for n in range(1, 13):
        for rank in range(n + 1):
            for _ in range(4):
                source = random_code(rng, n, rank)
                yield "signed CSS", source, None
                yield "signed pair", source, random_code(rng, n, rank)
                yield "known pair", source, random_local(rng, n).conjugate_clifford(source)
                css = random_code(rng, n, rank, css=True)
                yield "known CSS", random_local(rng, n).conjugate_clifford(css), None


def check(records, answers):
    from lu_css import Gate, LocalUnitary, StabilizerCode, lu_equivalence, to_css
    from tests.test_algebra import group_equal
    from tests.test_seeds import check_conversion_path
    test = unittest.TestCase()
    counts, positives = Counter(), Counter()
    test.assertEqual(len(records), len(answers))
    for index, ((kind, source, target), answer) in enumerate(zip(records, answers), 1):
        counts[kind] += 1
        try:
            ref = to_css(source) if target is None else lu_equivalence(source, target)
            test.assertEqual(answer is None, ref is None)
            if kind.startswith("known") or kind == "non-Clifford":
                test.assertIsNotNone(answer)
            if answer is None:
                continue
            positives[kind] += 1
            unitary = LocalUnitary(tuple(tuple(Gate(g, Fraction(a, b)) for g, a, b in word)
                                         for word in answer["words"]))
            test.assertEqual(len(unitary.gates), source.n)
            if target is None:
                target_code = StabilizerCode.from_paulis(answer["checks"], n=source.n)
                test.assertEqual(target_code.k, source.k)
                test.assertIsNotNone(target_code.pure_checks())
                test.assertTrue(all("Y" not in s and not ("X" in s and "Z" in s)
                                    for s in answer["checks"]))
            else:
                target_code = target
            if kind == "non-Clifford":
                # Validate the reference circuit by exact, exhaustive phase congruences,
                # then compare every compact gate and the signed output group.
                check_conversion_path(test, source, target)
                test.assertEqual(unitary, ref.unitary)
                if target is None:
                    test.assertTrue(group_equal(target_code, ref.target))
            else:
                test.assertTrue(group_equal(unitary.conjugate_clifford(source), target_code))
        except Exception as exc:
            raise AssertionError(f"case {index} ({kind}): {source.to_dict()} -> "
                                 f"{target and target.to_dict()}") from exc
    for name, total in counts.items():
        print(f"{name:16} {total:5} matched ({positives[name]} positive)")
    print(f"{sum(counts.values())} decisions and {sum(positives.values())} witnesses verified")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", required=True, type=Path, help="path to the Python repo")
    parser.add_argument("--julia", default="julia", help="Julia executable")
    parser.add_argument("--seeds-only", action="store_true")
    args = parser.parse_args()
    reference = args.reference.resolve()
    if not (reference / "lu_css" / "__init__.py").is_file():
        parser.error("expected a checkout of Mingyuan1231/LUtoCSS")
    sys.path.insert(0, str(reference))
    records = list(cases(args.seeds_only))
    batch = [{"source": a.to_dict(), "target": b and b.to_dict()} for _, a, b in records]
    with tempfile.TemporaryDirectory() as temp:
        inp, out = Path(temp) / "input.json", Path(temp) / "output.json"
        inp.write_text(json.dumps(batch), encoding="utf-8")
        subprocess.run([args.julia, "--startup-file=no", f"--project={HERE}",
                        HERE / "crosscheck.jl", inp, out], check=True)
        check(records, json.loads(out.read_text(encoding="utf-8")))


if __name__ == "__main__":
    main()
