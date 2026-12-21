import itertools
import json
import random
import subprocess
import sys
import unittest
from fractions import Fraction as Q
from pathlib import Path

from telescope import solve, verify

ROOT = Path(__file__).resolve().parents[1]


def problem(h, terms):
    return {"step": str(h), "terms": [{"pole": str(a), "weight": str(w)} for a,w in terms]}


def linear_oracle(h, terms):
    """Independent dense elimination on all possible primitive pole positions."""
    if not terms:
        return True
    grid = {Q(a) for a,w in terms}
    low, high = min(grid), max(grid)
    columns = sorted({a+j*h for a in grid
                      for j in range(1, (high-a)//h+1) if low+h <= a+j*h})
    rows = sorted(grid | {a-h for a in columns} | set(columns))
    matrix = [[Q((r == a-h)-(r == a)) for a in columns] +
              [sum((Q(w) for a,w in terms if a == r), Q())] for r in rows]
    pivot = 0
    for j in range(len(columns)):
        i = next((i for i in range(pivot, len(rows)) if matrix[i][j]), None)
        if i is None:
            continue
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        divisor = matrix[pivot][j]
        matrix[pivot] = [x/divisor for x in matrix[pivot]]
        for k in range(pivot+1, len(rows)):
            c = matrix[k][j]
            if c:
                matrix[k] = [a-c*b for a,b in zip(matrix[k], matrix[pivot])]
        pivot += 1
    return all(any(row[:-1]) or not row[-1] for row in matrix)


def direct_value(h, terms, cert):
    """Independently expand small certificates and evaluate in Q."""
    x = max((a for a,w in terms), default=Q()) + 11*h
    def g(y):
        return sum((Q(b["weight"])/(y-Q(b["first_pole"])-j*h)
                    for b in cert["blocks"] for j in range(b["count"])), Q())
    return g(x+h)-g(x), sum((Q(w)/(x-a) for a,w in terms), Q())


class TelescopeTests(unittest.TestCase):
    def check_with_oracle(self, h, terms):
        p = problem(h, terms)
        cert = solve(p)
        self.assertTrue(verify(p, cert))
        wanted = linear_oracle(h, terms)
        self.assertEqual(wanted, cert["kind"] == "telescopes")
        if wanted:
            actual, expected = direct_value(h, terms, cert)
            self.assertEqual(expected, actual)

    def test_exhaustive_729(self):
        grid = [Q(-2),Q(0),Q(2),Q(-3,2),Q(-1,2),Q(5,2)]
        for weights in itertools.product((-1,0,1), repeat=len(grid)):
            self.check_with_oracle(Q(1), list(zip(grid, weights)))

    def test_randomized_1000(self):
        rng = random.Random(453971)
        for turn in range(1000):
            h = Q(rng.randrange(1,7), rng.randrange(1,7))
            terms = []
            for _ in range(rng.randrange(0,15)):
                a = Q(rng.randrange(-7,8), rng.choice((1,2,3)))*h
                w = Q(rng.randrange(-4,5), rng.randrange(1,6))
                terms.append((a,w))
                if turn % 2:
                    terms.append((a+h*rng.randrange(-5,6), -w))
            rng.shuffle(terms)
            self.check_with_oracle(h, terms)

    def test_huge_span_is_not_expanded(self):
        h, span = Q(12,7), 10**700
        p = problem(h, [(Q(-4,11), Q(6,7)), (Q(-4,11)+h*span, Q(-6,7))])
        cert = solve(p)
        self.assertEqual([{"first_pole": str(Q(-4,11)+h), "count": span, "weight": "6/7"}],
                         cert["blocks"])
        self.assertTrue(verify(p, cert))
        altered = {"kind":"telescopes", "blocks":[dict(cert["blocks"][0],count=span-1)]}
        self.assertFalse(verify(p, altered))

    def test_empty_and_malformed(self):
        p = problem(Q(2), [(Q(0),Q(1)),(Q(0),Q(-1)),(Q(2), Q(0))])
        self.assertEqual({"kind":"telescopes","blocks":[]},solve(p))
        self.assertTrue(verify(p,{"kind":"telescopes","blocks":[]}))
        for h in ("0", "-1", "1/0", True, 0.5, [], None):
            with self.assertRaises((ValueError, ZeroDivisionError)):
                solve({"step": h, "terms": []})
        for cert in (None, [], {"kind":"obstruction","residue":"0","total_weight":"0"},
                     {"kind":"obstruction","residue":"1/0","total_weight":"1"},
                     {"kind":"telescopes","blocks":[{"count":True,"first_pole":0,"weight":5}]}):
            self.assertFalse(verify(p,cert))

    def test_obstruction_per_class_not_global(self):
        p = problem(Q(1),[(Q(-2,3),Q(3)),(Q(-4,3),Q(-3))])
        cert = solve(p)
        self.assertEqual({"kind":"obstruction","residue":"1/3","total_weight":"3"},cert)
        self.assertTrue(verify(p,cert))
        self.assertFalse(verify(p,dict(cert,total_weight="-3")))
        self.assertFalse(verify(p,dict(cert,residue="-2/3")))


class CLITests(unittest.TestCase):
    def cli(self, *args, stdin=None):
        return subprocess.run([sys.executable, "-B", str(ROOT / "telescope.py"), *args],
                              input=stdin, text=True, capture_output=True, check=False)

    def test_both_documented_demo_files(self):
        for name in ("telescopes","obstruction"):
            p = str(ROOT / "examples" / (name+".json"))
            solved = self.cli("solve",p)
            self.assertEqual(0,solved.returncode,solved.stderr)
            self.assertEqual(name,json.loads(solved.stdout)["kind"])
            good = self.cli("verify",p,"-",stdin=solved.stdout)
            self.assertEqual((0,"VALID\n"),(good.returncode,good.stdout))
            bad = self.cli("verify",p,"-",stdin='{"kind":"telescopes","blocks":[]}')
            self.assertEqual((1,"INVALID\n"),(bad.returncode,bad.stdout))
        invalid = self.cli("solve","-",stdin='{"step":0,"terms":[]}')
        self.assertEqual(2,invalid.returncode)


if __name__ == "__main__":
    unittest.main()
