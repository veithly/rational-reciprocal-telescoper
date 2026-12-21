"""Exact one-step rational telescoping of a finite weighted reciprocal sum."""
from __future__ import annotations

import argparse
import json
import sys
from fractions import Fraction
from typing import Any


def _rat(value: object) -> Fraction:
    if type(value) not in (str, int, Fraction):
        raise ValueError("expected an integer or an exact rational string")
    return Fraction(value)


def _add(table: dict[Fraction, Fraction], pole: Fraction, weight: Fraction) -> None:
    v = table.get(pole, Fraction()) + weight
    if v:
        table[pole] = v
    else:
        table.pop(pole, None)


def _problem(raw: object) -> tuple[Fraction, dict[Fraction, Fraction]]:
    if not isinstance(raw, dict) or set(raw) != {"step", "terms"}:
        raise ValueError("expected an object with step and terms")
    h = _rat(raw["step"])
    if h <= 0:
        raise ValueError("step must be positive")
    terms = raw["terms"]
    if not isinstance(terms, list):
        raise ValueError("terms must be an array")
    table: dict[Fraction, Fraction] = {}
    for i, term in enumerate(terms, 1):
        if not isinstance(term, dict) or set(term) != {"pole", "weight"}:
            raise ValueError(f"term {i} must contain pole and weight")
        try:
            _add(table, _rat(term["pole"]), _rat(term["weight"]))
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError(f"term {i}: {exc}") from exc
    return h, table


def solve(problem: object) -> dict[str, Any]:
    """Certify f(x)=g(x+h)-g(x), or a nonzero orbit residue."""
    h, table = _problem(problem)
    classes: dict[Fraction, list[tuple[int, Fraction]]] = {}
    for pole, weight in table.items():
        k = pole // h
        classes.setdefault(pole - k*h, []).append((k, weight))

    blocks = []
    for r, terms in sorted(classes.items()):
        total = sum((w for _, w in terms), Fraction())
        if total:
            return {"kind": "obstruction", "residue": str(r), "total_weight": str(total)}

        ordered = sorted(terms)
        prefix = Fraction()
        for (i, w), (j, _) in zip(ordered, ordered[1:]):
            prefix += w
            if prefix:
                blocks.append({"first_pole": str(r + (i+1)*h),
                               "count": j-i, "weight": str(prefix)})
    return {"kind": "telescopes", "blocks": blocks}


def verify(problem: object, certificate: object) -> bool:
    """Verify by direct orbit sums or sparse block endpoints, not solve()."""
    h, target = _problem(problem)
    if not isinstance(certificate, dict):
        return False
    try:
        if certificate.get("kind") == "obstruction":
            if set(certificate) != {"kind", "residue", "total_weight"}:
                return False
            r, expected = (_rat(certificate[k]) for k in ("residue", "total_weight"))
            if not (0 <= r < h) or not expected or not target:
                return False
            total = sum((w for a, w in target.items() if ((a-r)/h).denominator == 1),
                        Fraction())
            return total == expected
        if certificate.get("kind") != "telescopes" or set(certificate) != {"kind", "blocks"}:
            return False
        blocks = certificate["blocks"]
        if not isinstance(blocks, list):
            return False
        produced: dict[Fraction, Fraction] = {}
        for block in blocks:
            if not isinstance(block, dict) or set(block) != {"first_pole", "count", "weight"}:
                return False
            a = _rat(block["first_pole"])
            w = _rat(block["weight"])
            count = block["count"]
            if type(count) is not int or count <= 0 or not w:
                return False
            _add(produced, a-h, w)
            _add(produced, a+(count-1)*h, -w)
        return produced == target
    except (ValueError, ZeroDivisionError):
        return False


def _read(path: str) -> object:
    if path == "-":
        return json.load(sys.stdin)
    with open(path, encoding="utf-8") as stream:
        return json.load(stream)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    solve_cmd = commands.add_parser("solve", help="produce a sparse certificate")
    verify_cmd = commands.add_parser("verify", help="check a sparse certificate")
    for sub in (solve_cmd, verify_cmd):
        sub.add_argument("problem", help="JSON input or '-'")
    verify_cmd.add_argument("certificate", help="JSON certificate or '-'")
    args = parser.parse_args(argv)
    try:
        if args.command == "verify" and args.problem == args.certificate == "-":
            raise ValueError("problem and certificate cannot both use stdin")
        problem = _read(args.problem)
        if args.command == "solve":
            print(json.dumps(solve(problem), indent=2))
            return 0
        valid = verify(problem, _read(args.certificate))
        print("VALID" if valid else "INVALID")
        return 0 if valid else 1
    except (ValueError, ZeroDivisionError, OSError, RecursionError) as exc:
        parser.exit(2, f"error: {exc}\n")


if __name__ == "__main__":
    raise SystemExit(main())
