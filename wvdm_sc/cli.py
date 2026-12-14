"""Run independent controls without material ranking."""
import argparse
import json
from pathlib import Path
import sys

from .evidence import inventory
from .field_response import evaluate
from .physics import evaluate_physics


def unique_fields(pairs):
    obj = {}
    for key, value in pairs:
        if key in obj:
            raise ValueError(f"Duplicate field {key}")
        obj[key] = value
    return obj


def main(argv=None):
    parser = argparse.ArgumentParser(description="Conditional controls. No material Tc predictions.")
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("materials", help="Inspect input coverage and missing evidence")
    for name, function in (("physics-constrained", evaluate_physics), ("field-response", evaluate)):
        job = sub.add_parser(name, help=function.__doc__)
        job.add_argument("input", type=Path)
        job.set_defaults(run=function)
    args = parser.parse_args(argv)
    try:
        if args.command == "materials":
            result = inventory()
        else:
            data = json.loads(args.input.read_text(encoding="utf-8"), object_pairs_hook=unique_fields)
            result = args.run(data)
        print(json.dumps(result, indent=2, allow_nan=False))
    except (OSError, ValueError, ArithmeticError) as exc:
        print(f"Unavailable: {exc}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
