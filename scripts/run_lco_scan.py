"""Run independent PySCF cases in separate processes and preserve completed samples."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def cases():
    offsets = (0, -.04, .04, -.08, .08)
    for region, shells, basis in (
        ("lanthanum", 2, "def2-svp"), ("bridge", 2, "def2-svp"),
        ("lanthanum", 3, "def2-svp"), ("lanthanum", 2, "oxygen-tzvp"),
        ("bridge", 3, "def2-svp"), ("bridge", 2, "def2-tzvp")
    ):
        for u in offsets:
            yield region, shells, basis, u, 0, 1e-10, None
    for gradient_tol in (None, 1e-9):
        for field in (.02, -.02, .01, -.01):
            for u in (-.04, .04):
                yield "lanthanum", 2, "def2-svp", u, field, 1e-11, gradient_tol


def case_name(case):
    region, shells, basis, u, field, _, gradient_tol = case
    tag = f"_grad{gradient_tol:g}" if gradient_tol else ""
    return f"{region}_{shells}_{basis}_{u}_{field}{tag}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")

    def run(case):
        region, shells, basis, u, field, tol, gradient_tol = case
        name = case_name(case)
        dest = args.directory/(name+".json")
        if dest.exists():
            row = json.loads(dest.read_text())
            if (row["region"], row["shells"], row["basis"], row["u_a"],
                row.get("field_v_a", 0), row["tol"], row.get("gradient_tol")) != case:
                raise ValueError(f"Settings differ in {dest}")
            return
        with tempfile.TemporaryDirectory(dir=args.directory, prefix=name+".") as tmp:
            staging = Path(tmp)/"sample.json"
            log_path = Path(tmp)/"solver.log"
            try:
                with log_path.open("w") as log:
                    command = [
                        sys.executable, str(Path(__file__).with_name("lco_bridge.py")),
                        str(u), str(staging), "--shells", str(shells), "--basis", basis,
                        "--tol", str(tol), "--region", region, "--field", str(field),
                    ]
                    if gradient_tol is not None:
                        command.extend(["--gradient-tol", str(gradient_tol)])
                    subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, env=env, check=True)
                staging.replace(dest)
            finally:
                if log_path.exists():
                    log_path.replace(args.directory/(name+".log"))
        print(name, flush=True)

    with ThreadPoolExecutor(args.jobs) as executor:
        list(executor.map(run, cases()))


if __name__ == "__main__":
    main()
