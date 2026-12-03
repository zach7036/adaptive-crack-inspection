"""Generate the independent, prespecified width-64 oracle confirmation."""
import argparse
import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "propagation"))
from replicas import simulate


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument("--output", type=Path, default=ROOT / "oracle-64.csv")
    args = parser.parse_args()
    with args.output.open("x") as out, ProcessPoolExecutor(args.workers) as pool:
        writer = None
        for row in pool.map(simulate, ((64, i) for i in range(20000, 21200))):
            if writer is None:
                writer = csv.DictWriter(out, fieldnames=row, lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
