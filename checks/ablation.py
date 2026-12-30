"""Matched deletion tests at q=0.13440. Remaining weights are renormalized."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import math
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_table import bob, sector


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--stride", type=int, default=12)
    parser.add_argument("--modes", type=int, default=50)
    parser.add_argument("--step", type=float, default=0.5)
    args = parser.parse_args()
    if not (1 <= args.stride <= 24 and 1 <= args.modes <= 80 and args.step > 0):
        parser.error("Use stride 1..24, modes 1..80, and a positive integration step.")

    m, q = 8192, 0.13440
    scales = [(15.5, 1), (9.5, 5), (4.5, 25)]
    js = range(630, 1535) if args.stride == 1 else range(
        round(m*q) - (312//args.stride)*args.stride, round(m*q)+313, args.stride)
    print("q=0.13440 m=8192 alpha=0.90", vars(args), "sectors=", len(js), flush=True)
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        for omitted in [None, 0, 1, 2]:
            keep = [pair for i, pair in enumerate(scales) if i != omitted]
            s, kappa = map(list, zip(*keep))
            rec = dict(m=m, q=q, s_pos=s, kappas=kappa, alpha=.90, K_modes=args.modes)
            db = bob(rec)
            jobs = [(j, args.step, -33, 96, rec) for j in js]
            de = args.stride * math.fsum(v for j, v in pool.map(sector, jobs))
            if not (0 < db < math.inf and 0 < de < math.inf):
                raise ArithmeticError((s, db, de))
            print(f"scales={s} dB={db:.10e} dE~{de:.10e} ratio~{de/db:.9f} "
                  f"margin~{de-db:.9e}", flush=True)


if __name__ == "__main__":
    main()
