"""추가 실험: 인자 기저 한계 B를 바꿔 가며 방식마다 가장 빠른 B를 찾는다.

B = 배율 * L(n)^(1/2)에서 배율을 0.25 ~ 32로 바꾼다. 결과로 factoring/common.py의
DEFAULT_SCALE을 정했다.

    python3 scripts/run_bound.py              # results/bound.csv
"""

import argparse
import csv
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from factoring import METHODS  # noqa: E402
from factoring.common import default_bound  # noqa: E402

PLAN = {"dixon": (32, 48), "cfrac": (48, 80, 112), "qs": (48, 80, 112)}
SCALES = (0.25, 0.5, 1, 2, 4, 8, 16, 32)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", default="data/inputs.csv")
    ap.add_argument("--out", default="results/bound.csv")
    ap.add_argument("--per-size", type=int, default=3)
    ap.add_argument("--limit", type=float, default=120.0)
    ap.add_argument("--methods", default="dixon,cfrac,qs")
    a = ap.parse_args()
    with open(a.inputs) as f:
        rows = list(csv.DictReader(f))
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["method", "bits", "idx", "scale", "bound", "fb_size", "status", "candidates",
                    "relations", "t_collect", "t_linalg", "t_total"])
        for name in a.methods.split(","):
            for bits in PLAN[name]:
                for r in rows:
                    if int(r["bits"]) != bits or int(r["idx"]) >= a.per_size:
                        continue
                    n = int(r["n"])
                    for s in SCALES:
                        B = default_bound(n, s)
                        t0 = time.perf_counter()
                        try:
                            res = METHODS[name](n, bound=B, seed=int(r["idx"]), deadline=t0 + a.limit)
                            row = [name, bits, r["idx"], s, B, res.fb_size, "ok" if res.ok else "fail",
                                   res.candidates, res.relations, round(res.t_collect, 5),
                                   round(res.t_linalg, 5), round(res.t_total, 5)]
                        except TimeoutError:
                            row = [name, bits, r["idx"], s, B, "", "timeout", "", "", "", "",
                                   round(time.perf_counter() - t0, 3)]
                        w.writerow(row)
                        f.flush()
                        print(*row, flush=True)


if __name__ == "__main__":
    main()
