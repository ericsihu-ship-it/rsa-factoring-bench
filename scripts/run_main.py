"""주 실험: 세 방식 × 비트 수 × N 5개 × 반복 3회.

한 번 실행이 제한 시간(기본 600초)을 넘으면 그 방식은 그 크기의 나머지와 더 큰 크기를 건너뛴다.
결과는 한 줄씩 바로 CSV에 덧붙이므로 중간에 멈춰도 그때까지의 결과가 남는다.
이미 기록된 (방식, 비트, idx, 반복)은 다시 돌리지 않는다(이어서 실행 가능).

    python3 scripts/run_main.py                       # 전체 (오래 걸림)
    python3 scripts/run_main.py --max-bits 64 --repeats 1 --out results/quick.csv   # 빠른 확인
"""

import argparse
import csv
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from factoring import METHODS  # noqa: E402

FIELDS = ["method", "bits", "idx", "rep", "n", "status", "factor", "bound", "fb_size",
          "candidates", "trial_divided", "relations", "avg_cand_bits", "avg_value_bits",
          "t_collect", "t_linalg", "t_total", "restarts", "k"]


def run_one(name, n, seed, limit):
    t0 = time.perf_counter()
    try:
        r = METHODS[name](n, seed=seed, deadline=t0 + limit)
    except TimeoutError:
        return {"status": "timeout", "t_total": round(time.perf_counter() - t0, 4)}
    return {
        "status": "ok" if r.ok else "fail", "factor": r.factor, "bound": r.bound, "fb_size": r.fb_size,
        "candidates": r.candidates, "trial_divided": r.trial_divided, "relations": r.relations,
        "avg_cand_bits": round(r.avg_cand_bits, 2), "avg_value_bits": round(r.avg_value_bits, 2),
        "t_collect": round(r.t_collect, 5), "t_linalg": round(r.t_linalg, 5), "t_total": round(r.t_total, 5),
        "restarts": r.restarts, "k": r.extra.get("k", ""),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--inputs", default="data/inputs.csv")
    ap.add_argument("--out", default="results/main.csv")
    ap.add_argument("--methods", default="dixon,cfrac,qs")
    ap.add_argument("--min-bits", type=int, default=0)
    ap.add_argument("--max-bits", type=int, default=10**9)
    ap.add_argument("--per-size", type=int, default=5)
    ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--limit", type=float, default=600.0, help="한 번 실행의 제한 시간(초)")
    a = ap.parse_args()

    with open(a.inputs) as f:
        rows = [r for r in csv.DictReader(f)
                if a.min_bits <= int(r["bits"]) <= a.max_bits and int(r["idx"]) < a.per_size]
    out = Path(a.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    done, stopped = set(), set()
    if out.exists():
        with open(out) as f:
            for r in csv.DictReader(f):
                done.add((r["method"], r["bits"], r["idx"], r["rep"]))
                if r["status"] == "timeout":
                    stopped.add((r["method"], int(r["bits"])))
    new = not out.exists()
    with open(out, "a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        if new:
            w.writeheader()
        for name in a.methods.split(","):
            cut = min((b for m, b in stopped if m == name), default=None)
            for r in rows:
                bits, idx = int(r["bits"]), int(r["idx"])
                if cut is not None and bits >= cut:
                    continue
                for rep in range(a.repeats):
                    if (name, r["bits"], r["idx"], str(rep)) in done:
                        continue
                    res = run_one(name, int(r["n"]), seed=1000 * idx + rep, limit=a.limit)
                    row = {"method": name, "bits": bits, "idx": idx, "rep": rep, "n": r["n"], **res}
                    w.writerow(row)
                    f.flush()
                    print(f"{name:5} {bits:4}비트 #{idx} rep{rep}: {res['status']:7} {res['t_total']:>10}s", flush=True)
                    if res["status"] == "timeout":
                        cut = bits
                        break


if __name__ == "__main__":
    main()
