"""실험 입력 생성: 비트 수마다 균형 반소수 N = p*q를 5개 만든다(시드 고정).

    python3 scripts/make_inputs.py            # data/inputs.csv
"""

import argparse
import csv
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from factoring.common import make_semiprime  # noqa: E402


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-bits", type=int, default=32)
    ap.add_argument("--max-bits", type=int, default=192)
    ap.add_argument("--step", type=int, default=16)
    ap.add_argument("--per-size", type=int, default=5)
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--out", default="data/inputs.csv")
    a = ap.parse_args()
    rng = random.Random(a.seed)
    Path(a.out).parent.mkdir(parents=True, exist_ok=True)
    with open(a.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["bits", "idx", "n", "p", "q", "digits"])
        for bits in range(a.min_bits, a.max_bits + 1, a.step):
            for i in range(a.per_size):
                n, p, q = make_semiprime(bits, rng)
                w.writerow([bits, i, n, p, q, len(str(n))])
    print(f"{a.out} 저장")


if __name__ == "__main__":
    main()
