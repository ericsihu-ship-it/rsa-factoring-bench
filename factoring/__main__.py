"""명령줄에서 하나의 N을 인수분해한다.

    python3 -m factoring 1649
    python3 -m factoring --bits 96 --method qs
"""

import argparse
import random

from . import METHODS
from .common import make_semiprime


def main() -> None:
    ap = argparse.ArgumentParser(description="딕슨 · 연분수법 · 이차 체로 N = p*q 인수분해")
    ap.add_argument("n", nargs="?", type=int, help="인수분해할 수 (없으면 --bits로 생성)")
    ap.add_argument("--bits", type=int, default=48, help="n이 없을 때 만들 반소수의 비트 수")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--method", choices=[*METHODS, "all"], default="all")
    ap.add_argument("--bound", type=int, default=None, help="인자 기저 한계 B (기본: 방식별 배율 * L(n)^1/2)")
    a = ap.parse_args()
    n = a.n
    if n is None:
        n, p, q = make_semiprime(a.bits, random.Random(a.seed))
        print(f"생성한 N = {n} ({n.bit_length()}비트) = {p} × {q}")
    names = list(METHODS) if a.method == "all" else [a.method]
    print(f"{'방식':6} {'인수':>22} {'B':>7} {'기저':>5} {'후보 수':>10} {'관계':>5} {'모으기(s)':>9} {'행렬(s)':>8}")
    for name in names:
        r = METHODS[name](n, bound=a.bound, seed=a.seed)
        f = f"{r.factor} × {n // r.factor}" if r.ok else "실패"
        print(f"{name:6} {f:>22} {r.bound:>7} {r.fb_size:>5} {r.candidates:>10} {r.relations:>5} "
              f"{r.t_collect:>9.3f} {r.t_linalg:>8.3f}")


if __name__ == "__main__":
    main()
