"""방식 ① 딕슨 무작위 제곱법 (Dixon, 1981).

x를 무작위로 골라 x^2 mod n을 계산하고, 인자 기저의 소수로 하나씩 나눠 본다.
시험하는 값의 크기가 n 정도라서 매끄러울 확률이 낮다. 이론 비용 L(n)^(2√2) (≈ L^2.83).
직접 작성한 코드다.
"""

import math
import random
import time

from .common import (DEFAULT_SCALE, EXTRA_RELATIONS, Relation, Result, default_bound,
                     factor_base, finish, trial_factor)


def dixon(n: int, bound: int | None = None, seed: int = 0, deadline: float | None = None) -> Result:
    bound = bound or default_bound(n, DEFAULT_SCALE["dixon"])
    fb = factor_base(n, bound, quadratic=False, include_minus_one=False)
    res = Result("dixon", n, bound=bound, fb_size=len(fb))
    for p in fb:  # 인자 기저에 n의 인수가 있으면 바로 끝(균형 반소수에서는 일어나지 않는다)
        if n % p == 0:
            res.factor = p
            return res
    rng = random.Random(seed)
    lo = math.isqrt(n) + 1
    rels: list[Relation] = []

    def collect(k: int) -> None:
        goal = len(rels) + k
        while len(rels) < goal:
            if deadline is not None and (res.candidates & 1023) == 0 and time.perf_counter() > deadline:
                raise TimeoutError
            x = rng.randrange(lo, n)
            v = x * x % n
            res.candidates += 1
            if v == 0:
                continue
            res.trial_divided += 1
            b = v.bit_length()
            res.value_bits_sum += b
            res.cand_bits_sum += b
            res.cand_bits_count += 1
            f = trial_factor(v, fb)
            if f is not None:
                rels.append(Relation(x, v, f[0], f[1]))

    t0 = time.perf_counter()
    collect(len(fb) + EXTRA_RELATIONS)
    res.t_collect = time.perf_counter() - t0
    return finish(res, n, rels, fb, collect)
