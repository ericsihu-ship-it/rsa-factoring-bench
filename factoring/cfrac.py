"""방식 ② 연분수법 CFRAC (Morrison–Brillhart, 1975).

√(kn)을 연분수로 펼치면 수렴분수 A_i/B_i에 대해
    A_{i-1}^2 - kn·B_{i-1}^2 = (-1)^i · Q_i,   0 < Q_i < 2√(kn)
가 성립한다. 따라서 A_{i-1}^2 ≡ (-1)^i Q_i (mod n)이고, 시험하는 값이 2√(kn)보다 작다.
확인은 딕슨과 같은 시험 나눗셈. 이론 비용 L(n)^(√2) (≈ L^1.41).

연분수 전개 점화식은 표준 형태(예: Riesel, "Prime Numbers and Computer Methods for
Factorization", 2판, 4장)를 따라 직접 작성했다.
"""

import math
import time

from .common import (DEFAULT_SCALE, EXTRA_RELATIONS, Relation, Result, default_bound,
                     factor_base, finish, knuth_schroeppel, primes_dividing, trial_factor)



def cfrac(n: int, bound: int | None = None, seed: int = 0, deadline: float | None = None,
          use_multiplier: bool = True) -> Result:
    bound = bound or default_bound(n, DEFAULT_SCALE["cfrac"])
    res = Result("cfrac", n, bound=bound)
    # 승수 k는 크누스-슈뢰펠 점수 순으로 시도한다. 주기가 짧아 관계가 모자라면 다음 k로 넘어간다.
    order = knuth_schroeppel(n) if use_multiplier else [1] + [k for k in knuth_schroeppel(n) if k != 1]
    for k in order:
        kn = k * n
        r0 = math.isqrt(kn)
        if r0 * r0 == kn:
            continue
        # (kn/p) = 1인 소수만 Q_i를 나눌 수 있다. k를 나누는 소수도 나눌 수 있으므로 함께 넣는다.
        fb = factor_base(kn, bound, quadratic=True, include_minus_one=True)
        fb = [-1] + sorted(set(fb[1:]) | set(primes_dividing(k, bound)))
        res.fb_size = len(fb)
        for p in fb[1:]:
            if n % p == 0:
                res.factor = p
                return res
        state = _CFState(n, kn, r0)
        rels: list[Relation] = []

        def collect(goal_more: int) -> None:
            goal = len(rels) + goal_more
            while len(rels) < goal:
                if deadline is not None and (res.candidates & 1023) == 0 and time.perf_counter() > deadline:
                    raise TimeoutError
                item = state.step()
                if item is None:   # 주기가 끝나 더 이상 새 값이 없다 → 다음 승수 k로
                    raise _PeriodEnded
                a_prev, signed_q = item
                res.candidates += 1
                res.trial_divided += 1
                b = abs(signed_q).bit_length()
                res.value_bits_sum += b
                res.cand_bits_sum += b
                res.cand_bits_count += 1
                f = trial_factor(signed_q, fb)
                if f is not None:
                    rels.append(Relation(a_prev, signed_q, f[0], f[1]))

        t0 = time.perf_counter()
        try:
            collect(len(fb) + EXTRA_RELATIONS)
            res.t_collect += time.perf_counter() - t0
            res.extra["k"] = k
            return finish(res, n, rels, fb, collect)
        except _PeriodEnded:
            res.t_collect += time.perf_counter() - t0
            res.restarts += 1
            continue
    return res


class _PeriodEnded(Exception):
    pass


class _CFState:
    """√(kn) 연분수 전개를 한 항씩 진행한다.

    m_0 = 0, q_0 = 1, a_0 = ⌊√kn⌋
    m_{i+1} = a_i q_i - m_i,  q_{i+1} = (kn - m_{i+1}^2) / q_i,  a_{i+1} = ⌊(a_0 + m_{i+1}) / q_{i+1}⌋
    수렴분수 분자 A_i = a_i A_{i-1} + A_{i-2} (mod n)
    성질: A_{i-1}^2 ≡ (-1)^i q_i (mod n)
    """

    def __init__(self, n: int, kn: int, r0: int):
        self.n, self.kn, self.r0 = n, kn, r0
        self.m, self.q, self.a = 0, 1, r0
        self.A_prev, self.A = 1, r0 % n   # A_{-1} = 1, A_0 = a_0
        self.i = 0

    def step(self):
        m = self.a * self.q - self.m
        q = (self.kn - m * m) // self.q
        a = (self.r0 + m) // q
        self.i += 1
        A_used = self.A                     # A_{i-1}
        sign = -1 if self.i & 1 else 1      # (-1)^i
        self.m, self.q, self.a = m, q, a
        self.A_prev, self.A = self.A, (a * self.A + self.A_prev) % self.n
        if q == 1:
            # 주기 끝(q_i = 1이 다시 나옴). 이후로는 같은 q_i가 되풀이되어 새 정보가 없다.
            return None
        return A_used, sign * q
