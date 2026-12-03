"""방식 ③ 이차 체 QS (Pomerance, 1981). 기본형(다항식 하나, 큰 소수 변형 없음).

b = ⌊√n⌋, Q(x) = (b + x)^2 - n을 x = 0, ±1, ±2, ... 에서 본다. |Q(x)| ≈ 2|x|√n.
소수 p가 Q(x)를 나누는 x는 t^2 ≡ n (mod p)의 두 해 ±t에서 x ≡ ±t - b (mod p)로 정해지므로,
하나씩 나눠 보지 않고 에라토스테네스의 체처럼 해당 칸에 log2 p를 더한다.
합이 임계값을 넘는 칸만 시험 나눗셈으로 확인한다. 이론 비용 L(n)^1.

토넬리-섕크스 제곱근과 체 구조는 교과서 설명(Crandall & Pomerance, "Prime Numbers:
A Computational Perspective", 2판, 6.1절)을 보고 직접 작성했다.
"""

import math
import time

from .common import (DEFAULT_SCALE, EXTRA_RELATIONS, Relation, Result, default_bound,
                     factor_base, finish, knuth_schroeppel, primes_dividing, trial_factor)

SMALL_PRIME_SKIP = 3    # 2는 체에 더하지 않고 임계값 여유로 보정한다.
BLOCK = 1 << 15          # 한 번에 거르는 칸 수


def sqrt_mod(a: int, p: int) -> int:
    """토넬리-섕크스: t^2 ≡ a (mod p)인 t. p는 홀수 소수, (a/p) = 1을 가정."""
    a %= p
    if a == 0:
        return 0
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m, c, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def qs(n: int, bound: int | None = None, seed: int = 0, deadline: float | None = None,
       fudge: float = 1.0, use_multiplier: bool = True) -> Result:
    """fudge: 임계값 여유(log2 B의 몇 배만큼 덜 차도 후보로 볼지).
    use_multiplier: 연분수법과 같은 크누스-슈뢰펠 승수 k로 kn을 체로 거른다.
    Q(x) = (b + x)^2 - kn이어도 (b + x)^2 ≡ Q(x) (mod n)이므로 관계는 그대로 쓸 수 있다."""
    bound = bound or default_bound(n, DEFAULT_SCALE["qs"])
    k = knuth_schroeppel(n)[0] if use_multiplier else 1
    kn = k * n
    fb = factor_base(kn, bound, quadratic=True, include_minus_one=True)
    fb = [-1] + sorted(set(fb[1:]) | set(primes_dividing(k, bound)))
    res = Result("qs", n, bound=bound, fb_size=len(fb))
    res.extra["k"] = k
    for p in fb[1:]:
        if n % p == 0:
            res.factor = p
            return res
    b = math.isqrt(kn)
    sqrt_n_bits = kn.bit_length() / 2
    # (소수, 정수 로그, 첫 해 오프셋 목록)
    sieve_primes = []
    for p in fb[1:]:
        if p < SMALL_PRIME_SKIP:
            continue
        t = sqrt_mod(kn, p)   # p | k이면 t = 0, 해가 하나
        offs = sorted({(t - b) % p, (-t - b) % p})
        sieve_primes.append((p, round(math.log2(p)), offs))
    # 여유 = fudge*log2(B) + 2(소수 2와 소수 거듭제곱 몫). 이보다 덜 찬 칸은 버린다.
    slack = fudge * math.log2(bound) + 2
    S = min(BLOCK, max(2048, 1 << (4 * bound).bit_length()))  # 작은 n에서는 블록을 줄인다

    rels: list[Relation] = []
    seen_x: set[int] = set()
    blocks = _block_starts(S)

    def sieve_block(x0: int) -> None:
        arr = [0] * S
        for p, lp, offs in sieve_primes:
            for o in offs:
                first = (o - x0) % p
                arr[first::p] = [v + lp for v in arr[first::p]]
        res.candidates += S
        xmax = max(abs(x0), abs(x0 + S - 1), 1)
        thresh = int(1 + math.log2(xmax) + sqrt_n_bits - slack)
        for i in range(0, S, 64):   # 후보 크기 표본
            q = (b + x0 + i) ** 2 - kn
            res.cand_bits_sum += abs(q).bit_length()
            res.cand_bits_count += 1
        for i, v in enumerate(arr):
            if v >= thresh:
                x = x0 + i
                if x in seen_x:
                    continue
                q = (b + x) ** 2 - kn
                res.trial_divided += 1
                res.value_bits_sum += abs(q).bit_length()
                f = trial_factor(q, fb)
                if f is not None:
                    seen_x.add(x)
                    rels.append(Relation((b + x) % n, q, f[0], f[1]))

    def collect(k: int) -> None:
        goal = len(rels) + k
        while len(rels) < goal:
            if deadline is not None and time.perf_counter() > deadline:
                raise TimeoutError
            sieve_block(next(blocks))
        del rels[goal:]

    t0 = time.perf_counter()
    collect(len(fb) + EXTRA_RELATIONS)
    res.t_collect = time.perf_counter() - t0
    return finish(res, n, rels, fb, collect)


def _block_starts(S: int):
    """0에서 시작해 양쪽으로 번갈아 넓혀 간다: [0, S), [-S, 0), [S, 2S), [-2S, -S), ..."""
    k = 0
    while True:
        yield k * S
        yield -(k + 1) * S
        k += 1
