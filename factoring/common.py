"""세 방식이 함께 쓰는 공통 뼈대.

1. 소수 판정(밀러-라빈)과 입력 생성(균형 반소수 N = p*q)
2. 인자 기저: 작은 소수 목록
3. 시험 나눗셈: 값이 인자 기저 위에서 매끄러운지 확인하고 지수 벡터를 만든다
4. GF(2) 가우스 소거: 곱해서 완전제곱이 되는 관계 조합을 찾는다
5. gcd로 인수 꺼내기

표준 모듈만 쓴다. 이 파일의 코드는 모두 직접 작성했다.
"""

import math
import random
import time
from dataclasses import dataclass, field

# ---------------------------------------------------------------------------
# 1. 소수 판정과 입력 생성
# ---------------------------------------------------------------------------

_SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)


def is_probable_prime(n: int) -> bool:
    """밀러-라빈 판정. 밑으로 처음 12개 소수를 쓰면 n < 3.3 * 10^24에서는 결정적이고,
    그보다 큰 n에서도 합성수를 소수로 잘못 판정할 확률은 4^-12 이하다."""
    if n < 2:
        return False
    for p in _SMALL_PRIMES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in _SMALL_PRIMES:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def random_prime(bits: int, rng: random.Random) -> int:
    """정확히 bits비트인 무작위 소수. 최상위 두 비트를 켜서 p*q가 정확히 2*bits비트가 되게 한다."""
    while True:
        cand = rng.getrandbits(bits) | (0b11 << (bits - 2)) | 1
        if is_probable_prime(cand):
            return cand


def make_semiprime(bits: int, rng: random.Random) -> tuple[int, int, int]:
    """bits비트 균형 반소수 N = p*q (p, q는 각각 bits/2비트, p != q). (N, p, q)를 돌려준다."""
    assert bits % 2 == 0 and bits >= 16
    half = bits // 2
    while True:
        p = random_prime(half, rng)
        q = random_prime(half, rng)
        if p != q:
            p, q = min(p, q), max(p, q)
            return p * q, p, q


# ---------------------------------------------------------------------------
# 2. 인자 기저
# ---------------------------------------------------------------------------

def primes_up_to(limit: int) -> list[int]:
    """에라토스테네스의 체."""
    if limit < 2:
        return []
    sieve = bytearray([1]) * (limit + 1)
    sieve[0] = sieve[1] = 0
    for i in range(2, math.isqrt(limit) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytes(len(range(i * i, limit + 1, i)))
    return [i for i, v in enumerate(sieve) if v]


def legendre(a: int, p: int) -> int:
    """르장드르 기호 (a/p), p는 홀수 소수. 1, -1, 0 중 하나."""
    t = pow(a % p, (p - 1) // 2, p)
    return -1 if t == p - 1 else t


def L(n: int) -> float:
    """L(n) = exp(sqrt(ln n * ln ln n)). 세 방식의 이론 비용은 L(n)^c 꼴이다."""
    ln = math.log(n)
    return math.exp(math.sqrt(ln * math.log(ln)))


# 방식별 B 배율. 세 방식 모두 B = 배율 * L(n)^(1/2) 꼴을 쓰고 배율만 다르다.
# 배율은 B 실험(scripts/run_bound.py, results/bound.csv)에서 가장 빨랐던 값으로 정했다.
DEFAULT_SCALE = {"dixon": 8.0, "cfrac": 0.5, "qs": 2.0}


def default_bound(n: int, scale: float = 1.0) -> int:
    """인자 기저 한계 B = scale * L(n)^(1/2) (최소 30)."""
    return max(30, int(scale * math.sqrt(L(n))))


def factor_base(n: int, bound: int, quadratic: bool, include_minus_one: bool) -> list[int]:
    """인자 기저.

    quadratic=True면 (n/p) = 1인 홀수 소수와 2만 넣는다(연분수법·이차 체: 값이 x^2 - kn 꼴이라
    다른 소수로는 나누어지지 않는다). 딕슨은 x^2 mod n이 x^2 - kn(k는 제각각)이어서
    모든 소수가 나눌 수 있으므로 quadratic=False로 B 이하 소수를 전부 쓴다.
    include_minus_one=True면 맨 앞에 -1을 넣어 음수 값을 처리한다.
    """
    fb = [-1] if include_minus_one else []
    for p in primes_up_to(bound):
        if p == 2 or not quadratic or legendre(n, p) == 1:
            fb.append(p)
    return fb


def primes_dividing(k: int, bound: int) -> list[int]:
    """k를 나누는 B 이하 소수. 승수 k를 쓰면 이 소수들도 값을 나눌 수 있어 인자 기저에 넣는다."""
    return [p for p in primes_up_to(min(k, bound)) if k % p == 0]


# ---------------------------------------------------------------------------
# 3. 시험 나눗셈
# ---------------------------------------------------------------------------

def trial_factor(value: int, fb: list[int]) -> tuple[int, list[int]] | None:
    """value가 인자 기저 fb 위에서 완전히 분해되면 (홀짝 비트마스크, 지수 목록)을, 아니면 None을 돌려준다.

    비트마스크의 i번째 비트 = fb[i]의 지수가 홀수인가. GF(2) 행렬의 한 행이 된다.
    """
    exps = [0] * len(fb)
    mask = 0
    start = 0
    if fb and fb[0] == -1:
        start = 1
        if value < 0:
            value = -value
            exps[0] = 1
            mask = 1
    if value == 0:
        return None
    for i in range(start, len(fb)):
        p = fb[i]
        if value % p == 0:
            e = 0
            while value % p == 0:
                value //= p
                e += 1
            exps[i] = e
            if e & 1:
                mask |= 1 << i
            if value == 1:
                break
    if value != 1:
        return None
    return mask, exps


# ---------------------------------------------------------------------------
# 4. GF(2) 가우스 소거
# ---------------------------------------------------------------------------

def find_dependencies(masks: list[int], ncols: int) -> list[int]:
    """행(관계)의 홀짝 비트마스크 목록에서 XOR 합이 0이 되는 행 조합을 모두 찾는다.

    각 행에 '어느 원래 행들을 섞었는가'를 기록하는 비트마스크(history)를 붙여 소거한다.
    정수를 비트 집합으로 써서 행 하나의 XOR이 한 번의 정수 연산이 된다.
    반환값: 조합 비트마스크 목록(i번째 비트 = i번째 관계를 쓴다).
    """
    rows = list(masks)
    hist = [1 << i for i in range(len(rows))]
    used: set[int] = set()
    for col in range(ncols):
        bit = 1 << col
        pivot = None
        for r in range(len(rows)):
            if r not in used and rows[r] & bit:
                pivot = r
                break
        if pivot is None:
            continue
        used.add(pivot)
        for r in range(len(rows)):
            if r != pivot and rows[r] & bit:
                rows[r] ^= rows[pivot]
                hist[r] ^= hist[pivot]
    return [hist[r] for r in range(len(rows)) if r not in used and rows[r] == 0]


# ---------------------------------------------------------------------------
# 5. 제곱 합동에서 인수 꺼내기
# ---------------------------------------------------------------------------

@dataclass
class Relation:
    """x^2 ≡ value (mod n), value는 인자 기저 위에서 분해된다."""
    x: int
    value: int
    mask: int
    exps: list[int]


def extract_factor(n: int, rels: list[Relation], fb: list[int]) -> tuple[int | None, int]:
    """관계 목록에서 X^2 ≡ Y^2 (mod n)을 만들어 자명하지 않은 인수를 찾는다.
    (찾은 인수 또는 None, 시도한 조합 수)를 돌려준다."""
    deps = find_dependencies([r.mask for r in rels], len(fb))
    tried = 0
    for dep in deps:
        tried += 1
        X = 1
        total = [0] * len(fb)
        i = 0
        d = dep
        while d:
            if d & 1:
                X = X * rels[i].x % n
                for j, e in enumerate(rels[i].exps):
                    total[j] += e
            d >>= 1
            i += 1
        Y = 1
        for p, e in zip(fb, total):
            assert e % 2 == 0
            if p != -1 and e:
                Y = Y * pow(p, e // 2, n) % n
        g = math.gcd(X - Y, n)
        if 1 < g < n:
            return g, tried
    return None, tried


# ---------------------------------------------------------------------------
# 결과 기록
# ---------------------------------------------------------------------------

@dataclass
class Result:
    method: str
    n: int
    factor: int | None = None
    bound: int = 0
    fb_size: int = 0
    candidates: int = 0          # 생성한 후보 수(딕슨: 뽑은 x, 연분수법: 연분수 항, 이차 체: 체에서 훑은 칸)
    trial_divided: int = 0       # 실제로 시험 나눗셈을 한 값의 수
    relations: int = 0           # 모은 관계 수
    value_bits_sum: float = 0.0  # 시험 나눗셈한 값의 비트 수 합
    cand_bits_sum: float = 0.0   # 후보 전체의 비트 수 합(이차 체는 64칸마다 하나씩 표본)
    cand_bits_count: int = 0
    t_collect: float = 0.0       # 관계 모으기 시간(초)
    t_linalg: float = 0.0        # 행렬 + gcd 시간(초)
    deps_tried: int = 0
    restarts: int = 0            # 인수를 못 찾아 관계를 더 모은 횟수
    extra: dict = field(default_factory=dict)

    @property
    def t_total(self) -> float:
        return self.t_collect + self.t_linalg

    @property
    def avg_value_bits(self) -> float:
        return self.value_bits_sum / self.trial_divided if self.trial_divided else 0.0

    @property
    def avg_cand_bits(self) -> float:
        return self.cand_bits_sum / self.cand_bits_count if self.cand_bits_count else 0.0

    @property
    def ok(self) -> bool:
        return self.factor is not None and 1 < self.factor < self.n and self.n % self.factor == 0


def finish(res: Result, n: int, rels: list[Relation], fb: list[int], more) -> Result:
    """관계가 '인자 기저 크기 + 10'개 모이면 행렬 단계를 돌린다.
    모든 조합이 자명한 인수만 주면 more(10)으로 관계를 10개 더 모아 다시 시도한다."""
    while True:
        t0 = time.perf_counter()
        g, tried = extract_factor(n, rels, fb)
        res.t_linalg += time.perf_counter() - t0
        res.deps_tried += tried
        if g is not None:
            res.factor = g
            res.relations = len(rels)
            return res
        res.restarts += 1
        if res.restarts > 20:
            res.relations = len(rels)
            return res
        t0 = time.perf_counter()
        more(10)
        res.t_collect += time.perf_counter() - t0


EXTRA_RELATIONS = 10


# ---------------------------------------------------------------------------
# 승수 선택 (연분수법·이차 체 공통)
# ---------------------------------------------------------------------------

SQUAREFREE_MULTIPLIERS = (1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 22, 23,
                          26, 29, 30, 31, 33, 34, 35, 37, 38, 39, 41, 42, 43, 46, 47)


def knuth_schroeppel(n: int, candidates=SQUAREFREE_MULTIPLIERS, nprimes: int = 200) -> list[int]:
    """크누스-슈뢰펠 함수로 승수 k를 고른다. 좋은 순서대로 정렬한 k 목록을 돌려준다.

    kn을 인수분해 대상으로 바꾸면 인자 기저에 들어가는 작은 소수가 달라진다. 작은 소수가
    값을 나눌 '기대 기여'에서 k가 키우는 값 크기(½ln k)를 뺀 점수가 큰 k를 쓴다.
    (Silverman, "The Multiple Polynomial Quadratic Sieve", Math. Comp. 1987의 식을 보고 작성)
    """
    primes = primes_up_to(2000)[:nprimes]
    scored = []
    for k in candidates:
        kn = k * n
        if math.isqrt(kn) ** 2 == kn:
            continue
        f = -0.5 * math.log(k)
        r8 = kn % 8
        f += math.log(2) * (2.0 if r8 == 1 else 1.0 if r8 == 5 else 0.5 if r8 in (3, 7) else 0.0)
        for p in primes[1:]:
            if k % p == 0:
                f += math.log(p) / p
            elif legendre(kn, p) == 1:
                f += 2 * math.log(p) / (p - 1)
        scored.append((-f, k))
    scored.sort()
    return [k for _, k in scored]
