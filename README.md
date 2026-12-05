# 같은 아이디어, 다른 속도: 제곱 합동으로 RSA 모듈러스를 인수분해하는 세 가지 방법

고급알고리즘(2026-2) 개인프로젝트 「무엇이든 비교하기」.
RSA 공개키 N = p·q를 인수분해하는 세 방식을 **같은 언어(Python 3, 표준 모듈만) · 같은 환경 · 같은 공통 코드**로 구현해 비교한다.

| 방식 | 시험하는 값 | 값의 크기 | 매끄러운지 확인하는 법 | 이론 비용 |
|---|---|---|---|---|
| 딕슨 무작위 제곱법 (Dixon, 1981) | 무작위 x의 x² mod N | 약 N | 시험 나눗셈 | L(N)^(2√2) |
| 연분수법 CFRAC (Morrison–Brillhart, 1975) | √(kN) 연분수의 Q_i | 2√(kN) 미만 | 시험 나눗셈 | L(N)^(√2) |
| 이차 체 QS (Pomerance, 1981) | Q(x) = (⌊√(kN)⌋ + x)² − kN | 약 2|x|√N | 체(sieve) + 후보만 시험 나눗셈 | L(N)^1 |

L(N) = exp(√(ln N · ln ln N)). 세 방식 모두 X² ≡ Y² (mod N)을 만들어 gcd(X − Y, N)으로 인수를 꺼낸다.
인자 기저 · 시험 나눗셈 · GF(2) 소거 · gcd 단계는 **같은 코드**(`factoring/common.py`)를 쓰고, 관계를 모으는 부분만 다르다.

## 실행 방법

GitHub Codespace(이 저장소의 `algorithm-env` 컨테이너) 또는 Python 3.10 이상이 있는 어디서든 그대로 실행된다. 설치할 패키지는 없다.

```bash
python3 --version                 # 3.10 이상 (Codespace: 3.13)

# 1) 테스트 (1초 이내)
python3 -m unittest -v

# 2) 숫자 하나 인수분해해 보기 (실행 화면 예시)
python3 -m factoring 1649                        # 중간 슬라이드의 예: 1649 = 17 × 97
python3 -m factoring --bits 48                   # 48비트 반소수를 만들어 세 방식으로 인수분해 (몇 초)
python3 -m factoring --bits 128 --method qs      # 방식 하나만 (딕슨은 64비트에서 1분 이상 걸린다)

# 3) 빠른 실험 (약 1분): 딕슨은 48비트까지, 연분수법 · 이차 체는 96비트까지, 반복 1회
python3 scripts/run_main.py --methods dixon --max-bits 48 --repeats 1 --out results/quick.csv
python3 scripts/run_main.py --methods cfrac,qs --max-bits 96 --repeats 1 --out results/quick.csv
python3 scripts/analyze.py --main results/quick.csv --outdir results/quick --figdir figures/quick --min-fit-bits 32
```

### 보고서의 전체 실험 다시 돌리기 (수 시간)

```bash
python3 scripts/make_inputs.py     # data/inputs.csv 다시 만들기 (시드 2026 고정, 이미 저장소에 있음)
python3 scripts/run_bound.py       # B 실험 → results/bound.csv
python3 scripts/run_main.py        # 주 실험 → results/main.csv (중간에 멈춰도 다시 실행하면 이어서 돈다)
python3 scripts/analyze.py         # 요약 표 results/summary.md, 그래프 figures/*.svg
```

방식 하나씩 따로 돌리려면 `--methods qs`처럼 지정하고 `--out`을 달리 준 뒤 CSV를 합치면 된다.

## 실험 설계

- **입력** `data/inputs.csv`: 32비트부터 16비트 간격, 크기마다 균형 반소수 N = p·q 5개 (p, q는 같은 비트 수, 밀러–라빈 판정, 시드 2026)
- **반복**: N마다 3회(딕슨은 실행마다 무작위 시드가 다름). N마다 3회 중앙값을 내고, 크기마다 N 5개의 중앙값 · 최솟값 · 최댓값
- **제한 시간**: 한 번 실행의 관계 모으기가 600초를 넘으면 그 방식은 그 크기의 나머지와 더 큰 크기를 생략 (행렬 단계는 중간에 끊지 않아 전체 시간은 600초를 조금 넘을 수 있다)
- **공정성**: 인자 기저 · 행렬 · gcd는 같은 코드. 필요한 관계 수는 모두 「인자 기저 크기 + 10」. 인자 기저 한계는 B = 배율 × L(N)^(1/2)로 같은 꼴이고, 배율은 B 실험에서 방식마다 가장 빨랐던 값(딕슨 8, 연분수법 0.5, 이차 체 2. 시간이 많이 드는 큰 크기의 최적값 기준)
- **승수**: 연분수법과 이차 체는 같은 크누스–슈뢰펠 함수로 고른 승수 k로 kN을 다룬다(딕슨에는 의미가 없어 쓰지 않음)
- **정답 확인**: 모든 결과를 N % 인수 == 0으로 검산(`status=ok`)
- **기준**: ① 시간(관계 모으기 / 행렬 단계별) ② 성공률 = 관계 수 ÷ 후보 수 ③ 후보 값의 평균 비트 수와 딕먼 ρ 예측 ④ ln(시간)을 √(ln N · ln ln N)에 대해 그린 기울기 c

## 저장소 구조

```
factoring/
  common.py      공통 뼈대: 밀러–라빈, 반소수 생성, 인자 기저, 시험 나눗셈, GF(2) 소거, gcd, 승수 선택
  dixon.py       딕슨 무작위 제곱법
  cfrac.py       연분수법
  qs.py          이차 체 (토넬리–섕크스 포함)
  __main__.py    명령줄 실행 (python3 -m factoring)
tests/           유닛 테스트 (python3 -m unittest)
scripts/
  make_inputs.py 입력 생성
  run_main.py    주 실험
  run_bound.py   B 실험
  analyze.py     요약 표 · 기울기 추정 · 딕먼 ρ · 그래프
  svgplot.py     표준 모듈만 쓰는 SVG 그래프
data/inputs.csv  실험 입력 (N, p, q)
results/         실험 원자료(CSV)와 요약(summary.md)
figures/         그래프(SVG)
```

## 직접 작성한 코드와 참고한 자료

외부 라이브러리는 쓰지 않았다(표준 모듈 `math`, `random`, `csv`, `time` 등만 사용). 다른 저장소의 코드를 옮겨 오지 않았고, 아래 자료의 설명을 보고 작성했다.

- 연분수 전개 점화식: H. Riesel, *Prime Numbers and Computer Methods for Factorization*, 2nd ed., Ch. 4
- 이차 체 구조, 토넬리–섕크스: R. Crandall, C. Pomerance, *Prime Numbers: A Computational Perspective*, 2nd ed., §6.1, §2.3
- 크누스–슈뢰펠 승수 함수: R. D. Silverman, "The Multiple Polynomial Quadratic Sieve", *Math. Comp.* 48 (1987)
- 이론 비용: C. Pomerance, "A Tale of Two Sieves", *Notices of the AMS* 43(12), 1996
- AI(Claude) 사용 내역은 보고서 8장에 적었다.
