"""실험 결과 정리: 요약 표(CSV, Markdown)와 그래프(SVG).

    python3 scripts/analyze.py              # results/main.csv, results/bound*.csv → results/, figures/
"""

import argparse
import csv
import glob
import math
import statistics as st
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from svgplot import line_chart  # noqa: E402

ORDER = ["dixon", "cfrac", "qs"]
LABEL = {"dixon": "딕슨", "cfrac": "연분수법", "qs": "이차 체"}
THEORY_C = {"dixon": 2 * math.sqrt(2), "cfrac": math.sqrt(2), "qs": 1.0}


def lx(n: int) -> float:
    """x = √(ln n · ln ln n). 이론 비용 L(n)^c에서 ln(시간) ≈ c·x + 상수."""
    ln = math.log(n)
    return math.sqrt(ln * math.log(ln))


def dickman_rho(u: float, h: float = 1e-3) -> float:
    """딕먼 ρ(u): 무작위 수 x가 x^(1/u)-매끄러울 확률의 극한.
    ρ(u) = 1 (0 ≤ u ≤ 1), uρ'(u) = -ρ(u-1). 사다리꼴 적분으로 수치 계산."""
    if u <= 1:
        return 1.0
    steps = int(round(1 / h))
    vals = [1.0] * (steps + 1)        # [0, 1] 구간
    t = 1.0
    while t < u - 1e-12:
        i = len(vals) - 1
        # ρ'(t) = -ρ(t-1)/t
        d0 = -vals[i - steps] / t
        d1 = -vals[i - steps + 1] / (t + h)
        vals.append(vals[i] + h * (d0 + d1) / 2)
        t += h
    return max(vals[-1], 0.0)


def linfit(xs, ys):
    mx, my = st.fmean(xs), st.fmean(ys)
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    b = sxy / sxx
    a = my - b * mx
    ss = sum((y - a - b * x) ** 2 for x, y in zip(xs, ys))
    r2 = 1 - ss / sum((y - my) ** 2 for y in ys) if len(ys) > 2 else 1.0
    return a, b, r2


def load(path):
    with open(path) as f:
        return list(csv.DictReader(f))


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--main", default="results/main.csv")
    ap.add_argument("--bound", default="results/bound*.csv")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--figdir", default="figures")
    ap.add_argument("--min-fit-bits", type=int, default=48, help="기울기 추정에 쓸 최소 비트 수(작은 n은 고정 비용이 커서 뺀다)")
    a = ap.parse_args()
    out, fig = Path(a.outdir), Path(a.figdir)
    out.mkdir(exist_ok=True)
    fig.mkdir(exist_ok=True)
    md = ["# 실험 결과 요약 (scripts/analyze.py가 생성)\n"]

    rows = load(a.main)
    # (방식, 비트, idx) → 반복 목록
    runs = defaultdict(list)
    for r in rows:
        runs[(r["method"], int(r["bits"]), int(r["idx"]))].append(r)
    per_n = defaultdict(list)   # (방식, 비트) → N마다 반복 중앙값 기록
    timeouts = set()
    for (m, b, i), rs in runs.items():
        if any(r["status"] != "ok" for r in rs):
            timeouts.add((m, b))
            continue
        med = st.median(float(r["t_total"]) for r in rs)
        r0 = rs[0]
        per_n[(m, b)].append({
            "n": int(r0["n"]), "t": med,
            "t_collect": st.median(float(r["t_collect"]) for r in rs),
            "t_linalg": st.median(float(r["t_linalg"]) for r in rs),
            "cand": st.median(int(r["candidates"]) for r in rs),
            "td": st.median(int(r["trial_divided"]) for r in rs),
            "rel": int(r0["relations"]), "fb": int(r0["fb_size"]), "B": int(r0["bound"]),
            "cbits": st.fmean(float(r["avg_cand_bits"]) for r in rs),
        })

    # 1) 요약 표
    summary = []
    for m in ORDER:
        for b in sorted({k[1] for k in per_n if k[0] == m}):
            d = per_n[(m, b)]
            if len(d) < 1:
                continue
            ts = [x["t"] for x in d]
            cand = st.median(x["cand"] for x in d)
            rel = st.median(x["rel"] for x in d)
            B = st.median(x["B"] for x in d)
            cbits = st.fmean(x["cbits"] for x in d)
            u = cbits * math.log(2) / math.log(B)
            summary.append({
                "method": m, "bits": b, "N_count": len(d), "complete": (m, b) not in timeouts,
                "t_median": st.median(ts), "t_min": min(ts), "t_max": max(ts),
                "linalg_share": st.median(x["t_linalg"] / x["t"] for x in d if x["t"] > 0),
                "B": int(B), "fb_size": int(st.median(x["fb"] for x in d)),
                "candidates": int(cand), "trial_divided": int(st.median(x["td"] for x in d)),
                "relations": int(rel), "rate": rel / cand,
                "us_per_cand": st.median(x["t_collect"] / x["cand"] * 1e6 for x in d), "avg_cand_bits": cbits,
                "u": u, "rho": dickman_rho(u),
            })
    with open(out / "summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader()
        for s in summary:
            w.writerow({k: (f"{v:.6g}" if isinstance(v, float) else v) for k, v in s.items()})

    md.append("## 1. 비트 수별 요약 (N마다 3회 중앙값 → N 5개의 중앙값, [최솟값, 최댓값])\n")
    md.append("| 방식 | 비트 | N 수 | 시간(초) | [최소, 최대] | 행렬 비중 | B | 인자 기저 | 후보 수 | 관계 수 | 성공률 | 후보 평균 비트 | ρ(u) 예측 | 후보당 μs |")
    md.append("|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|")
    for s in summary:
        md.append(f"| {LABEL[s['method']]} | {s['bits']} | {s['N_count']}{'' if s['complete'] else '*'} | "
                  f"{s['t_median']:.4g} | [{s['t_min']:.3g}, {s['t_max']:.3g}] | {s['linalg_share']*100:.1f}% | "
                  f"{s['B']} | {s['fb_size']} | {s['candidates']:,} | {s['relations']} | {s['rate']:.2e} | "
                  f"{s['avg_cand_bits']:.1f} | {s['rho']:.2e} | {s['us_per_cand']:.3g} |")
    md.append("\n\\* 제한 시간을 넘은 N이 있어 일부만 집계한 크기\n")

    # 제한 시간 안 최대 비트
    md.append("## 2. 제한 시간 안에 N 5개를 모두 푼 최대 비트 수 (제한은 관계 모으기 단계에 600초. 행렬 단계까지 합친 전체 시간은 600초를 조금 넘을 수 있다)\n")
    md.append("| 방식 | 최대 비트 | 자릿수 |")
    md.append("|---|---:|---:|")
    for m in ORDER:
        full = [s for s in summary if s["method"] == m and s["complete"] and s["N_count"] >= 5]
        if full:
            bb = max(s["bits"] for s in full)
            md.append(f"| {LABEL[m]} | {bb} | 약 {round(bb * math.log10(2))} |")

    # 2) L(n) 기울기
    md.append(f"\n## 3. 커지는 속도: ln(시간) = c·√(ln N · ln ln N) + 상수 ({a.min_fit_bits}비트 이상, N별 중앙값으로 최소제곱)\n")
    md.append("| 방식 | 추정 c | 이론 c | R² | 점 수 |")
    md.append("|---|---:|---:|---:|---:|")
    fits = {}
    for m in ORDER:
        xs, ys = [], []
        for (mm, b), d in per_n.items():
            if mm != m or b < a.min_fit_bits:
                continue
            for x in d:
                xs.append(lx(x["n"]))
                ys.append(math.log(x["t"]))
        if len(set(xs)) >= 2:
            a0, c, r2 = linfit(xs, ys)
            fits[m] = (a0, c, r2, min(xs), max(xs))
            md.append(f"| {LABEL[m]} | {c:.2f} | {THEORY_C[m]:.2f} | {r2:.3f} | {len(xs)} |")
    with open(out / "fit.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["method", "intercept", "c", "r2", "theory_c"])
        for m, (a0, c, r2, _, _) in fits.items():
            w.writerow([m, f"{a0:.4f}", f"{c:.4f}", f"{r2:.4f}", f"{THEORY_C[m]:.4f}"])

    # 그래프
    def ser(key, lo=None, hi=None, f=lambda s: s):
        res = []
        for i, m in enumerate(ORDER):
            pts = []
            for s in summary:
                if s["method"] == m:
                    if lo:
                        pts.append((s["bits"], f(s)[key], f(s)[lo], f(s)[hi]))
                    else:
                        pts.append((s["bits"], f(s)[key]))
            if pts:
                res.append({"name": LABEL[m], "points": pts, "style": i})
        return res

    line_chart(fig / "time.svg", ser("t_median", "t_min", "t_max"),
               "N의 크기에 따른 인수분해 시간", "N의 비트 수", "시간(초, 로그 축)", logy=True,
               note="점: N 5개의 중앙값, 세로선: 최솟값~최댓값")
    line_chart(fig / "rate.svg", ser("rate"), "뽑기 성공률: 관계 수 ÷ 후보 수",
               "N의 비트 수", "성공률(로그 축)", logy=True,
               extra_lines=[{"name": f"{LABEL[m]} ρ(u) 예측", "style": i,
                             "points": [(s["bits"], s["rho"]) for s in summary if s["method"] == m]}
                            for i, m in enumerate(ORDER)])
    line_chart(fig / "cand_bits.svg", ser("avg_cand_bits"), "시험하는 값의 평균 크기",
               "N의 비트 수", "후보 값의 평균 비트 수",
               extra_lines=[{"name": "N/2 (√N 크기)", "style": 3,
                             "points": [(b, b / 2) for b in sorted({s['bits'] for s in summary})]}])
    line_chart(fig / "per_cand.svg", ser("us_per_cand"), "후보 하나를 확인하는 데 드는 시간",
               "N의 비트 수", "관계 모으기 시간 ÷ 후보 수 (μs, 로그 축)", logy=True)
    line_chart(fig / "linalg_share.svg", ser("linalg_share", f=lambda s: {**s, "linalg_share": s["linalg_share"] * 100}),
               "전체 시간 중 행렬 단계 비중", "N의 비트 수", "행렬 + gcd 시간 비중(%)")
    sfit = []
    extra = []
    for i, m in enumerate(ORDER):
        pts = [(lx(x["n"]), math.log(x["t"])) for (mm, b), d in per_n.items() if mm == m for x in d]
        if pts:
            sfit.append({"name": LABEL[m], "points": sorted(pts), "style": i, "line": False})
        if m in fits:
            a0, c, r2, x0, x1 = fits[m]
            extra.append({"name": f"{LABEL[m]} 직선 c={c:.2f}", "style": i,
                          "points": [(x0, a0 + c * x0), (x1, a0 + c * x1)]})
    line_chart(fig / "Lfit.svg", sfit, "ln(시간) 대 √(ln N · ln ln N): 기울기가 c",
               "√(ln N · ln ln N)", "ln(시간[초])", extra_lines=extra)

    # 3) B 실험
    brows = [r for p in sorted(glob.glob(a.bound)) for r in load(p)]
    if brows:
        md.append("\n## 4. 인자 기저 한계 B 실험: B = 배율 × L(N)^(1/2), N 3개 중앙값(초). 굵게 = 가장 빠름, - = 120초 초과\n")
        groups = defaultdict(lambda: defaultdict(list))
        for r in brows:
            t = float(r["t_total"]) if r["status"] == "ok" else math.inf
            groups[(r["method"], int(r["bits"]))][float(r["scale"])].append(t)
        scales = sorted({float(r["scale"]) for r in brows})
        md.append("| 방식 | 비트 | " + " | ".join(f"×{s:g}" for s in scales) + " |")
        md.append("|---|---:|" + "---:|" * len(scales))
        bser = defaultdict(list)
        for (m, b), g in sorted(groups.items(), key=lambda kv: (ORDER.index(kv[0][0]), kv[0][1])):
            meds = {s: st.median(g[s]) for s in scales if s in g}
            best = min(meds, key=meds.get)
            cells = []
            for s in scales:
                v = meds.get(s)
                if v is None:
                    cells.append("")
                elif math.isinf(v):
                    cells.append("-")
                else:
                    cells.append(f"**{v:.3g}**" if s == best else f"{v:.3g}")
            md.append(f"| {LABEL[m]} | {b} | " + " | ".join(cells) + " |")
            pts = [(math.log2(s), v) for s, v in sorted(meds.items()) if not math.isinf(v)]
            if pts:
                bser[m].append({"name": f"{b}비트", "points": pts, "style": len(bser[m])})
        for m, sr in bser.items():
            line_chart(fig / f"bound_{m}.svg", sr, f"인자 기저 한계 B에 따른 시간: {LABEL[m]}",
                       "log2(배율)   (B = 배율 × L(N)^(1/2))", "시간(초, 로그 축)", logy=True, width=560)

    (out / "summary.md").write_text("\n".join(md) + "\n", encoding="utf-8")
    print("\n".join(md))


if __name__ == "__main__":
    main()
