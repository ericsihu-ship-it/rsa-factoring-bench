"""표준 모듈만으로 꺾은선 그래프(SVG)를 그린다. 보고서용 정적 그림.

색: 파랑 · 주황 · 청록(색각 이상 검사를 통과한 순서). 색만으로 구분하지 않도록 계열마다
표식 모양과 선 모양도 다르게 하고, 선 끝에 이름을 직접 적는다.
"""

import math
from html import escape

COLORS = ["#257de0", "#f47230", "#00b894", "#6a4ce2"]
MARKERS = ["circle", "square", "triangle", "diamond"]
DASHES = ["", "6 4", "2 3", "8 3 2 3"]
TEXT, MUTED, GRID = "#191919", "#666666", "#e5e5e5"


def _nice_ticks(lo, hi, n=6):
    if hi <= lo:
        hi = lo + 1
    raw = (hi - lo) / n
    mag = 10 ** math.floor(math.log10(raw))
    step = min((m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw), default=10 * mag)
    start = math.floor(lo / step) * step
    ticks, t = [], start
    while True:
        ticks.append(round(t, 10))
        if t >= hi - 1e-9 * step:
            break
        t += step
    return ticks


def _fmt(v):
    if v == 0:
        return "0"
    if abs(v) >= 1e4 or abs(v) < 1e-3:
        e = int(math.floor(math.log10(abs(v))))
        m = v / 10 ** e
        return f"1e{e}" if abs(m - 1) < 1e-9 else f"{m:g}e{e}"
    return f"{v:g}"


def _marker(kind, x, y, color):
    r = 4.5
    if kind == "circle":
        return f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{r}" fill="{color}" stroke="#fff" stroke-width="1.5"/>'
    if kind == "square":
        return f'<rect x="{x-r:.1f}" y="{y-r:.1f}" width="{2*r}" height="{2*r}" fill="{color}" stroke="#fff" stroke-width="1.5"/>'
    if kind == "triangle":
        pts = f"{x:.1f},{y-r-1:.1f} {x-r-1:.1f},{y+r:.1f} {x+r+1:.1f},{y+r:.1f}"
        return f'<polygon points="{pts}" fill="{color}" stroke="#fff" stroke-width="1.5"/>'
    pts = f"{x:.1f},{y-r-1:.1f} {x+r+1:.1f},{y:.1f} {x:.1f},{y+r+1:.1f} {x-r-1:.1f},{y:.1f}"
    return f'<polygon points="{pts}" fill="{color}" stroke="#fff" stroke-width="1.5"/>'


def line_chart(path, series, title, xlabel, ylabel, logy=False, width=720, height=440,
               extra_lines=None, note=None):
    """series: [{"name", "points": [(x, y, ylo, yhi) 또는 (x, y)], "style": 색 번호(선택)}]
    extra_lines: [{"name", "points": [(x, y)], "style": 색 번호}] 점선으로 그리는 보조선(예: 이론값).
    logy=True면 y축을 10의 거듭제곱 눈금 로그 축으로 그린다."""
    extra_lines = extra_lines or []
    nleg = len(series) + len(extra_lines)
    per_row = max(1, (width - 100) // 190)
    leg_rows = (nleg + per_row - 1) // per_row
    height += 22 * leg_rows
    L_, R_, T_, B_ = 78, 110, 48, 62 + 22 * leg_rows
    pw, ph = width - L_ - R_, height - T_ - B_
    allp = [p for s in series + extra_lines for p in s["points"]]
    xs = [p[0] for p in allp]
    ys = []
    for p in allp:
        ys.append(p[1])
        if len(p) >= 4:
            ys += [p[2], p[3]]
    if logy:
        ys = [y for y in ys if y > 0]
    xlo, xhi = min(xs), max(xs)
    xt = _nice_ticks(xlo, xhi)
    xlo, xhi = min(xlo, xt[0]), max(xhi, xt[-1])
    if logy:
        ylo, yhi = math.floor(math.log10(min(ys))), math.ceil(math.log10(max(ys)))
        if ylo == yhi:
            yhi += 1
        yt = list(range(ylo, yhi + 1))
        fy = lambda v: T_ + ph - (math.log10(v) - ylo) / (yhi - ylo) * ph  # noqa: E731
    else:
        yt = _nice_ticks(min(0, min(ys)), max(ys))
        ylo, yhi = yt[0], yt[-1]
        fy = lambda v: T_ + ph - (v - ylo) / (yhi - ylo) * ph  # noqa: E731
    fx = lambda v: L_ + (v - xlo) / (xhi - xlo) * pw  # noqa: E731

    o = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
         f'viewBox="0 0 {width} {height}" font-family="Pretendard, \'Noto Sans KR\', sans-serif" font-size="12">',
         f'<rect width="{width}" height="{height}" fill="#ffffff"/>',
         f'<text x="{L_}" y="26" font-size="15" font-weight="600" fill="{TEXT}">{escape(title)}</text>']
    for t in yt:
        y = fy(10 ** t) if logy else fy(t)
        o.append(f'<line x1="{L_}" x2="{L_+pw}" y1="{y:.1f}" y2="{y:.1f}" stroke="{GRID}"/>')
        lab = _fmt(10 ** t) if logy else _fmt(t)
        o.append(f'<text x="{L_-8}" y="{y+4:.1f}" text-anchor="end" fill="{MUTED}">{lab}</text>')
    for t in xt:
        x = fx(t)
        o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{T_+ph}" y2="{T_+ph+4}" stroke="{MUTED}"/>')
        o.append(f'<text x="{x:.1f}" y="{T_+ph+18}" text-anchor="middle" fill="{MUTED}">{_fmt(t)}</text>')
    o.append(f'<line x1="{L_}" x2="{L_+pw}" y1="{T_+ph}" y2="{T_+ph}" stroke="{MUTED}"/>')
    o.append(f'<text x="{L_+pw/2}" y="{T_+ph+40}" text-anchor="middle" fill="{TEXT}">{escape(xlabel)}</text>')
    o.append(f'<text transform="translate(18,{T_+ph/2}) rotate(-90)" text-anchor="middle" fill="{TEXT}">{escape(ylabel)}</text>')

    labels = []
    for s in extra_lines:
        c = COLORS[s.get("style", 0) % len(COLORS)]
        pts = " ".join(f"{fx(p[0]):.1f},{fy(p[1]):.1f}" for p in s["points"] if not logy or p[1] > 0)
        o.append(f'<polyline points="{pts}" fill="none" stroke="{c}" stroke-width="1.5" stroke-dasharray="3 4" opacity="0.8"/>')
    for i, s in enumerate(series):
        k = s.get("style", i)
        c, m, d = COLORS[k % len(COLORS)], MARKERS[k % len(MARKERS)], DASHES[k % len(DASHES)]
        pts = [p for p in s["points"] if not logy or p[1] > 0]
        if not pts:
            continue
        for p in pts:
            if len(p) >= 4 and (not logy or p[2] > 0):
                x = fx(p[0])
                o.append(f'<line x1="{x:.1f}" x2="{x:.1f}" y1="{fy(p[2]):.1f}" y2="{fy(p[3]):.1f}" stroke="{c}" stroke-width="1.5" opacity="0.6"/>')
        poly = " ".join(f"{fx(p[0]):.1f},{fy(p[1]):.1f}" for p in pts)
        dash = f' stroke-dasharray="{d}"' if d else ""
        if s.get("line", True):
            o.append(f'<polyline points="{poly}" fill="none" stroke="{c}" stroke-width="2"{dash}/>')
        for p in pts:
            o.append(_marker(m, fx(p[0]), fy(p[1]), c))
        labels.append([fy(pts[-1][1]), fx(pts[-1][0]), s["name"], c, m])
    # 직접 이름표: 겹치지 않게 세로로 밀어낸다
    for lab in labels:
        lab[0] = min(lab[0], T_ + ph - 12)   # x축 눈금과 겹치지 않게
    labels.sort()
    for j in range(1, len(labels)):
        if labels[j][0] - labels[j - 1][0] < 16:
            labels[j][0] = labels[j - 1][0] + 16
    for y, x, name, c, m in labels:
        o.append(f'<text x="{x+10:.1f}" y="{y+4:.1f}" fill="{TEXT}">{escape(name)}</text>')
    # 범례(그림 아래, 가로로)
    items = []
    for i, s in enumerate(series):
        k = s.get("style", i)
        items.append(("m", k, s["name"]))
    for s in extra_lines:
        items.append(("l", s.get("style", 0), s["name"]))
    y0 = T_ + ph + 62
    for j, (kind, k, name) in enumerate(items):
        x = L_ + (j % per_row) * 190
        y = y0 + (j // per_row) * 22
        c = COLORS[k % len(COLORS)]
        if kind == "m":
            d = DASHES[k % len(DASHES)]
            dash = f' stroke-dasharray="{d}"' if d else ""
            o.append(f'<line x1="{x-10}" x2="{x+10}" y1="{y}" y2="{y}" stroke="{c}" stroke-width="2"{dash}/>')
            o.append(_marker(MARKERS[k % len(MARKERS)], x, y, c))
            o.append(f'<text x="{x+16}" y="{y+4}" fill="{TEXT}">{escape(name)}</text>')
        else:
            o.append(f'<line x1="{x-10}" x2="{x+10}" y1="{y}" y2="{y}" stroke="{c}" stroke-width="1.5" stroke-dasharray="3 4"/>')
            o.append(f'<text x="{x+16}" y="{y+4}" fill="{MUTED}">{escape(name)}</text>')
    if note:
        o.append(f'<text x="{L_}" y="{T_-8}" fill="{MUTED}" font-size="11">{escape(note)}</text>')
    o.append("</svg>")
    with open(path, "w", encoding="utf-8") as f:
        f.write("\n".join(o))
