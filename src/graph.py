"""The perf graph of README.md: time to show rank 0 at one prime, from results/bench.json, to docs/perf.svg.

usage: python3 src/graph.py
"""

import json
import math
import os

from data_graphs import (INK, INK_SOFT, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote,
                         host_specs, marker, text_width)

SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
ROOT = os.path.join(os.path.dirname(__file__), "..")
YLO, YHI = 10 ** -6.5, 10 ** 3.5                                       # ten decades, so ticks fall every second one
# methods, ours first
LAW, DESCENT, SIMON, LSERIES = range(4)
NAMES = ["the law", "2-descent by local conditions", "Simon's 2-descent", "L-series sum"]
OURS = {LAW, DESCENT}
COLORS = [SERIES[0], SERIES[1], SERIES[2], SERIES[-1]]
PY, C = SHAPES[0], SHAPES[1]                                            # circle: Python or GP, square: C


def secs(t):
    if t < 1e-3:
        return f"{t * 1e6:.0f} µs"
    if t < 1:
        return f"{t * 1e3:.1f} ms"
    if t < 120:
        return f"{t:.1f} s"
    if t < 7200:
        return f"{t / 60:.0f} min"
    return "10" + str(round(math.log10(t))).translate(SUP) + " s"


def yfmt(e):
    """a tick at 10^e seconds"""
    return {-6: "1 µs", -5: "10 µs", -4: "100 µs", -3: "1 ms", -2: "10 ms", -1: "100 ms", 0: "1 s", 1: "10 s",
            2: "100 s", 3: "17 min", 4: "2.8 h"}.get(round(e), f"10^{e:g} s")


def status(r):
    """how Simon's run ended: done, stopped at the cap, or failed with a PARI error"""
    s = r["simon_rank"]
    return "stopped" if s is None else "done" if isinstance(s, int) else "failed"


def fit(rows, key):
    """the L-series time as c·√p, c from the largest p measured; a lower bound, as each term grows dearer with p"""
    top = max((r for r in rows if key in r), key=lambda r: r["digits"])
    c = top[key] / math.sqrt(int(top["p"]))
    return {r["digits"]: c * math.sqrt(int(r["p"])) for r in rows}, top["digits"]


def series(rows):
    """(method, shape, label, [(digits, seconds, how)]) for each line, ours first"""
    out = [(LAW, C, "ours: the law in C", [(r["digits"], r["law_c"], "done") for r in rows]),
           (LAW, PY, "ours: the law in Python", [(r["digits"], r["law"], "done") for r in rows]),
           (DESCENT, PY, "ours: descent in Python", [(r["digits"], r["descent"], "done") for r in rows]),
           (SIMON, PY, "existing: Simon, GP script", [(r["digits"], r["simon"], status(r)) for r in rows])]
    if any("simon_c" in r for r in rows):
        out.append((SIMON, C, "existing: Simon in C", [(r["digits"], r["simon_c"], r["simon_c_how"])
                                                         for r in rows if "simon_c" in r]))
    out += [(LSERIES, C, "existing: L-series in C", [(r["digits"], r["lseries_c"], "done") for r in rows
                                                       if "lseries_c" in r]),
            (LSERIES, PY, "existing: L-series in Python", [(r["digits"], r["lseries"], "done") for r in rows
                                                             if "lseries" in r])]
    return out


def spread(ys, gap=12):
    """label heights near ys, at least gap apart, in the same order"""
    order = sorted(range(len(ys)), key=lambda i: ys[i])
    out = list(ys)
    for a, b in zip(order, order[1:]):
        out[b] = max(out[b], out[a] + gap)
    return out


def free_spot(px, py, label, size, boxes, points):
    """a place for label near (px, py) whose box meets no box and no point: (x, y, anchor)"""
    tw = text_width(label, size)
    for dx, dy, anchor in ((-9, -7, "end"), (-9, 4, "end"), (9, 16, "start"), (9, 4, "start"), (9, -7, "start"),
                           (-9, 16, "end"), (9, 28, "start"), (-9, 28, "end"), (9, -18, "start"), (-9, -18, "end")):
        x0 = px + dx - (tw if anchor == "end" else 0)
        box = (x0 - 2, py + dy - size - 1, x0 + tw + 2, py + dy + 3)
        if any(box[0] < b[2] and b[0] < box[2] and box[1] < b[3] and b[1] < box[3] for b in boxes):
            continue
        if any(box[0] <= qx <= box[2] and box[1] <= qy <= box[3] for qx, qy in points):
            continue
        boxes.append(box)
        return px + dx, py + dy, anchor
    return px - 9, py - 7, "end"


def panel(svg, x, y, w, h, rows, cap, title, sub, lawname):
    ext_t, cmax = fit(rows, "lseries_c")
    big = max(rows, key=lambda r: r["digits"])
    sub += (f"; the L-series in C dashed beyond {cmax} digits as √p, a lower bound: {secs(ext_t[big['digits']])} "
            f"at {big['digits']} digits")
    top = caption(svg, x - 52, y, title, sub)
    xm, ylin = axes(svg, x, top, w, h, (3, 120, "log"), (math.log10(YLO), math.log10(YHI)), "digits of p",
                    "time to show rank 0", xfmt=lambda v: f"{v:g}", yfmt=yfmt)

    def ym(t):
        return ylin(math.log10(min(max(t, YLO), YHI)))

    lines = series(rows)
    for m, shape, _, pts in lines:
        path = " ".join(f"{'M' if i == 0 else 'L'}{xm(D):.1f} {ym(t):.1f}" for i, (D, t, _) in enumerate(pts))
        dash = "" if shape == C else ' stroke-dasharray="1 3" stroke-linecap="round"'
        svg.add(f'<path d="{path}" fill="none" stroke="{COLORS[m]}" stroke-width="2"{dash}/>')
    # the C L-series beyond the largest p measured, as √p
    keep = [(D, t) for D, t in sorted(ext_t.items()) if D >= cmax]
    for i, (D, t) in enumerate(keep):
        if t > YHI and i:                                                # stop the dashed line at the top edge
            d0, t0 = keep[i - 1]
            f = (math.log10(YHI) - math.log10(t0)) / (math.log10(t) - math.log10(t0))
            keep = keep[:i] + [(10 ** (math.log10(d0) + f * (math.log10(D) - math.log10(d0))), YHI)]
            break
    path = " ".join(f"{'M' if i == 0 else 'L'}{xm(D):.1f} {ym(t):.1f}" for i, (D, t) in enumerate(keep))
    svg.add(f'<path d="{path}" fill="none" stroke="{COLORS[LSERIES]}" stroke-width="1.5" stroke-dasharray="5 4"/>')
    for m, shape, label, pts in lines:
        for D, t, how in pts:
            mk = {"done": shape, "stopped": SHAPES[3], "failed": SHAPES[4]}[how]
            what = {"done": secs(t), "stopped": f"stopped at {secs(t)}",
                    "failed": f"PARI stack overflow after {secs(t)}"}
            marker(svg, mk, xm(D), ym(t), COLORS[m], f"{label}, {D} digits: {what[how]}")
    callout(svg, xm(big["digits"]), ym(big["law_c"]), f"ours, {lawname} in C: {secs(big['law_c'])}", dx=-30, dy=34)
    stop = [r for r in rows if status(r) == "stopped"]
    if stop:
        first = min(stop, key=lambda r: r["digits"])
        callout(svg, xm(first["digits"]), ym(first["simon"]), f"existing, Simon: stopped at {secs(cap)} from "
                f"{first['digits']} digits", dx=24, dy=-20)
    # direct labels: in the right margin for lines that reach the largest p, else beside their last point
    last = max(r["digits"] for r in rows)
    ends = [(m, label, pts[-1]) for m, _, label, pts in lines if pts[-1][0] == last]
    ys = spread([ym(t) + 4 for _, _, (D, t, _) in ends])
    for (m, label, (D, t, _)), ly in zip(ends, ys):
        svg.line(xm(D) + 8, ym(t), x + w + 6, ly - 4, COLORS[m])
        svg.text(x + w + 10, ly, label, size=10, fill=INK, weight="bold" if m in OURS else "normal")
    # obstacles for the labels beside a line's end: every marker, points along every line, the callout labels
    boxes = [(xm(D) - 7, ym(t) - 7, xm(D) + 7, ym(t) + 7) for _, _, _, pts in lines for D, t, _ in pts]
    points = []
    for _, _, _, pts in lines:
        for (D0, t0, _), (D1, t1, _) in zip(pts, pts[1:]):
            points += [(xm(D0) + (xm(D1) - xm(D0)) * k / 24, ym(t0) + (ym(t1) - ym(t0)) * k / 24) for k in range(25)]
    for k in range(25):
        points.append((xm(keep[0][0]) + (xm(keep[-1][0]) - xm(keep[0][0])) * k / 24,
                       ym(keep[0][1]) + (ym(keep[-1][1]) - ym(keep[0][1])) * k / 24))
    if stop:
        lab = f"existing, Simon: stopped at {secs(cap)} from {first['digits']} digits"
        cx, cy = xm(first["digits"]) + 28, ym(first["simon"]) - 16
        boxes.append((cx, cy - 12, cx + text_width(lab, 11) * 1.08, cy + 3))
    for m, _, label, pts in sorted(lines, key=lambda ln: -ln[3][-1][0]):
        D, t, _ = pts[-1]
        if D != last:
            lx, ly, anchor = free_spot(xm(D), ym(t), label, 10, boxes, points)
            svg.text(lx, ly, label, size=10, fill=INK, anchor=anchor, weight="bold" if m in OURS else "normal")
    better_hint(svg, x, top, w + 190, h, where="right", label="faster", reverse=True)
    return top + h + 44


def legend(svg, x, y):
    """two rows, ours and existing, then the key to the shapes"""
    for row, (head, ms) in enumerate((("ours", [LAW, DESCENT]), ("existing", [SIMON, LSERIES]))):
        yy = y + 16 * row
        svg.text(x, yy, head, size=11, fill=INK, weight="bold")
        lx = x + 62
        for m in ms:
            svg.add(f'<rect x="{lx:.1f}" y="{yy - 6:.1f}" width="14" height="3" fill="{COLORS[m]}"/>')
            svg.text(lx + 19, yy, NAMES[m], size=11, fill=INK)
            lx += 19 + len(NAMES[m]) * 6.4 + 22
    kx = x + 470
    for i, (shape, label) in enumerate(((PY, "Python or GP script, dotted"), (C, "C, solid"),
                                        (SHAPES[3], "stopped at the cap"), (SHAPES[4], "failed"))):
        yy = y + 16 * (i // 2)
        xx = kx + 190 * (i % 2)
        marker(svg, shape, xx, yy - 4, INK_SOFT, label)
        svg.text(xx + 10, yy, label, size=11, fill=INK)


def main():
    data = json.load(open(os.path.join(ROOT, "results", "bench.json")))
    rows, cap = data["rows"], data["cap"]
    W, PW = 960, 640
    svg = Svg(W)
    legend(svg, 40, 22)
    y = panel(svg, 92, 66, PW, 240, [r for r in rows if r["d"] == 11], cap, "d = 11: f with three roots, spin = ν₁₁",
              "law (65): one generator of a prime of L over p and one Legendre symbol", "(65)")
    y = panel(svg, 92, y + 10, PW, 240, [r for r in rows if r["d"] == 43], cap, "d = 43: g with no root",
              "law (64): a root count of x⁴ − 2x − 1 mod p", "(64)")
    h = footnote(svg, ["src/bench.py", "PARI 2.19.1", "Simon's ell.gp of 06/04/2011", f"median of {data['runs']} runs"],
                 host_specs(), [], y - 10, repo_url="https://github.com/nmoinvaz/cm-twists-mod-8")
    open(os.path.join(ROOT, "docs", "perf.svg"), "w").write(svg.finish(h))

    cols = [("law", "law"), ("law_c", "law in C"), ("descent", "descent"), ("simon", "Simon"),
            ("lseries", "L-series"), ("lseries_c", "L-series in C")]
    print(f"{'d':>4} {'digits':>6} " + " ".join(f"{name:>16}" for _, name in cols))
    ext = {d: fit([r for r in rows if r["d"] == d], "lseries_c")[0] for d in {r["d"] for r in rows}}
    for r in rows:
        cells = []
        for k, _ in cols:
            if k == "simon":
                cells.append({"done": "", "stopped": "stopped ", "failed": "failed "}[status(r)] + secs(r[k]))
            elif k in r:
                cells.append(secs(r[k]))
            elif k == "lseries_c":
                cells.append("≥ " + secs(ext[r["d"]][r["digits"]]))
            else:
                cells.append("")
        print(f"{r['d']:>4} {r['digits']:>6} " + " ".join(f"{c:>16}" for c in cells))


if __name__ == "__main__":
    main()
