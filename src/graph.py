"""The perf graph of README.md: time to show rank 0 at one prime, from results/bench.json, to docs/perf.svg.

usage: python3 src/graph.py
"""

import json
import math
import os

from data_graphs import (INK, SERIES, SHAPES, Svg, axes, better_hint, callout, caption, footnote,
                         host_specs, legend, marker)

SUP = str.maketrans("0123456789", "⁰¹²³⁴⁵⁶⁷⁸⁹")
ROOT = os.path.join(os.path.dirname(__file__), "..")
YLO, YHI = 1e-6, 1e4
NAMES = ["the law", "descent by local conditions (selmer.py)", "Simon's 2-descent (ell.gp)", "L-series sum"]
COLORS = [SERIES[0], SERIES[1], SERIES[2], SERIES[-1]]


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
            2: "100 s", 3: "17 min", 4: "2.8 h", 5: "28 h", 6: "12 days"}.get(round(e), f"10^{e:g} s")


def status(r):
    """how Simon's run ended: done, stopped at the cap, or failed with a PARI error"""
    s = r["simon_rank"]
    return "stopped" if s is None else "done" if isinstance(s, int) else "failed"


def fit(rows):
    """the L-series time as c·√p, c from the largest p measured; a lower bound, as each term grows dearer with p"""
    top = max((r for r in rows if "lseries" in r), key=lambda r: r["digits"])
    c = top["lseries"] / math.sqrt(int(top["p"]))
    return {r["digits"]: c * math.sqrt(int(r["p"])) for r in rows}, top["digits"]


def panel(svg, x, y, w, h, rows, cap, title, sub, lawname):
    top = caption(svg, x - 52, y, title, sub)
    xm, ylin = axes(svg, x, top, w, h, (3, 120, "log"), (math.log10(YLO), math.log10(YHI)), "digits of p",
                    "time to show rank 0", xfmt=lambda v: f"{v:g}", yfmt=yfmt)

    def ym(t):
        return ylin(math.log10(t))
    better_hint(svg, x, top, w, h, where="right", label="faster", reverse=True)

    def clip(t):
        return min(max(t, YLO), YHI)

    series = [[(r["digits"], r["law"]) for r in rows],
              [(r["digits"], r["descent"]) for r in rows],
              [(r["digits"], r["simon"], status(r)) for r in rows],
              [(r["digits"], r["lseries"]) for r in rows if "lseries" in r]]
    for k, pts in enumerate(series):
        path = " ".join(f"{'M' if i == 0 else 'L'}{xm(pt[0]):.1f} {ym(clip(pt[1])):.1f}" for i, pt in enumerate(pts))
        svg.add(f'<path d="{path}" fill="none" stroke="{COLORS[k]}" stroke-width="2"/>')
    # the L-series beyond the largest p measured, as √p
    ext_t, lmax = fit(rows)
    ext = [(D, t) for D, t in sorted(ext_t.items()) if D >= lmax]
    keep = []
    for D, t in ext:
        keep.append((D, t))
        if t > YHI:
            break
    if len(keep) > 1:
        (d0, t0), (d1, t1) = keep[-2], keep[-1]
        if t1 > YHI:                                                     # stop the dashed line at the top edge
            f = (math.log10(YHI) - math.log10(t0)) / (math.log10(t1) - math.log10(t0))
            d1 = 10 ** (math.log10(d0) + f * (math.log10(d1) - math.log10(d0)))
            keep[-1] = (d1, YHI)
        path = " ".join(f"{'M' if i == 0 else 'L'}{xm(D):.1f} {ym(t):.1f}" for i, (D, t) in enumerate(keep))
        svg.add(f'<path d="{path}" fill="none" stroke="{COLORS[3]}" stroke-width="2" stroke-dasharray="5 4"/>')
    for k, pts in enumerate(series):
        for pt in pts:
            how = pt[2] if k == 2 else "done"
            shape = {"done": SHAPES[0], "stopped": SHAPES[3], "failed": SHAPES[4]}[how]
            what = {"done": secs(pt[1]), "stopped": f"stopped at {secs(pt[1])}",
                    "failed": f"PARI stack overflow after {secs(pt[1])}"}[how]
            marker(svg, shape, xm(pt[0]), ym(clip(pt[1])), COLORS[k], f"{NAMES[k] if k else lawname}, "
                   f"{pt[0]} digits: {what}")
    big = max(rows, key=lambda r: r["digits"])
    callout(svg, xm(big["digits"]), ym(clip(big["law"])), f"{lawname}: {secs(big['law'])}", dx=-26, dy=30)
    stop = [r for r in rows if status(r) == "stopped"]
    if stop:
        first = min(stop, key=lambda r: r["digits"])
        callout(svg, xm(first["digits"]), ym(clip(first["simon"])), f"Simon stopped at {secs(cap)} from "
                f"{first['digits']} digits", dx=28, dy=-26)
    big_fit = ext_t[big["digits"]]
    svg.text(x + 8, top + h - 8, f"L-series, dashed beyond {lmax} digits as √p, a lower bound: {secs(big_fit)} at "
             f"{big['digits']} digits", size=10, fill=INK)
    return top + h + 44


def main():
    data = json.load(open(os.path.join(ROOT, "results", "bench.json")))
    rows, cap = data["rows"], data["cap"]
    W = 760
    svg = Svg(W)
    legend(svg, W - 16, 22, [("the law", COLORS[0]), ("descent, local conditions", COLORS[1]),
                             ("Simon's descent", COLORS[2]), ("L-series", COLORS[3])])
    y = panel(svg, 92, 40, W - 150, 230, [r for r in rows if r["d"] == 11], cap,
              "d = 11: f with three roots, spin = ν₁₁",
              "law (65): one generator of a prime of L over p and one Legendre symbol; ▲ Simon stopped at the cap",
              "(65)")
    y = panel(svg, 92, y + 10, W - 150, 230, [r for r in rows if r["d"] == 43], cap,
              "d = 43: g with no root", "law (64): a root count of x⁴ − 2x − 1 mod p; ▲ Simon stopped at the cap, "
              "+ failed", "(64)")
    h = footnote(svg, ["src/bench.py", "PARI 2.19.1", "Simon's ell.gp of 06/04/2011"],
                 host_specs(), [], y - 10, repo_url="https://github.com/nmoinvaz/cm-twists-mod-8")
    out = os.path.join(ROOT, "docs", "perf.svg")
    open(out, "w").write(svg.finish(h))
    print(f"{'d':>4} {'digits':>6} {'law':>10} {'descent':>10} {'Simon':>16} {'L-series':>18}")
    ext = {d: fit([r for r in rows if r["d"] == d])[0] for d in {r["d"] for r in rows}}
    for r in rows:
        simon = {"done": "", "stopped": "stopped ", "failed": "failed "}[status(r)] + secs(r["simon"])
        ls = secs(r["lseries"]) if "lseries" in r else secs(ext[r["d"]][r["digits"]]) + " (≥, extr.)"
        print(f"{r['d']:>4} {r['digits']:>6} {secs(r['law']):>10} {secs(r['descent']):>10} {simon:>16} {ls:>18}")


if __name__ == "__main__":
    main()
