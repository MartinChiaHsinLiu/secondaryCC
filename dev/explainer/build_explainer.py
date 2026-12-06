"""Assemble the Traditional Chinese explainer HTML from template + results.

Run from dev/explainer:  python3 -I build_explainer.py
Inputs : template.html, fig1_sim.json, nhanes_results.json,
         z_simulation.json, lipid_results.json (optional)
Output : secondaryCC_explainer_zh-TW.html
"""
import datetime
import json
import os

import svgkit as sk
from svgkit import esc

HERE = os.path.dirname(os.path.abspath(__file__))

SVG_CSS = """
svg .grid { stroke: var(--grid); }
svg .axis { stroke: var(--axis); }
svg .ln-ref { stroke: var(--text-primary); }
svg .mk-acc { fill: var(--series-1); }
svg .mk-acc-ln { stroke: var(--series-1); }
svg .mk-mute { fill: var(--muted-mark); }
svg .mk-mute-ln { stroke: var(--muted-mark); }
svg .mk-s1 { fill: var(--series-1); }
svg .mk-s2 { fill: var(--series-2); }
svg .ln-s3 { stroke: var(--series-3); fill: none; }
svg .ln-pri { stroke: var(--text-primary); fill: none; }
svg .pop { fill: var(--pop-mark); }
svg .ring { stroke: var(--surface-1); stroke-width: 2; }
svg .hit { fill: transparent; }
svg .hitline { stroke: transparent; fill: none; }
svg .halo { paint-order: stroke; stroke: var(--surface-1); stroke-width: 4px; stroke-linejoin: round; }
svg g[data-tip]:hover .hit, svg g[data-tip]:focus .hit { fill: var(--grid); opacity: 0.45; }
svg g[data-tip]:hover .ln-s3, svg g[data-tip]:hover .ln-pri { stroke-width: 3; }
"""


def load(name):
    path = os.path.join(HERE, name)
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as f:
        return json.load(f)


def legend(items):
    """items: list of (kind, css colour var, label); kind dot or line."""
    spans = []
    for kind, var, label in items:
        cls = "key-dot" if kind == "dot" else "key-line"
        spans.append(f'<span><i class="{cls}" style="background:var({var})">'
                     f'</i>{esc(label)}</span>')
    return f'<div class="legend">{"".join(spans)}</div>'


# ---------------------------------------------------------------- figure 1
def fig1(sim):
    W, H = 800, 360
    pw, ph = 370, 270
    panels = [(20, "族群（隨機 600 人）"), (420, "病例對照樣本（病例 300、對照 300）")]
    sx_dom, sy_dom = (0, 1), (-1.5, 3.5)
    out = [sk.svg_open(W, H, "圖 1 選樣偏誤示意：族群與病例對照樣本的散佈圖與迴歸線")]
    fits = sim["fits"]
    for k, (x0, title) in enumerate(panels):
        top, left = 34, x0 + 34
        sx = sk.Scale(*sx_dom, left, left + pw - 40)
        sy = sk.Scale(*sy_dom, top + ph, top)
        out.append(sk.text(left, 18, title, cls="lab", weight=600, size=14))
        for t in [-1, 0, 1, 2, 3]:
            out.append(sk.line(left, sy(t), left + pw - 40, sy(t), "grid"))
            out.append(sk.text(left - 8, sy(t) + 4, sk.fmt_tick(t), anchor="end",
                               size=12))
        for t in [0, 0.5, 1]:
            out.append(sk.text(sx(t), top + ph + 18, sk.fmt_tick(t),
                               anchor="middle", size=12))
        out.append(sk.line(left, top + ph, left + pw - 40, top + ph, "axis"))
        out.append(sk.text(left + (pw - 40) / 2, top + ph + 36, "X",
                           anchor="middle", size=12))
        out.append(sk.text(left - 26, top + 10, "Y", anchor="middle", size=12))
        if k == 0:
            pts = [(p, "pop") for p in sim["pop"]]
        else:
            pts = ([(p, "mk-s1") for p in sim["controls"]] +
                   [(p, "mk-s2") for p in sim["cases"]])
        for (px, py), cls in pts:
            if sy_dom[0] <= py <= sy_dom[1]:
                out.append(f'<circle cx="{sx(px):.1f}" cy="{sy(py):.1f}" r="3" '
                           f'class="{cls}" fill-opacity="0.75"/>')
        lines = [("truth", "ln-pri", "族群迴歸線")]
        if k == 1:
            lines.append(("pooled", "ln-s3", "合併迴歸線"))
        for key, cls, name in lines:
            a, b = fits[key]
            y_at = [a + b * 0, a + b * 1]
            tip = f"{name}\n斜率 {sk.num(b, '.2f')}、截距 {sk.num(a, '.2f')}"
            out.append(f'<g data-tip="{esc(tip)}" tabindex="0">')
            out.append(f'<line x1="{sx(0):.1f}" y1="{sy(y_at[0]):.1f}" '
                       f'x2="{sx(1):.1f}" y2="{sy(y_at[1]):.1f}" class="hitline" '
                       f'stroke-width="14"/>')
            out.append(f'<line x1="{sx(0):.1f}" y1="{sy(y_at[0]):.1f}" '
                       f'x2="{sx(1):.1f}" y2="{sy(y_at[1]):.1f}" class="{cls}" '
                       f'stroke-width="2" stroke-linecap="round"/>')
            out.append('</g>')
            ylab = sy(y_at[1]) + (-8 if key == "pooled" else 16)
            out.append(sk.text(sx(1) - 2, ylab, f"{name} {b:.2f}", anchor="end",
                               cls="lab halo", size=12, weight=600))
    out.append('</svg>')
    leg = legend([("dot", "--pop-mark", "族群中的人"),
                  ("dot", "--series-1", "對照"),
                  ("dot", "--series-2", "病例"),
                  ("line", "--text-primary", "族群迴歸線（真值）"),
                  ("line", "--series-3", "病例＋對照合併的迴歸線")])
    rows = [["族群（全部 1,000,000 人）", "1,000,000", f"{fits['truth'][1]:.3f}",
             sk.num(fits['truth'][0], '.3f')],
            ["病例＋對照合併", "600", f"{fits['pooled'][1]:.3f}",
             f"{fits['pooled'][0]:.3f}"],
            ["只用對照", "300", f"{fits['controls'][1]:.3f}",
             f"{fits['controls'][0]:.3f}"],
            ["只用病例", "300", f"{fits['cases'][1]:.3f}",
             f"{fits['cases'][0]:.3f}"]]
    table = sk.table_html(["資料", "人數", "斜率", "截距"], rows, num_cols=(1, 2, 3))
    prev = sim["prevalence"] * 100
    cap = ("<strong>模擬資料示意，不是真實資料。</strong>族群：<i>X</i> ~ 均勻(0, 1)，"
           "<i>Y</i> = <i>X</i> + ε，ε ~ 常態(0, 0.5²)；疾病只取決於 <i>Y</i>："
           "logit pr(<i>D</i> = 1) = −8.2 + 3<i>Y</i>，盛行率 "
           f"{prev:.2f}%。病例組和對照組各自的斜率都接近 1（"
           f"{fits['cases'][1]:.2f}、{fits['controls'][1]:.2f}），"
           "但病例整體高出一截，而且 <i>X</i> 越大病例越多，合併後斜率被拉到 "
           f"{fits['pooled'][1]:.2f}。疾病這麼罕見時，只用對照組的斜率（"
           f"{fits['controls'][1]:.2f}）接近族群的 1。")
    return sk.figure("圖 1　病例超額抽樣如何扭曲 <i>Y</i> 對 <i>X</i> 的迴歸",
                     "\n".join(out), cap, table, leg)


# ---------------------------------------------------------------- figure 2
# Wei et al. (2013) Table 1, n1 = n0 = 500, theta_y = 0.50 (journal p. 195).
TABLE1_THETA05 = {
    "normal": {"All": (1.177, 0.114, 0.525, 0.641),
               "SPMLE": (0.994, 0.114, 0.898, 0.947),
               "Controls": (0.995, 0.154, 0.903, 0.957),
               "Robust": (0.989, 0.117, 0.904, 0.948)},
    "gamma": {"All": (1.297, 0.208, 0.587, 0.719),
              "SPMLE": (0.848, 0.205, 0.818, 0.884),
              "Controls": (0.986, 0.144, 0.906, 0.953),
              "Robust": (1.024, 0.147, 0.905, 0.957)},
}
METHOD_ZH = {"All": "合併分析（All）", "SPMLE": "SPMLE（假設常態）",
             "Controls": "只用對照組", "Robust": "本法（罕見疾病版）"}


def fig2():
    W = 800
    out = []
    order = ["All", "SPMLE", "Controls", "Robust"]
    heights = []
    parts = []
    for k, (err, title) in enumerate([("normal", "誤差為常態分配"),
                                      ("gamma", "誤差為 gamma 分配（右偏）")]):
        rows = []
        for m in order:
            mean, sd, c90, c95 = TABLE1_THETA05[err][m]
            tip = (f"{METHOD_ZH[m]}，{title}\n平均估計 {mean:.3f}（真值 1）\n"
                   f"標準差 {sd:.3f}\n95% 信賴區間涵蓋率 {c95 * 100:.1f}%")
            rows.append({"label": METHOD_ZH[m], "mid": mean,
                         "lo": mean - 1.96 * sd, "hi": mean + 1.96 * sd,
                         "accent": m == "Robust", "tip": tip})
        x0 = 0 if k == 0 else 470
        w = 470 if k == 0 else 330
        svg, h = sk.dot_whisker_panel(x0, 0, w, rows, title, (0.4, 1.8), 1.0,
                                      show_labels=(k == 0), label_w=150,
                                      xlab="β 的估計（真值 = 1）")
        parts.append(svg)
        heights.append(h)
    H = max(heights) + 4
    out.append(sk.svg_open(W, H, "圖 2 論文表 1：四種方法在 θy = 0.5 時的估計分布"))
    out.extend(parts)
    out.append("</svg>")
    trows = []
    for err, zh in [("normal", "常態"), ("gamma", "gamma")]:
        for m in order:
            mean, sd, c90, c95 = TABLE1_THETA05[err][m]
            trows.append([zh, METHOD_ZH[m], f"{mean:.3f}", f"{sd:.3f}",
                          f"{c90:.3f}", f"{c95:.3f}"])
    table = sk.table_html(["誤差", "方法", "平均", "標準差", "90% 涵蓋率",
                           "95% 涵蓋率"], trows, num_cols=(2, 3, 4, 5))
    cap = ("資料取自論文表 1（p.&nbsp;195）：每組 500 人、θ<sub>y</sub> = 0.5、"
           "1000 次模擬，真值 β = 1。點是 1000 次估計的平均，橫線是平均 ± 1.96 × 標準差"
           "（約 95% 的估計落在這個範圍）。本法（論文稱 Robust）與 SPMLE 都用罕見疾病近似。"
           "合併分析在兩種誤差下都偏；SPMLE 只在誤差真的是常態時正確。")
    return sk.figure("圖 2　論文模擬：誤差分配猜錯時，SPMLE 會偏，本法不會",
                     "\n".join(out), cap, table)


# ---------------------------------------------------------------- build
def main():
    with open(os.path.join(HERE, "template.html"), encoding="utf-8") as f:
        page = f.read()
    page = page.replace("svg text { font-family: inherit;",
                        SVG_CSS + "\nsvg text { font-family: inherit;")
    sim = load("fig1_sim.json")
    page = page.replace("{{FIG1}}", fig1(sim))
    page = page.replace("{{FIG2}}", fig2())
    import sections
    nh = load("nhanes_results.json")
    zs = load("z_simulation.json")
    lp = load("lipid_results.json")
    page = page.replace("{{NHANES}}", sections.nhanes(nh) if nh else
                        "<p>（NHANES 結果尚未產生）</p>")
    page = page.replace("{{LIPID}}", sections.lipid(lp) if lp else
                        "<p>（脂質體學資料尚未取得）</p>")
    page = page.replace("{{VALIDATION}}", sections.validation(zs))
    page = page.replace("{{CHECKLIST}}", sections.checklist())
    page = page.replace("{{DATA_REFS}}", sections.data_refs(lp))
    today = datetime.date.today().isoformat()
    page = page.replace("{{BUILD_DATE}}", today)
    page = page.replace("{{CHECK_DATE}}", today)
    out = os.path.join(HERE, "secondaryCC_explainer_zh-TW.html")
    with open(out, "w", encoding="utf-8") as f:
        f.write(page)
    left = [m for m in ("{{",) if m in page]
    print("wrote", out, "unfilled placeholders:", left)


if __name__ == "__main__":
    main()
