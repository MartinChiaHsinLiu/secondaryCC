"""Section builders for the explainer (NHANES, lipidomics, validation, checklist)."""
import svgkit as sk
from svgkit import esc

METHODS = ["pooled", "controls", "ipw", "rare", "prevalence"]
METHOD_ZH = {"pooled": "合併分析", "controls": "只用對照組",
             "ipw": "IPW（依式 3 加權）", "rare": "secondaryCC 罕見疾病版",
             "prevalence": "secondaryCC 已知盛行率版"}
TERM_ZH = {"lc": "log BMI（中心化）", "lc2": "log BMI 平方",
           "female": "女性（相對於男性）", "Age": "年齡（每 10 歲）",
           "BMI": "BMI（每 1 kg/m²）"}
# display scale: age per 10 years
TERM_SCALE = {"Age": 10.0}


def pct(v, digits=1):
    return f"{v * 100:+.{digits}f}%".replace("-", "−")


def rows_by(summary):
    return {(r["method"], r["term"]): r for r in summary}


def mse(r):
    return (r["mean"] - r["truth"]) ** 2 + r["sd"] ** 2


def dot_fig(res, terms, title, caption, label):
    by = rows_by(res["summary"])
    parts, heights = [], []
    ncol = 2
    for k, term in enumerate(terms):
        s = TERM_SCALE.get(term, 1.0)
        truth = res["truth"][term] * s
        rows, lo_all, hi_all = [], [], []
        for m in METHODS:
            r = by[(m, term)]
            lo, hi, mid = r["q025"] * s, r["q975"] * s, r["mean"] * s
            lo_all.append(lo)
            hi_all.append(hi)
            tip = (f"{METHOD_ZH[m]}｜{TERM_ZH[term]}\n"
                   f"200 次估計平均 {sk.num(mid, '.4g')}（真值 {sk.num(truth, '.4g')}）\n"
                   f"相對偏誤 {pct(r['relBias'])}\n"
                   f"95% 信賴區間涵蓋率 {r['cover95'] * 100:.1f}%")
            rows.append({"label": METHOD_ZH[m], "mid": mid, "lo": lo, "hi": hi,
                         "accent": m == "prevalence", "tip": tip})
        span = max(hi_all) - min(lo_all)
        xlim = (min(lo_all) - 0.04 * span, max(hi_all) + 0.04 * span)
        col, row = k % ncol, k // ncol
        x0 = 0 if col == 0 else 470
        w = 470 if col == 0 else 330
        svg, h = sk.dot_whisker_panel(x0, 0, w, rows, TERM_ZH[term], xlim,
                                      truth, show_labels=(col == 0),
                                      label_w=180, row_h=26)
        parts.append((row, svg, h))
        heights.append(h)
    out, y = [], 0
    nrow = max(p[0] for p in parts) + 1
    row_h = [max(h for r, _, h in parts if r == i) for i in range(nrow)]
    offs = [sum(row_h[:i]) + 12 * i for i in range(nrow)]
    total = sum(row_h) + 12 * (nrow - 1)
    out.append(sk.svg_open(800, total, label))
    for r, svg, h in parts:
        out.append(f'<g transform="translate(0,{offs[r]})">{svg}</g>')
    out.append("</svg>")
    trows = []
    for term in terms:
        s = TERM_SCALE.get(term, 1.0)
        for m in METHODS:
            r = by[(m, term)]
            trows.append([TERM_ZH[term], METHOD_ZH[m], f"{r['truth'] * s:.4g}",
                          f"{r['mean'] * s:.4g}", pct(r["relBias"]),
                          f"{r['sd'] * s:.3g}", f"{r['meanSE'] * s:.3g}",
                          f"{r['cover95']:.3f}"])
    table = sk.table_html(["係數", "方法", "真值", "平均", "相對偏誤", "標準差",
                           "平均標準誤", "95% 涵蓋率"], trows,
                          num_cols=(2, 3, 4, 5, 6, 7))
    return sk.figure(title, "\n".join(out), caption, table)


def efficiency_fig(res, terms):
    by = rows_by(res["summary"])
    rows = []
    for term in terms:
        a, b = by[("ipw", term)], by[("prevalence", term)]
        eff = mse(a) / mse(b)
        tip = (f"{TERM_ZH[term]}\nIPW 均方誤差 ÷ secondaryCC 均方誤差 = {eff:.2f}\n"
               f"標準差：IPW {a['sd'] * TERM_SCALE.get(term, 1):.3g}，"
               f"secondaryCC {b['sd'] * TERM_SCALE.get(term, 1):.3g}")
        rows.append({"label": TERM_ZH[term], "value": eff, "tip": tip})
    hi = max(2.0, max(r["value"] for r in rows) * 1.1)
    svg, h = sk.hbar_panel(0, 0, 800, rows, (0, hi), label_w=190, ref=1.0,
                           value_fmt="{:.2f}×",
                           xlab="IPW 的均方誤差 ÷ secondaryCC 的均方誤差（> 1 表示 secondaryCC 較準）")
    svg = sk.svg_open(800, h, "圖 4 secondaryCC 相對於 IPW 的均方誤差效率") + svg + "</svg>"
    trows = []
    for term in terms:
        a, b = by[("ipw", term)], by[("prevalence", term)]
        s = TERM_SCALE.get(term, 1.0)
        trows.append([TERM_ZH[term], f"{a['sd'] * s:.3g}", f"{b['sd'] * s:.3g}",
                      f"{mse(a) / mse(b):.2f}"])
    table = sk.table_html(["係數", "IPW 標準差", "secondaryCC 標準差", "均方誤差效率"],
                          trows, num_cols=(1, 2, 3))
    cap = ("均方誤差 = 偏誤² + 變異數，由 200 次抽樣計算，已把 secondaryCC 的小偏誤算進去。"
           "兩者用到同一個盛行率；差別在 secondaryCC 另外用了疾病模型，以及「ε 與 X 獨立」這個比 IPW 更強的假設（IPW 只需要平均模型正確）。")
    return sk.figure("圖 4　同樣知道盛行率，secondaryCC 比單純加權（IPW）更精準",
                     svg, cap, table), rows


def coverage_table(res, terms):
    by = rows_by(res["summary"])
    head = "".join(f'<th class="num">{esc(TERM_ZH[t])}</th>' for t in terms)
    body = []
    for m in METHODS:
        cells = []
        for t in terms:
            c = by[(m, t)]["cover95"]
            flag = " ⚠ 偏低" if c < 0.90 else ""
            cells.append(f'<td class="num">{c * 100:.1f}%{flag}</td>')
        body.append(f"<tr><td>{esc(METHOD_ZH[m])}</td>{''.join(cells)}</tr>")
    return (f"<table><thead><tr><th>方法</th>{head}</tr></thead>"
            f"<tbody>{''.join(body)}</tbody></table>")


def nhanes(nh):
    q, lin = nh["quadratic"], nh["linear"]
    n, cases, prev = q["n"], q["cases"], q["prevalence"]
    byq = rows_by(q["summary"])
    terms = ["lc", "lc2", "female", "Age"]
    fig3 = dot_fig(
        q, terms,
        "圖 3　NHANES：200 次病例對照抽樣的估計分布（規格 B）",
        ("垂直線是在全部 " f"{n:,}" " 人中算出的真值；點是 200 次估計的平均，"
         "橫線涵蓋中間 95% 的估計（第 2.5 到 97.5 百分位）。"
         "年齡的係數放大成每 10 歲。強調色是 secondaryCC 已知盛行率版。"),
        "圖 3 NHANES 規格 B 中五種方法的估計分布")
    fig4, eff_rows = efficiency_fig(q, terms)
    effs = [r["value"] for r in eff_rows]
    byl = rows_by(lin["summary"])
    fig5 = dot_fig(
        lin, ["BMI", "Age"],
        "圖 5　模型設定不好時（規格 A）：secondaryCC 會偏，IPW 不會",
        ("規格 A 的次要迴歸把 BMI 當直線、疾病模型也沒有年齡平方。"
         "真值是全部 " f"{n:,}" " 人中同一個線性模型的最小平方係數。"),
        "圖 5 NHANES 規格 A 中五種方法的估計分布")
    p = lambda m, t: byq[(m, t)]
    l = lambda m, t: byl[(m, t)]
    html = f"""
<h3>9.1 設計：先有「真值」，再模擬病例對照研究</h3>
<p>要看一個方法有沒有把偏誤修正掉，必須知道真值；真實的病例對照研究沒有真值。所以這裡反過來做：把一個大型調查的全部受訪者當成「族群」，算出族群中的答案，再在裡面重複模擬研究者會做的病例對照抽樣，看各方法能不能找回這個答案。HDL 膽固醇是脂質，糖尿病患者的 HDL 偏低，情境很接近脂質體學研究。</p>
<ul>
<li><strong>資料</strong>：CRAN 套件 <code>NHANES</code>（2.1.4 版）的 <code>NHANESraw</code>，美國 NHANES 2009–2010 與 2011–2012 兩期的原始資料。取 20 歲以上、糖尿病狀態、HDL 與 BMI 都不缺的 {n:,} 人，其中 {cases:,} 人（{prev * 100:.1f}%）自述曾被醫師告知患有糖尿病。我們不使用調查權重，所以這個「族群」就是這 {n:,} 人，不代表美國人口。</li>
<li><strong>變數</strong>：<span class="var">Y</span> = log(HDL 膽固醇，mmol/L；套件變數 <code>DirectChol</code>）；<span class="var">D</span> = 糖尿病；<span class="var">X</span> = 中心化的 log BMI 與其平方、女性、年齡。</li>
<li><strong>真值</strong>：在全部 {n:,} 人中，log HDL 對 <span class="var">X</span> 的最小平方迴歸係數。</li>
<li><strong>抽樣</strong>：每次從糖尿病患者隨機抽 400 人當病例、從非糖尿病者抽 400 人當對照，共做 200 次（{q['failed']} 次失敗）。</li>
<li><strong>五種分析</strong>：(1) 合併分析：病例＋對照直接做最小平方法；(2) 只用對照組；(3) IPW：依式 (3) 加權（病例權重 π<sub>1</sub>/<span class="var">n</span><sub>1</sub>、對照 π<sub>0</sub>/<span class="var">n</span><sub>0</sub>）的最小平方法，標準誤用病例、對照分層的三明治估計；(4) secondaryCC 罕見疾病版；(5) secondaryCC 已知盛行率版（<code>prevalence = {prev:.4f}</code>）。</li>
<li><strong>secondaryCC 的疾病模型</strong>：logit pr(糖尿病) = θ<sub>0</sub> + θ<sub>y</sub>·log HDL + <span class="var">X</span> 的各項 + 年齡平方；年齡平方只進疾病模型（參數 <code>z</code>，見本文第 8 節）。</li>
</ul>
<p>疾病比例 {prev * 100:.1f}% 遠高於論文的「罕見」標準（1%），所以預期只用對照組和罕見疾病版都會有偏誤。</p>

<div class="callout note">
<div class="callout-title">在全族群上做的模型檢查（實務上做不到，這裡只是幫助解讀結果）</div>
<ul>
<li>疾病模型：再加入 (log HDL)²、女性×年齡、log BMI×年齡，概似比檢定 <i>p</i> = 0.43，沒有明顯缺漏。</li>
<li>年齡平方在給定 <span class="var">X</span> 後對 log HDL 的效應很小（係數 −0.0017，<i>R</i>² 只增加 0.0003），把它放在 <code>z</code> 的前提大致成立。</li>
<li>同質變異只是近似：殘差的絕對值隨年齡略為增加（從 20 到 80 歲約增加 0.022，殘差絕對值的平均約 0.2）。</li>
</ul>
</div>

<h3>9.2 結果（規格 B：log BMI 加平方項，疾病模型加年齡平方）</h3>
{fig3}
<p><strong>95% 信賴區間的實際涵蓋率</strong>（200 次中包含真值的比例；低於 90% 標示 ⚠）：</p>
{coverage_table(q, terms)}
<ul>
<li><strong>合併分析</strong>：年齡係數平均偏 {pct(p('pooled', 'Age')['relBias'], 0)}，涵蓋率只有 {p('pooled', 'Age')['cover95'] * 100:.1f}%；log BMI 平方項偏 {pct(p('pooled', 'lc2')['relBias'], 0)}。</li>
<li><strong>只用對照組</strong>：疾病不罕見，年齡係數偏 {pct(p('controls', 'Age')['relBias'], 0)}；而且只用一半的人，標準差是五種方法中最大的。</li>
<li><strong>secondaryCC 罕見疾病版</strong>：前提不成立，log BMI 係數偏 {pct(p('rare', 'lc')['relBias'], 1)}，涵蓋率 {p('rare', 'lc')['cover95'] * 100:.1f}%；年齡偏 {pct(p('rare', 'Age')['relBias'], 0)}。這正是論文第 7 節說的「疾病比例升高時會有偏誤」。</li>
<li><strong>IPW</strong>：四個係數的平均都接近真值（相對偏誤 {pct(min(p('ipw', t)['relBias'] for t in terms), 1)} 到 {pct(max(p('ipw', t)['relBias'] for t in terms), 1)}），涵蓋率 {min(p('ipw', t)['cover95'] for t in terms) * 100:.1f}%–{max(p('ipw', t)['cover95'] for t in terms) * 100:.1f}%。</li>
<li><strong>secondaryCC 已知盛行率版</strong>：涵蓋率 {min(p('prevalence', t)['cover95'] for t in terms) * 100:.1f}%–{max(p('prevalence', t)['cover95'] for t in terms) * 100:.1f}%；平均估計有小偏誤（年齡 {pct(p('prevalence', 'Age')['relBias'], 0)}、log BMI {pct(p('prevalence', 'lc')['relBias'], 1)}、女性 {pct(p('prevalence', 'female')['relBias'], 1)}），都不到單次研究標準差的 {max(abs(p('prevalence', t)['mean'] - p('prevalence', t)['truth']) / p('prevalence', t)['sd'] for t in terms):.2f} 倍。偏誤可能來自同質變異只是近似成立（見上方的模型檢查）：真實資料不會完全符合模型。</li>
</ul>
{fig4}
<p>把偏誤也算進去，secondaryCC 已知盛行率版的均方誤差仍比 IPW 小：效率 {min(effs):.2f} 到 {max(effs):.2f} 倍。差別在於 secondaryCC 多用了疾病模型與同質變異假設，這是它的效率來源，也是它的風險（見 9.3）。</p>

<h3>9.3 如果模型設定得不好（規格 A）</h3>
<p>規格 A 把 BMI 當成直線放進次要迴歸，疾病模型也沒有年齡平方；但在這個族群中，log HDL 與 BMI 的關係不是直線（規格 B 中 log BMI 的平方項明顯不為 0），糖尿病與年齡的關係也是曲線（疾病模型中年齡平方明顯不為 0）。此時：</p>
{fig5}
<ul>
<li>secondaryCC 已知盛行率版的 BMI 係數偏 {pct(l('prevalence', 'BMI')['relBias'], 1)}，涵蓋率掉到 {l('prevalence', 'BMI')['cover95'] * 100:.1f}%；年齡偏 {pct(l('prevalence', 'Age')['relBias'], 1)}。</li>
<li>IPW 的 BMI 與年齡係數分別偏 {pct(l('ipw', 'BMI')['relBias'], 1)} 與 {pct(l('ipw', 'Age')['relBias'], 1)}，涵蓋率 {l('ipw', 'BMI')['cover95'] * 100:.1f}% 與 {l('ipw', 'Age')['cover95'] * 100:.1f}%：IPW 估計的是族群中的最小平方係數，不論模型對不對都成立。</li>
</ul>

<div class="callout">
<div class="callout-title">實例一的結論</div>
<ol>
<li>病例對照樣本直接合併分析，在真實資料中也會產生明顯偏誤。</li>
<li>疾病不罕見（這裡 {prev * 100:.0f}%）時，只用對照組會偏而且最不精準，罕見疾病近似也會偏；已知盛行率就要用上。</li>
<li>模型大致合理時，secondaryCC 已知盛行率版的涵蓋率正常，而且比 IPW 精準；模型明顯設錯時它會偏，此時 IPW 比較安全。實務上可以兩者都做：結果一致時用較精準的 secondaryCC，不一致時回頭檢查模型。</li>
</ol>
</div>
"""
    return html


ABBREV = [("lysophosphatidylethanolamine", "LPE"),
          ("lysophosphatidylcholine", "LPC"),
          ("phosphatidylethanolamine", "PE"), ("phosphatidylcholine", "PC"),
          ("phosphatidylinositole", "PI"), ("phosphatidylinositol", "PI"),
          ("phosphatidylserine", "PS"), ("phosphatidylglycerol", "PG"),
          ("phosphatidic acid", "PA"), ("sphingomyelin", "SM"),
          ("triacylglycerol", "TG"), ("diacylglycerol", "DG"),
          ("cholesteryl", "CE"), ("fatty acid anion", "FA")]


def short_name(name):
    """Readable abbreviation of a deposited lipid annotation."""
    parts = []
    for alt in name.split(" / "):
        sub = []
        for piece in alt.split("|"):
            s = piece.strip()
            low = s.lower()
            for long, ab in ABBREV:
                if low.startswith(long):
                    s = ab + s[len(long):]
                    break
            sub.append(s)
        parts.append("|".join(sub))
    out = " / ".join(parts)
    return out if len(out) <= 34 else out[:32] + "…"


PROMIS_TERM = {"age": "年齡（每 10 歲）", "age2": "年齡平方", "female": "女性（相對於男性）"}


def lipid_scatter(p1, term, methods):
    rows = p1["perLipid"]
    truth = [r["truth." + term] for r in rows]
    vals = []
    for m in methods:
        vals.extend(r[f"{m}.est.{term}"] for r in rows)
    lo, hi = min(truth + vals), max(truth + vals)
    pad = 0.05 * (hi - lo)
    lim = (lo - pad, hi + pad)
    parts, W, ncol, ph = [], 800, 3, 250
    pw = W / ncol
    for i, m in enumerate(methods):
        pts = []
        for r in rows:
            e = r[f"{m}.est.{term}"]
            tip = (f"{short_name(r['name'])}\n{METHOD_ZH[m]}\n"
                   f"估計 {sk.num(e, '.3f')}，真值 {sk.num(r['truth.' + term], '.3f')}")
            pts.append((r["truth." + term], e, tip))
        parts.append(sk.scatter_panel(i % ncol * pw, i // ncol * ph, pw, ph,
                                      pts, METHOD_ZH[m], lim, lim,
                                      xlab="族群真值", ylab="這次研究的估計",
                                      show_y=(i % ncol == 0),
                                      accent=(m == "prevalence"), hline=None,
                                      diag=True))
    nrow = (len(methods) + ncol - 1) // ncol
    svg = (sk.svg_open(W, nrow * ph, "圖 6 一次病例對照研究中各方法對 365 種脂質的估計與族群真值")
           + "\n".join(parts) + "</svg>")
    return svg


def rmse(p1, m, term):
    rows = p1["perLipid"]
    return (sum((r[f"{m}.est.{term}"] - r["truth." + term]) ** 2 for r in rows)
            / len(rows)) ** 0.5


def se_ratio_fig(p1):
    rows = p1["perLipid"]
    comps = ["pooled", "controls", "ipw", "rare"]
    parts, heights = [], []
    for k, term in enumerate(["age", "female"]):
        prow = []
        for m in comps:
            r = sorted(x[f"{m}.se.{term}"] / x[f"prevalence.se.{term}"] for x in rows)
            q = lambda f: r[min(len(r) - 1, int(f * (len(r) - 1) + 0.5))]
            tip = (f"{METHOD_ZH[m]}｜{PROMIS_TERM[term]}\n標準誤 ÷ secondaryCC 標準誤\n"
                   f"中位數 {q(0.5):.2f}（第 10–90 百分位 {q(0.1):.2f}–{q(0.9):.2f}）")
            prow.append({"label": METHOD_ZH[m], "mid": q(0.5), "lo": q(0.1),
                         "hi": q(0.9), "accent": False, "tip": tip})
        x0 = 0 if k == 0 else 470
        w = 470 if k == 0 else 330
        svg, h = sk.dot_whisker_panel(x0, 0, w, prow, PROMIS_TERM[term], (0.85, 1.65),
                                      1.0, show_labels=(k == 0), label_w=180,
                                      row_h=26, xlab="標準誤比值（> 1 表示比 secondaryCC 不精準）")
        parts.append(svg)
        heights.append(h)
    svg = (sk.svg_open(800, max(heights) + 4, "圖 7 各方法標準誤相對於 secondaryCC 的比值")
           + "\n".join(parts) + "</svg>")
    trows = []
    for term in ["age", "age2", "female"]:
        for m in comps:
            r = sorted(x[f"{m}.se.{term}"] / x[f"prevalence.se.{term}"] for x in rows)
            q = lambda f: r[min(len(r) - 1, int(f * (len(r) - 1) + 0.5))]
            trows.append([PROMIS_TERM[term], METHOD_ZH[m], f"{q(0.1):.2f}",
                          f"{q(0.5):.2f}", f"{q(0.9):.2f}"])
    table = sk.table_html(["係數", "方法", "第 10 百分位", "中位數", "第 90 百分位"],
                          trows, num_cols=(2, 3, 4))
    return svg, table


def part2_fig(p2, term):
    lipids = p2["lipids"]
    parts = []
    for k, lp in enumerate(lipids):
        by = {(r["method"], r["term"]): r for r in lp["summary"]}
        s = 1.0
        truth = by[("prevalence", term)]["truth"]
        rows, lo_all, hi_all = [], [], []
        for m in METHODS:
            r = by[(m, term)]
            lo_all.append(r["q025"])
            hi_all.append(r["q975"])
            tip = (f"{short_name(lp['name'])}｜{METHOD_ZH[m]}\n"
                   f"{p2['draws']} 次估計平均 {sk.num(r['mean'], '.4f')}（真值 {sk.num(truth, '.4f')}）\n"
                   f"95% 信賴區間涵蓋率 {r['cover95'] * 100:.1f}%")
            rows.append({"label": METHOD_ZH[m], "mid": r["mean"], "lo": r["q025"],
                         "hi": r["q975"], "accent": m == "prevalence", "tip": tip})
        span = max(hi_all) - min(lo_all)
        xlim = (min(lo_all) - 0.04 * span, max(hi_all) + 0.04 * span)
        col, row = k % 2, k // 2
        x0 = 0 if col == 0 else 470
        w = 470 if col == 0 else 330
        ztxt = f"{short_name(lp['name'])}（與糖尿病 z = {sk.num(lp['zDisease'], '.1f')}）"
        svg, h = sk.dot_whisker_panel(x0, 0, w, rows, ztxt, xlim, truth,
                                      show_labels=(col == 0), label_w=180, row_h=26)
        parts.append((row, svg, h))
    nrow = max(r for r, _, _ in parts) + 1
    rh = [max(h for r, _, h in parts if r == i) for i in range(nrow)]
    offs = [sum(rh[:i]) + 12 * i for i in range(nrow)]
    out = [sk.svg_open(800, sum(rh) + 12 * (nrow - 1), "圖 8 四種脂質在重複抽樣下的估計分布")]
    for r, svg, h in parts:
        out.append(f'<g transform="translate(0,{offs[r]})">{svg}</g>')
    out.append("</svg>")
    return "\n".join(out)


def part2_table(p2):
    trows = []
    for lp in p2["lipids"]:
        for r in lp["summary"]:
            trows.append([short_name(lp["name"]), PROMIS_TERM[r["term"]],
                          METHOD_ZH[r["method"]], f"{sk.num(r['truth'], '.4f')}",
                          f"{sk.num(r['mean'], '.4f')}", f"{r['sd']:.4f}",
                          f"{r['meanSE']:.4f}", f"{r['cover95']:.3f}"])
    return sk.table_html(["脂質", "係數", "方法", "真值", "平均", "標準差", "平均標準誤",
                          "95% 涵蓋率"], trows, num_cols=(3, 4, 5, 6, 7))


def lipid(lp):
    return lipid_html(lp["part1"], lp.get("part2"))


def fmt_range(vals, spec=".1f", pct_=False):
    lo, hi = min(vals), max(vals)
    f = (lambda v: f"{v * 100:{spec}}%") if pct_ else (lambda v: sk.num(v, spec))
    return f(lo) if abs(hi - lo) < 1e-12 else f"{f(lo)} 至 {f(hi)}"


def lipid_table6(p1):
    trows = []
    for r in p1["perLipid"]:
        trows.append([short_name(r["name"]), sk.num(r["zDisease"], ".1f"),
                      sk.num(r["truth.female"], ".3f")] +
                     [sk.num(r[f"{m}.est.female"], ".3f") for m in METHODS])
    return sk.table_html(["脂質", "與糖尿病 z", "真值"] + [METHOD_ZH[m] for m in METHODS],
                         trows, num_cols=(1, 2, 3, 4, 5, 6, 7))


def lipid_html(p1, p2):
    n, cases, prev, nl = p1["n"], p1["cases"], p1["prevalence"], p1["lipids"]
    rf = {m: rmse(p1, m, "female") for m in METHODS}
    merr = [abs(sum(r[f"{m}.est.age"] - r["truth.age"] for r in p1["perLipid"]) / nl)
            for m in METHODS]
    assert all(sum(r[f"{m}.est.age"] - r["truth.age"] for r in p1["perLipid"]) < 0
               for m in METHODS)
    ra = {m: rmse(p1, m, "age") for m in METHODS}
    fig6 = sk.figure(
        "圖 6　一次研究能不能還原 " f"{nl}" " 種脂質的性別差異？",
        lipid_scatter(p1, "female", ["controls", "ipw", "prevalence"]),
        ("每個點是一種脂質。橫軸是全部 " f"{n:,}" " 人中算出的性別差異（女性減男性，log 尺度），"
         "縱軸是同一次病例對照研究（糖尿病 400 人、非糖尿病 400 人）的估計，對角線是 y = x；"
         "越靠近對角線越準。合併分析與罕見疾病版的結果和 secondaryCC 幾乎重疊，列在表格檢視。"),
        lipid_table6(p1))
    svg7, table7 = se_ratio_fig(p1)
    fig7 = sk.figure("圖 7　各方法的標準誤是 secondaryCC 的幾倍（" f"{nl}" " 種脂質）", svg7,
                     ("點是 " f"{nl}" " 種脂質的中位數，橫線是第 10 到 90 百分位。"
                      "比值大於 1 表示該方法的信賴區間比 secondaryCC 已知盛行率版寬。"), table7)
    head = f"""
<h3>10.1 資料與設計</h3>
<ul>
<li><strong>資料</strong>：MetaboLights MTBLS4461（Harshfield 等 2019，<i>J Proteome Res</i>）。PROMIS 是巴基斯坦 9 家醫院的首次急性心肌梗塞病例對照研究；這份脂質資料來自它的<strong>對照者</strong>（同醫院、沒有自述心血管病史、心電圖沒有舊梗塞），共 5,662 份非空腹血清，以直接注入高解析質譜（DIHRMS）測量正、負離子模式。</li>
<li><strong>前處理（資料提供者完成）</strong>：每個脂質訊號除以該人的總訊號，再取自然對數；偏離平均超過 10 個標準差的值設為缺值。</li>
<li><strong>「族群」</strong>：5,662 份樣本中，扣掉沒有糖尿病資料的 1,447 份與對不上樣本資訊的 3 份，剩下性別、年齡、糖尿病狀態與脂質資料都有的 {n:,} 人，其中 {cases:,} 人（{prev * 100:.1f}%）有糖尿病。</li>
<li><strong>脂質</strong>：在族群中缺值不超過 5% 的特徵，把同一個質譜峰的多個註解合併後共 {nl} 個（論文報告 360 種脂質；其中 91 個只有 m/z、沒有註解）。</li>
<li><strong>變數</strong>：<span class="var">Y</span> = 每個脂質；<span class="var">X</span> = 年齡（以 54 歲為中心，每 10 歲）、年齡平方、女性；<span class="var">D</span> = 糖尿病。許多脂質與年齡呈曲線關係，所以年齡平方放進次要迴歸；疾病模型自動包含同樣的 <span class="var">X</span>（糖尿病與年齡也呈曲線關係）。</li>
<li><strong>真值</strong>：{n:,} 人中每個脂質對 <span class="var">X</span> 的最小平方係數。</li>
<li><strong>病例對照樣本</strong>：每次隨機抽糖尿病 400 人、非糖尿病 400 人，五種分析同實例一，secondaryCC 逐脂質分析（與 <code>secondaryFitSE()</code> 相同）。</li>
</ul>
<div class="callout note">
<div class="callout-title">和實例一最大的差別</div>
在這個族群中糖尿病很常見（{prev * 100:.0f}%），1:1 抽樣後病例佔 50%，只比族群的 {prev * 100:.0f}% 多一些，所以病例只被<strong>輕度</strong>超額抽樣。依本文第 3 節的直覺，合併分析的偏誤應該不大；但只用對照組等於丟掉族群中 {prev * 100:.0f}% 的人，罕見疾病近似也完全不成立。
</div>

<h3>10.2 一次研究：{nl} 種脂質一起看</h3>
<p>實務上研究者只會做一次研究。下面用同一個病例對照樣本，對 {nl} 種脂質各做五種分析，和族群真值比較。</p>
{fig6}
<p>{nl} 種脂質的均方根誤差（女性係數）：secondaryCC 已知盛行率版 {rf['prevalence']:.3f}、合併分析 {rf['pooled']:.3f}、罕見疾病版 {rf['rare']:.3f}、IPW {rf['ipw']:.3f}、只用對照組 {rf['controls']:.3f}。年齡係數分別為 {ra['prevalence']:.3f}、{ra['pooled']:.3f}、{ra['rare']:.3f}、{ra['ipw']:.3f}、{ra['controls']:.3f}。只用對照組的誤差大了約 {min(rf['controls'] / rf['prevalence'], ra['controls'] / ra['prevalence']):.1f}–{max(rf['controls'] / rf['prevalence'], ra['controls'] / ra['prevalence']):.1f} 倍。</p>
{fig7}
<p>注意：同一次研究中所有脂質用的是同一批人，所以各脂質的誤差會一起偏向同一個方向（例如這次樣本中，五種方法的年齡係數在 {nl} 種脂質上平均都比真值低，幅度 {min(merr):.3f} 到 {max(merr):.3f}）。因此不能用「多少比例的脂質涵蓋真值」來評估信賴區間；涵蓋率要看下面的重複抽樣。</p>
"""
    return head + (lipid_part2_html(p2) if p2 else "<p>（重複抽樣結果尚未完成）</p>")


def coverage_table_p2(p2, terms):
    head = "".join(f'<th class="num">{esc(short_name(lp["name"]))}<br>{esc(PROMIS_TERM[tm])}</th>'
                   for lp in p2["lipids"] for tm in terms)
    body = []
    for m in METHODS:
        cells = []
        for lp in p2["lipids"]:
            by = {(r["method"], r["term"]): r for r in lp["summary"]}
            for tm in terms:
                c = by[(m, tm)]["cover95"]
                flag = " ⚠" if c < 0.90 else ""
                cells.append(f'<td class="num">{c * 100:.1f}%{flag}</td>')
        body.append(f"<tr><td>{esc(METHOD_ZH[m])}</td>{''.join(cells)}</tr>")
    return (f'<div style="overflow-x:auto"><table><thead><tr><th>方法</th>{head}</tr></thead>'
            f"<tbody>{''.join(body)}</tbody></table></div>")


def p2_stat(p2, m, tm, key):
    out = []
    for lp in p2["lipids"]:
        by = {(r["method"], r["term"]): r for r in lp["summary"]}
        out.append(by[(m, tm)][key])
    return out


def p2_bias_sd(p2, m, tm):
    out = []
    for lp in p2["lipids"]:
        by = {(r["method"], r["term"]): r for r in lp["summary"]}
        r = by[(m, tm)]
        out.append((r["mean"] - r["truth"]) / r["sd"])
    return out


def lipid_part2_html(p2, term="female"):
    names = "、".join(short_name(lp["name"]) for lp in p2["lipids"])
    fig8 = sk.figure(
        f"圖 8　重複 {p2['draws']} 次：四種與糖尿病最相關的脂質，{'女性係數' if term == 'female' else PROMIS_TERM[term]}",
        part2_fig(p2, term),
        ("垂直線是族群真值；點是各次估計的平均，橫線涵蓋中間 95% 的估計。z 是族群中脂質與糖尿病關聯的 Wald 統計量"
         "（調整年齡、年齡平方與性別），正值表示糖尿病者較高。"),
        part2_table(p2))
    rows = []
    for m in METHODS:
        bf, ba = p2_bias_sd(p2, m, "female"), p2_bias_sd(p2, m, "age")
        cf = p2_stat(p2, m, "female", "cover95") + p2_stat(p2, m, "age", "cover95")
        rows.append(f"<tr><td>{esc(METHOD_ZH[m])}</td>"
                    f"<td class=\"num\">{fmt_range(bf, '+.2f')}</td>"
                    f"<td class=\"num\">{fmt_range(ba, '+.2f')}</td>"
                    f"<td class=\"num\">{fmt_range(cf, '.1f', True)}</td></tr>")
    btable = ("<table><thead><tr><th>方法</th><th class=\"num\">女性係數：偏誤 ÷ 標準差</th>"
              "<th class=\"num\">年齡係數：偏誤 ÷ 標準差</th><th class=\"num\">涵蓋率（兩個係數）</th>"
              f"</tr></thead><tbody>{''.join(rows)}</tbody></table>")
    sd_ratio = [c / s for c, s in zip(
        p2_stat(p2, "controls", "female", "sd") + p2_stat(p2, "controls", "age", "sd"),
        p2_stat(p2, "prevalence", "female", "sd") + p2_stat(p2, "prevalence", "age", "sd"))]
    se_over = []
    for lp in p2["lipids"]:
        for r in lp["summary"]:
            if r["method"] == "prevalence":
                se_over.append(r["meanSE"] / r["sd"])
    return f"""
<h3>10.3 重複抽樣：與糖尿病最相關的四種脂質</h3>
<p>取族群中與糖尿病關聯最強的四種脂質（{esc(names)}；兩種糖尿病者較高、兩種較低），重複抽 {p2['draws']} 次病例對照樣本（{p2['failed']} 次失敗），看偏誤與 95% 信賴區間的涵蓋率。</p>
{fig8}
<p>四種脂質的範圍（偏誤以單次研究的標準差為單位，0 表示沒有偏誤）：</p>
{btable}
<ul>
<li><strong>只用對照組</strong>：女性係數的偏誤最大，達 0.4 到 0.8 個標準差；標準差也是 secondaryCC 的 {min(sd_ratio):.2f} 到 {max(sd_ratio):.2f} 倍。對照組少了族群中 38% 的人（糖尿病者），而這四種脂質正是糖尿病者與非糖尿病者差最多的。</li>
<li><strong>罕見疾病版</strong>：年齡係數偏了約 0.35 到 0.44 個標準差，因為 38% 遠不是罕見疾病。</li>
<li><strong>合併分析</strong>：偏誤不大，因為病例只被輕度超額抽樣。</li>
<li><strong>IPW</strong>：幾乎沒有偏誤，而且這裡加權很溫和（病例與對照的權重只差 1.6 倍），標準差和 secondaryCC 差不多。</li>
<li><strong>secondaryCC 已知盛行率版</strong>：涵蓋率正常；平均估計與合併分析幾乎相同，有一點小偏誤（最多約 0.3 個標準差）。和實例一一樣，這反映真實資料不會完全符合兩個模型（例如女性與男性的脂質差異可能在糖尿病者與非糖尿病者之間不同）；IPW 不需要這些模型，所以沒有這個偏誤。</li>
</ul>
<p><strong>95% 信賴區間涵蓋率</strong>（低於 90% 標示 ⚠）：</p>
{coverage_table_p2(p2, ["age", "female"])}
<p class="small">涵蓋率普遍略高於 95%，連最簡單的最小平方法也一樣：各方法的平均標準誤都比重複抽樣的實際標準差大（secondaryCC 已知盛行率版大 {fmt_range([v - 1 for v in se_over], '.0f', True)}）。可能原因之一是每次從有限的族群中抽出相當大的比例（病例約四分之一），估計值在重複抽樣之間的變異會比標準誤公式所假設的無限族群小。這是這種驗證設計的特性，所有方法都受到同樣影響。</p>

<h3>10.4 實例二的結論</h3>
<div class="callout">
<ol>
<li>疾病很常見、又是 1:1 抽樣時，病例只被輕度超額抽樣，合併分析的偏誤本來就小；這時 secondaryCC 的精準度與合併分析相當，只比 IPW 好一點。</li>
<li>只用對照組在這種情況下最不可靠：偏誤最大，標準差是 secondaryCC 的 {min(sd_ratio):.1f} 到 {max(sd_ratio):.1f} 倍。罕見疾病近似也不能用。</li>
<li>secondaryCC 已知盛行率版在 {sum(1 for _ in p2['lipids'])} 種脂質、兩個係數上的涵蓋率都正常，可以放心當作預設分析；它的優勢在實例一那種疾病比例較低、病例被大量超額抽樣的情況才明顯。</li>
</ol>
</div>
"""


def validation(zs):
    zrows = ""
    if zs:
        zr = {r["method"]: r for r in zs["summary"]}
        zh = {"withZ": "secondaryCC，疾病模型含 z", "noZ": "secondaryCC，疾病模型漏掉 z",
              "pooled": "合併分析"}
        trs = []
        for m in ["withZ", "noZ", "pooled"]:
            r = zr[m]
            trs.append([zh[m], f"{r['mean']:.3f}", sk.num(r["bias"], "+.3f"),
                        f"{r['mcse']:.3f}", f"{r['sd']:.3f}", f"{r['meanSE']:.3f}",
                        f"{r['cover95']:.3f}"])
        zrows = sk.table_html(["方法", "平均（真值 1）", "偏誤", "蒙地卡羅標準誤",
                               "標準差", "平均標準誤", "95% 涵蓋率"], trs,
                              num_cols=(1, 2, 3, 4, 5, 6))
        zrows = (f"<p><strong>z 參數（套件延伸）的模擬檢查</strong>：族群 100 萬人，"
                 f"<i>Y</i> = <i>X</i> + ε（ε ~ 常態），<i>Z</i> = 0.8<i>X</i> + 常態誤差，"
                 f"logit pr(<i>D</i> = 1) = −4 + <i>X</i> + 0.5<i>Y</i> + <i>Z</i>，"
                 f"疾病比例 {zs['prevalence'] * 100:.1f}%；每組 400 人，抽 {zs['draws']} 次"
                 f"（{zs['failed']} 次失敗），都用已知盛行率版。</p>{zrows}"
                 f"<p>疾病模型含 z 時沒有偏誤（{sk.num(zr['withZ']['bias'], '.3f')}，"
                 f"蒙地卡羅標準誤 {zr['withZ']['mcse']:.3f}），平均標準誤與實際標準差一致"
                 f"（{zr['withZ']['meanSE']:.3f} 與 {zr['withZ']['sd']:.3f}），涵蓋率 "
                 f"{zr['withZ']['cover95'] * 100:.1f}%。在這個設定中，漏掉 z 的偏誤也不大"
                 f"（{sk.num(zr['noZ']['bias'], '.3f')}）；合併分析則偏 "
                 f"{sk.num(zr['pooled']['bias'], '+.3f')}，涵蓋率 {zr['pooled']['cover95'] * 100:.1f}%。</p>")
    rep_rows = [
        ("500", "常態", "0", "1.001 / .107 / .973", "1.001 / .119 / .965"),
        ("500", "常態", "0.25", "0.992 / .101 / .980", "0.990 / .117 / .958"),
        ("500", "常態", "0.5", "0.981 / .111 / .967", "0.989 / .117 / .948"),
        ("500", "gamma", "0", "0.996 / .119 / .920", "1.003 / .120 / .944"),
        ("500", "gamma", "0.25", "0.997 / .154 / .940", "0.993 / .120 / .947"),
        ("500", "gamma", "0.5", "0.835 / .207 / .853", "1.024 / .147 / .957"),
        ("150", "常態", "0", "0.983 / .220 / .910", "1.005 / .233 / .965"),
        ("150", "常態", "0.25", "0.975 / .215 / .935", "0.983 / .220 / .968"),
        ("150", "常態", "0.5", "0.991 / .208 / .940", "0.974 / .222 / .973"),
        ("150", "gamma", "0", "0.984 / .206 / .940", "1.019 / .236 / .959"),
        ("150", "gamma", "0.25", "1.022 / .274 / .945", "0.974 / .223 / .968"),
        ("150", "gamma", "0.5", "0.862 / .372 / .940", "1.006 / .295 / .969"),
    ]
    body = "".join("<tr>" + "".join(
        f'<td class="num">{esc(c)}</td>' if i in (0, 2, 3, 4) else f"<td>{esc(c)}</td>"
        for i, c in enumerate(r)) + "</tr>" for r in rep_rows)
    rep = ("<table><thead><tr><th class=\"num\">每組人數</th><th>誤差</th>"
           "<th class=\"num\">θ<sub>y</sub></th><th class=\"num\">secondaryCC 罕見疾病版"
           "（平均／標準差／95% 涵蓋率）</th><th class=\"num\">論文表 1–2 Robust</th>"
           f"</tr></thead><tbody>{body}</tbody></table>")
    return f"""
<p>secondaryCC 是我們依論文自行實作的套件，論文作者沒有釋出程式碼。以下是目前的驗證，細節在套件的 <code>dev/validation.md</code>。</p>
<h3>11.1 重現論文的模擬（表 1、表 2）</h3>
<p>依論文第 5 節的設定重做，每組 500 人時做 150 次、150 人時做 200 次（論文各做 1000 次）。罕見疾病版、漸近標準誤：</p>
{rep}
<ul>
<li><strong>一致</strong>：常態誤差的所有設定，以及 gamma 誤差且 θ<sub>y</sub> = 0：平均與論文相符，漸近標準誤與蒙地卡羅標準差相差約一成以內。只用對照組與合併分析在所有設定都與論文一致（例如 gamma、θ<sub>y</sub> = 0.5、每組 500 人時合併分析平均 1.301，論文 1.297），表示資料生成方式與論文相同。</li>
<li><strong>不一致</strong>：gamma 誤差且 θ<sub>y</sub> ≥ 0.25。我們的標準差較大；θ<sub>y</sub> = 0.5 時罕見疾病版平均 0.835（論文 1.024）。診斷結果：此時有一成的病例罹病機率超過 0.1，罕見疾病近似不成立；改用已知盛行率版則平均 0.979（每組 500 人）與 1.024（每組 150 人），沒有偏誤，但標準差一樣大。我們找不到論文表現較好的原因，可能是論文未寫明的實作細節（例如論文 Remark 1 提到的 M 估計分數）。<strong>這是目前唯一未解決的差異。</strong></li>
</ul>
<h3>11.2 標準誤</h3>
<p>論文給出定理 1 中 Σ 的理論形式（附錄 B.1），但沒有寫出插入法的計算步驟，並說插入法計算慢而改用拔靴法（論文第 3.7 節）。secondaryCC 的漸近標準誤是我們自己推導的插入法，已和拔靴法、蒙地卡羅標準差比對：例如每組 500 人、常態誤差、θ<sub>y</sub> = 0.5 的單一資料，斜率標準誤為 0.108（漸近）與 0.113（拔靴，200 次），已知盛行率版 0.108 與 0.110。計算時間：<span class="var">n</span> = 1000 時一次估計約 1.2 秒，200 次拔靴約 2.7 分鐘。</p>
<h3>11.3 套件延伸 z</h3>
{zrows if zrows else "<p>（模擬尚未完成）</p>"}
<h3>11.4 單元測試</h3>
<p>套件的 <code>tests/testthat</code> 涵蓋：θ<sub>y</sub> = 0 時與合併最小平方法一致、θ<sub>0</sub> 的還原、兩個版本在罕見疾病時一致、拔靴法可重現、漸近與拔靴標準誤一致、θ<sub>0</sub> 的影響函數、z 參數、<code>secondaryFitSE()</code> 與逐一呼叫 <code>secondaryFit()</code> 的結果相同、缺值與因子展開、錯誤輸入的檢查。</p>
"""


CHECKS = [
    ("主要分析是 D 與 (Y, X) 的關係；次要分析研究共變數彼此的關係；病例對照抽樣使 Y 對 X 的迴歸與族群不同", "摘要，p. 185"),
    ("動機：遺傳流行病學中 SNP 對抽菸等次要因子的效應", "p. 186"),
    ("疾病罕見時只用對照組被認為對模型穩健；適當校正後加入病例可提高效率", "p. 186"),
    ("Y 能預測 D 時，模型 (1) 在病例對照樣本中不成立", "p. 186"),
    ("式 (1)：Y = α + μ(X; β) + ε，ε 平均 0、與 X 獨立、分配不指定", "式 (1)，p. 186"),
    ("式 (2)：邏輯斯疾病模型，m(Y, X; θ1) 為已知函數", "式 (2)，p. 187"),
    ("κ = θ0 + log(n1/n0) − log(π1/π0)；病例對照資料的邏輯斯迴歸可估 κ、θ1，不能估 θ0", "p. 187；p. 188–189 步驟 (a)"),
    ("族群為基礎的病例對照：在 D = 1、D = 0 中分別隨機抽樣；頻率配對以分層處理", "p. 187"),
    ("式 (3)：fX = π1 fcase + π0 fcont", "式 (3)，p. 187"),
    ("先前的半母數有效方法指定誤差分配，設錯時分數在真值處期望值不為 0", "論文第 2.3 節，p. 188"),
    ("演算法步驟 (a)–(e)；θ0 由式 (6) 與已知 π1（登錄資料或所屬世代）求得；起始值用對照組最小平方法", "論文第 3.1 節，p. 188–189"),
    ("Remark 1：分數可換成 M 估計以對抗離群值", "p. 189"),
    ("式 (8)、(9) 與 K、K̃ = (nπd/nd)K 的定義", "式 (8)–(9)，p. 189–190"),
    ("校正分數 (10)/(12)：減去以 K 加權的條件期望；fε 以觀察殘差為支撐的無母數最大概似估計取代 (11)；fX 以樣本平均估計", "論文第 3.3–3.4 節，p. 190–191"),
    ("K 乘上常數等於病例對照樣本密度與族群密度之比（本文的解讀）", "由附錄 A.2 式 (17) 推得，p. 199–200（手算核對）"),
    ("截距那一列恆為 0，所以截距用式 (14)/(8)", "論文第 3.5 節，p. 192"),
    ("定理 1：漸近常態；可用插入法或拔靴法", "論文第 3.6 節，p. 192"),
    ("插入法計算慢，所以用拔靴法；拔靴時病例與對照分別重抽", "論文第 3.7、3.7.1 節，p. 192–193"),
    ("第 5 節的模擬用漸近公式的標準誤，SPMLE 與本法都用罕見疾病近似", "p. 196"),
    ("「罕見」沒有精確定義但肯定 ≤ 1%；可用名目 π1 ≤ 1% 套已知盛行率版，或用 K* 與對照組；兩者未比較", "論文第 4.1 節，p. 193–194；p. 198"),
    ("罕見疾病版不需要 π1 與 θ0，fX 以對照組近似", "p. 194"),
    ("頻率配對：配對變數放入 X，各層估計方程式加權相加", "論文第 4.2 節，p. 194–195"),
    ("模擬設定：X ~ U(0, 1)、θ0 = −5.5、θx = 1、θy ∈ {0, 0.25, 0.5}、α = 0、β = 1、疾病比例約 0.007–0.010、每組 500 或 150 人、1000 次", "論文第 5 節，p. 196"),
    ("表 1（θy = 0.5、每組 500 人）的平均與涵蓋率（圖 2 的數字）", "表 1，p. 195"),
    ("均方誤差效率：θy = 0.25 時，常態誤差下 SPMLE 比本法高 13%、gamma 誤差下本法比 SPMLE 高 43%、本法比只用對照組高約 70%；θy = 0.5 且常態誤差時 SPMLE 比本法高 7%", "p. 196–197"),
    ("θy = 0 時給定 X 後 Y 與 D 獨立，所有方法都有效", "p. 196"),
    ("真實例子：攝護腺癌病例對照（Ahn 等 2009，PLCO）749 例病例、781 例對照，Y = 血清 25(OH)D，X = 3 個年齡組虛擬變數與 1 個 VDR SNP；無顯著關聯；效率 1.68、2.36、2.25", "論文第 6 節、表 3，p. 197–198"),
    ("討論：π1 已知時可依式 (3) 加權；模擬只針對 ≤ 1% 的疾病；疾病比例升高時罕見疾病近似會偏、大樣本涵蓋率更差；X 有遠離中心的稀少值時表現可能變差", "論文第 7 節，p. 198"),
    ("假設：ε 與 X 獨立；Fε 二次、FX 一次連續可微；n0/n → c* ∈ (0, 1)；平滑條件；θ0 的估計量漸近線性", "附錄 B.1，p. 202"),
    ("p. 194 的 Q* 分子印成 S*，補充資料 S.4 顯示應為 K*（secondaryCC 用 K*）", "p. 194；補充資料 S.4"),
]


def checklist():
    rows = "".join(
        f"<tr><td class=\"num\">{i + 1}</td><td>{esc(c)}</td><td>{esc(s)}</td>"
        f"<td class=\"ok\">✓ 已核對</td></tr>" for i, (c, s) in enumerate(CHECKS))
    other = """
<p>其他論文的主張（核對其摘要）：Ma 與 Carroll（2016）的方法不需要參數化或同質變異的誤差、已知疾病比例或罕見疾病近似；Sofer 等（2017）指出 IPW 只需平均模型與盛行率，但可能缺乏效率。</p>
<p>標示「套件延伸」或「本文」的內容（z 參數、漸近標準誤的實作、缺值處理、計算時間、兩個實例）不是論文的內容，證據見本文第 9–11 節與套件的 <code>dev/</code> 資料夾。</p>"""
    return (f"<table><thead><tr><th class=\"num\">#</th><th>主張</th><th>論文出處</th>"
            f"<th>核對</th></tr></thead><tbody>{rows}</tbody></table>{other}")


def data_refs(lp):
    refs = ['<li>Pruim R. NHANES: Data from the US National Health and Nutrition '
            'Examination Study. R 套件 2.1.4 版，CRAN。原始資料：美國 CDC/NCHS '
            'NHANES 2009–2012。</li>']
    if lp:
        refs.extend([
            "<li>Harshfield EL, Koulman A, Ziemek D, et al. (2019). An unbiased lipid "
            "phenotyping approach to study the genetic determinants of lipids and their "
            "association with coronary heart disease risk factors. <i>J Proteome Res</i> "
            "18(6):2397–2410. doi:10.1021/acs.jproteome.8b00786</li>",
            "<li>MetaboLights MTBLS4461（上述研究的公開資料：s_MTBLS4461.txt、"
            "a_ 與 m_ 檔案；2024-02-02 公開）。</li>",
            "<li>Saleheen D, Zaidi M, Rasheed A, et al. (2009). The Pakistan Risk of "
            "Myocardial Infarction Study: a resource for the study of genetic, lifestyle "
            "and other determinants of myocardial infarction in South Asia. "
            "<i>Eur J Epidemiol</i> 24(6):329–338. doi:10.1007/s10654-009-9334-y</li>"])
    return "\n".join(refs)
