"""Small SVG helpers for the explainer figures (inline SVG, CSS-variable colours).

Every interactive mark carries data-tip (plain text, escaped) and tabindex=0;
the page script shows it with textContent.
"""
import html
import math

FONT = 13


def esc(s):
    return html.escape(str(s), quote=True)


def nice_ticks(lo, hi, n=5):
    """Round tick values covering [lo, hi]."""
    if hi <= lo:
        hi = lo + 1.0
    raw = (hi - lo) / max(n - 1, 1)
    mag = 10 ** math.floor(math.log10(raw))
    step = min((m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw),
               default=10 * mag)
    start = math.floor(lo / step) * step
    ticks = []
    v = start
    while v <= hi + step * 1e-9:
        ticks.append(round(v, 12))
        v += step
    return ticks


def num(v, spec=".3g"):
    """Format a number with a typographic minus and no negative zero."""
    s = format(v, spec)
    if s.startswith("-") and float(s) == 0:
        s = s[1:]
    return s.replace("-", "−")


def fmt_tick(v, digits=None):
    if abs(v) < 1e-12:
        v = 0.0
    if digits is None:
        a = abs(v)
        digits = 0 if a >= 10 or v == 0 else (1 if a >= 1 else
                                              (2 if a >= 0.1 else
                                               (3 if a >= 0.01 else 4)))
    s = f"{v:.{digits}f}"
    if "." in s:
        s = s.rstrip("0").rstrip(".")
    return s.replace("-", "−")


class Scale:
    def __init__(self, d0, d1, r0, r1):
        self.d0, self.d1, self.r0, self.r1 = d0, d1, r0, r1

    def __call__(self, v):
        return self.r0 + (v - self.d0) * (self.r1 - self.r0) / (self.d1 - self.d0)


def text(x, y, s, anchor="start", cls="", size=FONT, weight=None, dy=None):
    w = f' font-weight="{weight}"' if weight else ""
    d = f' dy="{dy}"' if dy else ""
    c = f' class="{cls}"' if cls else ""
    return (f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" '
            f'font-size="{size}"{w}{d}{c}>{esc(s)}</text>')


def line(x1, y1, x2, y2, cls, width=1):
    return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'class="{cls}" stroke-width="{width}"/>')


def svg_open(w, h, label):
    return (f'<svg viewBox="0 0 {w} {h}" role="img" aria-label="{esc(label)}" '
            f'xmlns="http://www.w3.org/2000/svg">')


STYLE_NOTE = """
Classes used in the SVG (defined in the page CSS block added by build):
.grid .axis .ref .mk-acc .mk-mute .mk-s2 .mk-s3 .ln-acc .ln-s2 .ln-s3 .ln-ref
.ring .hit
"""


def dot_whisker_panel(x0, y0, w, rows, title, xlim, ref, show_labels,
                      label_w, row_h=28, xlab=None, tick_digits=None):
    """One small-multiple panel.

    rows: list of dicts with keys label, mid, lo, hi, accent (bool), tip.
    Returns (svg string, height).
    """
    out = []
    top = y0 + 24
    plot_x0 = x0 + (label_w if show_labels else 8)
    plot_x1 = x0 + w - 12
    sx = Scale(xlim[0], xlim[1], plot_x0, plot_x1)
    h_rows = row_h * len(rows)
    out.append(text(plot_x0, y0 + 14, title, cls="lab", weight=600, size=14))
    ticks = [t for t in nice_ticks(xlim[0], xlim[1], 5)
             if xlim[0] - 1e-12 <= t <= xlim[1] + 1e-12]
    for t in ticks:
        X = sx(t)
        out.append(line(X, top, X, top + h_rows, "grid"))
        out.append(text(X, top + h_rows + 16, fmt_tick(t, tick_digits),
                        anchor="middle", size=12))
    out.append(line(plot_x0, top + h_rows, plot_x1, top + h_rows, "axis"))
    if ref is not None:
        R = sx(ref)
        out.append(line(R, top - 4, R, top + h_rows, "ln-ref", 2))
    for i, r in enumerate(rows):
        cy = top + row_h * i + row_h / 2
        if show_labels:
            out.append(text(x0 + label_w - 10, cy + 4, r["label"], anchor="end",
                            cls="lab" if r.get("accent") else "", size=13))
        lo, hi = sx(max(r["lo"], xlim[0])), sx(min(r["hi"], xlim[1]))
        mk = "mk-acc" if r.get("accent") else "mk-mute"
        out.append(f'<g data-tip="{esc(r["tip"])}" tabindex="0">')
        out.append(f'<rect x="{plot_x0:.1f}" y="{cy - row_h / 2:.1f}" '
                   f'width="{plot_x1 - plot_x0:.1f}" height="{row_h:.1f}" '
                   f'class="hit"/>')
        out.append(f'<line x1="{lo:.1f}" y1="{cy:.1f}" x2="{hi:.1f}" '
                   f'y2="{cy:.1f}" class="{mk}-ln" stroke-width="2" '
                   f'stroke-linecap="round"/>')
        out.append(f'<circle cx="{sx(r["mid"]):.1f}" cy="{cy:.1f}" r="5" '
                   f'class="{mk} ring"/>')
        out.append('</g>')
    height = 24 + h_rows + (36 if xlab else 22)
    if xlab:
        out.append(text((plot_x0 + plot_x1) / 2, top + h_rows + 32, xlab,
                        anchor="middle", size=12))
    return "\n".join(out), height


def hbar_panel(x0, y0, w, rows, xlim, label_w, row_h=30, value_fmt="{:.2f}",
               ref=None, xlab=None):
    """Horizontal bars from 0; rows: label, value, tip. One hue (accent)."""
    out = []
    top = y0 + 6
    plot_x0 = x0 + label_w
    plot_x1 = x0 + w - 56
    sx = Scale(xlim[0], xlim[1], plot_x0, plot_x1)
    h_rows = row_h * len(rows)
    ticks = [t for t in nice_ticks(xlim[0], xlim[1], 5)
             if xlim[0] - 1e-12 <= t <= xlim[1] + 1e-12]
    for t in ticks:
        X = sx(t)
        out.append(line(X, top, X, top + h_rows, "grid"))
        out.append(text(X, top + h_rows + 16, fmt_tick(t), anchor="middle",
                        size=12))
    if ref is not None:
        R = sx(ref)
        out.append(line(R, top - 4, R, top + h_rows, "ln-ref", 2))
    bar_h = min(20, row_h - 10)
    for i, r in enumerate(rows):
        cy = top + row_h * i + row_h / 2
        out.append(text(plot_x0 - 10, cy + 4, r["label"], anchor="end",
                        cls="lab", size=13))
        x_end = sx(r["value"])
        wbar = max(x_end - plot_x0, 1)
        y = cy - bar_h / 2
        rad = min(4, wbar / 2)
        path = (f"M{plot_x0:.1f},{y:.1f} h{wbar - rad:.1f} "
                f"a{rad},{rad} 0 0 1 {rad},{rad} v{bar_h - 2 * rad:.1f} "
                f"a{rad},{rad} 0 0 1 {-rad},{rad} h{-(wbar - rad):.1f} z")
        out.append(f'<g data-tip="{esc(r["tip"])}" tabindex="0">')
        out.append(f'<rect x="{plot_x0:.1f}" y="{cy - row_h / 2:.1f}" '
                   f'width="{plot_x1 - plot_x0 + 50:.1f}" height="{row_h}" '
                   f'class="hit"/>')
        out.append(f'<path d="{path}" class="mk-acc"/>')
        out.append('</g>')
        out.append(text(x_end + 6, cy + 4, value_fmt.format(r["value"]),
                        cls="lab", size=13))
    out.append(line(plot_x0, top, plot_x0, top + h_rows, "axis"))
    height = 6 + h_rows + (38 if xlab else 24)
    if xlab:
        out.append(text((plot_x0 + plot_x1) / 2, top + h_rows + 32, xlab,
                        anchor="middle", size=12))
    return "\n".join(out), height


def table_html(headers, rows, num_cols=()):
    h = "".join(f'<th class="num">{esc(c)}</th>' if i in num_cols
                else f"<th>{esc(c)}</th>" for i, c in enumerate(headers))
    body = []
    for r in rows:
        r = [str(c).replace("-", "−", 1) if i in num_cols and
             str(c).startswith("-") else c for i, c in enumerate(r)]
        cells = "".join(f'<td class="num">{esc(c)}</td>' if i in num_cols
                        else f"<td>{esc(c)}</td>" for i, c in enumerate(r))
        body.append(f"<tr>{cells}</tr>")
    return (f"<table><thead><tr>{h}</tr></thead><tbody>"
            f"{''.join(body)}</tbody></table>")


def figure(title, svg, caption, table, legend_html=""):
    return (f'<figure>\n<p class="fig-title">{title}</p>\n{legend_html}\n'
            f'{svg}\n<figcaption>{caption}</figcaption>\n'
            f'<details><summary>表格檢視</summary>\n{table}\n</details>\n'
            f'</figure>')


def scatter_panel(x0, y0, w, h, pts, title, xlim, ylim, xlab=None,
                  ylab=None, show_y=True, accent=False, hline=0.0,
                  diag=False):
    """Small-multiple scatter: pts = list of (x, y, tip). One hue."""
    out = []
    left = x0 + (46 if show_y else 10)
    right = x0 + w - 8
    top = y0 + 24
    bottom = y0 + h - (34 if xlab else 20)
    sx = Scale(xlim[0], xlim[1], left, right)
    sy = Scale(ylim[0], ylim[1], bottom, top)
    out.append(text(left, y0 + 14, title, cls="lab", weight=600, size=13))
    for t in [t for t in nice_ticks(ylim[0], ylim[1], 5)
              if ylim[0] - 1e-12 <= t <= ylim[1] + 1e-12]:
        out.append(line(left, sy(t), right, sy(t), "grid"))
        if show_y:
            out.append(text(left - 6, sy(t) + 4, fmt_tick(t), anchor="end",
                            size=11))
    for t in [t for t in nice_ticks(xlim[0], xlim[1], 5)
              if xlim[0] - 1e-12 <= t <= xlim[1] + 1e-12]:
        out.append(text(sx(t), bottom + 15, fmt_tick(t), anchor="middle",
                        size=11))
    out.append(line(left, bottom, right, bottom, "axis"))
    if hline is not None and ylim[0] <= hline <= ylim[1]:
        out.append(line(left, sy(hline), right, sy(hline), "ln-ref", 1.5))
    if diag:
        lo, hi = max(xlim[0], ylim[0]), min(xlim[1], ylim[1])
        out.append(line(sx(lo), sy(lo), sx(hi), sy(hi), "ln-ref", 1.5))
    cls = "mk-acc" if accent else "mk-mute"
    for px, py, tip in pts:
        cx = sx(min(max(px, xlim[0]), xlim[1]))
        cy = sy(min(max(py, ylim[0]), ylim[1]))
        out.append(f'<g data-tip="{esc(tip)}" tabindex="-1">'
                   f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="9" class="hit"/>'
                   f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="3" class="{cls}" '
                   f'fill-opacity="0.7"/></g>')
    if xlab:
        out.append(text((left + right) / 2, bottom + 30, xlab,
                        anchor="middle", size=11))
    if ylab and show_y:
        out.append(f'<text x="{x0 + 10:.1f}" y="{(top + bottom) / 2:.1f}" '
                   f'font-size="11" text-anchor="middle" '
                   f'transform="rotate(-90 {x0 + 10:.1f} {(top + bottom) / 2:.1f})">'
                   f'{esc(ylab)}</text>')
    return "\n".join(out)
