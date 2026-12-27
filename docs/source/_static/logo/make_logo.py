"""Generate the kuramoto_model logo (phase-waves concept) as SVG and PNG."""
import math, subprocess
from pathlib import Path
from fontTools.ttLib import TTFont
from fontTools.varLib.instancer import instantiateVariableFont
from fontTools.pens.svgPathPen import SVGPathPen
from fontTools.pens.transformPen import TransformPen

TEAL, INK, ORANGE, LIGHT = "#0E7C86", "#16202E", "#E4572E", "#F4F5F7"
OUT = Path("logo"); (OUT / "png").mkdir(parents=True, exist_ok=True)

def smoothstep(a, b, u):
    t = min(1, max(0, (u - a) / (b - a)))
    return t * t * (3 - 2 * t)

def wave(phi0, x0, x1, amp, cycles, n=160, merge=(0.05, 0.72)):
    pts = []
    for k in range(n + 1):
        u = k / n
        phi = phi0 * (1 - smoothstep(*merge, u))
        x = x0 + (x1 - x0) * u
        y = 128 - amp * math.sin(2 * math.pi * cycles * u + phi)
        pts.append((x, y))
    return pts

def path(pts):
    return "M" + " L".join(f"{x:.2f},{y:.2f}" for x, y in pts)

def mark(middle=INK, small=False):
    if small:
        x0, x1, amp, cyc, sw, dot, merge = 40, 216, 64, 1.0, 30, 0, (0.0, 0.55)
    else:
        x0, x1, amp, cyc, sw, dot, merge = 30, 226, 44, 1.5, 15, 12, (0.05, 0.72)
    parts = []
    waves = [(TEAL, -2 * math.pi / 3), (middle, 0.0), (ORANGE, 2 * math.pi / 3)]
    if small:
        waves = [(TEAL, -math.pi / 2), (middle, 0.0), (ORANGE, math.pi / 2)]
    for col, phi0 in waves:
        pts = wave(phi0, x0, x1, amp, cyc, merge=merge)
        parts.append(f'<path d="{path(pts)}" fill="none" stroke="{col}" '
                     f'stroke-width="{sw}" stroke-linecap="round" stroke-linejoin="round"/>')
    if dot:
        for col, phi0 in waves:
            x, y = wave(phi0, x0, x1, amp, cyc)[0]
            parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{dot}" fill="{col}"/>')
        x, y = wave(0, x0, x1, amp, cyc)[-1]
        parts.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="{dot + 3}" fill="{ORANGE}"/>')
    return "".join(parts)

def svg(body, w, h, title="Kuramoto Model logo"):
    return (f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" '
            f'width="{w}" height="{h}" role="img" aria-label="{title}">'
            f'<title>{title}</title>{body}</svg>\n')

# wordmark outlined from DM Sans SemiBold (no font needed to display it)
font = TTFont("/usr/share/fonts/truetype/google-fonts/ofl/dmsans/DMSans[opsz,wght].ttf")
font = instantiateVariableFont(font, {"wght": 600, "opsz": 14})
gs, cmap = font.getGlyphSet(), font.getBestCmap()
upm = font["head"].unitsPerEm
def wordmark(text, size, x, baseline, color):
    s = size / upm; out = []; pen_x = 0
    for ch in text:
        g = cmap[ord(ch)]
        p = SVGPathPen(gs)
        gs[g].draw(TransformPen(p, (s, 0, 0, -s, x + pen_x * s, baseline)))
        if p.getCommands():
            out.append(p.getCommands())
        pen_x += font["hmtx"][g][0]
    return f'<path d="{" ".join(out)}" fill="{color}"/>', pen_x * s

def lockup(middle, text_color):
    size = 104
    wm, width = wordmark("Kuramoto Model", size, 300, 166, text_color)
    body = f'<g>{mark(middle)}</g>{wm}'
    return svg(body, int(300 + width + 36), 256, "Kuramoto Model")

files = {
    "logo-mark.svg": svg(mark(INK), 256, 256),
    "logo-mark-dark.svg": svg(mark(LIGHT), 256, 256),
    "logo-mark-small.svg": svg(mark(INK, small=True), 256, 256),
    "logo-icon.svg": svg(f'<rect width="256" height="256" rx="56" fill="{INK}"/>'
                         f'<g transform="translate(20 20) scale(0.84375)">{mark(LIGHT)}</g>', 256, 256),
    "logo-lockup.svg": lockup(INK, INK),
    "logo-lockup-dark.svg": lockup(LIGHT, LIGHT),
}
for name, text in files.items():
    (OUT / name).write_text(text)

def png(src, name, w=None, h=None):
    args = ["rsvg-convert", str(OUT / src), "-o", str(OUT / "png" / name)]
    if w: args += ["-w", str(w)]
    if h: args += ["-h", str(h)]
    subprocess.run(args, check=True)

for s in (1024, 512, 256, 128, 64):
    png("logo-mark.svg", f"logo-mark-{s}.png", s, s)
    png("logo-mark-dark.svg", f"logo-mark-dark-{s}.png", s, s)
for s in (48, 32, 16):
    png("logo-mark-small.svg", f"logo-mark-small-{s}.png", s, s)
for s in (512, 192, 180):
    png("logo-icon.svg", f"logo-icon-{s}.png", s, s)
for h in (256, 128, 64):
    png("logo-lockup.svg", f"logo-lockup-{h}.png", h=h)
    png("logo-lockup-dark.svg", f"logo-lockup-dark-{h}.png", h=h)
subprocess.run(["convert"] + [str(OUT / "png" / f"logo-mark-small-{s}.png") for s in (16, 32, 48)]
               + [str(OUT / "favicon.ico")], check=True)
print("done")
