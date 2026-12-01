"""
Generate the naturalist-style line art used behind the left sidebar.

Every organism is drawn procedurally from its geometry (log spirals, phyllotaxis,
radial symmetry, recursive branching), so the art is original to this project.

Run from the project root:  python scripts/make_sidebar_art.py
Writes images/bio-pattern-light.svg and images/bio-pattern-dark.svg: a narrow
"specimen strip" (70 px wide) that sits in its own column to the left of the
sidebar menu, so it never overlaps any text.
"""
import math
import random

W, H = 260, 2000
random.seed(7)


def P(pts, close=False):
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in pts)
    return d + (" Z" if close else "")


def path(d, w=1.0, op=1.0):
    return f'<path d="{d}" stroke-width="{w}" stroke-opacity="{op}"/>'


def circle(cx, cy, r, w=1.0, op=1.0):
    return f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.2f}" stroke-width="{w}" stroke-opacity="{op}"/>'


def dot(cx, cy, r, op=1.0):
    return f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{r:.2f}" stroke="none" fill-opacity="{op}" class="f"/>'


# ---------------------------------------------------------------- organisms
def nautilus(cx, cy, s):
    """Chambered nautilus cross-section: log spiral shell, septa, siphuncle."""
    b = 0.1765                      # growth rate: each whorl ~3x the last
    R = 70 * s                      # outer radius at the aperture
    tmax = 4.0 * math.pi
    r = lambda t: R * math.exp(b * (t - tmax))
    pt = lambda t, k=1.0: (cx + k * r(t) * math.cos(t), cy + k * r(t) * math.sin(t))
    out = [path(P([pt(tmax * i / 900) for i in range(901)]), 1.6)]
    # septa: curved walls between the outer whorl and the whorl inside it
    t = 2 * math.pi + 0.5
    while t < tmax - 0.35:
        a, bb = pt(t), pt(t - 2 * math.pi)
        mx, my = (a[0] + bb[0]) / 2, (a[1] + bb[1]) / 2
        dx, dy = bb[0] - a[0], bb[1] - a[1]
        L = math.hypot(dx, dy) or 1
        c = (mx - dy / L * 0.22 * L, my + dx / L * 0.22 * L)
        out.append(path(f"M{a[0]:.1f},{a[1]:.1f} Q{c[0]:.1f},{c[1]:.1f} {bb[0]:.1f},{bb[1]:.1f}", 0.9, 0.85))
        t += 0.42
    # siphuncle: thin tube threading the chambers
    out.append(path(P([pt(t2, 0.66) for t2 in [2 * math.pi + 0.3 + i / 200 * (tmax - 2 * math.pi - 0.9) for i in range(201)]]), 0.7, 0.75))
    # aperture and growth lines on the outer whorl
    out.append(path(P([pt(tmax), pt(tmax - 2 * math.pi)]), 1.3))
    for k in range(1, 9):
        t2 = tmax - 0.13 * k
        out.append(path(P([pt(t2), pt(t2, 0.86)]), 0.45, 0.6))
    return out


def fern(x0, y0, length, angle, depth=0):
    """Pinnate fern frond with pinnules and a curled fiddlehead tip."""
    out = []
    n = 26
    pts = []
    for i in range(n + 1):
        f = i / n
        a = angle + 0.35 * math.sin(f * 2.2)
        pts.append((x0 + math.cos(a) * length * f, y0 + math.sin(a) * length * f))
    out.append(path(P(pts), 1.4 if depth == 0 else 0.8))
    for i in range(2, n - 3):
        f = i / n
        bx, by = pts[i]
        seg = length * 0.42 * math.sin(math.pi * min(1, f * 1.05)) * (1 - f * 0.55)
        for side in (1, -1):
            a2 = angle + 0.35 * math.sin(f * 2.2) + side * 1.05
            if depth == 0:
                # pinna with pinnules
                m = 9
                pp = [(bx + math.cos(a2) * seg * k / m, by + math.sin(a2) * seg * k / m) for k in range(m + 1)]
                out.append(path(P(pp), 0.8))
                for k in range(1, m):
                    qx, qy = pp[k]
                    ln = seg * 0.22 * (1 - k / m)
                    for s2 in (1, -1):
                        a3 = a2 + s2 * 0.9
                        out.append(path(P([(qx, qy), (qx + math.cos(a3) * ln, qy + math.sin(a3) * ln)]), 0.6, 0.8))
    # fiddlehead at the tip
    tx, ty = pts[-1]
    a0 = angle + 0.35 * math.sin(2.2)
    spiral = []
    for k in range(80):
        t = k / 80 * 3.2 * math.pi
        r = 9 * math.exp(-0.22 * t)
        spiral.append((tx + math.cos(a0 + t + math.pi / 2) * r - math.cos(a0 + math.pi / 2) * 9,
                       ty + math.sin(a0 + t + math.pi / 2) * r - math.sin(a0 + math.pi / 2) * 9))
    out.append(path(P(spiral), 1.1))
    return out


def diatom(cx, cy, R):
    """Centric diatom: concentric rings, radial striae, areolae."""
    out = [circle(cx, cy, R, 1.5), circle(cx, cy, R * 0.93, 0.8), circle(cx, cy, R * 0.3, 0.9), circle(cx, cy, R * 0.12, 0.8)]
    for k in range(48):
        a = k / 48 * 2 * math.pi
        out.append(path(P([(cx + R * 0.32 * math.cos(a), cy + R * 0.32 * math.sin(a)), (cx + R * 0.91 * math.cos(a), cy + R * 0.91 * math.sin(a))]), 0.55, 0.8))
    for ring in (0.45, 0.6, 0.75, 0.86):
        m = int(48 * ring)
        for k in range(m):
            a = (k + 0.5) / m * 2 * math.pi
            out.append(dot(cx + R * ring * math.cos(a), cy + R * ring * math.sin(a), 1.0, 0.9))
    return out


def pennate_diatom(cx, cy, L, Wd, ang):
    out = []
    ca, sa = math.cos(ang), math.sin(ang)
    T = lambda x, y: (cx + x * ca - y * sa, cy + x * sa + y * ca)
    outline = [T(L * math.cos(t), Wd * math.sin(t) * (0.75 + 0.25 * abs(math.cos(t)))) for t in [i / 80 * 2 * math.pi for i in range(81)]]
    out.append(path(P(outline), 1.3))
    out.append(path(P([T(-L * 0.92, 0), T(-L * 0.08, 0)]), 0.8))
    out.append(path(P([T(L * 0.08, 0), T(L * 0.92, 0)]), 0.8))
    out.append(circle(*T(0, 0), 2.2, 0.8))
    for k in range(-16, 17):
        x = k / 17 * L * 0.9
        h = Wd * 0.85 * math.sqrt(max(0, 1 - (x / L) ** 2))
        if abs(k) < 1: continue
        out.append(path(P([T(x, 2.5), T(x * 1.02, h)]), 0.55, 0.8))
        out.append(path(P([T(x, -2.5), T(x * 1.02, -h)]), 0.55, 0.8))
    return out


def radiolarian(cx, cy, R):
    """Spherical lattice with radial spines."""
    out = [circle(cx, cy, R, 1.3), circle(cx, cy, R * 0.55, 0.9)]
    # lattice pores
    for ring, m in ((0.78, 14), (0.33, 7)):
        for k in range(m):
            a = k / m * 2 * math.pi
            out.append(circle(cx + R * ring * math.cos(a), cy + R * ring * math.sin(a), R * (0.13 if ring > 0.5 else 0.11), 0.7, 0.9))
    out.append(circle(cx, cy, R * 0.1, 0.7))
    # spines
    for k in range(12):
        a = k / 12 * 2 * math.pi + 0.13
        x1, y1 = cx + R * math.cos(a), cy + R * math.sin(a)
        L = R * (0.9 if k % 2 else 0.55)
        x2, y2 = cx + (R + L) * math.cos(a), cy + (R + L) * math.sin(a)
        out.append(path(P([(x1, y1), (x2, y2)]), 1.0))
        if k % 2:
            for j in (0.35, 0.65):
                bx, by = x1 + (x2 - x1) * j, y1 + (y2 - y1) * j
                for s in (1, -1):
                    a2 = a + s * 0.6
                    out.append(path(P([(bx, by), (bx + 6 * math.cos(a2), by + 6 * math.sin(a2))]), 0.6))
    return out


def urchin(cx, cy, R):
    """Sea urchin test (aboral view): five ambulacra with tubercle rows."""
    out = [circle(cx, cy, R, 1.4), circle(cx, cy, R * 0.16, 1.0)]
    for k in range(5):
        a = k / 5 * 2 * math.pi - math.pi / 2
        for s in (-1, 1):
            arc = [(cx + r * math.cos(a + s * (0.16 + 0.12 * r / R)), cy + r * math.sin(a + s * (0.16 + 0.12 * r / R))) for r in [R * (0.16 + 0.84 * i / 30) for i in range(31)]]
            out.append(path(P(arc), 0.7, 0.85))
        for j in range(3, 16):
            r = R * (0.16 + 0.84 * j / 16)
            out.append(dot(cx + r * math.cos(a), cy + r * math.sin(a), 1.0 + 1.1 * j / 16, 0.9))
        a2 = a + math.pi / 5
        for j in range(3, 15):
            r = R * (0.16 + 0.84 * j / 15)
            for s in (-0.13, 0.13):
                out.append(circle(cx + r * math.cos(a2 + s * (1 - 0.3 * j / 15)), cy + r * math.sin(a2 + s * (1 - 0.3 * j / 15)), 1.2 + 1.8 * j / 15, 0.6, 0.85))
    return out


def jellyfish(cx, cy, R):
    """Moon jelly: bell with radial canals, four gonads, frilled oral arms, fine tentacles."""
    out = []
    bell = [(cx + R * math.cos(t), cy - R * 0.62 * math.sin(t)) for t in [i / 60 * math.pi for i in range(61)]]
    out.append(path(P(bell), 1.5))
    rim = []
    for i in range(61):
        x = cx - R + 2 * R * i / 60
        rim.append((x, cy + 3.5 * math.sin(i / 60 * math.pi * 16)))
    out.append(path(P(rim), 1.0))
    for k in range(9):
        a = math.pi * (0.1 + 0.8 * k / 8)
        out.append(path(P([(cx, cy - R * 0.1), (cx + R * 0.95 * math.cos(a), cy - R * 0.6 * math.sin(a) * 0.95)]), 0.5, 0.7))
    for k in range(4):
        gx = cx + (k - 1.5) * R * 0.32
        out.append(f'<ellipse cx="{gx:.1f}" cy="{cy - R * 0.3:.1f}" rx="{R * 0.11:.1f}" ry="{R * 0.07:.1f}" stroke-width="0.9"/>')
    for k in range(4):
        x0 = cx + (k - 1.5) * R * 0.2
        arm = []
        for i in range(60):
            y = cy + i * 1.6
            arm.append((x0 + 6 * math.sin(i / 7 + k) * (1 + i / 60), y))
        out.append(path(P(arm), 1.0))
        frill = [(x + 3 * math.sin(i * 1.3), y) for i, (x, y) in enumerate(arm[::2])]
        out.append(path(P(frill), 0.55, 0.8))
    for k in range(22):
        x0 = cx - R + 2 * R * k / 21
        ten = [(x0 + 3 * math.sin(i / 9 + k * 0.7) * (i / 40), cy + 3 + i * 3.2) for i in range(40 + (k % 5) * 6)]
        out.append(path(P(ten), 0.45, 0.75))
    return out


def sunflower(cx, cy, R):
    """Phyllotaxis: florets at the golden angle."""
    out = [circle(cx, cy, R + 4, 1.2)]
    ga = math.pi * (3 - math.sqrt(5))
    N = 260
    for n in range(1, N):
        r = R * math.sqrt(n / N)
        a = n * ga
        out.append(circle(cx + r * math.cos(a), cy + r * math.sin(a), 0.6 + 1.1 * math.sqrt(n / N), 0.55, 0.9))
    for k in range(26):
        a = k / 26 * 2 * math.pi
        x1, y1 = cx + (R + 5) * math.cos(a), cy + (R + 5) * math.sin(a)
        petal = []
        for t in [i / 24 * math.pi for i in range(25)]:
            rr = (R + 5) + 34 * math.sin(t) ** 0.8 * (t / math.pi)
            ww = 5.5 * math.sin(t)
            petal.append((cx + rr * math.cos(a) - ww * math.sin(a), cy + rr * math.sin(a) + ww * math.cos(a)))
        for t in [i / 24 * math.pi for i in range(24, -1, -1)]:
            rr = (R + 5) + 34 * math.sin(t) ** 0.8 * (t / math.pi)
            ww = -5.5 * math.sin(t)
            petal.append((cx + rr * math.cos(a) - ww * math.sin(a), cy + rr * math.sin(a) + ww * math.cos(a)))
        out.append(path(P(petal), 0.8, 0.85))
    return out


def branch(x, y, ang, L, w, depth, out, spread=0.42, decay=0.74, jitter=0.12):
    if depth == 0 or L < 3: return
    x2, y2 = x + L * math.cos(ang), y + L * math.sin(ang)
    mx, my = (x + x2) / 2 + random.uniform(-1, 1) * L * 0.08, (y + y2) / 2 + random.uniform(-1, 1) * L * 0.08
    out.append(f'<path d="M{x:.1f},{y:.1f} Q{mx:.1f},{my:.1f} {x2:.1f},{y2:.1f}" stroke-width="{w:.2f}"/>')
    for s in (-1, 1):
        branch(x2, y2, ang + s * spread + random.uniform(-jitter, jitter), L * decay * random.uniform(0.9, 1.08), max(0.4, w * 0.72), depth - 1, out, spread, decay, jitter)


def coral(cx, cy):
    out = []
    branch(cx, cy, -math.pi / 2, 30, 2.4, 7, out, spread=0.38, decay=0.78, jitter=0.18)
    # polyp dots at tips handled by small circles along branches
    out.append(path(P([(cx - 30, cy + 2), (cx + 30, cy + 2)]), 1.0))
    return out


def neuron(cx, cy):
    out = [circle(cx, cy, 9, 1.3), dot(cx + 1, cy - 1, 2.2)]
    for k in range(6):
        a = k / 6 * 2 * math.pi + 0.3
        if abs(a - 0.3) < 0.01: continue
        branch(cx + 9 * math.cos(a), cy + 9 * math.sin(a), a, 20, 1.3, 5, out, spread=0.5, decay=0.7, jitter=0.25)
    # axon with myelin sheaths and terminal
    ax = [(cx + 9 + i * 1.8, cy + 3 * math.sin(i / 14)) for i in range(70)]
    out.append(path(P(ax), 1.0))
    for i in range(10, 66, 12):
        x, y = ax[i]
        out.append(f'<rect x="{x - 4:.1f}" y="{y - 3.2:.1f}" width="9" height="6.4" rx="3" stroke-width="0.9"/>')
    branch(ax[-1][0], ax[-1][1], 0.0, 9, 0.9, 3, out, spread=0.6, decay=0.7, jitter=0.2)
    return out


def dragonfly(cx, cy, s):
    out = []
    # abdomen segments
    for i in range(10):
        y = cy + 14 + i * 7 * s
        out.append(f'<rect x="{cx - 2.6 * s:.1f}" y="{y:.1f}" width="{5.2 * s:.1f}" height="{6.6 * s:.1f}" rx="2" stroke-width="0.9"/>')
    out.append(f'<ellipse cx="{cx:.1f}" cy="{cy + 4:.1f}" rx="{5.5 * s:.1f}" ry="{9 * s:.1f}" stroke-width="1.2"/>')
    out.append(circle(cx - 4 * s, cy - 8 * s, 4.2 * s, 1.1))
    out.append(circle(cx + 4 * s, cy - 8 * s, 4.2 * s, 1.1))
    # wings with vein mesh
    for side in (-1, 1):
        for k, (oy, ln, wd) in enumerate(((0, 62, 11), (10, 56, 13))):
            ang = side * (-0.06 if k == 0 else 0.12)
            ca, sa = math.cos(ang), math.sin(ang)
            def T(x, y): return (cx + side * (5 * s + x * ca) - side * y * sa * 0, cy + oy * s + y + side * x * sa)
            outline = [T(ln * s * (0.5 - 0.5 * math.cos(t)), -wd * s * math.sin(t) * (0.6 + 0.4 * math.sin(t))) for t in [i / 40 * math.pi for i in range(41)]]
            outline += [T(ln * s * (0.5 - 0.5 * math.cos(t)), wd * s * 0.55 * math.sin(t)) for t in [i / 40 * math.pi for i in range(40, -1, -1)]]
            out.append(path(P(outline), 1.0))
            out.append(path(P([T(2, 0), T(ln * s * 0.97, -wd * s * 0.1)]), 0.7))
            for j in range(1, 14):
                x = ln * s * j / 14
                h1 = -wd * s * math.sin(math.acos(1 - 2 * x / (ln * s))) * 0.85
                h2 = wd * s * 0.55 * math.sin(math.acos(1 - 2 * x / (ln * s))) * 0.85
                out.append(path(P([T(x, h1), T(x + 2, h2)]), 0.4, 0.8))
            out.append(path(P([T(ln * s * 0.7, -wd * s * 0.55), T(ln * s * 0.78, -wd * s * 0.5)]), 2.2))  # pterostigma
    return out


def leaf_skeleton(cx, cy, L, ang):
    out = []
    ca, sa = math.cos(ang), math.sin(ang)
    T = lambda x, y: (cx + x * ca - y * sa, cy + x * sa + y * ca)
    wmax = L * 0.32
    width = lambda x: wmax * max(0.0, math.sin(math.pi * min(max(x, 0), L) / L)) ** 0.9 * (1 - 0.25 * min(x, L) / L)
    top = [T(x, -width(x)) for x in [L * i / 60 for i in range(61)]]
    bot = [T(x, width(x)) for x in [L * i / 60 for i in range(60, -1, -1)]]
    out.append(path(P(top + bot), 1.3))
    out.append(path(P([T(-14, 0), T(L * 0.96, 0)]), 1.2))
    for i in range(1, 9):
        x0 = L * i / 9.5
        for s in (1, -1):
            xs = [x0 + L * 0.28 * k / 12 for k in range(13)]
            vein = [T(x, s * width(x) * (k / 12) ** 0.85 * 0.93) for k, x in enumerate(xs)]
            out.append(path(P(vein), 0.7))
            for k in (4, 8):
                vx, vy = vein[k]
                for s2 in (1, -1):
                    out.append(path(P([(vx, vy), (vx + 5 * math.cos(ang + s * 1.9 + s2 * 0.5), vy + 5 * math.sin(ang + s * 1.9 + s2 * 0.5))]), 0.45, 0.8))
    return out


def cladogram(x0, y0, w, h):
    out = []
    taxa = 7
    ys = [y0 + h * i / (taxa - 1) for i in range(taxa)]
    # nested structure ((((a,b),c),(d,e)),(f,g))
    def node(lo, hi, depth):
        if hi - lo == 1:
            return ys[lo], x0 + w
        mid = {(0, 7): 5, (0, 5): 3, (0, 3): 2, (3, 5): 4, (5, 7): 6, (0, 2): 1}.get((lo, hi), (lo + hi) // 2)
        ya, xa = node(lo, mid, depth + 1)
        yb, xb = node(mid, hi, depth + 1)
        x = x0 + depth * w / 5.5
        out.append(path(P([(xa, ya), (x, ya), (x, yb), (xb, yb)]), 1.1))
        return (ya + yb) / 2, x
    yr, xr = node(0, 7, 0)
    out.append(path(P([(x0 - 12, yr), (xr, yr)]), 1.1))
    for y in ys:
        out.append(circle(x0 + w + 4, y, 2.2, 0.9))
    return out


# ---------------------------------------------------------------- layout
import re

STRIP_W = 70          # width of the strip in px
INNER_W = 54          # max drawing width inside the strip
MAX_H = 120           # max drawing height


def bbox(items):
    xs, ys = [], []
    for it in items:
        for a, b in re.findall(r"(-?\d+\.?\d*),(-?\d+\.?\d*)", it):
            xs.append(float(a)); ys.append(float(b))
        m = re.search(r'cx="(-?[\d.]+)" cy="(-?[\d.]+)" r="([\d.]+)"', it)
        if m:
            cx, cy, r = map(float, m.groups()); xs += [cx - r, cx + r]; ys += [cy - r, cy + r]
        m = re.search(r'cx="(-?[\d.]+)" cy="(-?[\d.]+)" rx="([\d.]+)" ry="([\d.]+)"', it)
        if m:
            cx, cy, rx, ry = map(float, m.groups()); xs += [cx - rx, cx + rx]; ys += [cy - ry, cy + ry]
        m = re.search(r'<rect x="(-?[\d.]+)" y="(-?[\d.]+)" width="([\d.]+)" height="([\d.]+)"', it)
        if m:
            x, y, w, h = map(float, m.groups()); xs += [x, x + w]; ys += [y, y + h]
    return min(xs), min(ys), max(xs), max(ys)


def specimens():
    return [
        nautilus(150, 110, 1.0),
        fern(45, 470, 220, -1.38),
        diatom(200, 300, 32),
        jellyfish(75, 590, 44),
        radiolarian(200, 560, 26),
        sunflower(75, 910, 32),
        dragonfly(190, 1010, 0.85),
        urchin(190, 760, 38),
        leaf_skeleton(35, 1220, 150, -0.5),
        pennate_diatom(195, 410, 40, 10, 1.2),
        neuron(115, 1330),
        coral(70, 1520),
        cladogram(40, 1590, 170, 140),
    ]


def compose():
    out, y = [], 30
    for items in specimens():
        x0, y0, x1, y1 = bbox(items)
        w, h = x1 - x0, y1 - y0
        k = min(INNER_W / w, MAX_H / h)
        tx = (STRIP_W - w * k) / 2 - x0 * k
        ty = y - y0 * k
        out.append(f'<g transform="translate({tx:.1f},{ty:.1f}) scale({k:.3f})">' + "".join(items) + "</g>")
        y += h * k + 46
    compose.height = int(y)
    return out


def svg(stroke, op):
    body = "".join(compose())
    H = compose.height
    return (f'<svg xmlns="http://www.w3.org/2000/svg" width="{STRIP_W}" height="{H}" viewBox="0 0 {STRIP_W} {H}">'
            f'<style>.f{{fill:{stroke}}} path,circle,ellipse,rect{{vector-effect:non-scaling-stroke}}</style>'
            f'<g fill="none" stroke="{stroke}" stroke-linecap="round" stroke-linejoin="round" opacity="{op}" '
            f'style="stroke-width:0.8">{body}</g></svg>')


if __name__ == "__main__":
    import os
    out = os.path.join(os.path.dirname(__file__), "..", "images")
    open(os.path.join(out, "bio-pattern-light.svg"), "w").write(svg("#0a5f5f", 0.55))
    open(os.path.join(out, "bio-pattern-dark.svg"), "w").write(svg("#8fd6cf", 0.62))
    print("wrote specimen strip, height", compose.height)
