# Schematic of the kirigami cut pattern and the deployed, tilted parachute (paper/fig/schematic.*).
# Geometry follows ring_sdf in src/kirigami.jl. Run from the repo root, then export with
#   inkscape paper/fig/schematic.svg --export-type=pdf,png --export-dpi=300
from math import sin, cos, pi, sqrt

Nr, H, theta, elev = 8, 1.0, 0.25, 0.35      # rings, deployment, tilt, view elevation
out = []
add = out.append
f = lambda x: f"{x:.1f}"
FS = 1.3                                      # label font scale

def line(p, q, w=1.0, dash=None, arrow=False, both=False, col="black"):
    s = f'<line x1="{f(p[0])}" y1="{f(p[1])}" x2="{f(q[0])}" y2="{f(q[1])}" stroke="{col}" stroke-width="{w}"'
    if dash: s += f' stroke-dasharray="{dash}"'
    if arrow or both: s += ' marker-end="url(#arrow)"'
    if both: s += ' marker-start="url(#arrow)"'
    add(s + "/>")

def text(p, s, size=12, anchor="middle", italic=True):
    style = "italic" if italic else "normal"
    add(f'<text x="{f(p[0])}" y="{f(p[1])}" font-family="Times New Roman" font-style="{style}" '
        f'font-size="{FS*size:.1f}" text-anchor="{anchor}" stroke="white" stroke-width="3" paint-order="stroke">{s}</text>')

def arc(c, r, a0, a1, w=1.0, col="black"):   # angles in radians, counter-clockwise on the page
    p0 = (c[0] + r*cos(a0), c[1] - r*sin(a0)); p1 = (c[0] + r*cos(a1), c[1] - r*sin(a1))
    large = 1 if (a1 - a0) % (2*pi) > pi else 0
    add(f'<path d="M {f(p0[0])} {f(p0[1])} A {f(r)} {f(r)} 0 {large} 0 {f(p1[0])} {f(p1[1])}" '
        f'stroke="{col}" stroke-width="{w}" fill="none"/>')

sub = lambda s: f'<tspan baseline-shift="sub" font-size="{FS*8.5:.1f}">{s}</tspan>'
calB = '<tspan font-family="Cambria Math" font-style="normal">\U0001D4D1</tspan>'
up = lambda s: f'<tspan font-style="normal">{s}</tspan>'
bold = lambda s: f'<tspan font-weight="bold">{s}</tspan>'
ehat = lambda i: f'ê{sub(up(i))}'

def bridges(i):
    """Azimuths where ring i is joined to ring i+1 (ring i+1 sits at its inner level there)."""
    j = i + 1
    return [k*pi/2 + (0 if j % 2 else pi/4) for k in range(4)]

# --- (a) flat cut pattern ----------------------------------------------------------
R = 120; c = (150, 165); w = R/Nr; gap = 0.09
add(f'<circle cx="{c[0]}" cy="{c[1]}" r="{R}" fill="#eeeeee" stroke="black" stroke-width="1.2"/>')
for a in (pi/4, pi/2, 3*pi/4):                                        # other mirror planes
    line((c[0] - 1.08*R*cos(a), c[1] + 1.08*R*sin(a)), (c[0] + 1.08*R*cos(a), c[1] - 1.08*R*sin(a)),
         w=0.5, dash="1.5,2.5", col="#555")
for i in range(1, Nr):                                               # cuts, broken at the bridges
    b = sorted(bridges(i))
    for k in range(4):
        arc(c, i*w, b[k] + gap, b[(k+1) % 4] - gap if k < 3 else b[0] + 2*pi - gap, w=1.1)
# labels
line(c, (c[0] + R*cos(1.17*pi), c[1] - R*sin(1.17*pi)), w=0.7, arrow=True)
text((c[0] + 0.6*R*cos(1.22*pi) - 4, c[1] - 0.6*R*sin(1.22*pi) + 4), "R")
a = 0.6*pi; i = 5
line((c[0] + (i-1)*w*cos(a), c[1] - (i-1)*w*sin(a)), (c[0] + i*w*cos(a), c[1] - i*w*sin(a)), w=0.7, both=True)
lw = (c[0] + 1.12*R*cos(0.64*pi), c[1] - 1.12*R*sin(0.64*pi))
line((lw[0] + 6, lw[1] + 3), (c[0] + (i-0.5)*w*cos(a), c[1] - (i-0.5)*w*sin(a)), w=0.5)
text(lw, f"w = R/N{sub('r')}", size=11, anchor="end")
for i in (1, 2, Nr):
    r = (i - 0.5)*w; a = -0.39*pi
    text((c[0] + r*cos(a), c[1] - r*sin(a) + 3.5), "N" + sub("r") if i == Nr else str(i), size=9.5, italic=i == Nr)
r = 3*w; a = -0.39*pi
text((c[0] + r*cos(a), c[1] - r*sin(a) + 3.5), "…", size=9.5, italic=False)
p = (c[0] + 6*w*cos(0.1*pi), c[1] - 6*w*sin(0.1*pi))                 # call-outs
line((c[0] + 1.18*R, c[1] - 0.62*R), p, w=0.5)
text((c[0] + 1.2*R, c[1] - 0.66*R), "cut", size=11, anchor="start", italic=False)
p = (c[0] + 6*w, c[1])
line((c[0] + 1.18*R, c[1] + 0.45*R), p, w=0.5)
text((c[0] + 1.2*R, c[1] + 0.50*R), "bridge", size=11, anchor="start", italic=False)
o = (20, 300)
line(o, (o[0] + 28, o[1]), arrow=True); text((o[0] + 38, o[1] + 4), ehat(2))
line(o, (o[0], o[1] - 28), arrow=True); text((o[0], o[1] - 38), ehat(3))
# inset: a single ring seen edge-on, at the same scale as the plan view
t0, t = (255, 296), 0.02*R
add(f'<rect x="{t0[0]}" y="{f(t0[1]-t)}" width="{f(w)}" height="{f(t)}" fill="#999999" stroke="none"/>')
line((t0[0], t0[1] - 10), (t0[0] + w, t0[1] - 10), w=0.5, both=True)
text((t0[0] + w/2, t0[1] - 14), "w", size=10)
line((t0[0] + w + 6, t0[1] - t - 10), (t0[0] + w + 6, t0[1] - t), w=0.5, arrow=True)
line((t0[0] + w + 6, t0[1] + 10), (t0[0] + w + 6, t0[1]), w=0.5, arrow=True)
text((t0[0] + w + 10, t0[1] + 2), '0.02<tspan font-style="italic">R</tspan>', size=10, anchor="start", italic=False)
text((5, 18), "(a)", size=13, anchor="start", italic=False)

# --- (b) deployed, tilted parachute --------------------------------------------------
R = 145; dH = R*H/Nr**2; N0 = (545, 262)
A = (sin(theta), cos(theta), 0.0); Yb = (cos(theta), -sin(theta), 0.0); Zb = (0.0, 0.0, 1.0)
def lab(s, y, z):  # body (axial, in-plane radial, out-of-plane) -> lab (right, up, toward viewer)
    return tuple(s*A[k] + y*Yb[k] + z*Zb[k] for k in range(3))
def screen(P):
    X, Y, Z = P
    return (N0[0] + X, N0[1] - (Y*cos(elev) - Z*sin(elev))), Y*sin(elev) + Z*cos(elev)
quads = []
nphi = 96
for i in range(1, Nr + 1):
    R0, R1, x0, x1, ph = (i-1)*R/Nr, i*R/Nr, dH*(i-1)**2, dH*i**2, pi*(i % 2)
    s = lambda phi: x0 + (x1 - x0)*(1 + cos(4*phi + ph))/2
    for k in range(nphi):
        p0, p1 = 2*pi*k/nphi, 2*pi*(k+1)/nphi
        corners = [lab(s(p), r*cos(p), r*sin(p)) for p, r in ((p0, R0), (p0, R1), (p1, R1), (p1, R0))]
        u = [corners[2][j] - corners[0][j] for j in range(3)]; v = [corners[3][j] - corners[1][j] for j in range(3)]
        n = (u[1]*v[2]-u[2]*v[1], u[2]*v[0]-u[0]*v[2], u[0]*v[1]-u[1]*v[0]); nn = sqrt(sum(x*x for x in n)) or 1
        light = abs(0.3*n[0] + 0.8*n[1] + 0.5*n[2])/nn
        pts = [screen(P) for P in corners]
        depth = sum(d for _, d in pts)/4
        g = int(150 + 90*light) - (18 if i % 2 else 0)
        quads.append((depth, [q for q, _ in pts], g))
for depth, pts, g in sorted(quads):
    col = f"rgb({g},{g},{g})"
    add(f'<polygon points="{" ".join(f(x)+","+f(y) for x, y in pts)}" fill="{col}" stroke="{col}" stroke-width="0.4"/>')
for i in range(1, Nr + 1):   # outline each ring's outer edge for definition
    R1, x0, x1, ph = i*R/Nr, dH*(i-1)**2, dH*i**2, pi*(i % 2)
    pts = [screen(lab(x0 + (x1-x0)*(1+cos(4*p+ph))/2, R1*cos(p), R1*sin(p)))[0] for p in [2*pi*k/192 for k in range(193)]]
    add(f'<polyline points="{" ".join(f(x)+","+f(y) for x, y in pts)}" fill="none" stroke="#333" stroke-width="0.5"/>')
nose = screen(lab(0, 0, 0))[0]
top = screen(lab(1.35*R*H, 0, 0))[0]
line(nose, (nose[0], nose[1] - 1.35*R*H*cos(elev)), w=0.6, dash="6,3")       # vertical reference
line(nose, top, w=0.8, dash="8,2,2,2")                                      # body axis
ra = 1.2*R*H*cos(elev)
add(f'<path d="M {f(nose[0])} {f(nose[1]-ra)} A {f(ra)} {f(ra)} 0 0 1 {f(nose[0]+ra*sin(theta))} {f(nose[1]-ra*cos(theta))}" stroke="black" stroke-width="0.8" fill="none"/>')
text((nose[0] + ra*sin(theta/2) + 4, nose[1] - ra*cos(theta/2) - 10), f'θ{sub(calB)}')
d0, d1 = screen(lab(0, -R - 14, 0))[0], screen(lab(R*H, -R - 14, 0))[0]
line(d0, d1, w=0.6, both=True); text(((d0[0]+d1[0])/2 - 14, (d0[1]+d1[1])/2 + 4), "HR")
add(f'<circle cx="{f(nose[0])}" cy="{f(nose[1])}" r="5" fill="black"/>')
text((nose[0] + 4, nose[1] + 18), f"m{sub('p')}", anchor="start")
xc = screen(lab(R*H/(2*(1 + H)), 0, 0))[0]
add(f'<circle cx="{f(xc[0])}" cy="{f(xc[1])}" r="4.5" fill="white" stroke="black"/>')
line((xc[0]-4.5, xc[1]), (xc[0]+4.5, xc[1]), w=0.8); line((xc[0], xc[1]-4.5), (xc[0], xc[1]+4.5), w=0.8)
text((xc[0] - 8, xc[1] + 4), bold("x") + sub("c"), anchor="end")
base = (680, 45); u = (0.3*65, 65); tip = (base[0] + u[0], base[1] + u[1])
line(base, tip, w=1.3, arrow=True)
line(base, (base[0], tip[1]), w=0.6, dash="3,2", arrow=True); line((base[0], tip[1]), tip, w=0.6, dash="3,2")
text((tip[0] + 3, base[1] + 10), bold("u") + sub(calB), anchor="start")
text((base[0] - 4, base[1] + u[1]/2 + 4), "u" + sub(calB + "," + up(1)), anchor="end")
text(((base[0] + tip[0])/2, tip[1] + 14), "u" + sub(calB + "," + up(2)))
o = (680, 300)
line(o, (o[0] + 28, o[1]), arrow=True); text((o[0] + 38, o[1] + 4), ehat(2))
line((o[0], o[1] - 28), o, arrow=True); text((o[0] - 6, o[1] - 14), ehat(1), anchor="end")
text((355, 18), "(b)", size=13, anchor="start", italic=False)

W, Hh = 740, 315
svg = f'''<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{Hh}" viewBox="0 0 {W} {Hh}">
<defs><marker id="arrow" viewBox="0 0 10 10" refX="9" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse">
<path d="M 0 0 L 10 5 L 0 10 z"/></marker></defs>
<rect width="{W}" height="{Hh}" fill="white"/>
{chr(10).join(out)}
</svg>
'''
open("paper/fig/schematic.svg", "w", encoding="utf-8").write(svg)
