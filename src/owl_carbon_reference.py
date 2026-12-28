"""
owl_carbon_reference.py — ORGANIC WORLD projesinin R0 karbon atomu.
Tek basina calisir referans. python3 owl_carbon_reference.py -> carbon.svg

Tasarim tezi: posterin merkezinde karbonun DORT BAGLI olusu var. Yasamin
karbon temelli olmasinin sebebi tetravalans + tetrahedral geometri.

Sembol degil tasvir: Bohr diski bir ikondur, atom oyle gorunmez. Burada
karbonun gercek sp3 dalga fonksiyonundan |psi|^2 hesaplanir ve Monte Carlo
ile orneklenip nokta nokta cizilir. Her nokta elektronun bulunabilecegi bir
konum. Yorunge cizgisi, top elektron ve etiket yok — dort lob gorunur,
dort bag oldugu kendiliginden okunur.

Olcek durustlugu: cekirdek atomun ~1/100.000'i. Nukleon cizmek 10^4 kat
abarti olurdu. Cekirdek burada sadece bir isik noktasi — ki log haritada
iceri gitmek kuculmek demektir, posterin tam merkezi sonsuz kucuge giden
limittir. Cekirdegin yeri matematiksel olarak orasi.

Fizik (Slater etkin yukleri):
  Z(1s) = 5.67      Z(2s, 2p) = 3.14
  R_1s = 2 Z^1.5 exp(-Zr)
  R_2s = (1/(2*sqrt2)) Z^1.5 (2 - Zr) exp(-Zr/2)
  R_2p = (1/(2*sqrt6)) Z^1.5 (Zr)    exp(-Zr/2)
  sp3 hibrit (u yonunde):  psi = 1/2 psi_2s + sqrt3/2 psi_2p,u
                           yani  psi ~ (1/2)R_2s + (3/2)R_2p cos(gamma)

Dogrulama: valans yogunlugu 0.074 nm'de tepe yapar.
           Karbonun gercek kovalent yaricapi 0.077 nm.
"""

import math
import random

# ------------------------------------------------------------------ ayar
CANVAS = 1600
CX = CY = CANVAS / 2
R = CANVAS * 0.40                 # posterde: R0 cekirdek diski yaricapi
N_VALENCE = 15000
N_CORE = 2800
SEED = 1204                       # C-12

TILT = math.radians(-22.0)        # bkz. _dirs(): yukari bagi 270'te tutar
Z1S, Z2 = 5.67, 3.14

rng = random.Random(SEED)


# ------------------------------------------------------ dalga fonksiyonu
def R1s(r):
    return 2 * Z1S ** 1.5 * math.exp(-Z1S * r)


def R2s(r):
    return (1 / (2 * math.sqrt(2))) * Z2 ** 1.5 * (2 - Z2 * r) * math.exp(-Z2 * r / 2)


def R2p(r):
    return (1 / (2 * math.sqrt(6))) * Z2 ** 1.5 * (Z2 * r) * math.exp(-Z2 * r / 2)


def sp3_density(r, cos_g):
    psi = 0.5 * R2s(r) + 1.5 * R2p(r) * cos_g
    return psi * psi


# ----------------------------------------------------------- ornekleme
def _cdf_pick(cum, total):
    u = rng.random() * total
    lo, hi = 0, len(cum) - 1
    while lo < hi:
        m = (lo + hi) // 2
        if cum[m] < u:
            lo = m + 1
        else:
            hi = m
    return lo


def sample_sp3(n, r_max=4.0, nr=420, ng=180):
    """(r, gamma) ortak dagilimi. Agirlik = |psi|^2 * r^2 * sin(gamma).
    r^2 sin(gamma) hacim ogesinden gelir — atlanirsa bulut merkeze cokerti."""
    cells, cum, tot = [], [], 0.0
    for i in range(nr):
        r = (i + 0.5) * r_max / nr
        for j in range(ng):
            g = (j + 0.5) * math.pi / ng
            wgt = sp3_density(r, math.cos(g)) * r * r * math.sin(g)
            if wgt <= 0:
                continue
            tot += wgt
            cells.append((r, g))
            cum.append(tot)
    out = []
    for _ in range(n):
        r, g = cells[_cdf_pick(cum, tot)]
        r += (rng.random() - 0.5) * r_max / nr
        g += (rng.random() - 0.5) * math.pi / ng
        out.append((r, g, rng.random() * 2 * math.pi))
    return out


def sample_1s(n, r_max=1.4, nr=500):
    cum, rs, tot = [], [], 0.0
    for i in range(nr):
        r = (i + 0.5) * r_max / nr
        tot += R1s(r) ** 2 * r * r
        rs.append(r)
        cum.append(tot)
    out = []
    for _ in range(n):
        r = rs[_cdf_pick(cum, tot)]
        z = rng.uniform(-1, 1)
        ph = rng.random() * 2 * math.pi
        s = math.sqrt(max(0.0, 1 - z * z))
        out.append((r * s * math.cos(ph), r * s * math.sin(ph), r * z))
    return out


# -------------------------------------------------------------- geometri
def _dirs():
    """Dort sp3 yonu, ekran koordinatinda (x sag, y asagi, z izleyiciye).

    Duz metan projeksiyonunda one gelen bag 1/3 oraninda kisalir ve
    dairesel yerlesimde valans kabugunun icine duser. Tetrahedron ekran-x
    ekseni etrafinda -22 derece egilir; u1'in x bileseni sifir oldugu icin
    bu egim YUKARI BAGI TAM 270 DERECEDE BIRAKIR (posterin omurga isini),
    digerlerinin izdusum boyunu kullanilabilir araliga cikarir.

    Sonuc: 270 duz cizgi | 90 dolu kama (one) | 170.8 ve 9.2 kesikli (arkaya)
    """
    h = math.sqrt(1 - 1 / 9)                       # 0.9428
    raw = [(0.0, -1.0, 0.0)]
    for phi in (90.0, 210.0, 330.0):
        a = math.radians(phi)
        raw.append((h * math.cos(a), 1 / 3, h * math.sin(a)))
    ca, sa = math.cos(TILT), math.sin(TILT)
    out = []
    for (x, y, z) in raw:
        y2 = y * ca - z * sa
        z2 = y * sa + z * ca
        L = math.hypot(x, y2)
        out.append((x / L, y2 / L, z2, L))
    return out


def _basis(u):
    ref = (0.0, 0.0, 1.0) if abs(u[2]) < 0.9 else (1.0, 0.0, 0.0)
    ex = (u[1]*ref[2] - u[2]*ref[1], u[2]*ref[0] - u[0]*ref[2], u[0]*ref[1] - u[1]*ref[0])
    n = math.sqrt(sum(c * c for c in ex)) or 1e-9
    ex = tuple(c / n for c in ex)
    ey = (u[1]*ex[2] - u[2]*ex[1], u[2]*ex[0] - u[0]*ex[2], u[0]*ex[1] - u[1]*ex[0])
    return ex, ey


# ------------------------------------------------------------------ renk
def shade(dens, depth):
    """dens 0..1 yerel yogunluk, depth 0..1 (1 = izleyiciye yakin).
    Derin kestane -> amber -> sicak beyaz. Karbon amberi (#FFB23F) poster
    boyunca her molekulun iskelet rengi olarak geri gelir."""
    t = dens ** 0.62
    stops = [(0.00, (122, 46, 22)), (0.35, (198, 92, 30)), (0.68, (255, 168, 62)),
             (0.88, (255, 214, 140)), (1.00, (255, 244, 222))]
    rgb = stops[-1][1]
    for k in range(len(stops) - 1):
        a, ca = stops[k]
        b, cb = stops[k + 1]
        if t <= b or k == len(stops) - 2:
            f = 0.0 if b == a else max(0.0, min(1.0, (t - a) / (b - a)))
            rgb = tuple(round(ca[i] + (cb[i] - ca[i]) * f) for i in range(3))
            break
    d = 0.78 + 0.32 * depth
    return "#%02X%02X%02X" % tuple(min(255, round(c * d)) for c in rgb)


# ------------------------------------------------------------------ cizim
def build(R_px, n_val=N_VALENCE, n_core=N_CORE):
    r_ref = 2.45                              # indirgenmis birim
    SC = R_px * 0.86 / r_ref                  # valans yogunlugu diskin %86'sina

    dots = []
    per = n_val // 4
    for (ux, uy, z, _L) in _dirs():
        u = (ux, uy, z)
        n = math.sqrt(sum(c * c for c in u)) or 1e-9
        u = tuple(c / n for c in u)
        ex, ey = _basis(u)
        for (rr, g, ph) in sample_sp3(per):
            s, c = math.sin(g), math.cos(g)
            vx = u[0]*c + (ex[0]*math.cos(ph) + ey[0]*math.sin(ph))*s
            vy = u[1]*c + (ex[1]*math.cos(ph) + ey[1]*math.sin(ph))*s
            vz = u[2]*c + (ex[2]*math.cos(ph) + ey[2]*math.sin(ph))*s
            dots.append((vx*rr*SC, vy*rr*SC, vz, sp3_density(rr, c)))

    mx1s = max(R1s(i * 0.002) ** 2 for i in range(1, 700))
    for (x, y, z) in sample_1s(n_core):
        rr = math.sqrt(x*x + y*y + z*z) or 1e-9
        dots.append((x*SC, y*SC, z/rr, R1s(rr)**2 / mx1s * 0.55))

    mxd = max(d[3] for d in dots)
    dots = [(x, y, zc, min(1.0, dv / mxd * 3.4)) for (x, y, zc, dv) in dots]
    dots.sort(key=lambda d: d[2])             # arkadan one

    out = []
    buckets = {}
    for (x, y, zc, dv) in dots:
        depth = 0.5 + 0.5 * zc
        col = shade(dv, depth)
        rad = round((0.55 + 1.35 * dv**0.8) * (0.86 + 0.28*depth) * (R_px/640), 2)
        op = round(min(0.96, 0.20 + 0.80*dv**0.55) * (0.72 + 0.34*depth), 2)
        buckets.setdefault((col, rad, op), []).append((CX + x, CY + y))

    for (col, rad, op), pts in buckets.items():
        out.append(f'<g fill="{col}" opacity="{op}">' +
                   "".join(f'<circle cx="{a:.1f}" cy="{b:.1f}" r="{rad}"/>'
                           for a, b in pts) + '</g>')
    return "\n".join(out)


DEFS = '''
<radialGradient id="halo" cx="50%" cy="50%" r="50%">
  <stop offset="0%"   stop-color="#FF9A3C" stop-opacity="0.10"/>
  <stop offset="58%"  stop-color="#C7561E" stop-opacity="0.045"/>
  <stop offset="100%" stop-color="#8C2E12" stop-opacity="0"/>
</radialGradient>
<radialGradient id="nuc" cx="50%" cy="50%" r="50%">
  <stop offset="0%"   stop-color="#FFFBF0" stop-opacity="0.95"/>
  <stop offset="18%"  stop-color="#FFE0A8" stop-opacity="0.55"/>
  <stop offset="55%"  stop-color="#FFA347" stop-opacity="0.16"/>
  <stop offset="100%" stop-color="#FF8A3D" stop-opacity="0"/>
</radialGradient>
<radialGradient id="field" cx="50%" cy="50%" r="55%">
  <stop offset="0%" stop-color="#16223E"/>
  <stop offset="100%" stop-color="#04060E"/>
</radialGradient>'''


if __name__ == "__main__":
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{CANVAS}" '
           f'height="{CANVAS}" viewBox="0 0 {CANVAS} {CANVAS}">',
           f'<defs>{DEFS}</defs>',
           f'<rect width="{CANVAS}" height="{CANVAS}" fill="url(#field)"/>',
           f'<circle cx="{CX}" cy="{CY}" r="{R*0.99:.1f}" fill="url(#halo)"/>',
           build(R),
           f'<circle cx="{CX}" cy="{CY}" r="{R*0.085:.1f}" fill="url(#nuc)"/>',
           f'<circle cx="{CX}" cy="{CY}" r="2.6" fill="#FFFDF6"/>',
           '</svg>']
    with open("carbon.svg", "w") as f:
        f.write("\n".join(svg))

    # --- dogrulama
    peak = max(((r, sum(sp3_density(r, math.cos(j*math.pi/60)) *
                        math.sin(j*math.pi/60) for j in range(60)) * r * r)
                for r in (i * 0.02 for i in range(1, 300))), key=lambda t: t[1])
    print(f"carbon.svg yazildi")
    print(f"valans yogunlugu tepesi : {peak[0]*0.0529:.4f} nm")
    print(f"gercek kovalent yaricap : 0.0770 nm")
    print(f"sp3 bag yonleri (ekran acisi / izdusum boyu / derinlik):")
    for (ux, uy, z, L) in _dirs():
        a = math.degrees(math.atan2(uy, ux)) % 360
        note = "KAMA (one)" if z > 0.5 else ("KESIKLI (arkaya)" if z < -0.5 else "duz (duzlemde)")
        print(f"   {a:6.1f} deg   boy {L:.3f}   z {z:+.3f}   {note}")
