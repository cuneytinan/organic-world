# -*- coding: utf-8 -*-
"""
owl_cyt.py — yeni düzen (hücre portresi), 4. adım: sitoplazma (çekirdek zarı 1000 px → hücre zarı 1740 px)

Sitoplazma tek büyütmededir (143,4 px/µm); kalınlığı gerçek ölçüdedir (5,16 µm = 740 px). Her organel bütündür, bir kez
ve bozulmadan çizilir; birbirine oranı gerçektir. Dil: zemin mat; her bölmenin kendi mat tonu var; zarlar ince nokta
dizisi; içerik (tanecik, ribozom, yük) nokta. Renk sınıfı söyler: lipit açık sarı, protein sıcak, RNA pembe, DNA mor.

Yerleşim 30 Aralık 2026'da gösterilen yerleşim planınınkidir (plan(): aynı tohum, aynı sıra → aynı yerler); plandaki
sayılar yer tutucudur. Çizilenler, alttan üste:

    ara filamentler      çekirdeğin çevresinden hücre kabuğuna uzanan ikişerli lifler (vimentin, 11 nm)
    mikrotübüller        sentrozomdan çıkar: düz ışınlar ve çekirdeğin çevresinden dolananlar; iki sıra tübülin (25 nm)
    aktin demetleri      kabuğun altında düz demetler (stres lifleri): koşut aktin lifleri, aralarında miyozin
    pürüzlü ER           çekirdek zarına koşut keseler (üç öbek); iki zar, arası lümen (çekirdek zarının arasıyla aynı
                         ton: aynı boşluk); iki yüzünde ribozomlar. Bir kese dış çekirdek zarıyla süreklidir (boyun)
    düz ER               boru ağı, ribozomsuz; borular üçlü kavşaklarda birleşir
    RNA                  pordan çıkan iplik bir ER kesesinin yüzüne yatar; ribozomlar dizilir, lümene uzayan
                         zincirler 5′ uçtan 3′ uca doğru uzar (okuma yönü oksuz görünür)
    Golgi                sentrozomun dış yanında beş yığın, her biri altı kese; giriş yüzü sentrozoma bakar; yük
                         çıkış yüzüne doğru artar; kesecikler; çıkış yüzünden zara giden üç taşıyıcı
    sentrozom            ana sentriyol yandan, yavru sentriyol karşıdan (dokuz üçlü); çevresinde düzensiz madde
    içe alım yolu        kaplı kesecik → erken endozom → çok kesecikli cisim → lizozom (bir mikrotübül boyunca)
    lizozom, peroksizom, lipit damlası, otofagozom (içinde eski bir mitokondri)
    mitokondriler        owl_mito ("kıvrımlı iç zar"); eni 520 nm, boyu 1,3–3,3 µm
    ribozomlar           serbest ribozomlar ve polizomlar (bir mRNA üzerinde dizili ribozomlar)
    simgesel moleküller  ATP, glukoz, amino asitler, tRNA, iyonlar, aktin birimi, ubikitin: gerçek yapılarından, ama
                         gerçek boylarından büyük (küçük moleküller ve iri moleküller iki ayrı simgesel büyütmede)

Henüz yok (5. adım): hücre zarı, altındaki aktin kabuğu, parmaksı çıkıntılar, kaplı çukur, salgının zara kaynaşması.
Ölçüler owl_r5 ve owl_r4'teki değerlerdir (kaynakları owl_r5_sources.json, owl_r4_sources.json). Kaynağı olmayan
seçimler: lipit damlası 500 nm, otofagozom 800 nm, Golgi keseleri arası 52 nm, düz ER ağının göz açıklığı, sayılar ve
yerler. Yeni düzenin denetimleri, kimlik kaydı ve kaynak dosyası 6. adımda yazılır.

Bu modül posteri kendi başına değiştirmez: owl_build.py --cell ile ayrı dosyaya kurulur (owl_hucre.svg).
"""

import json
import math
import os
import random

import owl_core as oc
import owl_mito as mito
import owl_nuc as nuc
import owl_r1 as r1
import owl_r2 as r2
import owl_r4 as r4
import owl_r5 as r5
import owl_style as ostyle
import owl_threads as threads

HERE = os.path.dirname(os.path.abspath(__file__))
S = nuc.S                           # 0,1434 px/nm
R_ENV, R_PM = nuc.R_ENV, nuc.R_PM
CX, CY = oc.CX, oc.CY
HP = 0.5 * r4.PNS_NM * S            # dış çekirdek zarı R_ENV + HP'dedir
SEED = nuc.SEED + 300
PLAN_SEED = 11                      # yerleşim planının tohumu (30 Aralık 2026'da gösterilen yerleşim)

# gerçek boylar (nm)
NM = {"mito_w": mito.W_NM, "mito_len": r5.MITO_LEN_NM, "lyso": r5.LYSO_NM, "perox": r5.PEROX_NM, "mvb": r5.MVB_NM, "ilv": r5.ILV_NM,
      "ee": r5.EE_NM, "golgi_w": r5.GOLGI_W_NM, "golgi_pitch": 52.0, "golgi_lumen": 21.0, "centriole": r5.CENTRIOLE_NM, "pcm": 400.0,
      "ribo": r5.RIBO_NM, "mt": r5.MT_NM, "if": r5.IF_NM, "actin": 7.0, "vesicle": r5.VESICLE_NM, "carrier": r5.CARRIER_NM,
      "ccv": r5.CCV_NM, "cortex": r5.CORTEX_NM, "er_lumen": r5.ER_LUMEN_NM, "droplet": 500.0, "autophagosome": 800.0}
N_MITO, N_LYSO, N_PEROX = 29, 11, 8
CEN = (138.0, 1178.0)               # sentrozom (θ°, r px)
ER_GROUPS = ((16.0, 82.0, 4), (176.0, 238.0, 3), (284.0, 336.0, 3))       # pürüzlü ER öbekleri: (θ baş, θ son, kese sayısı)
JUNCTION_DEG = 49.0                 # dış çekirdek zarıyla süreklilik: bu açıya en yakın, iki por arasındaki geniş aralık
RNA_LAND_DEG = (207.6, 220.6)       # RNA'nın ER kesesine yattığı yay (por 203,93°'de)
N_POLYSOME = 38                     # serbest polizom (seçim)
MT_STEP = 3.1                       # mikrotübülün çizimindeki adım (px): duvarın her sırasında yaklaşık üç tübülin ikilisinde bir nokta
GOLGI_DRAW_W = 0.82                 # çizimde kesenin eni, NM["golgi_w"]'nin payı (738 nm; kaynak aralığı 0,7–1,1 µm): komşu yığınlar üst üste binmez
MOL_S, MAC_S = 1.05, 0.21           # simgesel büyütmeler (px/Å): küçük moleküller, iri moleküller (gerçek: 0,01434)

MAT_CYT = "#132034"                 # sitoplazmanın mat zemini
MAT = {"lumen": nuc.MAT_LUMEN, "golgi": ("#2A3442", "#4C3A22"), "endo": "#40263A", "lyso": "#5E1F2E", "perox": "#24483A",
       "drop": "#8C7A3C", "auto": "#1B2238", "vesicle": "#2B2A40", "carrier": "#4A2A3C"}
LIPID, LIPID_TAIL = r4.LIPID, r4.LIPID_TAIL
RNA_COL, DNA_COL = nuc.RNA_COL, nuc.DNA_COL
MT_COL, ACT_COL, IF_COL = r4.MT_COL, r4.ACT_COL, r5.IF_COL
RIBO = r4.COL["RIBO"]               # R, L: büyük alt birimin rRNA'sı ve proteinleri; r, S: küçük alt birimin
CARGO_COL, PCM_COL = r5.CARGO_COL, r5.PCM_COL
ENDO_CARGO = "#FFC46B"              # içe alınan yük
ENZYME_COL = "#F0596B"              # lizozomun sindirim enzimleri
PROT_COL = r4.CYTO_COL              # sitoplazmadaki serbest proteinler
AA = ("GLY", "SER", "VAL", "GLU", "LYS", "PHE", "CYS")
IONS = ("K", "K", "Mg", "Na", "K", "Cl", "Ca")

_C = {}
_GLOWS = set()


def reset():
    _C.clear()
    _GLOWS.clear()


# ------------------------------------------------------------------ küçük yardımcılar
class _Cv(r2.Canvas):
    """Bir grubun parçaları: mat dolgular, ışıklar, noktalar."""

    def __init__(self):
        super().__init__()
        self.fill = []
        self.st = oc.Stipple(r_step=0.05, op_step=0.05, by_radius=True)


def _emit(gid, cv):
    return "\n".join([f'<g id="{gid}">', *cv.fill, *cv.glow, cv.st.svg(), "</g>"])


def _glow_fill(col, strong=False):
    gid = f"cytG-{col.lstrip('#')}{'s' if strong else ''}"
    _GLOWS.add((gid, col, strong))
    return gid


def _glow(cv, x, y, rad, col, op, strong=False):
    cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{rad:.1f}" fill="url(#{_glow_fill(col, strong)})" opacity="{op:.3f}"/>')


def _tone(rng, col, lo, hi, bright=0.96):
    return r2.shade(col, lo + (hi - lo) * rng.random(), bright)


def _path(pts):
    return "M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in pts) + "Z"


def _fill(cv, pts, col, op=1.0):
    cv.fill.append(f'<path d="{_path(pts)}" fill="{col}"' + (f' opacity="{op:.2f}"' if op < 1.0 else "") + "/>")


def _disc(cv, x, y, R, col, op=1.0):
    cv.fill.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{R:.1f}" fill="{col}"' + (f' opacity="{op:.2f}"' if op < 1.0 else "") + "/>")


def _ring(x, y, R, n=None):
    n = n or max(12, int(2.0 * math.pi * R / 2.0))
    return [(x + R * math.cos(2.0 * math.pi * k / n), y + R * math.sin(2.0 * math.pi * k / n)) for k in range(n)]


def _mem(cv, pts, rng, closed=False, step=1.35, rad=0.82, tone=(0.48, 0.82), op=0.88, col=LIPID, skip=None):
    """Zar: yol boyunca ince lipit noktaları. Döner: nokta sayısı."""
    n = 0
    for (x, y) in nuc._walk(pts, step, closed):
        if skip is not None and skip(x, y):
            continue
        cv.st.add(x, y, rad * (0.94 + 0.12 * rng.random()), _tone(rng, col, *tone), op)
        n += 1
    return n


def _frames(pts):
    """Çoklu doğrunun her noktasında (teğet, sağ dikme). Artan açıyla giden bir yayda sağ dikme dışa (zara) bakar."""
    n, out = len(pts), []
    for i in range(n):
        (x0, y0), (x1, y1) = pts[max(0, i - 1)], pts[min(n - 1, i + 1)]
        d = math.hypot(x1 - x0, y1 - y0) or 1.0
        tx, ty = (x1 - x0) / d, (y1 - y0) / d
        out.append((tx, ty, ty, -tx))
    return out


def _capsule(pts, hw, n_cap=8, hw_of=None):
    """Eksenin çevresindeki kapalı yol: iki yan ve iki yuvarlak uç. hw_of(u): yol boyunca yarı kalınlık (u 0→1)."""
    F, n = _frames(pts), len(pts)
    h = [hw_of(i / (n - 1.0)) if hw_of else hw for i in range(n)]
    a = [(p[0] + h[i] * F[i][2], p[1] + h[i] * F[i][3]) for i, p in enumerate(pts)]
    b = [(p[0] - h[i] * F[i][2], p[1] - h[i] * F[i][3]) for i, p in enumerate(pts)]
    qs = [math.pi * k / n_cap for k in range(1, n_cap)]
    (tx, ty, nx, ny), (x1, y1) = F[-1], pts[-1]
    cap1 = [(x1 + h[-1] * (math.cos(q) * nx + math.sin(q) * tx), y1 + h[-1] * (math.cos(q) * ny + math.sin(q) * ty)) for q in qs]
    (tx, ty, nx, ny), (x0, y0) = F[0], pts[0]
    cap0 = [(x0 - h[0] * (math.cos(q) * nx + math.sin(q) * tx), y0 - h[0] * (math.cos(q) * ny + math.sin(q) * ty)) for q in qs]
    return a + cap1 + b[::-1] + cap0


def _seg_d(p, a, b):
    """p noktasının ab doğru parçasına uzaklığı."""
    vx, vy = b[0] - a[0], b[1] - a[1]
    L2 = vx * vx + vy * vy
    t = 0.0 if L2 < 1e-12 else max(0.0, min(1.0, ((p[0] - a[0]) * vx + (p[1] - a[1]) * vy) / L2))
    return math.hypot(p[0] - a[0] - t * vx, p[1] - a[1] - t * vy)


def _poly_d(p, pts):
    return min(_seg_d(p, a, b) for a, b in zip(pts, pts[1:]))


def _trim(pts, d0, d1):
    """Çoklu doğrunun başından d0, sonundan d1 kadarını at."""
    W = nuc._walk(pts, 1.0)
    i0, i1 = int(round(d0)), len(W) - int(round(d1))
    return W[i0:max(i0 + 2, i1)]


def _ribo(cv, x, y, ux, uy, rng, op=0.88):
    """80S ribozom (30 nm = 4,3 px): büyük alt birim (x, y)'de, küçük alt birim (ux, uy) yönünde."""
    cv.st.add(x, y, 1.62, _tone(rng, RIBO["R"], 0.48, 0.74), op)
    a = rng.random() * 6.283
    cv.st.add(x + 0.7 * math.cos(a), y + 0.7 * math.sin(a), 0.72, _tone(rng, RIBO["L"], 0.55, 0.85), op)
    cv.st.add(x + 1.72 * ux, y + 1.72 * uy, 1.16, _tone(rng, RIBO["r"], 0.55, 0.85), op)
    return 3


def _vesicle(cv, x, y, R, rng, fill, cargo=None, n_cargo=2, step=1.3):
    """Kesecik: mat iç, zar, içinde yük."""
    _disc(cv, x, y, R, fill)
    n = _mem(cv, _ring(x, y, R), rng, closed=True, step=step, rad=0.74)
    if cargo:
        for _ in range(n_cargo):
            a, d = rng.random() * 6.283, (R - 1.8) * math.sqrt(rng.random())
            cv.st.add(x + d * math.cos(a), y + d * math.sin(a), rng.uniform(0.65, 1.0), _tone(rng, cargo, 0.55, 0.9), 0.85)
            n += 1
    return n


def sheet_r(sh, a):
    """Pürüzlü ER kesesinin a açısındaki yarıçapı (hafif dalgalı)."""
    return sh["r"] + sh["amp"] * math.sin(math.radians(sh["k"] * a) + sh["ph"])


def _hit_circle(c, u, R):
    """c'den u yönünde giden ışının merkezli R çemberini kestiği uzaklıklar."""
    b = (c[0] - CX) * u[0] + (c[1] - CY) * u[1]
    disc = b * b - ((c[0] - CX) ** 2 + (c[1] - CY) ** 2 - R * R)
    if disc < 0.0:
        return []
    return [t for t in (-b - math.sqrt(disc), -b + math.sqrt(disc)) if t > 1.0]


def _bent(x, y, ang, L, bend):
    """Kıvrık eksen (mitokondri): [(x, y, yön)]."""
    n = max(6, int(L / 14.0))
    axis, a, px, py = [], ang - 0.5 * bend, x - 0.5 * L * math.cos(ang), y - 0.5 * L * math.sin(ang)
    for _ in range(n + 1):
        axis.append((px, py, a))
        px, py, a = px + L / n * math.cos(a), py + L / n * math.sin(a), a + bend / n
    return axis


# ------------------------------------------------------------------ yerleşim
def plan():
    """Organellerin yerleri. 30 Aralık 2026'da gösterilen yerleşim planıyla aynı tohum ve aynı sırayla üretilir: yerler
    oradakilerle aynıdır. Döner: sözlük (cen, golgi, sheets, ser, rays, around, endo, sec, exo, auto, drop, mitos, lyso,
    perox, mvb, ee, ifs, stress, villi, dust, mols, occ)."""
    if "plan" in _C:
        return _C["plan"]
    rng = random.Random(PLAN_SEED)
    pol = oc.pol
    px = lambda key: NM[key] * S
    occ = []                                                  # (x, y, yarıçap, tür)

    def free(x, y, r, pad=5.0):
        return all(math.hypot(x - q[0], y - q[1]) > r + q[2] + pad for q in occ)

    def in_cyto(x, y, r):
        d = math.hypot(x - CX, y - CY)
        return R_ENV + 16.0 + r < d < R_PM - px("cortex") - 8.0 - r

    def spot(r, tries=6000, rr=None, near=None, pad=5.0, sector=None):
        for _ in range(tries):
            if near:
                a, d = rng.random() * 6.283, near[2] * math.sqrt(rng.random())
                x, y = near[0] + d * math.cos(a), near[1] + d * math.sin(a)
            else:
                lo, hi = rr or (R_ENV + 30.0, R_PM - 40.0)
                d = math.sqrt(rng.random() * (hi * hi - lo * lo) + lo * lo)
                a = rng.uniform(*sector) if sector else rng.random() * 360.0
                x, y = pol(d, a)
            if in_cyto(x, y, r) and free(x, y, r, pad):
                return x, y
        return None

    L = {}
    cx, cy = pol(CEN[1], CEN[0])
    L["cen"] = (cx, cy)
    occ.append((cx, cy, px("pcm"), "cen"))
    out_dir = math.atan2(cy - CY, cx - CX)                    # sentrozomdan dışa (hücre zarına) doğru
    L["out_dir"] = out_dir

    # Golgi şeridi: sentrozomun dış yanında bir yay üzerinde beş yığın; giriş yüzü sentrozoma ve çekirdeğe bakar
    stacks = []
    for k in range(-2, 3):
        a = out_dir + math.radians(33.0 * k)
        d = 205.0 + 12.0 * abs(k)
        sx, sy = cx + d * math.cos(a), cy + d * math.sin(a)
        stacks.append((sx, sy, a))
        for q in (-0.5, -0.25, 0.0, 0.25, 0.5):
            occ.append((sx - q * px("golgi_w") * math.sin(a), sy + q * px("golgi_w") * math.cos(a), 30.0, "golgi"))
    L["golgi"] = stacks

    # pürüzlü ER: çekirdek zarına koşut, hafif dalgalı keseler (üç öbek)
    sheets = []
    for g, (a0, a1, rows) in enumerate(ER_GROUPS):
        for j in range(rows):
            sh = {"r": R_ENV + 40.0 + 36.0 * j, "a0": a0 + 6.0 * j + rng.uniform(-4, 4), "a1": a1 - 7.0 * j + rng.uniform(-4, 4),
                  "amp": rng.uniform(3.0, 6.5), "k": rng.uniform(5.0, 8.0), "ph": rng.random() * 6.283, "group": g, "row": j}
            sheets.append(sh)
            a = sh["a0"]
            while a <= sh["a1"]:
                occ.append((*pol(sheet_r(sh, a), a), 12.0, "er"))
                a += 1.5
    L["sheets"] = sheets

    # düz ER: boru ağı (ribozomsuz), bir bölgede
    sx, sy = pol(1420.0, 62.0)
    nodes = []
    for _ in range(700):
        a, d = rng.random() * 6.283, 190.0 * math.sqrt(rng.random())
        p = (sx + d * math.cos(a), sy + d * math.sin(a))
        if all(math.dist(p, q) > 44.0 for q in nodes):
            nodes.append(p)
    edges = set()
    for i, p in enumerate(nodes):
        for j in sorted(range(len(nodes)), key=lambda j: math.dist(p, nodes[j]))[1:4]:
            if math.dist(p, nodes[j]) < 96.0:
                edges.add((min(i, j), max(i, j)))
    L["ser"] = (nodes, sorted(edges), (sx, sy))
    for p in nodes:
        occ.append((p[0], p[1], 16.0, "ser"))

    # mikrotübüller: sentrozomdan düz ışınlar; çekirdeğe rastlayanların yerine çekirdeğin çevresinden dolananlar
    rays = []
    for k in range(24):
        a = out_dir + math.radians(15.0 * k + rng.uniform(-4.0, 4.0))
        u = (math.cos(a), math.sin(a))
        if not _hit_circle((cx, cy), u, R_ENV + 24.0):
            rays.append((a, max(_hit_circle((cx, cy), u, R_PM - px("cortex")))))
    L["rays"] = rays
    around = []
    for sgn in (-1.0, 1.0):
        for turn, p in ((48.0, 0.7), (74.0, 0.9), (100.0, 1.15), (126.0, 1.4), (152.0, 1.7), (178.0, 2.0)):
            r_end, pts = R_PM - px("cortex") - rng.uniform(0.0, 60.0), []
            turn += rng.uniform(-6.0, 6.0)
            for i in range(41):
                u = i / 40.0
                pts.append(pol(CEN[1] + (r_end - CEN[1]) * u ** p, CEN[0] + sgn * turn * (1.0 - (1.0 - u) ** 1.35)))
            around.append(pts)
    L["around"] = around

    # içe alım yolu: bir mikrotübül boyunca zardan merkeze
    a_e, t_e = min(rays, key=lambda q: abs((math.degrees(q[0]) - 96.0 + 180.0) % 360.0 - 180.0))
    endo = {}
    for key, f, size in (("ccv", 0.955, NM["vesicle"] + 20.0), ("ee", 0.84, NM["ee"]), ("mvb", 0.62, NM["mvb"]), ("lyso_e", 0.36, NM["lyso"])):
        side = 1.0 if key in ("ee", "lyso_e") else -1.0
        r = 0.5 * size * S
        x, y = cx + f * t_e * math.cos(a_e) - side * (r + 4.0) * math.sin(a_e), cy + f * t_e * math.sin(a_e) + side * (r + 4.0) * math.cos(a_e)
        endo[key] = (x, y, r)
        occ.append((x, y, r, key))
    endo["pit"] = (cx + (t_e + px("cortex")) * math.cos(a_e), cy + (t_e + px("cortex")) * math.sin(a_e))
    endo["ray"] = (a_e, t_e)
    L["endo"] = endo

    # salgı yolu: Golgi'nin çıkış yüzünden zara taşıyıcılar
    sec = []
    t_out = max(_hit_circle((cx, cy), (math.cos(out_dir), math.sin(out_dir)), R_PM))
    for f in (0.50, 0.68, 0.86):
        d = 250.0 + f * (t_out - 280.0)
        sec.append((cx + d * math.cos(out_dir) + rng.uniform(-9, 9), cy + d * math.sin(out_dir) + rng.uniform(-9, 9), 0.5 * px("carrier")))
        occ.append((*sec[-1][:2], sec[-1][2], "carrier"))
    L["sec"] = sec
    L["exo"] = (cx + t_out * math.cos(out_dir), cy + t_out * math.sin(out_dir), out_dir)

    def many(n, key, r, near=None, rr=None, n_near=0, sector=None):
        got = []
        for i in range(n):
            p = spot(r, near=near if i < n_near else None, rr=rr, sector=sector)
            if p:
                got.append((p[0], p[1], r * rng.uniform(0.92, 1.1)))
                occ.append((p[0], p[1], r, key))
        return got

    L["auto"] = many(1, "auto", 0.5 * px("autophagosome"), rr=(1280.0, 1540.0), sector=(318.0, 338.0))
    L["drop"] = many(1, "drop", 0.5 * px("droplet"), rr=(1300.0, 1560.0), sector=(-12.0, 4.0)) + \
        many(1, "drop", 0.5 * px("droplet"), rr=(1250.0, 1600.0), sector=(232.0, 262.0))

    # mitokondriler: çoğu mikrotübüller boyunca
    mitos = []
    guard = 0
    while len(mitos) < N_MITO and guard < 30000:
        guard += 1
        d, a = math.sqrt(rng.random() * (1650.0 ** 2 - 1070.0 ** 2) + 1070.0 ** 2), rng.random() * 360.0
        x, y = pol(d, a)
        ang = math.atan2(y - cy, x - cx) + rng.gauss(0.0, 0.35) if rng.random() < 0.6 else math.radians(a + 90.0) + rng.gauss(0.0, 0.3)
        Lm = rng.uniform(*NM["mito_len"]) * S
        axis = _bent(x, y, ang, Lm, rng.gauss(0.0, 0.45))
        cs = [(q[0], q[1], 0.5 * px("mito_w")) for q in axis[::2]]
        if all(in_cyto(c[0], c[1], c[2]) and free(c[0], c[1], c[2], 9.0) for c in cs):
            mitos.append(axis)
            occ.extend((c[0], c[1], c[2], "mito") for c in cs)
    L["mitos"] = mitos

    L["lyso"] = many(N_LYSO - 1, "lyso", 0.5 * px("lyso"), near=(cx, cy, 330.0), n_near=6)
    L["perox"] = many(N_PEROX, "perox", 0.5 * px("perox"))
    L["mvb"] = many(1, "mvb", 0.5 * px("mvb"), rr=(1150.0, 1500.0))
    L["ee"] = many(3, "ee", 0.5 * px("ee"), rr=(1560.0, 1680.0))

    # ara filamentler: çekirdeğin çevresinden hücre kabuğuna
    ifs = []
    for k in range(14):
        a0 = 360.0 * k / 14.0 + rng.uniform(-8, 8)
        pts, drift = [], rng.uniform(-22.0, 22.0)
        for i in range(21):
            u = i / 20.0
            pts.append(pol(R_ENV + 26.0 + u * (R_PM - px("cortex") - R_ENV - 34.0), a0 + drift * u + 5.0 * math.sin(6.0 * u + k)))
        ifs.append(pts)
    L["ifs"] = ifs
    # aktin: stres lifleri (kabuğun altında düz demetler) ve parmaksı çıkıntıların açıları (çıkıntılar 5. adımda)
    L["stress"] = [(pol(1655.0, a0), pol(1650.0, a1)) for (a0, a1) in ((18.0, 44.0), (26.0, 50.0), (296.0, 322.0), (246.0, 268.0))]
    L["villi"] = [a + rng.uniform(-1.2, 1.2) for a in (8, 12, 16, 20, 61, 66, 104, 108, 112, 171, 176, 181, 222, 262, 266, 301, 340, 345)]

    # serbest ribozomlar ve simgesel küçük moleküller
    dust, mols = [], []
    while len(dust) < 1500:
        p = spot(2.5, pad=1.5)
        if p:
            dust.append(p)
    kinds = ("atp", "glc", "aa", "trna", "ion", "act", "ub")
    while len(mols) < 70:
        p = spot(15.0, pad=5.0)
        if p:
            mols.append((p[0], p[1], kinds[len(mols) % len(kinds)], rng.random() * 360.0))
            occ.append((p[0], p[1], 15.0, "mol"))
    L["dust"], L["mols"], L["occ"] = dust, mols, occ
    _C["plan"] = L
    return L


def junction():
    """Dış çekirdek zarı ile ER'nin birleştiği yer: JUNCTION_DEG'e en yakın, iki komşu por arasındaki geniş aralığın
    ortası. Döner: açı (°)."""
    P = nuc.pores()
    best = None
    for p, q in zip(P, P[1:] + P[:1]):
        gap = ((q["a"] - p["a"]) % (2.0 * math.pi)) * R_ENV
        if gap < 38.0:
            continue
        mid = math.degrees(p["a"] + 0.5 * gap / R_ENV) % 360.0
        d = abs((mid - JUNCTION_DEG + 180.0) % 360.0 - 180.0)
        if best is None or d < best[0]:
            best = (d, mid)
    return best[1]


def _data():
    """Simgesel moleküllerin yapıları: owl_molecules.json (küçük moleküller), owl_folds.json (iri moleküller)."""
    if "data" not in _C:
        with open(os.path.join(HERE, "owl_molecules.json"), encoding="utf-8") as f:
            mols = json.load(f)["molecules"]
        with open(os.path.join(HERE, "owl_folds.json"), encoding="utf-8") as f:
            folds = json.load(f)["folds"]
        small = {k: [(a["el"], a["p"][0], a["p"][1], a["p"][2]) for a in mols[k]["atoms"] if a["el"] != "H"] for k in ("ATP", "GLC") + AA}
        big = {}
        for k in ("TRNA", "UBQ", "ACTIN"):
            pts = []
            for tr in folds[k]["trace"]:
                pts += [(tr[i] / 100.0, tr[i + 1] / 100.0, tr[i + 2] / 100.0) for i in range(0, len(tr) - 2, 3)]
            big[k] = pts
        _C["data"] = (small, big)
    return _C["data"]


# ------------------------------------------------------------------ çizim: hücre iskeleti
def _draw_ifs(L, rng):
    """Ara filamentler: her biri ikişerli lif (11 nm = 1,6 px)."""
    cv = _Cv()
    for pts in L["ifs"]:
        line = nuc._walk(nuc._catmull(pts, False, 8), 1.9)
        F = _frames(line)
        ph = rng.random() * 6.283
        for i, (x, y) in enumerate(line):
            w = 1.25 * math.sin(ph + i * 0.16)
            for sg in (-1.0, 1.0):
                cv.st.add(x + sg * w * F[i][2] + rng.gauss(0.0, 0.15), y + sg * w * F[i][3] + rng.gauss(0.0, 0.15), 0.78,
                          _tone(rng, IF_COL, 0.42, 0.72), 0.58)
    return cv


def _mt(cv, line, rng, op=0.74):
    """Mikrotübül (25 nm = 3,9 px): duvarın iki sırası, tübülin ikilileri; artı ucu biraz parlak."""
    W = nuc._walk(line, MT_STEP)
    F = _frames(W)
    n = len(W)
    for i, (x, y) in enumerate(W):
        lift = 0.14 if i > n - 5 else 0.0
        for sg in (-1.0, 1.0):
            sh = 0.5 * MT_STEP if sg > 0 else 0.0
            cv.st.add(x + sg * 1.05 * F[i][2] + sh * F[i][0], y + sg * 1.05 * F[i][3] + sh * F[i][1], 0.95,
                      r2.shade(MT_COL[(i + (sg > 0)) % 2], 0.50 + 0.26 * rng.random() + lift, 0.96), op)
    return 2 * n


def _draw_mts(L, rng):
    cv = _Cv()
    cx, cy = L["cen"]
    r0 = NM["pcm"] * S                                         # sentriyol çevresi maddenin kenarından çıkarlar
    ends = []
    for (a, t) in L["rays"]:
        line = [(cx + d * math.cos(a), cy + d * math.sin(a)) for d in (r0, t)]
        _mt(cv, line, rng)
        ends.append((cx + r0 * math.cos(a), cy + r0 * math.sin(a)))
    for pts in L["around"]:
        line = _trim(nuc._catmull(pts, False, 6), r0, 0.0)
        _mt(cv, line, rng)
        ends.append(line[0])
    return cv, ends


def _draw_stress(L, rng):
    """Aktin demetleri: koşut dört lif (7 nm); aralarında çapraz bağlar ve miyozin çubukları (dönemli)."""
    cv = _Cv()
    for (p, q) in L["stress"]:
        d = math.dist(p, q)
        tx, ty = (q[0] - p[0]) / d, (q[1] - p[1]) / d
        nx, ny = ty, -tx
        n = int(d / 1.5)
        for k in range(n + 1):
            s = d * k / n
            f = min(1.0, s / 40.0, (d - s) / 40.0)            # uçlarda incelir
            for off in (-3.0, -1.0, 1.0, 3.0):
                if rng.random() > 0.35 + 0.65 * f:
                    continue
                cv.st.add(p[0] + s * tx + off * f * nx + rng.gauss(0.0, 0.12), p[1] + s * ty + off * f * ny + rng.gauss(0.0, 0.12), 0.62,
                          _tone(rng, ACT_COL, 0.45, 0.82), 0.76)
        s = 34.0
        while s < d - 34.0:                                   # çapraz bağ kuşağı (α-aktinin) ve ardından miyozin çubuğu
            for off in (-3.0, -1.0, 1.0, 3.0):
                cv.st.add(p[0] + s * tx + off * nx, p[1] + s * ty + off * ny, 0.95, _tone(rng, "#FF8F5A", 0.6, 0.85), 0.85)
            for k in range(9):
                u = s + 14.0 + 2.6 * k
                cv.st.add(p[0] + u * tx + rng.gauss(0.0, 0.25) * nx, p[1] + u * ty + rng.gauss(0.0, 0.25) * ny, 0.82,
                          _tone(rng, "#F0705A", 0.5, 0.8), 0.8)
            s += 52.0
    return cv


# ------------------------------------------------------------------ çizim: ER ve RNA
def _draw_er(L, rng):
    """Pürüzlü ER keseleri ve dış çekirdek zarıyla süreklilik. Döner: (tuval, sayılar, hariç bölgeler)."""
    cv = _Cv()
    hw = 0.5 * NM["er_lumen"] * S
    th_j = junction()
    a_j = math.radians(th_j)
    nj, tj = (math.cos(a_j), math.sin(a_j)), (-math.sin(a_j), math.cos(a_j))
    rho = 3.0                                                 # boynun iki ucundaki yuvarlatma
    s_j = next(s for s in L["sheets"] if s["group"] == 0 and s["row"] == 0)
    s_rna = next(s for s in L["sheets"] if s["group"] == 1 and s["row"] == 0)
    r0, r1 = R_ENV + HP, sheet_r(s_j, th_j) - hw
    jc = (CX, CY)

    def local(x, y):                                          # boynun çerçevesi: (merkezden uzaklık, yanal kayma)
        return (x - jc[0]) * nj[0] + (y - jc[1]) * nj[1], (x - jc[0]) * tj[0] + (y - jc[1]) * tj[1]

    def world(r, w):
        return jc[0] + r * nj[0] + w * tj[0], jc[1] + r * nj[1] + w * tj[1]

    def in_neck_gap(x, y):                                    # kesenin iç zarının boyna açılan aralığı
        r, w = local(x, y)
        return abs(w) < hw + rho - 0.4 and abs(r - r1) < 2.0

    st = {"sheets": len(L["sheets"]), "er_ribosomes": 0, "er_membrane": 0, "er_cargo": 0}
    bound = []                                                # zara bağlı ribozomların yerleri (hariç bölge için)
    for sh in L["sheets"]:
        n = max(8, int((sh["a1"] - sh["a0"]) / 0.12))
        angs = [sh["a0"] + (sh["a1"] - sh["a0"]) * i / n for i in range(n + 1)]
        mid = [oc.pol(sheet_r(sh, a), a) for a in angs]
        out = _capsule(mid, hw, n_cap=8)
        _fill(cv, out, MAT["lumen"])
        st["er_membrane"] += _mem(cv, out, rng, closed=True, skip=in_neck_gap if sh is s_j else None)
        # ribozomlar: iki yüzde, zarın üstünde; RNA'nın yattığı yayda iç yüz polizoma ayrılır
        W = nuc._walk(mid, 6.4)
        F = _frames(W)
        for i, (x, y) in enumerate(W):
            ang = math.degrees(math.atan2(y - CY, x - CX)) % 360.0
            for sg in (-1.0, 1.0):
                if rng.random() > 0.80:
                    continue
                if sh is s_rna and sg < 0 and RNA_LAND_DEG[0] - 2.4 < ang < RNA_LAND_DEG[1] + 1.2:
                    continue
                j = rng.uniform(-1.6, 1.6)
                bx, by = x + j * F[i][0] + sg * (hw + 2.25) * F[i][2], y + j * F[i][1] + sg * (hw + 2.25) * F[i][3]
                if sh is s_j and sg < 0 and abs(local(bx, by)[1]) < hw + rho + 3.0:
                    continue
                st["er_ribosomes"] += 1
                _ribo(cv, bx, by, sg * F[i][2], sg * F[i][3], rng)
                bound.append((bx + 1.2 * sg * F[i][2], by + 1.2 * sg * F[i][3], 3.4))
        for _ in range(int(len(W) * 0.16)):                   # lümende katlanmış yük proteinleri (seyrek)
            i = int(rng.random() * len(W))
            u = rng.uniform(-0.55, 0.55) * hw
            cv.st.add(W[i][0] + u * F[i][2], W[i][1] + u * F[i][3], rng.uniform(0.6, 0.85), _tone(rng, CARGO_COL, 0.5, 0.8), 0.7)
            st["er_cargo"] += 1

    # boyun: dış çekirdek zarı keseye açılır (lümen zarın arasıyla birdir)
    walls = []
    for sg in (-1.0, 1.0):
        w0 = [world(r0 + rho - rho * math.cos(q), sg * (hw + rho - rho * math.sin(q))) for q in (0.5 * math.pi * k / 6 for k in range(7))]
        w1 = [world(r1 - rho + rho * math.sin(q), sg * (hw + rho - rho * math.cos(q))) for q in (0.5 * math.pi * k / 6 for k in range(7))]
        walls.append(w0 + w1)
    poly = [world(r0 - 1.6, -(hw + rho))] + walls[0] + [world(r1 + 1.6, -(hw + rho)), world(r1 + 1.6, hw + rho)] + walls[1][::-1] + [world(r0 - 1.6, hw + rho)]
    _fill(cv, poly, MAT["lumen"])
    for wl in walls:
        st["er_membrane"] += _mem(cv, wl, rng)
    for sg in (-1.0, 1.0):                                    # boynun iki yanında birer ribozom
        bx, by = world(0.5 * (r0 + r1) + sg * 3.0, sg * (hw + 2.25))
        _ribo(cv, bx, by, sg * tj[0], sg * tj[1], rng)
        bound.append((bx, by, 4.0))
        st["er_ribosomes"] += 1
    # dış çekirdek zarı da pürüzlü ER'dir: porların arasında, sitoplazma yüzünde ribozomlar
    P = nuc.pores()
    clear = (r4.PORE_HOLE_NM + 0.5 * r4.PNS_NM) * S + 6.0      # por ağzından bu kadar uzakta başlar
    for p, q in zip(P, P[1:] + P[:1]):
        a0 = p["a"] + clear / R_ENV
        a1 = q["a"] - clear / R_ENV + (2.0 * math.pi if q["i"] < p["i"] else 0.0)
        m = int((a1 - a0) * R_ENV / 6.4)
        for k in range(m + 1):
            if rng.random() > 0.62:
                continue
            a = a0 + (a1 - a0) * (k + rng.uniform(-0.2, 0.2)) / max(1, m)
            deg = math.degrees(a) % 360.0
            if abs((deg - th_j + 180.0) % 360.0 - 180.0) * math.pi / 180.0 * R_ENV < hw + rho + 4.0:
                continue
            bx, by = oc.pol(r0 + 2.25, deg)
            _ribo(cv, bx, by, math.cos(a), math.sin(a), rng)
            bound.append((bx + 1.2 * math.cos(a), by + 1.2 * math.sin(a), 3.4))
            st["onm_ribosomes"] = st.get("onm_ribosomes", 0) + 1
    keep_out = bound + [(*world(r0 + (r1 - r0) * k / 6.0, 0.0), hw + rho + 2.0) for k in range(7)]
    st["junction_deg"] = round(th_j, 2)
    return cv, st, keep_out


def _draw_ser(L, rng):
    """Düz ER: boru ağı; borular kavşaklarda birleşir (zar yalnız dış çevrede çizilir), ribozom yok."""
    cv = _Cv()
    nodes, edges, _c = L["ser"]
    hw = 0.5 * NM["er_lumen"] * S
    curves = []
    for (i, j) in edges:
        (x0, y0), (x1, y1) = nodes[i], nodes[j]
        d = math.hypot(x1 - x0, y1 - y0)
        b = rng.uniform(-0.12, 0.12) * d                      # boru hafifçe eğri
        nx, ny = (y1 - y0) / d, -(x1 - x0) / d
        curves.append([(x0 + (x1 - x0) * t + 4.0 * b * t * (1.0 - t) * nx, y0 + (y1 - y0) * t + 4.0 * b * t * (1.0 - t) * ny) for t in (k / 10.0 for k in range(11))])
    for c in curves:
        cv.fill.append(f'<path d="M{"L".join(f"{x:.1f},{y:.1f}" for x, y in c)}" fill="none" stroke="{MAT["lumen"]}" stroke-width="{2.0 * hw:.2f}" '
                       f'stroke-linecap="round" stroke-linejoin="round"/>')
    n = 0
    for k, c in enumerate(curves):
        others = curves[:k] + curves[k + 1:]
        F = _frames(c)
        for sg in (-1.0, 1.0):
            side = [(p[0] + sg * hw * F[i][2], p[1] + sg * hw * F[i][3]) for i, p in enumerate(c)]
            n += _mem(cv, side, rng, skip=lambda x, y: any(_poly_d((x, y), o) < hw - 0.3 for o in others))
    used = sorted({i for e in edges for i in e})
    for i in used:                                            # kavşak ve uçlarda yuvarlak kapanış
        n += _mem(cv, _ring(nodes[i][0], nodes[i][1], hw), rng, closed=True, skip=lambda x, y: any(_poly_d((x, y), o) < hw - 0.3 for o in curves))
    return cv, {"ser_tubes": len(curves), "ser_membrane": n}


def _draw_rna(L, rng):
    """Pordan çıkan RNA: bir ER kesesinin iç yüzüne yatar, ribozomlar dizilir; lümene uzayan zincirler okuma yönünde uzar."""
    cv = _Cv()
    T = ostyle.thread()
    hw = 0.5 * NM["er_lumen"] * S
    sh = next(s for s in L["sheets"] if s["group"] == 1 and s["row"] == 0)
    (ex, ey), (qx, qy) = nuc.export_end()
    r_m = lambda a: sheet_r(sh, a) - hw - 5.4                 # ipliğin yarıçapı: küçük alt birimlerin ucundan
    a0, a1 = RNA_LAND_DEG
    ctrl = [(qx, qy), (ex, ey), oc.pol(R_ENV + 17.0, nuc.RNA_PORE_DEG + 0.55), oc.pol(0.5 * (R_ENV + 17.0 + r_m(a0 - 1.4)), a0 - 2.3), oc.pol(r_m(a0 - 1.0), a0 - 1.0)]
    ctrl += [oc.pol(r_m(a), a) for a in (a0 + (a1 - a0) * k / 24.0 for k in range(25))]
    line = nuc._walk(nuc._catmull(ctrl, False, 8)[8:], 2.0)   # ilk parça (porun içi) owl_nuc'un çizdiği kısımdır
    n_free = int(math.dist(ctrl[1], ctrl[4]) / 2.0) + 2       # pordan keseye dek olan kısım (nokta sayısı)
    n = 0
    for i, (x, y) in enumerate(line):
        cv.st.add(x + rng.gauss(0.0, 0.28), y + rng.gauss(0.0, 0.28), threads.RNA_DOT[1] * T["rna_dot"] * (0.85 + 0.30 * rng.random()),
                  r2.shade(RNA_COL, 0.62 + 0.30 * rng.random(), 0.95), 0.86)
        n += 1
        on_er = i > n_free                                    # kesenin üstünde ışık kısılır: ribozomlar okunur
        if i % (6 if on_er else 3) == 0:
            _glow(cv, x, y, threads.RNA_GLOW[0] * T["rna_glow_r"] * (0.7 if on_er else 1.0), RNA_COL, threads.RNA_GLOW[1] * T["rna_glow"] * (0.5 if on_er else 1.0))
    cap = line[-1]                                            # 5′ ucu: başlık ve ona tutunan protein
    cv.st.add(cap[0], cap[1], 1.35, r2.shade(PROT_COL, 0.8, 0.96), 0.92)
    n_r = int((a1 - a0) * math.pi / 180.0 * sheet_r(sh, 0.5 * (a0 + a1)) / 15.5)
    keep_out = [(x, y, 6.0) for (x, y) in line[::3]]
    for j in range(n_r):                                      # j = 0: 5′ ucundaki (yeni başlamış) ribozom
        a = a1 - 0.35 - (a1 - a0 - 0.7) * j / (n_r - 1.0)
        ar = math.radians(a)
        rc = sheet_r(sh, a)
        bx, by = oc.pol(rc - hw - 2.25, a)
        n += _ribo(cv, bx, by, -math.cos(ar), -math.sin(ar), rng, op=0.95)
        m = 1 + (7 * j) // max(1, n_r - 1)                    # lümene uzayan zincir: 3′ uca doğru uzar
        u, v = 0.0, -0.45 * hw
        for _ in range(m):
            x, y = oc.pol(rc + v, a + math.degrees(u / rc))
            cv.st.add(x, y, 0.72, _tone(rng, CARGO_COL, 0.6, 0.92), 0.92)
            u, v = u + rng.uniform(0.9, 1.5) * rng.choice((-1.0, 1.0, 1.0)), max(-0.6 * hw, min(0.6 * hw, v + rng.uniform(0.5, 1.3)))
            n += 1
    return cv, {"rna_dots": n, "rna_ribosomes": n_r, "rna_len_px": round(2.0 * len(line), 0)}, keep_out


# ------------------------------------------------------------------ çizim: Golgi, sentrozom
def _draw_golgi(L, rng, occ):
    """Golgi şeridi: yığınlar (altı kese; giriş yüzü sentrozoma bakar), komşu yığınları bağlayan borular, kesecikler,
    çıkış yüzünden zara giden taşıyıcılar."""
    cv = _Cv()
    gw, gp = GOLGI_DRAW_W * NM["golgi_w"] * S, NM["golgi_pitch"] * S
    h0 = 0.5 * NM["golgi_lumen"] * S
    st = {"golgi_stacks": len(L["golgi"]), "golgi_vesicles": 0, "golgi_dots": 0}
    keep_out = []
    blocked = [q for q in occ if q[3] not in ("golgi", "cen")]
    mids = []                                                 # [yığın][kese] → eksen
    for (sx, sy, a) in L["golgi"]:
        tx, ty, ux, uy = -math.sin(a), math.cos(a), math.cos(a), math.sin(a)
        row = []
        for k in range(6):
            off = (k - 2.5) * gp
            wk = 1.0 - 0.06 * abs(k - 2.5)
            us = [-0.5 + i / 28.0 for i in range(29)]
            row.append([(sx + ux * (off + 0.10 * gw * (4.0 * u * u - 0.5)) + tx * u * gw * wk, sy + uy * (off + 0.10 * gw * (4.0 * u * u - 0.5)) + ty * u * gw * wk) for u in us])
        mids.append(row)
    for i in range(len(mids) - 1):                            # şerit: komşu yığınların eş keseleri ince borularla bağlıdır
        for k in (1, 4):
            p, q = mids[i][k][-1], mids[i + 1][k][0]
            m = (0.5 * (p[0] + q[0]) + rng.uniform(-2.0, 2.0), 0.5 * (p[1] + q[1]) + rng.uniform(-2.0, 2.0))
            tube = nuc._catmull([mids[i][k][-3], p, m, q, mids[i + 1][k][2]], False, 6)[6:-6]
            _fill(cv, _capsule(tube, h0, n_cap=4), oc.mix(MAT["golgi"][0], MAT["golgi"][1], k / 5.0))
            F = _frames(tube)
            for sg in (-1.0, 1.0):
                st["golgi_dots"] += _mem(cv, [(t[0] + sg * h0 * F[j][2], t[1] + sg * h0 * F[j][3]) for j, t in enumerate(tube)][2:-2], rng, step=1.25, rad=0.70,
                                         tone=(0.50, 0.84))
    for row in mids:
        for k, mid in enumerate(row):
            out = _capsule(mid, h0, n_cap=6, hw_of=lambda u: h0 + 1.25 * abs(2.0 * u - 1.0) ** 5)     # kenarlar şişkin
            _fill(cv, out, oc.mix(MAT["golgi"][0], MAT["golgi"][1], k / 5.0))
            st["golgi_dots"] += _mem(cv, out, rng, closed=True, step=1.25, rad=0.70, tone=(0.50, 0.84))
            for _ in range(1 + k):                            # yük: çıkış yüzüne doğru artar
                i = int(rng.uniform(0.1, 0.9) * len(mid))
                cv.st.add(mid[i][0] + rng.gauss(0.0, 0.3), mid[i][1] + rng.gauss(0.0, 0.3), 0.7, _tone(rng, CARGO_COL, 0.55, 0.9), 0.85)
                st["golgi_dots"] += 1
    body = [p for row in mids for mid in row for p in mid[::2]]
    rv = 0.5 * NM["vesicle"] * S
    got = []
    for (sx, sy, a) in L["golgi"]:
        tx, ty, ux, uy = -math.sin(a), math.cos(a), math.cos(a), math.sin(a)
        n0, tries = len(got), 0
        while len(got) - n0 < 9 and tries < 600:              # kesecikler: iki yüzün önünde ve kenarlarda
            tries += 1
            u, sg = rng.uniform(-0.62, 0.62), rng.choice((-1.0, 1.0))
            d = sg * (3.3 * gp + rng.uniform(10.0, 30.0)) + 0.10 * gw * (4.0 * u * u - 0.5)
            x, y = sx + tx * u * gw + ux * d, sy + ty * u * gw + uy * d
            if (any(math.hypot(x - q[0], y - q[1]) < rv + q[2] + 3.0 for q in blocked) or any(math.hypot(x - g[0], y - g[1]) < 2.0 * rv + 2.5 for g in got)
                    or any(math.hypot(x - p[0], y - p[1]) < rv + 5.5 for p in body)):
                continue
            got.append((x, y))
            st["golgi_dots"] += _vesicle(cv, x, y, rv, rng, MAT["vesicle"], CARGO_COL if sg > 0 else None, 1)
            keep_out.append((x, y, rv + 2.0))
    st["golgi_vesicles"] = len(got)
    for (x, y, R) in L["sec"]:                                # taşıyıcılar: yükle dolu, zara doğru
        _disc(cv, x, y, R, MAT["carrier"])
        st["golgi_dots"] += _mem(cv, _ring(x, y, R), rng, closed=True)
        for _ in range(int(R * R * 0.16)):
            b, d = rng.random() * 6.283, (R - 2.0) * math.sqrt(rng.random())
            cv.st.add(x + d * math.cos(b), y + d * math.sin(b), rng.uniform(0.7, 1.1), _tone(rng, CARGO_COL, 0.5, 0.92), 0.85)
            st["golgi_dots"] += 1
    return cv, st, keep_out


def _draw_centrosome(L, rng, mt_ends):
    """Sentrozom: ana sentriyol yandan (dokuz üçlünün görünen beşi), yavru sentriyol karşıdan (dokuz üçlü çark)."""
    cv = _Cv()
    cx, cy = L["cen"]
    Rp = NM["pcm"] * S
    cw, cl = (v * S for v in NM["centriole"])
    body = "#2E2430"
    _glow(cv, cx, cy, 1.45 * Rp, PCM_COL, 0.30)
    n = 0
    for _ in range(300):                                      # sentriyol çevresi madde: düzensiz iskele proteinleri
        a, d = rng.random() * 6.283, Rp * rng.random() ** 0.7
        cv.st.add(cx + d * math.cos(a), cy + d * math.sin(a), rng.uniform(0.55, 0.95), _tone(rng, PCM_COL, 0.4, 0.8), 0.55)
        n += 1
    for (x, y) in mt_ends:                                    # mikrotübüllerin çıktığı halkalar (γ-tübülin)
        for k in range(6):
            b = 6.283 * k / 6.0
            cv.st.add(x + 2.0 * math.cos(b), y + 2.0 * math.sin(b), 0.85, _tone(rng, "#FF8F5A", 0.6, 0.9), 0.9)
            n += 1
    # ana sentriyol (yandan): koyu gövde, üstünde görünen beş üçlü (çeperde sıklaşır), iki uçta halka
    rot = math.radians(28.0)
    mx, my = cx - 0.12 * cl, cy - 0.10 * cl
    ex, ey, fx, fy = math.cos(rot), math.sin(rot), -math.sin(rot), math.cos(rot)
    Rc = 0.5 * cw
    P = lambda s_, o_: (mx + s_ * ex + o_ * fx, my + s_ * ey + o_ * fy)
    _fill(cv, [P(-0.5 * cl, -Rc), P(0.5 * cl, -Rc), P(0.5 * cl, Rc), P(-0.5 * cl, Rc)], body, 0.96)
    for j in (-2, -1, 0, 1, 2):
        off = 0.94 * Rc * math.sin(math.radians(40.0 * j))
        k, s_ = 0, -0.5 * cl + 1.2
        while s_ <= 0.5 * cl - 1.0:
            x, y = P(s_, off + 0.035 * s_)                    # hafif burgu
            cv.st.add(x, y, 1.22 if j else 1.32, r2.shade(MT_COL[k % 2], 0.55 + 0.3 * rng.random(), 0.96), 0.94)
            s_ += 2.36
            k += 1
            n += 1
    for s_ in (-0.5 * cl, 0.5 * cl):                          # iki uç
        for k in range(11):
            x, y = P(s_, -Rc + 2.0 * Rc * k / 10.0)
            cv.st.add(x, y, 0.8, _tone(rng, MT_COL[0], 0.45, 0.7), 0.85)
            n += 1
    for sg in (-1.0, 1.0):                                    # uzak uçtaki çıkıntılar (ana sentriyolün işareti)
        for k in range(4):
            x, y = P(0.5 * cl - 7.0 + 1.7 * k, sg * (Rc + 1.4 + 1.6 * k))
            cv.st.add(x, y, 0.9, _tone(rng, PCM_COL, 0.6, 0.9), 0.9)
            n += 1
    # yavru sentriyol (karşıdan): ana sentriyolün yakın ucunun yanında, ona dik; dokuz üçlü çark
    dx, dy = P(-0.5 * cl + 0.30 * cw, Rc + 0.68 * cw)
    _disc(cv, dx, dy, Rc + 1.6, body, 0.96)
    for k in range(9):
        b = 6.283 * k / 9.0
        for tub in range(3):                                  # A, B, C tüpleri: içten dışa, eğik dizili
            rr, bb = Rc - 4.0 + 1.6 * tub, b + 0.17 * tub
            cv.st.add(dx + rr * math.cos(bb), dy + rr * math.sin(bb), 1.38, r2.shade(MT_COL[tub % 2], 0.62 + 0.25 * rng.random(), 0.96), 0.95)
            n += 1
        for q in (0.30, 0.52, 0.74):                          # çarkın kolları
            cv.st.add(dx + q * (Rc - 4.6) * math.cos(b), dy + q * (Rc - 4.6) * math.sin(b), 0.55, _tone(rng, PCM_COL, 0.5, 0.8), 0.75)
            n += 1
    cv.st.add(dx, dy, 1.3, r2.shade(PCM_COL, 0.75, 0.96), 0.9)
    return cv, {"centrosome_dots": n + 1, "centriole_px": (round(cw, 1), round(cl, 1)), "daughter": (dx, dy)}


# ------------------------------------------------------------------ çizim: kesecikli organeller
def _granules(cv, x, y, R, n, rng, col, rad=(0.6, 1.0), tone=(0.45, 0.85), op=0.72, core=1.0):
    for _ in range(n):
        a, d = rng.random() * 6.283, (R - 1.8) * rng.random() ** (0.5 * core)
        cv.st.add(x + d * math.cos(a), y + d * math.sin(a), rng.uniform(*rad), _tone(rng, col, *tone), op)
    return n


def _lysosome(cv, x, y, R, rng):
    _disc(cv, x, y, R, MAT["lyso"])
    n = _mem(cv, _ring(x, y, R), rng, closed=True)
    n += _granules(cv, x, y, R, int(R * R * 0.20), rng, ENZYME_COL)
    for _ in range(2):                                        # sindirilen zar artıkları
        a, d, rr = rng.random() * 6.283, 0.45 * R * rng.random(), rng.uniform(3.0, 5.0)
        ox, oy = x + d * math.cos(a), y + d * math.sin(a)
        b0 = rng.random() * 6.283
        for k in range(7):
            cv.st.add(ox + rr * math.cos(b0 + 0.45 * k), oy + rr * math.sin(b0 + 0.45 * k), 0.62, _tone(rng, LIPID, 0.45, 0.7), 0.7)
            n += 1
    for k in range(8):                                        # zardaki proton pompaları
        b = 6.283 * (k + rng.uniform(-0.25, 0.25)) / 8.0
        cv.st.add(x + (R + 1.7) * math.cos(b), y + (R + 1.7) * math.sin(b), 0.95, _tone(rng, r4.COL["ATPS"]["F"], 0.6, 0.9), 0.9)
        n += 1
    return n


def _draw_organelles(L, rng):
    """Lizozomlar, peroksizomlar, içe alım yolu, lipit damlaları, otofagozom. Döner: (tuval, sayılar, hariç bölgeler)."""
    cv = _Cv()
    st = {"lysosomes": 0, "peroxisomes": 0, "organelle_dots": 0}
    keep_out = []
    n = 0
    E = L["endo"]
    for (x, y, R) in L["lyso"] + [E["lyso_e"]]:
        n += _lysosome(cv, x, y, R, rng)
        st["lysosomes"] += 1
    for (x, y, R) in L["perox"]:                              # peroksizom: tek zar, ince tanecikli; ortası yoğun
        _disc(cv, x, y, R, MAT["perox"])
        n += _mem(cv, _ring(x, y, R), rng, closed=True)
        n += _granules(cv, x, y, R, int(R * R * 0.16), rng, "#FFC46B", rad=(0.5, 0.82), op=0.62)
        n += _granules(cv, x, y, 0.5 * R, int(R * R * 0.10), rng, "#FFC46B", rad=(0.5, 0.85), tone=(0.55, 0.9), op=0.7)
        st["peroxisomes"] += 1
    for (x, y, R) in L["drop"]:                               # lipit damlası: tek katlı zar, yağ dolu iç
        _disc(cv, x, y, R, MAT["drop"])
        _glow(cv, x - 0.25 * R, y - 0.25 * R, 0.8 * R, "#F3D9A4", 0.22)
        n += _mem(cv, _ring(x, y, R), rng, closed=True, step=2.1, rad=0.74, op=0.8)
        n += _granules(cv, x, y, R, int(R * R * 0.05), rng, LIPID_TAIL, rad=(0.55, 0.9), tone=(0.5, 0.8), op=0.5)
        for k in range(9):                                    # yüzeydeki kılıf proteinleri
            b = 6.283 * (k + rng.uniform(-0.3, 0.3)) / 9.0
            cv.st.add(x + (R + 1.5) * math.cos(b), y + (R + 1.5) * math.sin(b), 1.0, _tone(rng, PROT_COL, 0.55, 0.85), 0.85)
            n += 1
    # içe alım yolu
    ri = 0.5 * NM["ilv"] * S
    ht = 0.5 * 52.0 * S                                       # endozom borusunun yarı eni (≈ 52 nm; seçim)
    for (x, y, R) in L["mvb"] + [E["mvb"]]:                   # çok kesecikli cisim: içinde kesecikler
        _disc(cv, x, y, R, MAT["endo"])
        n += _mem(cv, _ring(x, y, R), rng, closed=True)
        got, tries = [], 0
        while len(got) < 9 and tries < 300:
            tries += 1
            a, d = rng.random() * 6.283, (R - ri - 2.5) * math.sqrt(rng.random())
            p = (x + d * math.cos(a), y + d * math.sin(a))
            if all(math.dist(p, g) > 2.0 * ri + 1.5 for g in got):
                got.append(p)
                n += _vesicle(cv, p[0], p[1], ri, rng, "#5A3450", ENDO_CARGO, 2, step=1.25)
        n += _granules(cv, x, y, R, 14, rng, ENDO_CARGO, rad=(0.6, 0.9), op=0.75)
    for (x, y, R) in L["ee"] + [E["ee"]]:                     # erken endozom: gövde ve geri dönüşüm boruları
        _disc(cv, x, y, R, MAT["endo"])
        tubes = []
        b0 = rng.random() * 6.283
        for k in range(2):
            b = b0 + 2.3 * k + rng.uniform(-0.3, 0.3)
            ln, bend = rng.uniform(15.0, 23.0), rng.uniform(-0.6, 0.6)
            tube = [(x + (R - 2.0 + ln * t) * math.cos(b + bend * t), y + (R - 2.0 + ln * t) * math.sin(b + bend * t)) for t in (i / 8.0 for i in range(9))]
            tubes.append(tube)
            _fill(cv, _capsule(tube, ht, n_cap=6, hw_of=lambda u: ht + 1.3 * u ** 4), MAT["endo"])
            keep_out += [(u, v, 7.0) for (u, v) in tube[2:]]
        n += _mem(cv, _ring(x, y, R), rng, closed=True, skip=lambda u, v: any(_poly_d((u, v), t) < ht - 0.3 for t in tubes))
        for t in tubes:
            n += _mem(cv, _capsule(t, ht, n_cap=6, hw_of=lambda u: ht + 1.3 * u ** 4), rng, closed=True, skip=lambda u, v: math.hypot(u - x, v - y) < R - 0.3)
        n += _granules(cv, x, y, R, 16, rng, ENDO_CARGO, rad=(0.6, 0.95), op=0.78)
    x, y, R = E["ccv"]                                        # kaplı kesecik: zardan yeni kopmuş; içinde yük
    tx, ty = math.cos(E["ray"][0]), math.sin(E["ray"][0])
    n += r4.draw_part(cv, "CCV", x, y, (tx, ty), (ty, -tx), 0.1 * S, rng, tone=1.0, dot_px=1.5, lit=0.0, lift=0.40, dot_min=0.60, kdot=1.0, soft=0.0)
    cv.st.add(x, y, 1.1, r2.shade(ENDO_CARGO, 0.75, 0.96), 0.9)
    # otofagozom: çift zar; içinde eski bir mitokondri ve birkaç ribozom
    for (x, y, R) in L["auto"]:
        _disc(cv, x, y, R, MAT["auto"])
        n += _mem(cv, _ring(x, y, R), rng, closed=True)
        n += _mem(cv, _ring(x, y, R - 3.4), rng, closed=True, rad=0.76)
        b = 0.6
        half = 10.0
        m = mito.build([(x - half * math.cos(b), y - half * math.sin(b)), (x + half * math.cos(b), y + half * math.sin(b))], rng, width_nm=400.0, vis=0.72)
        cv.fill += m["fills"]
        cv.glow += m["glows"]
        for (u, v, rr, col, op) in m["dots"]:
            cv.st.add(u, v, rr, col, op)
        n += len(m["dots"])
        for k in range(9):
            a2 = b + 1.571 + (0.55 if k % 2 else -0.55) * rng.random() + (3.1416 if k > 4 else 0.0)
            d = R - 10.0 - 6.0 * rng.random()
            n += _ribo(cv, x + d * math.cos(a2), y + d * math.sin(a2), math.cos(a2 + 1.0), math.sin(a2 + 1.0), rng, op=0.7)
    st["organelle_dots"] = n
    return cv, st, keep_out


def _draw_mitos(L, rng):
    cv = _Cv()
    R = 0.5 * NM["mito_w"] * S
    st = {"mitochondria": 0, "mito_dots": 0, "mito_area": 0.0, "mito_len_px": [], "cristae": 0, "mito_dna": 0}
    for axis in L["mitos"]:
        line = _trim([(q[0], q[1]) for q in axis], R, R)      # plandaki boy bütün organelin boyudur: eksen iki uçtan yarıçap kadar kısalır
        m = mito.build(line, rng)
        cv.fill += m["fills"]
        cv.glow += m["glows"]
        for (x, y, rr, col, op) in m["dots"]:
            cv.st.add(x, y, rr, col, op)
        st["mitochondria"] += 1
        st["mito_dots"] += len(m["dots"])
        st["mito_area"] += 2.0 * R * m["length"] + math.pi * R * R
        st["mito_len_px"].append(m["length"] + 2.0 * R)
        st["cristae"] += m["stats"]["cristae"]
        st["mito_dna"] += m["stats"]["dna"]
    return cv, st


# ------------------------------------------------------------------ çizim: ribozomlar, polizomlar, simgesel moleküller
def _draw_ribosomes(L, rng, keep_out):
    cv = _Cv()
    occ = L["occ"]
    # polizomlar: bir mRNA üzerinde dizili ribozomlar; zincirler 5′ uçtan 3′ uca doğru uzar
    polys, tries = [], 0
    while len(polys) < N_POLYSOME and tries < 20000:
        tries += 1
        d, a = math.sqrt(rng.random() * (1680.0 ** 2 - 1030.0 ** 2) + 1030.0 ** 2), rng.random() * 360.0
        x, y = oc.pol(d, a)
        if any(math.hypot(x - q[0], y - q[1]) < 36.0 + q[2] for q in occ) or any(math.hypot(x - q[0], y - q[1]) < 36.0 + q[2] for q in keep_out):
            continue
        if any(math.hypot(x - p[0], y - p[1]) < 84.0 for p in polys):
            continue
        polys.append((x, y))
    n_ribo = 0
    for (x, y) in polys:
        m = rng.randint(6, 10)
        h, kap, ph = rng.random() * 6.283, rng.uniform(0.003, 0.014) * rng.choice((-1.0, 1.0)), rng.random() * 6.283
        ln = 11.5 * (m - 1) + 14.0
        px_, py_ = x - 0.5 * ln * math.cos(h) * 0.8, y - 0.5 * ln * math.sin(h) * 0.8
        path = []
        for _ in range(int(ln / 1.5) + 1):
            path.append((px_, py_))
            px_, py_, h = px_ + 1.5 * math.cos(h), py_ + 1.5 * math.sin(h), h + 1.5 * (kap + 0.012 * math.sin(ph + 0.07 * len(path)))
        F = _frames(path)
        for i, (u, v) in enumerate(path):
            cv.st.add(u + rng.gauss(0.0, 0.15), v + rng.gauss(0.0, 0.15), 0.62, _tone(rng, RNA_COL, 0.55, 0.9), 0.85)
        cv.st.add(path[0][0], path[0][1], 1.15, r2.shade(PROT_COL, 0.8, 0.96), 0.9)          # 5′ başlığı
        for j in range(m):
            i = min(len(path) - 1, int((5.0 + 11.5 * j) / 1.5))
            u, v = path[i]
            _ribo(cv, u + 0.9 * F[i][2], v + 0.9 * F[i][3], -F[i][2], -F[i][3], rng, op=0.92)
            n_ribo += 1
            cxn, cyn = u + 2.9 * F[i][2], v + 2.9 * F[i][3]
            for _k in range((6 * j) // max(1, m - 1)):        # uzayan zincir
                cv.st.add(cxn, cyn, 0.62, _tone(rng, PROT_COL, 0.55, 0.9), 0.85)
                cxn, cyn = cxn + rng.uniform(0.6, 1.2) * F[i][2] + rng.gauss(0.0, 0.7) * F[i][0], cyn + rng.uniform(0.6, 1.2) * F[i][3] + rng.gauss(0.0, 0.7) * F[i][1]
    # serbest ribozomlar
    n_free = 0
    blocked = keep_out + [(p[0], p[1], 42.0) for p in polys] + [(q[0], q[1], q[2] - 4.0) for q in occ if q[3] == "mol"]
    for (x, y) in L["dust"]:
        if any(math.hypot(x - q[0], y - q[1]) < q[2] + 2.5 for q in blocked):
            continue
        a = rng.random() * 6.283
        _ribo(cv, x, y, math.cos(a), math.sin(a), rng, op=0.78)
        n_free += 1
    return cv, {"polysomes": len(polys), "polysome_ribosomes": n_ribo, "free_ribosomes": n_free, "polysome_at": polys}


def _draw_molecules(L, rng):
    """Simgesel moleküller: gerçek yapılarından (ağır atomlar ya da omurga izi), gerçek boylarından büyük. Daha önce
    (R1, R2) görüldükleri için yalın ve sönük."""
    cv = _Cv()
    small, big = _data()
    rad = {"C": 0.80, "N": 0.78, "O": 0.75, "P": 1.05, "S": 1.0}
    n, count = 0, {}
    i_aa = i_ion = 0
    for (x, y, kind, rot) in L["mols"]:
        c, s = math.cos(math.radians(rot)), math.sin(math.radians(rot))
        count[kind] = count.get(kind, 0) + 1
        if kind in ("atp", "glc", "aa"):
            key = "ATP" if kind == "atp" else "GLC" if kind == "glc" else AA[i_aa % len(AA)]
            i_aa += kind == "aa"
            for (el, ax, ay, az) in sorted(small[key], key=lambda q: q[3]):
                cv.st.add(x + MOL_S * (ax * c - ay * s), y + MOL_S * (ax * s + ay * c), rad.get(el, 0.8) * MOL_S, r1.shade(el, 0.58 + 0.12 * rng.random(), 0.9), 0.86)
                n += 1
        elif kind == "ion":
            el = IONS[i_ion % len(IONS)]
            i_ion += 1
            cv.st.add(x, y, 1.5, r1.shade(el, 0.66, 0.95), 0.8)
            n += 1
        else:
            key, col, every = {"trna": ("TRNA", RNA_COL, 2), "act": ("ACTIN", ACT_COL, 4), "ub": ("UBQ", PROT_COL, 1)}[kind]
            for (ax, ay, _az) in big[key][::every]:
                cv.st.add(x + MAC_S * (ax * c - ay * s), y + MAC_S * (ax * s + ay * c), 0.76, _tone(rng, col, 0.5, 0.82), 0.82)
                n += 1
    return cv, {"molecules": len(L["mols"]), "molecule_dots": n, "molecule_kinds": count}


# ------------------------------------------------------------------ kurulum
def _build():
    if "built" in _C:
        return _C["built"]
    L = plan()
    rng = lambda k: random.Random(SEED + k)
    stats = {}
    g_if = _draw_ifs(L, rng(1))
    g_mt, mt_ends = _draw_mts(L, rng(2))
    g_act = _draw_stress(L, rng(3))
    g_er, st, keep = _draw_er(L, rng(4))
    stats.update(st)
    g_ser, st = _draw_ser(L, rng(5))
    stats.update(st)
    g_rna, st, k2 = _draw_rna(L, rng(6))
    stats.update(st)
    g_gol, st, k3 = _draw_golgi(L, rng(7), L["occ"])
    stats.update(st)
    g_cen, st = _draw_centrosome(L, rng(8), mt_ends)
    stats.update(st)
    g_org, st, k4 = _draw_organelles(L, rng(9))
    stats.update(st)
    g_mit, st = _draw_mitos(L, rng(10))
    stats.update(st)
    g_rib, st = _draw_ribosomes(L, rng(11), keep + k2 + k3 + k4)
    stats.update(st)
    g_mol, st = _draw_molecules(L, rng(12))
    stats.update(st)
    order = (("CYT-if", g_if), ("CYT-mt", g_mt), ("CYT-actin", g_act), ("CYT-er", g_er), ("CYT-ser", g_ser), ("CYT-rna", g_rna), ("CYT-golgi", g_gol),
             ("CYT-centrosome", g_cen), ("CYT-organelles", g_org), ("CYT-mito", g_mit), ("CYT-ribosomes", g_rib), ("CYT-molecules", g_mol))
    stats["groups"] = {gid: len(cv.st) for gid, cv in order}
    stats["dots"] = sum(stats["groups"].values())
    stats["filaments"] = {"if": len(L["ifs"]), "mt": len(L["rays"]) + len(L["around"]), "stress": len(L["stress"])}
    _C["built"] = {"groups": [_emit(gid, cv) for gid, cv in order], "stats": stats}
    return _C["built"]


def ground():
    """Sitoplazmanın mat zemini: dış çekirdek zarından hücre zarının yerine dek. Halkalardan önce çizilir."""
    r0, r1 = R_ENV + HP, R_PM
    g = (f'<g id="CYT-ground"><path fill-rule="evenodd" fill="{MAT_CYT}" d="M{CX + r1} {CY} A{r1} {r1} 0 1 0 {CX - r1} {CY} A{r1} {r1} 0 1 0 {CX + r1} {CY}Z '
         f'M{CX + r0:.2f} {CY} A{r0:.2f} {r0:.2f} 0 1 0 {CX - r0:.2f} {CY} A{r0:.2f} {r0:.2f} 0 1 0 {CX + r0:.2f} {CY}Z"/></g>')
    return "", g


def defs():
    _build()
    return mito.defs() + "".join(f'<radialGradient id="{gid}"><stop offset="0%" stop-color="{col}" stop-opacity="{0.9 if strong else 0.7}"/>'
                                 f'<stop offset="{55 if strong else 45}%" stop-color="{col}" stop-opacity="{0.42 if strong else 0.28}"/>'
                                 f'<stop offset="100%" stop-color="{col}" stop-opacity="0"/></radialGradient>' for gid, col, strong in sorted(_GLOWS))


def facts():
    """Yer ve ölçü denetimi için sayılar."""
    B = _build()["stats"]
    L = plan()
    area = math.pi * (R_PM ** 2 - (R_ENV + HP) ** 2)
    rad = lambda x, y: math.hypot(x - CX, y - CY)
    rr = [rad(q[0], q[1]) + (q[2] if q[3] != "mol" else 0.0) for q in L["occ"]] + [rad(q[0], q[1]) - q[2] for q in L["occ"]]
    return {"scale_px_um": round(1000.0 * S, 1), "band": (round(R_ENV + HP, 1), R_PM), "dots": B["dots"], "groups": B["groups"],
            "mitochondria": B["mitochondria"], "mito_share": round(B["mito_area"] / area, 3),
            "mito_len_px": (round(min(B["mito_len_px"]), 0), round(max(B["mito_len_px"]), 0)), "mito_w_px": round(NM["mito_w"] * S, 1),
            "cristae": B["cristae"], "er_sheets": B["sheets"], "er_ribosomes": B["er_ribosomes"], "onm_ribosomes": B["onm_ribosomes"], "junction_deg": B["junction_deg"],
            "rna_ribosomes": B["rna_ribosomes"], "ser_tubes": B["ser_tubes"], "golgi": (B["golgi_stacks"], B["golgi_vesicles"]),
            "lysosomes": B["lysosomes"], "peroxisomes": B["peroxisomes"], "filaments": B["filaments"],
            "ribosomes": (B["free_ribosomes"], B["polysomes"], B["polysome_ribosomes"]), "molecules": B["molecule_kinds"],
            "px": {k: round(NM[k] * S, 1) for k in ("er_lumen", "golgi_w", "golgi_pitch", "lyso", "perox", "mvb", "ee", "vesicle", "carrier", "droplet", "autophagosome", "ribo", "mt")},
            "objects_r": (round(min(rr), 1), round(max(rr), 1))}


def layout():
    return {"items": []}


def view_point(key):
    """Yakın plan için görüş noktaları: CEN (sentrozom ve Golgi), ER (süreklilik), RNA (ER'deki polizom), SER, MITO, ENDO,
    AUTO, DROP."""
    L = plan()
    if key == "CEN":
        return L["cen"]
    if key == "GOLGI":
        return L["golgi"][2][:2]
    if key == "ER":
        return oc.pol(R_ENV + 40.0, junction())
    if key == "RNA":
        return oc.pol(R_ENV + 26.0, 0.5 * (nuc.RNA_PORE_DEG + RNA_LAND_DEG[1]))
    if key == "SER":
        return L["ser"][2]
    if key == "MITO":
        q = L["mitos"][0]
        return q[len(q) // 2][:2]
    if key == "ENDO":
        return L["endo"]["mvb"][:2]
    if key == "AUTO":
        return L["auto"][0][:2]
    if key == "DROP":
        return L["drop"][0][:2]
    return oc.pol(0.5 * (R_ENV + R_PM), 0.0)


def build(info=None, text=True):
    B = _build()
    if info is not None:
        info.update(stats=B["stats"], dots=B["stats"]["dots"])
    return "\n".join(['<g id="CYT">', *B["groups"], "</g>"])
