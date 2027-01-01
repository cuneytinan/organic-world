# -*- coding: utf-8 -*-
"""
owl_nuc.py — yeni düzen (hücre portresi), 2. ve 3. adım: çekirdeğin içi (647,3–1000 px) ve çekirdek zarı (1000 px)

Yeni düzende merkez (R0–R3) logaritmik tüneldir; tünelin dışı tek büyütmededir (143,4 px/µm) ve her nesne bütün, bir
kez, bozulmadan çizilir. Bu modül tünelin ağzı ile çekirdek zarı arasını çizer:

    zemin               mat çekirdek rengi; tünelin kenarı bu renge karışır
    arkadaki kromozomlar  12 mat yumak: kromozom modelleri gibi simgesel (alanın içinde dolaşan tek bir kalın lif)
    bizim kromozom       öndedir ve sarar (evren haritasındaki Samanyolu gibi): R3'ten çıkan lifin devamı. Yol boyunca
                         paketlenme okunur: küçülen nükleozomlar → ipe dizili boncuk (lif) → ilmekler → ilmek
                         demetleri (alanlar) → kol. Bu büyütmede bir nükleozom 1,6 px'lik bir noktadır
    çekirdekçik          mat gövde; içinde lifli merkezler (açık), çevrelerinde yoğun halka, arası tanecikli (ribozom
                         öncülleri)
    benekler             kromozomlar arası boşlukta tanecik kümeleri (kesip ekleme etkenleri)
    RNA yolu             R3'teki kapıdan çekirdek zarındaki bir pora doğru; zar çiziliyken pora ekseni boyunca varır
    çekirdek zarı        (3. adım; ENVELOPE) tam çember: iki zar ve aralarında lümen (40 nm → 5,7 px), iç zarın altında
                         lamina (14 nm), çepeçevre 173 por (komşu merkezler 252 nm → 36 px). Her porda zar ağızda döner;
                         iskelet (PDB yapısından, owl_r4_parts.json; 5 nm'lik düzey), kanalda FG pusu, çekirdek
                         yüzünde sepet, sitoplazma yüzünde kısa lifler. Bir pordan RNA geçer ve sitoplazmada sönerek
                         biter (devamı 4. adımda). Ölçüler ve çizim işlevleri R4'ün zarınınkilerdir (owl_r4.py,
                         kaynaklar owl_r4_sources.json); burada tek büyütmeyle, her por aynı boyda

Ölçüler ve yerler yerleşim planından (30 Aralık 2026). Kaynağı olmayan seçimler: arkadaki
kromozomların ve beneklerin boyları, ilmek ve alan boyları (kaynakla sınanacak: 6. adım).

Bu modül posteri kendi başına değiştirmez: owl_build.py --cell ile ayrı dosyaya kurulur (owl_hucre.svg).
ENVELOPE = False (owl_build.py --cell --cell-step 2): 2. adımdaki hâl, zarsız (owl_hucre_ADIM2.svg).
"""

import math
import random

import owl_core as oc
import owl_r1 as r1
import owl_r2 as r2
import owl_r3 as r3
import owl_r4 as r4
import owl_seam as seam
import owl_style as ostyle
import owl_threads as threads

SEED = r3.SEED + 4100
R_IN = oc.outer(3)                  # tünelin ağzı (R3'ün dış sınırı)
R_ENV = 1000.0                      # çekirdek zarı (seçim)
R_PM = 1740.0                       # hücre zarı (seçim)
NUC_NM = r4.NUC_RADIUS_NM           # çekirdeğin yarıçapı 4,47 µm
CELL_NM = NUC_NM * 10.0 ** (1.0 / 3.0)            # hücrenin yarıçapı 9,63 µm (çekirdek hücre hacminin onda biri)
S = (R_PM - R_ENV) / (CELL_NM - NUC_NM)           # tünelin dışındaki tek büyütme: 0,1434 px/nm

MAT_NUC, MAT_NO = "#191A3C", "#3A2148"            # mat zeminler: çekirdek, çekirdekçik (seçim)
TINTS = ("#6F82D8", "#A57AD8", "#7A7AD0", "#B57BCB", "#8390D6", "#9A6CC6", "#6C6CC6", "#AE86D6", "#7F74CC")
DNA_COL, RNA_COL = r3.DNA_COL, r3.RNA_COL
PROT_COL = "#FF9466"
# arkadaki kromozomlar: (θ°, r px, yarı boy, yarı en) — seçim
TERRITORIES = ((6.0, 878.0, 120, 88), (70.0, 868.0, 118, 90), (112.0, 762.0, 80, 62), (118.0, 908.0, 128, 68), (148.0, 792.0, 104, 92),
               (160.0, 928.0, 98, 54), (180.0, 772.0, 62, 76), (212.0, 742.0, 60, 58), (238.0, 884.0, 118, 78), (286.0, 934.0, 116, 44),
               (318.0, 898.0, 116, 70), (346.0, 806.0, 70, 64))
SPECKLES = ((55.0, 765.0), (95.0, 882.0), (133.0, 700.0), (186.0, 915.0), (340.0, 905.0))
NUCLEOLUS = (38.0, 852.0)
NUCLEOLUS_NM = 1900.0               # çekirdekçiğin çapı (272 px)
SPIRAL_TURN = 232.0                 # bizim kromozomun sardığı açı (°)
NUCLEOSOME_NM, REPEAT_NM = 11.0, 21.0             # nükleozomun çapı · lif boyunca nükleozom aralığı (boncuk + bağlayıcı)
DOMAIN_NM = (210.0, 340.0)          # ilmek demetinin (alanın) çapı: seçim
RNA_PORE_DEG = 203.9                # RNA'nın yöneldiği yer; zarda bu açıya en yakın por RNA'nın porudur (203,93°)

# çekirdek zarı (3. adım; 1 Ocak 2027). Ölçüler R4'ün zarıyla aynı kaynaklardan (owl_r4.py, owl_r4_sources.json):
# iki zarın arası 40 nm, zarın por ağzındaki yarıçapı 52,5 nm, komşu porlar 252 nm, lamina 14 nm, sepet 45 nm.
ENVELOPE = True                     # False: 2. adımdaki hâl (zar çizilmez; çıktı o günküyle bayt bayt aynı)
MAT_LUMEN = "#0C1424"               # iki zarın arası (lümen): mat, koyu
PORE_JIT = 0.10                     # porların aralığındaki oynama (adımın payı)
NPC_DOT = 0.7                       # por iskeletinin çizim düzeyi: öğe aralığı ekranda en az bu kadar px (5 nm'lik düzey: 102 öğe)
RNA_OUT_NM = 250.0                  # RNA'nın pordan sonra sitoplazmada çizilen boyu (devamı 4. adımda: ribozomlar)
ENV_SEED = SEED + 7
EXPORT = "fade"                     # pordan geçen RNA: "fade" sitoplazmada RNA_OUT_NM sonra söner (3. adım) | "pore" porun
                                    # sitoplazma ağzında biter, devamını owl_cyt çizer (4. adım; owl_build.set_cell_step seçer)

_C = {}
_GLOWS = set()


def reset():
    _C.clear()
    _GLOWS.clear()


def _glow_fill(col, strong=False):
    gid = f"nucG-{col.lstrip('#')}{'s' if strong else ''}"
    _GLOWS.add((gid, col, strong))
    return gid


def _glow(cv, x, y, rad, col, op, strong=False):
    cv["glow"].append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{rad:.1f}" fill="url(#{_glow_fill(col, strong)})" opacity="{op:.3f}"/>')


def spiral(u):
    """Bizim kromozom: R3'ten çıkan lifin devamı. u 0→1: (yarıçap, açı°, yarı genişlik)."""
    return R_IN + 12.0 + 62.0 * u + 150.0 * u ** 2.2, seam.s3()["th"] - SPIRAL_TURN * u, 15.0 + 62.0 * u ** 1.2


def _catmull(pts, closed, per=8):
    """Noktalardan geçen yumuşak eğri → sık çoklu doğru."""
    n = len(pts)
    out = []
    for i in range(n if closed else n - 1):
        p0 = pts[(i - 1) % n] if closed else pts[max(0, i - 1)]
        p1, p2 = pts[i % n], pts[(i + 1) % n]
        p3 = pts[(i + 2) % n] if closed else pts[min(n - 1, i + 2)]
        for k in range(per):
            t = k / per
            t2, t3 = t * t, t * t * t
            out.append(tuple(0.5 * (2 * p1[c] + (-p0[c] + p2[c]) * t + (2 * p0[c] - 5 * p1[c] + 4 * p2[c] - p3[c]) * t2
                                    + (-p0[c] + 3 * p1[c] - 3 * p2[c] + p3[c]) * t3) for c in (0, 1)))
    if not closed:
        out.append(tuple(pts[-1][:2]))
    return out


def _walk(pts, step, closed=False):
    """Çoklu doğru boyunca eşit aralıklı noktalar."""
    if closed:
        pts = list(pts) + [pts[0]]
    out, acc = [], 0.0
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        d = math.hypot(x1 - x0, y1 - y0)
        if d < 1e-9:
            continue
        while acc <= d:
            out.append((x0 + (x1 - x0) * acc / d, y0 + (y1 - y0) * acc / d))
            acc += step
        acc -= d
    return out


def _blob(cx, cy, rx, ry, rot, rng, n=16, wob=0.16):
    pts = []
    for i in range(n):
        a = 2.0 * math.pi * i / n
        k = 1.0 + rng.uniform(-wob, wob)
        u, v = rx * k * math.cos(a), ry * k * math.sin(a)
        pts.append((cx + u * math.cos(rot) - v * math.sin(rot), cy + u * math.sin(rot) + v * math.cos(rot)))
    return _catmull(pts, True, 6)


def _path(pts):
    return "M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in pts) + "Z"


def _canvas():
    return {"fill": [], "glow": [], "st": oc.Stipple(r_step=0.05, op_step=0.05, by_radius=True), "n": 0}


def _dot(cv, x, y, r, col, op):
    cv["st"].add(x, y, r, col, op)
    cv["n"] += 1


def _emit(gid, cv):
    return "\n".join([f'<g id="{gid}">', *cv["fill"], *cv["glow"], cv["st"].svg(), "</g>"])


# ------------------------------------------------------------------ bizim kromozomun geometrisi
def arm():
    """Kolun omurgası (yol boyunca eşit aralıklı) ve üstündeki yapılar: giriş (küçülen nükleozomlar), lif ve ilmekler,
    alanlar (ilmek demetleri) ve onları sırayla dolaşan lif."""
    if "arm" in _C:
        return _C["arm"]
    rng = random.Random(SEED + 1)
    raw = []
    for i in range(2401):
        r, th, w = spiral(i / 2400.0)
        x, y = oc.pol(r, th)
        raw.append((x, y, w))
    spine, acc, a = [], 0.0, 0.0                              # 1 px aralıkla: (x, y, tx, ty, yarı en, yol)
    for (x0, y0, w0), (x1, y1, w1) in zip(raw, raw[1:]):
        d = math.hypot(x1 - x0, y1 - y0)
        tx, ty = (x1 - x0) / d, (y1 - y0) / d
        while acc <= d:
            f = acc / d
            spine.append((x0 + (x1 - x0) * f, y0 + (y1 - y0) * f, tx, ty, w0 + (w1 - w0) * f, a + acc))
            acc += 1.0
        acc -= d
        a += d
    L = spine[-1][5]

    def at(s_, v=0.0):
        x, y, tx, ty, w, _a = spine[max(0, min(len(spine) - 1, int(round(s_))))]
        return x + v * ty, y - v * tx

    def half(s_):
        return spine[max(0, min(len(spine) - 1, int(round(s_))))][4]

    # giriş: S3'ün küçülen nükleozomlarının devamı (son birimin diski → bu büyütmedeki nükleozom)
    d0, d1, n_in = seam.s3()["units"][-1]["disc"], NUCLEOSOME_NM * S, 10
    rho = (d1 / d0) ** (1.0 / n_in)
    lead, s_ = [], 0.0
    for k in range(1, n_in + 1):
        d = d0 * rho ** k
        s_ += 1.75 * d0 * rho ** (k - 0.5)
        lead.append((at(s_, 2.2 * math.sin(0.9 * k)), d))
    s_lead = s_
    # lif ve ilmekler: omurga boyunca dalgalanan tek bir boncuk dizisi; ilmekler büyür
    s_dom = 0.20 * L                                           # buradan sonra ilmek demetleri (alanlar)
    fibre, loops, s_ = [], [], s_lead + 3.0
    side = 1.0
    while s_ < s_dom:
        f = (s_ - s_lead) / (s_dom - s_lead)
        w = half(s_)
        seg = 10.0 + 10.0 * f
        fibre.append([at(s_ + seg * t, 0.30 * w * math.sin(2.3 * (s_ + seg * t) / (8.0 + 10.0 * f))) for t in (i / 6.0 for i in range(7))])
        if f > 0.10:                                           # ilmek: lifin yanına açılan kapalı halka
            ln = (7.0 + 20.0 * f) * rng.uniform(0.8, 1.2)
            bx, by = at(s_ + seg, 0.30 * w * math.sin(2.3 * (s_ + seg) / (8.0 + 10.0 * f)))
            x, y, tx, ty, _w, _a = spine[int(s_ + seg)]
            ang = math.atan2(-tx * side, ty * side) + rng.uniform(-0.5, 0.5)
            loops.append((bx, by, ang, ln, rng.uniform(0.38, 0.55)))
            side = -side
        s_ += seg
    # alanlar: kolun içine sığan, birbirine değen ilmek demetleri
    dom, tries = [], 0
    lo_d, hi_d = 0.5 * DOMAIN_NM[0] * S, 0.5 * DOMAIN_NM[1] * S
    while tries < 26000:
        tries += 1
        s2 = rng.uniform(s_dom, L - 6.0)
        w = half(s2)
        rd = rng.uniform(lo_d, hi_d) if tries < 9000 else rng.uniform(0.62 * lo_d, lo_d)     # sonra aralara küçükleri
        if w < 0.75 * rd:
            continue
        v = rng.uniform(-1.0, 1.0) * max(0.0, w - 0.70 * rd)
        x, y = at(s2, v)
        if all(math.hypot(x - q[0], y - q[1]) >= 0.93 * (rd + q[2]) for q in dom):
            dom.append((x, y, rd, s2, v))
    slab = 0.9 * (lo_d + hi_d)                                # lif alanları yılan gibi dolaşır: dilim dilim, bir o yana bir bu yana
    dom.sort(key=lambda q: (int((q[3] - s_dom) / slab), q[4] * (1.0 if int((q[3] - s_dom) / slab) % 2 == 0 else -1.0)))
    _C["arm"] = {"spine": spine, "len": L, "at": at, "half": half, "lead": lead, "fibre": fibre, "loops": loops, "domains": dom,
                 "s_lead": s_lead, "s_dom": s_dom}
    return _C["arm"]


def _petal(bx, by, ang, ln, beta, n=18, wob=0.0, ph=0.0):
    """Bir ilmek: tabanından çıkıp tabanına dönen yaprak biçimli kapalı yol. wob: düzensizlik (0: düzgün yaprak)."""
    out = []
    for i in range(n + 1):
        t = i / n
        rr = ln * math.sin(math.pi * t) ** 0.8 * (1.0 + wob * math.sin(2.0 * math.pi * t * 2.0 + ph))
        a = ang + beta * (2.0 * t - 1.0) + 0.5 * wob * math.sin(2.0 * math.pi * t + 1.7 * ph)
        out.append((bx + rr * math.cos(a), by + rr * math.sin(a)))
    return out


def _loop(bx, by, ang, ln, rng, spread=0.42):
    """Düzensiz bir ilmek: tabanından çıkar, kıvrılarak ucuna varır ve tabanına döner (her biri başka biçimde)."""
    d = spread * rng.uniform(0.7, 1.25)
    tip = ang + rng.uniform(-0.28, 0.28)
    k1, k2 = rng.uniform(0.42, 0.62), rng.uniform(0.42, 0.62)
    pts = [(bx, by),
           (bx + k1 * ln * math.cos(ang - d), by + k1 * ln * math.sin(ang - d)),
           (bx + 0.93 * ln * math.cos(tip - 0.30 * d), by + 0.93 * ln * math.sin(tip - 0.30 * d)),
           (bx + ln * math.cos(tip + 0.25 * d), by + ln * math.sin(tip + 0.25 * d)),
           (bx + k2 * ln * math.cos(ang + d), by + k2 * ln * math.sin(ang + d))]
    return _catmull(pts, True, 6) + [(bx, by)]


# ------------------------------------------------------------------ çizim
def _build():
    if "built" in _C:
        return _C["built"]
    rng = random.Random(SEED)
    stats = {}
    nd = NUCLEOSOME_NM * S                                    # nükleozomun çapı (px): 1,6
    rep = REPEAT_NM * S                                       # lif boyunca aralık (px): 3,0

    # --- arkadaki kromozomlar: mat yumaklar (kromozom modelleri gibi: alanın içinde dolaşan tek bir kalın lif)
    cv = _canvas()
    for k, (a, r, rx, ry) in enumerate(TERRITORIES):
        x, y = oc.pol(r, a)
        rot, tint = math.radians(a + 90.0), TINTS[k % len(TINTS)]
        cv["fill"].append(f'<path d="{_path(_blob(x, y, rx, ry, rot, rng))}" fill="{tint}" fill-opacity="0.20"/>')
        yarn = []
        for _ in range(40):
            b, d = rng.random() * 6.283, 0.80 * math.sqrt(rng.random())
            u, v = rx * d * math.cos(b), ry * d * math.sin(b)
            yarn.append((x + u * math.cos(rot) - v * math.sin(rot), y + u * math.sin(rot) + v * math.cos(rot)))
        for (px, py) in _walk(_catmull(yarn, True, 10), 2.2, closed=True):
            _dot(cv, px + rng.gauss(0.0, 0.25), py + rng.gauss(0.0, 0.25), 1.25 + 0.30 * rng.random(),
                 r2.shade(tint, 0.48 + 0.22 * rng.random(), 0.92), 0.52)
    stats["back"] = cv["n"]
    g_back = _emit("NUC-back", cv)

    # --- çekirdekçik: mat gövde, lifli merkezler ve yoğun halkaları, tanecikli bölge
    cv = _canvas()
    nx, ny = oc.pol(NUCLEOLUS[1], NUCLEOLUS[0])
    r_no = 0.5 * NUCLEOLUS_NM * S
    cv["fill"].append(f'<path d="{_path(_blob(nx, ny, r_no, 0.93 * r_no, 0.4, rng, 18, 0.07))}" fill="{MAT_NO}" fill-opacity="0.96"/>')
    _glow(cv, nx, ny, 1.05 * r_no, RNA_COL, 0.10)
    fcs = []
    while len(fcs) < 8:                                       # lifli merkezler (rDNA'nın okunduğu yer)
        b, d = rng.random() * 6.283, 0.70 * r_no * math.sqrt(rng.random())
        fx, fy, fr = nx + d * math.cos(b), ny + d * math.sin(b), rng.uniform(8.5, 13.0)
        if all(math.hypot(fx - q[0], fy - q[1]) > fr + q[2] + 16.0 for q in fcs):
            fcs.append((fx, fy, fr))
    for _ in range(int(math.pi * r_no * r_no / 26.0)):        # tanecikli bölge: ribozom öncülleri (15–25 nm)
        b, d = rng.random() * 6.283, 0.95 * r_no * math.sqrt(rng.random())
        gx, gy = nx + d * math.cos(b), ny + d * math.sin(b)
        if any(math.hypot(gx - q[0], gy - q[1]) < q[2] + 4.5 for q in fcs):
            continue
        pink = rng.random() < 0.62
        _dot(cv, gx, gy, rng.uniform(1.0, 1.6), r2.shade(RNA_COL if pink else PROT_COL, 0.42 + 0.30 * rng.random(), 0.92), 0.72)
    for (fx, fy, fr) in fcs:
        cv["fill"].append(f'<circle cx="{fx:.1f}" cy="{fy:.1f}" r="{fr:.1f}" fill="#CDBEFF" fill-opacity="0.30"/>')
        for ring_r, rr, op in ((fr + 1.6, 1.05, 0.95), (fr + 3.6, 0.95, 0.85)):        # yoğun lifli halka: rRNA yeni yazılıyor
            m = int(2.0 * math.pi * ring_r / 2.0)
            for q in range(m):
                a2 = 2.0 * math.pi * (q + rng.random() * 0.4) / m
                _dot(cv, fx + ring_r * math.cos(a2), fy + ring_r * math.sin(a2), rr, r2.shade(RNA_COL, 0.62 + 0.30 * rng.random(), 0.96), op)
        for (px, py) in _walk(_catmull([(fx + 0.62 * fr * math.cos(t), fy + 0.62 * fr * math.sin(t + 0.6 * math.sin(3 * t)))
                                        for t in (2.0 * math.pi * i / 7 for i in range(7))], True, 8), 2.0, closed=True):
            _dot(cv, px, py, 0.75, r2.shade(DNA_COL, 0.70 + 0.25 * rng.random(), 0.96), 0.90)      # rDNA
    stats["nucleolus"] = cv["n"]
    g_no = _emit("NUC-nucleolus", cv)

    # --- benekler: kromozomlar arası boşlukta tanecik kümeleri
    cv = _canvas()
    for (a, r) in SPECKLES:
        x, y = oc.pol(r, a)
        _glow(cv, x, y, 52.0, RNA_COL, 0.10)
        subs = [(x + rng.uniform(-24, 24), y + rng.uniform(-18, 18), rng.uniform(18.0, 30.0)) for _ in range(5)]
        for (sx, sy, sr) in subs:
            for _ in range(int(sr * sr / 9.0)):
                b, d = rng.random() * 6.283, sr * rng.random() ** 0.7
                c = RNA_COL if rng.random() < 0.55 else (PROT_COL if rng.random() < 0.6 else "#FFD9A6")
                _dot(cv, sx + d * math.cos(b), sy + 0.85 * d * math.sin(b), rng.uniform(1.15, 1.7), r2.shade(c, 0.55 + 0.35 * rng.random(), 0.95), 0.86)
    stats["speckles"] = cv["n"]
    g_sp = _emit("NUC-speckles", cv)

    # --- bizim kromozom (önde): giriş → lif ve ilmekler → alanlar
    cv = _canvas()
    A = arm()
    for i in range(0, len(A["spine"]), 14):                   # kolun yumuşak ışığı
        x, y, _tx, _ty, w, _a = A["spine"][i]
        _glow(cv, x, y, 1.9 * w + 6.0, DNA_COL, 0.085)

    def bead(x, y, k=1.0, lit=1.0):
        _dot(cv, x, y, 0.5 * nd * k * (0.92 + 0.16 * rng.random()), r2.shade(DNA_COL, (0.74 + 0.24 * rng.random()) * lit, 0.97), 0.93)

    def string(pts, k=1.0, lit=1.0):
        for (px, py) in _walk(pts, rep):
            bead(px + rng.gauss(0.0, 0.18), py + rng.gauss(0.0, 0.18), k, lit)

    prev = (seam.s3()["units"][-1]["x"], seam.s3()["units"][-1]["y"])
    for ((x, y), d) in A["lead"]:                             # küçülen nükleozomlar: disk → nokta
        for (px, py) in _walk([prev, (x, y)], 1.5)[1:-1]:     # bağlayıcı DNA
            _dot(cv, px, py, 0.55, r2.shade(DNA_COL, 0.70, 0.96), 0.85)
        if d >= 3.0:
            for q in range(7):
                a2 = 2.0 * math.pi * q / 7 + rng.random() * 0.3
                _dot(cv, x + 0.42 * d * math.cos(a2), y + 0.42 * d * math.sin(a2), max(0.6, d / 6.2), r2.shade(DNA_COL, 0.62 + 0.18 * rng.random(), 0.97), 0.93)
            _dot(cv, x, y, max(0.7, d / 5.0), r2.shade(r3.HIS_COL if hasattr(r3, "HIS_COL") else "#FFB870", 0.72, 0.96), 0.90)
        else:
            _dot(cv, x, y, 0.5 * d, r2.shade(DNA_COL, 0.90, 0.97), 0.94)
        prev = (x, y)
    string([prev, A["fibre"][0][0]])
    for seg in A["fibre"]:
        string(seg)
    for (bx, by, ang, ln, beta) in A["loops"]:
        string(_petal(bx, by, ang, ln, beta, wob=0.08, ph=bx))
        _dot(cv, bx, by, 1.05, r2.shade(PROT_COL, 0.80, 0.97), 0.92)       # ilmeğin tabanındaki halka (kohezin)
    last = A["fibre"][-1][-1] if A["fibre"] else prev
    n_loop = 0
    for (x, y, rd, s2, v) in A["domains"]:
        lit = rng.uniform(0.80, 1.0) * max(0.40, min(1.0, (A["len"] - s2) / (0.07 * A["len"])))   # kolun ucu sönerek biter
        _glow(cv, x, y, 1.40 * rd, DNA_COL, 0.15 * lit)
        mid = (0.5 * (last[0] + x) + rng.uniform(-3, 3), 0.5 * (last[1] + y) + rng.uniform(-3, 3))
        string(_catmull([last, mid, (x, y)], False, 6), lit=lit)             # alandan alana geçen lif
        m = max(5, int(round(rd / 2.6)))
        a0 = rng.random() * 6.283
        for q in range(m):                                    # ilmek demeti: tabanları ortada toplanan, boyları ve biçimleri değişen ilmekler
            ln = rd * (rng.uniform(0.82, 1.08) if q % 2 == 0 else rng.uniform(0.50, 0.80))
            string(_loop(x, y, a0 + 2.0 * math.pi * (q + rng.uniform(-0.28, 0.28)) / m, ln, rng), lit=lit)
            n_loop += 1
        for _ in range(3):                                    # tabanları tutan halkalar (kohezin): ilk kez burada
            _dot(cv, x + rng.gauss(0.0, 1.2), y + rng.gauss(0.0, 1.2), 1.0 + 0.3 * rng.random(), r2.shade(PROT_COL, 0.78 + 0.18 * rng.random(), 0.97), 0.92)
        last = (x, y)
    stats.update(arm=cv["n"], domains=len(A["domains"]), loops=n_loop + len(A["loops"]), arm_len=round(A["len"]))
    g_arm = _emit("NUC-arm", cv)

    # --- RNA yolu: R3'teki kapıdan zardaki pora doğru (R3'teki ipliğin dili)
    cv = _canvas()
    T = ostyle.thread()
    x0, y0 = seam.rna4()["nuc"][0]
    r_0, th_0 = math.hypot(x0 - oc.CX, y0 - oc.CY), math.degrees(math.atan2(y0 - oc.CY, x0 - oc.CX)) % 360.0
    # zar varken iplik pora eksen boyunca varır (son beşte birinde açısı değişmez: sepetin içinden geçer); zarsız hâlde ilk yol
    turn = (lambda u: 1.0 - (1.0 - min(1.0, u / 0.8)) ** 2) if ENVELOPE else (lambda u: u)
    ctrl = [(x0, y0)] + [oc.pol(r_0 + (R_ENV - 3.0 - r_0) * i / 20.0, th_0 + (RNA_PORE_DEG - th_0) * turn(i / 20.0) + 2.4 * math.sin(i * 0.9) * (1.0 - i / 20.0))
                         for i in range(1, 21)]
    for i, (x, y) in enumerate(_walk(_catmull(ctrl, False, 8), 2.0)):
        _dot(cv, x + rng.gauss(0.0, 0.30), y + rng.gauss(0.0, 0.30), threads.RNA_DOT[1] * T["rna_dot"] * (0.85 + 0.30 * rng.random()),
             r2.shade(RNA_COL, 0.62 + 0.30 * rng.random(), 0.95), 0.86)
        if i % 3 == 0:
            _glow(cv, x, y, threads.RNA_GLOW[0] * T["rna_glow_r"], RNA_COL, threads.RNA_GLOW[1] * T["rna_glow"])
        if i % 16 == 9:                                       # ipliğe tutunan proteinler (taşıma etkenleri)
            _dot(cv, x + rng.uniform(-2.2, 2.2), y + rng.uniform(-2.2, 2.2), 1.5, r2.shade(PROT_COL, 0.70 + 0.2 * rng.random(), 0.96), 0.9)
    stats["rna"] = cv["n"]
    g_rna = _emit("NUC-rna", cv)

    stats["dots"] = sum(stats[k] for k in ("back", "nucleolus", "speckles", "arm", "rna"))
    groups = [g_back, g_no, g_sp, g_arm, g_rna]
    if ENVELOPE:                                              # 3. adım: çekirdek zarı (kendi rastgele dizisiyle; öncekiler değişmez)
        g_env, st_env = _envelope()
        # çekirdeğin içindeki ışık zarı aşmaz: içerisi dış zarın yarıçapında kırpılır (zemin de orada biter)
        groups = ['<g id="NUC-inside" clip-path="url(#nuc-clip)">', *groups, "</g>", *g_env]
        stats.update(st_env)
        stats["dots"] += st_env["envelope"]
    _C["built"] = {"groups": groups, "stats": stats}
    return _C["built"]


# ------------------------------------------------------------------ çekirdek zarı (3. adım)
def pores():
    """Zardaki porlar: çepeçevre, komşu merkezler PORE_PITCH_NM (252 nm → 36 px) aralıkla, küçük oynamalarla.
    RNA'nın geçtiği por RNA_PORE_DEG'e en yakın olandır ve oynamaz."""
    if "pores" in _C:
        return _C["pores"]
    n = int(2.0 * math.pi * R_ENV / (r4.PORE_PITCH_NM * S))
    rng = random.Random(ENV_SEED)
    i_rna = int(round(RNA_PORE_DEG / 360.0 * n)) % n
    out = []
    for i in range(n):
        j = 0.0 if i == i_rna else rng.uniform(-PORE_JIT, PORE_JIT)
        th = 360.0 * (i + j) / n
        a = math.radians(th)
        nx, ny = math.cos(a), math.sin(a)
        out.append({"i": i, "th": th, "a": a, "x": oc.CX + R_ENV * nx, "y": oc.CY + R_ENV * ny, "t": (-ny, nx), "n": (nx, ny), "rna": i == i_rna})
    _C["pores"] = out
    return out


def _gl(cv, x, y, rad, col, op, strong=False):
    cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{rad:.1f}" fill="url(#{_glow_fill(col, strong)})" opacity="{op:.3f}"/>')


def _emit2(gid, cv):
    return "\n".join([f'<g id="{gid}">', *cv.glow, cv.st.svg(), "</g>"])


def _envelope():
    """Çekirdek zarı, tam çember (R_ENV): iki zar ve aralarında lümen, iç zarın altında lamina, çepeçevre porlar (zarın
    döndüğü ağız, iskelet, kanaldaki FG pusu, çekirdek yüzünde sepet, sitoplazma yüzünde kısa lifler) ve bir pordan
    geçen RNA. Çizim işlevleri R4'ün zarınınkilerdir (owl_r4: bilayer, draw_part, _stroke), tek büyütmeyle (S).
    Döner: (gruplar, sayılar)."""
    P = pores()
    rng = random.Random(ENV_SEED + 1)
    s = S
    hp, hole = 0.5 * r4.PNS_NM * s, r4.PORE_HOLE_NM * s
    half = (hole + hp) / R_ENV                               # porun ortasından zarın dönüş merkezine: açı (rad)
    two_pi = 2.0 * math.pi
    Ltot = two_pi * R_ENV

    def at(a):
        c, sn = math.cos(a), math.sin(a)
        return oc.CX + R_ENV * c, oc.CY + R_ENV * sn, -sn, c, c, sn          # x, y, teğet, dışa dikme

    # --- lümen: porların arasında, iki zarın arası (uçları yuvarlak: zar porun ağzında döner)
    segs, arcs = [], []
    for p, q in zip(P, P[1:] + P[:1]):
        a0, a1 = p["a"] + half, q["a"] - half + (two_pi if q["i"] < p["i"] else 0.0)
        segs.append((a0, a1))
        (x0, y0), (x1, y1) = at(a0)[:2], at(a1)[:2]
        arcs.append(f'<path d="M{x0:.1f} {y0:.1f}A{R_ENV:.0f} {R_ENV:.0f} 0 0 1 {x1:.1f} {y1:.1f}"/>')
    g_lumen = (f'<g id="NUC-lumen" fill="none" stroke="{MAT_LUMEN}" stroke-width="{2.0 * hp - 0.5:.2f}" stroke-linecap="round">'
               + "".join(arcs) + "</g>")

    def in_pore(sg, k=0.80):                                  # zar boyunca sg konumu bir porun ağzında mı
        i = int(round((sg % Ltot) / Ltot * len(P)))
        for d in (-1, 0, 1):
            q = P[(i + d) % len(P)]
            dd = abs((sg - q["a"] * R_ENV + 0.5 * Ltot) % Ltot - 0.5 * Ltot)
            if dd < k * hole:
                return True
        return False

    # --- lamina: iç zarın altında, zar boyunca uzanan lamin lifleri (çapraz örgü)
    cv = r2.Canvas()
    n_lam, sig = 0, 0.0
    while sig < Ltot:
        Lf = max(60.0, rng.gauss(*r4.LAMIN_LEN_NM)) * s
        for fam in (0, 1):
            dep0, dep1 = (rng.uniform(0.05, 0.4), rng.uniform(0.6, 0.95)) if fam == 0 else (rng.uniform(0.6, 0.95), rng.uniform(0.05, 0.4))
            st0 = sig + rng.uniform(-0.3, 0.3) * Lf
            m = max(2, int(Lf / 2.1))
            for q in range(m + 1):
                sg = st0 + Lf * q / m
                if in_pore(sg):
                    continue
                x, y, tx, ty, nx, ny = at(sg / R_ENV)
                dep = (0.5 * r4.PNS_NM + 0.5 * r4.BILAYER_NM + 2.0 + r4.LAMINA_NM * (dep0 + (dep1 - dep0) * q / m)) * s
                cv.st.add(x - dep * nx, y - dep * ny, max(0.6, min(0.9, 0.5 * r4.LAMIN_W_NM * s + 0.1)),
                          r2.shade(r4.LAMIN_COL, 0.44 + 0.36 * rng.random(), 0.95), 0.80)
                n_lam += 1
        sig += 0.80 * Lf
    g_lam = _emit2("NUC-lamina", cv)

    # --- iki zar (porların arasında) ve por zarı (iki zar porun kenarında birbirine döner)
    cv = r2.Canvas()
    n_mem = n_ca = 0
    for (a0, a1) in segs:
        m = max(1, int((a1 - a0) * R_ENV / r4.MEM_STEP))
        for q in range(m + 1):
            x, y, tx, ty, nx, ny = at(a0 + (a1 - a0) * q / m)
            n_mem += r4.bilayer(cv.st, x - hp * nx, y - hp * ny, nx, ny, s, 1.0, rng)
            n_mem += r4.bilayer(cv.st, x + hp * nx, y + hp * ny, nx, ny, s, 1.0, rng)
            if q % 2 == 0:
                _gl(cv, x, y, max(2.2, 1.4 * hp), r4.LIPID, 0.20)
                _gl(cv, x - 1.8 * hp * nx, y - 1.8 * hp * ny, max(2.2, 1.2 * hp), r4.LAMIN_COL, 0.14)
            if rng.random() < 0.022:                          # lümende Ca²⁺ (zarın arası bir Ca²⁺ deposudur); daha önce görüldü: sönük
                cv.st.add(x + rng.uniform(-0.55, 0.55) * hp * nx, y + rng.uniform(-0.55, 0.55) * hp * ny, 0.95, r1.shade("Ca", 0.70, 1.0), 0.55)
                n_ca += 1
    m = max(3, int(math.pi * hp / r4.MEM_STEP))
    for p in P:
        (tx, ty), (nx, ny) = p["t"], p["n"]
        for lr in (-1.0, 1.0):
            cx_, cy_ = p["x"] + lr * (hole + hp) * tx, p["y"] + lr * (hole + hp) * ty
            for q in range(1, m):
                a = -0.5 * math.pi + math.pi * q / m
                lx, ly = -lr * hp * math.cos(a), hp * math.sin(a)
                n_mem += r4.bilayer(cv.st, cx_ + lx * tx + ly * nx, cy_ + lx * ty + ly * ny, -lr * math.cos(a) * tx + math.sin(a) * nx,
                                    -lr * math.cos(a) * ty + math.sin(a) * ny, s, 1.0, rng)
    g_mem = _emit2("NUC-envelope", cv)

    # --- porlar: iskelet (PDB yapısından, kaba düzey), kanalda FG pusu, sepet (çekirdek yüzü), kısa lifler (sitoplazma yüzü)
    cv = r2.Canvas()
    NPm = r4.parts()["NPC"]["measured"]
    ch = 0.05 * NPm["channel_diameter_A"] * s                 # kanalın yarıçapı (px)
    y_nr, y_cr = 0.1 * NPm["nucleoplasmic_bottom_A"] * s * 0.90, 0.1 * NPm["cytoplasmic_top_A"] * s * 0.92
    rho = 0.05 * NPm["scaffold_outer_diameter_A"] * 0.70 * s
    bk, br, cf = r4.BASKET_NM * s, r4.BASKET_RING_NM * s, r4.CYT_FIBRIL_NM * s
    n_npc = n_fib = 0
    for p in P:
        (tx, ty), (nx, ny) = p["t"], p["n"]
        _gl(cv, p["x"], p["y"], 1.25 * ch, r4.FG_COL, 0.42, strong=True)     # FG tekrarlarının pusu (düzensiz: ışıltılı)
        _gl(cv, p["x"], p["y"], 0.62 * 0.1 * NPm["scaffold_outer_diameter_A"] * s, r4.BODY["NPC"], 0.16)
        n_npc += r4.draw_part(cv, "NPC", p["x"], p["y"], (tx, ty), (nx, ny), 0.1 * s, rng, tone=1.0, dot_px=NPC_DOT, lit=0.0, lift=0.40,
                              dot_min=0.60, kdot=1.0, soft=0.0)
        for az in (22.5, 67.5, 112.5, 157.5):                 # sepetin lifleri ve sitoplazma yüzündeki kısa lifler (şematik, yandan)
            ca = math.cos(math.radians(az))
            x0, y0, x1, y1 = rho * ca, y_nr, br * ca, y_nr - bk
            line = [(p["x"] + (x0 + (x1 - x0) * u) * tx + (y0 + (y1 - y0) * u ** 0.85) * nx,
                     p["y"] + (x0 + (x1 - x0) * u) * ty + (y0 + (y1 - y0) * u ** 0.85) * ny) for u in (k / 10.0 for k in range(11))]
            n_fib += r4._stroke(cv.st, line, lambda q: s, 1.6, r4.BASKET_COL, rng, lambda q: 0.96, step_px=1.25, rmin=0.55, rmax=0.75)
            x0, y0, x1, y1 = rho * 1.02 * ca, y_cr, (rho * 1.05 + 0.45 * cf) * ca, y_cr + cf
            line = [(p["x"] + (x0 + (x1 - x0) * u) * tx + (y0 + (y1 - y0) * u) * nx,
                     p["y"] + (x0 + (x1 - x0) * u) * ty + (y0 + (y1 - y0) * u) * ny) for u in (k / 8.0 for k in range(9))]
            n_fib += r4._stroke(cv.st, line, lambda q: s, 1.6, r4.BASKET_COL, rng, lambda q: 0.92, step_px=1.15, rmin=0.55, rmax=0.75)
        mr = max(4, int(2.0 * br / 1.4))
        for k in range(mr + 1):                               # sepetin uç halkası
            ca = -1.0 + 2.0 * k / mr
            lx, ly = br * ca, y_nr - bk - 0.25 * br * math.sqrt(max(0.0, 1.0 - ca * ca))
            cv.st.add(p["x"] + lx * tx + ly * nx, p["y"] + lx * ty + ly * ny, 0.62, r2.shade(r4.BASKET_COL, 0.66, 1.0), 0.76)
            n_fib += 1
        _gl(cv, p["x"] + (y_nr - 0.6 * bk) * nx, p["y"] + (y_nr - 0.6 * bk) * ny, 0.9 * bk, r4.BASKET_COL, 0.13)
    g_por = _emit2("NUC-pores", cv)

    # --- pordan geçen RNA: çekirdekteki ipliğin devamı; kanaldan geçer, sitoplazmada sönerek biter (devamı 4. adımda)
    cv = r2.Canvas()
    T = ostyle.thread()
    pr = next(q for q in P if q["rna"])
    x_in, y_in = oc.pol(R_ENV - 3.0, RNA_PORE_DEG)            # çekirdekteki ipliğin bittiği yer (NUC-rna)
    out_px = RNA_OUT_NM * s
    tail = ((y_cr + cf + 0.45 * out_px, 2.6), (y_cr + cf + out_px, -1.2)) if EXPORT == "fade" else ()
    ctrl = [(x_in, y_in)] + [(pr["x"] + d * pr["n"][0] + w * pr["t"][0], pr["y"] + d * pr["n"][1] + w * pr["t"][1])
                             for d, w in ((0.0, 0.0), (0.5 * (y_cr + cf), 0.4), (y_cr + cf, -1.6)) + tail]
    line = _walk(_catmull(ctrl, False, 8), 2.0)
    _C["export_end"] = (ctrl[-1], ctrl[-2])                   # ipliğin bittiği yer ve bir önceki denetim noktası (owl_cyt sürdürür)
    n_rna = 0
    for i, (x, y) in enumerate(line):
        f = min(1.0, 2.4 * (1.0 - i / max(1, len(line) - 1))) if EXPORT == "fade" else 1.0   # "fade": son %40'ta söner
        cv.st.add(x + rng.gauss(0.0, 0.30), y + rng.gauss(0.0, 0.30), threads.RNA_DOT[1] * T["rna_dot"] * (0.85 + 0.30 * rng.random()),
                  r2.shade(RNA_COL, 0.62 + 0.30 * rng.random(), 0.95), 0.86 * f)
        n_rna += 1
        if i % 3 == 0:
            _gl(cv, x, y, threads.RNA_GLOW[0] * T["rna_glow_r"], RNA_COL, threads.RNA_GLOW[1] * T["rna_glow"] * f)
        if i % 9 == 6 and f > 0.5:                            # ipliğe tutunan proteinler (taşıma etkenleri)
            cv.st.add(x + rng.uniform(-2.0, 2.0), y + rng.uniform(-2.0, 2.0), 1.5, r2.shade(PROT_COL, 0.70 + 0.2 * rng.random(), 0.96), 0.9 * f)
            n_rna += 1
    g_exp = _emit2("NUC-export", cv)

    st = {"lamina": n_lam, "membrane": n_mem, "lumen_calcium": n_ca, "npc": n_npc, "npc_fibrils": n_fib, "export": n_rna, "pores": len(P)}
    st["envelope"] = n_lam + n_mem + n_ca + n_npc + n_fib + n_rna
    return [g_lumen, g_lam, g_mem, g_por, g_exp], st


def export_end():
    """Pordan geçen RNA'nın bittiği yer ve bir önceki denetim noktası: ((x, y), (x, y))."""
    _build()
    return _C["export_end"]


def ground():
    """Mat zemin: (defs, parça). Halkalardan önce çizilir: tünelin kenarı çekirdeğin rengine karışır, R3'ün nesneleri
    üstte kalır."""
    cx, cy = oc.CX, oc.CY
    d = (f'<radialGradient id="nuc-feather" gradientUnits="userSpaceOnUse" cx="{cx}" cy="{cy}" r="{R_IN:.1f}">'
         f'<stop offset="{(R_IN - 64.0) / R_IN:.4f}" stop-color="{MAT_NUC}" stop-opacity="0"/>'
         f'<stop offset="1" stop-color="{MAT_NUC}" stop-opacity="1"/></radialGradient>')
    r0, r1 = R_IN - 0.5, R_ENV + (0.5 * r4.PNS_NM * S if ENVELOPE else 0.0)      # zar varken dış zara dek (por kanalları çekirdek renginde)
    g = (f'<g id="NUC-ground"><path fill-rule="evenodd" fill="{MAT_NUC}" d="M{cx + r1} {cy} A{r1} {r1} 0 1 0 {cx - r1} {cy} A{r1} {r1} 0 1 0 {cx + r1} {cy}Z '
         f'M{cx + r0} {cy} A{r0} {r0} 0 1 0 {cx - r0} {cy} A{r0} {r0} 0 1 0 {cx + r0} {cy}Z"/>'
         f'<circle cx="{cx}" cy="{cy}" r="{R_IN:.1f}" fill="url(#nuc-feather)"/></g>')
    return d, g


def defs():
    _build()
    clip = (f'<clipPath id="nuc-clip"><circle cx="{oc.CX}" cy="{oc.CY}" r="{R_ENV + 0.5 * r4.PNS_NM * S:.2f}"/></clipPath>'
            if ENVELOPE else "")
    return clip + "".join(f'<radialGradient id="{gid}"><stop offset="0%" stop-color="{col}" stop-opacity="{0.9 if strong else 0.7}"/>'
                   f'<stop offset="{55 if strong else 45}%" stop-color="{col}" stop-opacity="{0.42 if strong else 0.28}"/>'
                   f'<stop offset="100%" stop-color="{col}" stop-opacity="0"/></radialGradient>' for gid, col, strong in sorted(_GLOWS))


def facts():
    """Yer denetimi için ölçüler: her şey tünelin ağzı ile çekirdek zarı arasında mı, önemli nesneler üst üste biniyor mu."""
    A = arm()
    rad = lambda x, y: math.hypot(x - oc.CX, y - oc.CY)
    dom = [(rad(x, y) - rd, rad(x, y) + rd) for (x, y, rd, _s, _v) in A["domains"]]
    nx, ny = oc.pol(NUCLEOLUS[1], NUCLEOLUS[0])
    r_no = 0.5 * NUCLEOLUS_NM * S
    gap_no = min(math.hypot(x - nx, y - ny) - rd - r_no for (x, y, rd, _s, _v) in A["domains"])
    terr = [(r - 1.16 * ry, r + 1.16 * ry) for (_a, r, _rx, ry) in TERRITORIES]      # yumağın boyu teğet, eni yarıçap yönünde
    return {"scale_px_um": round(1000.0 * S, 1), "band": (round(R_IN, 1), R_ENV),
            "arm_r": (round(min(d[0] for d in dom), 1), round(max(d[1] for d in dom), 1)), "arm_len_um": round(A["len"] / S / 1000.0, 1),
            "nucleolus_r": (round(NUCLEOLUS[1] - r_no, 1), round(NUCLEOLUS[1] + r_no, 1)), "nucleolus_to_arm": round(gap_no, 1),
            "territories_r": (round(min(t[0] for t in terr), 1), round(max(t[1] for t in terr), 1)),
            "nucleosome_px": round(NUCLEOSOME_NM * S, 2), "domain_px": (round(DOMAIN_NM[0] * S, 1), round(DOMAIN_NM[1] * S, 1)),
            **(_env_facts() if ENVELOPE else {})}


def _env_facts():
    """Çekirdek zarının ölçüleri (px ve nm)."""
    P = pores()
    NPm = r4.parts()["NPC"]["measured"]
    gaps = [((q["a"] - p["a"]) % (2.0 * math.pi)) * R_ENV for p, q in zip(P, P[1:] + P[:1])]
    pr = next(q for q in P if q["rna"])
    return {"pores": len(P), "pore_pitch_px": (round(min(gaps), 1), round(sum(gaps) / len(gaps), 1), round(max(gaps), 1)),
            "pore_pitch_nm": round(sum(gaps) / len(gaps) / S, 1), "pore_mouth_px": round(2.0 * r4.PORE_HOLE_NM * S, 1),
            "membrane_gap_px": round(r4.PNS_NM * S, 1), "lamina_px": round(r4.LAMINA_NM * S, 1),
            "npc_px": (round(0.1 * NPm["scaffold_outer_diameter_A"] * S, 1), round(0.1 * NPm["height_A"] * S, 1)),
            "basket_px": round(r4.BASKET_NM * S, 1), "membrane_between_pores_px": round(min(gaps) - 2.0 * (r4.PORE_HOLE_NM + 0.5 * r4.PNS_NM) * S, 1),
            "rna_pore_deg": round(pr["th"], 2), "rna_pore_offset_px": round(math.radians(pr["th"] - RNA_PORE_DEG) * R_ENV, 2),
            "rna_out_px": round(RNA_OUT_NM * S, 1)}


def layout():
    return {"items": []}


def view_point(key):
    """Yakın plan için görüş noktaları: ARM0 (kolun girişi), ARM (alanlar), NO (çekirdekçik), SPK (benek), RNA."""
    A = arm()
    if key == "LEAD":
        return A["at"](0.6 * A["s_lead"])
    if key == "ARM0":
        return A["at"](0.5 * A["s_dom"])
    if key == "ARM":
        return A["at"](0.62 * A["len"])
    if key == "NO":
        return oc.pol(NUCLEOLUS[1], NUCLEOLUS[0])
    if key == "SPK":
        return oc.pol(SPECKLES[1][1], SPECKLES[1][0])
    if key == "ENV":                                          # zarın bir yeri (birkaç por)
        return oc.pol(R_ENV, 318.0)
    if key == "PORE":                                         # RNA'nın geçtiği por
        return oc.pol(R_ENV, RNA_PORE_DEG)
    return oc.pol(0.5 * (R_IN + R_ENV), 197.0)


def build(info=None, text=True):
    B = _build()
    if info is not None:
        info.update(stats=B["stats"], dots=B["stats"]["dots"])
    return "\n".join(['<g id="NUC">', *B["groups"], "</g>"])
