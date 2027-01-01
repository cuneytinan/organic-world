# -*- coding: utf-8 -*-
"""
owl_mito.py — mitokondri: bütün organel, tek ölçekte, bozulmadan (yeni düzenin sitoplazması için parça)

Neden ayrı bir parça: eski R5'te mitokondriler logaritmik ölçekle küçülüyordu (eni 24 → 8 px) ve en büyüğü R4'ten süren,
biçimi bozuk bir uçtu; dış zar iri boncuk dizisiydi, kristalar havada duran noktalı çizgilerdi. Yeni düzende sitoplazma
tek büyütmededir (143,4 px/µm): mitokondri 75 px enindedir ve kendi yapısını taşıyabilir.

Ne çizilir (içten dışa):
    matriks          mat, sıcak dolgu; içinde tanecikler, mitokondri ribozomları ve kendi DNA'sının yumakları
    iç zar           dış zara koşut gider ve içeri kıvrılır: kristalar. Kıvrım kesintisiz tek bir yoldur (zar sürer);
                     kıvrımların matrikse bakan yüzünde ATP sentaz başları (uçlarda sık)
    zarlar arası     dar, koyu boşluk; kristaların içi onun devamıdır
    dış zar          ince, düzgün bir çizgi (boncuk dizisi değil)

Görünüş anahtarla seçilir (LOOKS); ölçüler nm'dir ve tek bir büyütmeyle px'e çevrilir. Görünüşler owl_mito_deneme.py ile
yan yana görülür. Bu modül posteri kendi başına değiştirmez: sitoplazma kurulurken (4. adım) çağrılır.

Ölçüler: en 520 nm ve boy 1,3–3,3 µm (owl_r5'teki seçimler ve kaynakları), zarlar arası 20 nm, krista içi 25 nm (owl_r4).
Krista aralığı görünüşe göre seçimdir (LOOKS["pitch_nm"]): sık dizilirse tarak gibi okunur, seyrek dizilirse kıvrım
seçilir; kaynakla sınanacak (4. adım).
"""

import math

import owl_core as oc
import owl_r2 as r2
import owl_r3 as r3
import owl_r4 as r4

PX_NM = 0.1434                      # yeni düzenin büyütmesi: 143,4 px/µm
W_NM = 2.0 * r4.MITO_R_NM           # en: 520 nm
IMS_NM = r4.MITO_IMS_NM             # dış zar ile iç sınır zarı arası: 20 nm
LUMEN_NM = r4.CRISTA_LUMEN_NM       # kristanın iki zarı arası: 25 nm
LIPID, DNA_COL, RIBO_COL = r3.LIPID, r3.DNA_COL, r4.BODY["RIBO"]
ATPS_COL, MATRIX_COL = r4.COL["ATPS"]["g"], r4.MATRIX_COL

# Görünüşler. zar: (nokta aralığı px, nokta yarıçapı px, renk, ton aralığı, opaklık)
LOOKS = {
    # eski dilin büyütülmüşü: iri boncuklu dış zar, ayrık noktalı kristalar, dolgu yok (karşılaştırma için)
    "beads": dict(fill=None, om=(1.9, 1.05, LIPID, (0.52, 0.88), 0.90), im=(2.0, 0.90, LIPID, (0.52, 0.88), 0.90), fold=False,
                  pitch_nm=58.0, reach=(0.58, 0.85), atps=(0.50, ATPS_COL), glow=(MATRIX_COL, 0.40, True), gran=0.6, ribo=0, dna=1),
    # kıvrımlı iç zar: mat matriks, kesintisiz kıvrılan parlak iç zar, ince dış zar
    "fold": dict(fill=("#2B1B26", "#7A3A24", 0.96), om=(1.30, 0.80, LIPID, (0.46, 0.74), 0.86),
                 im=(1.15, 0.76, "#FFD9A6", (0.66, 0.98), 0.96), fold=True,
                 pitch_nm=118.0, reach=(0.50, 0.86), atps=(0.55, ATPS_COL), glow=(MATRIX_COL, 0.22, False), gran=1.0, ribo=1, dna=1),
    # aynı yapı, daha sıcak ve parlak: matriks turuncuya yakın, kristaların içi koyu
    "warm": dict(fill=("#24141C", "#9A4326", 0.96), om=(1.30, 0.80, LIPID, (0.50, 0.80), 0.90),
                 im=(1.15, 0.78, "#FFE3B8", (0.72, 1.00), 0.96), fold=True,
                 pitch_nm=118.0, reach=(0.50, 0.86), atps=(0.55, "#FFE0A0"), glow=("#FFA46E", 0.30, False), gran=1.0, ribo=1, dna=1),
    # lameller: kristalar açık renkli dolu şeritler (en çizgisel hâl); zar noktaları ince
    "lamella": dict(fill=("#2B1B26", "#74361F", 0.96), om=(1.30, 0.80, LIPID, (0.46, 0.74), 0.86),
                    im=(1.6, 0.60, "#FFD9A6", (0.60, 0.90), 0.80), fold=True, lumen_fill=("#F0B98A", 0.62),
                    pitch_nm=140.0, reach=(0.58, 0.82), atps=(0.0, ATPS_COL), glow=(MATRIX_COL, 0.18, False), gran=0.8, ribo=1, dna=1),
}
LOOK = "fold"                       # sitoplazmada kullanılacak görünüş (owl_mito_deneme.py'deki karşılaştırmadan seçildi)

_GLOWS = set()


def _glow_fill(col, strong=False):
    gid = f"mitoG-{col.lstrip('#')}{'s' if strong else ''}"
    _GLOWS.add((gid, col, strong))
    return gid


def defs():
    """Kullanılan ışık gradyanları (svg <defs> içine)."""
    return "".join(f'<radialGradient id="{gid}"><stop offset="0%" stop-color="{col}" stop-opacity="{0.9 if strong else 0.7}"/>'
                   f'<stop offset="{55 if strong else 45}%" stop-color="{col}" stop-opacity="{0.42 if strong else 0.28}"/>'
                   f'<stop offset="100%" stop-color="{col}" stop-opacity="0"/></radialGradient>' for gid, col, strong in sorted(_GLOWS))


def resample(axis, step=1.0):
    """Eksen çoklu doğrusunu eşit aralıklı örnekle → [(x, y, tx, ty, yol)]."""
    out, acc, a = [], 0.0, 0.0
    for (x0, y0), (x1, y1) in zip(axis, axis[1:]):
        d = math.hypot(x1 - x0, y1 - y0)
        if d < 1e-9:
            continue
        tx, ty = (x1 - x0) / d, (y1 - y0) / d
        while acc <= d:
            out.append((x0 + tx * acc, y0 + ty * acc, tx, ty, a + acc))
            acc += step
        acc -= d
        a += d
    return out


class Frame:
    """Eksenin çerçevesi: (yol a, yanal u) → tuval. u > 0 eksenin solu (R5'teki 'left' ile aynı yön)."""

    def __init__(self, axis, step=1.0):
        self.s = resample(axis, step)
        self.step = step
        self.L = self.s[-1][4]

    def at(self, a):
        i = a / self.step
        if i <= 0:                                  # uçların ötesi: doğrusal uzatma (yuvarlak başlar için)
            x, y, tx, ty, _ = self.s[0]
            return x + tx * a, y + ty * a, tx, ty
        if i >= len(self.s) - 1:
            x, y, tx, ty, a1 = self.s[-1]
            return x + tx * (a - a1), y + ty * (a - a1), tx, ty
        j = int(i)
        f = i - j
        x0, y0, tx0, ty0, _ = self.s[j]
        x1, y1, tx1, ty1, _ = self.s[j + 1]
        tx, ty = tx0 + (tx1 - tx0) * f, ty0 + (ty1 - ty0) * f
        n = math.hypot(tx, ty) or 1.0
        return x0 + (x1 - x0) * f, y0 + (y1 - y0) * f, tx / n, ty / n

    def pt(self, a, u):
        x, y, tx, ty = self.at(a)
        return x + u * ty, y - u * tx

    def outline(self, R, n_cap=14):
        """Yarıçapı R olan kapsülün kapalı çevresi (uçlar yarım daire)."""
        pts = [self.pt(a * self.step, R) for a in range(len(self.s))]
        pts += [self.pt(self.L + R * math.sin(math.pi * k / n_cap), R * math.cos(math.pi * k / n_cap)) for k in range(1, n_cap)]
        pts += [self.pt(a * self.step, -R) for a in range(len(self.s) - 1, -1, -1)]
        pts += [self.pt(-R * math.sin(math.pi * k / n_cap), -R * math.cos(math.pi * k / n_cap)) for k in range(1, n_cap)]
        return pts


def walk(pts, step, closed=False):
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


def _path(pts):
    return "M" + "L".join(f"{x:.1f},{y:.1f}" for x, y in pts) + "Z"


def build(axis, rng, look=None, px_nm=PX_NM, width_nm=W_NM, vis=1.0):
    """Bir mitokondri. axis: [(x, y)] tuval birimi (iki uç yuvarlak başların merkezidir). Döner:
    {"fills": [svg], "glows": [svg], "dots": [(x, y, r, renk, opaklık)], "outline": [(x, y)], "stats": {...}}.
    Çizim sırası: fills → glows → dots."""
    V = LOOKS[look or LOOK]
    F = Frame(axis)
    R = 0.5 * width_nm * px_nm
    Ri = R - IMS_NM * px_nm
    w = LUMEN_NM * px_nm
    fills, glows, dots = [], [], []
    st = {"om": 0, "im": 0, "atps": 0, "gran": 0, "ribo": 0, "dna": 0, "cristae": 0}

    def tone(col, rg, k=1.0):
        return r2.shade(col, (rg[0] + (rg[1] - rg[0]) * rng.random()) * k, 0.96)

    # kristalar: eksene dik, iki yandan sırayla; (a, yan, derinlik, eğrilik, eğim)
    cr, a, sgn = [], 0.40 * R, rng.choice((-1.0, 1.0))
    pitch = V["pitch_nm"] * px_nm
    ph = rng.uniform(0.0, 6.283)                    # eğrilik ve eğim komşudan komşuya yavaş değişir: kıvrımlar kesişmez
    while a < F.L - 0.40 * R:
        k = len(cr)
        cr.append((a, sgn, rng.uniform(*V["reach"]) * 2.0 * Ri, (0.13 * math.sin(ph + 0.7 * k) + rng.uniform(-0.03, 0.03)) * Ri,
                   (0.07 * math.cos(1.3 * ph + 0.5 * k) + rng.uniform(-0.02, 0.02)) * Ri))
        a += pitch * rng.uniform(0.86, 1.18)
        if rng.random() < 0.82:                     # çoğunlukla karşı yandan; ara sıra aynı yandan art arda
            sgn = -sgn
    st["cristae"] = len(cr)

    def wall(c, side, n=14):
        """Kristanın bir duvarı, sınırdan uca: [(a, u)]. side: −1 ya da +1 (eksen boyunca)."""
        a0, sgn, depth, bow, tilt = c
        return [(a0 + side * 0.5 * w + bow * math.sin(math.pi * v) + tilt * v, sgn * (Ri - depth * v)) for v in (k / n for k in range(n + 1))]

    def tip(c, n=6):
        a0, sgn, depth, bow, tilt = c
        ac, u1 = a0 + tilt, sgn * (Ri - depth)
        return [(ac - 0.5 * w * math.cos(math.pi * k / n), u1 - sgn * 0.5 * w * math.sin(math.pi * k / n)) for k in range(1, n)]

    def lumen(c):
        return wall(c, -1) + tip(c) + wall(c, 1)[::-1]

    # mat dolgular: bütün gövde zarlar arası tonunda, içi matriks tonunda, kristaların içi yine zarlar arası tonunda
    if V["fill"]:
        ims_col, mat_col, op = V["fill"]
        fills.append(f'<path d="{_path(F.outline(R))}" fill="{ims_col}" opacity="{op * vis:.2f}"/>')
        fills.append(f'<path d="{_path(F.outline(Ri))}" fill="{mat_col}" opacity="{op * vis:.2f}"/>')
        lf = V.get("lumen_fill")
        for c in cr:
            fills.append(f'<path d="{_path([F.pt(a_, u_) for a_, u_ in lumen(c)])}" fill="{lf[0] if lf else ims_col}" '
                         f'opacity="{(lf[1] if lf else op) * vis:.2f}"/>')
    gcol, gop, gstrong = V["glow"]
    if gop > 0:                                     # matriksin sıcaklığı: eksen boyunca yumuşak ışık
        k = 0.0
        while k <= F.L:
            x, y, _tx, _ty = F.at(k)
            glows.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{1.25 * R:.1f}" fill="url(#{_glow_fill(gcol, gstrong)})" opacity="{gop * vis:.3f}"/>')
            k += 0.9 * R

    # dış zar
    step, rad, col, rg, op = V["om"]
    for (x, y) in walk(F.outline(R), step, closed=True):
        dots.append((x, y, rad * (0.94 + 0.12 * rng.random()), tone(col, rg), op * vis))
        st["om"] += 1

    # iç zar: iki yanda sınır boyunca gider; kristada içeri kıvrılır (kesintisiz yol) ya da (eski dil) ayrık çizgiler
    step, rad, col, rg, op = V["im"]
    paths = []
    if V["fold"]:
        for sgn in (1.0, -1.0):
            p = [(0.0, sgn * Ri)]
            for c in (c for c in cr if c[1] == sgn):
                p += lumen(c)
            p.append((F.L, sgn * Ri))
            paths.append([F.pt(a_, u_) for a_, u_ in p])
        n_cap = 12                                  # iç zarın iki yuvarlak başı
        paths.append([F.pt(F.L + Ri * math.sin(math.pi * k / n_cap), Ri * math.cos(math.pi * k / n_cap)) for k in range(n_cap + 1)])
        paths.append([F.pt(-Ri * math.sin(math.pi * k / n_cap), -Ri * math.cos(math.pi * k / n_cap)) for k in range(n_cap + 1)])
    else:
        paths.append(F.outline(Ri) + [F.outline(Ri)[0]])
        for c in cr:
            a0, sgn, depth, bow, tilt = c
            c2 = (a0, sgn, depth, bow, tilt)
            for side in (-1, 1):
                paths.append([F.pt(a_, u_ * 0.88 if abs(u_) > 0.88 * Ri else u_) for a_, u_ in wall(c2, side)])
    for p in paths:
        for (x, y) in walk(p, step):
            dots.append((x, y, rad * (0.94 + 0.12 * rng.random()), tone(col, rg), op * vis))
            st["im"] += 1

    # ATP sentaz başları: kıvrımın matrikse bakan iki yüzünde; uca doğru sıklaşır
    dens, acol = V["atps"]
    if dens > 0:
        off = 0.5 * w + max(1.4, 12.0 * px_nm)
        for c in cr:
            a0, sgn, depth, bow, tilt = c
            m = max(2, int(depth / 3.2))
            for k in range(1, m + 1):
                v = k / m
                for side in (-1.0, 1.0):
                    if rng.random() < (0.95 if k >= m - 1 else dens):
                        x, y = F.pt(a0 + side * off + bow * math.sin(math.pi * v) + tilt * v, sgn * (Ri - depth * v))
                        dots.append((x, y, max(0.62, min(1.1, 5.0 * px_nm)), tone(acol, (0.62, 0.95)), 0.90 * vis))   # F1 başı ~10 nm
                        st["atps"] += 1

    def in_lumen(a_, u_, pad):
        for (a0, sgn, depth, bow, tilt) in cr:
            if abs(a_ - a0) < 0.5 * w + abs(bow) + abs(tilt) + pad and sgn * u_ > Ri - depth - 0.5 * w - pad:
                return True
        return False

    def matrix_point(pad):
        for _ in range(40):
            a_, u_ = rng.uniform(-0.5 * Ri, F.L + 0.5 * Ri), rng.uniform(-1.0, 1.0) * (Ri - pad)
            over = max(0.0, -a_, a_ - F.L)
            if math.hypot(over, u_) > Ri - pad or in_lumen(a_, u_, pad):
                continue
            return F.pt(a_, u_)
        return None

    area = 2.0 * Ri * F.L + math.pi * Ri * Ri
    for _ in range(int(V["gran"] * area / 34.0)):   # matriksin tanecikleri (enzimler)
        p = matrix_point(1.6)
        if p:
            dots.append((p[0], p[1], rng.uniform(0.55, 0.95), tone(MATRIX_COL, (0.42, 0.78)), 0.62 * vis))
            st["gran"] += 1
    if V["ribo"]:
        for _ in range(int(area / 420.0)):          # mitokondri ribozomları (~25 nm)
            p = matrix_point(2.4)
            if p:
                dots.append((p[0], p[1], max(1.1, 12.5 * px_nm), tone(RIBO_COL, (0.42, 0.66)), 0.72 * vis))
                st["ribo"] += 1
    if V["dna"]:
        for _ in range(max(1, int(round(F.L / 110.0)))):   # kendi DNA'sının yumakları (~100 nm)
            p = matrix_point(0.5 * r4.NUCLEOID_NM * px_nm + 1.0)
            if not p:
                continue
            rn = 0.5 * r4.NUCLEOID_NM * px_nm
            glows.append(f'<circle cx="{p[0]:.1f}" cy="{p[1]:.1f}" r="{1.5 * rn:.1f}" fill="url(#{_glow_fill(DNA_COL)})" opacity="{0.40 * vis:.3f}"/>')
            for _k in range(26):
                a2, d2 = rng.random() * 6.283, rn * rng.random() ** 0.6
                dots.append((p[0] + d2 * math.cos(a2), p[1] + d2 * math.sin(a2), 0.72, tone(DNA_COL, (0.62, 0.95)), 0.9 * vis))
            st["dna"] += 1
    return {"fills": fills, "glows": glows, "dots": dots, "outline": F.outline(R), "stats": st, "length": F.L, "R": R}


def svg(m):
    """Tek başına çizim için: build() sonucunu SVG parçalarına çevir (fills, glows, noktalar)."""
    st = oc.Stipple(r_step=0.05, op_step=0.05, by_radius=True)
    for (x, y, r, col, op) in m["dots"]:
        st.add(x, y, r, col, op)
    return "\n".join(m["fills"]) + "\n" + "\n".join(m["glows"]) + "\n" + st.svg()
