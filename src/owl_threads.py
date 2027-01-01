# -*- coding: utf-8 -*-
"""
owl_threads.py — halkalar arası iplikler: çizim  (yollar ve dikişin yeri owl_seam.py'de)

Poster bir sarmal gibi okunur: aynı DNA ipliği R1'deki nükleotitten çıkar, R2'de çift sarmal, R3'te kromatin lifi
olur ve R4'te zarın altındaki kromatine karışır. Bu dosya halkaların arasındaki geçiş parçalarını çizer; her parça
iki komşu halkanın kendi çizim diliyle kurulur ve yol boyunca büyütme sürekli değişir.

    S0  R0 → R1   yalnız merkez DNA'nın karbonu iken: merkezdeki DNA parçasının 5′ ucundan R1'deki nükleotidin 3′
                  oksijenine giden nokta izi (S1'in iziyle aynı dil; merkezin yanında ince, R1'in yanında S1'inki kadar)
    S1  R1 → R2   merdiven (owl_seam.S1_LOOK = "ladder"): sarmalın açılmış ucu, iki zincir ve dört baz çifti atom atom.
                  Bu ölçekte (2,6–4,2 px/Å) elektron bulutları birbirine karışır: bulutlar seyrek, üstünde bağ iskeleti
                  (ince nokta sıraları) çizilir; bazların arasında hidrojen bağları. Karbona bağlı hidrojenler çizilmez.
                  Turun iki zincirinin ucu noktalı bağlantılarla merdivenin iki zincirine bağlanır; uçtan R1'e iz gider.
                  İlk hâl ("chain"): küçülen nükleotitler (R1'in elektron bulutu diliyle): 8.3 px/Å'dan turun ölçeğine (1.83 px/Å).
                  Her nükleotit zincirdeki gibi durur: 3' oksijeni bir öncekinin fosfatına, fosfatı tura doğru bakar;
                  bazlar sarmalın eksenine dönüktür. R1'deki nükleotide ince bir nokta izi bağlar.
    S2  R2 → R3   incelen çift sarmal (R2'nin diliyle; DNA turu basamaklıysa o da basamaklı): 1.83 → 0.36 px/Å; baz çifti
                  adımı ve dönüşü aynı kalır
    S3  R3 → R4   küçülen nükleozomlar (R3'ün lif diliyle; en küçükleri R4'ün nükleozom işaretiyle): 0.36 → 0.053 px/Å
    RNA R3 → R4   RNA polimeraz II'nin ipliği R3'te küçük bir spliceosomun içinden geçip sınıra gelir (R3 çizer); burada
                  R4'te kromatin alanlarının arasından bir pora gider, pordan geçer ve sitoplazmada üzerine ribozomlar
                  dizilir (polizom); ucu sönerek biter

Katman sırası: halkaların üstünde, yazıların altında (owl_build.assemble). Gradyanlar halkaların kendi kayıtlarına
yazılır; bu yüzden prepare() halkaların defs() çağrılarından önce çalışır.

Yalnız standart kütüphane gerekir.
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

SEED = r1.SEED + 900
S1_TRAIL_STEP = 3.8                 # S1: R1'e giden izde noktalar arası (px)
S1_TRAIL_DOT = (1.05, 1.65)         # izin nokta yarıçapı: zincirin yanında → R1'deki nükleotidin yanında (px)
S1_TRAIL_OP = 0.90                  # iz R1'in suyunun içinden geçer: açık renkli ve altı ışıklı çizilir ki seçilsin
S1_TRAIL_GLOW = (5.5, 8.5, 0.30)    # izin altındaki ışık: yarıçap (zincirin yanında → R1'in yanında), opaklık
S1_HB_COL = "#D6E6FF"               # S1 (merdiven): bazlar arasındaki hidrojen bağlarının noktaları
S1_HB_STEP, S1_HB_DOT, S1_HB_OP = 0.50, 0.15, 0.85          # aralık (Å), yarıçap (Å; en az 0,45 px), opaklık
S1_LADDER_SPAN = 14.0               # derinlik tonlaması için merdivenin kalınlığı (Å)
S1_LADDER_K = 0.45                  # merdivende elektron bulutlarının yoğunluğu (R1'in ön plan moleküllerine göre)
S1_LADDER_GLOW = 0.75               # atomların altındaki ışığın çarpanı
S1_BOND_STEP, S1_BOND_DOT, S1_BOND_OP, S1_BOND_TONE = 0.85, 0.105, 0.90, 0.92     # bağ iskeleti: nokta aralığı (px), yarıçap (Å), opaklık, ton
S1_LINK_STEP, S1_LINK_DOT, S1_LINK_OP = 2.3, 0.95, 0.72     # tura bağlantılar ve süren uç: nokta aralığı (px), yarıçap (px), opaklık
S1_LINK_GLOW = (4.6, 0.22)          # bağlantıların altındaki ışık: yarıçap (px), opaklık
S1_STUB_N = 3
S0_TRAIL_STEP = 3.6                 # S0: merkezden R1'e giden izde noktalar arası (px)
S0_TRAIL_DOT = (0.75, 1.55)         # izin nokta yarıçapı: merkezdeki parçanın ucunda → R1'deki nükleotidin yanında (px)
S0_TRAIL_GLOW = (3.2, 7.5, 0.16, 0.30)   # izin altındaki ışık: yarıçap (uçtan uca), opaklık (çemberin içinde → R1'in suyunda)
S0_FADE_IN = 14.0                   # iz, parçanın ucundan bu yol boyunca belirir (px)
S2_BB_POW = 0.5                     # S2: zincir izinin yoğunluğu (px başına nokta) ölçekle (s / s_tur)^S2_BB_POW azalır
S3_GLYPH_PX = 9.0                   # S3: diski bundan küçük nükleozom R4'ün işaretiyle çizilir
S3_LINK_STEP = 1.25                 # S3: bağlayıcı DNA noktaları arası (px)
RNA_DOT = (0.95, 0.88)              # RNA ipliği: nokta yarıçapı R3'ün sınırında → R4'ün içinde (px); R4'e girerken incelir
RNA_THIN_PX = 60.0                  # incelmenin sürdüğü yol (px)
RNA_GLOW = (4.5, 0.18)              # ipliğin altındaki ışık: yarıçap (px), opaklık

_BUILT = {}
SKIP = set()                        # çizilmeyecek parçalar (owl_build.setup doldurur): yeni düzende RNA'nın çekirdekteki yolu owl_nuc'tadır


def reset():
    _BUILT.clear()


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(a):
    h = math.sqrt(_dot(a, a)) or 1.0
    return (a[0] / h, a[1] / h, a[2] / h)


# ------------------------------------------------------------------ S1: R1 → R2 (küçülen nükleotitler)
def nucleotide_frame(mol, i_p, i_o3):
    """Nükleotidin zincir çerçevesi (öz dönme): x ekseni O3' → P; baz, zincirin −y yanında ve görünüm düzleminde;
    z izleyiciye. Döner: (R, O3'–P orta noktası, O3'–P uzaklığı Å)."""
    at = mol["atoms"]
    P, O = at[i_p]["p"], at[i_o3]["p"]
    mid = tuple(0.5 * (P[i] + O[i]) for i in range(3))
    ex = _unit(_sub(P, O))
    ns = [a["p"] for a in at if a["el"] == "N"]
    c = tuple(sum(p[i] for p in ns) / len(ns) for i in range(3))
    w = _sub(c, mid)
    h = _dot(w, ex)
    ey = _unit((-(w[0] - h * ex[0]), -(w[1] - h * ex[1]), -(w[2] - h * ex[2])))
    return (ex, ey, _cross(ex, ey)), mid, math.dist(P, O)


def _s1_ladder(cv, rng, lad, n):
    """Merdiven hâlindeki S1'in çizimi: atomlar (arkadan öne), bağ iskeleti, hidrojen bağları, tura bağlantılar, B
    zincirinin süren ucu. Bu ölçekte elektron bulutları birbirine karışır: bulutlar seyrek çizilir, üstüne bağlar ince
    nokta sıralarıyla gelir (yapı formülü gibi okunur). Karbona bağlı hidrojenler çizilmez (iskelet formülündeki gibi);
    azota ve oksijene bağlı olanlar (hidrojen bağı kuranlar) çizilir."""
    atoms, bonds = lad["mol"]["atoms"], lad["mol"]["bonds"]
    et, er = lad["e"], lad["d"]
    heavy_of = {}
    for i, j, _o in bonds:
        for h, a in ((i, j), (j, i)):
            if atoms[h]["el"] == "H":
                heavy_of[h] = a
    shown = [i for i, a in enumerate(atoms) if a["el"] != "H" or atoms[heavy_of[i]]["el"] in ("N", "O")]
    keep = set(shown)
    for i in sorted(shown, key=lambda i: atoms[i]["p"][2]):
        one = dict(atoms[i], p=(0.0, 0.0, lad["depth"][i]))
        (x, y), s = lad["xy"][i], lad["scale"][i]
        r_item = 0.5 * S1_LADDER_SPAN * s
        cv.glow.extend(r1.atom_glows([one], x, y, et, er, s, r_item, 1.0, S1_LADDER_GLOW))
        dots = r1.molecule_dots({"atoms": [one]}, r1._k(s, "main") * S1_LADDER_K, rng, None, glint=True)
        n["dot"] += r1.draw_dots(cv.st, dots, x, y, et, er, s, r_item, 1.0, r1.DOT["main"], r1.OPAC["main"])
    for i, j, _o in bonds:                                  # bağ iskeleti: iki yarısı iki atomun renginde
        if i not in keep or j not in keep:
            continue
        p0, p1 = lad["xy"][i], lad["xy"][j]
        s = 0.5 * (lad["scale"][i] + lad["scale"][j])
        m = max(2, int(math.dist(p0, p1) / S1_BOND_STEP + 0.5))
        thin = "H" in (atoms[i]["el"], atoms[j]["el"])
        for q in range(m):
            t = (q + 0.5) / m
            cv.st.add(p0[0] + (p1[0] - p0[0]) * t, p0[1] + (p1[1] - p0[1]) * t, S1_BOND_DOT * s * (0.7 if thin else 1.0),
                      r1.shade(atoms[i if t < 0.5 else j]["el"], S1_BOND_TONE, 1.0), S1_BOND_OP * (0.8 if thin else 1.0))
            n["dot"] += 1
    for (p0, p1, s) in lad["hb"]:                           # hidrojen bağları: iki bazın arasında soluk noktalar
        m = max(3, int(math.dist(p0, p1) / (S1_HB_STEP * s)))
        for i in range(1, m):
            t = 0.24 + 0.52 * i / m
            cv.st.add(p0[0] + (p1[0] - p0[0]) * t, p0[1] + (p1[1] - p0[1]) * t, max(0.45, S1_HB_DOT * s), S1_HB_COL, S1_HB_OP)
            n["dot"] += 1
    for c in lad["links"]:                                  # turun iki zincirinden merdivenin iki zincirine
        m = max(2, int(c["len"] / S1_LINK_STEP))
        for i in range(1, m):
            x, y, _fx, _fy = c["at"](c["len"] * i / m)
            cv.st.add(x + rng.gauss(0.0, 0.15), y + rng.gauss(0.0, 0.15), S1_LINK_DOT * (0.9 + 0.2 * rng.random()),
                      r1.shade("P", 0.78 + 0.18 * rng.random(), 1.0), S1_LINK_OP)
            if i % 2 == 0:
                cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{S1_LINK_GLOW[0]:.1f}" fill="url(#r1g-P)" opacity="{S1_LINK_GLOW[1]:.3f}"/>')
            n["dot"] += 1
    x0, y0 = lad["stub"]                                    # B zinciri de sürer: ucundan birkaç sönen nokta
    for i in range(1, S1_STUB_N + 1):
        f = 1.0 - i / (S1_STUB_N + 1.0)
        cv.st.add(x0 + er[0] * i * S1_LINK_STEP * 1.3, y0 + er[1] * i * S1_LINK_STEP * 1.3, S1_LINK_DOT * (0.8 + 0.4 * f),
                  r1.shade("P", 0.80, 1.0), S1_LINK_OP * f)
        n["dot"] += 1
    n["units"] = lad["mol"]["rungs"]
    n["atoms"] = len(atoms)


def _s1(cv, rng):
    S1 = seam.s1()
    A = S1["anchor"]
    n = {"dot": 0, "units": 0, "trail": 0, "anchored": bool(A["P"])}
    mol = A["mol"] or r1.molecules().get("DAMP")
    if mol is None:                                         # nükleotidin geometrisi yoksa zincir çizilmez
        return n
    if A["mol"]:
        i_p, i_o3 = A["iP"], A["iO3"]
    else:                                                   # R1'in başka sürümü: atomları molekülden bul
        at = mol["atoms"]
        i_p = next(i for i, a in enumerate(at) if a["el"] == "P")
        i_o3 = next(i for i, a in enumerate(at) if a["el"] == "O" and math.dist(a["p"], at[i_p]["p"]) > 1.9
                    and sum(1 for b in at if b["el"] == "H" and math.dist(a["p"], b["p"]) < 1.2) == 1)
    R, mid, d_op = nucleotide_frame(mol, i_p, i_o3)
    mR = r1._mul(R, mid)
    atoms = [dict(a, p=r1._mul(R, a["p"])) for a in mol["atoms"]]
    span = mol["span_A"]
    lad = S1["ladder"]
    if lad:                                                 # merdiven: çift zincir, dört baz çifti, atom atom
        _s1_ladder(cv, rng, lad, n)
    for u in (() if lad else S1["units"]):
        s = u["s"]
        et = u["f"]                                         # x: akış yönü (fosfat tura bakar)
        er = (et[1], -et[0])                                # y: iç yan; baz −y'de, yani sarmalın eksenine (dışa) dönük
        ox = u["x"] - s * (mR[0] * et[0] + mR[1] * er[0])
        oy = u["y"] - s * (mR[0] * et[1] + mR[1] * er[1])
        r_item = 0.5 * span * s
        cv.glow.extend(r1.atom_glows(atoms, ox, oy, et, er, s, r_item, 1.0))
        dots = r1.molecule_dots(mol, r1._k(s, "main"), rng, R, glint=True)
        n["dot"] += r1.draw_dots(cv.st, dots, ox, oy, et, er, s, r_item, 1.0, r1.DOT["main"], r1.OPAC["main"])
        n["units"] += 1
    # iz: zincirin R1 yanındaki ucundan kapıya, oradan R1'deki nükleotidin fosfatına (yoksa sınırın içinde söner)
    tr = S1["trail"]
    m = max(2, int(tr["len"] / S1_TRAIL_STEP))
    for i in range(1, m):
        u = i / m
        x, y, _fx, _fy = tr["at"](u * tr["len"])
        fade = 1.0 if A["P"] else max(0.0, 1.0 - u) ** 1.2
        if fade <= 0.03:
            continue
        rad = S1_TRAIL_DOT[0] + (S1_TRAIL_DOT[1] - S1_TRAIL_DOT[0]) * u
        cv.st.add(x + rng.gauss(0.0, 0.2), y + rng.gauss(0.0, 0.2), rad * (0.92 + 0.16 * rng.random()),
                  r1.shade("P", 0.82 + 0.16 * rng.random(), 1.06), S1_TRAIL_OP * fade)
        cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{S1_TRAIL_GLOW[0] + (S1_TRAIL_GLOW[1] - S1_TRAIL_GLOW[0]) * u:.1f}" '
                       f'fill="url(#r1g-P)" opacity="{S1_TRAIL_GLOW[2] * fade:.3f}"/>')
        n["trail"] += 1
    n["d_o3_p_A"] = d_op
    return n


# ------------------------------------------------------------------ S0: R0 → R1 (merkezdeki DNA parçasından R1'deki nükleotide)
def _s0(cv, rng):
    S0 = seam.s0()
    n = {"trail": 0, "anchored": bool(S0 and S0["anchor"]["O3"])}
    if not S0:
        return n
    tr = S0["trail"]
    m = max(2, int(tr["len"] / S0_TRAIL_STEP))
    for i in range(1, m):
        u = i / m
        sig = u * tr["len"]
        x, y, _fx, _fy = tr["at"](sig)
        fade = min(1.0, sig / S0_FADE_IN) ** 1.5
        if not n["anchored"]:                               # R1'de nükleotit yoksa çemberin kenarında söner
            fade *= max(0.0, 1.0 - u) ** 1.2
        if fade <= 0.03:
            continue
        rad = S0_TRAIL_DOT[0] + (S0_TRAIL_DOT[1] - S0_TRAIL_DOT[0]) * u
        cv.st.add(x + rng.gauss(0.0, 0.2), y + rng.gauss(0.0, 0.2), rad * (0.92 + 0.16 * rng.random()),
                  r1.shade("P", 0.82 + 0.16 * rng.random(), 1.06), S1_TRAIL_OP * fade)
        cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{S0_TRAIL_GLOW[0] + (S0_TRAIL_GLOW[1] - S0_TRAIL_GLOW[0]) * u:.1f}" '
                       f'fill="url(#r1g-P)" opacity="{(S0_TRAIL_GLOW[2] + (S0_TRAIL_GLOW[3] - S0_TRAIL_GLOW[2]) * u) * fade:.3f}"/>')
        n["trail"] += 1
    n["len_px"] = tr["len"]
    return n


# ------------------------------------------------------------------ S2: R2 → R3 (incelen çift sarmal)
def _s2(cv, rng):
    LP, FD = r2.lap(), r2.folds()
    n = {"dot": 0, "blob": 0, "bp": 0}
    for j, seg in enumerate(seam.s2_folds()):
        key = f"SEAM-S2-{j}"
        s = seg["s"]
        k = s / LP["s"]
        FD[key] = seg["fold"]
        r2.STYLE[key] = dict(r2.LAP_STYLE, blob_r=r2.STYLE_DEF["blob_r"] * s, k_cloud=r2.LAP_K_CLOUD * k * k,
                             sig_c=r2.LAP_SIG_C * s, k_bb=r2.LAP_K_BB * k ** S2_BB_POW,
                             sig_b=r2.STYLE_DEF["sig_b"] * s, glow_r=8.0 * s)
        r2.BODY[key], r2.PART[key] = r2.BODY["LAP"], r2.PART["LAP"]
        if r2.LAP_LOOK == "rungs":                           # DNA turuyla aynı görünüş: basamaklar küçülerek söner
            c = r2.draw_rungs(cv, key, LP["item"], rng, seg["rungs"], seg["beads"], q=k)
        else:
            c = r2.draw_fold(cv, key, LP["item"], rng, "main")
        n["dot"] += c["cloud"] + c["bb"]
        n["blob"] += c["blob"]
        n["bp"] += seg["n_bp"]
    return n


# ------------------------------------------------------------------ S3: R3 → R4 (küçülen nükleozomlar)
def _dna_line(cv, pts, s0, s1, rng):
    """Bağlayıcı DNA: eksen boyunca iki zincirin fosfatları gibi dizilen noktalar (lifteki bağlayıcıların küçüğü).
    pts: tuval noktaları (eşit aralıklı); s0, s1: yolun başında ve sonunda ölçek (px/Å)."""
    n, m, ph = len(pts), 0, rng.random() * 6.283
    for i, (x, y) in enumerate(pts):
        u = i / max(1, n - 1)
        s = s0 + (s1 - s0) * u
        k = s / r3.FIBER_SCALE
        j0, j1 = max(0, i - 1), min(n - 1, i + 1)
        tx, ty = seam.unit2(pts[j1][0] - pts[j0][0], pts[j1][1] - pts[j0][1])
        ph += 2.0 * math.pi * S3_LINK_STEP / (r3.BP_TURN * r3.RISE * s)
        for sg in (0.0, math.pi):
            if k < 0.45 and sg:                             # çok incelince tek sıra nokta yeter
                continue
            off = 9.5 * s * math.sin(ph + sg)
            depth = 0.5 + 0.5 * math.cos(ph + sg)
            cv.st.add(x - ty * off + rng.gauss(0.0, 0.12), y + tx * off + rng.gauss(0.0, 0.12),
                      max(0.60, 0.94 * k ** 0.5) * (0.80 + 0.30 * depth),
                      r2.shade(r3.DNA_COL, 0.44 + 0.40 * depth, 0.95), min(0.96, 0.50 + 0.45 * depth))
            m += 1
        if i % 4 == 0:
            cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{max(3.0, 27.0 * k):.1f}" '
                           f'fill="url(#{r3._glow_fill(r3.DNA_COL)})" opacity="0.085"/>')
    return m


def _unit_geometry(FB, slot, centre, rho, alpha, about=None):
    """Lifteki bir nükleozomun (slot) küçültülmüş ve döndürülmüş kopyası. Koordinatlar lifinki gibi (px; tuval merkezine
    göre, y yukarı). centre: yeni merkez (None → about noktası sabit kalır); rho: küçültme; alpha: düzlemde dönme (rad)."""
    S = FB["slots"][slot]
    c0 = S["c"]
    ca, sa = math.cos(alpha), math.sin(alpha)
    if centre is None:                                      # 'about' noktası yerinde kalır, nükleozom ona doğru küçülür
        centre = tuple(about[i] + rho * (c0[i] - about[i]) for i in range(3))

    def T(p):
        dx, dy, dz = p[0] - c0[0], p[1] - c0[1], p[2] - c0[2]
        return (centre[0] + rho * (ca * dx - sa * dy), centre[1] + rho * (sa * dx + ca * dy), centre[2] + rho * dz)

    def Tv(v):
        return (ca * v[0] - sa * v[1], sa * v[0] + ca * v[1], v[2])

    return {"c": T(c0), "bpc": [T(p) for p in S["bpc"]], "p1": [T(p) if p else None for p in S["p1"]],
            "p2": [T(p) if p else None for p in S["p2"]],
            "hist": [T(b[:3]) + (b[3] * rho, b[4], Tv(b[5]), b[6]) for b in S["hist"]],
            "soft": [T(b[:3]) + (b[3] * rho, b[4], Tv(b[5]), b[6]) for b in S["soft"]]}


def _draw_nucleosome(cv, FB, G, s, rng):
    """Lifin diliyle bir nükleozom: histon öğeleri, DNA'nın fosfatları (px başına lifteki sayıda) ve yumuşak gövde."""
    cols = r3.COL["NUC"]
    k = s / FB["s"]
    r_p = r3.P_BEAD * s
    h_step = max(1, int(round((r3.DOT_PX / (12.3 * s)) ** 2)))          # histon öğeleri ekranda ~DOT_PX aralıklı kalsın
    P = [b[:3] + (b[3] * math.sqrt(h_step),) + b[4:] for b in G["hist"][::h_step]]
    p_step = max(2, int(round(2.0 / k)))                    # lifte her iki fosfattan biri çizilir; küçüldükçe seyrelir
    for strand, par in ((G["p1"], 0), (G["p2"], 1)):
        idx = 0
        for j, p in enumerate(strand):
            if p is None:
                continue
            idx += 1
            if idx % p_step == par % p_step:
                P.append(p + (r_p, "d", _unit(_sub(p, G["bpc"][j])), 1.0))
    r_step = max(1, int(round(r3.ROPE_EVERY / k)))
    rope = [q + (r3.ROPE_R * s, "d", (-0.30, 0.45, 0.84), 1.0) for q in G["bpc"][::r_step]]
    soft = G["soft"][::max(1, int(round(1.0 / k)))]
    nb = r3.soft(cv, soft + rope, FB["item"], "main", cols, r3.BODY["NUC"])
    return r3.paint(cv, P, FB["item"], rng, "main", cols, 12.3 * s * math.sqrt(h_step)), nb


def _s3(cv, rng):
    FB = r3.fiber()
    S3 = seam.s3()
    sm = FB["seam"]
    nuc = FB["nuc"]
    i_first, i_last = nuc.index(sm["first"]), nuc.index(sm["last"])
    n = {"dot": 0, "blob": 0, "units": len(S3["units"]), "drawn_as_fibre": 0}
    ends = []                                               # birim başına (giriş ucu, çıkış ucu, ölçek): tuval, y aşağı
    for j, u in enumerate(S3["units"]):
        s = u["s"]
        rho = s / FB["s"]
        fx, fy = u["f"]
        if u["disc"] < S3_GLYPH_PX:                         # R4'ün nükleozom işareti (çekirdek + çevresinde DNA noktaları)
            n["dot"] += r4.nuc_dots(cv.st, u["x"], u["y"], s * 10.0, "e", rng, 1.0)
            out = (u["x"] - 0.46 * u["disc"] * fy, u["y"] + 0.46 * u["disc"] * fx)          # dış yan (dış normal: (−fy, fx))
            ends.append((out, out, s))
            continue
        i = max(i_first, i_last - j)                        # lifin çizilmeyen nükleozomları sırayla kalıp olur
        slot = nuc[i]
        if j == 0:                                          # ilki yerinde kalır: R3'ün çizdiği bağlayıcının ucuna doğru küçülür
            G = _unit_geometry(FB, slot, None, rho, 0.0, about=FB["slots"][slot]["bpc"][-1])
        else:
            ka, kb = FB["slots"][nuc[i - 1]]["c"], FB["slots"][nuc[i + 1]]["c"]
            a_fib = math.atan2(ka[1] - kb[1], ka[0] - kb[0])            # lifin oradaki akış yönü (saat yönünün tersine; y yukarı)
            G = _unit_geometry(FB, slot, (u["x"] - oc.CX, oc.CY - u["y"], 0.0), rho, math.atan2(-fy, fx) - a_fib)
        dots, blobs = _draw_nucleosome(cv, FB, G, s, rng)
        n["dot"] += dots
        n["blob"] += blobs
        n["drawn_as_fibre"] += 1
        ends.append(((oc.CX + G["bpc"][0][0], oc.CY - G["bpc"][0][1]), (oc.CX + G["bpc"][-1][0], oc.CY - G["bpc"][-1][1]), s))
    # bağlayıcılar: sonraki (daha küçük) birimin çıkış ucundan bu birimin giriş ucuna, lifteki sırayla; dışa doğru hafif kavisli
    for a, b in zip(ends, ends[1:]):
        p0, p1 = b[1], a[0]
        if math.dist(p0, p1) < 1.5:
            continue
        mx, my = 0.5 * (p0[0] + p1[0]), 0.5 * (p0[1] + p1[1])
        rr = math.hypot(mx - oc.CX, my - oc.CY)
        ox, oy = (mx - oc.CX) / rr, (my - oc.CY) / rr       # dışa
        t = seam.unit2(p1[0] - p0[0], p1[1] - p0[1])
        d0 = seam.unit2(t[0] + 0.7 * ox, t[1] + 0.7 * oy)
        d1 = seam.unit2(t[0] - 0.7 * ox, t[1] - 0.7 * oy)
        C = seam.curve(p0, d0, p1, d1, 0.8, 0.8, n=40)
        m = max(2, int(C["len"] / S3_LINK_STEP))
        n["dot"] += _dna_line(cv, [C["at"](C["len"] * i / m)[:2] for i in range(m + 1)], b[2], a[2], rng)
    return n


# ------------------------------------------------------------------ RNA ipliği: R4'te pora, pordan sitoplazmaya
def _rna(cv, rng):
    R = seam.rna4()
    n = {"dot": 0, "ribosomes": 0, "where": []}
    if not R:
        return n
    col = r3.RNA_COL
    gid = r3._glow_fill(col)
    T = ostyle.thread()                                     # B ve C'de iplik belirginleşir (owl_style.THREAD; A'da çarpanlar 1)
    glow_r, glow_op = RNA_GLOW[0] * T["rna_glow_r"], RNA_GLOW[1] * T["rna_glow"]
    pts = R["nuc"] + R["pore"][1:]
    for i, (x, y) in enumerate(pts):                        # R3'teki ipliğin devamı: aynı nokta dili, R4'e girerken incelir
        u = min(1.0, i * 2.0 / RNA_THIN_PX)
        rad = (RNA_DOT[0] + (RNA_DOT[1] - RNA_DOT[0]) * u) * T["rna_dot"] * (0.85 + 0.30 * rng.random())
        cv.st.add(x + rng.gauss(0.0, 0.30), y + rng.gauss(0.0, 0.30), rad, r2.shade(col, 0.62 + 0.30 * rng.random(), 0.95), 0.86)
        n["dot"] += 1
        if i % 3 == 0:
            cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{glow_r:.1f}" fill="url(#{gid})" opacity="{glow_op:.3f}"/>')
    u_last = max((r[3] for r in R["ribo"]), default=0.0)
    m = len(R["cyto"])
    onward = seam.rna5() is not None                        # R5 çizilirken iplik burada sönmez: R5'e uzanır (_rna5)
    for i, (x, y) in enumerate(R["cyto"][1:], start=1):     # sitoplazma: son ribozomdan sonra seyrelip söner
        u = i / max(1, m - 1)
        f = 1.0 if (u <= u_last or onward) else max(0.0, 1.0 - (u - u_last) / max(1e-6, 1.0 - u_last)) ** 1.3
        if f <= 0.04 or rng.random() > 0.30 + 0.70 * f:
            continue
        cv.st.add(x + rng.gauss(0.0, 0.30), y + rng.gauss(0.0, 0.30), RNA_DOT[1] * T["rna_dot"] * (0.60 + 0.40 * f) * (0.85 + 0.30 * rng.random()),
                  r2.shade(col, (0.62 + 0.30 * rng.random()) * (0.65 + 0.35 * f), 0.95), 0.86 * (0.30 + 0.70 * f))
        n["dot"] += 1
        if i % 3 == 0:
            cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{glow_r:.1f}" fill="url(#{gid})" opacity="{glow_op * f:.3f}"/>')
    for (x, y, s, _u) in R["ribo"]:                         # polizom: R4'ün ribozom işaretiyle
        n["dot"] += r4.draw_part(cv, "RIBO", x, y, r1.UP[0], r1.UP[1], 0.1 * s, rng, tone=1.0, dot_px=2.3, lit=0.26,
                                 rot=r1.rot_random(rng), lift=0.5, kdot=1.45)
        n["ribosomes"] += 1
    # yer denetimi için kayıt (owl_check): iplik çekirdekte, por parçası zarda, ribozomlar ve sitoplazma parçası dışarıda
    n["where"] = [{"key": "RNA", "place": "nuc", "pts": R["nuc"][8::10]},
                  {"key": "RNA", "place": "env", "pts": R["pore"][::6]},
                  {"key": "RNA", "place": "cyt", "pts": R["cyto"][8::6]},
                  {"key": "RIBO", "place": "cyt", "pts": [(x, y) for (x, y, _s, _u) in R["ribo"]]}]
    return n


# ------------------------------------------------------------------ RNA ipliği: R4'ten R5'e, ER kesesinin üstüne
def _rna5(cv, rng):
    """R5 çizilirken: iplik R4'te zar ile ER kesesi arasındaki boşlukta sürer, kesenin ucunu dolanıp sınırı geçer ve
    R5'te bir ER kesesinin yüzüne oturur; üzerine ribozomlar dizilir (zara bağlı polizom). Sonrası proteinin yoludur
    (ER → Golgi → hücre zarı): RNA ipliği burada biter."""
    X = seam.rna5()
    n = {"dot": 0, "ribosomes": 0, "where": []}
    if not X:
        return n
    import owl_r5 as r5
    col = r3.RNA_COL
    gid = r3._glow_fill(col)
    T = ostyle.thread()
    glow_r, glow_op = RNA_GLOW[0] * T["rna_glow_r"], RNA_GLOW[1] * T["rna_glow"]
    pts = X["ext"][1:] + X["r5"][1:]
    m = len(pts)
    for i, (x, y) in enumerate(pts):
        f = min(1.0, (m - 1 - i) / 4.0 + 0.4)                 # ucu kısa bir sönmeyle biter
        cv.st.add(x + rng.gauss(0.0, 0.30), y + rng.gauss(0.0, 0.30), RNA_DOT[1] * T["rna_dot"] * (0.85 + 0.30 * rng.random()),
                  r2.shade(col, 0.62 + 0.30 * rng.random(), 0.95), 0.86 * f)
        n["dot"] += 1
        if i % 3 == 0:
            cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{glow_r:.1f}" fill="url(#{gid})" opacity="{glow_op * f:.3f}"/>')
    for (x, y, s) in X["ribo4"]:                              # R4'teki uzantıda: R4'ün ribozom işareti
        n["dot"] += r4.draw_part(cv, "RIBO", x, y, r1.UP[0], r1.UP[1], 0.1 * s, rng, tone=1.0, dot_px=2.3, lit=0.26,
                                 rot=r1.rot_random(rng), lift=0.5, kdot=1.45)
        n["ribosomes"] += 1
    RC = r4.COL["RIBO"]
    for (x, y, s) in X["ribo5"]:                              # R5'te zara bağlı polizom: ribozom iki nokta (büyük ve küçük alt birim)
        px = max(2.2, r5.RIBO_NM * s * 1.5)
        a = rng.random() * 6.283
        dx, dy = 0.24 * px * math.cos(a), 0.24 * px * math.sin(a)
        cv.st.add(x + dx, y + dy, 0.95, r2.shade(RC["L"], 0.62 + 0.25 * rng.random(), 1.0), 0.94)
        cv.st.add(x - dx, y - dy, 0.80, r2.shade(RC["R"], 0.62 + 0.25 * rng.random(), 1.0), 0.94)
        n["dot"] += 2
        n["ribosomes"] += 1
    n["where"] = [{"key": "RNA", "place": "cyt", "pts": X["ext"][4::8]}, {"key": "RNA", "place": "cyt5", "pts": X["r5"][4::6]},
                  {"key": "RIBO", "place": "cyt", "pts": [(x, y) for (x, y, _s) in X["ribo4"]]},
                  {"key": "RIBO", "place": "cyt5", "pts": [(x, y) for (x, y, _s) in X["ribo5"]]}]
    return n


# ------------------------------------------------------------------ kurulum
PARTS = (("S1", _s1), ("S2", _s2), ("S3", _s3), ("RNA", _rna), ("RNA5", _rna5), ("S0", _s0))   # sıra tohumu belirler: yeni parça sona eklenir


def prepare():
    """İplikleri bir kez çiz. Halkaların defs() çağrılarından önce çalışmalı (gradyanlar onların kayıtlarına yazılır)."""
    if _BUILT:
        return _BUILT
    groups, stats = [], {}
    for k, (name, fn) in enumerate(PARTS):
        if name in SKIP:                                     # (sıra numarası tohumdur: atlanan parça ötekilerin tohumunu değiştirmez)
            continue
        if name == "RNA5" and seam.rna5() is None:           # R5 çizilmiyorsa bu parça yoktur (çıktı eskisiyle aynı kalır)
            continue
        if name == "S0" and seam.s0() is None:               # merkez DNA'nın karbonu değilse bu parça yoktur
            continue
        cv = r2.Canvas()
        stats[name] = fn(cv, random.Random(SEED + k))
        groups.append("\n".join([f'<g id="THREAD-{name}">', *cv.glow, *cv.blob, cv.st.svg(), *cv.lig, "</g>"]))
    _BUILT.update(groups=groups, stats=stats)
    return _BUILT


def defs():
    prepare()
    return ""


def layout():
    return {"items": []}                                    # owl_check.detail_sheet için: görüş noktaları view_point'ten gelir


def view_point(key):
    """Yakın plan için görüş noktaları (tuval birimi): S1, S2, S3, RNA3 (R3'teki iplik ve spliceosom), RNA4 (R4'teki yol), PORE."""
    if key == "S1":
        S = seam.s1()
        return S["units"][len(S["units"]) // 2]["x"], S["units"][len(S["units"]) // 2]["y"]
    if key == "S2":
        S = seam.s2()
        return S["curve"]["at"](0.45 * S["len"])[:2]
    if key == "S3":
        S = seam.s3()
        return S["curve"]["at"](0.5 * S["len"])[:2]
    R = seam.rna4()
    if key == "RNA3" or not R:
        FB = r3.fiber()
        return (FB["spl"]["ox"], FB["spl"]["oy"]) if FB["spl"] else (FB["pol"]["ox"], FB["pol"]["oy"])
    if key == "PORE":
        return R["tgt"]["x"], R["tgt"]["y"]
    return R["nuc"][len(R["nuc"]) // 2]


def build(info=None, text=True):
    B = prepare()
    if info is not None:
        info.update(stats=B["stats"], dots=sum(v.get("dot", 0) + v.get("blob", 0) + v.get("trail", 0) for v in B["stats"].values()))
    return "\n".join(['<g id="THREADS">', *B["groups"], "</g>"])
