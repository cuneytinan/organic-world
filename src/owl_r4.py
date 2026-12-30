# -*- coding: utf-8 -*-
"""
owl_r4.py — R4 · ORGANEL PARÇASI  (0.1–1 µm): çekirdek zarı ve ilk sitoplazma

Tez: zar içeriyi dışarıdan ayırır; geçiş kapıdan olur. Desen (porlar, ribozom dizileri, kristalar), ATP (mitokondri)
ve Ca²⁺ (zarın lümeni, ER) aynı dekadda buluşur (OWL_SPEC: "kafes çalışır: desen + ATP + Ca²⁺ aynı dekadda buluşur").

Okuma (27 Aralık 2026 kararı): poster, hücre çekirdeğinin içindeki bir karbondan dışa doğru uzaklaşır. Karbon,
çekirdek zarının NEAR_NM içindedir (seçim). Çekirdek birkaç mikrometre olduğundan zar tam çember değildir: karbona en
yakın yerinde (aşağıda, 90°) R4'ün iç kenarına yakın geçer, iki yana doğru uzaklaşır ve ~±88°'de R5'e çıkar. Bu
eğrinin içinde kalan her şey çekirdektedir (owl_locations.json); dışında kalan hilal sitoplazmadır. Halkanın üst
yarısında zar R5'tedir: orada bandın tamamı çekirdeğin içidir.

Ölçek kuralı
  Zarın yolu gerçek geometridir: yarıçap, karbona uzaklığın logaritmasıdır (r = r_iç + bant × log10(d / 100 nm));
  yol, yarıçapı NUC_RADIUS_NM olan kürenin, içindeki bir noktadan görünüşüdür. Düz liflerin (mikrotübül, aktin)
  yayları da böyledir.
  Nesnelerin boyu şartnamenin boyut sıkıştırmasıyla (OWL_SPEC §6.1, oc.draw_size) gelir: bir yarıçaptaki büyütme,
  boyu o yarıçapın uzaklığı kadar olan nesnenin çizim boyundan hesaplanır, ölçek(r) = draw_size(d) / d. İç sınırda
  0.55 px/nm, dış sınırda 0.15 px/nm: dışa gidildikçe her şey yavaşça küçülür (uzaklaşan bir duvar gibi), ama
  halkanın hiçbir yerinde okunamayacak kadar küçülmez. Biçimler bozulmaz; zar boyunca dizilenlerin sıklığı bulunduğu
  yerin ölçeğiyle çizilir (açı ölçeği gerçek değildir: Budassi haritasındaki gibi).

Ne çizilir
  çekirdek   kromatin: 200–300 nm'lik alanların (nükleozom yığınları) zinciri ve aralarındaki boşluklar; zarın altında
             kesintisiz bir tabaka, yalnız porların önünde açılır. Nükleozom içte seçilir (histon amber, DNA mor),
             dışa doğru tek noktaya iner. Boşluklarda RNA-protein tanecikleri ve R3'ün makineleri kendi boylarında.
             Sağ üstte çekirdekçiğin kenarı (tanecikli bileşen).
  zar        iki lipit çift katmanı, arada lümen (Ca²⁺ deposu); iç zarın altında lamina; porlar (7R5J'den iskeletin
             kesiti; kanalda FG pusu, çekirdek yüzünde sepet, sitoplazma yüzünde kısa lifler şematik); dış zarda
             ribozomlar.
  sitoplazma dış zardan çıkan ve serbest duran pürüzlü ER keseleri (ribozomlu), bir IP3 reseptörü ve saldığı Ca²⁺,
             mitokondri ucu (iki zar, kristalar, ATP sentaz), uzun mikrotübüller ve aktin lifleri (uçları sönerek
             uzaklaşır), serbest ribozomlar ve polizomlar, klatrin kaplı kesecik, şaperonin.

Renk sınıfı söyler (R2 ve R3 ile aynı alfabe): protein sıcak aile (yapı amber ve net; düzensiz olanlar ışıltılı),
DNA mor, RNA orkide pembesi, lipit krem, Ca²⁺ camgöbeği.

Ölçüler ve kaynakları: owl_r4_sources.json. Yapıdan gelen parçalar: owl_r4_parts.json (owl_r4_make.py üretir).
Yalnız standart kütüphane gerekir.
"""

import bisect
import json
import math
import os
import random

import owl_core as oc
import owl_grid as grid
import owl_r1 as r1
import owl_r2 as r2
import owl_r3 as r3
import owl_seam as seam
import owl_style as ostyle

K_RING = 4
HERE = os.path.dirname(os.path.abspath(__file__))
PARTS_FILE = os.path.join(HERE, "owl_r4_parts.json")
SEED = r1.SEED + 400
R_IN, R_OUT, W = oc.inner(K_RING), oc.outer(K_RING), oc.width(K_RING)
D_IN_NM = 100.0                     # bandın iç sınırındaki uzaklık

# ------------------------------------------------------------------ ölçüler (nm; kaynaklar owl_r4_sources.json)
NUC_RADIUS_NM = 4470.0              # çekirdeğin yarıçapı: HeLa, 374 µm³'ün küre eşdeğeri
NEAR_NM = 160.0                     # seçim: karbonun zara en yakın uzaklığı
NEAR_DEG = 90.0                     # seçim: en yakın yer aşağıda
PNS_NM = 40.0                       # iki zarın orta düzlemleri arası (lümen 30–50 nm)
BILAYER_NM = 3.8                    # çift katmanda fosfat düzlemleri arası
PORE_HOLE_NM = 52.5                 # zarın por ağzındaki yarıçapı (zardan zara 105 nm)
PORE_PITCH_NM = 252.0               # komşu por merkezleri: 3934 por / 251 µm² → 15.7 por/µm² → 1/√yoğunluk
PORE_JIT = 0.13
LAMINA_NM = 14.0                    # lamina tabakasının kalınlığı
LAMIN_W_NM = 3.5                    # lamin lifinin kalınlığı
LAMIN_LEN_NM = (380.0, 122.0)       # lamin lifinin boyu (ortalama, sapma)
BASKET_NM = 45.0                    # çekirdek sepetinin liflerinin boyu (40–60)
BASKET_RING_NM = 22.0               # seçim: uç halkanın yarıçapı
CYT_FIBRIL_NM = 32.0                # sitoplazma yüzündeki liflerin boyu (30–35)
NUCLEOSOME_NM = 11.0                # nükleozom diskinin çapı (3AFA)
CD_R_NM = (100.0, 150.0)            # kromatin alanının yarıçapı (eni 200–300 nm)
CD_PITCH_NM = 280.0                 # seçim: komşu alan merkezleri (alan + aradaki boşluk)
PERIPH_NM = (200.0, 60.0)           # zarın altındaki kromatin tabakasının kalınlığı (ortalama, sapma)
GC_GRANULE_NM = 17.5                # çekirdekçiğin tanecikli bileşeni: 15–20 nm tanecikler
RNP_NM = (10.0, 20.0)               # boşluklardaki RNA-protein tanecikleri
ER_LUMEN_NM = 50.0                  # ER kesesinin iki zarı arası
MITO_R_NM = 260.0                   # mitokondrinin yarıçapı (çapı 0.5–1 µm)
MITO_IMS_NM = 20.0                  # dış zar ile iç sınır zarı arası
CRISTA_PITCH_NM = 58.0              # seçim: krista aralığı
CRISTA_LUMEN_NM = 25.0              # kristanın iki zarı arası (krista bağlantısı ~25 nm)
NUCLEOID_NM = 100.0                 # mitokondri DNA'sı yumağı
# çekirdekçik (kenarı görünür; gövdesi R5'te): yer ve boy seçimdir, çekirdeğin içinde kalır
NO_DEG, NO_CENTRE_NM, NO_RADIUS_NM = 318.0, 1500.0, 950.0

# ------------------------------------------------------------------ renkler (R2 ve R3 ile aynı alfabe)
DNA_COL, RNA_COL, LIPID, LIPID_TAIL = r3.DNA_COL, r3.RNA_COL, r3.LIPID, r3.LIPID_TAIL
HIST = "#FFB86B"
LAMIN_COL = "#FFB870"
FG_COL = "#FF8FB0"                  # düzensiz FG tekrarları: ışıltılı
BASKET_COL = "#FF96A6"
CA = oc.CALCIUM
COL = {
    "NPC": {"y": "#FFAE62", "i": "#FF8A52", "c": "#FF7F9A", "m": "#F0906A", "l": "#FFD98A", "f": "#FF96A6"},
    "RIBO": {"R": "#D98BD0", "L": "#FFA95C", "r": "#F0A8E0", "S": "#FFD27A"},
    "ATPS": {"F": "#FF9466", "g": "#FFD08A", "c": "#F0705A", "s": "#FFC08A", "o": "#E8866A"},
    "CCV": {"h": "#F2594B", "l": "#FFB08A", "v": LIPID},
    "TRIC": {"p": "#FF96A6", "q": "#FFB3A6"},
    "IP3R": {"p": "#FF8FB0", "u": "#F06A8A"},
}
BODY = {"NPC": "#FF9A5C", "RIBO": "#E8A0C8", "ATPS": "#FF9466", "CCV": "#F2594B", "TRIC": "#FF96A6", "IP3R": "#FF8FB0"}
MT_COL = ("#FFC46B", "#FF8F5A")     # α- ve β-tübülin
ACT_COL = "#FFB23F"
GC_COL = ("#D98BD0", "#FFA95C")     # ön-ribozom: rRNA, protein
MATRIX_COL = "#FF9466"
CYTO_COL = "#FFB08A"

# ------------------------------------------------------------------ çizim ayarları
CAM, HIDE, DOT_R, DOT_MIN, DOT_MAX = 6.0, 2.5, 0.50, 0.80, 2.00
BLEED_IN, FADE_IN, BLEED_OUT = 10.0, 12.0, 42.0
ENV_TAIL = BLEED_OUT                # zar, dış sınırın bu kadar ötesine dek sönerek sürer (R5 henüz yok)
ENV_STEP = 0.02                     # zar tablosunun adımı (°)
MEM_STEP = 2.0                      # zar noktaları arası (px)
MEM_SPLIT = 2.3                     # çift katmanın iki yaprağı bu kalınlıktan (px) sonra ayrı çizilir (R4'te tek sıra)
N_TH = 7200                         # açı tablosu (0.05°)
SP_MIN = 3.1                        # kromatin noktaları arası en az (px)
PACK_NM = 17.0                      # yığın içinde komşu nükleozom merkezleri
CLUTCH = 2.4                        # nükleozom öbeklerinin boyu (nokta aralığı cinsinden): yığının içi düzgün değildir
CHAN_NM = (50.0, 36.0)              # porun önündeki kanalın yarı eni (zarın dibinde, derinde)
IC_GAP_NM = (95.0, 45.0)            # zar tabakası ile iç alanlar arasındaki boşluk
CD_TRIES, CD_DROP, CD_LINKS = 12000, 0.05, 2          # deneme, atlanan pay, alan başına boyun (zincir)
RNA_FIBRILS = 150                   # alanların yüzeyinden boşluğa uzanan yeni RNA iplikleri
F_ITEM, ITEM_SPACING, ITEM_OPACITY = r2.F_ITEM, r2.ITEM_SPACING, r2.ITEM_OPACITY
ZGAP = r2.ZGAP
SPINE_CLEAR = 9.0
HAZE_N = 2200
FREE_RIBO = 0.80                    # serbest ribozom adaylarının yerleşen payı
CROWD_N = 240
FOG_N = 110
OOF_N = 80                          # odak dışı kromatin alanları (kesitin önünde ve arkasında kalanlar)
DOM_DISC, DOM_FMIN = 0.80, 0.5      # keskin kenarlı kromatin gövdesi (owl_style, C hâli): nükleozom başına daire = nokta aralığı × DOM_DISC;
                                    # sınırda sönen (görünürlüğü DOM_FMIN'in altındaki) nükleozomlar gövdesiz, yalnız nokta olarak kalır

# mikrotübüller ve aktin: düz liflerin log haritadaki yayı d(ψ) = p / cos(ψ − ψ0); p en yakın uzaklık (nm)
MT_LINES = [(262.0, 5.0), (560.0, -27.0)]
ACT_LINES = [(395.0, 31.0), (470.0, -52.0), (720.0, 12.0)]
FIBRE_DMAX_NM = 1700.0

# ER keseleri: (ad, θ baş, θ son, zarın orta eğrisinden uzaklık px (baş, son), uçlar). Baş None: dış zardan çıkar.
ER_SHEETS = [
    ("ER1", 47.0, 19.5, (None, 86.0), ("env", "fade")),
    ("ER2", 103.5, 150.0, (64.0, 59.0), ("cap", "cap")),
    ("ER3", 110.0, 134.0, (105.0, 101.0), ("cap", "cap")),
    ("ER4", 156.0, 172.5, (41.0, 36.0), ("cap", "fade")),
]
ER_TUBES = [(79.5, 98.0), (30.0, 50.0), (141.0, 96.0)]       # ER borusu kesitleri: (θ, zarın orta eğrisinden uzaklık px)
IP3R_AT = ("ER2", 0.60, 1)                                    # (kese, yol payı, yüz: +1 dış)
MITO = {"th": 62.5, "off": 50.0, "tilt": -5.0}                # ucu zarın orta eğrisinden bu kadar px dışarıda
CCV_AT = (98.5, 60.0)                                         # (θ, zarın orta eğrisinden uzaklık px)
POLYSOMES = [(85.0, 57.0, 8, 1.0), (124.0, 30.5, 5, -1.0), (37.0, 42.0, 6, 1.0)]   # (θ, uzaklık px, ribozom, dönüş yönü)

LABELS = [
    # (anahtar, yazı seçenekleri, θ, taban yarıçapı, tepeler merkeze mi)
    ("CD", ("CHROMATIN DOMAIN", "CHROMATIN"), 283.5, R_IN + 28.0, False),
    ("NO", ("NUCLEOLUS  (edge)", "NUCLEOLUS"), 312.0, R_OUT - 50.0, False),
    ("NE", ("NUCLEAR ENVELOPE  (two membranes)", "NUCLEAR ENVELOPE"), 18.0, R_IN + 92.0, True),      # 162°'nin aynadaki eşi: sol yandaki
                                                                                                    # kanaldan RNA ipliği pora gider (owl_seam)
    ("NPC", ("NUCLEAR PORE", "PORE"), 90.0, R_IN + 82.0, True),
    ("LAM", ("LAMINA",), 74.5, R_IN + 14.0, True),
    ("ER", ("ROUGH ER",), 142.0, R_OUT - 10.0, True),
    ("RIBO", ("RIBOSOMES",), 79.0, R_OUT - 10.0, True),
    ("MITO", ("MITOCHONDRION",), 49.5, R_OUT - 10.0, True),
    ("MT", ("MICROTUBULE",), 153.0, R_OUT - 10.0, True),
    ("CCV", ("COATED VESICLE", "VESICLE"), 99.0, R_OUT - 10.0, True),
]
LABELS_RNA5 = {"MT": 27.5}          # R5 çizilirken (owl_seam.RNA5) RNA ipliği 153°–168° arasından geçer: "MICROTUBULE" yazısı aynı
                                    # mikrotübülün sağ koluna taşınır (yazı ipliğin üstüne konmaz; içerik yazıya göre dizilmez)


# ------------------------------------------------------------------ ölçek
def dist_nm(r):
    """Yarıçap (px) → karbona uzaklık (nm)."""
    return D_IN_NM * 10.0 ** ((r - R_IN) / W)


def rad_px(d):
    """Karbona uzaklık (nm) → yarıçap (px)."""
    return R_IN + W * math.log10(d / D_IN_NM)


def scale(r):
    """Bu yarıçaptaki büyütme (px/nm): boyu uzaklığı kadar olan nesnenin çizim boyu / uzaklık (OWL_SPEC §6.1'in
    boyut sıkıştırması; bandın dışında aynı doğru sürer, içinde taban değeri tutulur)."""
    d = dist_nm(r)
    t = max(0.0, math.log10(d / D_IN_NM))
    return W * (oc.DRAW_FLOOR + (oc.DRAW_CEIL - oc.DRAW_FLOOR) * t) / d


def fade_in(r):
    d = max(0.0, min(1.0, (r - (R_IN - BLEED_IN)) / (FADE_IN + BLEED_IN)))
    return d * d * (3.0 - 2.0 * d)


def fade_out(r):
    if r <= R_OUT - 6.0:
        return 1.0
    d = max(0.0, min(1.0, (R_OUT + BLEED_OUT - r) / (BLEED_OUT + 6.0)))
    return d * d * (3.0 - 2.0 * d)


def vis(r):
    return fade_in(r) * fade_out(r)


def _ang(a, b):
    """a − b, (−180, 180] aralığında."""
    return (a - b + 180.0) % 360.0 - 180.0


def _rad(x, y):
    return math.hypot(x - oc.CX, y - oc.CY)


# ------------------------------------------------------------------ zarın yolu
def env_d(psi_deg):
    """Zarın orta eğrisinin karbona uzaklığı (nm); ψ en yakın yerden ölçülen açı. Küre: yarıçap NUC_RADIUS_NM,
    karbon merkezden NUC_RADIUS_NM − NEAR_NM uzakta."""
    s = NUC_RADIUS_NM - NEAR_NM
    p = math.radians(psi_deg)
    return -s * math.cos(p) + math.sqrt(NUC_RADIUS_NM ** 2 - (s * math.sin(p)) ** 2)


def env_r(th):
    return rad_px(env_d(_ang(th, NEAR_DEG)))


_TH = {}


def th_table():
    """Açı tablosu: zarın yarıçapı (px), eğiminin kosinüsü ve oradaki ölçek."""
    if not _TH:
        step = 360.0 / N_TH
        r = [rad_px(env_d(_ang(i * step, NEAR_DEG))) for i in range(N_TH)]
        cosa = []
        for i in range(N_TH):
            dr = (r[(i + 1) % N_TH] - r[i - 1]) / math.radians(2.0 * step)
            cosa.append(r[i] / math.hypot(r[i], dr))
        _TH.update(r=r, cosa=cosa, s=[scale(v) for v in r], step=step)
    return _TH


def side(x, y):
    """Zarın hangi yanı: + sitoplazma, − çekirdek (zarın orta eğrisine dik uzaklık; oradaki ölçekle nm)."""
    T = th_table()
    r, th = oc.to_polar(x, y)
    i = int(th / T["step"]) % N_TH
    return (r - T["r"][i]) * T["cosa"][i] / T["s"][i]


_ENV = {}


def env():
    """Zarın çizilen parçası: yay boyu tablosu. at(σ) → (x, y, teğet x, teğet y, normal x, normal y, r, θ);
    teğet artan θ yönünde (ekranda saat yönü), normal dışa (sitoplazmaya)."""
    if _ENV:
        return _ENV
    lo, hi = 0.0, 179.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if rad_px(env_d(mid)) < R_OUT + ENV_TAIL:
            lo = mid
        else:
            hi = mid
    psi_end = lo
    n = 2 * int(round(psi_end / ENV_STEP))
    psi = [-psi_end + 2.0 * psi_end * i / n for i in range(n + 1)]
    rr = [rad_px(env_d(p)) for p in psi]
    xy = [oc.pol(rr[i], NEAR_DEG + psi[i]) for i in range(n + 1)]
    cum = [0.0]
    for i in range(n):
        cum.append(cum[-1] + math.dist(xy[i], xy[i + 1]))
    length = cum[-1]

    def at(sig):
        sig = max(0.0, min(length - 1e-6, sig))
        i = min(n - 1, bisect.bisect_right(cum, sig) - 1)
        f = (sig - cum[i]) / (cum[i + 1] - cum[i])
        x = xy[i][0] + (xy[i + 1][0] - xy[i][0]) * f
        y = xy[i][1] + (xy[i + 1][1] - xy[i][1]) * f
        tx, ty = xy[i + 1][0] - xy[i][0], xy[i + 1][1] - xy[i][1]
        h = math.hypot(tx, ty)
        tx, ty = tx / h, ty / h
        return x, y, tx, ty, ty, -tx, rr[i] + (rr[i + 1] - rr[i]) * f, NEAR_DEG + psi[i] + (psi[i + 1] - psi[i]) * f

    def sig_of(th):
        p = max(-psi_end, min(psi_end, _ang(th, NEAR_DEG)))
        u = (p + psi_end) / (2.0 * psi_end) * n
        i = min(n - 1, int(u))
        return cum[i] + (cum[i + 1] - cum[i]) * (u - i)

    lo, hi = 0.0, psi_end                                   # zarın bandın dış sınırını kestiği açı
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if rad_px(env_d(mid)) < R_OUT:
            lo = mid
        else:
            hi = mid
    _ENV.update(at=at, sig_of=sig_of, length=length, sig0=cum[n // 2], psi_end=psi_end, psi_cross=lo)
    return _ENV


# ------------------------------------------------------------------ veri
_P = {}


def parts():
    """owl_r4_parts.json → çizime hazır listeler (Å). Düzey başına öğeler: (x, y, z, yarıçap, sınıf, normal, açıklık)."""
    if not _P:
        with open(PARTS_FILE, encoding="utf-8") as f:
            doc = json.load(f)
        _P["doc"] = doc
        for key, m in doc["parts"].items():
            M = {k: v for k, v in m.items() if k != "lod"}
            M["lod"] = []
            for L in m.get("lod", []):
                a, q = L["xyz"], L["nrm"]
                M["lod"].append({"d": L["d"], "beads": [
                    (a[3 * i] / 10.0, a[3 * i + 1] / 10.0, a[3 * i + 2] / 10.0, L["r"][i] / 10.0, L["cls"][i],
                     (q[3 * i] / 9.0, q[3 * i + 1] / 9.0, q[3 * i + 2] / 9.0), int(L["ex"][i]) / 9.0) for i in range(L["n"])]})
            _P[key] = M
    return _P


def level_of(M, s_a, dot_px):
    lod = M["lod"]
    return next((k for k, L in enumerate(lod) if L["d"] * s_a >= dot_px), len(lod) - 1)


# ------------------------------------------------------------------ R5'e devir
# R5 çizilmediği sürece R4, dış sınırın ötesinde BLEED_OUT boyunca sönerek biter (HAND = None: çıktı eskisiyle bayt bayt
# aynıdır). R5 çizilirken (owl_build, B hâli) HAND = owl_r5.hand olur: R4'ün her noktası ve ışığı, sınırın hemen ötesinde
# bu çarpanla söner ve aynı yapıları orada R5 sürdürür (dikiş kuşağı: owl_r5.py). Yerleşim ve rastgele dizi değişmez:
# çarpan yalnız çizim anında uygulanır, bandın içi aynı kalır.
HAND = None


class _HandStipple(oc.Stipple):
    """Nokta katmanı; devir kuşağındaki noktaların opaklığı devir çarpanıyla çarpılır (HAND tanımlıyken). Bandın içindeki
    noktalar (çarpan 1) aynen eklenir; kuşaktaki bir noktanın eski kovası sıradaki yerini korur, böylece bandın içinde
    üst üste gelen noktaların sırası da değişmez (içerisi piksel piksel aynı kalır)."""

    def add(self, x, y, r, fill, op=1.0):
        h = HAND(x, y)
        if h >= 1.0:
            oc.Stipple.add(self, x, y, r, fill, op)
            return
        rq = max(self.r_step, round(r / self.r_step) * self.r_step)
        oq = min(1.0, round(round(op / self.op_step) * self.op_step, 4))
        self._b.setdefault((fill, oq, rq) if self.by_radius else (fill, oq), [])
        if op * h >= 0.03:
            oc.Stipple.add(self, x, y, r, fill, op * h)


def _canvas():
    cv = r2.Canvas()
    if HAND is not None:
        cv.st = _HandStipple(r_step=0.1, op_step=0.05, by_radius=True)
    return cv


# ------------------------------------------------------------------ gradyanlar
_GLOWS = set()


def _glow_fill(base, strong=False):
    _GLOWS.add((base, strong))
    return f"r4g-{base[1:]}{'s' if strong else ''}"


def glow(cv, x, y, rad, base, op, strong=False):
    inner = math.hypot(x - oc.CX, y - oc.CY) - (R_IN - 3.0)   # ışık R3'ün bandına taşmasın: iç sınırda küçülür ya da çizilmez
    if inner < 0.45 * rad:
        if inner < 2.0:
            return
        rad = inner / 0.45
    if HAND is not None:
        op *= HAND(x, y)
    if op > 0.004 and rad > 0.3:
        cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{rad:.1f}" fill="url(#{_glow_fill(base, strong)})" opacity="{op:.3f}"/>')
        cv.n_blob += 1


# ------------------------------------------------------------------ parçacık çizimi
def paint(cv, P, it, rng, colors, d, kdot=1.0, opac=1.0, dot_min=DOT_MIN, lift=0.0):
    """Hacim öğelerini nokta olarak koy (R3'teki çizim; ön yüzeyin gerisinde kalanlar ayıklanır).
    lift: gölgede kalan öğelerin tonu bu kadar yükseltilir (küçük çizilen parçacıklar kararmasın)."""
    if not P:
        return 0
    s, tone = it["s"], it["tone"]
    ox, oy, et, er, r_item = it["ox"], it["oy"], it["et"], it["er"], it["r_item"]
    Lt = r2.local_light(et, er)
    cell = 0.95 * d
    zmax = {}
    for p in P:
        k = (int(p[0] // cell), int(p[1] // cell))
        if p[2] > zmax.get(k, -1e9):
            zmax[k] = p[2]
    zs = [p[2] for p in P]
    zlo, zhi = min(zs) - 1e-6, max(zs) + 1e-6
    zr = max(d, zhi - zlo)
    hide, dark = HIDE * d, tone ** 0.6
    out = []
    for (x, y, z, r, c, nrm, ex) in P:
        i, j = int(x // cell), int(y // cell)
        front = zmax[(i, j)]
        for a, b in ((-1, 0), (1, 0), (0, -1), (0, 1), (-1, -1), (-1, 1), (1, -1), (1, 1)):
            f = zmax.get((i + a, j + b))
            if f is not None and f - d > front:
                front = f - d
        behind = front - z
        if behind > hide:
            continue
        out.append((z, x, y, r, c, r3._lit(nrm, ex, Lt), 1.0 - 0.55 * max(0.0, behind) / hide))
    out.sort()
    for (z, x, y, r, c, tv, vq0) in out:
        f = 1.0 / (1.0 - z * s / (CAM * r_item))
        X = ox + x * s * f * et[0] + y * s * f * er[0]
        Y = oy + x * s * f * et[1] + y * s * f * er[1]
        depth = (z - zlo) / zr
        rd = max(dot_min, min(DOT_MAX, DOT_R * r * s)) * (0.85 + 0.30 * depth) * f * (0.90 + 0.20 * rng.random())
        vq = (lift + (1.0 - lift) * (0.20 + 0.80 * tv)) * (0.66 + 0.34 * depth) * (0.92 + 0.16 * rng.random())
        if opac <= 0.0:                                        # çizim hâli (owl_style): nokta konmaz, rastgele dizi aynı ilerler
            continue
        cv.st.add(X, Y, rd * kdot, r2.shade(colors[c], vq, (0.76 + 0.34 * depth) * dark),
                  min(0.96, (0.44 + 0.56 * tv ** 0.6 + 0.3 * lift) * vq0 * (0.75 + 0.30 * depth) * opac))
    return len(out)


def draw_part(cv, key, x, y, et, er, s_a, rng, tone=1.0, dot_px=2.2, lit=0.16, rot=None, src=None, colors=None, body=None,
              lift=0.45, dot_min=DOT_MIN, kdot=1.25, soft=0.0, q=None, vis=1.0):
    """Bir parçacığı kendi boyunda koy. s_a: px/Å. src: başka bir kayıt (R3'ün makineleri). soft: bir düzey kaba
    öğelerden yumuşak gövde ışığı (sınıf renginde). q: katman ayarı (owl_style; None: A hâli, çıktı değişmez);
    vis: görünürlük (sınırda sönen parçacığın keskin kenarlı gövdesi zemine karışır). Döner: nokta sayısı."""
    M = src if src is not None else parts()[key]
    col = colors or COL[key]
    li = level_of(M, s_a, dot_px)

    def turned(B):
        return B if rot is None else [r2._rot(rot, b[:3]) + (b[3], b[4], r2._rot(rot, b[5]), b[6]) for b in B]

    r_item = max(1.6, 0.5 * M["size_A"] * s_a)
    it = {"ox": x, "oy": y, "et": et, "er": er, "s": s_a, "tone": tone, "r_item": r_item}
    q = q or ostyle.SAME
    if lit > 0.0:
        glow(cv, x, y, r_item * 1.3, body or BODY[key], lit * tone * q["glow"])
    if soft > 0.0:
        for (bx, by, bz, br, bc, _n, _e) in turned(M["lod"][min(len(M["lod"]) - 1, li + 1)]["beads"]):
            glow(cv, x + bx * s_a * et[0] + by * s_a * er[0], y + bx * s_a * et[1] + by * s_a * er[1], max(2.2, 1.9 * br * s_a), col[bc],
                 soft * tone * q["blob"])
    if q["sil"] and vis > 0.08:
        r3.bead_silhouette(cv, turned(M["lod"][li]["beads"]), it, col, body or BODY[key], q["sil"], d=M["lod"][li]["d"], k=vis, cam=CAM)
    return paint(cv, turned(M["lod"][li]["beads"]), it, rng, col, M["lod"][li]["d"], kdot=kdot, opac=min(1.0, 0.45 + 0.55 * tone) * q["dot"],
                 lift=lift, dot_min=dot_min)


# ------------------------------------------------------------------ küçük yardımcılar
def _noise(th, k):
    """Açıya bağlı yumuşak dalgalanma, −1…1 (k: bağımsız kanal)."""
    a = math.radians(th)
    return (0.55 * math.sin(7.0 * a + 1.3 + 2.1 * k) + 0.30 * math.sin(17.0 * a + 0.4 + 5.7 * k)
            + 0.15 * math.sin(41.0 * a + 2.9 + 1.1 * k))


def vnoise(x, y, cell, seed=0):
    """Düzlemde yumuşak rastgele alan, 0…1 (ızgara değerlerinin ara değeri)."""
    i, j = math.floor(x / cell), math.floor(y / cell)
    fx, fy = x / cell - i, y / cell - j

    def h(a, b):
        return (((a * 73856093) ^ (b * 19349663) ^ (seed * 83492791)) % 1009) / 1008.0

    sx, sy = fx * fx * (3.0 - 2.0 * fx), fy * fy * (3.0 - 2.0 * fy)
    return (h(i, j) * (1.0 - sx) + h(i + 1, j) * sx) * (1.0 - sy) + (h(i, j + 1) * (1.0 - sx) + h(i + 1, j + 1) * sx) * sy


def polyline(pts, step):
    """Yolu eşit aralıklı noktalara böl: [(x, y, teğet x, teğet y, yol boyu)]."""
    cum = [0.0]
    for i in range(len(pts) - 1):
        cum.append(cum[-1] + math.dist(pts[i][:2], pts[i + 1][:2]))
    out, L = [], cum[-1]
    if L <= 0.0:
        return out
    n = max(1, int(L / step))
    j = 0
    for k in range(n + 1):
        sg = L * k / n
        while j < len(pts) - 2 and cum[j + 1] < sg:
            j += 1
        seg = cum[j + 1] - cum[j]
        f = (sg - cum[j]) / seg if seg > 0 else 0.0
        tx, ty = pts[j + 1][0] - pts[j][0], pts[j + 1][1] - pts[j][1]
        h = math.hypot(tx, ty) or 1.0
        out.append((pts[j][0] + (pts[j + 1][0] - pts[j][0]) * f, pts[j][1] + (pts[j + 1][1] - pts[j][1]) * f, tx / h, ty / h, sg))
    return out


def bilayer(st, x, y, nx, ny, s, f, rng, tone=1.0):
    """Zarın bir noktası: yakında iki yaprak ayrı (baş grupları), uzakta tek sıra. Döner: nokta sayısı."""
    t = BILAYER_NM * s
    v = (0.52 + 0.36 * rng.random()) * tone
    if t >= MEM_SPLIT:
        rd = max(0.7, min(1.1, 0.42 * t))
        for sg in (-0.5, 0.5):
            st.add(x + sg * t * nx, y + sg * t * ny, rd, r2.shade(LIPID, v, 0.95), min(0.96, 0.90 * f))
        if rng.random() < 0.30:
            st.add(x, y, 0.6, r2.shade(LIPID_TAIL, 0.5, 0.9), 0.6 * f)
            return 3
        return 2
    st.add(x, y, max(0.85, min(1.25, 0.62 + 0.30 * t)) * (0.94 + 0.12 * rng.random()), r2.shade(LIPID, v, 0.96), min(0.96, 0.90 * f))
    return 1


def _stroke(st, pts, s_of, rad_nm, col, rng, f_of, step_px=1.7, jit=0.25, tone=(0.55, 0.9), rmin=0.55, rmax=1.3):
    """Yol boyunca nokta dizisi (lif): pts [(x, y, …)]. Döner: nokta sayısı."""
    n, acc, prev = 0, 0.0, None
    for p in pts:
        if prev is not None:
            acc += math.dist(prev[:2], p[:2])
        prev = p
        if acc < step_px:
            continue
        acc = 0.0
        f = f_of(p)
        if f <= 0.03 or rng.random() > 0.25 + 0.75 * f:
            continue
        s = s_of(p)
        st.add(p[0] + rng.gauss(0.0, jit), p[1] + rng.gauss(0.0, jit), max(rmin, min(rmax, rad_nm * s)) * (0.9 + 0.2 * rng.random()),
               r2.shade(col, tone[0] + (tone[1] - tone[0]) * rng.random(), 0.95), min(0.96, 0.9 * f))
        n += 1
    return n


# ------------------------------------------------------------------ porlar
_PORES = {}


def pores():
    """Zar boyunca porlar: en yakın yerde bir por, sonra iki yana yerel ölçekle PORE_PITCH_NM aralıkla."""
    if _PORES:
        return _PORES["list"]
    E = env()
    rng = random.Random(SEED + 1)

    def mk(sig):
        x, y, tx, ty, nx, ny, r, th = E["at"](sig)
        s = scale(r)
        return {"sig": sig, "x": x, "y": y, "t": (tx, ty), "n": (nx, ny), "r": r, "th": th % 360.0, "s": s,
                "hole": PORE_HOLE_NM * s, "hp": 0.5 * PNS_NM * s, "fade": fade_out(r)}

    out = [mk(E["sig0"])]
    for sgn in (1.0, -1.0):
        sig = E["sig0"]
        while True:
            step = PORE_PITCH_NM * scale(E["at"](sig)[6]) * rng.uniform(1.0 - PORE_JIT, 1.0 + PORE_JIT)
            step *= scale(E["at"](sig + sgn * 0.5 * step)[6]) / scale(E["at"](sig)[6])       # aralığın ortasındaki ölçekle
            sig += sgn * step
            if not (2.0 < sig < E["length"] - 2.0):
                break
            p = mk(sig)
            if p["fade"] < 0.05:
                break
            out.append(p)
    out.sort(key=lambda p: p["sig"])
    bins = {}
    reach = math.degrees(1.5 * CHAN_NM[0] * scale(R_IN) / R_IN) + 1.0
    for p in out:
        for b in range(int((p["th"] - reach) // 1.0), int((p["th"] + reach) // 1.0) + 1):
            bins.setdefault(b % 360, []).append(p)
    _PORES.update(list=out, bins=bins, mid=next(i for i, p in enumerate(out) if abs(p["sig"] - E["sig0"]) < 1e-6))
    return out


# ------------------------------------------------------------------ çekirdek: kromatin alanı
def in_nucleolus(d, th):
    """Çekirdekçiğin (tanecikli bileşen) kenarına uzaklık (nm; + içeride): gerçek uzayda merkezi NO_CENTRE_NM uzakta
    bir küre."""
    a = math.radians(_ang(th, NO_DEG))
    return NO_RADIUS_NM - math.sqrt(d * d + NO_CENTRE_NM ** 2 - 2.0 * d * NO_CENTRE_NM * math.cos(a))


def _under(r, th):
    """Zarın orta eğrisinin altındaki derinlik (çizim nm'si; zarın oradaki ölçeğiyle)."""
    T = th_table()
    i = int(th / T["step"]) % N_TH
    return (T["r"][i] - r) * T["cosa"][i] / T["s"][i]


_DOM = {}


def domains():
    """İç kromatin alanları: yerel ölçekle aralıklı, rastgele yerleşmiş yuvarlak yığınlar; yakın olanlar boyunla
    bağlanır (zincir). Her alan birkaç daireden oluşur (düzensiz kenar)."""
    if _DOM:
        return _DOM
    rng = random.Random(SEED + 2)
    H, blobs = r1._Hash(110.0), []
    lo_r, hi_r = R_IN - 80.0, R_OUT + BLEED_OUT + 30.0
    for _ in range(CD_TRIES):
        rr = math.sqrt(rng.random() * (hi_r ** 2 - lo_r ** 2) + lo_r ** 2)
        th = rng.random() * 360.0
        s = scale(rr)
        R, pitch = rng.uniform(*CD_R_NM) * s, CD_PITCH_NM * s
        lim = PERIPH_NM[0] + PERIPH_NM[1] * _noise(th, 0) + IC_GAP_NM[0] + IC_GAP_NM[1] * _noise(th, 1)
        if _under(rr, th) < lim + 0.85 * R / s:
            continue
        if in_nucleolus(dist_nm(rr), th) > -(85.0 + 40.0 + 0.9 * R / s):
            continue
        x, y = oc.pol(rr, th)
        if any(math.hypot(x - px, y - py) < 0.5 * (pitch + pp) for (px, py, pp, _t) in H.near(x, y, pitch + 330.0)):
            continue
        H.add(x, y, pitch, len(blobs))
        blobs.append({"x": x, "y": y, "R": R, "r": rr, "th": th, "s": s, "keep": rng.random() >= CD_DROP})
    D = r1._Hash(90.0)
    for b in blobs:
        if not b["keep"]:
            continue
        D.add(b["x"], b["y"], b["R"], "c")
        for _ in range(2):
            a, q = rng.random() * 6.283, rng.uniform(0.45, 0.62)
            D.add(b["x"] + q * b["R"] * math.cos(a), b["y"] + q * b["R"] * math.sin(a), rng.uniform(0.55, 0.68) * b["R"], "s")
    necks, done = 0, set()                                   # her alan en yakın komşularına boyunla bağlanır: zincir, ağ
    kept = [b for b in blobs if b["keep"]]
    for i, a in enumerate(kept):
        near = sorted((math.hypot(a["x"] - b["x"], a["y"] - b["y"]), j) for j, b in enumerate(kept) if j != i)[:CD_LINKS]
        for dist, j in near:
            b = kept[j]
            if dist > 1.9 * CD_PITCH_NM * 0.5 * (a["s"] + b["s"]) or (min(i, j), max(i, j)) in done:
                continue
            done.add((min(i, j), max(i, j)))
            rn = 0.52 * min(a["R"], b["R"])
            for u in (0.36, 0.64):
                D.add(a["x"] + (b["x"] - a["x"]) * u, a["y"] + (b["y"] - a["y"]) * u, rn * rng.uniform(0.85, 1.15), "n")
            necks += 1
    _DOM.update(blobs=blobs, discs=D, n_kept=sum(1 for b in blobs if b["keep"]), necks=necks,
                reach=max((b["R"] for b in blobs), default=10.0) + 4.0)
    return _DOM


def chrom(r, th, x=None, y=None):
    """Bu noktada kromatin var mı: (tür, yoğunluk 0…1). Tür: "p" zarın altındaki tabaka, "c" iç alan, None yok."""
    if not _PORES:
        pores()
    depth = _under(r, th)
    if depth < 0.5 * PNS_NM + 0.5 * BILAYER_NM + LAMINA_NM + 4.0:
        return None, 0.0
    no = in_nucleolus(dist_nm(r), th)
    if no > -12.0:
        return None, 0.0
    if no > -85.0:                                          # çekirdekçiği saran yoğun kromatin
        return "p", min(1.0, (-12.0 - no) / 20.0, (no + 85.0) / 25.0) * (1.0 if _noise(th * 3.1, 3) > -0.35 else 0.0)
    if x is None:
        x, y = oc.pol(r, th)
    tl = PERIPH_NM[0] + PERIPH_NM[1] * _noise(th, 0)
    if depth < tl:
        for p in _PORES["bins"].get(int(th // 1.0) % 360, ()):
            n = (x - p["x"]) * p["n"][0] + (y - p["y"]) * p["n"][1]
            if n < 0.0:
                t = (x - p["x"]) * p["t"][0] + (y - p["y"]) * p["t"][1]
                if abs(t) < (CHAN_NM[0] + (CHAN_NM[1] - CHAN_NM[0]) * min(1.0, depth / 140.0)) * p["s"]:
                    return None, 0.0
        return "p", max(0.0, min(1.0, (depth - 36.0) / 14.0, (tl - depth) / 30.0 + 0.25))
    if depth < tl + IC_GAP_NM[0] + IC_GAP_NM[1] * _noise(th, 1):
        return None, 0.0
    best = 0.0
    DM = domains()
    for (px, py, pr, _t) in DM["discs"].near(x, y, DM["reach"]):
        q = math.hypot(x - px, y - py) / pr
        if q < 1.0:
            best = max(best, min(1.0, (1.0 - q) / 0.18))
    return ("c", best) if best > 0.0 else (None, 0.0)


def nuc_dots(st, x, y, s, kind, rng, f, k=1.0):
    """Bir nükleozom → noktalar: histon çekirdeği (amber) ve çevresinde DNA (mor). k: çizim hâlinin opaklık çarpanı
    (owl_style: nükleozom R3'te görüldü, B ve C'de sönük). Döner: nokta sayısı."""
    D = NUCLEOSOME_NM * s
    het = kind == "p"
    b = 0.84 if het else 1.0
    if D >= 4.2:                                            # histon çekirdeği + çevresinde DNA sarımı (halka)
        n_ring = 6 if D >= 5.2 else 5
        a0 = rng.random() * 6.283
        for j in range(n_ring):
            a = a0 + 5.3 * j / (n_ring - 1)
            st.add(x + 0.44 * D * math.cos(a), y + 0.44 * D * math.sin(a), max(0.80, 0.16 * D),
                   r2.shade(DNA_COL, 0.40 + 0.30 * rng.random(), b), min(0.96, 0.90 * f) * k)
        st.add(x, y, 0.31 * D, r2.shade(HIST, 0.52 + 0.30 * rng.random(), b), min(0.96, 0.94 * f) * k)
        return 1 + n_ring
    if D >= 2.5:
        a = rng.random() * 6.283
        for sg in (1.0, -1.0):
            st.add(x + sg * 0.42 * D * math.cos(a), y + sg * 0.42 * D * math.sin(a), 0.85, r2.shade(DNA_COL, 0.42 + 0.30 * rng.random(), b), min(0.96, 0.88 * f) * k)
        st.add(x, y, max(1.0, 0.37 * D), r2.shade(HIST, 0.52 + 0.30 * rng.random(), b), min(0.96, 0.92 * f) * k)
        return 3
    amber = rng.random() < 0.38
    st.add(x, y, max(1.0, min(1.3, 0.56 * D)) * (0.92 + 0.2 * rng.random()),
           r2.shade(HIST if amber else DNA_COL, (0.50 if amber else 0.38) + 0.34 * rng.random(), b), min(0.96, (0.90 if het else 0.84) * f) * k)
    return 1


# ------------------------------------------------------------------ yerleşim
_LAYOUT = {}


def _off_point(th, off):
    """Zarın orta eğrisinden off px dışarıdaki nokta (radyal): (x, y, r)."""
    r = env_r(th) + off
    x, y = oc.pol(r, th)
    return x, y, r


def _sheet_path(th0, th1, off, env_start, n=160):
    pts = []
    hp0 = 0.5 * PNS_NM * scale(env_r(th0))
    for k in range(n + 1):
        u = k / n
        th = th0 + (th1 - th0) * u
        if env_start:                                         # dış zardan çıkan kese: zarın üstünden başlar, eğimle ayrılır
            o = hp0 + (off[1] - hp0) * u ** 0.85
        else:
            o = off[0] + (off[1] - off[0]) * u * u * (3.0 - 2.0 * u) + 3.0 * math.sin(3.0 * math.pi * u)
        pts.append(_off_point(th, o)[:2])
    return pts


def _fibre_path(p_nm, psi0):
    """Düz bir lifin log haritadaki yolu ve yol boyunca gerçek uzunluk (nm): [(x, y, r, a_nm)]."""
    lim = math.degrees(math.acos(p_nm / FIBRE_DMAX_NM))
    out, n = [], 900
    for k in range(n + 1):
        dp = -lim + 2.0 * lim * k / n
        d = p_nm / math.cos(math.radians(dp))
        r = rad_px(d)
        x, y = oc.pol(r, NEAR_DEG + psi0 + dp)
        out.append((x, y, r, p_nm * math.tan(math.radians(dp))))
    return out


def _mito():
    """Mitokondri ucu: eksen radyal; yarı en, o yarıçaptaki ölçekle; uç yuvarlak."""
    th0 = MITO["th"]
    r_tip = env_r(th0) + MITO["off"]
    Rc = MITO_R_NM * scale(r_tip + 50.0)
    Rc = MITO_R_NM * scale(r_tip + 0.9 * Rc)                 # yuvarlak ucun yarıçapı (px)
    r_end = R_OUT + BLEED_OUT

    def hw(r, inset_nm=0.0):
        """Bu yarıçapta zarın eksenden uzaklığı (px). inset_nm: içteki bir kabuk (iç zar)."""
        k = (MITO_R_NM - inset_nm) / MITO_R_NM
        t = r - (r_tip + inset_nm * scale(r_tip))
        if t <= 0.0:
            return 0.0
        R = (MITO_R_NM - inset_nm) * scale(r)
        if t < Rc * k:
            return R * math.sqrt(max(0.0, 1.0 - (1.0 - t / (Rc * k)) ** 2))
        return R

    def axis(r):
        return th0 + MITO["tilt"] * (r - r_tip) / W

    def xy(r, lat):
        return oc.pol(r, axis(r) + math.degrees(lat / r))

    def inside(x, y, pad=0.0):
        r, th = oc.to_polar(x, y)
        if r < r_tip - pad:
            return False
        return abs(math.radians(_ang(th, axis(r))) * r) < hw(r + pad) + pad

    return {"th": th0, "r_tip": r_tip, "Rc": Rc, "r_end": r_end, "hw": hw, "axis": axis, "xy": xy, "inside": inside}


def layout():
    """Bütün sahne: zar, porlar, kromatin alanları, sitoplazmadaki yerler, yazılar. Bir kez hesaplanır."""
    if _LAYOUT:
        return _LAYOUT
    E, P = env(), pores()
    PT = parts()
    rng = random.Random(SEED)
    L = {"pores": P, "items": []}
    gz = [z for z in grid.label_zones() if z["r"][0] < R_OUT + BLEED_OUT and z["r"][1] > R_IN - BLEED_IN]
    RB = PT["RIBO"]
    rib_nm = 0.05 * RB["size_A"]                             # ribozomun yarı boyu (nm)

    # --- ER keseleri ve dış zara bağlanan ağız
    sheets, junction = {}, None
    for (name, th0, th1, off, ends) in ER_SHEETS:
        sheets[name] = {"pts": polyline(_sheet_path(th0, th1, off, ends[0] == "env"), 1.0), "ends": ends}
        if ends[0] == "env":
            sg = E["sig_of"](th0)
            junction = {"sig": sg, "half": 1.25 * (0.5 * ER_LUMEN_NM + 4.0) * scale(E["at"](sg)[6])}
    L["sheets"], L["junction"] = sheets, junction
    tubes = []
    for (th, off) in ER_TUBES:
        x, y, r = _off_point(th, off)
        tubes.append({"x": x, "y": y, "r": r, "rad": 0.5 * ER_LUMEN_NM * scale(r)})
    L["tubes"] = tubes

    # --- dış zardaki ribozomlar (porların ve ağzın dışında)
    bound = []
    sig = 6.0
    while sig < E["length"] - 6.0:
        r = E["at"](sig)[6]
        sig += rng.choice((1.0, 1.0, 1.12, 1.35, 2.5)) * (2.0 * rib_nm + 6.0) * scale(r)
        x, y, tx, ty, nx, ny, r, th = E["at"](sig)
        s = scale(r)
        if any(abs(sig - p["sig"]) < (0.5 * 137.0 + 0.5 * rib_nm + 10.0) * p["s"] for p in P):
            continue
        if junction and abs(sig - junction["sig"]) < junction["half"] + rib_nm * s:
            continue
        n = (0.5 * PNS_NM + 0.5 * BILAYER_NM + 1.5 + 0.47 * 0.1 * RB["ext"][1]) * s
        bound.append({"x": x + n * nx, "y": y + n * ny, "et": (-tx, -ty), "er": (-nx, -ny), "s": s, "f": fade_out(r), "r": r})
    L["bound"] = bound

    M = _mito()
    L["mito"] = M
    cx, cy, cr = _off_point(*CCV_AT)
    L["ccv"] = {"x": cx, "y": cy, "r": cr, "s": scale(cr)}

    # --- sitoplazmada dolu yerler (serbest ribozomlar bunlardan kaçınır; lifler organellerin arkasından geçer)
    taken = r1._Hash(18.0)
    for b in bound:
        taken.add(b["x"], b["y"], rib_nm * b["s"] + 1.0, "RIBO")
    for name, sh in sheets.items():
        for (x, y, tx, ty, sg) in sh["pts"][::4]:
            taken.add(x, y, (0.5 * ER_LUMEN_NM + 4.0 + 2.0 * rib_nm) * scale(_rad(x, y)), name)
    for t in tubes:
        taken.add(t["x"], t["y"], t["rad"] + 3.0, "TUBE")
    r = M["r_tip"]
    while r < M["r_end"]:
        h = M["hw"](r)
        for q in range(-int(h // 14.0), int(h // 14.0) + 1):
            x, y = M["xy"](r, q * 14.0)
            taken.add(x, y, 11.0, "MITO")
        r += 12.0
    taken.add(cx, cy, 0.05 * PT["CCV"]["size_A"] * L["ccv"]["s"] + 2.0, "CCV")
    L["taken"] = taken

    def occluded(x, y):
        """Lif bu noktada bir organelin arkasında mı."""
        if M["inside"](x, y, 2.0):
            return True
        for (px, py, pr, tag) in taken.near(x, y, 40.0):
            if tag in ("CCV", "TUBE") and math.hypot(x - px, y - py) < pr - 1.5:
                return True
        return False

    L["occluded"] = occluded

    # --- polizomlar: sarmal bir mRNA yolu üzerinde ribozomlar
    poly, free = [], []
    for (th, off, n_rib, turn) in POLYSOMES:
        x, y, r0 = _off_point(th, off)
        s = scale(r0)
        pitch = (2.0 * rib_nm + 5.0) * s
        path, a = [], rng.random() * 6.283
        for k in range(n_rib):
            path.append((x, y))
            a += turn * (1.10 - 0.06 * k)
            x, y = x + pitch * math.cos(a), y + pitch * math.sin(a)
        ok = [(x, y) for (x, y) in path if side(x, y) > 0.5 * PNS_NM + 2.0 * rib_nm + 12.0
              and not taken.hit(x, y, rib_nm * s, rib_nm * s + 40.0) and _rad(x, y) < R_OUT + 0.5 * BLEED_OUT]
        if len(ok) >= 3:
            poly.append({"path": ok, "s": s})
            for (x, y) in ok:
                rr = _rad(x, y)
                free.append({"x": x, "y": y, "s": scale(rr), "f": vis(rr), "rot": r1.rot_random(rng), "poly": True})
                taken.add(x, y, rib_nm * scale(rr) + 1.0, "RIBO")
    L["poly"] = poly

    # --- serbest ribozomlar ve şaperoninler: sitoplazmada, yerel ölçekle aralıklı
    trics = []
    r = R_IN + 20.0
    while r < R_OUT + BLEED_OUT:
        sp = max(8.0, 2.25 * (2.0 * rib_nm) * scale(r))
        n = int(2.0 * math.pi * r / sp)
        off = rng.random()
        for k in range(n):
            th = (k + off + rng.uniform(-0.4, 0.4)) * 360.0 / n
            if abs(_ang(th, NEAR_DEG)) > E["psi_end"]:
                continue
            rr = r + rng.uniform(-0.4, 0.4) * sp
            x, y = oc.pol(rr, th)
            if side(x, y) < 0.5 * PNS_NM + 2.0 * rib_nm + 14.0:
                continue
            ss = scale(rr)
            rad = rib_nm * ss
            if taken.hit(x, y, rad + 1.5, rad + 40.0) or r1.in_zone(gz, x, y, rad + 2.0):
                continue
            if rng.random() > vis(rr) * FREE_RIBO:
                continue
            if rng.random() < 0.14:
                trics.append({"x": x, "y": y, "s": ss, "f": vis(rr), "rot": r1.rot_random(rng)})
                taken.add(x, y, 0.05 * PT["TRIC"]["size_A"] * ss + 1.0, "TRIC")
            else:
                free.append({"x": x, "y": y, "s": ss, "f": vis(rr), "rot": r1.rot_random(rng), "poly": False})
                taken.add(x, y, rad + 1.0, "RIBO")
        r += 0.87 * sp
    L["free"], L["trics"] = free, trics

    # --- çekirdekteki boşluklarda R3'ün makineleri kendi boylarında
    minis = []
    MC = r3.machines()
    keys, wts = [k for k, _w in r3.SEC_SHARE], [w for _k, w in r3.SEC_SHARE]
    tries = 0
    while len(minis) < 30 and tries < 9000:
        tries += 1
        rr = R_IN + 6.0 + rng.random() ** 1.3 * 120.0
        th = rng.random() * 360.0
        x, y = oc.pol(rr, th)
        if abs(x - oc.CX) < SPINE_CLEAR + 10.0 and y < oc.CY:
            continue
        key = rng.choices(keys, wts)[0]
        s_a = 0.1 * scale(rr)
        rad = 0.5 * MC[key]["size_A"] * s_a
        if side(x, y) > -(0.5 * PNS_NM + LAMINA_NM + 30.0) or r1.in_zone(gz, x, y, rad + 3.0) or in_nucleolus(dist_nm(rr), th) > -30.0:
            continue
        if taken.hit(x, y, rad + 3.0, rad + 60.0):
            continue
        if any(chrom(*oc.to_polar(x + q * rad * math.cos(a), y + q * rad * math.sin(a)))[1] > 0.0
               for q in (0.0, 1.15) for a in (0.0, 1.05, 2.1, 3.14, 4.19, 5.24)):
            continue
        taken.add(x, y, rad + 1.0, key)
        minis.append({"key": key, "x": x, "y": y, "s_a": s_a, "f": vis(rr), "rot": r1.rot_random(rng), "where": "nuc"})
    # geçişte: bir büyük alt birim porun çekirdek yüzünde, bir küçük alt birim başka bir porun sitoplazma yüzünde
    mid = _PORES["mid"]
    for key, k, sgn in (("R60", mid + 1, -1.0), ("R40", mid - 1, 1.0)):
        if 0 <= k < len(P):
            p = P[k]
            dn = sgn * (0.1 * PT["NPC"]["measured"]["cytoplasmic_top_A"] + (BASKET_NM if sgn < 0 else CYT_FIBRIL_NM) + 0.05 * MC[key]["size_A"] + 4.0) * p["s"]
            x, y = p["x"] + dn * p["n"][0], p["y"] + dn * p["n"][1]
            minis.append({"key": key, "x": x, "y": y, "s_a": 0.1 * p["s"], "f": 1.0, "rot": r1.rot_random(rng),
                          "where": "nuc" if sgn < 0 else "cyt"})
            taken.add(x, y, 0.05 * MC[key]["size_A"] * p["s"] + 1.0, key)
    L["minis"] = minis

    # --- yazılar
    Tx, plan, forced, zones = grid.Texts(), [], [], list(gz)
    if seam.RNA5:                                             # R5 çizilirken RNA ipliği dış sınırı aşar (owl_seam.RNA5_TURN): yazı ipliğin üstüne konmaz
        zones.append({"key": "rna5", "r": (min(q[1] for q in seam.RNA5_TURN) - 8.0, R_OUT + 8.0),
                      "a": (min(q[0] for q in seam.RNA5_TURN) - 1.0, max(q[0] for q in seam.RNA5_TURN) + 1.0), "text": ""})
    cap = grid.CAP * F_ITEM

    def blocked(band, lo, hi):
        return any(z["r"][0] < band[1] + ZGAP and band[0] - ZGAP < z["r"][1] and r1._ang_overlap(lo - 0.6, hi + 0.6, z["a"][0], z["a"][1])
                   for z in zones)

    for (key, texts, a, r_base, inward) in LABELS:
        if seam.RNA5 and key in LABELS_RNA5:                  # ipliğin R5'e uzandığı hâlde bu yazının yeri değişir
            a = LABELS_RNA5[key]
        band = (r_base - cap, r_base) if inward else (r_base, r_base + cap)
        done = False
        for text in texts:
            span = math.degrees(grid.text_len(text, F_ITEM, ITEM_SPACING, mono=True) / r_base)
            for o in sorted((k * 0.5 for k in range(-36, 37)), key=abs):
                lo = a + o - span / 2.0
                if not blocked(band, lo, lo + span):
                    Tx.arc(f"r4-{key}", text, r_base, lo + span if inward else lo, "start", F_ITEM, oc.INK, mono=True,
                           spacing=ITEM_SPACING, opacity=ITEM_OPACITY, inward=inward)
                    zones.append({"key": f"r4-{key}", "r": band, "a": (lo, lo + span), "text": text})
                    plan.append({"key": key, "text": text, "a": a, "lo": lo, "span": span, "r_base": r_base, "inward": inward})
                    done = True
                    break
            if done:
                break
        if not done:
            forced.append(key)
    L.update(T=Tx, plan=plan, forced=forced, zones=zones, gz=gz)
    _LAYOUT.update(L)
    return _LAYOUT


def label_zones():
    return layout()["T"].zones


# ------------------------------------------------------------------ çizim
_BUILT = {}


def _build():
    if _BUILT:
        return _BUILT
    L = layout()
    E, P, PT = env(), L["pores"], parts()
    taken, M = L["taken"], L["mito"]
    Q = ostyle.of(K_RING)                                    # çizim hâli: A'da bütün çarpanlar 1
    rng = random.Random(SEED + 7)
    stats, groups, where = {}, [], []                        # where: yer denetimi için (bkz. mark)
    tally = {"dots": 0, "glow": 0}
    RB = PT["RIBO"]
    rib_nm = 0.05 * RB["size_A"]
    MC = r3.machines()

    def mark(key, place, pts):
        """Yer denetimi için kayıt: bu öğe zarın hangi yanında çizildi ("nuc" içeride, "cyt" dışarıda, "env" zarda)
        ve örnek noktaları (en çok 60)."""
        pts = list(pts)
        step = max(1, len(pts) // 60)
        where.append({"key": key, "place": place, "n": len(pts), "pts": [(round(q[0], 1), round(q[1], 1)) for q in pts[::step]]})

    def emit(gid, cv):
        tally["dots"] += len(cv.st)
        tally["glow"] += cv.n_blob
        groups.append("\n".join([f'<g id="{gid}">', *cv.glow, *cv.sil, cv.st.svg(), "</g>"]))

    def ribosome(cv, b, lit=0.26):
        return draw_part(cv, "RIBO", b["x"], b["y"], b.get("et", r1.UP[0]), b.get("er", r1.UP[1]), 0.1 * b["s"], rng,
                         tone=0.5 + 0.5 * b["f"], dot_px=2.3, lit=lit, rot=b.get("rot"), lift=0.5, kdot=1.45, q=Q["ribo"], vis=b["f"])

    # ================================================================ arka plan: pus ve odak dışı lekeler
    cv = _canvas()
    n, guard = 0, 0
    lo_r, hi_r = R_IN - BLEED_IN, R_OUT + BLEED_OUT
    oc.Stipple.count(K_RING, "start")
    oc.Stipple.count(K_RING, "su")
    while n < HAZE_N and guard < HAZE_N * 30:
        guard += 1
        rr = math.sqrt(rng.random() * (hi_r ** 2 - lo_r ** 2) + lo_r ** 2)
        if rng.random() > vis(rr):
            continue
        x, y = oc.pol(rr, rng.random() * 360.0)
        if abs(x - oc.CX) < SPINE_CLEAR - 4.0 and y < oc.CY:
            continue
        cv.st.add(x, y, rng.uniform(0.55, 0.95), r1.shade("H" if rng.random() < 0.2 else "O", rng.uniform(0.16, 0.40), 0.62),
                  rng.uniform(0.38, 0.68) * Q["haze"])
        n += 1
    stats["haze"] = n
    oc.Stipple.count(K_RING, "diger")
    n, guard, b0 = 0, 0, cv.n_blob
    while n < CROWD_N and guard < CROWD_N * 60:              # sitoplazmanın kalabalığı: odak dışı proteinler
        guard += 1
        rr = math.sqrt(rng.random() * (hi_r ** 2 - lo_r ** 2) + lo_r ** 2)
        x, y = oc.pol(rr, NEAR_DEG + rng.uniform(-E["psi_end"], E["psi_end"]))
        if side(x, y) < 0.5 * PNS_NM + 40.0 or M["inside"](x, y, 2.0):
            continue
        glow(cv, x, y, rng.uniform(7.0, 19.0), rng.choice((CYTO_COL, BODY["RIBO"], ACT_COL, BODY["TRIC"])),
             rng.uniform(0.14, 0.26) * vis(rr) * Q["crowd"])   # adsız: B ve C'de çizilmez (çarpan 0)
        n += 1
    stats["crowd"] = n
    n, guard = 0, 0
    while n < FOG_N and guard < FOG_N * 60:                  # sitoplazmanın sıcak pusu: çekirdeğin içinden ayrı bir ortam
        guard += 1
        rr = math.sqrt(rng.random() * (hi_r ** 2 - R_IN ** 2) + R_IN ** 2)
        x, y = oc.pol(rr, NEAR_DEG + rng.uniform(-E["psi_end"], E["psi_end"]))
        if side(x, y) < 0.5 * PNS_NM + 70.0:
            continue
        glow(cv, x, y, rng.uniform(20.0, 36.0), CYTO_COL, rng.uniform(0.10, 0.16) * vis(rr) * Q["fog"])
        n += 1
    ostyle.DRAWN[(K_RING, "adsiz")] = cv.n_blob - b0         # çizilen adsız leke (kalabalık + sıcak pus): B ve C'de 0
    stats["fog"] = n
    n, guard = 0, 0
    while n < OOF_N and guard < OOF_N * 80:                  # odak dışı kromatin alanları: boşluklar boş değil, derinlik var
        guard += 1
        rr = math.sqrt(rng.random() * (hi_r ** 2 - (R_IN + 14.0) ** 2) + (R_IN + 14.0) ** 2)
        th = rng.random() * 360.0
        x, y = oc.pol(rr, th)
        if side(x, y) > -(0.5 * PNS_NM + 60.0) or in_nucleolus(dist_nm(rr), th) > -60.0 or chrom(rr, th, x, y)[1] > 0.0:
            continue
        glow(cv, x, y, rng.uniform(0.75, 1.15) * 125.0 * scale(rr), DNA_COL, rng.uniform(0.20, 0.28) * vis(rr) * Q["oof"])
        n += 1
    stats["out_of_focus"] = n
    emit("R4-haze", cv)

    # ================================================================ çekirdek: kromatin
    cv = _canvas()
    pts = []
    r = R_IN - BLEED_IN
    while r < R_OUT + BLEED_OUT:
        s = scale(r)
        sp = max(SP_MIN, PACK_NM * s)
        nn = int(2.0 * math.pi * r / sp)
        off = rng.random()
        for k in range(nn):
            th = ((k + off + rng.uniform(-0.42, 0.42)) * 360.0 / nn) % 360.0
            rr = r + rng.uniform(-0.42, 0.42) * sp
            x, y = oc.pol(rr, th)
            kind, dens = chrom(rr, th, x, y)
            if dens <= 0.0:
                continue
            if rng.random() > dens * (0.42 + 0.80 * vnoise(x, y, CLUTCH * sp, 7)):       # yığının içi öbek öbektir
                continue
            f = vis(rr)
            if rng.random() > 0.15 + 0.85 * f:
                continue
            if abs(x - oc.CX) < SPINE_CLEAR - 5.0 and y < oc.CY:
                continue
            pts.append((x, y, scale(rr), kind, f, sp))
        r += 0.87 * sp
    n_dot = 0
    link = r1._Hash(16.0)
    # dikiş (owl_seam): R3'ten gelen RNA ipliğinin yolu. Yolun üstüne düşen nükleozomlar, bağlayıcı noktaları ve tanecikler
    # çizilmez (ipliğe dar bir kanal açılır); hepsi boş bir tuvale (cv_off) çizilir ki rastgele dizi ve halkanın gerisi aynı kalsın.
    lane, lane_c, cv_off = seam.corridor("RNA4n"), seam.corridor("RNA4c"), r2.Canvas()
    mass = []                                                # keskin kenarlı kromatin gövdesi (owl_style, C hâli)
    for (x, y, s, kind, f, sp) in pts:
        if seam.hit(x, y, 0.5 * NUCLEOSOME_NM * s, lane):
            nuc_dots(cv_off.st, x, y, s, kind, rng, f)
        else:
            n_dot += nuc_dots(cv.st, x, y, s, kind, rng, f, k=Q["nuc"])
            mass.append((x, y, sp, f))
        if NUCLEOSOME_NM * s >= 3.0:
            link.add(x, y, sp, f)
    if Q["dom"]:                                             # yeni olan, kromatin alanının biçimidir: nükleozom yığını tek mat gövde olur
        bg = ostyle.bg_at(*oc.pol(0.5 * (R_IN + R_OUT), 0.0))
        tone = ostyle.matte(r3._shade1, DNA_COL, 0.5, Q["dom"], bg)       # tek ton: gövdenin içinde daire kenarı görünmez
        ostyle.emit(cv.sil, [(x, y, DOM_DISC * sp, tone) for (x, y, sp, f) in mass if f >= DOM_FMIN], Q["dom"],
                    ostyle.rim(r3._shade1, DNA_COL, Q["dom"], bg))
    n_link = 0                                               # bağlayıcı DNA: seçilen nükleozomlar komşusuna iplikle bağlanır
    for cell in list(link.d.values()):
        for (x, y, sp, f) in cell:
            near = sorted((math.hypot(x - px, y - py), px, py) for (px, py, _s, _f) in link.near(x, y, 1.8 * sp) if (px, py) != (x, y))
            for (dist, px, py) in near[:1]:
                if dist > 1.8 * sp or dist < 0.55 * sp:
                    continue
                m = max(1, int((dist - 0.9 * NUCLEOSOME_NM * scale(_rad(x, y))) / 2.4))
                for j in range(1, m + 1):
                    u = 0.5 + (j - 0.5 * (m + 1)) * 2.4 / dist
                    lx, ly = x + (px - x) * u + rng.gauss(0, 0.25), y + (py - y) * u + rng.gauss(0, 0.25)
                    (cv_off.st if seam.hit(lx, ly, 0.0, lane) else cv.st).add(lx, ly, 0.8, r2.shade(DNA_COL, 0.40 + 0.3 * rng.random(), 0.95),
                                                                         min(0.96, 0.80 * f) * Q["nuc"])
                    n_link += 1
    DM = domains()
    for (px, py, pr, tag) in (it for cell in DM["discs"].d.values() for it in cell):       # yumuşak ışık: alanların altında mor bulut
        rr = _rad(px, py)
        if rr + pr > R_IN - BLEED_IN and rr - pr < R_OUT + BLEED_OUT:
            glow(cv, px, py, 1.15 * pr, DNA_COL, (0.34 if tag == "c" else 0.24) * max(0.3, vis(min(R_OUT, max(R_IN + FADE_IN, rr)))) * Q["dglow"])
    for p in P:                                              # zarın altındaki tabakanın altında da
        for sgn in (-1.0, 1.0):
            off_t, dep = sgn * 0.5 * PORE_PITCH_NM * p["s"], (0.5 * PNS_NM + LAMINA_NM + 70.0) * p["s"]
            glow(cv, p["x"] + off_t * p["t"][0] - dep * p["n"][0], p["y"] + off_t * p["t"][1] - dep * p["n"][1],
                 80.0 * p["s"], DNA_COL, 0.22 * p["fade"] * Q["dglow"])
    n_rna, rna_pts = 0, []                                   # yeni RNA: alanların yüzeyinden boşluğa uzanan kıvrık iplikler
    tries = 0
    while n_rna < RNA_FIBRILS and tries < RNA_FIBRILS * 60:
        tries += 1
        rr = math.sqrt(rng.random() * ((R_OUT + 10.0) ** 2 - (R_IN + 4.0) ** 2) + (R_IN + 4.0) ** 2)
        th = rng.random() * 360.0
        x, y = oc.pol(rr, th)
        if chrom(rr, th, x, y)[1] <= 0.0 or (abs(x - oc.CX) < SPINE_CLEAR + 4.0 and y < oc.CY):
            continue
        s = scale(rr)
        a = rng.random() * 6.283
        ex, ey = x + 26.0 * s * math.cos(a), y + 26.0 * s * math.sin(a)
        if chrom(*oc.to_polar(ex, ey))[1] > 0.0 or side(ex, ey) > -(0.5 * PNS_NM + LAMINA_NM + 20.0):
            continue                                         # yüzeyde değil (ya da zarın dibinde)
        cv.st.add(x, y, max(1.0, 6.5 * s), r2.shade("#FFA07A", 0.7, 1.0), 0.9 * vis(rr) * Q["pol"][0])          # RNA polimeraz (R3'te görüldü)
        rna_pts.append((x, y))
        m, px, py = int(rng.uniform(55.0, 130.0) * s / 1.9), ex, ey
        for q in range(m):
            a += rng.gauss(0.0, 0.55)
            px, py = px + 1.9 * math.cos(a), py + 1.9 * math.sin(a)
            if chrom(*oc.to_polar(px, py))[1] > 0.0:
                break
            cv.st.add(px, py, 0.82, r2.shade(RNA_COL, 0.5 + 0.35 * rng.random(), 0.98), 0.86 * vis(rr) * (1.0 - 0.6 * q / max(1, m)) * Q["rna"][0])
        glow(cv, ex, ey, 7.0, RNA_COL, 0.16 * vis(rr) * Q["rna"][1])
        n_rna += 1
    stats["rna_fibrils"] = n_rna
    stats.update(chromatin=n_dot + n_link, nucleosomes=len(pts), linkers=n_link, domains=DM["n_kept"], necks=DM["necks"])
    mark("CHROMATIN", "nuc", pts)
    mark("POL2", "nuc", rna_pts)
    emit("R4-chromatin", cv)

    # ================================================================ çekirdek: boşluklardaki tanecikler ve makineler
    cv = _canvas()
    n, rnp_pts = 0, []
    r = R_IN - 4.0
    while r < R_OUT + BLEED_OUT:
        s = scale(r)
        sp = max(8.0, 3.6 * RNP_NM[1] * s)
        nn = int(2.0 * math.pi * r / sp)
        off = rng.random()
        for k in range(nn):
            th = ((k + off + rng.uniform(-0.45, 0.45)) * 360.0 / nn) % 360.0
            rr = r + rng.uniform(-0.45, 0.45) * sp
            x, y = oc.pol(rr, th)
            if side(x, y) > -(0.5 * PNS_NM + LAMINA_NM + 14.0) or chrom(rr, th, x, y)[1] > 0.0 or in_nucleolus(dist_nm(rr), th) > -10.0:
                continue
            if rng.random() > 0.70 * vis(rr) or taken.hit(x, y, 2.0, 40.0):
                continue
            rad = max(1.0, 0.5 * rng.uniform(*RNP_NM) * s)
            col = RNA_COL if rng.random() < 0.6 else "#FFA07A"
            cv_ = cv_off if seam.hit(x, y, rad + 1.0, lane) else cv         # ipliğin yolundaki tanecik çizilmez
            cv_.st.add(x, y, min(2.6, rad), r2.shade(col, 0.45 + 0.35 * rng.random(), 0.96), 0.80 * vis(rr) * Q["rnp"][0])
            glow(cv_, x, y, max(4.0, 2.8 * rad), col, 0.22 * vis(rr) * Q["rnp"][1])
            rnp_pts.append((x, y))
            n += 1
        r += 0.87 * sp
    stats["rnp"] = n
    mark("RNP", "nuc", rnp_pts)
    n = 0
    for m in L["minis"]:
        n += draw_part(cv, m["key"], m["x"], m["y"], r1.UP[0], r1.UP[1], m["s_a"], rng, tone=0.6 + 0.4 * m["f"], dot_px=2.2,
                       rot=m["rot"], src=MC[m["key"]], colors=r3.COL[m["key"]], body=r3.BODY[m["key"]], lit=0.22, soft=0.22,
                       q=Q["mini"], vis=m["f"])               # R3'ün makineleri: daha önce görüldü
        mark(m["key"], m["where"], [(m["x"], m["y"])])
    stats.update(minis=len(L["minis"]), mini_dots=n)
    emit("R4-interchromatin", cv)

    # ================================================================ çekirdekçiğin kenarı (tanecikli bileşen)
    cv = _canvas()
    n, no_pts = 0, []
    r = rad_px(NO_CENTRE_NM - NO_RADIUS_NM) - 2.0
    while r < R_OUT + BLEED_OUT:
        s = scale(r)
        sp = max(3.2, 1.45 * GC_GRANULE_NM * s)
        half = 55.0
        nn = int(math.radians(2.0 * half) * r / sp)
        off = rng.random()
        for k in range(nn):
            th = NO_DEG - half + (k + off + rng.uniform(-0.45, 0.45)) * 2.0 * half / nn
            rr = r + rng.uniform(-0.45, 0.45) * sp
            no = in_nucleolus(dist_nm(rr), th)
            if no < 0.0 or rng.random() > min(1.0, 0.25 + no / 40.0) * fade_out(rr):
                continue
            x, y = oc.pol(rr, th)
            rna = rng.random() < 0.62
            cv.st.add(x, y, max(1.0, min(1.9, 0.5 * GC_GRANULE_NM * s)) * (0.85 + 0.3 * rng.random()),
                      r2.shade(GC_COL[0] if rna else GC_COL[1], 0.42 + 0.42 * rng.random(), 0.96), 0.88 * fade_out(rr))
            no_pts.append((x, y))
            n += 1
            if rng.random() < 0.09:
                glow(cv, x, y, 17.0, GC_COL[0], 0.22 * fade_out(rr))
        r += 0.87 * sp
    stats["nucleolus"] = n
    mark("NUCLEOLUS", "nuc", no_pts)
    emit("R4-nucleolus", cv)

    # ================================================================ sitoplazma: lifler (organellerin arkasından geçer)
    cv = _canvas()
    MTm, ACm = PT["MT"]["measured"], PT["ACTF"]["measured"]
    n_mt, mt_pts, act_pts = 0, [], []
    for (p_nm, psi0) in MT_LINES:
        path = _fibre_path(p_nm, psi0)
        a_lo, a_hi = path[0][3], path[-1][3]
        rw = 0.1 * MTm["wall_radius_A"]                       # tüpün duvar yarıçapı (nm)
        unit_nm = 0.1 * MTm["dimer_repeat_A"]
        j, a, q0 = 0, a_lo, 0
        while a < a_hi:
            while j < len(path) - 2 and path[j + 1][3] < a:
                j += 1
            u = (a - path[j][3]) / max(1e-9, path[j + 1][3] - path[j][3])
            x = path[j][0] + (path[j + 1][0] - path[j][0]) * u
            y = path[j][1] + (path[j + 1][1] - path[j][1]) * u
            rr = path[j][2] + (path[j + 1][2] - path[j][2]) * u
            s = scale(rr)
            k_unit = max(1, int(math.ceil(2.3 / (unit_nm * s))))
            f = vis(rr) * min(1.0, (a - a_lo) / (0.30 * (a_hi - a_lo)), (a_hi - a) / (0.30 * (a_hi - a_lo))) ** 0.8
            if f > 0.04 and side(x, y) > 0.5 * PNS_NM + 6.0 and not L["occluded"](x, y):
                tx, ty = path[j + 1][0] - path[j][0], path[j + 1][1] - path[j][1]
                h = math.hypot(tx, ty) or 1.0
                tx, ty = tx / h, ty / h
                nx, ny = ty, -tx
                w = rw * s
                rows = (-0.95, -0.55, 0.0, 0.55, 0.95) if w >= 2.6 else (-0.92, 0.0, 0.92) if w >= 1.5 else (-0.8, 0.8)
                for q, sn in enumerate(rows):                 # görünen protofilamentler; komşu sıralar yarım dimer kayık
                    if rng.random() > 0.30 + 0.70 * f:
                        continue
                    edge = abs(sn) > 0.8
                    sh = (0.5 * k_unit * unit_nm * s) if q % 2 else 0.0
                    cv.st.add(x + sn * w * nx + sh * tx + rng.gauss(0, 0.15), y + sn * w * ny + sh * ty + rng.gauss(0, 0.15),
                              max(0.85, min(1.4, 0.1 * MTm["monomer_bead_radius_A"] * s * 1.5)) * (0.88 if edge else 1.0),
                              r2.shade(MT_COL[(q0 + q) % 2], (0.44 if edge else 0.68) + 0.2 * rng.random(), 0.96),
                              min(0.96, (0.70 if edge else 0.92) * f))
                    n_mt += 1
                mt_pts.append((x, y))
                if q0 % 6 == 0:
                    glow(cv, x, y, max(3.0, 2.2 * w), MT_COL[0], 0.12 * f)
            a += k_unit * unit_nm
            q0 += 1
    n_act = 0
    for (p_nm, psi0) in ACT_LINES:
        path = _fibre_path(p_nm, psi0)
        a_lo, a_hi = path[0][3], path[-1][3]
        j, a = 0, a_lo
        rise = 0.1 * ACm["rise_per_protomer_A"]
        while a < a_hi:
            while j < len(path) - 2 and path[j + 1][3] < a:
                j += 1
            u = (a - path[j][3]) / max(1e-9, path[j + 1][3] - path[j][3])
            x = path[j][0] + (path[j + 1][0] - path[j][0]) * u
            y = path[j][1] + (path[j + 1][1] - path[j][1]) * u
            rr = path[j][2] + (path[j + 1][2] - path[j][2]) * u
            s = scale(rr)
            k_unit = max(1, int(math.ceil(1.9 / (rise * s))))
            f = vis(rr) * min(1.0, (a - a_lo) / (0.35 * (a_hi - a_lo)), (a_hi - a) / (0.35 * (a_hi - a_lo))) ** 0.8
            if f > 0.05 and side(x, y) > 0.5 * PNS_NM + 6.0 and not L["occluded"](x, y) and rng.random() < 0.3 + 0.7 * f:
                tx, ty = path[j + 1][0] - path[j][0], path[j + 1][1] - path[j][1]
                h = math.hypot(tx, ty) or 1.0
                ph = math.radians(ACm["rotation_per_protomer_deg"]) * (a / rise)
                off = 0.1 * ACm["protomer_centre_radius_A"] * s * math.sin(ph) * 1.6
                cv.st.add(x + off * ty / h, y - off * tx / h, max(0.85, min(1.25, 0.1 * ACm["protomer_bead_radius_A"] * s * 1.4)),
                          r2.shade(ACT_COL, 0.5 + 0.35 * rng.random(), 0.96), min(0.96, 0.84 * f))
                act_pts.append((x, y))
                n_act += 1
            a += k_unit * rise
    stats.update(microtubule=n_mt, actin=n_act)
    mark("MT", "cyt", mt_pts)
    mark("ACTF", "cyt", act_pts)
    emit("R4-filaments", cv)

    # ================================================================ sitoplazma: ER
    cv = _canvas()
    n_er, n_erib, n_ca = 0, 0, 0
    er_rib = []

    def er_cap(x, y, tx, ty, w, s, f, sgn):
        k, m = 0, max(4, int(math.pi * w / MEM_STEP))
        for q in range(m + 1):
            a = -0.5 * math.pi + math.pi * q / m
            lx, ly = sgn * w * math.cos(a), w * math.sin(a)
            k += bilayer(cv.st, x + lx * tx + ly * ty, y + lx * ty - ly * tx, sgn * math.cos(a) * tx + math.sin(a) * ty,
                         sgn * math.cos(a) * ty - math.sin(a) * tx, s, f, rng)
        return k

    for name, sh in L["sheets"].items():
        pts, ends = sh["pts"], sh["ends"]
        Lp = pts[-1][4]
        nxt = {1: rng.uniform(4.0, 24.0), -1: rng.uniform(4.0, 24.0)}
        for q, (x, y, tx, ty, sg) in enumerate(pts):
            rr = _rad(x, y)
            s = scale(rr)
            w = 0.5 * ER_LUMEN_NM * s
            f = vis(rr)
            if ends[1] == "fade":
                f *= min(1.0, (Lp - sg) / (0.30 * Lp)) ** 0.7
            if ends[0] == "env":                              # dış zardan açılan ağız: kese eni dardan başlar
                w *= min(1.0, 0.40 + sg / (2.4 * ER_LUMEN_NM * s))
            nx, ny = ty, -tx
            if q % 2 == 0:
                for sgn in (1.0, -1.0):
                    n_er += bilayer(cv.st, x + sgn * w * nx, y + sgn * w * ny, nx, ny, s, f, rng)
                if rng.random() < 0.10:                       # lümendeki katlanan proteinler
                    cv.st.add(x + rng.uniform(-0.6, 0.6) * w * nx, y + rng.uniform(-0.6, 0.6) * w * ny, 0.8, r2.shade(CYTO_COL, 0.5, 0.9), 0.55 * f)
            if q % 5 == 0:
                glow(cv, x, y, max(2.5, 1.5 * w), LIPID, 0.20 * f)
            if rng.random() < 0.030 and f > 0.3:              # lümende Ca²⁺
                cv.st.add(x + rng.uniform(-0.5, 0.5) * w * nx, y + rng.uniform(-0.5, 0.5) * w * ny, 1.0, r1.shade("Ca", 0.75, 1.0), 0.9 * f * Q["ca"])
                n_ca += 1
            for sgn in (1, -1):                               # iki yüzde ribozomlar (büyük alt birim zara bakar)
                nxt[sgn] -= 1.0
                if nxt[sgn] <= 0.0:
                    nxt[sgn] = rng.choice((1.0, 1.0, 1.1, 1.25, 2.0)) * (2.0 * rib_nm + 6.0) * s
                    if (ends[0] == "env" and sg < 3.4 * ER_LUMEN_NM * s) or f < 0.12:
                        continue
                    nn = (0.5 * ER_LUMEN_NM + 0.5 * BILAYER_NM + 1.5 + 0.47 * 0.1 * RB["ext"][1]) * s
                    bx, by = x + sgn * nn * nx, y + sgn * nn * ny
                    if side(bx, by) < 0.5 * PNS_NM + rib_nm + 4.0 or M["inside"](bx, by, 3.0):
                        continue
                    er_rib.append({"x": bx, "y": by, "et": (-sgn * tx, -sgn * ty), "er": (-sgn * nx, -sgn * ny), "s": s, "f": f})
        for end, q, sgn in ((ends[0], 0, -1.0), (ends[1], -1, 1.0)):
            if end == "cap":
                x, y, tx, ty, sg = pts[q]
                s = scale(_rad(x, y))
                n_er += er_cap(x, y, tx, ty, 0.5 * ER_LUMEN_NM * s, s, vis(_rad(x, y)), sgn)
    for t in L["tubes"]:
        s, f = scale(t["r"]), vis(t["r"])
        m = max(8, int(2.0 * math.pi * t["rad"] / MEM_STEP))
        for q in range(m):
            a = 2.0 * math.pi * q / m
            n_er += bilayer(cv.st, t["x"] + t["rad"] * math.cos(a), t["y"] + t["rad"] * math.sin(a), math.cos(a), math.sin(a), s, f, rng)
        glow(cv, t["x"], t["y"], 1.6 * t["rad"], LIPID, 0.14 * f)
        cv.st.add(t["x"] + rng.uniform(-0.3, 0.3) * t["rad"], t["y"] + rng.uniform(-0.3, 0.3) * t["rad"], 1.0, r1.shade("Ca", 0.75, 1.0), 0.9 * f * Q["ca"])
        n_ca += 1
    sh = L["sheets"][IP3R_AT[0]]                              # IP3 reseptörü: ER zarında; sitozole Ca²⁺ salar
    x, y, tx, ty, sg = sh["pts"][int(IP3R_AT[1] * (len(sh["pts"]) - 1))]
    s = scale(_rad(x, y))
    nx, ny = IP3R_AT[2] * ty, -IP3R_AT[2] * tx
    IP = PT["IP3R"]
    off = (0.5 * ER_LUMEN_NM - 0.1 * IP["membrane"]["y"]) * s
    ix, iy = x + off * nx, y + off * ny
    n_ip = draw_part(cv, "IP3R", ix, iy, (-ny, nx), (nx, ny), 0.1 * s, rng, dot_px=1.0, lit=0.50, lift=0.5, kdot=1.8, soft=0.3, q=Q["part"])
    top = 0.05 * IP["ext"][1] * s
    for q in range(18):                                      # salınan Ca²⁺: kanalın ağzından yelpaze gibi dağılır
        dd = top + (6.0 + 9.0 * q + rng.uniform(-4, 4)) * s
        a = rng.gauss(0.0, 0.42)
        px, py = ix + dd * (nx * math.cos(a) - ny * math.sin(a)), iy + dd * (ny * math.cos(a) + nx * math.sin(a))
        cv.st.add(px, py, 1.15, r1.shade("Ca", 0.80, 1.0), 0.94)
        glow(cv, px, py, 4.4, CA, 0.30)
        n_ca += 1
    glow(cv, ix + (top + 40.0 * s) * nx, iy + (top + 40.0 * s) * ny, 60.0 * s, CA, 0.16)
    L["ip3r"] = (ix, iy)
    er_rib = [b for b in er_rib if math.hypot(b["x"] - ix, b["y"] - iy) > 0.05 * IP["size_A"] * s + rib_nm * s]
    for b in er_rib:
        n_erib += ribosome(cv, b)
    stats.update(er=n_er, er_ribosomes=len(er_rib), er_ribosome_dots=n_erib, ip3r=n_ip, calcium=n_ca)
    mark("ER", "cyt", [q[:2] for sh_ in L["sheets"].values() for q in sh_["pts"] if vis(_rad(q[0], q[1])) > 0.1]
         + [(t["x"], t["y"]) for t in L["tubes"]])
    mark("IP3R", "cyt", [(ix, iy)])
    mark("RIBO", "cyt", [(b["x"], b["y"]) for b in er_rib])
    emit("R4-ER", cv)

    # ================================================================ sitoplazma: mitokondri ucu
    cv = _canvas()
    n_m, n_atps, atps_pts = 0, 0, []

    def shell(inset_nm):
        k, left, right = 0, [], []
        r = M["r_tip"] + inset_nm * scale(M["r_tip"]) + 0.05
        while r < M["r_end"]:
            h = M["hw"](r, inset_nm)
            left.append(M["xy"](r, -h))
            right.append(M["xy"](r, h))
            r += 0.35 if h < 0.5 * M["Rc"] else 1.5
        for (x, y, tx, ty, sg) in polyline(list(reversed(left)) + right, MEM_STEP):
            rr = _rad(x, y)
            k += bilayer(cv.st, x, y, ty, -tx, scale(rr), vis(rr), rng)
        return k

    n_m += shell(0.0)                                         # dış zar
    n_m += shell(MITO_IMS_NM)                                 # iç sınır zarı
    r = M["r_tip"] + (MITO_IMS_NM + 0.20 * MITO_R_NM) * scale(M["r_tip"])
    q = 0
    while r < M["r_end"] - 4.0:                               # kristalar: iç zarın kıvrımları (eksene dik keseler)
        s = scale(r)
        h = M["hw"](r, MITO_IMS_NM)
        sgn = 1.0 if q % 2 == 0 else -1.0
        reach = rng.uniform(1.25, 1.72)
        l0, l1 = sgn * h, sgn * h * (1.0 - reach)
        half = 0.5 * CRISTA_LUMEN_NM * s
        bow = rng.uniform(-2.5, 2.5)
        f = vis(r)
        for wl in (-half, half):
            line = [M["xy"](r + wl + bow * math.sin(math.pi * u / 30.0), l0 + (l1 - l0) * u / 30.0) for u in range(31)]
            for (x, y, tx, ty, sg) in polyline(line, MEM_STEP):
                n_m += bilayer(cv.st, x, y, ty, -tx, s, f, rng)
        for u in range(3):                                    # kıvrımın kapalı ucu
            a = -0.5 * math.pi + math.pi * (u + 0.5) / 3.0
            x, y = M["xy"](r + half * math.sin(a), l1 - sgn * half * math.cos(a))
            n_m += bilayer(cv.st, x, y, 0.0, 0.0, s, f, rng)
        step = max(1.9, 0.1 * PT["ATPS"]["ext"][0] * s * 0.9)
        m = int(abs(l1 - l0) / step)
        up = (half + (0.1 * PT["ATPS"]["measured"]["f1_head_centre_y_A"] + 0.5 * BILAYER_NM + 6.0) * s)
        for u in range(m + 1):                                # ATP sentaz başları kıvrımın iki yüzünde, matrikse bakar
            for sg2 in (-1.0, 1.0):
                if rng.random() < (0.95 if u >= m - 2 else 0.5):
                    x, y = M["xy"](r + sg2 * up + bow * math.sin(math.pi * u / max(1, m)), l0 + (l1 - l0) * u / max(1, m))
                    cv.st.add(x, y, max(1.0, min(1.7, 5.5 * s)), r2.shade(COL["ATPS"]["g"], 0.62 + 0.30 * rng.random(), 1.0), 0.94 * f)
                    atps_pts.append((x, y))
                    n_atps += 1
        r += CRISTA_PITCH_NM * s * rng.uniform(0.88, 1.18)
        q += 1
    r = M["r_tip"] + 10.0
    while r < M["r_end"]:                                     # matriks: sıcak, yoğun
        h = M["hw"](r, MITO_IMS_NM)
        for lat in (-0.5 * h, 0.0, 0.5 * h):
            x, y = M["xy"](r, lat)
            glow(cv, x, y, max(4.0, 0.62 * h), MATRIX_COL, 0.24 * vis(r))
        for _ in range(int(h / 3.0)):                         # matriksin tanecikleri (enzimler, mitokondri ribozomları)
            x, y = M["xy"](r + rng.uniform(-5.0, 5.0), rng.uniform(-0.92, 0.92) * h)
            cv.st.add(x, y, rng.uniform(0.8, 1.15), r2.shade(MATRIX_COL, 0.35 + 0.35 * rng.random(), 0.92), 0.62 * vis(r))
            n_m += 1
        r += 10.0
    r = M["r_tip"] + 1.25 * M["Rc"]                           # mitokondri DNA'sı yumağı
    x, y = M["xy"](r, -0.42 * M["hw"](r))
    s = scale(r)
    for _ in range(30):
        a2, d2 = rng.random() * 6.283, 0.5 * NUCLEOID_NM * s * rng.random() ** 0.6
        cv.st.add(x + d2 * math.cos(a2), y + d2 * math.sin(a2), 0.85, r2.shade(DNA_COL, 0.5 + 0.3 * rng.random(), 0.95), 0.85 * vis(r))
    glow(cv, x, y, 0.8 * NUCLEOID_NM * s, DNA_COL, 0.24 * vis(r))
    stats.update(mitochondrion=n_m + 30, atp_synthase=n_atps)
    mito_pts, r = [], M["r_tip"] + 0.5
    while r < R_OUT:
        mito_pts += [M["xy"](r, -M["hw"](r)), M["xy"](r, M["hw"](r))]
        r += 6.0
    mark("MITO", "cyt", mito_pts)
    mark("ATPS", "cyt", atps_pts)
    emit("R4-mitochondrion", cv)

    # ================================================================ sitoplazma: kaplı kesecik, ribozomlar, şaperonin
    cv = _canvas()
    c = L["ccv"]
    n_ccv = draw_part(cv, "CCV", c["x"], c["y"], r1.UP[0], r1.UP[1], 0.1 * c["s"], rng, dot_px=1.35, lit=0.30,
                      rot=r1._matmul(r3.rot_x(18.0), r3.rot_y(24.0)), lift=0.45, kdot=1.2, q=Q["part"])
    n_free = 0
    for pl in L["poly"]:                                      # mRNA ipliği
        line = polyline(pl["path"], 1.0)
        n_free += _stroke(cv.st, line, lambda p: pl["s"], 1.2, RNA_COL, rng, lambda p: vis(_rad(p[0], p[1])), step_px=1.9, rmin=0.62, rmax=0.9)
    for b in L["free"]:                                       # ipliğin ribozomlarının yerindeki serbest ribozom çizilmez (owl_seam)
        if seam.hit(b["x"], b["y"], rib_nm * b["s"], lane_c):
            ribosome(cv_off, b)
        else:
            n_free += ribosome(cv, b)
    n_tric = 0
    for b in L["trics"]:
        n_tric += draw_part(cv, "TRIC", b["x"], b["y"], r1.UP[0], r1.UP[1], 0.1 * b["s"], rng, tone=0.5 + 0.5 * b["f"], dot_px=2.0,
                            lit=0.24, rot=b["rot"], lift=0.5, kdot=1.4, q=Q["part"], vis=b["f"])
    stats.update(ccv=n_ccv, free_ribosomes=len(L["free"]), free_dots=n_free, tric=len(L["trics"]), tric_dots=n_tric)
    mark("CCV", "cyt", [(c["x"], c["y"])])
    mark("TRIC", "cyt", [(b["x"], b["y"]) for b in L["trics"]])
    mark("RIBO", "cyt", [(b["x"], b["y"]) for b in L["free"]])
    emit("R4-cytosol", cv)

    # ================================================================ zar: lamina, iki zar, lümen
    cv = _canvas()
    n_lam, lam_pts = 0, []
    sig = 4.0
    while sig < E["length"] - 4.0:                            # lamin lifleri: iç zarın altında, zar boyunca, çapraz örgü
        r = E["at"](sig)[6]
        Lf = max(60.0, rng.gauss(*LAMIN_LEN_NM)) * scale(r)
        for fam in (0, 1):
            dep0, dep1 = (rng.uniform(0.05, 0.4), rng.uniform(0.6, 0.95)) if fam == 0 else (rng.uniform(0.6, 0.95), rng.uniform(0.05, 0.4))
            st0 = sig + rng.uniform(-0.3, 0.3) * Lf
            m = max(2, int(Lf / 2.1))
            for q in range(m + 1):
                sg = st0 + Lf * q / m
                if not (0.0 < sg < E["length"]):
                    continue
                x, y, tx, ty, nx, ny, r2_, th = E["at"](sg)
                s2 = scale(r2_)
                if any(abs(sg - p["sig"]) < 0.80 * p["hole"] for p in P):
                    continue
                dep = (0.5 * PNS_NM + 0.5 * BILAYER_NM + 2.0 + LAMINA_NM * (dep0 + (dep1 - dep0) * q / m)) * s2
                f = fade_out(r2_)
                if rng.random() > 0.3 + 0.7 * f:
                    continue
                cv.st.add(x - dep * nx, y - dep * ny, max(0.6, min(0.9, 0.5 * LAMIN_W_NM * s2 + 0.1)),
                          r2.shade(LAMIN_COL, 0.42 + 0.34 * rng.random(), 0.95), min(0.96, 0.78 * f))
                lam_pts.append((x - dep * nx, y - dep * ny))
                n_lam += 1
        sig += 0.80 * Lf
    n_mem, n_ca = 0, 0
    J = L["junction"]
    edges = [0.0]
    for p in P:
        edges += [p["sig"] - p["hole"] - p["hp"], p["sig"] + p["hole"] + p["hp"]]
    edges.append(E["length"])
    for k in range(0, len(edges), 2):
        a, b = edges[k], edges[k + 1]
        if b <= a:
            continue
        m = max(1, int((b - a) / MEM_STEP))
        for q in range(m + 1):
            sg = a + (b - a) * q / m
            x, y, tx, ty, nx, ny, r, th = E["at"](sg)
            s = scale(r)
            f = fade_out(r)
            hp = 0.5 * PNS_NM * s
            n_mem += bilayer(cv.st, x - hp * nx, y - hp * ny, nx, ny, s, f, rng)
            if not (J and abs(sg - J["sig"]) < J["half"]):
                n_mem += bilayer(cv.st, x + hp * nx, y + hp * ny, nx, ny, s, f, rng)
            if q % max(2, int(0.9 * hp / MEM_STEP) + 1) == 0:
                glow(cv, x, y, max(2.2, 1.4 * hp), LIPID, 0.20 * f)
                glow(cv, x - 1.8 * hp * nx, y - 1.8 * hp * ny, max(2.2, 1.2 * hp), LAMIN_COL, 0.14 * f)
            if rng.random() < 0.022 and f > 0.25:             # lümende Ca²⁺ (zarın arası bir Ca²⁺ deposudur)
                cv.st.add(x + rng.uniform(-0.55, 0.55) * hp * nx, y + rng.uniform(-0.55, 0.55) * hp * ny, 1.0, r1.shade("Ca", 0.75, 1.0), 0.9 * f * Q["ca"])
                n_ca += 1
    for p in P:                                              # por zarı: iki zar porun kenarında birbirine döner
        hp, f = p["hp"], p["fade"]
        tx, ty, nx, ny = p["t"][0], p["t"][1], p["n"][0], p["n"][1]
        m = max(3, int(math.pi * hp / MEM_STEP))
        for lr in (-1.0, 1.0):
            cx_, cy_ = p["x"] + lr * (p["hole"] + hp) * tx, p["y"] + lr * (p["hole"] + hp) * ty
            for q in range(1, m):
                a = -0.5 * math.pi + math.pi * q / m
                lx, ly = -lr * hp * math.cos(a), hp * math.sin(a)
                n_mem += bilayer(cv.st, cx_ + lx * tx + ly * nx, cy_ + lx * ty + ly * ny, -lr * math.cos(a) * tx + math.sin(a) * nx,
                                 -lr * math.cos(a) * ty + math.sin(a) * ny, p["s"], f, rng)
    stats.update(lamina=n_lam, membrane=n_mem, lumen_calcium=n_ca)
    mark("ENVELOPE", "env", [E["at"](E["length"] * (k + 0.5) / 60.0)[:2] for k in range(60)])
    mark("LAMINA", "nuc", lam_pts)
    emit("R4-envelope", cv)

    # ================================================================ porlar ve dış zardaki ribozomlar
    cv = _canvas()
    n_npc, n_fib = 0, 0
    NPm = PT["NPC"]["measured"]
    for p in P:
        s, f = p["s"], p["fade"]
        tx, ty, nx, ny = p["t"][0], p["t"][1], p["n"][0], p["n"][1]
        ch = 0.05 * NPm["channel_diameter_A"] * s            # kanalın yarıçapı (px)
        glow(cv, p["x"], p["y"], 1.25 * ch, FG_COL, 0.40 * f, strong=True)       # FG tekrarlarının pusu (düzensiz: ışıltılı)
        if ch >= 4.0:
            for _ in range(int(min(34, 3.2 * ch))):
                lx, ly = rng.gauss(0.0, 0.42) * ch, rng.gauss(0.0, 0.55) * 24.0 * s
                if abs(lx) < 0.95 * ch:
                    cv.st.add(p["x"] + lx * tx + ly * nx, p["y"] + lx * ty + ly * ny, 0.62, r2.shade(FG_COL, 0.5 + 0.4 * rng.random(), 1.0), 0.55 * f)
                    n_fib += 1
        n_npc += draw_part(cv, "NPC", p["x"], p["y"], (tx, ty), (nx, ny), 0.1 * s, rng, tone=0.4 + 0.6 * f, dot_px=1.3, lit=0.0, lift=0.36,
                           kdot=1.3, soft=0.30, q=Q["part"], vis=f)
        if ch >= 5.0:                                         # sepet (çekirdek yüzü) ve kısa lifler (sitoplazma yüzü): şematik
            y_nr = 0.1 * NPm["nucleoplasmic_bottom_A"] * s * 0.90
            y_cr = 0.1 * NPm["cytoplasmic_top_A"] * s * 0.92
            rho = 0.05 * NPm["scaffold_outer_diameter_A"] * 0.70 * s
            for az in (22.5, 67.5, 112.5, 157.5):
                ca = math.cos(math.radians(az))
                x0, y0, x1, y1 = rho * ca, y_nr, BASKET_RING_NM * s * ca, y_nr - BASKET_NM * s
                line = [(p["x"] + (x0 + (x1 - x0) * u) * tx + (y0 + (y1 - y0) * u ** 0.85) * nx,
                         p["y"] + (x0 + (x1 - x0) * u) * ty + (y0 + (y1 - y0) * u ** 0.85) * ny) for u in (k / 14.0 for k in range(15))]
                n_fib += _stroke(cv.st, line, lambda q: s, 1.6, BASKET_COL, rng, lambda q: 0.82 * f, step_px=1.7, rmin=0.58, rmax=0.85)
                x0, y0, x1, y1 = rho * 1.02 * ca, y_cr, (rho * 1.05 + 0.45 * CYT_FIBRIL_NM * s) * ca, y_cr + CYT_FIBRIL_NM * s
                line = [(p["x"] + (x0 + (x1 - x0) * u) * tx + (y0 + (y1 - y0) * u) * nx,
                         p["y"] + (x0 + (x1 - x0) * u) * ty + (y0 + (y1 - y0) * u) * ny) for u in (k / 10.0 for k in range(11))]
                n_fib += _stroke(cv.st, line, lambda q: s, 1.6, BASKET_COL, rng, lambda q: 0.72 * f, step_px=1.7, rmin=0.58, rmax=0.85)
            m = max(5, int(2.0 * BASKET_RING_NM * s / 1.8))
            for k in range(m + 1):                            # sepetin uç halkası
                ca = -1.0 + 2.0 * k / m
                lx, ly = BASKET_RING_NM * s * ca, y_nr - BASKET_NM * s - 0.25 * BASKET_RING_NM * s * math.sqrt(max(0.0, 1.0 - ca * ca))
                cv.st.add(p["x"] + lx * tx + ly * nx, p["y"] + lx * ty + ly * ny, 0.68, r2.shade(BASKET_COL, 0.62, 1.0), 0.72 * f)
                n_fib += 1
            glow(cv, p["x"] + (y_nr - 0.6 * BASKET_NM * s) * nx, p["y"] + (y_nr - 0.6 * BASKET_NM * s) * ny, 0.9 * BASKET_NM * s, BASKET_COL, 0.15 * f)
    n_b = 0
    for b in L["bound"]:
        n_b += ribosome(cv, b)
    stats.update(npc=n_npc, npc_fibrils=n_fib, bound_ribosomes=len(L["bound"]), bound_dots=n_b)
    mark("NPC", "env", [(p["x"], p["y"]) for p in P])
    mark("RIBO", "cyt", [(b["x"], b["y"]) for b in L["bound"]])
    emit("R4-pores", cv)

    oc.Stipple.count(K_RING)
    _BUILT.update(L=L, groups=groups, stats=stats, where=where, dots=tally["dots"], glows=tally["glow"])
    return _BUILT


def grad_defs():
    out = []
    for (base, strong) in sorted(_GLOWS):
        a = (0.95, 0.40) if strong else (0.85, 0.36)
        out.append(f'<radialGradient id="r4g-{base[1:]}{"s" if strong else ""}" cx="50%" cy="50%" r="50%">'
                   f'<stop offset="0%" stop-color="{r2.shade(base, 0.74, 1.0)}" stop-opacity="{a[0]}"/>'
                   f'<stop offset="50%" stop-color="{r2.shade(base, 0.50, 1.0)}" stop-opacity="{a[1]}"/>'
                   f'<stop offset="100%" stop-color="{r2.shade(base, 0.30, 1.0)}" stop-opacity="0"/></radialGradient>')
    return out


def defs():
    B = _build()
    return "\n".join(grad_defs() + B["L"]["T"].defs)


def build(info=None, text=True):
    """R4 katmanının SVG parçası. text=False: etiketler yazılmaz (içerik aynı kalır)."""
    B = _build()
    L, T = B["L"], B["L"]["T"]
    if info is not None:
        E, P = env(), L["pores"]
        band = [p for p in P if p["r"] <= R_OUT]
        pitch = [(b["sig"] - a["sig"]) / (0.5 * (a["s"] + b["s"])) for a, b in zip(P, P[1:])]
        info.update(dots=B["dots"], glows=B["glows"], stats=dict(B["stats"]), forced=L["forced"], where=list(B["where"]),
                    n_label=len(L["plan"]), n_sec=len(L["minis"]), n_amb=len(L["free"]) + len(L["trics"]),
                    pore_pitch_nm=[round(min(pitch), 1), round(sum(pitch) / len(pitch), 1), round(max(pitch), 1)],
                    n_pores=len(P), pores_in_band=len(band),
                    pore_px=[round(2.0 * P[_PORES["mid"]]["hole"], 1), round(2.0 * min(p["hole"] for p in band), 1)],
                    scale=[round(scale(R_IN), 3), round(scale(rad_px(NEAR_NM)), 3), round(scale(R_OUT), 3)],
                    psi_cross=E["psi_cross"], near_r=rad_px(NEAR_NM), labels=[(p["key"], p["text"]) for p in L["plan"]])
    return "\n".join([
        '<g id="R4">',
        *B["groups"],
        *(['<g id="R4-labels">', '<g id="R4-label-halo">', *T.halo, "</g>", *T.ink, "</g>"] if text else []),
        "</g>",
    ])


def view_point(key):
    """Yakın plan için görüş noktaları (tuval birimi)."""
    L = layout()
    P = L["pores"]
    if key == "NPC":
        p = P[_PORES["mid"]]
        return p["x"], p["y"]
    if key == "MITO":
        return L["mito"]["xy"](L["mito"]["r_tip"] + 0.9 * L["mito"]["Rc"], 0.0)
    if key == "ER":
        pts = L["sheets"]["ER2"]["pts"]
        return pts[int(0.55 * len(pts))][:2]
    if key == "JUNCTION":
        pts = L["sheets"]["ER1"]["pts"]
        return pts[len(pts) // 6][:2]
    if key == "CCV":
        return L["ccv"]["x"], L["ccv"]["y"]
    if key == "CD":
        return oc.pol(R_IN + 70.0, 283.0)
    if key == "NO":
        return oc.pol(R_OUT - 14.0, NO_DEG)
    if key == "EDGE":
        return oc.pol(R_OUT - 22.0, NEAR_DEG + 76.0)
    return oc.pol(oc.mid(K_RING), NEAR_DEG)


def reset():
    """Hesaplanmış her şeyi sıfırla (ayar değiştirip yeniden kurmak için)."""
    for cache in (_LAYOUT, _BUILT, _ENV, _TH, _PORES, _DOM, _GLOWS):
        cache.clear()
