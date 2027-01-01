# -*- coding: utf-8 -*-
"""
owl_r3.py — R3 · RİBOZOM / KROMATİN  (10–100 nm)

Tez: katlanmış birimler kilitlenir, makine olur (OWL_SPEC: "katlanmış birimler kilitlenir, kafes olur").
27 Aralık 2026'dan beri halkadaki her şey hücre çekirdeğinde bulunan makinelerdir (yer kayıtları: owl_locations.json):
poster çekirdeğin içindeki bir karbondan dışa doğru uzaklaşır; sitoplazmanın makineleri (bütün ribozom, mikrotübül,
ATP sentaz, klatrin kafesi, şaperonin, IP3 reseptörü, aktin lifi) çekirdek zarının dışında, R4'ten sonra görünür.

Ne çizilir (R2'deki düzenin devamı)
  tur        halkayı bir kromatin lifi dolanır: nükleozomlar tek sıra dizilir, DNA her birinin çevresinde 1.8 tur
             atar (146 baz çifti, yapı 3AFA), aradaki bağlayıcı DNA ölçüden kurulur ve kapalı bir çift sarmal olur.
             Yol R2'deki gibi beş loblu dalgadır; bir yerde (198°) nükleozomsuz bir aralıkta RNA polimeraz II
             durur; ağzından çıkan RNA ipliği küçük bir spliceosomun içinden geçer ve yazıların arasındaki kapıdan
             R4'e çıkar (orada pora gider; owl_seam.py, owl_threads.py).
  öne çıkan  lifin bir nükleozomu (HERO_DEG açısındaki) izleyiciye yakın çizilir (HERO; 31 Aralık 2026): öbürlerinin
             HERO_SCALE katı, iki komşusu HERO_NEAR katı; bağlayıcı DNA aralarında akıcı kalınlaşır. Ayrıntısı
             owl_r3_hero.json'dan gelir (owl_r3_hero_make.py; PDB 3AFA): sekiz histonun her amino asidi bir nokta (dört
             tür, dört ton) ve DNA'nın iki zinciriyle baz çiftleri (basamaklar). HERO = False: ilk hâl (hepsi eş).
  dikiş      lif hesapta kapalıdır, ama 81°–104° arasında çizilmez (owl_seam.py): bir ucuna R2'den incelerek gelen çift
             sarmal bağlanır, öteki ucu küçülen nükleozomlarla R4'ün zar altı kromatinine gider (owl_threads.py çizer).
  ön plan    dalganın açtığı koylarda çekirdeğin makineleri. Omurga ışınının üstünde replizom (DNA'yı açıp kopyalayan
             çatal). Öteki öğeler: proteazom, ribozomun iki alt birimi (çekirdekçikte kurulur, ayrı ayrı dışarı
             taşınır), BAF kromatin yeniden düzenleyicisi (tuttuğu nükleozomla), Mediator + Pol II başlama kompleksi
             (promotör DNA'sının üzerinde), spliceosom. İki koy küçük kopyalara kalır.
  orta plan  aynı makinelerin küçük, sönük kopyaları (en çok ribozom alt birimleri).
  arka plan  R2'nin yapıları kendi boylarında (burada birkaç noktalık tanecikler), odak dışı lekeler ve pus.

Renk sınıfı söyler (R2 ile aynı alfabe)
  protein sıcak aile: yapı (histon, aktin) amber · kopyalama makinesi turuncu · yazma makinesi (Pol II) somon ·
  düzenleyiciler (Mediator, genel etmenler) mercan-gül · DNA mor · RNA orkide pembesi (rRNA dahil).

Nasıl çizilir
  R2'de nokta bir atom payıydı; burada nokta ~1.5 kDa'lık bir hacim öğesidir (OWL_SPEC §5.2).
  Öğeler owl_machines.json'dan gelir (owl_mach_make.py üretir; kaynak RCSB PDB). Her makinenin beş ayrıntı düzeyi
  vardır; çizim ölçeğine göre, ekranda öğeler ~3 px aralıkla duracak düzey seçilir. Görünmeyen öğeler çizilmez:
  izleyiciye bakan yüzeyin arkasında kalanlar derinlik tamponuyla ayıklanır. Yumuşak hacim lekeleri daha kaba
  düzeyden gelir. Işık R2'deki gibi sol üsttendir. DNA'da nokta bir fosfattır (iki zincir, baz çifti başına bir nokta).

Ölçek
  Ana öğeler kendi boylarına göre oc.draw_size ile çizilir; boy sırası korunur (OWL_SPEC §6.1).
  Kromatin lifi sabit ölçektedir (FIBER_SCALE px/Å).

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
import owl_seam as seam
import owl_style as ostyle

K_RING = 3
HERE = os.path.dirname(os.path.abspath(__file__))
MACH_FILE = os.path.join(HERE, "owl_machines.json")
SEED = r1.SEED + 300

# ------------------------------------------------------------------ içerik
# (anahtar, etiket seçenekleri, koyun açısı, katman, düzlemde eğim°)
MAIN = [
    ("REPL", ("REPLISOME  (DNA copying)", "REPLISOME"), 270.0, "main", 0.0),
    ("PROT", ("PROTEASOME",), 306.0, "main", 0.0),
    ("R60", ("RIBOSOME  large subunit", "60S SUBUNIT", "60S"), 342.0, "main", 0.0),
    ("R40", ("RIBOSOME  small subunit", "40S SUBUNIT", "40S"), 54.0, "main", 0.0),
    ("MED", ("MEDIATOR + RNA POLYMERASE II", "MEDIATOR + Pol II", "MEDIATOR"), 126.0, "main", 0.0),
    ("BAF", ("CHROMATIN REMODELER  (BAF)", "REMODELER", "BAF"), 162.0, "main", 0.0),
    ("SPL", ("SPLICEOSOME",), 234.0, "main", 0.0),
]
LAP_LABEL = ("LAP", ("CHROMATIN  (DNA + nucleosomes)", "CHROMATIN"), 198.0)
DIM_SCALE, DIM_TONE = 0.78, 0.84

# görünüm: makinenin kendi çerçevesine eklenen eğim (x çevresinde°, y çevresinde°)
VIEW = {"PROT": (8.0, 0.0)}

# renkler — sıcak aile (R2 ile aynı alfabe). DNA R2'deki morunu, histon ve aktin amberini taşır; RNA orkide pembesi.
DNA_COL, RNA_COL, LIPID, LIPID_TAIL = "#B49BFF", "#FF7FC8", "#F3D9A4", "#A07850"
COL = {
    "NUC": {"h": "#FFB86B", "d": DNA_COL},
    "R60": {"R": "#D98BD0", "L": "#FFA95C"},                        # rRNA, protein
    "R40": {"r": "#F0A8E0", "S": "#FFD27A"},
    "PROT": {"c": "#FF7F63", "k": "#FFB07A"},
    "SPL": {"p": "#E8866A", "r": "#E58CD8"},
    "POL2": {"p": "#FFA07A", "d": DNA_COL, "q": RNA_COL},
    "REPL": {"m": "#FF9A52", "c": "#FFC27A", "e": "#F2705A", "a": "#FFB08A", "t": "#FF96A6", "p": "#FF9A52", "d": DNA_COL},   # MCM halkası, CDC45+GINS, Pol ε, AND-1, çatal koruyucular
    "MED": {"p": "#FFA07A", "k": "#FF8FA8", "g": "#FF7A6B", "x": "#FFC08A", "d": DNA_COL},        # Pol II, Mediator, genel etmenler, TFIIH
    "BAF": {"h": "#FFB86B", "d": DNA_COL, "f": "#FFB23F", "a": "#FF7A6B", "p": "#FF9C8A"},        # histon, DNA, aktin modülü, BRG1, öteki alt birimler
}
BODY = {"NUC": "#FFB86B", "R60": "#E8A0C8", "R40": "#F0B4D8", "PROT": "#FF8F6B", "SPL": "#E8866A", "POL2": "#FFA07A",
        "REPL": "#FF9A52", "MED": "#FF8FA8", "BAF": "#FF9C8A"}

# orta plan: küçük kopyaların adedi. Çekirdek için ölçülmüş kütle payı kullanılmadı (kaynak okunmadı); sayılar
# seçimdir, ölçüm değildir: en çok ribozom alt birimleri (çekirdekçiğin ürünü), sonra spliceosom ve proteazom.
SEC_SHARE = [("R60", 7.0), ("R40", 7.0), ("SPL", 5.0), ("PROT", 5.0), ("BAF", 3.0), ("MED", 2.0), ("REPL", 1.0)]
SEC_WEIGHTED_N = 34
SEC_SCALE = (0.44, 0.60)            # kopyanın ölçeği / ana öğenin ölçeği
SEC_TONE = (0.58, 0.82)
SEC_CROP = {}                       # (filament parçaları kalmadı)
SEC_TRIES, SEC_ROTS, SEC_GAP = 1400, 8, 5.0
SEC_SHRINK = (1.0, 0.86, 0.74)

# arka plan
AMB_FOLD = [("HIS", 40.0), ("UBQ", 16.0), ("ACTIN", 14.0), ("RAN", 10.0), ("PCNA", 8.0), ("TRNA", 6.0), ("TBP", 3.0), ("FOSJUN", 3.0)]   # R2'nin yapıları
AMB_FOLD_N, AMB_FOLD_SCALE = 340, (0.17, 0.30)                     # px/Å: R2'deki boylarının ~1/7'si
AMB_TONE = (0.34, 0.56)
CROWD_N, CROWD_R, CROWD_OP = 430, (5.5, 14.0), (0.17, 0.30)
HAZE_N, HAZE_R, HAZE_OP, HAZE_V = 3400, (0.55, 1.00), (0.40, 0.72), (0.16, 0.40)
BLEED_IN, BLEED_OUT, FADE_IN = 14.0, 34.0, 26.0

# ------------------------------------------------------------------ çizim ayarları
CAM = 6.0
DOT_PX = 2.4                        # öğe aralığı ekranda en az bu kadar px olan en ince düzey seçilir
DOT_R, DOT_MIN, DOT_MAX = 0.50, 0.72, 1.90                         # nokta yarıçapı = DOT_R × öğe yarıçapı × ölçek
HIDE = 2.5                          # ön yüzeyin bu kadar öğe aralığı gerisinde kalan öğe çizilmez
BLOB_UP = 2                         # yumuşak lekeler iki düzey kabadan
BLOB_LEVELS, BLOB_SPREAD, BLOB_MID = 9, 1.30, (0.60, 0.78)
BLOB_OP = {"main": 0.27, "dim": 0.27, "sec": 0.25, "amb": 0.20}
DOT_K = {"main": 1.0, "dim": 1.0, "sec": 0.94, "amb": 0.90}
OPAC = {"main": 1.0, "dim": 0.94, "sec": 0.90, "amb": 0.80}
GLOW_OP = 0.11

H_MAX = 104.0                       # bir öğenin radyal boyu en çok bu kadar px
EDGE, ZGAP = r2.EDGE, r2.ZGAP
LAP_GAP = 4.0                       # ana öğenin life en çok yaklaşabildiği uzaklık (px)
SPINE_CLEAR = 12.0
F_ITEM, ITEM_SPACING, ITEM_OPACITY, ITEM_GAP = r2.F_ITEM, r2.ITEM_SPACING, r2.ITEM_OPACITY, r2.ITEM_GAP
LABEL_PAD = 9.0

# ------------------------------------------------------------------ kromatin lifi
LAP_LOBES, LAP_AMP, LAP_PHASE, LAP_TABLE = 5, 49.0, oc.SPINE_DEG, 7200
FIBER_SCALE = 0.36                  # px/Å: nükleozom diski ~41 px
FIBER_REPEAT = 122.0                # Å: nükleozom merkezleri arası hedef uzaklık (yol boyunca)
FIBER_W, FIBER_ZIG = -7.0, 4.0      # Å: disk merkezinin yoldan sapması (DNA rayı dışta kalır) ve hafif zikzak
FIBER_JIT = {"z": 10.0, "x": 18.0, "s": 0.06}                      # düzensizlik: dönme (°) ve aralık (adımın payı)
FIBER_FACE = (40.0, 62.0)           # disklerin yüzü sırayla sağa ve sola döner (ikili eksen çevresinde °): iki sarım yan yana görünür
ROPE_EVERY, ROPE_R = 3, 9.5         # DNA'nın yumuşak gövdesi: her üç baz çiftinde bir leke, yarıçapı (Å)
RISE, BP_TURN = 3.38, 10.5          # bağlayıcı DNA: baz çifti adımı (Å) ve tur başına baz çifti (OWL_SPEC §8)
LINK_TAN = 0.80                     # bağlayıcının uç teğetlerinin boyu / kiriş
POL_DEG = 198.0                     # RNA polimeraz II'nin durduğu yer (boş koy)
POL_RNA_LEN = 205.0                 # RNA ipliğinin boyu (px): uzun, sonu sönerek biter
POL_RNA_FADE = 0.45                 # ipliğin sönerek biten payı
P_BEAD = 5.2                        # fosfat noktasının öğe yarıçapı (Å)
THREAD_STEP = 2.5                   # iplik noktaları arası (px)
VIEW_DEG = 288.0                    # yakın plan için lifin bir yeri
# öne çıkan nükleozom (31 Aralık 2026): lifin bir nükleozomu izleyiciye yakın, daha büyük ve ayrıntılı çizilir
HERO = True                         # False: bütün nükleozomlar eş (ilk hâl)
HERO_DEG = 146.0                    # lifin bu açıdaki nükleozomu öne çıkar (çevresi boş)
HERO_SCALE, HERO_NEAR = 2.30, 1.22  # öne çıkanın ve iki komşusunun ölçeği / öteki nükleozomların ölçeği
HERO_SHIFT = {-3: -0.08, -2: -0.22, -1: -0.52, 1: 0.52, 2: 0.22, 3: 0.08}      # komşular yol boyunca biraz açılır (adımın payı): öne çıkana yer
HERO_FACE = (32.0, 16.0, 0.0)        # öne çıkanın duruşu (°): yüzü bu kadar yana döner (iki sarım yan yana görünür), öne eğim, dönme
HERO_SOFT = 0.62                    # öne çıkanın gövdesindeki yumuşak lekelerin çarpanı
HERO_BEAD_MAX = 1.5                 # öne çıkana bağlanan bağlayıcıların noktaları en çok bu kat büyür (ince çizilen DNA'ya yumuşak geçiş)
HERO_FILE = "owl_r3_hero.json"      # ince düzey: amino asitler (Cα) ve baz çiftleri (owl_r3_hero_make.py; PDB 3AFA)
HERO_COL = ("#FFB86B", "#FFE2B0", "#FF8A5C", "#E39A3A")     # histon türleri: H3, H4, H2A, H2B (aynı sınıf rengi, dört ton)
HERO_RUNG = ("#D2E0FF", "#86AEFF")  # basamağın pürin ve pirimidin yarısı (R2'deki basamakların renkleri)
HERO_DOT = {"res": 1.20, "p": 1.05, "strand": 0.72, "strand_step": 1.15, "rung": 0.52, "rung_step": 0.95, "rung_every": 2}     # px (öne çıkanın ölçeğinde)
HERO_HIDE = {"h": 9.0, "d": 22.0}   # ön yüzeyin bu kadar px gerisinde kalan nokta çizilmez (DNA'da çift sarmalın kalınlığından çok: iki zincir de görünür)


# ------------------------------------------------------------------ küçük yardımcılar
def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _add(a, b, k=1.0):
    return (a[0] + k * b[0], a[1] + k * b[1], a[2] + k * b[2])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(a):
    n = math.sqrt(_dot(a, a)) or 1.0
    return (a[0] / n, a[1] / n, a[2] / n)


def rot_x(deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return ((1.0, 0.0, 0.0), (0.0, c, -s), (0.0, s, c))


def rot_y(deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return ((c, 0.0, s), (0.0, 1.0, 0.0), (-s, 0.0, c))


def rot_zd(deg):
    return r1.rot_z(math.radians(deg))


def view_rot(key, tilt=0.0):
    ax, ay = VIEW.get(key, (0.0, 0.0))
    R = r1._matmul(rot_x(ax), rot_y(ay))
    return r1._matmul(rot_zd(tilt), R) if tilt else R


# ------------------------------------------------------------------ veri
_M = {}


def machines():
    """owl_machines.json → çizime hazır listeler (Å). Düzey başına öğeler: (x, y, z, yarıçap, sınıf, normal, açıklık)."""
    if not _M:
        with open(MACH_FILE, encoding="utf-8") as f:
            doc = json.load(f)
        _M["doc"] = doc

        def tri(a):
            return [(a[3 * i] / 10.0, a[3 * i + 1] / 10.0, a[3 * i + 2] / 10.0) for i in range(len(a) // 3)]

        for key, m in doc["machines"].items():
            M = {k: v for k, v in m.items() if k not in ("lod", "dna", "ports")}
            M["lod"] = []
            for L in m["lod"]:
                P, Q = tri(L["xyz"]), L["nrm"]
                M["lod"].append({"d": L["d"], "beads": [
                    (P[i][0], P[i][1], P[i][2], L["r"][i] / 10.0, L["cls"][i],
                     (Q[3 * i] / 9.0, Q[3 * i + 1] / 9.0, Q[3 * i + 2] / 9.0), int(L["ex"][i]) / 9.0) for i in range(L["n"])]})
            if "dna" in m:
                D = m["dna"]
                n = D["n_bp"]
                p1, p2 = [None] * n, [None] * n
                for k, p in enumerate(tri(D["p1"]["xyz"])):
                    p1[D["p1"]["first"] + k] = p
                for k, p in enumerate(tri(D["p2"]["xyz"])):
                    p2[D["p2"]["first"] + k] = p
                bpc = tri(D["bpc"])
                # sarmal ekseni: C1' orta noktaları eksenin çevresinde döner; bir tur (11 baz çifti) boyunca ortalama
                # ekseni verir. Uçlardaki beşer baz çifti aynı doğrultuda uzatılır (DNA'nın uçları düzdür).
                ax = {i: tuple(sum(q[c] for q in bpc[i - 5:i + 6]) / 11.0 for c in range(3)) for i in range(5, n - 5)}
                for i0, j0, rng_ in ((5, 11, range(0, 5)), (n - 6, n - 12, range(n - 5, n))):
                    dv = _unit(_sub(ax[i0], ax[j0]))
                    st = math.dist(ax[i0], ax[j0]) / abs(i0 - j0)
                    for i in rng_:
                        ax[i] = _add(ax[i0], dv, abs(i - i0) * st)
                M["dna"] = {"n_bp": n, "bpc": bpc, "ax": [ax[i] for i in range(n)], "p1": p1, "p2": p2}
            if "ports" in m:
                M["ports"] = {k: tri(v)[0] for k, v in m["ports"].items()}
            _M[key] = M
    return _M


def level_of(M, s, up=0):
    lod = M["lod"]
    i = next((k for k, L in enumerate(lod) if L["d"] * s >= DOT_PX), len(lod) - 1)
    return min(len(lod) - 1, i + up)


_FB = {}


def fold_beads(key):
    """R2'nin bir yapısı → R3 hacim öğeleri: zincir izi boyunca 14 noktalık parçaların merkezleri (aktin: 27 öğe).
    İz noktası proteinde bir kalıntıdır (Cα); nükleik asitte nükleotit başına iki nokta vardır (P, C4')."""
    if key not in _FB:
        F = r2.folds()[key]
        bb = [p for seg in F["trace"] for p in seg]
        cx, cy, cz = (sum(b[i] for b in bb) / len(bb) for i in range(3))
        out = []
        for i in range(0, len(bb), 14):
            g = bb[i:i + 14]
            p = tuple(sum(b[k] for b in g) / len(g) for k in range(3))
            out.append((p[0], p[1], p[2], 7.6 * (len(g) / 14.0) ** (1.0 / 3.0), "p", _unit((p[0] - cx, p[1] - cy, p[2] - cz)), 1.0))
        _FB[key] = out
    return _FB[key]


# ------------------------------------------------------------------ gradyanlar
_GRADS, _GLOWS = set(), set()


def _blob_fill(base, v):
    lvl = max(0, min(BLOB_LEVELS - 1, int(round(v * (BLOB_LEVELS - 1)))))
    _GRADS.add((base, lvl))
    return f"r3b-{base[1:]}-{lvl}"


def _glow_fill(base, strong=False):
    _GLOWS.add((base, strong))
    return f"r3g-{base[1:]}{'s' if strong else ''}"


# ------------------------------------------------------------------ çizim
def _lit(nrm, ex, Lt):
    lam = max(0.0, nrm[0] * Lt[0] + nrm[1] * Lt[1] + nrm[2] * Lt[2])
    return 0.16 + 0.10 * (1.0 - ex) + ex * (0.08 + 0.72 * lam ** 1.2)


def paint(cv, P, it, rng, tier, colors, d, k_op=1.0, k_val=1.0, cls_k=None):
    """Öğeleri nokta olarak koy. P: [(x, y, z, yarıçap, sınıf, normal, açıklık)], öğe çerçevesinde (x: teğet, y: dışa,
    z: izleyiciye), birimi it["s"] ile piksele çevrilir; d: öğe aralığı (aynı birim). Ön yüzeyin HIDE × d gerisinde
    kalanlar çizilmez. Döner: çizilen nokta sayısı.
    Çizim hâli (owl_style): k_op opaklık, k_val ton çarpanı; cls_k: {sınıf: (opaklık, ton)} yalnız o sınıf için.
    Çarpanlar 1 iken çıktı değişmez; k_op = 0 ise nokta konmaz (rastgele dizi yine aynı ilerler)."""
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
        out.append((z, x, y, r, c, _lit(nrm, ex, Lt), 1.0 - 0.55 * max(0.0, behind) / hide))
    out.sort()
    kdot, opac = DOT_K[tier], OPAC[tier]
    for (z, x, y, r, c, tv, vis) in out:
        f = 1.0 / (1.0 - z * s / (CAM * r_item))
        X = ox + x * s * f * et[0] + y * s * f * er[0]
        Y = oy + x * s * f * et[1] + y * s * f * er[1]
        depth = (z - zlo) / zr
        rd = max(DOT_MIN, min(DOT_MAX, DOT_R * r * s)) * (0.85 + 0.30 * depth) * f * (0.90 + 0.20 * rng.random())
        vq = (0.20 + 0.80 * tv) * (0.66 + 0.34 * depth) * (0.92 + 0.16 * rng.random())
        ko, kv = cls_k.get(c, (1.0, 1.0)) if cls_k else (1.0, 1.0)
        if k_op * ko <= 0.0:
            continue
        cv.st.add(X, Y, rd * kdot, r2.shade(colors[c], vq * k_val * kv, (0.76 + 0.34 * depth) * dark),
                  min(0.96, (0.44 + 0.56 * tv ** 0.6) * vis * (0.75 + 0.30 * depth) * opac * k_op * ko))
    return len(out)


def soft(cv, P, it, tier, colors, body, glow_every=0, k_blob=1.0, k_glow=1.0, cls_k=None):
    """Yumuşak hacim lekeleri (arkadan öne) ve gövdenin altındaki ışık. Döner: leke sayısı.
    Çizim hâli (owl_style): k_blob leke, k_glow ışık çarpanı (0: çizilmez); cls_k: {sınıf: leke çarpanı}."""
    if not P:
        return 0
    s, tone = it["s"], it["tone"]
    ox, oy, et, er, r_item = it["ox"], it["oy"], it["et"], it["er"], it["r_item"]
    Lt = r2.local_light(et, er)
    zs = [p[2] for p in P]
    zlo, zr = min(zs) - 1e-6, max(1e-6, max(zs) - min(zs))
    dark = tone ** 0.6
    n = 0
    for k, (x, y, z, r, c, nrm, ex) in enumerate(sorted(P, key=lambda p: p[2])):
        f = 1.0 / (1.0 - z * s / (CAM * r_item))
        X = ox + x * s * f * et[0] + y * s * f * er[0]
        Y = oy + x * s * f * et[1] + y * s * f * er[1]
        depth = (z - zlo) / zr
        if glow_every and k % glow_every == 0 and k_glow > 0.0:
            cv.glow.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="{max(4.0, 3.2 * r * s * f):.1f}" '
                           f'fill="url(#{_glow_fill(body)})" opacity="{GLOW_OP * tone * k_glow:.3f}"/>')
        kb = k_blob * (cls_k.get(c, 1.0) if cls_k else 1.0)
        if kb <= 0.0:
            continue
        cv.blob.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="{max(1.6, r * s * f * BLOB_SPREAD):.1f}" '
                       f'fill="url(#{_blob_fill(colors[c], _lit(nrm, ex, Lt) * (0.72 + 0.28 * depth) * dark)})" '
                       f'opacity="{BLOB_OP[tier] * (0.58 + 0.50 * depth) * kb:.2f}"/>')
        n += 1
    cv.n_blob += n
    return n


def _shade1(base, v):
    return r2.shade(base, v, 1.0)


def bead_silhouette(cv, P, it, colors, body, kind, d=None, k=1.0, cam=None):
    """Keskin kenarlı gövde (owl_style, C hâli): öğelerin örtüşen daireleri, arkadan öne. P ve it paint() ile aynı;
    d: öğe aralığı (komşu daireler örtüşsün diye en küçük yarıçap); k: görünürlük (sönen öğe zemine karışır).
    "new" ve "copy" türlerinde gövde sınıf renklerini ve ışığı taşır (üç boyutlu); "old" tek düz renktir (yalın)."""
    if not P:
        return 0
    q = ostyle.SIL[kind]
    s = it["s"]
    ox, oy, et, er, r_item = it["ox"], it["oy"], it["et"], it["er"], it["r_item"]
    Lt = r2.local_light(et, er)
    bg = ostyle.bg_at(ox, oy)
    zs = [p[2] for p in P]
    zlo, zr = min(zs) - 1e-6, max(1e-6, max(zs) - min(zs))
    r_min = 0.70 * d * s if d else 0.0
    cam = cam or CAM
    discs = []
    for (x, y, z, r, c, nrm, ex) in sorted(P, key=lambda p: p[2]):
        f = 1.0 / (1.0 - z * s / (cam * r_item))
        depth = (z - zlo) / zr
        discs.append((ox + x * s * f * et[0] + y * s * f * er[0], oy + x * s * f * et[1] + y * s * f * er[1],
                      max(r_min, r * s * f) * q["grow"],
                      ostyle.matte(_shade1, colors[c], _lit(nrm, ex, Lt) * (0.55 + 0.45 * depth), kind, bg, k)))
    return ostyle.emit(cv.sil, discs, kind, ostyle.rim(_shade1, body, kind, bg, k))


def _turn(B, R, crop=None, skip=""):
    """Öğeleri döndür: (x, y, z, r, sınıf, normal, açıklık). crop: |x| bu kadardan büyük olanlar atılır (filament parçası)."""
    out = []
    for (x, y, z, r, c, nrm, ex) in B:
        if c in skip or (crop is not None and abs(x) > crop):
            continue
        out.append(r2._rot(R, (x, y, z)) + (r, c, r2._rot(R, nrm), ex))
    return out


def draw_mach(cv, key, it, rng, tier, crop=None, skip="", q=None):
    """Bir makineyi tuvale koy. it: {ox, oy, et, er, s, rot, tone, r_item}. q: katman ayarı (owl_style; None: A hâli).
    Döner: {"dot": n, "blob": n}."""
    M = machines()[key]
    R = it["rot"] or r2.IDENT
    s = it["s"]
    li = level_of(M, s)
    lb = min(len(M["lod"]) - 1, li + BLOB_UP)
    P = _turn(M["lod"][li]["beads"], R, crop, skip)
    B = _turn(M["lod"][lb]["beads"], R, crop, skip)
    q = q or ostyle.SAME
    n_blob = soft(cv, B, it, tier, COL[key], BODY[key], glow_every=max(1, len(B) // 36), k_blob=q["blob"], k_glow=q["glow"])
    if q["sil"]:
        bead_silhouette(cv, P, it, COL[key], BODY[key], q["sil"], d=M["lod"][li]["d"])
    return {"dot": paint(cv, P, it, rng, tier, COL[key], M["lod"][li]["d"], k_op=q["dot"], k_val=q["val"]), "blob": n_blob, "level": li}


_HERO = {}


def hero_data():
    """Öne çıkan nükleozomun ince düzeyi (owl_r3_hero.json; bir kez okunur)."""
    if not _HERO:
        with open(os.path.join(HERE, HERO_FILE), encoding="utf-8") as f:
            _HERO.update(json.load(f)["hero"])
    return _HERO


def draw_hero(cv, S, rng):
    """Öne çıkan nükleozom: sekiz histonun her amino asidi bir nokta (türüne göre dört ton), DNA'nın iki zinciri
    (fosfatlar) ve aralarında basamaklar (baz çiftleri). Arkadan öne çizilir; ön yüzeyin gerisinde kalanlar çizilmez.
    Döner: nokta sayısı."""
    H, G, sk = hero_data(), S["G"], S["s"]
    k_px = sk / (FIBER_SCALE * HERO_SCALE)                   # noktaların boyu öne çıkanın ölçeğine göre verilmiştir
    el = []                                                 # (x, y, z, yarıçap, renk, ton çarpanı)
    for ch in H["chains"]:
        col = HERO_COL[ch["type"]]
        for q in H["ca"][ch["first"]:ch["first"] + ch["n"]]:
            x, y, z = G(q)
            el.append((x, y, z, HERO_DOT["res"] * k_px, col, 1.0, "h"))
    for pp in (S["p1"], S["p2"]):                           # iki zincir: fosfatlar ve aralarını dolduran ince noktalar (kesintisiz ip)
        prev = None
        for q in pp:
            if q is None:
                prev = None
                continue
            el.append((q[0], q[1], q[2], HERO_DOT["p"] * k_px, DNA_COL, 1.0, "d"))
            if prev is not None:
                m = max(1, int(math.dist(prev, q) / (HERO_DOT["strand_step"] * k_px)))
                for j in range(1, m):
                    t = j / m
                    el.append((prev[0] + (q[0] - prev[0]) * t, prev[1] + (q[1] - prev[1]) * t, prev[2] + (q[2] - prev[2]) * t,
                               HERO_DOT["strand"] * k_px, DNA_COL, 0.94, "d"))
            prev = q
    for (c1a, c1b, pur) in H["bp"][::HERO_DOT["rung_every"]]:
        a, b = G(c1a), G(c1b)
        m = max(3, int(math.dist(a[:2], b[:2]) / (HERO_DOT["rung_step"] * k_px) + 0.5))
        for j in range(m):
            t = (j + 0.5) / m
            first = t < (0.57 if pur == 0 else 0.43)         # pürin yarısı biraz uzun (R2'deki basamaklar gibi)
            col = HERO_RUNG[0] if (first == (pur == 0)) else HERO_RUNG[1]
            el.append((a[0] + (b[0] - a[0]) * t, a[1] + (b[1] - a[1]) * t, a[2] + (b[2] - a[2]) * t, HERO_DOT["rung"] * k_px, col, 0.92, "d"))
    cell = 3.0
    front = {}
    for (x, y, z, r, col, kt, _c) in el:                    # ön yüzey: kaba ızgarada en öndeki derinlik (komşu gözelerle)
        cx, cy = int(math.floor(x / cell)), int(math.floor(y / cell))
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                key = (cx + dx, cy + dy)
                if z > front.get(key, -1e9):
                    front[key] = z
    zr = 52.0 * sk
    zc = S["c"][2]
    n = 0
    for (x, y, z, r, col, kt, c_) in sorted(el, key=lambda e: e[2]):
        if z < front[(int(math.floor(x / cell)), int(math.floor(y / cell)))] - HERO_HIDE[c_] * k_px:
            continue
        d = max(0.0, min(1.0, 0.5 + 0.5 * (z - zc) / zr))
        cv.st.add(oc.CX + x + rng.gauss(0.0, 0.08), oc.CY - y + rng.gauss(0.0, 0.08), r * (0.86 + 0.28 * d),
                  r2.shade(col, (0.42 + 0.56 * d) * kt, 1.0), 0.70 + 0.28 * d)
        n += 1
    c = S["c"]
    cv.glow.append(f'<circle cx="{oc.CX + c[0]:.1f}" cy="{oc.CY - c[1]:.1f}" r="{66.0 * sk:.1f}" fill="url(#{_glow_fill(DNA_COL)})" opacity="0.220"/>')
    cv.glow.append(f'<circle cx="{oc.CX + c[0]:.1f}" cy="{oc.CY - c[1]:.1f}" r="{40.0 * sk:.1f}" fill="url(#{_glow_fill(BODY["NUC"])})" opacity="0.260"/>')
    return n


def hero_facts(L, B):
    """Öne çıkan nükleozomun ölçüleri (denetim için); yoksa None."""
    FB = L["fiber"]
    if FB["hero"] is None:
        return None
    S, H = FB["slots"][FB["hero"]], hero_data()
    cx, cy = oc.CX + S["c"][0], oc.CY - S["c"][1]
    r, a = oc.to_polar(cx, cy)
    rad = 0.5 * FB["disc_px"] * S["s"] / FB["s"]
    near = min(((math.hypot(cx - it["ox"], cy - it["oy"]) - it.get("R", it["r_item"]), it["key"]) for it in L["items"] if it["tier"] in ("main", "dim", "sec")),
               default=(1e9, ""))
    return {"deg": a % 360.0, "r": r, "scale": S["s"] / FB["s"], "near_scale": HERO_NEAR, "disc_px": 2.0 * rad, "px_per_A": S["s"],
            "inner": r - rad - oc.outer(K_RING - 1), "outer": oc.outer(K_RING) - r - rad, "clear": near[0] - rad, "clear_key": near[1],
            "dots": B["hero_n"], "residues": len(H["ca"]), "bp": len(H["bp"]), "types": H["measured"]["tur_basina"]}


def thread(cv, pts, col, rng, tone=1.0, dot=0.95, sig=0.35, fade=0.0, glow=0.16, glow_r=5.0):
    """İplik (RNA): yol boyunca noktalar; bir nokta bir hacim öğesi. pts: tuval noktaları.
    fade: ipliğin sonundaki bu pay boyunca noktalar seyrelir, küçülür, dağılır ve söner (uzakta kaybolan iplik).
    glow, glow_r: ipliğin altındaki ışığın opaklığı ve yarıçapı."""
    n, m = len(pts), 0
    for k, (x, y) in enumerate(pts):
        f = 1.0
        if fade > 0.0 and k > n * (1.0 - fade):
            f = max(0.0, (n - k) / (n * fade))
            if rng.random() > 0.30 + 0.70 * f:
                continue
        v = 0.62 + 0.30 * rng.random()
        sg = sig * (1.0 + 1.6 * (1.0 - f))
        cv.st.add(x + rng.gauss(0.0, sg), y + rng.gauss(0.0, sg), dot * (0.85 + 0.3 * rng.random()) * (0.55 + 0.45 * f),
                  r2.shade(col, v * (0.60 + 0.40 * f), 0.95 * tone ** 0.6),
                  min(0.96, 0.85 * (0.55 + 0.45 * min(1.0, (n - k) / 6.0)) * (0.25 + 0.75 * f)))
        m += 1
        if k % 5 == 0:
            cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{glow_r:.1f}" fill="url(#{_glow_fill(col)})" opacity="{glow * tone * f:.3f}"/>')
    return m


# ------------------------------------------------------------------ yol
def lap_r(a_deg):
    return oc.mid(K_RING) - LAP_AMP * math.cos(math.radians(LAP_LOBES * (a_deg - LAP_PHASE)))


def lap_slope(a_deg):
    return LAP_AMP * LAP_LOBES * math.sin(math.radians(LAP_LOBES * (a_deg - LAP_PHASE)))


def _path():
    """Yol tablosu. at(σ) → (x, y, teğet x, teğet y, açı): tuval merkezine göre, y YUKARI; teğet saat yönünde."""
    n = LAP_TABLE
    ang = [LAP_PHASE + 360.0 * i / n for i in range(n + 1)]
    xy = [oc.pol(lap_r(a), a) for a in ang]
    cum = [0.0]
    for i in range(n):
        cum.append(cum[-1] + math.dist(xy[i], xy[i + 1]))
    length = cum[-1]

    def at(sig):
        sig %= length
        i = min(n - 1, bisect.bisect_right(cum, sig) - 1)
        a = ang[i] + (ang[i + 1] - ang[i]) * (sig - cum[i]) / (cum[i + 1] - cum[i])
        th = math.radians(a)
        rp, dr = lap_r(a), lap_slope(a)
        tx, ty = dr * math.cos(th) - rp * math.sin(th), dr * math.sin(th) + rp * math.cos(th)
        h = math.hypot(tx, ty)
        return rp * math.cos(th), -rp * math.sin(th), tx / h, -ty / h, a

    return length, at


def _hermite(p0, d0, p1, d1, m, u):
    u2, u3 = u * u, u * u * u
    a, b, c, e = 2 * u3 - 3 * u2 + 1, u3 - 2 * u2 + u, -2 * u3 + 3 * u2, u3 - u2
    return tuple(a * p0[i] + b * m * d0[i] + c * p1[i] + e * m * d1[i] for i in range(3))


_FIB = {}


def fiber():
    """Halkayı dolanan kromatin lifi. Bir kez hesaplanır. Koordinatlar piksel; tuval merkezine göre, x sağa,
    y yukarı, z izleyiciye (sağ el). Nükleozomun DNA'sı yapıdan (3AFA) gelir; bağlayıcı DNA Hermite eğrisi boyunca
    RISE adımıyla kurulur ve her zincir iki ucundaki gerçek fosfatlara faz olarak bağlanır (tur başına baz çifti
    BP_TURN'e en yakın değer). Böylece DNA bütün halka boyunca tek, kapalı bir çift sarmaldır."""
    if _FIB:
        return _FIB
    MC = machines()
    D = MC["NUC"]["dna"]
    bpc, p1, p2, nbp = D["ax"], D["p1"], D["p2"], D["n_bp"]
    s = FIBER_SCALE
    rng = random.Random(SEED + 31)
    length, at = _path()
    n_slot = max(8, int(round(length / (FIBER_REPEAT * s))))
    step = length / n_slot
    k_pol = min(range(n_slot), key=lambda k: abs((at((k + 0.5) * step)[4] - POL_DEG + 180.0) % 360.0 - 180.0))
    # taban duruş: ikili eksen (nükleozomun +y'si) dışa bakar, DNA yol boyunca ileri gider
    d_out = _unit(_sub(bpc[-1], bpc[-5]))
    base = next(Rb for Rb in (r2.IDENT, rot_y(180.0)) if r2._rot(Rb, d_out)[0] > 0.0)
    hist = [b for b in MC["NUC"]["lod"][0]["beads"] if b[4] == "h"]
    li_soft = min(len(MC["NUC"]["lod"]) - 1, 1)
    soft_b = MC["NUC"]["lod"][li_soft]["beads"]
    k_hero = None
    if HERO:                                                # öne çıkan nükleozom: HERO_DEG'e en yakın yuva (polimerazın uzağında)
        k_hero = min((k for k in range(n_slot) if abs(k - k_pol) > 3),
                     key=lambda k: abs((at((k + 0.5) * step)[4] - HERO_DEG + 180.0) % 360.0 - 180.0))

    slots = []
    for k in range(n_slot):
        jit = 0.0 if abs(k - k_pol) <= 1 else rng.uniform(-FIBER_JIT["s"], FIBER_JIT["s"])
        fk = 1.0
        if k_hero is not None:
            jit += HERO_SHIFT.get(k - k_hero, 0.0)
            fk = HERO_SCALE if k == k_hero else (HERO_NEAR if abs(k - k_hero) == 1 else 1.0)
        sk = s * fk                                         # bu nükleozomun ölçeği (öne çıkan ve komşuları dışında s)
        X, Y, tx, ty, a = at((k + 0.5 + jit) * step)
        nx, ny = -ty, tx                                    # dış normal: (t, n, z) sağ el
        if k == k_pol:
            slots.append({"pol": True, "pos": (X, Y), "t": (tx, ty), "n": (nx, ny), "a": a})
            continue
        Rj = r1._matmul(rot_zd(rng.uniform(-1, 1) * FIBER_JIT["z"]),
                        r1._matmul(rot_x(rng.uniform(-1, 1) * FIBER_JIT["x"]),
                                   rot_y((1.0 if k % 2 else -1.0) * rng.uniform(*FIBER_FACE))))
        if k == k_hero:                                     # öne çıkanın duruşu seçilmiştir (rastgele dizi yine aynı ilerler)
            Rj = r1._matmul(rot_zd(HERO_FACE[2]), r1._matmul(rot_x(HERO_FACE[1]), rot_y((1.0 if k % 2 else -1.0) * HERO_FACE[0])))
        Rn = r1._matmul(Rj, base)
        W = FIBER_W + (FIBER_ZIG if k % 2 else -FIBER_ZIG) + rng.uniform(-2.0, 2.0)

        def G(p, Rn=Rn, X=X, Y=Y, tx=tx, ty=ty, nx=nx, ny=ny, W=W, s=sk):
            u, v, w = r2._rot(Rn, p)
            v += W
            return (X + s * (u * tx + v * nx), Y + s * (u * ty + v * ny), s * w)

        def Gv(d, Rn=Rn, tx=tx, ty=ty, nx=nx, ny=ny):
            u, v, w = r2._rot(Rn, d)
            return (u * tx + v * nx, u * ty + v * ny, w)

        slots.append({"pol": False, "a": a, "c": G((0.0, 0.0, 0.0)), "bpc": [G(p) for p in bpc],
                      "p1": [G(p) if p else None for p in p1], "p2": [G(p) if p else None for p in p2],
                      "hist": [G(b[:3]) + (b[3] * sk, "h", Gv(b[5]), b[6]) for b in hist],
                      "soft": [G(b[:3]) + (b[3] * sk, b[4], Gv(b[5]), b[6]) for b in soft_b if b[4] == "h"],
                      "s": sk, "G": G})

    tw0 = 2.0 * math.pi / BP_TURN

    def linker(A, B):
        """A'nın çıkışından B'nin girişine bağlayıcı DNA. Döner: eksen noktaları ve iki zincirin üretilen fosfatları."""
        p0, p1_ = A["bpc"][-1], B["bpc"][0]
        d0, d1 = _unit(_sub(A["bpc"][-1], A["bpc"][-5])), _unit(_sub(B["bpc"][4], B["bpc"][0]))
        m = LINK_TAN * math.dist(p0, p1_)
        S = [_hermite(p0, d0, p1_, d1, m, i / 96.0) for i in range(97)]
        cum = [0.0]
        for i in range(96):
            cum.append(cum[-1] + math.dist(S[i], S[i + 1]))
        L = cum[-1]
        n = max(1, int(round(L / (RISE * 0.5 * (A["s"] + B["s"])))) - 1)      # iki ucun ölçeğinin ortalamasıyla (öne çıkanın yanında adım büyür)
        pts = []
        for j in range(1, n + 1):
            sig = j * L / (n + 1)
            i = min(95, bisect.bisect_right(cum, sig) - 1)
            f = (sig - cum[i]) / max(1e-9, cum[i + 1] - cum[i])
            pts.append(_add(S[i], _sub(S[i + 1], S[i]), f))
        Q = [A["bpc"][-2], A["bpc"][-1]] + pts + [B["bpc"][0], B["bpc"][1]]
        M_ = len(Q) - 1                                    # = n + 3
        T = [_unit(_sub(Q[min(M_, i + 1)], Q[max(0, i - 1)])) for i in range(M_ + 1)]
        e1 = [_unit(_cross(T[0], (0.31, 0.47, 0.83)))]
        for i in range(1, M_ + 1):
            e1.append(_unit(_add(e1[-1], T[i], -_dot(e1[-1], T[i]))))
        e2 = [_cross(T[i], e1[i]) for i in range(M_ + 1)]

        def polar(P, i):
            v = _sub(P, Q[i])
            h = _dot(v, T[i])
            vp = _add(v, T[i], -h)
            return math.atan2(_dot(vp, e2[i]), _dot(vp, e1[i])), math.sqrt(_dot(vp, vp)), h

        def strand(Pa, ia, Pb, ib, lo, hi):
            (fa, ra, ha), (fb, rb, hb) = polar(Pa, ia), polar(Pb, ib)
            steps = ib - ia
            mm = round((steps * tw0 - (fb - fa)) / (2.0 * math.pi))
            tw = (fb - fa + 2.0 * math.pi * mm) / steps
            out = []
            for i in range(lo, hi + 1):
                f = (i - ia) / steps
                ph, rr, hh = fa + (i - ia) * tw, ra + (rb - ra) * f, ha + (hb - ha) * f
                rad = _add(_add((0.0, 0.0, 0.0), e1[i], math.cos(ph)), e2[i], math.sin(ph))
                out.append((_add(_add(Q[i], rad, rr), T[i], hh), rad))
            return out, tw

        g1, tw1 = strand(A["p1"][-1], 1, B["p1"][1], M_, 2, M_ - 1)        # zincir 1: A'nın son, B'nin ikinci baz çifti arası
        g2, tw2 = strand(A["p2"][-2], 0, B["p2"][0], M_ - 1, 1, M_ - 2)    # zincir 2: A'nın sondan bir önceki, B'nin ilk
        return {"axis": pts, "n": n, "len": L, "g1": g1, "g2": g2, "bp_turn": (2.0 * math.pi / tw1, 2.0 * math.pi / tw2)}

    nuc = [k for k in range(n_slot) if not slots[k]["pol"]]
    links = []
    for i, k in enumerate(nuc):
        kn = nuc[(i + 1) % len(nuc)]
        links.append(dict(linker(slots[k], slots[kn]), a=k, b=kn, pol=(kn - k) % n_slot != 1))

    # dikiş (owl_seam): bu aralıktaki nükleozomlar ve aralarındaki bağlayıcılar çizilmez. Aralığın iki ucundaki
    # bağlayıcılar çizilir: biri (k_start → ilk gizli) R2'den gelen çift sarmalın bağlandığı uçta biter, öteki
    # (son gizli → k_end) R4'e giden küçülen nükleozomların ilkinden gelir. Veri kapalı halka olarak kalır (aşağıdaki
    # denetim sayıları bütün halkanındır).
    hid = [k for k in nuc if seam.in_gap(slots[k]["a"], seam.R3_GAP)]
    sm = None
    if hid:
        i0, i1 = nuc.index(hid[0]), nuc.index(hid[-1])
        assert i1 - i0 + 1 == len(hid) and 0 < i0 and i1 < len(nuc) - 1, "dikiş aralığı tek parça olmalı"
        sm = {"hidden": set(hid), "first": hid[0], "last": hid[-1], "k_start": nuc[i0 - 1], "k_end": nuc[i1 + 1],
              "deg": seam.R3_GAP, "links": set(range(i0, i1))}       # çizilmeyen bağlayıcılar (links dizinleri)

    # zincirler boyunca komşu fosfat uzaklıkları (Å): denetim için. Gerçek ve üretilen noktalar art arda dizilir.
    chains, scl = ([], []), ([], [])
    for i, k in enumerate(nuc):
        A, Lk = slots[k], links[i]
        sa, sb = A["s"], slots[Lk["b"]]["s"]
        for c, (pk, gk) in enumerate((("p1", "g1"), ("p2", "g2"))):
            real, gen = [p for p in A[pk] if p], [p for p, _r in Lk[gk]]
            chains[c].extend(real + gen)
            scl[c].extend([sa] * len(real) + [sa + (sb - sa) * (j + 1) / (len(gen) + 1) for j in range(len(gen))])     # her noktanın kendi ölçeği
    pp = [[math.dist(c[i], c[(i + 1) % len(c)]) / (0.5 * (q[i] + q[(i + 1) % len(c)])) for i in range(len(c))] for c, q in zip(chains, scl)]
    link_bp = [L["n"] for L in links if not L["pol"]]
    turns = [t for L in links for t in L["bp_turn"]]

    # RNA polimeraz II: nükleozomsuz aralıktaki bağlayıcının ortasında; mRNA ipliği dışa, koya uzanır
    Lp = next(L for L in links if L["pol"])
    mid, a_, b_ = Lp["axis"][len(Lp["axis"]) // 2], Lp["axis"][len(Lp["axis"]) // 2 - 3], Lp["axis"][len(Lp["axis"]) // 2 + 3]
    tl = math.hypot(b_[0] - a_[0], b_[1] - a_[1])
    T2 = ((b_[0] - a_[0]) / tl, (b_[1] - a_[1]) / tl)
    N2 = (-T2[1], T2[0])
    et, er = (T2[0], -T2[1]), (N2[0], -N2[1])               # tuval çerçevesi (y aşağı)
    port = MC["POL2"]["ports"]
    ox = oc.CX + mid[0] - s * (port["dna_mid"][0] * T2[0] + port["dna_mid"][1] * N2[0])
    oy = oc.CY - mid[1] + s * (port["dna_mid"][0] * T2[1] + port["dna_mid"][1] * N2[1])
    pol = {"key": "POL2", "ox": ox, "oy": oy, "et": et, "er": er, "s": s, "rot": None, "tone": 1.0,
           "r_item": 0.5 * MC["POL2"]["size_A"] * s, "tier": "main"}
    x0 = ox + s * (port["rna5"][0] * et[0] + port["rna5"][1] * er[0])
    y0 = oy + s * (port["rna5"][0] * et[1] + port["rna5"][1] * er[1])
    rna, ph = [], rng.random() * 6.28
    for i in range(int(POL_RNA_LEN / THREAD_STEP)):
        t_ = i * THREAD_STEP
        wob = 9.0 * math.sin(t_ / 13.0 + ph) * min(1.0, t_ / 20.0) + 4.0 * math.sin(t_ / 5.5 + 2.0 * ph) * min(1.0, t_ / 30.0)
        out_, along = 30.0 * (1.0 - math.exp(-t_ / 22.0)), max(0.0, t_ - 14.0) * 0.86      # önce dışa, sonra koy boyunca
        x, y = x0 + er[0] * (out_ + 0.5 * wob) - et[0] * along + et[0] * 0.5 * wob, y0 + er[1] * (out_ + 0.5 * wob) - et[1] * along + et[1] * 0.5 * wob
        if math.hypot(x - oc.CX, y - oc.CY) > oc.outer(K_RING) - 30.0:
            break
        rna.append((x, y))

    # yerleşim için ayak izi (tuval koordinatı): nükleozom diskleri, bağlayıcılar, polimeraz, iplik
    foot = [(oc.CX + slots[k]["c"][0], oc.CY - slots[k]["c"][1], 58.0 * slots[k]["s"]) for k in nuc]
    for L in links:
        foot += [(oc.CX + p[0], oc.CY - p[1], 11.0 * s) for p in L["axis"][::4]]
    foot.append((pol["ox"], pol["oy"], pol["r_item"] * 0.92))
    foot += [(x, y, 3.0) for (x, y) in rna[::2]]             # yerleşimde ayrılan yer: ipliğin dikişsiz yolu (düzen aynı kalsın)

    # dikiş (owl_seam): iplik koyda sönmez. Üzerindeki küçük bir spliceosomun içinden geçer (RNA yazılırken kırpılır),
    # sonra yazıların arasındaki kapıdan (seam.RNA_GATE_DEG) halkanın dış sınırına çıkar; R4'te owl_threads sürdürür.
    rna_res, spl = rna, None
    if seam.RNA_GATE_DEG is not None:
        r_s, a_s, s_s = seam.RNA_SPL
        cs = oc.pol(r_s, a_s)
        ta = math.radians(a_s)
        d_s = seam.unit2(math.sin(ta) + 0.55 * math.cos(ta), -math.cos(ta) + 0.55 * math.sin(ta))     # saat yönünün tersine ve dışa
        tg = math.radians(seam.RNA_GATE_DEG)
        g1, g2 = oc.pol(oc.outer(K_RING) - 26.0, seam.RNA_GATE_DEG), oc.pol(oc.outer(K_RING), seam.RNA_GATE_DEG)
        c1 = seam.curve((x0, y0), (er[0], er[1]), cs, d_s, 0.9, 0.7, n=80)
        c2 = seam.curve(cs, d_s, g1, (math.cos(tg), math.sin(tg)), 0.6, 0.6, n=60)
        c3 = seam.curve(g1, (math.cos(tg), math.sin(tg)), g2, (math.cos(tg), math.sin(tg)), 0.33, 0.33, n=8)
        way = seam.join([c1, c2, c3])
        rna, ph2 = [], rng.random() * 6.28
        for i in range(int(way["len"] / THREAD_STEP) + 1):
            sg = min(way["len"], i * THREAD_STEP)
            x, y, fx, fy = way["at"](sg)
            wob = 3.2 * math.sin(sg / 6.5 + ph2) * min(1.0, sg / 14.0) * max(0.0, min(1.0, (c1["len"] - sg) / 14.0))
            rna.append((x - fy * wob, y + fx * wob))
        spl = {"key": "SPL", "ox": cs[0], "oy": cs[1], "et": r1.UP[0], "er": r1.UP[1], "s": s_s, "tone": 0.84,
               "rot": r1.rot_random(random.Random(SEED + 41)), "r_item": 0.5 * MC["SPL"]["size_A"] * s_s, "tier": "sec"}
    _FIB.update(slots=slots, nuc=nuc, links=links, n_nuc=len(nuc), s=s, length=length, step=step, k_pol=k_pol,
                bp_total=len(nuc) * nbp + sum(L["n"] for L in links), link_bp=link_bp, link_bp_pol=Lp["n"],
                bp_turn=(min(turns), max(turns)), pp=[(min(d), max(d)) for d in pp], n_p=[len(c) for c in chains],
                pol=pol, rna=rna, rna_res=rna_res, spl=spl, foot=foot, at=at, disc_px=MC["NUC"]["measured"]["disc_diameter_A"] * s, seam=sm, base=base,
                hero=k_hero,
                item={"ox": oc.CX, "oy": oc.CY, "et": r1.UP[0], "er": r1.UP[1], "s": 1.0, "rot": None, "tone": 1.0, "r_item": 1e9})
    return _FIB


def view_point(key):
    """Yakın plan için öğe olmayan görüş noktaları (tuval birimi)."""
    FB = fiber()
    if key == "POL2":
        return FB["pol"]["ox"], FB["pol"]["oy"]
    if key == "COPIES":
        return oc.pol(oc.mid(K_RING) + 20.0, 216.0)
    return oc.pol(lap_r(VIEW_DEG), VIEW_DEG)


# ------------------------------------------------------------------ yerleşim
def sites(key, rot, crop=None):
    """Yerleşim için makinenin kapladığı noktalar: ([(x, y)] Å, nokta yarıçapı Å)."""
    M = machines()[key]
    L = M["lod"][min(len(M["lod"]) - 1, 2)]
    pts = [p[:2] for p in _turn(L["beads"], rot or r2.IDENT, crop)]
    return pts, 0.62 * L["d"]


def outline(pts, bins=72):
    cx, cy = sum(p[0] for p in pts) / len(pts), sum(p[1] for p in pts) / len(pts)
    far = {}
    for (x, y) in pts:
        b = int(math.atan2(y - cy, x - cx) / (2.0 * math.pi) * bins) % bins
        d = (x - cx) ** 2 + (y - cy) ** 2
        if b not in far or d > far[b][0]:
            far[b] = (d, (x, y))
    return [p for _d, p in far.values()]


def base_scale(key, tier, ext_y):
    M = machines()[key]
    s = oc.draw_size(M["size_A"] * 1e-10, K_RING) / M["size_A"]
    s = min(s, H_MAX / max(1e-6, ext_y))
    return s * (DIM_SCALE if tier == "dim" else 1.0)


def fit_item(pts, rho_A, a, s0, zones, taken):
    """Öğenin ölçeği ve merkez yarıçapı. Engeller: bandın kenarları, grid yazıları ve lif. Öğe koyun ekseninde durur;
    en dar boşluğu en geniş yapan yarıçap seçilir; sığmıyorsa sığan en büyük ölçek ikiye bölerek bulunur."""
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    near = [z for z in zones if r1._ang_overlap(a - 34.0, a + 34.0, z["a"][0], z["a"][1])]
    rp = lap_r(a)
    lo_rc, hi_rc = (rp, r_out - EDGE) if rp < oc.mid(K_RING) else (r_in + EDGE, rp)
    et, er = r1.frame(a)

    def best_at(s):
        rho = rho_A * s
        best, rc = (-1e9, lo_rc), lo_rc
        while rc <= hi_rc:
            ox, oy = oc.pol(rc, a)
            slack = 1e9
            for x, y in pts:
                X, Y = ox + x * s * et[0] + y * s * er[0], oy + x * s * et[1] + y * s * er[1]
                r, th = oc.to_polar(X, Y)
                slack = min(slack, r - rho - (r_in + EDGE), (r_out - EDGE) - (r + rho))
                if slack < best[0]:
                    break
                for (px, py, pr, _t) in taken.near(X, Y, rho + LAP_GAP + 32.0):
                    slack = min(slack, math.hypot(X - px, Y - py) - pr - rho - LAP_GAP)
                for z in near:
                    if z["r"][0] - rho - ZGAP - 1.0 < r < z["r"][1] + rho + ZGAP + 1.0:
                        slack = min(slack, r1.zone_gap(z, r, th) - rho - ZGAP)
                if slack < best[0]:
                    break
            if slack > best[0]:
                best = (slack, rc)
            rc += 1.5
        return best

    b = best_at(s0)
    if b[0] >= 0.0:
        return s0, b[1], b[0]
    lo, hi = 0.25 * s0, s0
    for _ in range(8):
        mid = 0.5 * (lo + hi)
        if best_at(mid)[0] >= 0.0:
            lo = mid
        else:
            hi = mid
    b = best_at(lo)
    return lo, b[1], b[0]


def fade(rr):
    """Arka planın yoğunluk ve ölçek çarpanı: iç sınırın gerisinden belirir, dış sınırı aşarak söner."""
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    if rr < r_in + FADE_IN:
        d = max(0.0, min(1.0, (rr - (r_in - BLEED_IN)) / (FADE_IN + BLEED_IN)))
        return d * d * (3.0 - 2.0 * d), 1.0
    if rr > r_out - 8.0:
        d = max(0.0, min(1.0, (r_out + BLEED_OUT - rr) / (BLEED_OUT + 8.0)))
        return d * d * (3.0 - 2.0 * d), 0.45 + 0.55 * d
    return 1.0, 1.0


def _labels(gz, taken):
    """Etiketler öğeler yerleştikten sonra konur ve hiçbir öğeyi küçültmez (yazılar silinecek). Dış koydaki öğenin
    etiketi dış kenarda, iç koydakinin iç kenarda; koy boyunca yazıya ve içeriğe binmeyen en yakın yer aranır.
    Yer yoksa etiket kendi öğesinin üstüne biner (forced); başka bir yazının üstüne hiçbir zaman konmaz."""
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    cap = grid.CAP * F_ITEM
    bands = {"outer": (r_out - ITEM_GAP - cap, r_out - ITEM_GAP), "inner": (r_in + ITEM_GAP, r_in + ITEM_GAP + cap)}
    T, plan, forced, zones = grid.Texts(), [], [], list(gz)

    def blocked(band, lo, hi, pad_px):
        r_mid = 0.5 * (band[0] + band[1])
        pad = math.degrees(pad_px / r_mid)
        for z in zones:
            if (z["r"][0] < band[1] + ZGAP and band[0] - ZGAP < z["r"][1]
                    and r1._ang_overlap(lo - pad, hi + pad, z["a"][0], z["a"][1])):
                return "yazı"
        m = max(3, int((hi - lo) * math.radians(r_mid) / 5.0))
        for k in range(m + 1):
            x, y = oc.pol(r_mid, lo + (hi - lo) * k / m)
            for (px, py, pr, tag) in taken.near(x, y, 0.5 * cap + pad_px + 32.0):
                if math.hypot(x - px, y - py) < pr + 0.5 * cap + 0.5 * pad_px:
                    return tag or "içerik"
        return None

    def put(key, text, side, band, upper, lo, span):
        r_base = band[0] if upper else band[1]
        T.arc(f"r3-{key}", text, r_base, lo if upper else lo + span, "start", F_ITEM, oc.INK, mono=True,
              spacing=ITEM_SPACING, opacity=ITEM_OPACITY, inward=not upper)
        zones.append({"key": f"r3-{key}", "r": band, "a": (lo, lo + span), "text": text})
        plan.append({"key": key, "text": text, "side": side, "upper": upper, "r_base": r_base, "band": band, "lo": lo, "span": span})

    scan = sorted((k * 0.5 for k in range(-56, 57)), key=abs)
    for n_item, (key, texts, a) in enumerate([(m[0], m[1], m[2]) for m in MAIN] + [LAP_LABEL]):
        side = "outer" if lap_r(a) < oc.mid(K_RING) else "inner"
        band = bands[side]
        upper = 180.0 < a < 360.0
        r_base = band[0] if upper else band[1]
        tried, done = [], False
        for pad_px in (LABEL_PAD, 0.5 * LABEL_PAD):
            for text in texts:
                span = math.degrees(grid.text_len(text, F_ITEM, ITEM_SPACING, mono=True) / r_base)
                cands = [a + o - span / 2.0 for o in scan]
                if n_item == 0:                             # kanonik öğe: omurga çentiğinin sağ köşesi önce denenir
                    cands.insert(0, a + math.degrees(math.asin(grid.LABEL_X / r_base)))
                for lo in cands:
                    hit = blocked(band, lo, lo + span, pad_px)
                    if hit is None:
                        put(key, text, side, band, upper, lo, span)
                        done = True
                        break
                    tried.append((text, span, lo, hit))
                if done:
                    break
            if done:
                break
        if not done:
            pick = next((t for t in tried if t[3] == key), None) or next((t for t in tried if t[3] != "yazı"), None)
            if pick:
                put(key, pick[0], side, band, upper, pick[2], pick[1])
            forced.append(key)
    return T, plan, forced


_LAYOUT = {}


def layout():
    """Bütün yerleşim: lif, ön plan, yazılar, orta plan, arka plan, pus. Bir kez hesaplanır."""
    if _LAYOUT:
        return _LAYOUT
    MC, FB = machines(), fiber()
    rng = random.Random(SEED)
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    gz = [z for z in grid.label_zones() if z["r"][0] < r_out and z["r"][1] > r_in]
    items, taken, moat = [], r1._Hash(24.0), r1._Hash(24.0)
    for (x, y, r) in FB["foot"]:
        taken.add(x, y, r, "LAP")
        moat.add(x, y, r + 2.0, "LAP")

    def footprint(pts, ox, oy, et, er, s, tag, rad, moat_r):
        for (x, y) in pts[::max(1, len(pts) // 500)]:
            X, Y = ox + x * s * et[0] + y * s * er[0], oy + x * s * et[1] + y * s * er[1]
            taken.add(X, Y, rad, tag)
            moat.add(X, Y, moat_r, tag)

    # --- ön plan: dokuz öğe koyların ekseninde
    fit = {}
    for key, _texts, a, tier, tilt in MAIN:
        rot = view_rot(key, tilt)
        pts, rho = sites(key, rot)
        ext_y = max(p[1] for p in pts) - min(p[1] for p in pts) + 2.0 * rho
        fit[key] = [rot, pts, rho, *fit_item(outline(pts), rho, a, base_scale(key, tier, ext_y), gz, taken)]
    mains = sorted((m for m in MAIN if m[3] == "main"), key=lambda m: -MC[m[0]]["size_A"])
    for big, small in zip(mains, mains[1:]):                 # boy sırası (OWL_SPEC §6.1)
        cap = MC[big[0]]["size_A"] * fit[big[0]][3]
        if MC[small[0]]["size_A"] * fit[small[0]][3] > cap:
            rot, pts, rho = fit[small[0]][:3]
            fit[small[0]] = [rot, pts, rho, *fit_item(outline(pts), rho, small[2], cap / MC[small[0]]["size_A"], gz, taken)]
    for key, _texts, a, tier, _tilt in MAIN:
        rot, pts, rho, s, rc, slack = fit[key]
        et, er = r1.frame(a)
        ox, oy = oc.pol(rc, a)
        footprint(pts, ox, oy, et, er, s, key, rho * s, (rho + 4.0) * s)
        items.append({"tier": tier, "key": key, "ox": ox, "oy": oy, "et": et, "er": er, "s": s, "rot": rot, "a": a, "rc": rc,
                      "slack": slack, "tone": DIM_TONE if tier == "dim" else 1.0, "r_item": 0.5 * MC[key]["size_A"] * s})

    threads, ions = [], []                                   # (ribozomun iplikleri ve kanalın iyonları R4'e gitti)

    T, plan, forced = _labels(gz, taken)
    zones = gz + T.zones

    # --- orta plan: küçük kopyalar boşluklara; adetler kütle payından
    ref = {it["key"]: it["s"] / (DIM_SCALE if it["tier"] == "dim" else 1.0) for it in items}
    want = r2.weighted_counts(SEC_SHARE, SEC_WEIGHTED_N)
    todo = sorted((k for k, n in want for _ in range(n)), key=lambda k: -MC[k]["size_A"] * ref[k])
    n_sec, shrunk = 0, 0
    for key in todo:
        u = rng.random()
        tone = SEC_TONE[0] + (SEC_TONE[1] - SEC_TONE[0]) * u
        crop = rng.uniform(*SEC_CROP[key]) * 0.5 if key in SEC_CROP else None
        placed = False
        for n_shrink, shrink in enumerate(SEC_SHRINK):
            s = ref[key] * (SEC_SCALE[0] + (SEC_SCALE[1] - SEC_SCALE[0]) * u) * shrink
            shapes = []
            for _ in range(SEC_ROTS):
                rot = r1._matmul(rot_zd(rng.uniform(0.0, 360.0)), r1._matmul(rot_x(rng.uniform(-30.0, 30.0)), rot_y(rng.uniform(-35.0, 35.0)))) \
                    if key in SEC_CROP else r1.rot_random(rng)
                pts, rho = sites(key, rot, crop)
                shapes.append((rot, pts, rho, max(math.hypot(x, y) for x, y in pts) * s, pts[::max(1, len(pts) // 90)]))
            for n_try in range(SEC_TRIES):
                rot, pts, rho, r_box, thin = shapes[n_try % len(shapes)]
                rad = rho * s
                lo_r, hi_r = r_in + EDGE + rad, r_out - EDGE - rad
                rr = math.sqrt(rng.random() * (hi_r ** 2 - lo_r ** 2) + lo_r ** 2)
                x, y = oc.pol(rr, rng.random() * 360.0)
                if abs(x - oc.CX) < SPINE_CLEAR + r_box and y < oc.CY:
                    continue
                if taken.hit(x, y, rad + SEC_GAP, rad + SEC_GAP + 34.0):
                    continue
                xy = [(x + px * s, y - py * s) for (px, py) in thin]
                if any(not (lo_r <= math.hypot(X - oc.CX, Y - oc.CY) <= hi_r) for (X, Y) in xy):
                    continue
                if any(r1.in_zone(zones, X, Y, rad + ZGAP) for (X, Y) in xy):
                    continue
                if any(taken.hit(X, Y, rad + SEC_GAP, rad + SEC_GAP + 34.0) for (X, Y) in xy):
                    continue
                n_sec += 1
                shrunk += 1 if n_shrink else 0
                footprint(pts, x, y, r1.UP[0], r1.UP[1], s, key, rad, rad + 4.0 * s)
                items.append({"tier": "sec", "key": key, "ox": x, "oy": y, "et": r1.UP[0], "er": r1.UP[1], "s": s, "rot": rot,
                              "tone": tone, "r_item": 0.5 * MC[key]["size_A"] * s, "crop": crop})
                placed = True
                break
            if placed:
                break

    # --- arka plan: R2'nin proteinleri kendi boylarında, odak dışı lekeler, pus
    amb = r1._Hash(40.0)
    lo_r, hi_r = r_in - BLEED_IN, r_out + BLEED_OUT

    def place(radius, tries):
        for _ in range(tries):
            rr = math.sqrt(rng.random() * (hi_r ** 2 - lo_r ** 2) + lo_r ** 2)
            dens, shrink = fade(rr)
            if rng.random() > dens:
                continue
            x, y = oc.pol(rr, rng.random() * 360.0)
            if abs(x - oc.CX) < SPINE_CLEAR and y < oc.CY:
                continue
            rad = radius * shrink
            if amb.hit(x, y, rad, rad + 26.0) or moat.hit(x, y, rad * 0.8, rad + 60.0):
                continue
            amb.add(x, y, rad)
            return x, y, shrink
        return None

    keys_f, w_f = [k for k, _w in AMB_FOLD], [w for _k, w in AMB_FOLD]
    crowd, amb_keys = [], {}
    for _ in range(CROWD_N):
        rad0 = rng.uniform(*CROWD_R)
        got = place(rad0 * 0.72, 40)
        if not got:
            continue
        x, y, shrink = got
        rad = rad0 * shrink
        th = rng.random() * 2.0 * math.pi
        ell = rng.uniform(0.25, 0.75) * rad
        parts = [(0.0, 0.0, rad, 1.0), (math.cos(th) * ell, math.sin(th) * ell, rad * rng.uniform(0.55, 0.80), 0.85)]
        crowd.append({"x": x, "y": y, "parts": parts, "col": BODY[rng.choices([k for k, _w in SEC_SHARE], [w for _k, w in SEC_SHARE])[0]],
                      "op": rng.uniform(*CROWD_OP) * (0.55 + 0.45 * shrink),
                      "glint": [(rng.gauss(0.0, 0.45) * rad, rng.gauss(0.0, 0.45) * rad, rng.random()) for _g in range(rng.randint(2, 4))]})
    for _ in range(AMB_FOLD_N):
        key = rng.choices(keys_f, w_f)[0]
        s0 = rng.uniform(*AMB_FOLD_SCALE)
        size = r2.folds()[key]["size_A"]
        got = place(0.5 * size * s0 * 0.85, 60)
        if not got:
            continue
        x, y, shrink = got
        items.append({"tier": "amb", "key": key, "ox": x, "oy": y, "et": r1.UP[0], "er": r1.UP[1], "s": s0 * shrink,
                      "rot": r1.rot_random(rng), "tone": rng.uniform(*AMB_TONE) + 0.10, "r_item": 0.5 * size * s0 * shrink})
        amb_keys[key] = amb_keys.get(key, 0) + 1
    haze, guard = [], 0
    while len(haze) < HAZE_N and guard < HAZE_N * 30:
        guard += 1
        rr = math.sqrt(rng.random() * (hi_r ** 2 - lo_r ** 2) + lo_r ** 2)
        dens, shrink = fade(rr)
        if rng.random() > dens:
            continue
        x, y = oc.pol(rr, rng.random() * 360.0)
        if (abs(x - oc.CX) < SPINE_CLEAR - 4.0 and y < oc.CY) or moat.hit(x, y, 0.0, 60.0):
            continue
        haze.append((x, y, rng.uniform(*HAZE_R) * (0.7 + 0.3 * shrink), "H" if rng.random() < 0.2 else "O",
                     rng.uniform(*HAZE_V), rng.uniform(*HAZE_OP)))

    sec_keys = {}
    for it in items:
        if it["tier"] == "sec":
            sec_keys[it["key"]] = sec_keys.get(it["key"], 0) + 1
    _LAYOUT.update(T=T, plan=plan, forced=forced, zones=zones, items=items, threads=threads, ions=ions, crowd=crowd, haze=haze,
                   n_sec=n_sec, sec_keys=sec_keys, sec_want=dict(want), sec_shrunk=shrunk, amb_keys=amb_keys,
                   n_amb=sum(1 for it in items if it["tier"] == "amb") + len(crowd), fiber=FB)

    # --- dikiş (owl_seam): halkalar arası ipliklerin yolu. Yerleşim yukarıda dikişsiz hâliyle kurulur (düzen
    # ve rastgele dizi aynı kalır); sonra yalnız yola düşen küçük kopyalar başka bir boşluğa taşınır, yoldaki arka
    # plan öğeleri çıkarılır.
    discs = seam.corridor("S2") + seam.corridor("S3") + seam.corridor("RNA3")
    srng = random.Random(SEED + 23)
    moved, dropped = [], []
    sm = FB["seam"] or {"hidden": (), "links": ()}
    void = [(oc.CX + FB["slots"][k]["c"][0], oc.CY - FB["slots"][k]["c"][1], 58.0 * FB["s"]) for k in sm["hidden"]]
    open_ = {(round(x, 2), round(y, 2)) for (x, y, _r) in void}           # çizilmeyen lif parçasının ayrılmış yeri: artık boş
    for i in sm["links"]:
        open_ |= {(round(oc.CX + p[0], 2), round(oc.CY - p[1], 2)) for p in FB["links"][i]["axis"][::4]}

    def busy(x, y, rad):
        """taken.hit gibi; yalnız dikişte çizilmeyen lif parçasının yeri dolu sayılmaz."""
        for (px, py, pr, tag) in taken.near(x, y, rad + 34.0):
            if math.hypot(x - px, y - py) < rad + pr and not (tag == "LAP" and (round(px, 2), round(py, 2)) in open_):
                return True
        return False

    cand = []                                                # aday yerler: bant içinde rastgele noktalar (kendi dizisiyle)
    for _ in range(9000):
        rr = math.sqrt(srng.random() * ((r_out - EDGE) ** 2 - (r_in + EDGE) ** 2) + (r_in + EDGE) ** 2)
        cand.append(oc.pol(rr, srng.random() * 360.0))
    for it in [i for i in items if i["tier"] == "sec" and seam.hit(i["ox"], i["oy"], i["r_item"], discs)]:
        key = it["key"]
        pts, rho = sites(key, it["rot"], it.get("crop"))
        thin = pts[::max(1, len(pts) // 90)]
        order = sorted(cand, key=lambda q: math.hypot(q[0] - it["ox"], q[1] - it["oy"]))           # en yakın uygun boşluk
        spot = None
        for shrink in SEC_SHRINK:                           # yer bulamayan kopya küçülerek yeniden dener
            s = it["s"] * shrink
            rad, r_box = rho * s, max(math.hypot(x, y) for x, y in pts) * s
            lo2, hi2 = r_in + EDGE + rad, r_out - EDGE - rad
            for (x, y) in order:
                if abs(x - oc.CX) < SPINE_CLEAR + r_box and y < oc.CY:
                    continue
                if seam.hit(x, y, r_box + 4.0, discs) or busy(x, y, rad + SEC_GAP):
                    continue
                xy = [(x + px * s, y - py * s) for (px, py) in thin]
                if any(not (lo2 <= math.hypot(X - oc.CX, Y - oc.CY) <= hi2) for (X, Y) in xy):
                    continue
                if any(r1.in_zone(zones, X, Y, rad + r2.SEAM_LABEL_GAP) for (X, Y) in xy):  # bir yazının dibine de oturmaz (yanlış etiket gibi durmasın)
                    continue
                if any(busy(X, Y, rad + SEC_GAP) for (X, Y) in xy):
                    continue
                spot = (x, y)
                break
            if spot:
                break
        if spot is None:
            dropped.append(key)
            items.remove(it)
            continue
        moved.append({"key": key, "from": (it["ox"], it["oy"]), "to": spot, "shrink": shrink})
        if shrink != 1.0:
            it["s"], it["r_item"] = s, it["r_item"] * shrink
            _LAYOUT["sec_shrunk"] += 1
        it["ox"], it["oy"] = spot
        footprint(pts, spot[0], spot[1], r1.UP[0], r1.UP[1], s, key, rad, rad + 4.0 * s)
        discs.append((spot[0], spot[1], r_box))
    gone = seam.sweep(_LAYOUT, discs, sec=False, n_amb_lists=("crowd",))
    # çizilmeyen lif parçasının yeri arka plansız kalmıştı (yerleşim orayı dolu saymıştı): halkanın pus yoğunluğuyla dolar
    n_fill = 0
    if void:
        dens = len(haze) / (0.45 * math.pi * ((r_out + BLEED_OUT) ** 2 - (r_in - BLEED_IN) ** 2))
        bx0, bx1 = min(x - r for x, y, r in void) - 4.0, max(x + r for x, y, r in void) + 4.0
        by0, by1 = min(y - r for x, y, r in void) - 4.0, max(y + r for x, y, r in void) + 4.0
        for _ in range(int(dens * (bx1 - bx0) * (by1 - by0))):
            x, y = srng.uniform(bx0, bx1), srng.uniform(by0, by1)
            if not seam.hit(x, y, 4.0, void) or seam.hit(x, y, 0.0, discs) or busy(x, y, 1.0):
                continue
            haze.append((x, y, srng.uniform(*HAZE_R), "H" if srng.random() < 0.2 else "O", srng.uniform(*HAZE_V), srng.uniform(*HAZE_OP)))
            n_fill += 1
        for _ in range(int(0.13 * dens * (bx1 - bx0) * (by1 - by0))):          # birkaç odak dışı leke
            x, y = srng.uniform(bx0, bx1), srng.uniform(by0, by1)
            rad = srng.uniform(*CROWD_R)
            if not seam.hit(x, y, 0.0, void) or seam.hit(x, y, 0.7 * rad, discs) or busy(x, y, 0.7 * rad):
                continue
            th = srng.random() * 2.0 * math.pi
            ell = srng.uniform(0.25, 0.75) * rad
            crowd.append({"x": x, "y": y, "parts": [(0.0, 0.0, rad, 1.0), (math.cos(th) * ell, math.sin(th) * ell, rad * srng.uniform(0.55, 0.80), 0.85)],
                          "col": BODY[srng.choices([k for k, _w in SEC_SHARE], [w for _k, w in SEC_SHARE])[0]], "op": srng.uniform(*CROWD_OP),
                          "glint": [(srng.gauss(0.0, 0.45) * rad, srng.gauss(0.0, 0.45) * rad, srng.random()) for _g in range(srng.randint(2, 4))]})
        _LAYOUT["n_amb"] = sum(1 for it in items if it["tier"] == "amb") + len(crowd)
    gone["fill"] = n_fill
    if FB["spl"]:                                           # ipliğin üzerindeki küçük spliceosom da bir küçük kopyadır
        _LAYOUT["n_sec"] += 1
        _LAYOUT["sec_keys"]["SPL"] = _LAYOUT["sec_keys"].get("SPL", 0) + 1
    _LAYOUT["seam"] = {"moved": moved, "dropped": dropped, "swept": gone}
    return _LAYOUT


def label_zones():
    return layout()["T"].zones


# ------------------------------------------------------------------ çizim
_BUILT = {}


def _build():
    if _BUILT:
        return _BUILT
    L = layout()
    FB = L["fiber"]
    Q = ostyle.of(K_RING)                                    # çizim hâli: A'da bütün çarpanlar 1
    rng = random.Random(SEED + 7)
    stats = {"main": 0, "dim": 0, "sec": 0, "amb": 0, "blob": 0, "lap": 0}
    per_item = {}
    ostyle.DRAWN[(K_RING, "adsiz")] = len(L["crowd"]) if Q["crowd"] else 0
    cv_amb, cv_sec = r2.Canvas(), r2.Canvas()
    oc.Stipple.count(K_RING, "start")
    oc.Stipple.count(K_RING, "su")
    for (x, y, r, el, v, op) in L["haze"]:
        cv_amb.st.add(x, y, r, r1.shade(el, v, 0.62), op * Q["haze"])
    oc.Stipple.count(K_RING, "diger")
    for c in (L["crowd"] if Q["crowd"] else ()):            # adsız lekeler: B ve C'de çizilmez
        gid = _glow_fill(c["col"])
        for (dx, dy, rad, k) in c["parts"]:
            cv_amb.glow.append(f'<circle cx="{c["x"] + dx:.1f}" cy="{c["y"] + dy:.1f}" r="{rad * 1.35:.1f}" '
                               f'fill="url(#{gid})" opacity="{c["op"] * k:.3f}"/>')
        for (dx, dy, v) in c["glint"]:
            cv_amb.st.add(c["x"] + dx, c["y"] + dy, 0.55 + 0.35 * v, r2.shade(c["col"], 0.55 + 0.35 * v, 0.9), 0.35 + 0.35 * v)
        stats["amb"] += len(c["parts"]) + len(c["glint"])

    groups = []
    # --- kromatin lifi: her nükleozom, ardından gelen bağlayıcıyla birlikte tek derinlik tamponunda
    cv = r2.Canvas()
    it0, cols, d_px = FB["item"], COL["NUC"], 12.3 * FB["s"]
    r_p = P_BEAD * FB["s"]
    frng = random.Random(SEED + 11)
    n_dna = n_hist = 0
    sm = FB["seam"] or {"hidden": (), "links": ()}
    hero_cv, hero_n = None, 0
    for i, k in enumerate(FB["nuc"]):
        S, Lk = FB["slots"][k], FB["links"][i]
        fa, fb = S["s"] / FB["s"], FB["slots"][FB["links"][i]["b"]]["s"] / FB["s"]      # bu nükleozomun ve sonrakinin ölçek katı (çoğunda 1)
        fa, fb = min(fa, HERO_BEAD_MAX), min(fb, HERO_BEAD_MAX)     # bağlayıcının noktaları öne çıkanın yanında ölçülü büyür
        if i in sm["links"]:                                # dikiş (owl_seam): gizli iki nükleozomun arasındaki bağlayıcı
            Lk = {"g1": [], "g2": [], "axis": []}
        if k in sm["hidden"]:                               # dikiş: nükleozom çizilmez; ardından gelen bağlayıcı çizilebilir
            if not Lk["axis"]:
                continue
            S = {"hist": [], "p1": [], "p2": [], "bpc": [], "soft": []}
        hero = k == FB["hero"]
        if hero:                                            # öne çıkan: gövdesi ayrı ve en üstte çizilir (aşağıda); burada yalnız bağlayıcısı
            hero_cv = r2.Canvas()
            hero_n = draw_hero(hero_cv, S, random.Random(SEED + 13))
        P = [] if hero else list(S["hist"])
        idx = 0
        for (pp, cc, gen, par) in ((S["p1"], S["bpc"], Lk["g1"], 0), (S["p2"], S["bpc"], Lk["g2"], 1)):
            for j, p in enumerate(pp):
                if p is None:
                    continue
                idx += 1
                if idx % 2 == par and not hero:
                    P.append(p + (r_p * fa, "d", _unit(_sub(p, cc[j])), 1.0))
            for jg, (p, rad) in enumerate(gen):
                idx += 1
                if idx % 2 == par:
                    P.append(p + (r_p * (fa + (fb - fa) * (jg + 1) / (len(gen) + 1)), "d", rad, 1.0))
        rope = [q + (ROPE_R * FB["s"] * fa, "d", (-0.30, 0.45, 0.84), 1.0) for q in S["bpc"][::ROPE_EVERY]] + \
               [q + (ROPE_R * FB["s"] * (fa + (fb - fa) * (jq + 0.5) / max(1, len(Lk["axis"][::ROPE_EVERY]))), "d", (-0.30, 0.45, 0.84), 1.0)
                for jq, q in enumerate(Lk["axis"][::ROPE_EVERY])]
        if hero:                                            # öne çıkanın gövdesinin yumuşak lekeleri daha soluk (ayrıntıyı örtmesin): uzaktan dolu, yakından ayrıntılı
            n_body = len(S["bpc"][::ROPE_EVERY])
            soft(cv, S["soft"] + rope[:n_body], it0, "main", cols, BODY["NUC"], k_blob=HERO_SOFT, k_glow=HERO_SOFT, cls_k={"h": 1.0})
            rope = rope[n_body:]
        soft(cv, ([] if hero else S["soft"]) + rope, it0, "main", cols, BODY["NUC"], cls_k={"h": Q["fsoft"]})
        n = paint(cv, P, it0, frng, "main", cols, d_px * fa, cls_k={"h": Q["hist"]})      # histon R2'de görüldü: B ve C'de sönük
        n_hist += sum(1 for p in P if p[4] == "h")
        n_dna += n
    for kk in range(int(FB["length"] / 14.0)):
        gx, gy, _tx, _ty, ga = FB["at"](kk * 14.0)
        if FB["seam"] and seam.in_gap(ga, seam.R3_GAP):
            continue
        cv.glow.append(f'<circle cx="{oc.CX + gx:.1f}" cy="{oc.CY - gy:.1f}" r="27.0" fill="url(#{_glow_fill(DNA_COL)})" '
                       f'opacity="{0.085 * Q["fglow"]:.3f}"/>')
    stats["lap"] = n_dna + hero_n
    stats["blob"] += cv.n_blob
    per_item["LAP"] = n_dna + hero_n + cv.n_blob
    groups.append("\n".join(['<g id="R3-CHROMATIN">', *cv.glow, *cv.blob, cv.st.svg(),
                             *((*hero_cv.glow, hero_cv.st.svg()) if hero_cv else ()), "</g>"]))
    # --- RNA polimeraz II ve mRNA ipliği
    cv = r2.Canvas()
    c = draw_mach(cv, "POL2", FB["pol"], rng, "main", skip="dq", q=Q["main"])
    T = ostyle.thread()                                     # RNA ipliği B ve C'de belirginleşir (A'da çarpanlar 1)
    n = c["dot"] + thread(cv, FB["rna"], RNA_COL, rng, dot=0.95 * T["rna_dot"], fade=0.0 if FB["spl"] else POL_RNA_FADE,
                          glow=0.16 * T["rna_glow"], glow_r=5.0 * T["rna_glow_r"])
    if FB["spl"]:                                           # ipliğin üzerindeki küçük spliceosom: ipliği örter (iplik içinden geçer)
        cs_ = draw_mach(cv, "SPL", FB["spl"], rng, "sec", q=Q["sec"])
        n += cs_["dot"]
        c["blob"] += cs_["blob"]
    stats["main"] += n
    stats["blob"] += c["blob"]
    per_item["POL2"] = n + c["blob"]
    groups.append("\n".join(['<g id="R3-POL2">', *cv.glow, *cv.sil, *cv.blob, cv.st.svg(), "</g>"]))

    for it in L["items"]:
        tier, key = it["tier"], it["key"]
        front = tier in ("main", "dim")
        cv = r2.Canvas() if front else (cv_sec if tier == "sec" else cv_amb)
        q = Q["main" if front else tier]
        if tier == "amb":                                   # R2'nin bir proteini: birkaç noktalık tanecik (daha önce görüldü)
            B = _turn(fold_beads(key), it["rot"])
            if q["glow"] > 0.0:
                cv.glow.append(f'<circle cx="{it["ox"]:.1f}" cy="{it["oy"]:.1f}" r="{max(3.0, it["r_item"] * 1.25):.1f}" '
                               f'fill="url(#{_glow_fill(r2.BODY[key])})" opacity="{0.20 * it["tone"] * q["glow"]:.3f}"/>')
            if q["sil"]:
                bead_silhouette(cv, B, it, {"p": r2.BODY[key]}, r2.BODY[key], q["sil"])
            n, blob = paint(cv, B, it, rng, "amb", {"p": r2.BODY[key]}, 12.3, k_op=q["dot"], k_val=q["val"]) + 1, 0
        else:
            c = draw_mach(cv, key, it, rng, tier, crop=it.get("crop"), q=q)
            n, blob = c["dot"], c["blob"]
        stats[tier] += n
        stats["blob"] += blob
        if front:
            per_item[key] = n + blob
            groups.append("\n".join([f'<g id="R3-{key}">', *cv.glow, *cv.sil, *cv.blob, cv.st.svg(), *cv.lig, "</g>"]))
    oc.Stipple.count(K_RING)
    _BUILT.update(L=L, groups=groups, cv_amb=cv_amb, cv_sec=cv_sec, stats=stats, per_item=per_item, n_hist=n_hist, hero_n=hero_n)
    return _BUILT


def grad_defs():
    out = []
    for (base, lvl) in sorted(_GRADS):
        c = r2.shade(base, lvl / (BLOB_LEVELS - 1.0), 1.0)
        out.append(f'<radialGradient id="r3b-{base[1:]}-{lvl}" cx="50%" cy="50%" r="50%">'
                   f'<stop offset="0%" stop-color="{c}" stop-opacity="1"/>'
                   f'<stop offset="{BLOB_MID[0] * 100:.0f}%" stop-color="{c}" stop-opacity="{BLOB_MID[1]}"/>'
                   f'<stop offset="100%" stop-color="{c}" stop-opacity="0"/></radialGradient>')
    for (base, strong) in sorted(_GLOWS):
        a = (0.95, 0.40) if strong else (0.85, 0.36)
        out.append(f'<radialGradient id="r3g-{base[1:]}{"s" if strong else ""}" cx="50%" cy="50%" r="50%">'
                   f'<stop offset="0%" stop-color="{r2.shade(base, 0.74, 1.0)}" stop-opacity="{a[0]}"/>'
                   f'<stop offset="50%" stop-color="{r2.shade(base, 0.50, 1.0)}" stop-opacity="{a[1]}"/>'
                   f'<stop offset="100%" stop-color="{r2.shade(base, 0.30, 1.0)}" stop-opacity="0"/></radialGradient>')
    return out


def defs():
    B = _build()
    return "\n".join(grad_defs() + B["L"]["T"].defs)


def build(info=None, text=True):
    """R3 katmanının SVG parçası. text=False: etiketler yazılmaz (içerik aynı kalır)."""
    B = _build()
    L, stats, cv_amb, cv_sec = B["L"], B["stats"], B["cv_amb"], B["cv_sec"]
    T, FB = L["T"], L["fiber"]
    if info is not None:
        info.update(dots=sum(stats.values()) + len(L["haze"]), tiers=dict(stats, haze=len(L["haze"])), per_item=B["per_item"],
                    n_sec=L["n_sec"], n_amb=L["n_amb"], sec_keys=L["sec_keys"], sec_want=L["sec_want"], sec_shrunk=L["sec_shrunk"],
                    amb_keys=L["amb_keys"], forced=L["forced"],
                    items=[{k: it[k] for k in ("key", "tier", "a", "rc", "s", "slack")} for it in L["items"] if it["tier"] in ("main", "dim")],
                    fiber=dict({k: FB[k] for k in ("n_nuc", "s", "length", "bp_total", "link_bp", "link_bp_pol", "bp_turn", "pp", "n_p", "disc_px")},
                               seam=({"deg": FB["seam"]["deg"], "hidden": len(FB["seam"]["hidden"])} if FB["seam"] else None),
                               hero=hero_facts(L, B)))
    return "\n".join([
        '<g id="R3">',
        '<g id="R3-ambient">', *cv_amb.glow, *cv_amb.sil, *cv_amb.blob, cv_amb.st.svg(), "</g>",
        '<g id="R3-secondary">', *cv_sec.glow, *cv_sec.sil, *cv_sec.blob, cv_sec.st.svg(), *cv_sec.lig, "</g>",
        *B["groups"],
        *(['<g id="R3-labels">', '<g id="R3-label-halo">', *T.halo, "</g>", *T.ink, "</g>"] if text else []),
        "</g>",
    ])


def reset():
    """Hesaplanmış her şeyi sıfırla (ayar değiştirip yeniden kurmak için)."""
    for cache in (_LAYOUT, _BUILT, _FIB, _GRADS, _GLOWS):
        cache.clear()
