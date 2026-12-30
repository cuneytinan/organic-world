# -*- coding: utf-8 -*-
"""
owl_r5.py — R5 · ORGANEL  (1–10 µm): bütün hücre, çekirdeğin içindeki bir karbondan bakınca

Tez: zarlar hücreyi odalara böler; odalar arasında yük keseciklerle, mikrotübül yolları üzerinde taşınır. İçeriden
dışarı salgı (ER → Golgi → kesecik → hücre zarı), dışarıdan içeri alım (zardaki çukur → endozom → lizozom). Ok yok: iki
yol da sentrozomdan çıkan birer mikrotübülün üstüne dizilir.

Okuma (R4'teki okuma sürer): poster, çekirdeğin içindeki bir karbondan dışa uzaklaşır. R5'te üç bölge vardır.
  çekirdeğin içi   Çekirdek zarı R5'e ±87.3°'de girer, üst yarıda yükselir, tepede (270°) 8.78 µm'de kapanır. İçinde
                   kromozom alanları: karbonu içeren alan ("bizim kromozom": DNA ipliğinin R5'teki devamı) iç kenar
                   boyunca geniş bir kuşak olur, öteki alanlar uzaklaştıkça incelen katmanlar. Aralarında kanallar,
                   kanallarda benekler; sağ üstte çekirdekçiğin gövdesi.
  sitoplazma       ER (çekirdek zarına koşut keseler, çevrede boru ağı), sentrozom ve mikrotübül yıldızı, Golgi
                   şeridi, mitokondriler, lizozomlar, endozomlar, peroksizomlar, kesecikler, ara filamentler,
                   serbest ribozomlar.
  hücrenin dışı    Hücre zarı altta 5.32 µm'de, yanlarda 8.61 µm'de; R5'ten ±107.4°'de çıkar, hücre R6'nın başında
                   kapanır. Dışında yalnız sıvı ve salgılanan yük (komşu hücreler R6'nın konusu).

Ölçek kuralı (R4'tekiyle aynı)
  gerçek geometri   iki zarın yolu (içindeki bir noktadan görülen eşmerkezli iki küre), kromozom alanlarının
                    sınırları, çekirdekçik, düz mikrotübüller, çekirdek zarına koşut ER keseleri. Yarıçap, karbona
                    uzaklığın logaritmasıdır: r = r_iç + bant × log10(d / 1 µm).
  bozulmayan nesne  organeller ve tanecikler; boyları bulundukları yarıçapın büyütmesiyle: ölçek(r) = draw_size(d) / d
                    (1.7 µm'de 45, 2 µm'de 41.6, 5 µm'de 24.1, 10 µm'de 14.9 px/µm). Açı ölçeği gerçek değildir.
  dikiş kuşağı      R5'in ilk SEAM_T px'i. R4'ün dış kenarında büyütme 149 px/µm'dir; R5'in kendi büyütmesi orada 55
                    px/µm olurdu (her halka sınırındaki 2.7 katlık sıçrama). Sınırı aşan yapılar (zar, kromatin,
                    çekirdekçik, mitokondri, ER keseleri, mikrotübüller, ribozomlar) kesilmesin diye büyütme bu kuşakta
                    R4'ün değerinden R5'in değerine sürekli iner (halkalar arası ipliklerdeki gibi). R4 kendi
                    içeriğini sınırın hemen ötesinde R5'e devreder (owl_r4.HAND); R5 yokken R4 eskisi gibi 42 px
                    boyunca sönerek biter.

Parlaklık kuralı (owl_style, B hâli): R5'te ilk görünen parlak ve ayrıntılıdır (kromozom alanlarının biçimi, benek,
çekirdekçiğin içi, Golgi, sentrozom, mitokondrinin bütünü, lizozom, endozom, peroksizom, kesecik, ara filament, hücre
zarı, aktin kabuğu); daha önce görülen sönük ve yalındır (çekirdek zarı, por, kromatin tanesi, ribozom, ER zarı,
mikrotübül lifi); su en sönüktür. DNA ve RNA iplikleri istisnadır. Adsız dolgu yoktur: çizilen her öğe kimlik kaydına
girer (owl_kimlik.json; owl_kimlik.py yazar).

Yalnız B hâli için çizilir (A ve C'de R5 yoktur; C'nin buradaki karşılığı sonraya kaldı).

Ölçüler ve kaynakları: owl_r5_sources.json. Yalnız standart kütüphane gerekir.
"""

import bisect
import math
import os
import random

import owl_core as oc
import owl_grid as grid
import owl_r1 as r1
import owl_r2 as r2
import owl_r3 as r3
import owl_r4 as r4
import owl_seam as seam
import owl_style as ostyle

K_RING = 5
HERE = os.path.dirname(os.path.abspath(__file__))
SEED = r1.SEED + 500
R_IN, R_OUT, W = oc.inner(K_RING), oc.outer(K_RING), oc.width(K_RING)
D_IN_NM = 1000.0                    # bandın iç sınırındaki uzaklık

# ------------------------------------------------------------------ ölçüler (nm; kaynaklar owl_r5_sources.json)
NUC_RADIUS_NM = r4.NUC_RADIUS_NM    # çekirdeğin yarıçapı (R4'te sabitlendi): 4.47 µm
NEAR_NM, NEAR_DEG = r4.NEAR_NM, r4.NEAR_DEG
S_NM = NUC_RADIUS_NM - NEAR_NM      # karbon, çekirdeğin merkezinden bu kadar uzakta (aşağısında)
NUC_SHARE = 0.10                    # seçim: çekirdek hücre hacminin onda biri
CELL_RADIUS_NM = NUC_RADIUS_NM * (1.0 / NUC_SHARE) ** (1.0 / 3.0)       # 9.63 µm; hücre, çekirdekle eşmerkezli küre
CORTEX_NM = 190.0                   # aktin kabuğunun kalınlığı (bölünen HeLa'da 186 ± 66 nm; interfazda daha kalın)
CT_PITCH_NM = 1900.0                # türetilmiş: kesitte komşu kromozom alanı merkezleri (374 µm³ / 46 alan → küre çapı 2.5 µm → kesit ortalaması 1.96 µm)
CT_EDGE_NM = 600.0                  # seçim: alan merkezleri zara bundan yakın olmaz
OUR_SEED_NM = (-350.0, -1050.0)     # seçim: karbonu içeren alanın merkezi (karbona göre; x sağa, y aşağı)
CT_WAVE_NM = 240.0                  # seçim: alan sınırlarının dalgası
IC_GAP_NM = 250.0                   # seçim: alanlar arası kanalın eni (çizim nm'si)
CD_NM = (2.0 * r4.CD_R_NM[0], 2.0 * r4.CD_R_NM[1])      # kromatin alanının eni: 200–300 nm (R4)
CD_PITCH_NM = r4.CD_PITCH_NM        # komşu kromatin alanı merkezleri (R4): 280 nm
PERIPH_NM = r4.PERIPH_NM[0]         # zarın altındaki kromatin tabakası (R4): 200 nm
SPECKLE_NM = (900.0, 1500.0)        # çekirdek beneğinin eni: "1 µm – birkaç µm" aralığından
SPECKLE_N = 6                       # kesitte çizilen benek (çekirdekte 20–50)
SPECKLE_GRAIN_NM = 22.5             # beneğin tanecikleri: 20–25 nm
NO_DEG, NO_CENTRE_NM, NO_RADIUS_NM = r4.NO_DEG, r4.NO_CENTRE_NM, r4.NO_RADIUS_NM
GC_GRANULE_NM = r4.GC_GRANULE_NM
FC_NM = 230.0                       # seçim: lifli merkezin çapı (kaynak: "çok sayıda küçük lifli merkez"; boy verilmiyor)
DFC_NM = 80.0                       # seçim: lifli merkezi saran yoğun lifli bileşenin kalınlığı
FC_PITCH_NM = 400.0                 # seçim: komşu lifli merkezler
PNS_NM, BILAYER_NM = r4.PNS_NM, r4.BILAYER_NM
PORE_PITCH_NM, PORE_HOLE_NM = r4.PORE_PITCH_NM, r4.PORE_HOLE_NM
ER_LUMEN_NM = r4.ER_LUMEN_NM        # ER kesesinin iki zarı arası (R4): 50 nm; borular da bu ende çizilir
ER_MESH_NM = 1300.0                 # seçim: boru ağının göz açıklığı (kaynakta ölçü yok)
RIBO_NM = 30.0                      # ribozom (R4: 25–30 nm)
MITO_W_NM = 2.0 * r4.MITO_R_NM      # mitokondri borusunun eni (R4'teki seçim): 0.52 µm
MITO_LEN_NM = (1300.0, 3300.0)      # boyu: HeLa'da ortalama mitokondri 0.27–0.31 µm³ → 0.52 µm ende ~2.2 µm (aralık seçim)
MITO_SHARE = 0.105                  # mitokondriler sitoplazma hacminin %10–11'i (hedef; çizimdeki pay denetimde ölçülür)
MITO_IMS_NM, CRISTA_PITCH_NM, CRISTA_LUMEN_NM = r4.MITO_IMS_NM, r4.CRISTA_PITCH_NM, r4.CRISTA_LUMEN_NM
GOLGI_W_NM = 900.0                  # Golgi kesesinin çapı: 0.7–1.1 µm
GOLGI_N = 6                         # yığındaki kese: 4–11
GOLGI_STACKS = 5                    # seçim: şeritteki yığın
CENTRIOLE_NM = (250.0, 500.0)       # sentriyol: çap, boy
PCM_NM = 500.0                      # sentriyol çevresi madde: perisentrin uçları sentriyol merkezinden > 500 nm
CENTROSOME_D_NM = 2000.0            # seçim: sentrozom R4'ün ikinci mikrotübülünün üstünde, karbondan bu uzaklıkta
MT_NM = 25.0                        # mikrotübülün dış çapı (R4: 6DPU'dan)
IF_NM = 11.0                        # ara filament (vimentin) çapı
LYSO_NM = 375.0                     # lizozom çapı: HeLa 339 nm, HT1080 410 nm
MVB_NM = 600.0                      # geç endozom: 250–1000 nm
ILV_NM = 75.0                       # geç endozomun içindeki kesecikler: 50–100 nm
EE_NM = 350.0                       # seçim: erken endozom (kaynakta ölçü yok)
PEROX_NM = 450.0                    # peroksizom: 0.1–1 µm aralığından
VESICLE_NM = 80.0                   # taşıma kesecikleri: 60–100 nm
CARRIER_NM = 240.0                  # seçim: Golgi'den zara giden taşıyıcı
CCV_NM = 80.0                       # klatrin kaplı kesecik (R4: kafesin dış çapı ~80 nm)
VILLUS_NM = (100.0, 700.0)          # seçim (şematik): parmaksı çıkıntının eni ve boyu

# ------------------------------------------------------------------ renkler (posterin alfabesi)
DNA_COL, RNA_COL, LIPID = r3.DNA_COL, r3.RNA_COL, r3.LIPID
HIST = r4.HIST
CT_TINTS = ("#8FA6FF", "#D29BFF", "#9B9BFF", "#E29DFA", "#A8B4FF", "#C08CF0", "#8C8CF0", "#D8A8FF")   # öteki alanlar: mor ailesi (mavi-mordan eflatuna)
GC_COL = r4.GC_COL                  # çekirdekçiğin tanecikleri: rRNA, protein
FC_COL, DFC_COL = "#CDBEFF", "#FF86C6"      # lifli merkez (rDNA + polimeraz I), yoğun lifli bileşen (yeni rRNA)
SPECKLE_COL = (RNA_COL, "#FF9FB4", "#FFB48A")
PORE_COL, LAMIN_COL = r4.BODY["NPC"], r4.LAMIN_COL
RIBO_COL = r4.BODY["RIBO"]
RIBO_HAZE = oc.mix(r4.BODY["RIBO"], r4.COL["RIBO"]["L"], 0.5)     # ribozom tozunun pusu: rRNA pembesi ile protein amberinin ortası
MT_COL, ACT_COL = r4.MT_COL, r4.ACT_COL
IF_COL = "#F27F6B"                  # ara filament: sıcak aile, liflerden ayrı ton
MATRIX_COL = r4.MATRIX_COL
CRISTA_COL = r4.COL["ATPS"]["g"]
LYSO_COL, PEROX_COL = "#F0596B", "#FFD27A"
CARGO_COL = "#FF8FB0"               # zarın içinde ve dışında taşınan yük (salgı proteini)
PCM_COL = "#FF96A6"                 # sentriyol çevresi madde: düzensiz iskele proteinleri (ışıltılı)
CLATHRIN_COL = r4.COL["CCV"]["h"]

# ------------------------------------------------------------------ kimlik tablosu (owl_kimlik.py okur)
# anahtar → (Türkçe ad, İngilizce ad, sınıf, bölge, gerçek boy, kaynak anahtarları (owl_r5_sources.json), ilk görüldüğü halka)
# Çizilen her nokta ve ışık bu anahtarlardan birine yazılır (tag); tabloda olmayan anahtarla çizim yapılamaz.
IDENT = {
    "WATER_NUC": ("çekirdek sıvısı", "nucleoplasm (water)", "su", "nuc", "", (), "R1"),
    "WATER_CYT": ("sitozol", "cytosol (water)", "su", "cyt", "", (), "R1"),
    "WATER_OUT": ("hücre dışı sıvı", "extracellular fluid (water)", "su", "out", "", (), "R1"),
    "CT_OURS": ("karbonu içeren kromozomun alanı", "chromosome territory of the carbon's chromosome", "DNA + protein", "nuc",
                "alan ~2 µm; taneleri 200–300 nm'lik kromatin alanları", ("bolzer2005", "cremer2010", "r4"), "R5 (kromatin R3'te)"),
    "CT": ("kromozom alanı", "chromosome territory", "DNA + protein", "nuc", "alan ~2 µm; taneleri 200–300 nm'lik kromatin alanları",
           ("bolzer2005", "cremer2010", "r4"), "R5 (kromatin R3'te)"),
    "RNP": ("RNA-protein tanecikleri", "ribonucleoprotein particles in the interchromatin channels", "RNA + protein", "nuc", "", ("r4",), "R4"),
    "NUCLEOLUS": ("çekirdekçik: tanecikli bileşen", "nucleolus: granular component", "RNA + protein", "nuc", "çekirdekçik 1.9 µm; tanecikler 15–20 nm",
                  ("sirri2008", "r4"), "R4 (kenarı)"),
    "DFC": ("çekirdekçik: yoğun lifli bileşen", "nucleolus: dense fibrillar component", "RNA + protein", "nuc", "80 nm kalın (seçim)", ("sirri2008",), "R5"),
    "FC": ("çekirdekçik: lifli merkez", "nucleolus: fibrillar centre", "DNA + protein", "nuc", "230 nm (seçim)", ("sirri2008",), "R5"),
    "SPECKLE": ("çekirdek beneği", "nuclear speckle", "RNA + protein", "nuc", "0.9–1.5 µm; tanecikler 20–25 nm", ("spector2011",), "R5"),
    "ENVELOPE": ("çekirdek zarı", "nuclear envelope", "lipit", "env", "iki zar, arası 40 nm", ("r4",), "R4"),
    "LAMINA": ("lamina", "nuclear lamina", "protein", "nuc", "iç zarın altında ince tabaka", ("r4",), "R4"),
    "NPC": ("çekirdek poru", "nuclear pore complex", "protein", "env", "~120 nm", ("r4",), "R4"),
    "RIBO": ("ribozom", "ribosome", "RNA + protein", "cyt", "25–30 nm", ("r4",), "R3"),
    "MT": ("mikrotübül", "microtubule", "protein", "cyt", "25 nm", ("r4",), "R4"),
    "IF": ("ara filament (vimentin)", "intermediate filament (vimentin)", "protein", "cyt", "11 nm", ("eibauer2024", "lowery2015"), "R5"),
    "ER": ("ER kesesi (pürüzlü)", "rough ER sheet", "lipit", "cyt", "lümen 50 nm", ("shibata2010", "r4"), "R4"),
    "ER_NET": ("ER boru ağı", "ER tubular network", "lipit", "cyt", "boru 50 nm; göz ~1.3 µm (seçim)", ("shibata2010",), "R5"),
    "MITO": ("mitokondri", "mitochondrion", "lipit + protein", "cyt", "en 0.52 µm, boy 1.3–3.3 µm", ("posakony1977", "r4"), "R4 (ucu)"),
    "LYSO": ("lizozom", "lysosome", "lipit + protein", "cyt", "375 nm", ("dearaujo2019",), "R5"),
    "PEROX": ("peroksizom", "peroxisome", "lipit + protein", "cyt", "450 nm", ("smith2013", "alvares1992"), "R5"),
    "MVB": ("geç endozom (çok kesecikli cisim)", "late endosome (multivesicular body)", "lipit + protein", "cyt", "600 nm; içindeki kesecikler 75 nm",
            ("huotari2011",), "R5"),
    "EE": ("erken endozom", "early endosome", "lipit + protein", "cyt", "350 nm (seçim)", ("huotari2011",), "R5"),
    "VESICLE": ("taşıma keseciği", "transport vesicle", "lipit + protein", "cyt", "80 nm", ("klumperman2011", "r4"), "R4 (klatrin kaplı kesecik)"),
    "CARRIER": ("salgı taşıyıcısı", "post-Golgi secretory carrier", "lipit + protein", "cyt", "240 nm (seçim)", (), "R5"),
    "GOLGI": ("Golgi yığını", "Golgi stack", "lipit", "cyt", "kese çapı 0.9 µm; yığında 6 kese", ("klumperman2011",), "R5"),
    "PCM": ("sentriyol çevresi madde", "pericentriolar material", "protein", "cyt", "yarıçap ~500 nm", ("mennella2014",), "R5"),
    "CENTRIOLE": ("sentriyol", "centriole", "protein", "cyt", "250 × 500 nm; dokuz üçlü mikrotübül", ("winey2014",), "R5"),
    "PM": ("hücre zarı", "plasma membrane", "lipit", "pm", "çift katman (çizgi)", ("r4",), "R5"),
    "CORTEX": ("aktin kabuğu", "actin cortex", "protein", "cyt", "190 nm", ("clark2013", "chugh2017"), "R5 (aktin lifi R4'te)"),
    "CARGO": ("salgılanan yük", "secreted cargo", "protein", "out", "", (), "R5"),
    "PIT": ("kaplı çukur", "clathrin-coated pit", "protein", "pm", "~100 nm", ("r4",), "R5"),
    "VILLUS": ("parmaksı çıkıntı", "finger-like membrane protrusion", "lipit + protein", "pm", "100 × 700 nm (seçim, şematik)", (), "R5"),
}
PLACES = {"nuc": "çekirdeğin içi", "env": "çekirdek zarı", "cyt": "sitoplazma", "pm": "hücre zarı", "out": "hücrenin dışı"}

# ------------------------------------------------------------------ çizim ayarları
SEAM_T = 36.0                       # dikiş kuşağı: büyütme R4'ün değerinden R5'inkine bu kadar px'te iner
HAND_LO, HAND_HI = -4.0, 14.0       # devir: R4 iç sınırın bu kadar içinden bu kadar dışına sönerek biter, R5 orada belirir
BLEED_OUT = 42.0                    # R5, dış sınırın bu kadar ötesine dek sönerek sürer (R6 henüz yok): hücre orada kapanır
N_TH = 7200                         # açı tablosu (0.05°)
MEM_STEP = 2.0                      # zar noktaları arası (px)
SP_MIN = r4.SP_MIN                  # kromatin noktaları arası en az (px)
PACK_NM = r4.PACK_NM
GRAIN_MIN = 4.4                     # kromatin tanesi aralığının tabanı (px): uzakta bir tane birden çok alanı gösterir
HAZE_N = 2400
SPINE_CLEAR = 0.0                   # omurga ışınına yer açılmaz (27 Aralık 2026 kararı: içerik cetvele göre dizilmez)


# ------------------------------------------------------------------ küçük yardımcılar
def smooth(u):
    u = max(0.0, min(1.0, u))
    return u * u * (3.0 - 2.0 * u)


def _ang(a, b):
    """a − b, (−180, 180] aralığında."""
    return (a - b + 180.0) % 360.0 - 180.0


def _rad(x, y):
    return math.hypot(x - oc.CX, y - oc.CY)


# ------------------------------------------------------------------ ölçek
def dist_nm(r):
    """Yarıçap (px) → karbona uzaklık (nm)."""
    return D_IN_NM * 10.0 ** ((r - R_IN) / W)


def rad_px(d):
    """Karbona uzaklık (nm) → yarıçap (px). Bantlar eşit olduğu için bandın dışında da geçerlidir."""
    return R_IN + W * math.log10(d / D_IN_NM)


def scale_own(r):
    """R5'in kendi büyütmesi (px/nm): boyu uzaklığı kadar olan nesnenin çizim boyu / uzaklık (OWL_SPEC §6.1)."""
    d = dist_nm(max(r, R_IN))
    t = max(0.0, math.log10(d / D_IN_NM))
    return W * (oc.DRAW_FLOOR + (oc.DRAW_CEIL - oc.DRAW_FLOOR) * t) / d


def scale(r):
    """Bu yarıçaptaki büyütme (px/nm). Dikiş kuşağında R4'ün büyütmesinden (sınırın içinde R4'ünkiyle aynı) R5'in
    kendi büyütmesine sürekli iner; kuşağın dışında R5'in kendi büyütmesidir."""
    if r >= R_IN + SEAM_T:
        return scale_own(r)
    s4 = r4.scale(r)
    if r <= R_IN:
        return s4
    u = smooth((r - R_IN) / SEAM_T)
    return math.exp((1.0 - u) * math.log(s4) + u * math.log(scale_own(r)))


def fade_in(r):
    """R4'ten devir: iç sınırın çevresinde R4'ün içeriği söner, R5'inki belirir."""
    return smooth((r - (R_IN + HAND_LO)) / (HAND_HI - HAND_LO))


def hand(x, y):
    """R4'ün devir çarpanı (owl_r4.HAND): R4'ün noktaları ve ışıkları iç sınırın çevresinde bununla söner."""
    return 1.0 - fade_in(_rad(x, y))


def fade_out(r):
    if r <= R_OUT - 6.0:
        return 1.0
    return smooth((R_OUT + BLEED_OUT - r) / (BLEED_OUT + 6.0))


def vis(r):
    return fade_in(r) * fade_out(r)


# ------------------------------------------------------------------ gerçek uzay (nm; karbon başlangıçta, x sağa, y aşağı)
NUC_C = (S_NM * math.cos(math.radians(NEAR_DEG + 180.0)), S_NM * math.sin(math.radians(NEAR_DEG + 180.0)))   # çekirdeğin ve hücrenin merkezi
NO_C = (NO_CENTRE_NM * math.cos(math.radians(NO_DEG)), NO_CENTRE_NM * math.sin(math.radians(NO_DEG)))        # çekirdekçiğin merkezi


def real(th, d):
    a = math.radians(th)
    return d * math.cos(a), d * math.sin(a)


def real_of(x, y):
    """Posterdeki nokta (px) → gerçek uzayda nokta (nm)."""
    r, th = oc.to_polar(x, y)
    return real(th, dist_nm(r))


def map_of(X, Y):
    """Gerçek uzaydaki nokta (nm) → posterdeki nokta (px), gerçek geometriyle."""
    d = math.hypot(X, Y)
    return oc.pol(rad_px(max(d, 1.0)), math.degrees(math.atan2(Y, X)))


def rho(X, Y):
    """Gerçek uzayda çekirdeğin (ve hücrenin) merkezine uzaklık (nm)."""
    return math.hypot(X - NUC_C[0], Y - NUC_C[1])


def shell_d(th, radius):
    """Merkezi çekirdeğin merkezi olan kürenin (yarıçap nm) θ yönünde karbona uzaklığı (nm)."""
    p = math.radians(_ang(th, NEAR_DEG))
    return -S_NM * math.cos(p) + math.sqrt(radius ** 2 - (S_NM * math.sin(p)) ** 2)


def shell_r(th, radius):
    return rad_px(shell_d(th, radius))


def env_r(th):
    return shell_r(th, NUC_RADIUS_NM)


def mem_r(th):
    return shell_r(th, CELL_RADIUS_NM)


def cross_psi(radius, d_lim):
    """Kürenin, karbona d_lim uzaklığındaki çemberi kestiği açı (en yakın yerden ölçülür); kesmiyorsa None."""
    if shell_d(NEAR_DEG + 180.0, radius) < d_lim or shell_d(NEAR_DEG, radius) > d_lim:
        return None
    lo, hi = 0.0, 180.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if shell_d(NEAR_DEG + mid, radius) < d_lim:
            lo = mid
        else:
            hi = mid
    return lo


def in_nucleus(x, y):
    X, Y = real_of(x, y)
    return rho(X, Y) < NUC_RADIUS_NM


def in_cell(x, y):
    X, Y = real_of(x, y)
    return rho(X, Y) < CELL_RADIUS_NM


def no_depth(x, y):
    """Çekirdekçiğin kenarına uzaklık (gerçek nm; + içeride)."""
    r, th = oc.to_polar(x, y)
    return r4.in_nucleolus(dist_nm(r), th)


_TAB = {}


def tab():
    """Açı tabloları: iki zarın yarıçapı (px), eğiminin kosinüsü ve oradaki ölçek."""
    if not _TAB:
        step = 360.0 / N_TH
        for name, radius in (("env", NUC_RADIUS_NM), ("mem", CELL_RADIUS_NM)):
            rr = [shell_r(i * step, radius) for i in range(N_TH)]
            cs = []
            for i in range(N_TH):
                dr = (rr[(i + 1) % N_TH] - rr[i - 1]) / math.radians(2.0 * step)
                cs.append(rr[i] / math.hypot(rr[i], dr))
            _TAB[name] = (rr, cs, [scale(v) for v in rr])
        _TAB["step"] = step
    return _TAB


def side(name, x, y):
    """Zarın ("env" çekirdek zarı, "mem" hücre zarı) hangi yanı: + dışı, − içi. Zarın orta eğrisine dik uzaklık,
    oradaki ölçekle nm (çizim nm'si: R4'teki owl_r4.side ile aynı tanım)."""
    T = tab()
    rr, cs, ss = T[name]
    r, th = oc.to_polar(x, y)
    i = int(th / T["step"]) % N_TH
    return (r - rr[i]) * cs[i] / ss[i]


def side_px(name, x, y):
    """Aynı uzaklık px olarak (+ dışı)."""
    T = tab()
    rr, cs, _ss = T[name]
    r, th = oc.to_polar(x, y)
    i = int(th / T["step"]) % N_TH
    return (r - rr[i]) * cs[i]


_CURVE = {}


def curve(name):
    """Zarın çizilen parçası: yay boyu tablosu. at(σ) → (x, y, teğet x, teğet y, normal x, normal y, r, θ);
    teğet artan θ yönünde (ekranda saat yönü), normal dışa.
      env  çekirdek zarı: R5'e girdiği yerden (sol yan, ~177°) tepeyi aşıp öbür yana (~363°)
      mem  hücre zarı: tepeden (270°) başlayıp bütün çevre (R5'in dışında kalan parçası sönerek çizilir)"""
    if name in _CURVE:
        return _CURVE[name]
    if name == "env":
        psi = cross_psi(NUC_RADIUS_NM, dist_nm(R_IN + HAND_LO - 2.0))
        th0, th1, fn = NEAR_DEG + psi, NEAR_DEG + 360.0 - psi, env_r
    else:
        th0, th1, fn = 270.0, 630.0, mem_r
    n = int(round((th1 - th0) / 0.02))
    ths = [th0 + (th1 - th0) * i / n for i in range(n + 1)]
    rr = [fn(t) for t in ths]
    xy = [oc.pol(rr[i], ths[i]) for i in range(n + 1)]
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
        return x, y, tx, ty, ty, -tx, rr[i] + (rr[i + 1] - rr[i]) * f, ths[i] + (ths[i + 1] - ths[i]) * f

    def sig_of(th):
        u = max(0.0, min(1.0, ((th - th0) % 360.0 if name == "mem" else (th - th0)) / (th1 - th0))) * n
        i = min(n - 1, int(u))
        return cum[i] + (cum[i + 1] - cum[i]) * (u - i)

    _CURVE[name] = {"at": at, "sig_of": sig_of, "length": length, "th0": th0, "th1": th1}
    return _CURVE[name]


# ------------------------------------------------------------------ ışıklar
_GLOWS = set()


def _glow_fill(base, strong=False):
    _GLOWS.add((base, strong))
    return f"r5g-{base[1:]}{'s' if strong else ''}"


def glow(cv, x, y, rad, base, op, strong=False):
    """Yumuşak ışık (gradyanlı daire). Işık R4'ün bandına taşmasın: iç sınırda küçülür ya da çizilmez."""
    inner = _rad(x, y) - (R_IN + HAND_LO)
    if inner < 0.45 * rad:
        if inner < 2.0:
            return
        rad = inner / 0.45
    if op > 0.004 and rad > 0.3:
        cv.glow.append(f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{rad:.1f}" fill="url(#{_glow_fill(base, strong)})" opacity="{op:.3f}"/>')
        cv.n_blob += 1
        if _ID["key"] is not None and op >= 0.12:
            _ID["log"].append((round(x, 1), round(y, 1), round(0.55 * rad, 1), _ID["key"], 1))


def grad_defs():
    out = []
    for (base, strong) in sorted(_GLOWS):
        a = (0.95, 0.40) if strong else (0.85, 0.36)
        out.append(f'<radialGradient id="r5g-{base[1:]}{"s" if strong else ""}" cx="50%" cy="50%" r="50%">'
                   f'<stop offset="0%" stop-color="{r2.shade(base, 0.74, 1.0)}" stop-opacity="{a[0]}"/>'
                   f'<stop offset="50%" stop-color="{r2.shade(base, 0.50, 1.0)}" stop-opacity="{a[1]}"/>'
                   f'<stop offset="100%" stop-color="{r2.shade(base, 0.30, 1.0)}" stop-opacity="0"/></radialGradient>')
    return out


# ------------------------------------------------------------------ çizim taşları
def mem_dot(st, x, y, f, rng, k=1.0, big=1.0):
    """Zarın bir noktası (tek sıra; R4'ün uzaktaki çift katman noktası). k: opaklık çarpanı (görülmüş zar sönük)."""
    v = 0.52 + 0.36 * rng.random()
    st.add(x, y, (0.86 + 0.14 * rng.random()) * big, r2.shade(LIPID, v, 0.96), min(0.96, 0.90 * f) * k)
    return 1


def membrane(cv, pts, s_of, f_of, rng, k=1.0, lumen_nm=0.0, step=MEM_STEP, big=1.0, lit=0.0, lit_col=LIPID):
    """Yol boyunca zar. lumen_nm > 0: iki zarlı kese (ER, çekirdek zarı); iki sıra ayrılabildiği sürece (≥ 1.8 px) iki
    sıra, sonra tek sıra. pts: [(x, y, tx, ty, …)] eşit aralıklı (owl_r4.polyline). Döner: nokta sayısı."""
    n, acc, prev = 0, step, None
    for q, p in enumerate(pts):
        if prev is not None:
            acc += math.dist(prev[:2], p[:2])
        prev = p
        if acc < step:
            continue
        acc = 0.0
        f = f_of(p)
        if f <= 0.03 or rng.random() > 0.20 + 0.80 * f:
            continue
        x, y, tx, ty = p[:4]
        nx, ny = ty, -tx
        w = 0.5 * lumen_nm * s_of(p)
        if w >= 0.9:
            for sgn in (1.0, -1.0):
                n += mem_dot(cv.st, x + sgn * w * nx, y + sgn * w * ny, f, rng, k, big)
        else:
            n += mem_dot(cv.st, x, y, f, rng, k, big * (1.0 + 0.25 * min(1.0, w / 0.9)))
        if lit > 0.0 and q % 3 == 0:
            glow(cv, x, y, max(2.4, 1.6 * w + 2.0), lit_col, lit * f)
    return n


def dust(st, x, y, rad, col, v, op, rng):
    st.add(x, y, rad * (0.88 + 0.24 * rng.random()), r2.shade(col, v[0] + (v[1] - v[0]) * rng.random(), 0.96), op)
    return 1


# ------------------------------------------------------------------ çekirdeğin içi: kromozom alanları
_SCENE = {}


def territories():
    """Kesitteki kromozom alanlarının merkezleri (gerçek uzay, nm). İlki karbonu içeren alan ("bizim kromozom")."""
    if "seeds" not in _SCENE:
        rng = random.Random(SEED + 1)
        seeds = [OUR_SEED_NM]
        lim = NUC_RADIUS_NM - CT_EDGE_NM
        for _ in range(40000):
            a, q = rng.uniform(0.0, 2.0 * math.pi), lim * math.sqrt(rng.random())
            p = (NUC_C[0] + q * math.cos(a), NUC_C[1] + q * math.sin(a))
            if math.dist(p, NO_C) < NO_RADIUS_NM + 650.0:
                continue
            if all(math.dist(p, s) >= CT_PITCH_NM for s in seeds):
                seeds.append(p)
        _SCENE["seeds"] = seeds
    return _SCENE["seeds"]


def tid_real(X, Y):
    """Gerçek uzaydaki noktanın düştüğü alan: −1 çekirdekçik, yoksa en yakın merkez (sınırlar dalgalı)."""
    if math.hypot(X - NO_C[0], Y - NO_C[1]) < NO_RADIUS_NM:
        return -1
    best, bd = 0, 1e18
    for i, s in enumerate(territories()):
        d = math.hypot(X - s[0], Y - s[1]) + CT_WAVE_NM * math.sin(X / 640.0 + 1.7 * i) * math.cos(Y / 830.0 - 0.9 * i)
        if d < bd:
            best, bd = i, d
    return best


def tid_at(x, y):
    """Posterdeki noktanın alanı; çekirdeğin dışındaysa None."""
    X, Y = real_of(x, y)
    if rho(X, Y) >= NUC_RADIUS_NM:
        return None
    return tid_real(X, Y)


def _hue(col):
    import colorsys
    r, g, b = (c / 255.0 for c in oc.hex_rgb(col))
    return colorsys.rgb_to_hsv(r, g, b)[0] * 360.0


def tints():
    """Alanların tonları: bizim kromozom DNA ipliğinin moru; ötekilere, komşusundan ayırt edilsin diye mor ailesinden
    en uzak ton verilir (kromozom boyaması gibi, ama DNA'nın renk ailesinde kalarak)."""
    if "tints" not in _SCENE:
        seeds = territories()
        out = {0: DNA_COL}
        for i in range(1, len(seeds)):
            near = [out[j] for j in out if math.dist(seeds[i], seeds[j]) < 1.75 * CT_PITCH_NM]
            used = list(out.values())
            out[i] = max(CT_TINTS, key=lambda c: (min((abs(_hue(c) - _hue(n)) for n in near), default=90.0), -used.count(c)))
        _SCENE["tints"] = out
    return _SCENE["tints"]


def tint(tid):
    return tints()[tid]


def _scatter(rng, r_lo, r_hi, pitch_of, tries, ok, th_span=(0.0, 360.0), pack=0.86):
    """Yaklaşık mavi gürültü yerleşim (dart atışı): yarıçapa göre aralık pitch_of(r); komşusuna aralığın pack katından
    yakın düşen aday atılır. Adaylar, sıklığın gerektirdiği yerde yoğun seçilir (yoğunluk ∝ r / aralık²).
    ok(x, y, r, θ) → aday bu bölgede mi. Döner: [(x, y, r, θ, aralık)]."""
    n_bin = max(8, int((r_hi - r_lo) / 2.0))
    edges = [r_lo + (r_hi - r_lo) * i / n_bin for i in range(n_bin + 1)]
    wts = [0.5 * (edges[i] + edges[i + 1]) / pitch_of(0.5 * (edges[i] + edges[i + 1])) ** 2 for i in range(n_bin)]
    cum, tot = [], 0.0
    for w_ in wts:
        tot += w_
        cum.append(tot)
    p_max = max(pitch_of(r_lo), pitch_of(r_hi))
    H = r1._Hash(max(8.0, p_max))
    out = []
    for _ in range(tries):
        i = bisect.bisect_left(cum, rng.random() * tot)
        rr = edges[i] + rng.random() * (edges[i + 1] - edges[i])
        th = rng.uniform(*th_span) % 360.0
        x, y = oc.pol(rr, th)
        p_ = pitch_of(rr)
        if any(math.hypot(x - px, y - py) < 0.5 * pack * (p_ + pp) for (px, py, pp, _t) in H.near(x, y, 0.5 * pack * (p_ + p_max))):
            continue
        if not ok(x, y, rr, th):
            continue
        H.add(x, y, p_, None)
        out.append((x, y, rr, th, p_))
    return out


def _edge(x, y, half):
    """Bu nokta bir alan sınırına (ya da çekirdekçiğe) half px'ten yakın mı: (kanal mı, çekirdekçiğin dibi mi)."""
    r, th = oc.to_polar(x, y)
    t0 = tid_at(x, y)
    da = math.degrees(half / r)
    chan = rim = False
    for (rr, tt) in ((r + half, th), (r - half, th), (r, th + da), (r, th - da)):
        t = tid_at(*oc.pol(rr, tt))
        if t is None or t == t0:
            continue
        if t == -1 or t0 == -1:
            rim = True
        else:
            chan = True
    return chan, rim


def _speckles(rng):
    """Benekler: alanların arasındaki kanallarda, zardan ve çekirdekçikten uzakta, birbirinden ayrık."""
    cand = []
    r = R_IN + SEAM_T + 26.0
    while r < R_OUT - 34.0:
        n = int(2.0 * math.pi * r / 9.0)
        for k in range(n):
            th = (k + rng.random()) * 360.0 / n
            x, y = oc.pol(r, th)
            t = tid_at(x, y)
            if t is None or t == -1 or side("env", x, y) > -520.0 or no_depth(x, y) > -420.0:
                continue
            chan, rim = _edge(x, y, 4.0)
            if chan and not rim:
                cand.append((x, y, r))
        r += 7.0
    rng.shuffle(cand)
    out = []
    for (x, y, r) in cand:
        if len(out) >= SPECKLE_N:
            break
        if all(math.hypot(x - q["x"], y - q["y"]) > 250.0 for q in out):
            s = scale(r)
            out.append({"x": x, "y": y, "r": r, "s": s, "R": 0.5 * rng.uniform(*SPECKLE_NM) * s})
    return out


def _fcs(rng):
    """Çekirdekçiğin lifli merkezleri: gerçek uzayda çekirdekçiğin içinde, aralıklı; R5'e düşenler."""
    out = []
    for _ in range(4000):
        a, q = rng.uniform(0.0, 2.0 * math.pi), (NO_RADIUS_NM - 190.0) * math.sqrt(rng.random())
        p = (NO_C[0] + q * math.cos(a), NO_C[1] + q * math.sin(a))
        d = math.hypot(*p)
        if d < dist_nm(R_IN + HAND_HI + 6.0) or rho(*p) > NUC_RADIUS_NM - 300.0:
            continue
        if all(math.dist(p, o["p"]) >= FC_PITCH_NM for o in out):
            x, y = map_of(*p)
            r = _rad(x, y)
            out.append({"p": p, "x": x, "y": y, "r": r, "s": scale(r)})
    return out


def nucleus():
    """Çekirdeğin R5'e düşen parçasının yerleşimi: benekler, lifli merkezler, kromatin taneleri, kanal noktaları."""
    if "nucleus" in _SCENE:
        return _SCENE["nucleus"]
    rng = random.Random(SEED + 2)
    speck = _speckles(rng)
    fcs = _fcs(rng)
    grains, chan_pts = [], []
    r_top = env_r(NEAR_DEG + 180.0)

    def pitch_of(r):
        return max(GRAIN_MIN, CD_PITCH_NM * scale(r))

    def inside(x, y, rr, th):
        t = tid_at(x, y)
        return t is not None and t != -1 and -side("env", x, y) >= PERIPH_NM + 90.0      # zarın altındaki tabaka ayrıca dizilir

    for (x, y, rr, th, pitch) in _scatter(rng, R_IN + HAND_LO - 6.0, r_top + 2.0, pitch_of, 150000, inside, (172.0, 368.0)):
        t = tid_at(x, y)
        ss = scale(rr)
        D = rng.uniform(*CD_NM) * ss
        if any(math.hypot(x - q["x"], y - q["y"]) < q["R"] + 0.5 * D + 2.0 for q in speck):
            continue
        chan, rim = _edge(x, y, max(3.2, 0.5 * IC_GAP_NM * ss))
        if chan:
            chan_pts.append((x, y, ss))
            continue
        if not rim and r4.vnoise(x, y, 3.3 * pitch, 11) < 0.24:          # alanın içi süngerimsidir: boşluklar
            continue
        f = vis(rr)
        if f <= 0.02:
            continue
        grains.append({"x": x, "y": y, "s": ss, "t": t, "D": D, "f": f, "rim": rim, "p": pitch})
    # zarın altındaki kromatin tabakası: zar boyunca, yerel aralıkla
    C = curve("env")
    periph, sig = [], 2.0
    while sig < C["length"] - 2.0:
        x, y, tx, ty, nx, ny, r, th = C["at"](sig)
        s = scale(r)
        pitch = max(3.3, 0.80 * CD_PITCH_NM * s)
        sig += pitch * rng.uniform(0.85, 1.15)
        thick = PERIPH_NM * s * (1.0 + 0.3 * r4._noise(th, 0))
        rows = 2 if thick >= 9.0 else 1
        for q in range(rows):
            dep = (0.5 * PNS_NM + 22.0) * s + thick * ((q + 0.5) / rows) + rng.uniform(-0.12, 0.12) * thick
            gx, gy = x - dep * nx + rng.uniform(-0.3, 0.3) * pitch * tx, y - dep * ny + rng.uniform(-0.3, 0.3) * pitch * ty
            t = tid_at(gx, gy)
            if t is None or t == -1:
                continue
            f = vis(_rad(gx, gy))
            if f > 0.02:
                periph.append({"x": gx, "y": gy, "s": s, "t": t, "D": min(thick / rows * 1.25, rng.uniform(*CD_NM) * s), "f": f, "rim": True,
                               "p": pitch})
    _SCENE["nucleus"] = {"speckles": speck, "fcs": fcs, "grains": grains, "periph": periph, "chan": chan_pts}
    return _SCENE["nucleus"]


def _domain(cv, g, rng, kd, kg):
    """Bir kromatin tanesi (R4'ün 200–300 nm'lik alanı, kendi boyunda): düzensiz bir öbek hâlinde noktalar (nükleozom
    yığını; R4'ün tek noktalı nükleozom işareti) ve altında mor bulut. kd, kg: nokta ve ışık çarpanları. Döner: nokta sayısı."""
    x, y, s, D, f = g["x"], g["y"], g["s"], g["D"], g["f"]
    col = tint(g["t"])
    ours = g["t"] == 0
    sp = max(SP_MIN, PACK_NM * s)
    R = 0.5 * D
    discs = [(0.0, 0.0, R)]
    if D >= 9.0:                                              # düzensiz kenar: yanında bir iki küçük öbek
        for _ in range(2 if D >= 16.0 else 1):
            a, q = rng.random() * 6.283, rng.uniform(0.45, 0.62)
            discs.append((q * R * math.cos(a), q * R * math.sin(a), rng.uniform(0.55, 0.68) * R))
    n = 0
    if D < 1.25 * sp:                                         # tek nokta
        if rng.random() < min(1.0, 0.45 + 0.5 * D / sp) * (0.25 + 0.75 * f):
            n += _nuc_dot(cv.st, x + rng.gauss(0.0, 0.2 * D), y + rng.gauss(0.0, 0.2 * D), col, ours, rng, f, kd)
    else:
        ext = R * 1.3
        m = int(ext / sp) + 1
        ox, oy = rng.random() * sp, rng.random() * sp
        for i in range(-m, m + 1):
            for j in range(-m, m + 1):
                px = i * sp + (0.5 * sp if j % 2 else 0.0) + ox + rng.uniform(-0.34, 0.34) * sp
                py = j * sp * 0.87 + oy + rng.uniform(-0.34, 0.34) * sp
                best = 0.0
                for (cx_, cy_, cr) in discs:
                    q = math.hypot(px - cx_, py - cy_) / cr
                    if q < 1.0:
                        best = max(best, min(1.0, (1.0 - q) / 0.18))
                if best <= 0.0 or rng.random() > best * (0.42 + 0.80 * r4.vnoise(x + px, y + py, r4.CLUTCH * sp, 7)):
                    continue
                if rng.random() > 0.15 + 0.85 * f:
                    continue
                n += _nuc_dot(cv.st, x + px, y + py, col, ours, rng, f, kd)
    if kg > 0.0 and D >= 9.0:
        for (cx_, cy_, cr) in discs[:2]:
            glow(cv, x + cx_, y + cy_, max(3.6, 1.15 * cr + 1.2), col, (0.34 if cr == R else 0.24) * max(0.3, f) * kg)
    glow(cv, x, y, max(4.2, 0.92 * g["p"]), col, (0.30 if ours else 0.27) * max(0.3, f) * (1.0 if ours else kg / 0.55))
    return n


def _nuc_dot(st, x, y, col, ours, rng, f, k):
    """R4'ün uzaktaki nükleozom işareti: tek nokta; bir kısmı histon amberi, ötekiler DNA moru (alanın tonunda)."""
    amber = rng.random() < (0.38 if ours else 0.22)
    st.add(x, y, (0.92 + 0.2 * rng.random()), r2.shade(HIST if amber else col, (0.50 if amber else 0.38) + 0.34 * rng.random(), 1.0),
           min(0.96, 0.86 * f) * k * (0.92 if amber else 1.0))
    return 1


# ------------------------------------------------------------------ çekirdek zarı: porlar
def pores():
    """Zar boyunca porlar. R4'ün sınır çevresindeki porları yerinde kalır (R4 onları devreder); ötesi iki yandan
    tepeye doğru yerel ölçekle PORE_PITCH_NM aralıkla sürer."""
    if "pores" in _SCENE:
        return _SCENE["pores"]
    C = curve("env")
    rng = random.Random(SEED + 3)

    def mk(sig, src):
        x, y, tx, ty, nx, ny, r, th = C["at"](sig)
        s = scale(r)
        return {"sig": sig, "x": x, "y": y, "t": (tx, ty), "n": (nx, ny), "r": r, "th": th % 360.0, "s": s,
                "hole": PORE_HOLE_NM * s, "hp": 0.5 * PNS_NM * s, "f": vis(r), "src": src}

    left, right = [], []
    for p in r4.pores():
        if p["r"] < R_IN + HAND_LO - 1.0:
            continue
        th = p["th"] if p["th"] > 90.0 else p["th"] + 360.0
        (left if th < 270.0 else right).append(mk(C["sig_of"](th), "r4"))
    mid = 0.5 * C["length"]
    sl = max((p["sig"] for p in left), default=2.0)
    sr = min((p["sig"] for p in right), default=C["length"] - 2.0)
    for sgn, start, bag in ((1.0, sl, left), (-1.0, sr, right)):
        sig = start
        while True:
            s0 = scale(C["at"](sig)[6])
            step = PORE_PITCH_NM * s0 * rng.uniform(1.0 - r4.PORE_JIT, 1.0 + r4.PORE_JIT)
            step *= scale(C["at"](sig + sgn * 0.5 * step)[6]) / s0           # aralığın ortasındaki ölçekle
            sig += sgn * step
            if (sig - mid) * sgn > 0.0:
                break
            bag.append(mk(sig, "r5"))
    out = sorted(left + right, key=lambda p: p["sig"])
    keep = [out[0]]
    for p in out[1:]:                                         # tepede iki dizi buluşur: çok yakın düşen çıkarılır
        if p["sig"] - keep[-1]["sig"] >= 0.55 * PORE_PITCH_NM * p["s"]:
            keep.append(p)
    _SCENE["pores"] = keep
    return keep


# ------------------------------------------------------------------ sitoplazma: yerleşim
GOLGI_D_NM = 3400.0                 # seçim: şeridin karbona uzaklığı (sentrozomun dışında, çevresindeki maddeye değmez)
GOLGI_PITCH_PX = 2.7                # seçim (şematik): keseler arası (px). Kesenin ortası 10–20 nm kalındır; yığın bu ölçekte birkaç px tutar,
                                    # keseler tek tek seçilsin diye aralık açıldı
GOLGI_SAG = 0.085                   # seçim: kesenin çanaklığı (eninin payı)
MT_RAYS = (-10.0, 9.0, 27.0, 44.0, 60.0, 78.0, 97.0, 116.0, None, 153.0, 171.0, 189.0, 207.0, 224.0, 247.0, 268.0)
                                    # sentrozomdan çıkan mikrotübüllerin yönleri (gerçek uzay, °); None: salgı yolu (ışın yönünde)
RAY_ENDO = 60.0                     # içe alım yolunun dizildiği mikrotübül
MT_EXTRA = ((215.0, 900.0, 2600.0), (238.0, 1900.0, 3000.0), (303.0, 1500.0, 2800.0), (326.0, 700.0, 2400.0))
                                    # kesit düzlemini çaprazlayan mikrotübüller: (çekirdek merkezinden yön °, zardan uzaklık nm, yarı boy nm)
ER_SHEETS = (                       # çekirdek zarına koşut keseler: (ad, zardan gerçek uzaklık nm, θ baş, θ son)
    ("L1", 870.0, 146.0, 165.0), ("L2", 1150.0, 143.0, 167.0), ("L3", 1490.0, 147.5, 163.0),
    ("R1", 800.0, 24.0, 44.0), ("R2", 1100.0, 21.5, 46.0),
    ("B1", 1560.0, 72.0, 99.0), ("B2", 1880.0, 76.0, 103.0),
    ("S1", 1010.0, 61.0, 87.0), ("S2", 1090.0, 95.0, 125.0),      # dikiş kuşağında: R4'ün keseleriyle R5'inkiler arasında, küçülerek
)
RNA_SHEET = "L1"                    # RNA ipliğinin vardığı kese
N_MITO, N_LYSO, N_PEROX = 54, 10, 10
MITO4_CLOSE = 0.80                  # R4'ten süren mitokondrinin kapanışı: uç, sınırdaki yarı eninin bu katı kadar ötede (yarım elips)
IF_RAYS = 13                        # çekirdekten hücre kabuğuna uzanan ara filamentler
IF_CAGE = 6                         # çekirdeğin çevresindeki kafesin yayları
SECRETION_NM = (4150.0, 4800.0, 5500.0)      # salgı yolundaki taşıyıcıların karbona uzaklığı
VILLI_DEG = (41.0, 44.5, 48.5, 52.0, 71.0, 101.0, 105.0, 109.5, 113.0, 149.0, 158.5, 162.0, 21.0, 17.0)


def place(th, d):
    """(θ, karbona uzaklık nm) → (x, y, yarıçap px, ölçek px/nm)."""
    r = rad_px(d)
    x, y = oc.pol(r, th)
    return x, y, r, scale(r)


def shell_path(off_nm, th0, th1, step=0.2):
    """Çekirdek zarına koşut kabuğun (zardan off_nm uzakta, gerçek geometri) θ aralığındaki yolu."""
    n = max(2, int(abs(th1 - th0) / step))
    return [oc.pol(shell_r(th0 + (th1 - th0) * i / n, NUC_RADIUS_NM + off_nm), th0 + (th1 - th0) * i / n) for i in range(n + 1)]


def centrosome():
    """Sentrozom: R4'ün ikinci mikrotübülünün (owl_r4.MT_LINES[1]) üstünde, karbona CENTROSOME_D_NM uzakta."""
    if "cen" not in _SCENE:
        p2, psi2 = r4.MT_LINES[1]
        th = NEAR_DEG + psi2 + math.degrees(math.acos(p2 / CENTROSOME_D_NM))
        x, y, r, s = place(th, CENTROSOME_D_NM)
        _SCENE["cen"] = {"th": th, "d": CENTROSOME_D_NM, "x": x, "y": y, "r": r, "s": s, "real": real(th, CENTROSOME_D_NM)}
    return _SCENE["cen"]


def _ray(c, phi, r_out):
    """Sentrozomdan çıkan düz mikrotübül (gerçek uzayda doğru): c noktasından φ yönünde; çekirdeğe varırsa orada, yoksa
    hücre kabuğunda biter. Karbona 1 µm'den fazla yaklaşan (R4'e giren) ışın çizilmez."""
    u = (math.cos(math.radians(phi)), math.sin(math.radians(phi)))
    if abs(c[0] * u[1] - c[1] * u[0]) < D_IN_NM + 40.0 and (c[0] * u[0] + c[1] * u[1]) < 0.0:
        return None
    w = (c[0] - NUC_C[0], c[1] - NUC_C[1])
    b = w[0] * u[0] + w[1] * u[1]

    def hit(rad):
        disc = b * b - (w[0] ** 2 + w[1] ** 2 - rad * rad)
        if disc < 0.0:
            return None
        ts = [t for t in (-b - math.sqrt(disc), -b + math.sqrt(disc)) if t > 1.0]
        return min(ts) if ts else None

    t_nuc, t_out = hit(NUC_RADIUS_NM + 60.0), hit(r_out)
    if t_out is None:
        return None
    end, t_end = ("env", t_nuc - 20.0) if (t_nuc is not None and t_nuc < t_out) else ("cortex", t_out)
    if t_end < 500.0:
        return None
    n = max(8, int(t_end / 40.0))
    return {"phi": phi, "u": u, "len": t_end, "end": end, "pts": [(c[0] + u[0] * t_end * i / n, c[1] + u[1] * t_end * i / n) for i in range(n + 1)]}


def along(pts, t_nm):
    """Gerçek uzaydaki yol üzerinde, başlangıçtan t_nm uzaktaki nokta."""
    acc = 0.0
    for a, b in zip(pts, pts[1:]):
        h = math.dist(a, b)
        if acc + h >= t_nm:
            f = (t_nm - acc) / h
            return a[0] + (b[0] - a[0]) * f, a[1] + (b[1] - a[1]) * f
        acc += h
    return pts[-1]


def ray_dir(x, y):
    """Bu noktadan geçen, sentrozomdan çıkan ışının haritadaki yönü (rad). Organeller mikrotübüller boyunca dizilir."""
    c = centrosome()["real"]
    X, Y = real_of(x, y)
    h = math.hypot(X - c[0], Y - c[1]) or 1.0
    ux, uy = (X - c[0]) / h, (Y - c[1]) / h
    ax, ay = map_of(X - 40.0 * ux, Y - 40.0 * uy)
    bx, by = map_of(X + 40.0 * ux, Y + 40.0 * uy)
    return math.atan2(by - ay, bx - ax)


def _capsule(axis, open_start=False):
    """Boru biçimli organelin (mitokondri) ekseni → [(x, y, yarı en px, teğet x, teğet y, yol boyu px)]; uçlar yuvarlak
    (open_start: baş ucu açık kalır; R4'ten süren gövde)."""
    cum = [0.0]
    for a, b in zip(axis, axis[1:]):
        cum.append(cum[-1] + math.dist(a, b))
    L = cum[-1]
    out = []
    for i, (x, y) in enumerate(axis):
        a, b = axis[max(0, i - 1)], axis[min(len(axis) - 1, i + 1)]
        h = math.dist(a, b) or 1.0
        hw = 0.5 * MITO_W_NM * scale(_rad(x, y))
        t = (L - cum[i]) if open_start else min(cum[i], L - cum[i])
        if t < hw:
            hw *= math.sqrt(max(0.0, 1.0 - (1.0 - t / hw) ** 2))
        out.append((x, y, hw, (b[0] - a[0]) / h, (b[1] - a[1]) / h, cum[i]))
    return out


def _mito_axis(x, y, ang, len_nm, rng, bend):
    """Eksen: (x, y)'den ang yönünde 3 px'lik adımlarla; gerçek boy dolana dek. Hafifçe kıvrılır."""
    pts, L = [(x, y)], 0.0
    while L < len_nm:
        s = scale(_rad(x, y))
        x, y = x + 3.0 * math.cos(ang), y + 3.0 * math.sin(ang)
        ang += bend + rng.gauss(0.0, 0.03)
        L += 3.0 / s
        pts.append((x, y))
    return pts


def cyto():
    """Sitoplazmanın yerleşimi: sentrozom ve mikrotübüller, Golgi, iki yol, organeller, ER, ara filamentler, ribozomlar."""
    if "cyto" in _SCENE:
        return _SCENE["cyto"]
    rng = random.Random(SEED + 4)
    S = {}
    taken = r1._Hash(26.0)                                    # organellerin kapladığı yer: (x, y, yarıçap, tür)
    cortex_r = CELL_RADIUS_NM - CORTEX_NM

    def in_cyto(x, y, pad_nm=0.0):
        """Sitoplazmada mı (iki zardan da pad_nm çizim nm'si uzakta)."""
        X, Y = real_of(x, y)
        q = rho(X, Y)
        return NUC_RADIUS_NM < q < CELL_RADIUS_NM and side("env", x, y) > pad_nm and side("mem", x, y) < -(CORTEX_NM + pad_nm)

    def free(x, y, R, pad=2.5):
        return not taken.hit(x, y, R + pad, R + 70.0)

    # --- RNA ipliğinin R5'teki yolu (owl_seam.rna5: sınırı aşıp RNA_SHEET kesesinin çekirdeğe bakan yüzüne oturur): organeller üstüne konmaz
    off_rna = next(q[1] for q in ER_SHEETS if q[0] == RNA_SHEET)
    for th in _frange(seam.RNA5_END_DEG - 0.6, seam.RNA5_TURN[-1][0] + 0.61, 0.4):
        x, y = oc.pol(shell_r(th, NUC_RADIUS_NM + off_rna) - 3.0, th)
        taken.add(x, y, 7.5, "RNA")
    for (th, r) in seam.RNA5_TURN:
        if r >= R_IN:
            taken.add(*oc.pol(r, th), 7.5, "RNA")

    # --- sentrozom
    cen = centrosome()
    S["cen"] = cen
    taken.add(cen["x"], cen["y"], PCM_NM * cen["s"] * 0.8, "CEN")
    a = math.radians(cen["th"] + 28.0)                        # ana sentriyol (yandan) ve ona dik yavru sentriyol (uçtan)
    cl, cw = CENTRIOLE_NM[1] * cen["s"], CENTRIOLE_NM[0] * cen["s"]
    S["centrioles"] = {"mother": (cen["x"] - 0.20 * cl * math.cos(a), cen["y"] - 0.20 * cl * math.sin(a), a),
                       "daughter": (cen["x"] + 0.62 * cl * math.cos(a) + 0.10 * cl * math.sin(a), cen["y"] + 0.62 * cl * math.sin(a) - 0.10 * cl * math.cos(a)),
                       "len": cl, "wid": cw}

    # --- mikrotübül yıldızı (gerçek geometri)
    rays = {}
    for phi in MT_RAYS:
        key = "sec" if phi is None else ("endo" if phi == RAY_ENDO else f"{phi:.0f}")
        ry = _ray(cen["real"], cen["th"] if phi is None else phi, cortex_r)
        if ry:
            rays[key] = ry
    S["rays"] = rays
    extra = []
    for (alpha, off, half) in MT_EXTRA:                       # kesiti çaprazlayan düz mikrotübüller: çekirdeğe teğet doğrular
        q = NUC_RADIUS_NM + off
        foot = (NUC_C[0] + q * math.cos(math.radians(alpha)), NUC_C[1] + q * math.sin(math.radians(alpha)))
        t = (-math.sin(math.radians(alpha)), math.cos(math.radians(alpha)))
        n = int(2.0 * half / 40.0)
        extra.append({"half": half, "pts": [(foot[0] + t[0] * (-half + 2.0 * half * i / n), foot[1] + t[1] * (-half + 2.0 * half * i / n)) for i in range(n + 1)]})
    S["mt_extra"] = extra
    r4_lines = []                                             # R4'ün iki mikrotübülü R5'te sürer (owl_r4.MT_LINES; aynı doğrular)
    for k, (p_nm, psi0) in enumerate(r4.MT_LINES):
        nd = math.radians(NEAR_DEG + psi0)
        foot, t = (p_nm * math.cos(nd), p_nm * math.sin(nd)), (-math.sin(nd), math.cos(nd))
        for sgn in (1.0, -1.0):
            pts, a_nm = [], math.sqrt(max(0.0, (0.92 * D_IN_NM) ** 2 - p_nm ** 2))
            while True:
                q = (foot[0] + sgn * a_nm * t[0], foot[1] + sgn * a_nm * t[1])
                if rho(*q) > cortex_r or rho(*q) < NUC_RADIUS_NM + 60.0:
                    break
                if k == 1 and sgn > 0.0 and math.hypot(*q) > CENTROSOME_D_NM:      # ikincisi sentrozomda biter (ötesi yıldızın bir ışınıdır)
                    break
                pts.append((q[0], q[1], a_nm))
                a_nm += 40.0
            if len(pts) > 3:
                r4_lines.append({"k": k, "sgn": sgn, "p": p_nm, "pts": pts})
    S["r4_lines"] = r4_lines

    # --- Golgi şeridi: sentrozomun dış yanında; giriş yüzü (cis) sentrozoma, çıkış yüzü (trans) hücre zarına bakar
    gx, gy, gr, gs = place(cen["th"], GOLGI_D_NM)
    w = GOLGI_W_NM * gs
    gap = 0.20 * w
    span = GOLGI_STACKS * w + (GOLGI_STACKS - 1) * gap
    stacks = []
    for i in range(GOLGI_STACKS):
        off = -0.5 * span + i * (w + gap) + 0.5 * w
        thi = cen["th"] + math.degrees(off / gr)
        rr = gr + (2.2 * math.cos(1.9 * i + 0.6))
        cx, cy = oc.pol(rr, thi)
        aa = math.radians(thi)
        st = {"x": cx, "y": cy, "ur": (math.cos(aa), math.sin(aa)), "ut": (-math.sin(aa), math.cos(aa)), "w": w * (0.92 + 0.14 * rng.random()), "th": thi, "r": rr}
        stacks.append(st)
        for q in (-0.36, 0.0, 0.36):
            taken.add(cx + q * st["w"] * st["ut"][0], cy + q * st["w"] * st["ut"][1], 0.5 * GOLGI_N * GOLGI_PITCH_PX + 3.0, "GOLGI")
    S["golgi"] = {"x": gx, "y": gy, "r": gr, "s": gs, "w": w, "stacks": stacks, "th": cen["th"]}

    # --- salgı yolu: Golgi'nin çıkış yüzünden hücre zarına, bir mikrotübül boyunca taşıyıcılar; sonuncusu zarla kaynaşır
    sec = []
    for d in SECRETION_NM:
        x, y, r, s = place(cen["th"] + rng.uniform(-0.18, 0.18), d)
        sec.append({"x": x, "y": y, "r": r, "s": s, "R": 0.5 * CARRIER_NM * s})
        taken.add(x, y, 0.5 * CARRIER_NM * s + 1.0, "VES")
    S["secretion"] = sec
    S["exo"] = {"th": cen["th"], "sig": curve("mem")["sig_of"](cen["th"])}

    # --- içe alım yolu: zardaki kaplı çukur → kaplı kesecik → erken endozom → geç endozom → lizozom (mikrotübül boyunca merkeze)
    endo = {}
    ry = rays.get("endo")
    if ry:
        for key, frac, size in (("ccv", 0.955, CCV_NM), ("ee", 0.80, EE_NM), ("mvb", 0.52, MVB_NM), ("lyso", 0.27, LYSO_NM)):
            X, Y = along(ry["pts"], frac * ry["len"])
            x, y = map_of(X, Y)
            r = _rad(x, y)
            s = scale(r)
            nrm = ry_normal(ry, X, Y)
            off = (0.5 * size * s + 1.6) * (1.0 if key in ("ee", "lyso") else -1.0)        # mikrotübülün yanında, sırayla iki yanda
            x, y = x + off * nrm[0], y + off * nrm[1]
            endo[key] = {"x": x, "y": y, "r": r, "s": s, "R": 0.5 * size * s}
            taken.add(x, y, 0.5 * size * s + 1.0, "ENDO")
        X, Y = ry["pts"][-1]
        px, py = map_of(X, Y)
        endo["pit"] = {"th": oc.to_polar(px, py)[1]}
    S["endo"] = endo

    # --- lizozomlar: çoğu sentrozomun ve Golgi'nin çevresinde (çekirdeğin yanında)
    lysos = []
    guard = 0
    while len(lysos) < N_LYSO and guard < 4000:
        guard += 1
        near = len(lysos) < 7
        th = cen["th"] + rng.uniform(-17.0, 17.0) if near else rng.choice((rng.uniform(15.0, 110.0), rng.uniform(150.0, 185.0)))
        d = rng.uniform(1750.0, 3900.0) if near else rng.uniform(1900.0, 4200.0)
        x, y, r, s = place(th, d)
        R = 0.5 * LYSO_NM * s * rng.uniform(0.88, 1.15)
        if in_cyto(x, y, 120.0) and free(x, y, R, 4.0):
            lysos.append({"x": x, "y": y, "r": r, "s": s, "R": R})
            taken.add(x, y, R + 1.0, "LYSO")
    S["lysos"] = lysos

    # --- mitokondriler: ilki R4'teki ucun gövdesi; ötekiler mikrotübüller boyunca, çekirdeğin çevresinde daha sık
    mitos = []
    M4 = r4.layout()["mito"]
    r0 = R_IN + HAND_LO - 1.0                                 # R4'te ucu görülen mitokondri kısa bir mitokondridir: öbür ucu dikişte kapanır
    r_far = r0 + MITO4_CLOSE * M4["hw"](r0)
    cap4, prev, acc = [], None, 0.0
    for r in _frange(r0, r_far + 0.01, 1.5):
        x, y = M4["xy"](r, 0.0)
        if prev is not None:
            acc += math.dist(prev, (x, y))
        u = min(1.0, (r - r0) / (r_far - r0))
        ex, ey = M4["xy"](r + 1.0, 0.0)
        h = math.dist((x, y), (ex, ey)) or 1.0
        cap4.append((x, y, M4["hw"](r) * math.sqrt(max(0.0, 1.0 - u * u)), (ex - x) / h, (ey - y) / h, acc))
        prev = (x, y)
    mitos.append({"axis": [(c[0], c[1]) for c in cap4], "cap": cap4, "r4": True})
    for (px, py, hw, _a, _b, _c) in cap4[::2]:
        taken.add(px, py, max(2.0, hw), "MITO")
    guard = 0
    while len(mitos) < N_MITO and guard < 30000:
        guard += 1
        u = rng.random()
        th = rng.uniform(-22.0, 202.0) if u < 0.86 else (rng.uniform(202.0, 262.0) if u < 0.93 else rng.uniform(278.0, 338.0))
        d = 1750.0 * (8800.0 / 1750.0) ** (rng.random() ** 1.25)
        x, y, r, s = place(th, d)
        if not in_cyto(x, y, 140.0):
            continue
        ang = ray_dir(x, y) + rng.gauss(0.0, 0.45) + (math.pi if rng.random() < 0.5 else 0.0)
        axis = _mito_axis(x, y, ang, rng.triangular(MITO_LEN_NM[0], MITO_LEN_NM[1], 2100.0), rng, rng.gauss(0.0, 0.022))
        cap = _capsule(axis)
        if any(not in_cyto(px, py, 110.0 + hw / max(1e-6, scale(_rad(px, py)))) for (px, py, hw, _a, _b, _c) in cap[::2]):
            continue
        if any(not free(px, py, hw, 3.5) for (px, py, hw, _a, _b, _c) in cap):
            continue
        if any(_rad(px, py) < R_IN + SEAM_T - 4.0 for (px, py, _h, _a, _b, _c) in cap):      # dikiş kuşağı R4'ten gelenlere kalır
            continue
        mitos.append({"axis": axis, "r4": False})
        for (px, py, hw, _a, _b, _c) in cap[::2]:
            taken.add(px, py, max(2.0, hw), "MITO")
    S["mitos"] = mitos

    # --- peroksizomlar: dağınık
    perox = []
    guard = 0
    while len(perox) < N_PEROX and guard < 6000:
        guard += 1
        th = rng.uniform(-20.0, 200.0)
        d = 2000.0 * (8200.0 / 2000.0) ** rng.random()
        x, y, r, s = place(th, d)
        R = 0.5 * PEROX_NM * s * rng.uniform(0.85, 1.2)
        if in_cyto(x, y, 150.0) and free(x, y, R, 5.0) and all(math.hypot(x - q["x"], y - q["y"]) > 150.0 for q in perox):
            perox.append({"x": x, "y": y, "r": r, "s": s, "R": R})
            taken.add(x, y, R + 1.0, "PEROX")
    S["perox"] = perox

    # --- ER keseleri
    sheets = {}
    L4 = r4.layout()
    for name, (th_end, off_far) in (("ER4", (197.0, 235.0)), ("ER1", (346.5, 520.0))):       # R4'ün iki kesesi R5'te sürer
        pts4 = [p for p in L4["sheets"][name]["pts"]]
        Lp = pts4[-1][4]
        x1, y1 = pts4[-1][:2]
        r1_, th1 = oc.to_polar(x1, y1)
        X, Y = real_of(x1, y1)
        off0 = rho(X, Y) - NUC_RADIUS_NM                      # R4'teki ucun zardan gerçek uzaklığı
        sgn = 1.0 if name == "ER4" else -1.0
        th_e = th_end if name == "ER4" else th_end - 360.0 if th1 < 180.0 else th_end
        n = max(8, int(abs(th_e - th1) / 0.2))
        cont = []
        for i in range(1, n + 1):
            u = i / n
            th = th1 + (th_e - th1) * u
            off = off0 + (off_far - off0) * smooth(min(1.0, u * 2.2))
            cont.append(oc.pol(shell_r(th, NUC_RADIUS_NM + off), th))
        sheets[name] = {"r4": [(p[0], p[1], p[4] / Lp) for p in pts4 if p[4] >= 0.55 * Lp], "pts": cont, "ends": ("r4", "cap")}
    for (name, off, th0, th1) in ER_SHEETS:
        sheets[name] = {"r4": [], "pts": shell_path(off, th0, th1), "ends": ("cap", "cap"), "off": off, "th": (th0, th1)}
    for name, sh in sheets.items():
        for (x, y) in sh["pts"][::6]:
            taken.add(x, y, 0.5 * ER_LUMEN_NM * scale(_rad(x, y)) + 3.0, "ERS")
    S["sheets"] = sheets

    # --- ER boru ağı: çevrede, üç yollu kavşaklarla (şematik örgü; göz açıklığı ER_MESH_NM)
    # Rastgele, aralıklı noktaların Voronoi örgüsü: gözler çokgen, her kavşakta tam üç boru buluşur.
    nodes = []
    H = r1._Hash(40.0)
    for _ in range(22000):
        th = rng.uniform(-30.0, 210.0) if rng.random() < 0.88 else rng.uniform(210.0, 330.0)
        d = 1650.0 * (10400.0 / 1650.0) ** rng.random()
        x, y, r, s = place(th, d)
        pitch = ER_MESH_NM * s
        X, Y = real_of(x, y)
        q = rho(X, Y)
        if not (NUC_RADIUS_NM - 300.0 < q < CELL_RADIUS_NM + 500.0) or r > R_OUT + 30.0:      # kenar gözleri kapansın diye biraz taşar
            continue
        if any(math.hypot(x - px, y - py) < 0.5 * (pitch + pp) for (px, py, pp, _t) in H.near(x, y, pitch + 60.0)):
            continue
        H.add(x, y, pitch, len(nodes))
        nodes.append((x, y, pitch))
    edges = []
    share = {}
    for (tri, cc) in _delaunay([(n_[0], n_[1]) for n_ in nodes]):
        for e in ((tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])):
            share.setdefault((min(e), max(e)), []).append(cc)
    for (a_, b_), ccs in share.items():
        if len(ccs) != 2:
            continue
        (x0, y0), (x1, y1) = ccs
        L = math.hypot(x1 - x0, y1 - y0)
        pm = 0.5 * (nodes[a_][2] + nodes[b_][2])
        if L < 0.12 * pm or L > 1.5 * pm:
            continue
        if not (in_cyto(x0, y0, 70.0) and in_cyto(x1, y1, 70.0) and in_cyto(0.5 * (x0 + x1), 0.5 * (y0 + y1), 70.0)):
            continue
        edges.append((x0, y0, x1, y1, rng.uniform(-0.13, 0.13)))
    S["net"] = {"nodes": nodes, "edges": edges}

    # --- ara filamentler (vimentin): çekirdeğin çevresinde kafes, oradan hücre kabuğuna dalgalı lifler (gerçek uzayda)
    ifs = []
    for k in range(IF_RAYS):
        alpha = 360.0 * (k + rng.uniform(0.15, 0.85)) / IF_RAYS
        drift = rng.uniform(-24.0, 24.0)
        amp, wl, ph = rng.uniform(110.0, 240.0), rng.uniform(1100.0, 1900.0), rng.random() * 6.283
        q0, q1 = NUC_RADIUS_NM + rng.uniform(140.0, 380.0), cortex_r - 30.0
        pts = []
        n = int((q1 - q0) / 40.0)
        for i in range(n + 1):
            u = i / n
            q = q0 + (q1 - q0) * u
            a = math.radians(alpha + drift * u * u)
            lat = amp * math.sin(2.0 * math.pi * (q - q0) / wl + ph) * min(1.0, 4.0 * u) * min(1.0, 5.0 * (1.0 - u))
            pts.append((NUC_C[0] + q * math.cos(a) - lat * math.sin(a), NUC_C[1] + q * math.sin(a) + lat * math.cos(a)))
        ifs.append({"kind": "ray", "pts": pts})
    for k in range(IF_CAGE):
        a0 = 360.0 * (k + rng.random()) / IF_CAGE
        span = rng.uniform(26.0, 44.0)
        q0 = NUC_RADIUS_NM + rng.uniform(120.0, 300.0)
        amp, wl, ph = rng.uniform(50.0, 110.0), rng.uniform(900.0, 1500.0), rng.random() * 6.283
        pts = []
        n = int(math.radians(span) * q0 / 40.0)
        for i in range(n + 1):
            a = math.radians(a0 + span * i / n)
            q = q0 + amp * math.sin(2.0 * math.pi * (math.radians(span * i / n) * q0) / wl + ph)
            pts.append((NUC_C[0] + q * math.cos(a), NUC_C[1] + q * math.sin(a)))
        ifs.append({"kind": "cage", "pts": pts})
    S["ifs"] = ifs

    # --- serbest ribozomlar: dikişte R4'ün sıklığıyla (küçülerek), ötesinde toz
    ribo = []
    Hr = r1._Hash(14.0)
    for _ in range(26000):
        th = rng.uniform(0.0, 360.0)
        rr = math.sqrt(rng.random() * ((R_OUT + 10.0) ** 2 - (R_IN + HAND_LO) ** 2) + (R_IN + HAND_LO) ** 2)
        x, y = oc.pol(rr, th)
        if not in_cyto(x, y, 34.0):
            continue
        s = scale(rr)
        pitch = max(8.0, 2.25 * RIBO_NM * s) * (1.0 if rr < R_IN + SEAM_T else 1.0 + 0.5 * smooth((rr - R_IN - SEAM_T) / 60.0))
        if any(math.hypot(x - px, y - py) < 0.5 * (pitch + pp) for (px, py, pp, _t) in Hr.near(x, y, pitch + 12.0)):
            continue
        if taken.hit(x, y, 0.5 * RIBO_NM * s + 1.5, 60.0):
            continue
        Hr.add(x, y, pitch, None)
        if rng.random() < r4.FREE_RIBO:
            ribo.append((x, y, rr, s))
    S["ribo"] = ribo

    S["taken"] = taken
    _SCENE["cyto"] = S
    return S


def _delaunay(pts):
    """Delaunay üçgenlemesi (Bowyer–Watson; saf Python, birkaç yüz nokta için yeter). Döner: [((i, j, k), çevrel merkez)]."""
    n = len(pts)
    xs, ys = [p[0] for p in pts], [p[1] for p in pts]
    mx, my, dm = 0.5 * (min(xs) + max(xs)), 0.5 * (min(ys) + max(ys)), 10.0 * max(max(xs) - min(xs), max(ys) - min(ys))
    P = list(pts) + [(mx - 2.0 * dm, my - dm), (mx, my + 2.0 * dm), (mx + 2.0 * dm, my - dm)]

    def circ(a, b, c):
        (ax, ay), (bx, by), (cx_, cy_) = P[a], P[b], P[c]
        d = 2.0 * (ax * (by - cy_) + bx * (cy_ - ay) + cx_ * (ay - by))
        if abs(d) < 1e-12:
            return (0.0, 0.0, -1.0)
        ux = ((ax * ax + ay * ay) * (by - cy_) + (bx * bx + by * by) * (cy_ - ay) + (cx_ * cx_ + cy_ * cy_) * (ay - by)) / d
        uy = ((ax * ax + ay * ay) * (cx_ - bx) + (bx * bx + by * by) * (ax - cx_) + (cx_ * cx_ + cy_ * cy_) * (bx - ax)) / d
        return (ux, uy, (ax - ux) ** 2 + (ay - uy) ** 2)

    tris = {(n, n + 1, n + 2): circ(n, n + 1, n + 2)}
    for i in range(n):
        x, y = P[i]
        bad = [t for t, (cx_, cy_, rr) in tris.items() if (x - cx_) ** 2 + (y - cy_) ** 2 < rr]
        cnt = {}
        for t in bad:
            for e in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
                k = (min(e), max(e))
                cnt[k] = cnt.get(k, 0) + 1
            del tris[t]
        for (a, b), c in cnt.items():
            if c == 1:
                tris[(a, b, i)] = circ(a, b, i)
    return [(t, (cc[0], cc[1])) for t, cc in tris.items() if max(t) < n]


def _frange(a, b, step):
    out, v = [], a
    while v < b:
        out.append(v)
        v += step
    return out


def ry_normal(ry, X, Y):
    """Işının haritadaki birim normali, (X, Y) gerçek noktasında."""
    ax, ay = map_of(X - 40.0 * ry["u"][0], Y - 40.0 * ry["u"][1])
    bx, by = map_of(X + 40.0 * ry["u"][0], Y + 40.0 * ry["u"][1])
    h = math.hypot(bx - ax, by - ay) or 1.0
    return (by - ay) / h, -(bx - ax) / h


# ------------------------------------------------------------------ çizim: tuval ve kimlik kaydı
_BUILT = {}
_ID = {"key": None, "log": []}      # kimlik kaydı: çizilen her nokta ve ışık hangi öğeye ait (owl_kimlik.py okur)


def tag(key):
    """Bundan sonra çizilenler bu öğeye aittir (kimlik kaydı). Adsız çizim yapılmaz: anahtar yokken nokta eklenemez;
    anahtar kimlik tablosunda (IDENT) olmalıdır."""
    if key is not None and key not in IDENT:
        raise KeyError(f"R5: kimlik tablosunda olmayan anahtar: {key}")
    _ID["key"] = key


class _Stip(oc.Stipple):
    """Nokta katmanı; her noktayı kimlik kaydına da yazar."""

    def add(self, x, y, r, fill, op=1.0):
        if _ID["key"] is None:
            raise RuntimeError("R5: adsız nokta (tag() çağrılmadan çizim)")
        if op < 0.03:
            return
        oc.Stipple.add(self, x, y, r, fill, op)
        _ID["log"].append((round(x, 1), round(y, 1), round(r, 2), _ID["key"], 0))


def _canvas():
    cv = r2.Canvas()
    cv.st = _Stip(r_step=0.1, op_step=0.05, by_radius=True)
    return cv


def _mark(where, key, place, pts):
    """Yer denetimi için kayıt (owl_check): öğe hangi bölgede çizildi ("nuc" çekirdekte, "env" çekirdek zarında,
    "cyt" sitoplazmada, "pm" hücre zarında, "out" hücre dışında) ve örnek noktaları (en çok 60)."""
    pts = [(q[0], q[1]) for q in pts]
    if not pts:
        return
    step = max(1, len(pts) // 60)
    where.append({"key": key, "place": place, "n": len(pts), "pts": [(round(x, 1), round(y, 1)) for (x, y) in pts[::step]]})


def _seam_k(r, k):
    """Dikişte R4'ün parlaklığından (1) R5'teki sönük değere (k) geçiş: daha önce görülen öğeler için."""
    return 1.0 - (1.0 - k) * smooth((r - R_IN) / SEAM_T)


# ------------------------------------------------------------------ çizim: su, çekirdeğin içi
def _draw_haze(cv, rng, Q):
    """Su pusu: çekirdek sıvısı, sitozol ve hücre dışı sıvı. Her yerde en sönük."""
    n, guard = 0, 0
    lo_r, hi_r = R_IN + HAND_LO, R_OUT + BLEED_OUT
    while n < HAZE_N and guard < HAZE_N * 30:
        guard += 1
        rr = math.sqrt(rng.random() * (hi_r ** 2 - lo_r ** 2) + lo_r ** 2)
        if rng.random() > vis(rr):
            continue
        x, y = oc.pol(rr, rng.random() * 360.0)
        X, Y = real_of(x, y)
        q = rho(X, Y)
        tag("WATER_NUC" if q < NUC_RADIUS_NM else "WATER_CYT" if q < CELL_RADIUS_NM else "WATER_OUT")
        cv.st.add(x, y, rng.uniform(0.55, 0.95), r1.shade("H" if rng.random() < 0.2 else "O", rng.uniform(0.16, 0.40), 0.62),
                  rng.uniform(0.38, 0.68) * Q["haze"])
        n += 1
    return n


def _draw_chromatin(cv, rng, Q, where, stats):
    N = nucleus()
    n = 0
    for g in N["grains"] + N["periph"]:
        kd, kg = Q["ct0"] if g["t"] == 0 else Q["ct"]
        tag("CT_OURS" if g["t"] == 0 else "CT")
        n += _domain(cv, g, rng, kd, kg)
    n_rnp = 0
    tag("RNP")
    for (x, y, s) in N["chan"]:                               # kanallarda RNA-protein tanecikleri (R4'te görüldü): seyrek toz
        if rng.random() < 0.34:
            f = vis(_rad(x, y))
            col = RNA_COL if rng.random() < 0.6 else "#FFA07A"
            rad = max(0.75, min(1.5, 0.5 * rng.uniform(*r4.RNP_NM) * s))
            cv.st.add(x + rng.uniform(-2.0, 2.0), y + rng.uniform(-2.0, 2.0), rad, r2.shade(col, 0.45 + 0.35 * rng.random(), 0.96),
                      0.80 * f * Q["rnp"][0])
            if rad > 1.1:
                glow(cv, x, y, max(4.0, 2.8 * rad), col, 0.22 * f * Q["rnp"][1])
            n_rnp += 1
    stats.update(chromatin=n, grains=len(N["grains"]), periph=len(N["periph"]), rnp=n_rnp, territories=len(territories()))
    _mark(where, "CT_OURS", "nuc", [(g["x"], g["y"]) for g in N["grains"] if g["t"] == 0])
    _mark(where, "CT", "nuc", [(g["x"], g["y"]) for g in N["grains"] if g["t"] != 0])
    _mark(where, "CHROMATIN", "nuc", [(g["x"], g["y"]) for g in N["periph"]])
    _mark(where, "RNP", "nuc", [(x, y) for (x, y, s) in N["chan"][::3]])


def _draw_nucleolus(cv, rng, Q, where, stats):
    """Çekirdekçiğin gövdesi (gerçek geometri): tanecikli bileşen (R4'teki kenarın devamı) ve içine gömülü lifli
    merkezler; her lifli merkezi yoğun lifli bileşen sarar."""
    N = nucleus()
    n, pts = 0, []
    fcs = N["fcs"]
    r = max(R_IN + HAND_LO - 2.0, rad_px(NO_CENTRE_NM - NO_RADIUS_NM))
    r_far = rad_px(NO_CENTRE_NM + NO_RADIUS_NM) + 2.0
    half = math.degrees(math.asin(NO_RADIUS_NM / NO_CENTRE_NM)) + 2.0
    tag("NUCLEOLUS")
    while r < r_far:
        s = scale(r)
        sp = max(3.2, 1.45 * GC_GRANULE_NM * s) * (1.0 + 0.22 * smooth((r - R_IN) / SEAM_T))
        nn = int(math.radians(2.0 * half) * r / sp)
        off = rng.random()
        k = _seam_k(r, Q["gc"])
        for q in range(nn):
            th = NO_DEG - half + (q + off + rng.uniform(-0.45, 0.45)) * 2.0 * half / nn
            rr = r + rng.uniform(-0.45, 0.45) * sp
            no = r4.in_nucleolus(dist_nm(rr), th)
            f = vis(rr)
            if no < 0.0 or rng.random() > min(1.0, 0.25 + no / 40.0) * f:
                continue
            x, y = oc.pol(rr, th)
            if any(math.hypot(x - c["x"], y - c["y"]) < (0.5 * FC_NM + DFC_NM + 14.0) * c["s"] for c in fcs):
                continue
            rna = rng.random() < 0.62
            cv.st.add(x, y, max(1.0, min(1.9, 0.5 * GC_GRANULE_NM * s)) * (0.85 + 0.3 * rng.random()),
                      r2.shade(GC_COL[0] if rna else GC_COL[1], 0.42 + 0.42 * rng.random(), 0.96), 0.88 * f * k)
            pts.append((x, y))
            n += 1
            if rng.random() < 0.07:
                glow(cv, x, y, 17.0 * min(1.0, 0.55 + s / 0.15), GC_COL[0], 0.20 * f * k)
        r += 0.87 * sp
    n_fc = 0
    for c in fcs:                                             # lifli merkez (soluk; rDNA ve polimeraz I) ve çevresinde yoğun lifli bileşen
        x, y, s, f = c["x"], c["y"], c["s"], vis(c["r"])
        R_fc, w = 0.5 * FC_NM * s, DFC_NM * s
        tag("DFC")
        glow(cv, x, y, 1.9 * (R_fc + w), DFC_COL, 0.42 * f, strong=True)
        m = max(7, int(2.0 * math.pi * (R_fc + 0.5 * w) / 2.3))
        a0 = rng.random() * 6.283
        rings = 2 if w >= 3.0 else 1
        for q in range(m):                                    # yoğun lifli bileşen: sıkı, parlak bir halka (yeni rRNA)
            for ring in range(rings):
                a = a0 + 2.0 * math.pi * (q + 0.5 * ring) / m + rng.gauss(0.0, 0.08)
                rr = R_fc + w * ((ring + 0.5) / rings) + rng.gauss(0.0, 0.25)
                cv.st.add(x + rr * math.cos(a), y + rr * math.sin(a), 1.0 + 0.2 * rng.random(), r2.shade(DFC_COL, 0.58 + 0.34 * rng.random(), 1.0),
                          0.94 * f * Q["new"])
                n_fc += 1
        tag("FC")
        for _ in range(max(3, int(R_fc * R_fc / 2.6))):       # lifli merkezin içi: gevşek, soluk
            a, d = rng.random() * 6.283, R_fc * 0.86 * math.sqrt(rng.random())
            cv.st.add(x + d * math.cos(a), y + d * math.sin(a), 0.8, r2.shade(HIST if rng.random() < 0.3 else FC_COL, 0.55 + 0.3 * rng.random(), 1.0),
                      0.80 * f * Q["new"])
            n_fc += 1
        glow(cv, x, y, R_fc + 1.0, FC_COL, 0.30 * f)
    stats.update(nucleolus=n, fc=len(fcs), fc_dots=n_fc)
    _mark(where, "NUCLEOLUS", "nuc", pts)
    _mark(where, "FC", "nuc", [(c["x"], c["y"]) for c in fcs])
    _mark(where, "DFC", "nuc", [(c["x"] + (0.5 * FC_NM + 0.5 * DFC_NM) * c["s"], c["y"]) for c in fcs])


def _draw_speckles(cv, rng, Q, where, stats):
    """Çekirdek benekleri: kanallarda düzensiz tanecik kümeleri (20–25 nm tanecikler; RNA ve protein)."""
    n = 0
    tag("SPECKLE")
    for q in nucleus()["speckles"]:
        x, y, s, R, f = q["x"], q["y"], q["s"], q["R"], vis(q["r"])
        lobes = [(0.0, 0.0, R * 0.74)]
        for _ in range(4):
            a, d = rng.random() * 6.283, R * rng.uniform(0.38, 0.62)
            lobes.append((d * math.cos(a), d * math.sin(a), R * rng.uniform(0.36, 0.52)))
        sp = max(2.5, 2.3 * SPECKLE_GRAIN_NM * s)
        m = int(1.25 * R / sp) + 1
        for i in range(-m, m + 1):
            for j in range(-m, m + 1):
                px = i * sp + (0.5 * sp if j % 2 else 0.0) + rng.uniform(-0.3, 0.3) * sp
                py = j * sp * 0.87 + rng.uniform(-0.3, 0.3) * sp
                best = max((1.0 - math.hypot(px - lx, py - ly) / lr for (lx, ly, lr) in lobes), default=-1.0)
                if best <= 0.0 or rng.random() > min(1.0, 0.30 + 2.2 * best):
                    continue
                u = rng.random()
                col = SPECKLE_COL[0] if u < 0.55 else SPECKLE_COL[1] if u < 0.85 else SPECKLE_COL[2]
                cv.st.add(x + px, y + py, 0.95 + 0.3 * rng.random(), r2.shade(col, 0.5 + 0.4 * rng.random(), 1.0), 0.92 * f * Q["new"])
                n += 1
        for (lx, ly, lr) in lobes:
            glow(cv, x + lx, y + ly, 1.5 * lr, RNA_COL, 0.28 * f, strong=True)
    stats.update(speckles=len(nucleus()["speckles"]), speckle_dots=n)
    _mark(where, "SPECKLE", "nuc", [(q["x"], q["y"]) for q in nucleus()["speckles"]])


# ------------------------------------------------------------------ çizim: ribozom, çekirdek zarı
def _ribo(cv, x, y, et, er, s, f, rng, Q, rot=None):
    """Bir ribozom, bulunduğu yerin boyunda: dikişte R4'ün ribozom işareti, küçüldükçe iki nokta, sonra tek toz noktası."""
    px = RIBO_NM * s
    if px >= 3.3:
        q = ostyle._t(dot=0.80 - 0.25 * (1.0 - smooth((px - 3.3) / 1.2)), glow=0.0)
        return r4.draw_part(cv, "RIBO", x, y, et, er, 0.1 * s, rng, tone=0.5 + 0.5 * f, dot_px=2.3, lit=0.0, rot=rot, lift=0.5,
                            kdot=1.45, q=q, vis=f)
    k = Q["ribo"][0]
    if px >= 2.0:
        a = rng.random() * 6.283
        dx, dy = 0.26 * px * math.cos(a), 0.26 * px * math.sin(a)
        cv.st.add(x + dx, y + dy, max(0.7, 0.34 * px), r2.shade(r4.COL["RIBO"]["L"], 0.5 + 0.3 * rng.random(), 0.96), 0.86 * f * k)
        cv.st.add(x - dx, y - dy, max(0.6, 0.28 * px), r2.shade(r4.COL["RIBO"]["R"], 0.5 + 0.3 * rng.random(), 0.96), 0.86 * f * k)
        return 2
    cv.st.add(x, y, max(0.6, min(0.85, 0.5 * px)) * (0.9 + 0.2 * rng.random()), r2.shade(RIBO_COL, 0.42 + 0.34 * rng.random(), 0.96),
              0.84 * f * k)
    return 1


def _draw_envelope(cv, rng, Q, where, stats):
    """Çekirdek zarı (R4'te görüldü: sönük, yalın): iki zar ayrılabildiği sürece iki sıra, sonra tek çizgi; porlar
    küçüldükçe boncuk; dikişte lamina ve dış yüzdeki ribozomlar."""
    C, P = curve("env"), pores()
    NP = r4.parts()["NPC"]
    npc_nm = 0.1 * NP["size_A"]
    sigs = [p["sig"] for p in P]
    n_mem, n_lam, n_pore, n_rib = 0, 0, 0, 0
    lam_pts = []
    sig = 1.0
    nxt = rng.uniform(4.0, 12.0)
    while sig < C["length"] - 1.0:
        x, y, tx, ty, nx, ny, r, th = C["at"](sig)
        s, f = scale(r), vis(r)
        hp = 0.5 * PNS_NM * s
        k = _seam_k(r, Q["env"])
        sig += MEM_STEP
        if f <= 0.03:
            continue
        j = bisect.bisect_left(sigs, sig)
        near = min((abs(sig - P[i]["sig"]) - (P[i]["hole"] + 0.6 * P[i]["hp"]) for i in (j - 1, j) if 0 <= i < len(P)), default=9.0)
        if near < 0.0 and P[max(0, min(len(P) - 1, j))]["hole"] >= 1.2:
            continue                                          # porun ağzı
        if rng.random() > 0.25 + 0.75 * f:
            continue
        tag("ENVELOPE")
        if hp >= 0.9:
            for sgn in (-1.0, 1.0):
                n_mem += mem_dot(cv.st, x + sgn * hp * nx, y + sgn * hp * ny, f, rng, k)
            if int(sig / MEM_STEP) % max(2, int(0.9 * hp / MEM_STEP) + 1) == 0:
                glow(cv, x, y, max(2.2, 1.4 * hp), LIPID, 0.20 * f * k)
        else:
            n_mem += mem_dot(cv.st, x, y, f, rng, k, 1.0 + 0.25 * hp / 0.9)
        if s >= 0.060 and rng.random() < 0.8:                 # lamina: iç zarın altında (yalnız dikişte seçilir)
            tag("LAMINA")
            dep = (0.5 * PNS_NM + 0.5 * BILAYER_NM + 2.0 + r4.LAMINA_NM * rng.random()) * s
            cv.st.add(x - dep * nx, y - dep * ny, max(0.6, min(0.9, 0.5 * r4.LAMIN_W_NM * s + 0.1)),
                      r2.shade(LAMIN_COL, 0.42 + 0.34 * rng.random(), 0.95), min(0.96, 0.78 * f) * _seam_k(r, Q["lam"]))
            lam_pts.append((x - dep * nx, y - dep * ny))
            n_lam += 1
        nxt -= MEM_STEP
        if nxt <= 0.0 and near > (0.5 * RIBO_NM + 8.0) * s:  # dış zardaki ribozomlar
            nxt = rng.choice((1.0, 1.0, 1.12, 1.35, 2.5)) * max(3.6, (RIBO_NM + 6.0) * s)
            off = (0.5 * PNS_NM + 0.5 * BILAYER_NM + 1.5 + 0.47 * RIBO_NM) * s if hp >= 0.9 else 0.5 * RIBO_NM * s + 1.4
            tag("RIBO")
            n_rib += _ribo(cv, x + off * nx, y + off * ny, (-tx, -ty), (-nx, -ny), s, f, rng, Q)
    tag("NPC")
    for p in P:                                               # porlar
        s, f = p["s"], p["f"]
        if f <= 0.03:
            continue
        size = npc_nm * s
        kp = _seam_k(p["r"], Q["pore"])
        tx, ty, nx, ny = p["t"][0], p["t"][1], p["n"][0], p["n"][1]
        if size >= 8.0:                                       # dikişte R4'ün por işareti (aynı parça, küçülerek)
            ch = 0.05 * NP["measured"]["channel_diameter_A"] * s
            glow(cv, p["x"], p["y"], 1.25 * ch, r4.FG_COL, 0.40 * f * kp, strong=True)
            n_pore += r4.draw_part(cv, "NPC", p["x"], p["y"], (tx, ty), (nx, ny), 0.1 * s, rng, tone=0.4 + 0.6 * f, dot_px=1.3, lit=0.0,
                                   lift=0.36, kdot=1.3, soft=0.0, q=ostyle._t(dot=kp), vis=f)
        elif size >= 3.6:                                     # iki lob (porun zara gömülü halkasının kesiti) ve kanalda pus
            for sgn in (-1.0, 1.0):
                cv.st.add(p["x"] + sgn * 0.36 * size * tx, p["y"] + sgn * 0.36 * size * ty, max(0.8, 0.2 * size),
                          r2.shade(PORE_COL, 0.5 + 0.3 * rng.random(), 1.0), 0.9 * f * kp)
            cv.st.add(p["x"], p["y"], max(0.6, 0.13 * size), r2.shade(r4.FG_COL, 0.6, 1.0), 0.7 * f * kp)
            n_pore += 3
        else:                                                 # tek boncuk
            cv.st.add(p["x"], p["y"], max(0.9, 0.36 * size), r2.shade(PORE_COL, 0.5 + 0.3 * rng.random(), 1.0), 0.9 * f * kp)
            n_pore += 1
    stats.update(envelope=n_mem, lamina=n_lam, pores=len(P), pore_dots=n_pore, bound_ribosome_dots=n_rib)
    _mark(where, "ENVELOPE", "env", [C["at"](C["length"] * (q + 0.5) / 60.0)[:2] for q in range(60)])
    _mark(where, "NPC", "env", [(p["x"], p["y"]) for p in P])
    _mark(where, "LAMINA", "nuc", lam_pts)


# ------------------------------------------------------------------ çizim: hücre iskeleti
def _occluder(S):
    """Lif bu noktada bir organelin arkasında mı (lifler organellerin arkasından geçer)."""
    taken = S["taken"]

    def occ(x, y):
        for (px, py, pr, t) in taken.near(x, y, 34.0):
            if t not in ("ERS", "RNA") and math.hypot(x - px, y - py) < pr - 0.6:
                return True
        return False

    return occ


def _mt(cv, mp, rng, Q, occ, f_of=None, phase=0):
    """Düz bir mikrotübülün haritadaki yolu boyunca noktalar: dikişte R4'ün protofilament sıraları, ötesinde tek sıra.
    mp: tuval noktaları. f_of(yol payı, x, y) → ek görünürlük. Döner: (nokta sayısı, çizilen noktalar)."""
    MTm = r4.parts()["MT"]["measured"]
    line = r4.polyline(mp, 1.0)
    n, acc, q0, pts = 0, 3.1 * rng.random(), phase, []       # her lif kendi evresinde başlar: yan yana giden ışınların noktaları hizalanmaz
    m = max(1, len(line) - 1)
    for i, (x, y, tx, ty, sg) in enumerate(line):
        rr = _rad(x, y)
        s = scale(rr)
        w = 0.5 * MT_NM * s
        acc += 1.0
        if acc < (2.3 if w >= 1.0 else 3.1):
            continue
        acc = 0.35 * rng.random()
        q0 += 1
        f = vis(rr) * (f_of(i / m, x, y) if f_of else 1.0)
        if f <= 0.04 or occ(x, y):
            continue
        k = _seam_k(rr, Q["mt"])
        nx, ny = ty, -tx
        if w >= 1.0:
            rows = (-0.92, 0.0, 0.92) if w >= 1.5 else (-0.8, 0.8)
            for q, sn in enumerate(rows):
                if rng.random() > 0.30 + 0.70 * f:
                    continue
                edge = abs(sn) > 0.8
                cv.st.add(x + sn * w * nx + rng.gauss(0, 0.15), y + sn * w * ny + rng.gauss(0, 0.15),
                          max(0.85, min(1.4, 0.1 * MTm["monomer_bead_radius_A"] * s * 1.5)) * (0.88 if edge else 1.0),
                          r2.shade(MT_COL[(q0 + q) % 2], (0.44 if edge else 0.68) + 0.2 * rng.random(), 0.96), min(0.96, (0.70 if edge else 0.92) * f) * k)
                n += 1
        else:
            if rng.random() > 0.35 + 0.65 * f:
                continue
            cv.st.add(x + rng.gauss(0, 0.12), y + rng.gauss(0, 0.12), 0.74 + 0.12 * rng.random(), r2.shade(MT_COL[q0 % 2], 0.50 + 0.26 * rng.random(), 0.96),
                      min(0.96, 0.92 * f) * k)
            n += 1
        pts.append((x, y))
    return n, pts


def _draw_cytoskeleton(cv, rng, Q, where, stats):
    """Mikrotübül yıldızı (lif R4'te görüldü: sönük; yıldızın biçimi yeni) ve ara filamentler (R5'te ilk kez)."""
    S = cyto()
    occ = _occluder(S)
    cen = S["cen"]
    n_mt, mt_pts = 0, []
    tag("MT")
    pcm = PCM_NM * cen["s"] * 0.55
    for ph, (key, ry) in enumerate(S["rays"].items()):
        mp = [map_of(X, Y) for (X, Y) in ry["pts"]]

        def f_ray(u, x, y, ry=ry):                            # sentrozomun içinde belirir; çekirdeğe varan ışın orada söner
            f = smooth(math.hypot(x - cen["x"], y - cen["y"]) / pcm - 0.3)
            return f * (min(1.0, (1.0 - u) / 0.12) if ry["end"] == "env" else 1.0)

        k, pts = _mt(cv, mp, rng, Q, occ, f_ray, ph)
        n_mt += k
        mt_pts += pts
    for ex in S["mt_extra"]:                                  # kesiti çaprazlayanlar: iki ucu da sönerek biter
        k, pts = _mt(cv, [map_of(X, Y) for (X, Y) in ex["pts"]], rng, Q, occ, lambda u, x, y: min(1.0, u / 0.3, (1.0 - u) / 0.3) ** 0.8)
        n_mt += k
        mt_pts += pts
    for ln in S["r4_lines"]:                                  # R4'ün iki mikrotübülü: R4'ün söndüğü yerde R5 sürdürür
        a_hi = math.sqrt(r4.FIBRE_DMAX_NM ** 2 - ln["p"] ** 2)
        amap = [(map_of(X, Y), a) for (X, Y, a) in ln["pts"]]
        mp = [q[0] for q in amap]
        a0, a1 = ln["pts"][0][2], ln["pts"][-1][2]

        def f_line(u, x, y, a_hi=a_hi, a0=a0, a1=a1, ln=ln):
            a = math.sqrt(max(0.0, dist_nm(_rad(x, y)) ** 2 - ln["p"] ** 2))      # doğru üzerinde, en yakın yerden gerçek uzaklık (nm)
            f4 = 0.0 if a >= a_hi else min(1.0, (a_hi - a) / (0.30 * 2.0 * a_hi)) ** 0.8 * r4.vis(_rad(x, y))
            end = 1.0
            if ln["k"] == 0 and ln["sgn"] > 0.0:              # ilk mikrotübülün sol kolu sönerek biter (ucu kesit düzleminden çıkar)
                end = min(1.0, (1.0 - u) / 0.45) ** 0.9
            if ln["k"] == 1 and ln["sgn"] > 0.0:              # ikincisi sentrozoma varır
                end = smooth(math.hypot(x - cen["x"], y - cen["y"]) / pcm - 0.3)
            return (1.0 - f4 * hand(x, y)) * end

        k, pts = _mt(cv, mp, rng, Q, occ, f_line, 3)
        n_mt += k
        mt_pts += pts
    n_if, if_pts = 0, []
    tag("IF")
    for fl in S["ifs"]:
        line = r4.polyline([map_of(X, Y) for (X, Y) in fl["pts"] if math.hypot(X, Y) > 0.9 * D_IN_NM], 1.0)
        acc = 9.0
        m = max(1, len(line) - 1)
        for i, (x, y, tx, ty, sg) in enumerate(line):
            acc += 1.0
            if acc < 2.7:
                continue
            acc = 0.0
            rr = _rad(x, y)
            f = vis(rr) * smooth((rr - R_IN - 6.0) / 30.0) * min(1.0, (i / m) / 0.06, (1.0 - i / m) / 0.06)
            if f <= 0.05 or occ(x, y) or rng.random() > 0.3 + 0.7 * f:
                continue
            cv.st.add(x + rng.gauss(0, 0.14), y + rng.gauss(0, 0.14), 0.72 + 0.12 * rng.random(), r2.shade(IF_COL, 0.52 + 0.30 * rng.random(), 0.98),
                      0.88 * f * Q["new"])
            if_pts.append((x, y))
            n_if += 1
            if n_if % 7 == 0:
                glow(cv, x, y, 3.0, IF_COL, 0.10 * f)
    stats.update(microtubule=n_mt, intermediate_filament=n_if, rays=len(S["rays"]))
    _mark(where, "MT", "cyt", mt_pts[::3])
    _mark(where, "IF", "cyt", if_pts[::3])


# ------------------------------------------------------------------ çizim: ER ve ribozomlar
def _draw_er(cv, rng, Q, where, stats):
    """ER (zarı ve ribozomları R4'te görüldü: sönük): çekirdek zarına koşut pürüzlü keseler ve çevrede boru ağı."""
    S = cyto()
    occ = _occluder(S)
    n_mem, n_rib, pts_all = 0, 0, []
    X = seam.rna5()                                           # RNA ipliğinin oturduğu yüzde kesenin kendi ribozomları çizilmez (ipliğinkiler var)
    rna_ribo = [(x, y) for (x, y, _s) in X["ribo5"]] if X else []
    for name, sh in S["sheets"].items():
        path = [(x, y, u) for (x, y, u) in sh["r4"]] + [(x, y, None) for (x, y) in sh["pts"]]
        line = r4.polyline([(p[0], p[1]) for p in path], 1.0)
        n4 = len(sh["r4"])
        L4 = r4.polyline([(p[0], p[1]) for p in path[:max(2, n4)]], 1.0)[-1][4] if n4 >= 2 else 0.0
        nxt = {1: rng.uniform(3.0, 10.0), -1: rng.uniform(3.0, 10.0)}
        acc = 9.0
        for (x, y, tx, ty, sg) in line:
            rr = _rad(x, y)
            s = scale(rr)
            w = 0.5 * ER_LUMEN_NM * s
            f = vis(rr)
            if sg < L4:                                       # R4'ün çizdiği parça: R4 sönerken R5 belirir
                u = 0.55 + 0.45 * sg / max(1e-6, L4)
                f4 = min(1.0, (1.0 - u) / 0.30) ** 0.7 * r4.fade_out(rr)
                f *= 1.0 - f4 * hand(x, y)
            if occ(x, y):
                continue
            k = _seam_k(rr, Q["er"])
            nx, ny = ty, -tx
            acc += 1.0
            if acc >= 2.1 and f > 0.03 and rng.random() < 0.25 + 0.75 * f:
                acc = 0.0
                tag("ER")
                if w >= 0.9:
                    for sgn in (1.0, -1.0):
                        n_mem += mem_dot(cv.st, x + sgn * w * nx, y + sgn * w * ny, f, rng, k)
                    if int(sg) % 9 == 0:
                        glow(cv, x, y, max(2.5, 1.5 * w), LIPID, 0.20 * f * k)
                else:
                    n_mem += mem_dot(cv.st, x, y, f, rng, k, 1.0 + 0.2 * w / 0.9)
                pts_all.append((x, y))
            for sgn in (1, -1):                               # iki yüzde ribozomlar
                nxt[sgn] -= 1.0
                if nxt[sgn] <= 0.0:
                    nxt[sgn] = rng.choice((1.0, 1.0, 1.1, 1.25, 2.0)) * max(3.6, (RIBO_NM + 6.0) * s)
                    if f < 0.12:
                        continue
                    off = w + (0.5 * BILAYER_NM + 1.5 + 0.47 * RIBO_NM) * s if RIBO_NM * s >= 2.0 else w + 0.5 * RIBO_NM * s + 1.1
                    bx, by = x + sgn * off * nx, y + sgn * off * ny
                    if occ(bx, by) or any(abs(bx - qx) < 3.2 and abs(by - qy) < 3.2 for (qx, qy) in rna_ribo):
                        continue
                    tag("RIBO")
                    n_rib += _ribo(cv, bx, by, (-sgn * tx, -sgn * ty), (-sgn * nx, -sgn * ny), s, f, rng, Q)
        for end, idx, sgn in ((sh["ends"][0], 0, -1.0), (sh["ends"][1], -1, 1.0)):      # kesenin kapalı uçları
            if not line or end != "cap":
                continue
            x, y, tx, ty, sg = line[idx]
            rr = _rad(x, y)
            w = 0.5 * ER_LUMEN_NM * scale(rr)
            if w >= 0.9:
                tag("ER")
                for q in range(1, 4):
                    a = -0.5 * math.pi + math.pi * q / 4.0
                    n_mem += mem_dot(cv.st, x + sgn * w * math.cos(a) * tx + w * math.sin(a) * ty, y + sgn * w * math.cos(a) * ty - w * math.sin(a) * tx,
                                     vis(rr), rng, _seam_k(rr, Q["er"]))
    n_net, net_pts = 0, []
    N = S["net"]
    tag("ER_NET")
    for (x0, y0, x1, y1, bow) in N["edges"]:
        L = math.hypot(x1 - x0, y1 - y0)
        mx, my = 0.5 * (x0 + x1) - bow * (y1 - y0), 0.5 * (y0 + y1) + bow * (x1 - x0)
        m = max(2, int(L / 2.7))
        for q in range(m + 1):
            u = q / m
            x = (1 - u) * (1 - u) * x0 + 2 * u * (1 - u) * mx + u * u * x1
            y = (1 - u) * (1 - u) * y0 + 2 * u * (1 - u) * my + u * u * y1
            rr = _rad(x, y)
            f = vis(rr) * smooth((rr - R_IN - SEAM_T + 14.0) / 24.0)
            if f <= 0.05 or occ(x, y) or rng.random() > 0.3 + 0.7 * f:
                continue
            n_net += mem_dot(cv.st, x + rng.gauss(0, 0.15), y + rng.gauss(0, 0.15), f, rng, 0.82 * Q["er"], 1.0 if q in (0, m) else 0.80)
            net_pts.append((x, y))
    stats.update(er_sheets=n_mem, er_ribosome_dots=n_rib, er_net=n_net, er_nodes=len(N["nodes"]), er_edges=len(N["edges"]))
    _mark(where, "ER", "cyt", pts_all[::4])
    _mark(where, "ER_NET", "cyt", net_pts[::4])


def _draw_ribosomes(cv, rng, Q, where, stats):
    """Serbest ribozomlar ve polizomlar (R4'te görüldü): dikişte R4'ün işaretiyle küçülür, ötesinde sönük toz."""
    S = cyto()
    n, pts = 0, []
    tag("RIBO")
    for (x, y, rr, s) in S["ribo"]:
        f = vis(rr)
        if rng.random() > f:
            continue
        px = RIBO_NM * s
        if px < 2.0 and rng.random() < 0.16:                  # polizom: bir mRNA üzerinde dizili ribozomlar (küçük bir kıvrım)
            a, pitch = rng.random() * 6.283, max(1.9, 1.25 * px)
            qx, qy = x, y
            for q in range(rng.randint(4, 6)):
                n += _ribo(cv, qx, qy, r1.UP[0], r1.UP[1], s, f, rng, Q)
                a += rng.choice((-1.0, 1.0)) * (0.9 - 0.08 * q)
                qx, qy = qx + pitch * math.cos(a), qy + pitch * math.sin(a)
        else:
            n += _ribo(cv, x, y, r1.UP[0], r1.UP[1], s, f, rng, Q, rot=r1.rot_random(rng) if px >= 3.3 else None)
        if px < 3.3 and rng.random() < 0.55:                  # sitoplazma ribozomla doludur: tek tek seçilmeyenler sıcak bir pus olur
            glow(cv, x, y, rng.uniform(9.0, 15.0), RIBO_HAZE, Q["ribo"][1] * f * smooth((rr - R_IN) / SEAM_T))
        pts.append((x, y))
    stats.update(free_ribosomes=len(pts), free_dots=n)
    _mark(where, "RIBO", "cyt", pts[::5])


# ------------------------------------------------------------------ çizim: organeller
def _ring(cv, x, y, R, f, rng, k=1.0, big=1.0, step=1.9):
    """Zarla çevrili yuvarlak organelin kesiti: zar noktalarından bir çember. Döner: nokta sayısı."""
    m = max(5, int(2.0 * math.pi * R / step))
    a0 = rng.random() * 6.283
    for q in range(m):
        a = a0 + 2.0 * math.pi * q / m
        mem_dot(cv.st, x + R * math.cos(a), y + R * math.sin(a), f, rng, k, big)
    return m


def _fill(cv, x, y, R, col, f, rng, sp=2.3, v=(0.45, 0.85), rad=0.85, op=0.9, keep=1.0):
    """Organelin içi: sıkı tanecikler."""
    n, m = 0, int(R / sp) + 1
    for i in range(-m, m + 1):
        for j in range(-m, m + 1):
            px = i * sp + (0.5 * sp if j % 2 else 0.0) + rng.uniform(-0.3, 0.3) * sp
            py = j * sp * 0.87 + rng.uniform(-0.3, 0.3) * sp
            if math.hypot(px, py) > R or rng.random() > keep:
                continue
            cv.st.add(x + px, y + py, rad * (0.85 + 0.3 * rng.random()), r2.shade(col, v[0] + (v[1] - v[0]) * rng.random(), 1.0), op * f)
            n += 1
    return n


def _vesicle(cv, x, y, s, f, rng, coat=False, cargo=True, size_nm=VESICLE_NM):
    """Taşıma keseciği: zar noktası (büyükse küçük bir çember), içinde yük; kaplıysa çevresinde klatrin."""
    R = 0.5 * size_nm * s
    n = 0
    if R >= 2.4:
        n += _ring(cv, x, y, R, f, rng, 1.0, 0.95, 1.8)
        if cargo:
            for _ in range(max(1, int(R * R / 5.0))):
                a, d = rng.random() * 6.283, 0.6 * R * math.sqrt(rng.random())
                cv.st.add(x + d * math.cos(a), y + d * math.sin(a), 0.75, r2.shade(CARGO_COL, 0.6 + 0.3 * rng.random(), 1.0), 0.9 * f)
                n += 1
    else:
        cv.st.add(x, y, max(1.05, R + 0.25), r2.shade(LIPID, 0.62 + 0.26 * rng.random(), 0.98), 0.94 * f)
        n += 1
        if cargo and R >= 1.3:
            cv.st.add(x, y, 0.55, r2.shade(CARGO_COL, 0.7, 1.0), 0.9 * f)
            n += 1
    if coat:
        m = 6 if R < 2.4 else 9
        for q in range(m):
            a = 2.0 * math.pi * (q + 0.5 * rng.random()) / m
            cv.st.add(x + (R + 1.5) * math.cos(a), y + (R + 1.5) * math.sin(a), 0.6, r2.shade(CLATHRIN_COL, 0.6 + 0.3 * rng.random(), 1.0), 0.92 * f)
            n += 1
    glow(cv, x, y, max(3.2, 2.2 * R), LIPID, 0.20 * f)
    return n


def _draw_mito(cv, m, rng, Q):
    """Bir mitokondri: dış zar, iç zarın kıvrımları (kristalar), sıcak matriks. R4'teki ucun gövdesi dikişte R4'ün
    ayrıntısıyla (iç sınır zarı, çift çizgili kristalar, ATP sentaz başları) başlar ve küçülür."""
    cap = m.get("cap") or _capsule(m["axis"])               # R4'ten süren gövdenin başı açıktır: orada R4 sürdürür
    cum = [c[5] for c in cap]
    n = 0
    tag("MITO")
    left = [(x + hw * ty, y - hw * tx) for (x, y, hw, tx, ty, a) in cap]
    right = [(x - hw * ty, y + hw * tx) for (x, y, hw, tx, ty, a) in cap]
    outline = left + right[::-1] + ([] if m["r4"] else [left[0]])
    for (x, y, tx, ty, sg) in r4.polyline(outline, 1.9):
        rr = _rad(x, y)
        n += mem_dot(cv.st, x, y, vis(rr), rng, Q["new"], 1.05)
    for inset_px in ([1.0] if m["r4"] else []):               # iç sınır zarı: dış zardan ayrılabildiği sürece (dikişte)
        pts = []
        for (x, y, hw, tx, ty, a) in cap:
            d = MITO_IMS_NM * scale(_rad(x, y))
            if d >= 1.7 and hw > d + 1.0:
                pts.append((x, y, hw - d, tx, ty))
        for side_ in (1.0, -1.0):
            ln = [(x + side_ * h * ty, y - side_ * h * tx) for (x, y, h, tx, ty) in pts]
            if len(ln) >= 2:
                for (x, y, tx, ty, sg) in r4.polyline(ln, 2.0):
                    n += mem_dot(cv.st, x, y, vis(_rad(x, y)), rng, Q["new"], 0.9)
    L = cap[-1][5]
    a_next, q = (4.0 if m["r4"] else cap[1][5] + 0.9 * max(c[2] for c in cap)), 0
    while a_next < L - (5.0 if m["r4"] else 0.6 * max(c[2] for c in cap)):      # kristalar: eksene dik, iki yandan sırayla
        i = min(len(cap) - 1, bisect.bisect_left(cum, a_next))
        x, y, hw, tx, ty, a = cap[i]
        rr = _rad(x, y)
        s, f = scale(rr), vis(rr)
        pitch = max(3.3, CRISTA_PITCH_NM * s)
        a_next += pitch * rng.uniform(0.88, 1.18)
        q += 1
        if hw < 2.6 or f <= 0.04:
            continue
        sgn = 1.0 if q % 2 == 0 else -1.0
        reach = rng.uniform(1.15, 1.7)
        l0, l1 = sgn * 0.88 * hw, sgn * hw * (1.0 - reach)
        half = 0.5 * CRISTA_LUMEN_NM * s
        mm = max(2, int(abs(l1 - l0) / 1.9))
        for u in range(mm + 1):
            lat = l0 + (l1 - l0) * u / mm
            if half >= 0.9:                                   # yakında kristanın iki zarı ve üstünde ATP sentaz başları
                for wl in (-half, half):
                    n += mem_dot(cv.st, x + lat * ty + wl * tx, y - lat * tx + wl * ty, f, rng, Q["new"], 0.9)
                if rng.random() < 0.5:
                    sg2 = rng.choice((-1.0, 1.0))
                    cv.st.add(x + lat * ty + sg2 * (half + 5.5 * s + 1.0) * tx, y - lat * tx + sg2 * (half + 5.5 * s + 1.0) * ty,
                              max(0.8, min(1.7, 5.5 * s)), r2.shade(CRISTA_COL, 0.62 + 0.30 * rng.random(), 1.0), 0.94 * f)
                    n += 1
            else:                                             # uzakta tek sıra (zarı ve ATP sentazı birlikte)
                cv.st.add(x + lat * ty + rng.gauss(0, 0.15), y - lat * tx + rng.gauss(0, 0.15), 0.74, r2.shade(CRISTA_COL, 0.52 + 0.34 * rng.random(), 1.0),
                          0.86 * f)
                n += 1
    step = 0
    for (x, y, hw, tx, ty, a) in cap:                         # matriks: sıcak, yoğun
        step += 1
        if hw < 1.5:
            continue
        rr = _rad(x, y)
        f = vis(rr)
        if step % max(2, int(0.8 * hw / 3.0)) == 0:
            glow(cv, x, y, max(3.6, 1.12 * hw + 1.0), MATRIX_COL, 0.46 * f, strong=True)
        if rng.random() < 0.11 * hw:
            lat = rng.uniform(-0.8, 0.8) * hw
            cv.st.add(x + lat * ty, y - lat * tx, rng.uniform(0.7, 0.95), r2.shade(MATRIX_COL, 0.35 + 0.35 * rng.random(), 0.92), 0.62 * f)
            n += 1
    x, y, hw, tx, ty, a = cap[int(len(cap) * rng.uniform(0.3, 0.7))]      # mitokondri DNA'sı yumağı (R4'te görüldü)
    f = vis(_rad(x, y))
    lat = rng.uniform(-0.4, 0.4) * hw
    for _ in range(3 if hw < 9.0 else 8):
        cv.st.add(x + lat * ty + rng.gauss(0, 0.9), y - lat * tx + rng.gauss(0, 0.9), 0.75, r2.shade(DNA_COL, 0.5 + 0.3 * rng.random(), 0.95), 0.8 * f)
        n += 1
    return n, cap


def _draw_golgi(cv, rng, Q, where, stats):
    """Golgi şeridi: yan yana yığınlar; her yığın GOLGI_N yassı, çanak biçimli kese. Giriş yüzünde (cis) ER'den gelen
    kesecikler, çıkış yüzünde (trans) borumsu ağ ve tomurcuklanan taşıyıcılar; yığınlar borucuklarla bağlıdır."""
    G = cyto()["golgi"]
    n, pts = 0, []
    tag("GOLGI")
    prev_rim = None
    for st in G["stacks"]:
        f = vis(st["r"])
        ut, ur, w = st["ut"], st["ur"], st["w"]
        for k in range(GOLGI_N):
            wk = w * (1.0 - 0.07 * abs(k - 2.2))
            base = (k - 0.5 * (GOLGI_N - 1)) * GOLGI_PITCH_PX
            trans = k == GOLGI_N - 1
            m = max(6, int(wk / 1.8))
            for q in range(m + 1):
                u = q / m - 0.5
                if trans and rng.random() < 0.24:             # çıkış yüzü delikli ve borumsudur
                    continue
                rad = base + GOLGI_SAG * w * (4.0 * u * u - 0.5) + (0.5 * math.sin(7.0 * u + k) if trans else 0.0)
                x, y = st["x"] + ut[0] * u * wk + ur[0] * rad, st["y"] + ut[1] * u * wk + ur[1] * rad
                rim = abs(u) > 0.42
                n += mem_dot(cv.st, x, y, f, rng, Q["new"], 1.25 if rim else 0.98)
                if k >= 3 and not rim and rng.random() < 0.10:      # keselerin içinde olgunlaşan yük
                    cv.st.add(x + 0.9 * ur[0], y + 0.9 * ur[1], 0.6, r2.shade(CARGO_COL, 0.65, 1.0), 0.8 * f)
                    n += 1
            pts.append((st["x"] + ur[0] * base, st["y"] + ur[1] * base))
        for q in (-0.3, 0.0, 0.3):
            glow(cv, st["x"] + ut[0] * q * w, st["y"] + ut[1] * q * w, 0.62 * GOLGI_N * GOLGI_PITCH_PX + 2.0, LIPID, 0.26 * f)
        rim_l = (st["x"] - ut[0] * 0.5 * w, st["y"] - ut[1] * 0.5 * w)
        rim_r = (st["x"] + ut[0] * 0.5 * w, st["y"] + ut[1] * 0.5 * w)
        if prev_rim is not None:                              # komşu yığınları bağlayan borucuk
            L = math.dist(prev_rim, rim_l)
            for q in range(1, max(2, int(L / 2.0))):
                u = q / max(2, int(L / 2.0))
                n += mem_dot(cv.st, prev_rim[0] + (rim_l[0] - prev_rim[0]) * u, prev_rim[1] + (rim_l[1] - prev_rim[1]) * u + 0.8 * math.sin(6.3 * u),
                             f, rng, Q["new"], 0.85)
        prev_rim = rim_r
    tag("VESICLE")
    nv, ves = 0, []
    for st in G["stacks"]:                                    # kesecikler: giriş yüzünde ER'den gelenler, kenarlarda, çıkış yüzünde tomurcuklar
        f = vis(st["r"])
        ut, ur, w, s = st["ut"], st["ur"], st["w"], G["s"]
        half = 0.5 * GOLGI_N * GOLGI_PITCH_PX
        for _ in range(3):
            u, d = rng.uniform(-0.45, 0.45), half + rng.uniform(3.5, 9.5)
            ves.append((st["x"] + ut[0] * u * w - ur[0] * d, st["y"] + ut[1] * u * w - ur[1] * d, False))
        for sgn in (-1.0, 1.0):
            if rng.random() < 0.7:
                ves.append((st["x"] + sgn * ut[0] * (0.5 * w + 3.2) + ur[0] * rng.uniform(-3.0, 3.0),
                            st["y"] + sgn * ut[1] * (0.5 * w + 3.2) + ur[1] * rng.uniform(-3.0, 3.0), False))
        for q in range(2):
            u, d = rng.uniform(-0.4, 0.4), half + rng.uniform(3.0, 7.5)
            ves.append((st["x"] + ut[0] * u * w + ur[0] * d, st["y"] + ut[1] * u * w + ur[1] * d, q == 0 and rng.random() < 0.6))
        for (vx, vy, coat) in ves[nv:]:
            n += _vesicle(cv, vx, vy, s, f, rng, coat=coat)
        nv = len(ves)
    stats.update(golgi=n, golgi_vesicles=nv)
    _mark(where, "GOLGI", "cyt", pts)
    _mark(where, "VESICLE", "cyt", [(vx, vy) for (vx, vy, _c) in ves])
    return n


def _draw_centrosome(cv, rng, Q, where, stats):
    """Sentrozom: birbirine dik iki sentriyol (dokuz üçlü mikrotübül) ve çevresindeki madde. Ana sentriyol yandan,
    yavru sentriyol uçtan görünür."""
    S = cyto()
    cen, CT = S["cen"], S["centrioles"]
    f = vis(cen["r"])
    R = PCM_NM * cen["s"]
    n = 0
    tag("PCM")
    glow(cv, cen["x"], cen["y"], 1.3 * R, PCM_COL, 0.46 * f, strong=True)
    for _ in range(int(0.6 * R * R / 6.0)):                   # sentriyol çevresi madde: düzensiz iskele (ışıltılı), lifli ve katmanlı
        a, d = rng.random() * 6.283, R * math.sqrt(rng.random())
        cv.st.add(cen["x"] + d * math.cos(a), cen["y"] + d * math.sin(a), 0.6 + 0.2 * rng.random(), r2.shade(PCM_COL, 0.5 + 0.4 * rng.random(), 1.0),
                  (0.75 - 0.4 * d / R) * f)
        n += 1
    tag("CENTRIOLE")
    mx, my, a = CT["mother"]
    cl, cw = CT["len"], CT["wid"]
    ax, ay = math.cos(a), math.sin(a)
    nx, ny = -ay, ax
    for row, lat in enumerate((-0.44, -0.15, 0.15, 0.44)):   # ana sentriyol yandan: üçlü mikrotübüller boyuna çizgiler
        m = max(4, int(cl / 1.9))
        for q in range(m + 1):
            u = q / m - 0.5
            cv.st.add(mx + ax * u * cl + nx * lat * cw, my + ay * u * cl + ny * lat * cw, 0.9 if abs(lat) > 0.3 else 0.8,
                      r2.shade(MT_COL[(q + row) % 2], (0.50 if abs(lat) > 0.3 else 0.70) + 0.2 * rng.random(), 1.0), 0.94 * f)
            n += 1
    for sgn in (-1.0, 1.0):                                   # uçtaki ve ucun altındaki uzantılar (ana sentriyolü yavrudan ayırır)
        for u, reach, col in ((0.46, 0.50, PCM_COL), (0.30, 0.42, MT_COL[1])):
            for q in range(1, 4):
                d = 0.5 * cw + q * reach * cw / 3.0
                cv.st.add(mx + ax * (u * cl + 0.12 * q * cw) + sgn * nx * d, my + ay * (u * cl + 0.12 * q * cw) + sgn * ny * d, 0.65,
                          r2.shade(col, 0.6 + 0.3 * rng.random(), 1.0), 0.9 * f)
                n += 1
    dx, dy = CT["daughter"]
    for q in range(9):                                        # yavru sentriyol uçtan: dokuz üçlü, fırıldak gibi eğik
        t = 2.0 * math.pi * q / 9.0 + 0.2
        bx, by = dx + 0.42 * cw * math.cos(t), dy + 0.42 * cw * math.sin(t)
        ba = t + math.radians(125.0)
        for u, rad in ((-1.0, 0.85), (0.0, 0.85), (1.0, 0.75)):
            cv.st.add(bx + u * 0.15 * cw * math.cos(ba), by + u * 0.15 * cw * math.sin(ba), rad, r2.shade(MT_COL[q % 2], 0.6 + 0.25 * rng.random(), 1.0), 0.94 * f)
            n += 1
    glow(cv, mx, my, 0.75 * cl, MT_COL[0], 0.26 * f)
    glow(cv, dx, dy, 0.8 * cw, MT_COL[0], 0.26 * f)
    stats.update(centrosome=n)
    _mark(where, "CENTRIOLE", "cyt", [(mx, my), (dx, dy)])
    _mark(where, "PCM", "cyt", [(cen["x"], cen["y"])])
    return n


def _draw_organelles(cv, rng, Q, where, stats):
    """Mitokondriler, lizozomlar, endozomlar, peroksizomlar ve yollardaki kesecikler (hepsi R5'te ilk kez)."""
    S = cyto()
    n_m, area, mito_pts = 0, 0.0, []
    for m in S["mitos"]:
        k, cap = _draw_mito(cv, m, rng, Q)
        n_m += k
        area += sum(2.0 * c[2] * 3.0 for c in cap if _rad(c[0], c[1]) < R_OUT)
        mito_pts += [(c[0], c[1]) for c in cap[::4]]
    tag("LYSO")
    n_l = 0
    lys = list(S["lysos"]) + ([S["endo"]["lyso"]] if "lyso" in S["endo"] else [])
    for q in lys:                                             # lizozom: zar, içinde yoğun sindirim enzimleri
        f = vis(q["r"])
        glow(cv, q["x"], q["y"], 1.7 * q["R"], LYSO_COL, 0.42 * f, strong=True)
        n_l += _fill(cv, q["x"], q["y"], 0.80 * q["R"], LYSO_COL, f, rng, sp=2.1, v=(0.5, 0.9), rad=0.9)
        n_l += _ring(cv, q["x"], q["y"], q["R"], f, rng, Q["new"], 1.0)
    tag("PEROX")
    n_p = 0
    for q in S["perox"]:                                      # peroksizom: zar, içi düzgün tanecikli (insanda kristal çekirdek yok)
        f = vis(q["r"])
        glow(cv, q["x"], q["y"], 1.6 * q["R"], PEROX_COL, 0.34 * f)
        n_p += _fill(cv, q["x"], q["y"], 0.78 * q["R"], PEROX_COL, f, rng, sp=2.4, v=(0.42, 0.72), rad=0.75, op=0.82)
        n_p += _ring(cv, q["x"], q["y"], q["R"], f, rng, Q["new"], 0.98)
    n_e = 0
    E = S["endo"]
    if "mvb" in E:                                            # geç endozom: içinde küçük kesecikler
        q = E["mvb"]
        f = vis(q["r"])
        tag("MVB")
        glow(cv, q["x"], q["y"], 1.5 * q["R"], CARGO_COL, 0.22 * f)
        n_e += _ring(cv, q["x"], q["y"], q["R"], f, rng, Q["new"], 1.0)
        for _ in range(7):
            a, d = rng.random() * 6.283, 0.62 * q["R"] * math.sqrt(rng.random())
            cv.st.add(q["x"] + d * math.cos(a), q["y"] + d * math.sin(a), max(1.0, 0.5 * ILV_NM * q["s"]), r2.shade(LIPID, 0.6 + 0.3 * rng.random(), 1.0), 0.92 * f)
            n_e += 1
    if "ee" in E:                                             # erken endozom: küçük kese ve geri dönüşüm borucuğu
        q = E["ee"]
        f = vis(q["r"])
        tag("EE")
        glow(cv, q["x"], q["y"], 2.0 * q["R"], CARGO_COL, 0.20 * f)
        n_e += _ring(cv, q["x"], q["y"], q["R"], f, rng, Q["new"], 0.98)
        a = rng.random() * 6.283
        for u in range(1, 8):
            n_e += mem_dot(cv.st, q["x"] + (q["R"] + 1.9 * u) * math.cos(a + 0.05 * u * u), q["y"] + (q["R"] + 1.9 * u) * math.sin(a + 0.05 * u * u), f, rng, Q["new"], 0.85)
        for _ in range(2):
            cv.st.add(q["x"] + rng.uniform(-0.4, 0.4) * q["R"], q["y"] + rng.uniform(-0.4, 0.4) * q["R"], 0.7, r2.shade(CARGO_COL, 0.7, 1.0), 0.9 * f)
            n_e += 1
    tag("VESICLE")
    n_v = 0
    if "ccv" in E:                                            # zardan yeni kopmuş kaplı kesecik
        q = E["ccv"]
        n_v += _vesicle(cv, q["x"], q["y"], q["s"], vis(q["r"]), rng, coat=True, size_nm=CCV_NM)
    tag("CARRIER")
    for q in S["secretion"][:-1]:                             # salgı taşıyıcıları (sonuncusu zarla kaynaşır: zarla birlikte çizilir)
        n_v += _vesicle(cv, q["x"], q["y"], q["s"], vis(q["r"]), rng, size_nm=CARRIER_NM)
    cyt_area = _cyto_area()
    stats.update(mitochondria=len(S["mitos"]), mito_dots=n_m, mito_share=round(area / cyt_area, 4), lysosomes=len(lys), lyso_dots=n_l,
                 peroxisomes=len(S["perox"]), perox_dots=n_p, endosome_dots=n_e, vesicle_dots=n_v)
    _mark(where, "MITO", "cyt", mito_pts)
    _mark(where, "LYSO", "cyt", [(q["x"], q["y"]) for q in lys])
    _mark(where, "PEROX", "cyt", [(q["x"], q["y"]) for q in S["perox"]])
    for key in ("mvb", "ee"):
        if key in E:
            _mark(where, key.upper(), "cyt", [(E[key]["x"], E[key]["y"])])
    _mark(where, "CARRIER", "cyt", [(q["x"], q["y"]) for q in S["secretion"][:-1]])
    if "ccv" in E:
        _mark(where, "VESICLE", "cyt", [(E["ccv"]["x"], E["ccv"]["y"])])


def _cyto_area(n_th=720, n_r=80):
    """R5 bandında sitoplazmanın alanı (px²)."""
    if "cyto_area" not in _SCENE:
        a = 0.0
        for i in range(n_th):
            th = (i + 0.5) * 360.0 / n_th
            re, rm = env_r(th), mem_r(th)
            for j in range(n_r):
                r = R_IN + (j + 0.5) * W / n_r
                if re < r < rm:
                    a += r * math.radians(360.0 / n_th) * W / n_r
        _SCENE["cyto_area"] = a
    return _SCENE["cyto_area"]


# ------------------------------------------------------------------ çizim: hücre zarı ve dışı
def _draw_membrane(cv, rng, Q, where, stats):
    """Hücre zarı (R5'te ilk kez: keskin, parlak çizgi), altındaki aktin kabuğu ve yüzeydeki olaylar: zarla kaynaşan
    taşıyıcı ve dışarı bırakılan yük (salgı), kaplı çukur (içe alım), parmaksı çıkıntılar."""
    S = cyto()
    C = curve("mem")
    exo, E = S["exo"], S["endo"]
    car = S["secretion"][-1]
    R_o = car["R"] * 1.15
    sig_pit = C["sig_of"](E["pit"]["th"]) if "pit" in E else None
    n_mem, n_act, pts, act_pts, pit_pts, vil_pts = 0, 0, [], [], [], []
    sig = 0.0
    while sig < C["length"]:
        x, y, tx, ty, nx, ny, r, th = C["at"](sig)
        sig += 1.9
        f = fade_out(r)
        if f <= 0.03:
            continue
        s = scale(r)
        dep_in = 0.0
        d_exo = abs(sig - exo["sig"])
        if d_exo < R_o:                                       # kaynaşan taşıyıcı: zar içeri doğru bir cep yapar (dışa açık)
            dep_in = 1.25 * math.sqrt(R_o * R_o - d_exo * d_exo)
        if sig_pit is not None and abs(sig - sig_pit) < 2.6:  # kaplı çukur
            dep_in = 2.4 * (1.0 - abs(sig - sig_pit) / 2.6) ** 0.5
        tag("PM")
        n_mem += mem_dot(cv.st, x - dep_in * nx, y - dep_in * ny, f, rng, Q["new"] * (0.45 + 0.55 * f), 1.22)
        pts.append((x, y))
        if int(sig / 1.9) % 3 == 0:
            glow(cv, x, y, 3.6, LIPID, 0.30 * f)
            glow(cv, x, y, 8.0, LIPID, 0.11 * f)
        thick = CORTEX_NM * s
        tag("CORTEX")
        for _ in range(2 if thick >= 3.6 else 1):             # aktin kabuğu: zarın altında sık bir ağ
            if rng.random() < 0.85:
                dep = 1.5 + dep_in + thick * rng.random() ** 0.8
                cv.st.add(x - dep * nx + rng.uniform(-0.9, 0.9) * tx, y - dep * ny + rng.uniform(-0.9, 0.9) * ty, 0.72 + 0.18 * rng.random(),
                          r2.shade(ACT_COL, 0.42 + 0.36 * rng.random(), 0.96), 0.86 * f * Q["act"])
                if r < R_OUT:
                    act_pts.append((x - dep * nx, y - dep * ny))
                n_act += 1
        if int(sig / 1.9) % 5 == 0:
            glow(cv, x - (1.5 + 0.5 * thick) * nx, y - (1.5 + 0.5 * thick) * ny, max(3.0, 1.1 * thick), ACT_COL, 0.13 * f)
    n_x = 0
    x, y, tx, ty, nx, ny, r, th = C["at"](exo["sig"])         # salgı: cepten dışarı dağılan yük
    f = fade_out(r)
    tag("CARGO")
    for q in range(46):
        d = rng.uniform(-0.6, 1.0) * R_o if q < 9 else R_o * 0.4 + abs(rng.gauss(0.0, 12.0)) + 2.0
        a = rng.gauss(0.0, 0.25 if q < 9 else 0.62)
        cv.st.add(x + d * (nx * math.cos(a) - ny * math.sin(a)), y + d * (ny * math.cos(a) + nx * math.sin(a)), 0.72 + 0.3 * rng.random(),
                  r2.shade(CARGO_COL, 0.6 + 0.35 * rng.random(), 1.0), 0.94 * f * (1.0 if q < 9 else max(0.35, 1.0 - d / 40.0)))
        n_x += 1
    glow(cv, x + 7.0 * nx, y + 7.0 * ny, 14.0, CARGO_COL, 0.34 * f, strong=True)
    if sig_pit is not None:                                   # kaplı çukurun klatrin kılıfı (sitoplazma yüzünde)
        x, y, tx, ty, nx, ny, r, th = C["at"](sig_pit)
        tag("PIT")
        pit_pts.append((x, y))
        for q in range(5):
            a = math.pi * (q + 0.5) / 5.0
            cv.st.add(x - (3.9 * math.sin(a) + 0.4) * nx + 3.1 * math.cos(a) * tx, y - (3.9 * math.sin(a) + 0.4) * ny + 3.1 * math.cos(a) * ty, 0.62,
                      r2.shade(CLATHRIN_COL, 0.6 + 0.3 * rng.random(), 1.0), 0.92 * fade_out(r))
            n_x += 1
    n_v = 0
    tag("VILLUS")
    for th in VILLI_DEG:                                      # parmaksı çıkıntılar (şematik): zar dışa doğru ince bir parmak yapar, içinde aktin demeti
        x, y, tx, ty, nx, ny, r, _t = C["at"](C["sig_of"](th))
        if r > R_OUT - 4.0:
            continue
        s, f = scale(r), fade_out(r)
        vil_pts.append((x, y))
        Lv = VILLUS_NM[1] * s * rng.uniform(0.7, 1.15)
        tilt = rng.gauss(0.0, 0.14)
        ux, uy = nx * math.cos(tilt) - ny * math.sin(tilt), ny * math.cos(tilt) + nx * math.sin(tilt)
        hw = max(0.9, 0.5 * VILLUS_NM[0] * s)
        m = max(3, int(Lv / 1.8))
        for q in range(1, m + 1):
            d = Lv * q / m
            for sgn in ((-1.0, 1.0) if q < m else (0.0,)):
                n_v += mem_dot(cv.st, x + d * ux + sgn * hw * uy, y + d * uy - sgn * hw * ux, f, rng, Q["new"], 0.95)
            if q % 2 == 0 and q < m:
                cv.st.add(x + d * ux, y + d * uy, 0.55, r2.shade(ACT_COL, 0.6, 1.0), 0.8 * f)
                n_v += 1
    stats.update(membrane=n_mem, cortex=n_act, surface_dots=n_x, villus_dots=n_v)
    _mark(where, "PM", "pm", pts)
    _mark(where, "CORTEX", "cyt", act_pts)
    _mark(where, "PIT", "pm", pit_pts)
    _mark(where, "VILLUS", "pm", vil_pts)
    cx_, cy_, _a, _b, nx_, ny_, _r, _t = C["at"](exo["sig"])
    _mark(where, "CARGO", "out", [(cx_ + 14.0 * nx_, cy_ + 14.0 * ny_)])


# ------------------------------------------------------------------ kurulum
def _build():
    if _BUILT:
        return _BUILT
    Q = ostyle.of(K_RING)
    rng = random.Random(SEED + 7)
    stats, groups, where = {}, [], []
    tally = {"dots": 0, "glow": 0}
    _ID["log"] = []

    def emit(gid, cv):
        tally["dots"] += len(cv.st)
        tally["glow"] += cv.n_blob
        groups.append("\n".join([f'<g id="{gid}">', *cv.glow, *cv.sil, cv.st.svg(), "</g>"]))

    oc.Stipple.count(K_RING, "start")
    oc.Stipple.count(K_RING, "su")
    cv = _canvas()
    stats["haze"] = _draw_haze(cv, rng, Q)
    oc.Stipple.count(K_RING, "diger")
    ostyle.DRAWN[(K_RING, "adsiz")] = 0                      # adsız dolgu çizilmez (her nokta bir öğeye yazılır: tag)
    emit("R5-haze", cv)

    for gid, fn in (("R5-chromatin", _draw_chromatin), ("R5-nucleolus", _draw_nucleolus), ("R5-speckles", _draw_speckles),
                    ("R5-envelope", _draw_envelope), ("R5-cytoskeleton", _draw_cytoskeleton), ("R5-ER", _draw_er),
                    ("R5-ribosomes", _draw_ribosomes), ("R5-organelles", _draw_organelles), ("R5-golgi", _draw_golgi),
                    ("R5-centrosome", _draw_centrosome), ("R5-membrane", _draw_membrane)):
        cv = _canvas()
        fn(cv, rng, Q, where, stats)
        emit(gid, cv)

    tag(None)
    oc.Stipple.count(K_RING)
    _BUILT.update(groups=groups, stats=stats, where=where, dots=tally["dots"], glows=tally["glow"], ident=_ID["log"])
    return _BUILT


def prepare():
    """Halkayı bir kez kur. R4'ün defs() çağrısından önce çalışmalı: dikişte R4'ün parçacık çizimi kullanılır
    (owl_build.assemble)."""
    return _build()


def defs():
    _build()
    return "\n".join(grad_defs() + layout()["T"].defs)


# ------------------------------------------------------------------ yazılar (geçici: nihai çıktıda yazı yok)
F_ITEM, ITEM_SPACING, ITEM_OPACITY, ZGAP = r2.F_ITEM, r2.ITEM_SPACING, r2.ITEM_OPACITY, r2.ZGAP
LABELS = [
    # (anahtar, yazı seçenekleri, θ, taban yarıçapı, tepeler merkeze mi). İçerik yazılara göre dizilmez; yazılar boş yere konur.
    ("CT", ("CHROMOSOME TERRITORY", "TERRITORY"), 222.0, R_IN + 27.0, False),
    ("SPK", ("SPECKLE",), 243.6, R_IN + 62.0, False),
    ("NO", ("NUCLEOLUS",), 318.0, R_IN + 67.0, False),
    ("MITO", ("MITOCHONDRIA",), 44.5, R_IN + 39.0, True),
    ("PER", ("PEROXISOME",), 75.0, R_IN + 112.0, True),
    ("PM", ("PLASMA MEMBRANE", "MEMBRANE"), 88.0, R_IN + 140.0, True),
    ("LYS", ("LYSOSOME",), 120.5, R_IN + 43.0, True),
    ("GOL", ("GOLGI",), 132.0, R_IN + 116.0, True),
    ("CEN", ("CENTROSOME",), 137.0, R_IN + 29.0, True),
    ("ER", ("ENDOPLASMIC RETICULUM", "ER"), 158.0, R_IN + 84.0, True),
]
_LAYOUT = {}


def layout():
    """Yazıların yerleşimi (R4'teki yöntem): her yazı, grid yazılarına ve öteki yazılara değmeyen en yakın açıya konur."""
    if _LAYOUT:
        return _LAYOUT
    gz = [z for z in grid.label_zones() if z["r"][0] < R_OUT + BLEED_OUT and z["r"][1] > R_IN + HAND_LO]
    Tx, plan, forced, zones = grid.Texts(), [], [], list(gz)
    cap = grid.CAP * F_ITEM

    def blocked(band, lo, hi):
        return any(z["r"][0] < band[1] + ZGAP and band[0] - ZGAP < z["r"][1] and r1._ang_overlap(lo - 0.6, hi + 0.6, z["a"][0], z["a"][1])
                   for z in zones)

    for (key, texts, a, r_base, inward) in LABELS:
        band = (r_base - cap, r_base) if inward else (r_base, r_base + cap)
        done = False
        for text in texts:
            span = math.degrees(grid.text_len(text, F_ITEM, ITEM_SPACING, mono=True) / r_base)
            for o in sorted((k * 0.5 for k in range(-36, 37)), key=abs):
                lo = a + o - span / 2.0
                if not blocked(band, lo, lo + span):
                    Tx.arc(f"r5-{key}", text, r_base, lo + span if inward else lo, "start", F_ITEM, oc.INK, mono=True,
                           spacing=ITEM_SPACING, opacity=ITEM_OPACITY, inward=inward)
                    zones.append({"key": f"r5-{key}", "r": band, "a": (lo, lo + span), "text": text})
                    plan.append({"key": key, "text": text, "a": a, "lo": lo, "span": span, "r_base": r_base, "inward": inward})
                    done = True
                    break
            if done:
                break
        if not done:
            forced.append(key)
    _LAYOUT.update(items=[], T=Tx, plan=plan, forced=forced, zones=zones)
    return _LAYOUT


def label_zones():
    return layout()["T"].zones


def view_point(key):
    """Yakın plan için görüş noktaları (tuval birimi)."""
    S = cyto()
    if key == "GOLGI":
        return S["golgi"]["x"], S["golgi"]["y"]
    if key == "CEN":
        return S["cen"]["x"], S["cen"]["y"]
    if key == "ENDO":
        q = S["endo"].get("mvb") or S["cen"]
        return q["x"], q["y"]
    if key == "MITO":
        m = max(S["mitos"][1:], key=lambda q: len(q["axis"]))["axis"]         # en uzun mitokondri (ilki R4'ten sürendir: "SEAM")
        return m[len(m) // 2]
    if key == "CT":
        return oc.pol(R_IN + 62.0, 236.0)
    if key == "NO":
        return oc.pol(R_IN + 34.0, 318.0)
    if key == "TOP":
        return oc.pol(R_OUT - 36.0, 270.0)
    if key == "RNA":
        X = seam.rna5()
        return X["r5"][X["land"]] if X else oc.pol(R_IN + 30.0, 153.0)
    if key == "PM":
        return oc.pol(mem_r(47.0) - 14.0, 47.0)              # hücre zarı, aktin kabuğu ve parmaksı çıkıntılar
    if key == "SEAM":
        return oc.pol(R_IN + 14.0, 62.0)                     # R4'ten süren mitokondrinin kapanışı ve dikiş kuşağı
    return oc.pol(oc.mid(K_RING), NEAR_DEG)


def build(info=None, text=True):
    """R5 katmanının SVG parçası. text=False: etiketler yazılmaz (içerik aynı kalır)."""
    B = _build()
    L = layout()
    T = L["T"]
    if info is not None:
        S = cyto()
        info.update(dots=B["dots"], glows=B["glows"], stats=dict(B["stats"]), where=list(B["where"]), forced=L["forced"],
                    n_label=len(L["plan"]), labels=[(p["key"], p["text"]) for p in L["plan"]],
                    scale=[round(scale(R_IN), 4), round(scale(R_IN + SEAM_T), 4), round(scale(R_OUT), 4)],
                    env_cross=cross_psi(NUC_RADIUS_NM, D_IN_NM), mem_cross=cross_psi(CELL_RADIUS_NM, 10.0 * D_IN_NM),
                    env_top=env_r(NEAR_DEG + 180.0), mem_near=mem_r(NEAR_DEG), mem_top=mem_r(NEAR_DEG + 180.0),
                    centrosome=(S["cen"]["th"], S["cen"]["d"]), n_ident=len(B["ident"]))
    return "\n".join([
        '<g id="R5">',
        *B["groups"],
        *(['<g id="R5-labels">', '<g id="R5-label-halo">', *T.halo, "</g>", *T.ink, "</g>"] if text else []),
        "</g>",
    ])


def reset():
    for cache in (_SCENE, _BUILT, _TAB, _CURVE, _GLOWS, _LAYOUT):
        cache.clear()
