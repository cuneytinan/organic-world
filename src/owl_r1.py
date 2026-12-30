# -*- coding: utf-8 -*-
"""
owl_r1.py — R1 · KÜÇÜK MOLEKÜL  (0.1–1 nm)

Tez: karbon önce H ve O ile, sonra N, S ve P ile bağlanır; birkaç atomluk parçalar yapı taşlarına büyür.
Aynı dekad hem hammadde, hem yapı taşı, hem yakıt.

Ne çizilir (genel bir ökaryot hücresi; belli bir dokuya özgü molekül yok)
  iç kat     en küçük moleküller (0.1–0.45 nm): tek karbonun yükseltgenme basamakları (metan, metanol,
             formaldehit, format, CO2) ve O2; ardından N, S ve P'nin en küçük taşıyıcıları (amonyum, metilamonyum,
             üre, metantiyol, sülfat, fosfat, metil fosfat). Her birinin formülü merkez çemberinin hemen dışında durur.
  dış kat    yapı taşları (0.5–2 nm): peptit bağı (Gly–Gly; omurga ışınının üstünde), lizin (baz), glutamat (asit),
             sistein, glukoz, yağ asidi (palmitat), adenin → nükleotit (dAMP) → ATP, C vitamini, B3 vitamini.
             Merkezdeki karbonun süren yapısının baktığı yerde, o yapının benzeri durur: merkez DNA iken (owl_r0c)
             sağ kolun (şeker ve adenin) önünde adenin; merkez glukoz iken (owl_r0b) glukoz.
  orta plan  aynı moleküllerin küçük ve sönük tekrarları, su molekülleri, serbest Ca²⁺
             (camgöbeği: poster boyunca sürecek sinyal ipliğinin başı)
  arka plan  su ve iyonlar (K⁺, Na⁺, Cl⁻, Mg²⁺, Ca²⁺) — hücre boş değildir
  pus        en geride, odak dışı su: tek tek sönük noktalar
  Küçük ve sönük olan geridedir: planlar bir derinlik duygusu verir. Arka plan
  moleküllerin dibine girmez (çevrelerinde ince bir boşluk kalır, halka içleri boştur);
  yüklü bir yerin yanındaki su dipolünü ona çevirir.
  Geçiş: su 1 nm sınırında kesilmez; sınırı aşar, küçülerek ve seyrelerek R2'nin pusuna karışır
  (on kat uzaktan bakınca su molekülü bir noktaya iner). Keskin kenar yalnız R0'a özgüdür.
  Arka plan ve pus yazıların altından da geçer; yazılar silindiğinde boşluk kalmaz.
  Uzun molekülün (yağ asidi) kuyruğu bir anda kesilmez: izleyiciden uzaklaşarak küçülür ve söner.

Nasıl çizilir (R0'ın dili, molekül ölçeğinde)
  Her şey nokta nokta yoğunluktur; çizgi yok, top yok. Nokta sayısı elektron
  sayısıyla orantılıdır (atom başına: atom numarası − yük).
    iç kabuk     çekirdeğin çevresinde sıkı, parlak bir düğüm (1s; P ve S'de 2s2p)
    bağ          bağlı iki atomun birbirine uzanan lobları; ortada üst üste biner —
                 bağ, iki atom arasında biriken yoğunluktur. Çift bağda nokta daha çok,
                 lob daha dolgundur.
    yalnız çift  O, N ve S'nin bağ yapmayan elektronları, kendi yönlerinde kısa loblar
    hidrojen     bağın ucunda küçük, soluk bir küre (1s)
  Her atomun altında element renginde yumuşak bir ışık, ön planda her ağır atomun
  çekirdeğinde tek parlak nokta vardır (R0'daki lob ışığı ve çekirdek noktası gibi).
  Renk elementi söyler: C kehribar, H soluk beyaz, O kırmızı, N mavi, S sarı, P mor.
  Lob biçimi owl_r0'daki D2 lobuyla aynıdır (düğümsüz hibrit, keskinlik 1.4, incelik 0.56).
  Büyüklüğü elementin etkin çekirdek yüküne göre ölçeklenir: karbon için referans
  betikteki değerler (5.67 ve 3.14), öteki elementler için Slater kuralları.

  Gerçekten bilerek sapılan yerler: R0'dakilerin aynısı (lob inceltilir ve
  keskinleştirilir) ve bağ elektronlarının tamamı bağ loblarında toplanır. Gerçek
  yoğunlukta atomlar çok daha yuvarlak, bağlar çok daha silik görünür.

Ölçek
  Çizim boyu gerçek boyun logaritmasıyla büyür (tier_size: 0.1 nm → 30 px, 1 nm → 105 px); iki kat aynı kuraldadır
  ve boy sırası katlar arasında da korunur: gerçekte küçük olan büyük çizilmez (OWL_SPEC §6.1). Bir molekülün kendi
  içindeki oranlar gerçektir; moleküller arasında Å başına piksel değişir (iç katta ~10–16, dış katta ~7–13).
  Yer darsa molekül küçültülür; küçültme, sırayı bozmayacak biçimde kendinden küçüklere de yansır.

Geometri owl_molecules.json'dan gelir (owl_mol_make.py üretir; kaynak ChEBI).
Yalnız standart kütüphane gerekir.
"""

import bisect
import colorsys
import json
import math
import os
import random

import owl_core as oc
import owl_grid as grid
import owl_carbon_reference as ref
import owl_style as ostyle

K_RING = 1
HERE = os.path.dirname(os.path.abspath(__file__))
MOL_FILE = os.path.join(HERE, "owl_molecules.json")
SEED = ref.SEED
A0 = 0.529177                       # Bohr yarıçapı, Å

# ------------------------------------------------------------------ içerik
# (anahtar, etiket, açı, katman).  Açılar OWL_SPEC §7'deki düzen; etiketlere yer açmak için birkaç derece kaydırıldı.
# DIŞ KAT · genel ökaryot hücresinin yapı taşları (26 Aralık 2026'da yeniden kuruldu; önceki on molekül kalp kası
# omurgasından kalmaydı). Saat yönünde: peptit bağı (omurga ışını) ve iki amino asit (baz, asit) · glukoz · iki vitamin ·
# adenin → nükleotit → ATP · kükürtlü amino asit · yağ asidi (halka adının altında). Glukoz, merkezdeki karbonun süren
# yapısının (owl_r0b) gittiği yönde durur: ortadaki karbon böyle bir glukozun bir atomudur.
# 30 Aralık 2026: merkez DNA'nın karbonu olunca (owl_r0.CENTER = "DNA") glukoz ile adenin yer değiştirir (MAIN_SWAP):
# sağ kolun (şeker halkası ve adenin) baktığı yerde adenin durur; glukoz serbest bir molekül olarak adeninin yerine geçer.
MAIN = [
    ("GLYGLY", "PEPTIDE BOND", 270.0, "main"),
    ("LYS", "LYSINE", 320.0, "main"),
    ("GLU", "GLUTAMATE", 345.0, "main"),
    ("GLC", "GLUCOSE", 9.0, "main"),
    ("ASC", "VITAMIN C", 34.0, "main"),
    ("NAM", "VITAMIN B3", 60.0, "main"),
    ("ADE", "ADENINE", 88.0, "main"),
    ("DAMP", "NUCLEOTIDE", 113.0, "main"),
    ("ATP", "ATP", 140.0, "main"),
    ("CYS", "CYSTEINE", 170.0, "main"),
    ("PALM", "FATTY ACID", 228.0, "main"),
]
MAIN_SWAP = {"DNA": ("GLC", "ADE")}     # merkeze göre yer değiştiren iki yapı taşı (yalnız açıları değişir)
# Halka adının altındaki sektörde (≈196°–260°) dış kenara yay etiketi sığmaz. Oraya radyal boyu en kısa molekül
# (yağ asidi) konur; etiketi küçük etiket olarak molekülün yanında durur.
TAG_ONLY = {"PALM": [("FATTY ACID", 0)]}
CANON = "GLYGLY"                    # omurga ışınındaki kanonik öğe (etiketi çentiğin yanında durur)
DIM_SCALE, DIM_TONE = 0.78, 0.82    # "sönük tekrarlar": biraz küçük, biraz sönük (şimdi kullanılmıyor)

# İÇ KAT · en küçük moleküller (0.1–0.45 nm): canlının hammaddeleri ve tek karbonlu en küçük organikler.
# Saat yönünde: karbonun yükseltgenme basamakları (metan → metanol → formaldehit → format → CO2) ve O2 · fosfor
# (fosfat, metil fosfat; dış katta nükleotit ve ATP'nin altı) · kükürt (metantiyol, sülfat; sisteinin altı) · azot (üre,
# amonyum, metilamonyum; omurga ışınının iki yanı). İç katta 287°–337° arası grid'in "0.1 nm" yazısına, sağdaki dilim
# (≈340°–40°) merkezdeki karbonun süren yapısına kalır.
# (anahtar, açı ya da None, formül etiketi [(metin, düzey: 0 taban, -1 alt simge, +1 üst simge)])
INNER = [
    ("CH4", None, [("CH", 0), ("4", -1)]),
    ("MEOH", None, [("CH", 0), ("3", -1), ("OH", 0)]),
    ("H2CO", None, [("H", 0), ("2", -1), ("CO", 0)]),
    ("FORM", None, [("HCOO", 0), ("\u2212", 1)]),
    ("CO2", None, [("CO", 0), ("2", -1)]),
    ("O2", None, [("O", 0), ("2", -1)]),
    ("PI", None, [("HPO", 0), ("4", -1), ("2\u2212", 1)]),
    ("MEP", None, [("CH", 0), ("3", -1), ("OPO", 0), ("3", -1), ("2\u2212", 1)]),
    ("MESH", None, [("CH", 0), ("3", -1), ("SH", 0)]),
    ("SO4", None, [("SO", 0), ("4", -1), ("2\u2212", 1)]),
    ("UREA", 226.0, [("CO(NH", 0), ("2", -1), (")", 0), ("2", -1)]),
    ("NH4", 260.0, [("NH", 0), ("4", -1), ("+", 1)]),
    ("MEA", 279.0, [("CH", 0), ("3", -1), ("NH", 0), ("3", -1), ("+", 1)]),
]
R0_CLEAR = 12.0                     # merkezdeki karbonun süren yapısının çevresinde arka plana kapalı pay (px)
INNER_RUN = (42.0, 209.0)           # açısı None olan iç kat öğeleri bu yaya sırayla, kapladıkları genişlikle orantılı dizilir
# Merkez DNA'nın karbonu iken DNA ipliği merkezden çıkıp R1'deki nükleotide gider (owl_seam.s0). İç katın sırası
# değişmez: iplik, formiyat ile CO2'nin arasındaki boşluktan geçer (S0_GATE; iki molekülün tam ortası). Orta ve arka
# plan ile küçük etiketler bu yolu açık bırakır.
INNER_RUN_OF = {}                   # merkeze göre iç kat sırasının yayları: {merkez: ((baş, son, öğe sayısı), …)}; boş = INNER_RUN
S0_GATE = (102.85, 3.3)             # kapının ortası ve genişliği (°): formiyatın ve CO2'nin atomları arasında kalan açıklık
S_IN_MAX = 16.5                     # iç katta Å başına en çok piksel: iki atomlu O2 boy kuralıyla şişmesin
R_SPLIT = 0.41                      # iç ve dış katı ayıran yarıçap: r_in + R_SPLIT × bant
SIZE = (30.0, 105.0)                # çizim boyu (px): 0.1 nm → 30, 1 nm → 105, arada logaritmik (iki kat aynı kuralda)
H_IN, H_OUT = 30.0, 55.0            # bir molekülün çekirdekten çekirdeğe radyal boyu en çok (iç kat, dış kat; px)
LANE_IN, LANE_PAD = 6.0, 3.5        # iç katın formül etiketleri merkez çemberinin hemen dışında tek sıradır:
                                    # sıranın çembere uzaklığı ve moleküllere bıraktığı pay (px)
CHAIN_SCALE = 1.35                  # zincir molekülü (yağ asidi): boy kuralının bu katı; kuyruğu zaten uzaklaşarak söner
RECEDE = {"PALM": (-1.0, 0.42, 0.12, 2.6)}   # uzun molekül: (x0 Å, uçtaki ölçek, uçtaki opaklık, derinliğe itiş Å)

# orta plan: (tür, adet)
SECONDARY = [("GLY", 4), ("SER", 3), ("VAL", 2), ("GLU", 2), ("LYS", 2), ("PHE", 2), ("GLC", 3), ("ATP", 2),
             ("AMP", 1), ("CMP", 1), ("ADE", 1), ("NAM", 1), ("ASC", 1), ("PI", 3), ("CO2", 2), ("O2", 2),
             ("NH4", 2), ("UREA", 1), ("HOH", 8), ("Ca", 7)]
SEC_SCALE = (0.36, 0.50)            # ön plandaki ölçeğin katı
SEC_SCALE_KEY = {"HOH": (0.26, 0.34)}   # su: boyut sıkıştırması onu zaten çok büyütüyor; orta planda daha küçük
SEC_TONE = (0.55, 0.80)

# arka plan: tür → ağırlık
AMBIENT = [("HOH", 0.900), ("K", 0.045), ("Cl", 0.025), ("Na", 0.014), ("Mg", 0.008), ("Ca", 0.008)]
AMB_SCALE = (7.5, 9.5)              # px / Å
AMB_TONE = (0.26, 0.42)
AMB_SPACING = 11.4                  # arka plan öğeleri arası en küçük uzaklık (px)
AMB_DARTS = 190000
BLEED_OUT, TAPER = 32.0, 24.0       # su dış sınırı bu kadar aşar (px); küçülme sınırdan bu kadar önce başlar
SHRINK_MIN = 0.32                   # taşmanın ucunda ölçek çarpanı
HAZE_N = 9000                       # en geride: odak dışı su, tek tek sönük noktalar (bant içindeki sayı)
HAZE_R, HAZE_OP, HAZE_V = (1.0, 1.6), (0.50, 0.80), (0.16, 0.40)

# küçük etiketler: orta plandaki bir Ca2+ ve bir su molekülünün yanına (camgöbeği ipliğin ve suyun adı)
TAGS = [("Ca", [("Ca", 0), ("2+", 1)], oc.CALCIUM, 0.92), ("HOH", [("H", 0), ("2", -1), ("O", 0)], "#FFA8A0", 0.85)]
F_TAG, TAG_SMALL, TAG_SPACING, TAG_PAD = 13, 9.5, 1.2, 5.0
TAG_CLEAR = (8.0, 4.0)              # orta plan etiketinin öteki yazılara bıraktığı pay: radyal (px), açısal (°)

CHARGE = {"Na": 1, "K": 1, "Cl": -1, "Mg": 2, "Ca": 2}
ZNUM = {"H": 1, "C": 6, "N": 7, "O": 8, "Na": 11, "Mg": 12, "P": 15, "S": 16, "Cl": 17, "K": 19, "Ca": 20}

# ------------------------------------------------------------------ çizim ayarları
SHARP, THIN = 1.4, 0.56             # owl_r0 D2: keskinlik n, incelik q
KIND = {"b": (THIN, 1.00, 1.00),    # tür → (incelik q, boy çarpanı, ton çarpanı)
        "p": (1.00, 1.00, 0.85),    # çift bağın π payı: aynı eksen, daha dolgun
        "l": (0.85, 0.85, 0.90),    # yalnız çift
        "q": (0.90, 0.80, 0.80)}    # düzlemin iki yanındaki π çifti
BOND_REACH = 0.86                   # bağ lobunun ucu bağ boyunun en çok bu kadarına uzanır
H_SCALE = 0.72                      # hidrojen küresi: 1s, biraz toplanmış
KT, GT = 1.9, 1.0                   # ton = min(1, KT × yoğunluk / tepe) ^ GT
CORE_TONE = (0.62, 0.38)            # iç kabuk: taban + yoğunluğa bağlı pay
CORE_W = 0.30                       # atomun noktaları paylaştırılırken iç kabuk elektronunun ağırlığı (değerlik = 1);
                                    # R0'da da böyle: referansta 2 iç elektrona 2800, 4 değerlik elektronuna 15000 nokta

K0, KP = 0.10, 2.0                  # elektron başına nokta = K0 × (px/Å)^KP → piksel başına nokta sabit (ön plan)
K_SEC, K_AMB = 0.60, 0.21           # orta ve arka planda çarpan
DOT = {"main": 0.66, "dim": 0.66, "in": 0.66, "sec": 0.66, "amb": 0.85}        # nokta tabanı (px)
OPAC = {"main": 1.0, "dim": 0.92, "in": 1.0, "sec": 0.88, "amb": 0.85}        # opaklık çarpanı
GLINT = 0.95                        # ön planda her ağır atomun çekirdeğinde tek parlak nokta (px); 0 = yok
GLOW = 0.30                         # atomların altındaki yumuşak ışık (ön ve orta plan); 0 = yok
GLOW_R = {"H": 0.50, "C": 0.82, "N": 0.80, "O": 0.80, "P": 1.05, "S": 1.05}   # ışığın yarıçapı (Å)
CAM, DEPTH, WARM = 6.0, 0.55, 0.55  # perspektif, derinlik doyumu, arkadaki noktanın ton kaybı
BRIGHT = (0.78, 1.08)               # parlaklık çarpanı: en arkada / en önde

H_MAX = 104.0                       # bir molekülün çekirdekten çekirdeğe radyal boyu en çok bu kadar px
EDGE, ZGAP = 6.0, 3.0               # bant kenarına ve yazılara bırakılan pay (px)
R_ATOM, R_H = 0.55, 0.40            # yerleşimde atomun kapladığı yarıçap (Å)
MOAT, MOAT_H, MOAT_RING = 1.00, 0.75, 0.60   # arka planın bir atoma (ve halka ortasına) en çok yaklaşabildiği uzaklık (Å)
SPINE_CLEAR = 12.0                  # omurga ışınının iki yanında boş bırakılan şerit (px)
SEC_TRIES, SEC_GAP = 600, 4.0       # orta plan: öğe başına deneme sayısı; komşu atomlara bırakılan boşluk (px)

# OWL_SPEC §7: 18 px, harf aralığı 3.2. R1 en küçük halka; on etiket ve halka adı o boyda çevreye sığmıyor
# (birbirine yapışıp tek cümle gibi okunuyor), bu halkada 16 px / 2.8 kullanılır.
F_ITEM, ITEM_SPACING, ITEM_OPACITY, ITEM_GAP = 16, 2.8, 0.66, 12.0
LABEL_GAP_DEG = 6.0
CA_GLOW = 0.30                      # orta plandaki Ca²⁺'nın altındaki camgöbeği ışık
SIL_ATOM = 0.92                     # keskin kenarlı gövdede (owl_style, C hâli) atom dairesi = GLOW_R × bu çarpan


# ------------------------------------------------------------------ Slater kuralları
_SHELL_CAP = (2, 8, 8, 8)           # [1s] [2s2p] [3s3p] [4s4p]; Z ≤ 20 için yeter
_NSTAR = (1, 2, 3, 3.7)


def slater(Z, n_el):
    """Slater kuralları → kabuk başına (elektron sayısı, etkin yük, n*)."""
    pop, left = [], n_el
    for cap in _SHELL_CAP:
        if left <= 0:
            break
        pop.append(min(cap, left))
        left -= pop[-1]
    out = []
    for g, n in enumerate(pop):
        sigma = (0.30 if g == 0 else 0.35) * (n - 1)
        if g >= 1:
            sigma += 0.85 * pop[g - 1]
        if g >= 2:
            sigma += 1.00 * sum(pop[:g - 1])
        out.append((n, Z - sigma, _NSTAR[g]))
    return out


def atom_params(el):
    """(değerlik etkin yükü, değerlik n*, iç kabuk etkin yükü, iç kabuk n*)."""
    if el == "C":                                   # R0 ile süreklilik: referans betikteki değerler
        return ref.Z2, 2, ref.Z1S, 1
    sh = slater(ZNUM[el], ZNUM[el])
    if len(sh) == 1:
        return sh[0][1], 1, None, None
    return sh[-1][1], int(sh[-1][2]), sh[-2][1], int(sh[-2][2])


# ------------------------------------------------------------------ örnek havuzları
def _psi2(nstar, rho):
    """Slater tipi radyal fonksiyonun karesi, ρ = Z·r:  ρ^(2n*-2) · e^(-2ρ/n*)."""
    return rho ** (2 * nstar - 2) * math.exp(-2.0 * rho / nstar)


def _peak(nstar):
    return _psi2(nstar, nstar * (nstar - 1.0)) if nstar > 1 else 1.0


def _lobe_pool(nstar, count, rng, nr=240, ng=80):
    """Düğümsüz hibrit lobu:  ψ = R(ρ) · (1/2 + 3/2 cos γ)/2.
    Örnekleme ağırlığı (ψ²)^SHARP · ρ² sin γ, yalnız öndeki yarıküre.
    Döner: [(eksen boyunca, eksene dik, ton)]  ρ biriminde."""
    mode = (2.0 * (nstar - 1) * SHARP + 2.0) * nstar / (2.0 * SHARP)
    rmax = mode + 12.0 * nstar / (2.0 * SHARP)
    pk = _peak(nstar)
    cells, cum, tot = [], [], 0.0
    for i in range(nr):
        rho = (i + 0.5) * rmax / nr
        rad = _psi2(nstar, rho)
        for j in range(ng):
            g = (j + 0.5) * 0.5 * math.pi / ng
            a = (0.5 + 1.5 * math.cos(g)) / 2.0
            w = (rad * a * a) ** SHARP * rho * rho * math.sin(g)
            if w <= 0.0:
                continue
            tot += w
            cells.append((rho, g))
            cum.append(tot)
    out = []
    for _ in range(count):
        rho, g = cells[bisect.bisect_left(cum, rng.random() * tot)]
        rho += (rng.random() - 0.5) * rmax / nr
        g += (rng.random() - 0.5) * 0.5 * math.pi / ng
        a = (0.5 + 1.5 * math.cos(g)) / 2.0
        tone = min(1.0, KT * _psi2(nstar, rho) * a * a / pk) ** GT
        out.append((rho * math.cos(g), rho * math.sin(g), tone))
    return out


def _sphere_pool(nstar, sharp, count, rng, nr=500):
    """Küresel kabuk: radyal ağırlık (ψ²)^sharp · ρ².  Döner: [(ρ, ton)]."""
    mode = (2.0 * (nstar - 1) * sharp + 2.0) * nstar / (2.0 * sharp)
    rmax = mode + 12.0 * nstar / (2.0 * sharp)
    pk = _peak(nstar)
    rs, cum, tot = [], [], 0.0
    for i in range(nr):
        rho = (i + 0.5) * rmax / nr
        tot += _psi2(nstar, rho) ** sharp * rho * rho
        rs.append(rho)
        cum.append(tot)
    out = []
    for _ in range(count):
        rho = rs[bisect.bisect_left(cum, rng.random() * tot)] + (rng.random() - 0.5) * rmax / nr
        out.append((rho, min(1.0, KT * _psi2(nstar, rho) / pk) ** GT))
    return out


_POOL = {}


def pools():
    """Havuzlar bir kez kurulur; tohum sabittir, yerleşimin rastgeleliğinden bağımsızdır."""
    if not _POOL:
        rng = random.Random(SEED + 1)
        _POOL["lobe"] = {2: _lobe_pool(2, 8000, rng), 3: _lobe_pool(3, 8000, rng)}
        _POOL["sph"] = {n: _sphere_pool(n, 1.0, 4000, rng) for n in (1, 2, 3)}
        _POOL["h"] = _sphere_pool(1, SHARP, 4000, rng)
        tip = {}
        for n, pool in _POOL["lobe"].items():
            for q in sorted({k[0] for k in KIND.values()}):
                d = sorted(math.hypot(t, q * sp) for (t, sp, _v) in pool)
                tip[(n, q)] = d[int(0.92 * len(d))]
        _POOL["tip"] = tip
        d = sorted(r for (r, _v) in _POOL["h"])
        _POOL["h92"] = d[int(0.92 * len(d))]
    return _POOL


# ------------------------------------------------------------------ renk
_RAMP, _SHADE = {}, {}


def _ramp(el):
    if el not in _RAMP:
        r, g, b = (c / 255.0 for c in oc.hex_rgb(oc.ELEMENT[el]))
        h, s, v = colorsys.rgb_to_hsv(r, g, b)

        def hsv(ss, vv):
            return tuple(255.0 * c for c in colorsys.hsv_to_rgb(h, max(0.0, min(1.0, ss)), vv))

        base = (255.0 * r, 255.0 * g, 255.0 * b)
        _RAMP[el] = [(0.00, hsv(s * 1.5 + 0.18, 0.40 * v)), (0.35, hsv(s * 1.25 + 0.10, 0.74 * v)), (0.68, base),
                     (0.88, tuple(c + (255.0 - c) * 0.50 for c in base)),
                     (1.00, tuple(c + (255.0 - c) * 0.84 for c in base))]
    return _RAMP[el]


def shade(el, v, bright):
    """v 0..1 ton, bright parlaklık çarpanı. Karbon referansın rampasını kullanır
    (kestane → amber → sıcak beyaz); öteki elementler aynı yapıda, kendi renklerinde."""
    key = (el, round(v * 12), round(bright * 20))
    if key not in _SHADE:
        v, bright = key[1] / 12.0, key[2] / 20.0
        if el == "C":
            _SHADE[key] = ref.shade(v, (bright - 0.78) / 0.32)
        else:
            t, stops = v ** 0.62, _ramp(el)
            rgb = stops[-1][1]
            for k in range(len(stops) - 1):
                a, ca = stops[k]
                b, cb = stops[k + 1]
                if t <= b or k == len(stops) - 2:
                    f = max(0.0, min(1.0, (t - a) / (b - a)))
                    rgb = tuple(ca[i] + (cb[i] - ca[i]) * f for i in range(3))
                    break
            _SHADE[key] = oc.rgb_hex(tuple(min(255.0, c * bright) for c in rgb))
    return _SHADE[key]


# ------------------------------------------------------------------ noktalar
def _count(x, rng):
    n = int(x)
    return n + (1 if rng.random() < x - n else 0)


def _unit(rng):
    z = rng.uniform(-1.0, 1.0)
    ph = rng.random() * 2.0 * math.pi
    s = math.sqrt(max(0.0, 1.0 - z * z))
    return s * math.cos(ph), s * math.sin(ph), z


def rot_random(rng):
    """Düzgün dağılmış rastgele öz dönme (birim kuaterniyondan)."""
    u1, u2, u3 = rng.random(), rng.random(), rng.random()
    a, b = math.sqrt(1.0 - u1), math.sqrt(u1)
    x, y = a * math.sin(2 * math.pi * u2), a * math.cos(2 * math.pi * u2)
    z, w = b * math.sin(2 * math.pi * u3), b * math.cos(2 * math.pi * u3)
    return ((1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)),
            (2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)),
            (2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)))


def rot_z(theta):
    c, s = math.cos(theta), math.sin(theta)
    return ((c, -s, 0.0), (s, c, 0.0), (0.0, 0.0, 1.0))


def _mul(R, p):
    return (R[0][0] * p[0] + R[0][1] * p[1] + R[0][2] * p[2],
            R[1][0] * p[0] + R[1][1] * p[1] + R[1][2] * p[2],
            R[2][0] * p[0] + R[2][1] * p[1] + R[2][2] * p[2])


def _matmul(A, B):
    return tuple(tuple(sum(A[i][k] * B[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def molecule_dots(mol, K, rng, rot=None, glint=False):
    """Bir molekülün noktaları, görünüm çerçevesinde (Å): [(x, y, z, ton, element)].
    K: elektron başına nokta. ton = 2 → çekirdek parıltısı (tek nokta)."""
    P = pools()
    out = []
    for a in mol["atoms"]:
        el, p = a["el"], a["p"]
        zv, nv, zc, nc = atom_params(el)
        e_val = sum(l[3] for l in a["lobes"])
        unit_n = K * (a["core"] + e_val) / (CORE_W * a["core"] + e_val)     # atomun toplamı K × elektron kalır
        if a["core"]:
            if glint:
                out.append((p[0], p[1], p[2], 2.0, el))
            sc, pool = A0 / zc, P["sph"][nc]
            for _ in range(_count(unit_n * CORE_W * a["core"], rng)):
                rho, tv = pool[int(rng.random() * len(pool))]
                ux, uy, uz = _unit(rng)
                out.append((p[0] + ux * rho * sc, p[1] + uy * rho * sc, p[2] + uz * rho * sc,
                            CORE_TONE[0] + CORE_TONE[1] * tv, el))
        for (dx, dy, dz, e, kind, blen) in a["lobes"]:
            n = _count(unit_n * e, rng)
            if kind == "s":                                 # hidrojen: 1s küresi
                sc, pool = A0 / zv * H_SCALE, P["h"]
                for _ in range(n):
                    rho, tv = pool[int(rng.random() * len(pool))]
                    ux, uy, uz = _unit(rng)
                    out.append((p[0] + ux * rho * sc, p[1] + uy * rho * sc, p[2] + uz * rho * sc, 0.9 * tv, el))
                continue
            q, f, tk = KIND[kind]
            sc, pool = A0 / zv * f, P["lobe"][nv]
            if blen > 0.0:
                tip = P["tip"][(nv, q)] * sc
                if tip > BOND_REACH * blen:
                    sc *= BOND_REACH * blen / tip
            ex, ey = ref._basis((dx, dy, dz))
            for _ in range(n):
                t, sp, tv = pool[int(rng.random() * len(pool))]
                ph = rng.random() * 2.0 * math.pi
                c, s = math.cos(ph) * q * sp * sc, math.sin(ph) * q * sp * sc
                t *= sc
                out.append((p[0] + dx * t + ex[0] * c + ey[0] * s, p[1] + dy * t + ex[1] * c + ey[1] * s,
                            p[2] + dz * t + ex[2] * c + ey[2] * s, tk * tv, el))
    if rot is not None:
        out = [(*_mul(rot, d[:3]), d[3], d[4]) for d in out]
    return out


def ion_dots(el, K, rng):
    """Kapalı kabuklu iyon: her kabuk kendi Slater yoğunluğuyla, nokta sayısı kabuktaki elektronla orantılı."""
    P = pools()
    sh = slater(ZNUM[el], ZNUM[el] - CHARGE[el])
    out = []
    n_tot = sum(n for n, _z, _s in sh)
    unit_n = K * n_tot / (CORE_W * (n_tot - sh[-1][0]) + sh[-1][0])
    for g, (n_e, zeff, nstar) in enumerate(sh):
        sc, pool = A0 / zeff, P["sph"][int(nstar)]
        outer = g == len(sh) - 1
        for _ in range(_count(unit_n * n_e * (1.0 if outer else CORE_W), rng)):
            rho, tv = pool[int(rng.random() * len(pool))]
            ux, uy, uz = _unit(rng)
            out.append((ux * rho * sc, uy * rho * sc, uz * rho * sc,
                        0.85 * tv if outer else CORE_TONE[0] + CORE_TONE[1] * tv, el))
    return out


def ion_radius(el):
    """İyonun dış kabuğunun %92'sini içine alan yarıçap (Å) — çizimdeki bulutun boyu."""
    P = pools()
    n_e, zeff, nstar = slater(ZNUM[el], ZNUM[el] - CHARGE[el])[-1]
    d = sorted(r for (r, _v) in P["sph"][int(nstar)])
    return d[int(0.92 * len(d))] * A0 / zeff


def draw_dots(st, dots, ox, oy, et, er, s, r_item, tone, dot, opac=1.0):
    """Noktaları tuvale taşı: arkadan öne, hafif perspektif, derinliğe göre boy ve ton.
    tone: parlaklık (1 = ön plan), opac: opaklık çarpanı."""
    dots.sort(key=lambda d: d[2])
    blo, bhi = BRIGHT
    dark = tone ** 0.6
    n = 0
    for d in dots:
        x, y, z, tv, el = d[:5]
        am, km = (d[5], d[6]) if len(d) > 5 else (1.0, 1.0)    # uzaklaşan uç: opaklık ve boy çarpanı (recede)
        zp = z * s
        f = 1.0 / (1.0 - zp / (CAM * r_item)) if CAM else 1.0
        u, v = x * s * f, y * s * f
        X, Y = ox + u * et[0] + v * er[0], oy + u * et[1] + v * er[1]
        depth = 0.5 + 0.5 * max(-1.0, min(1.0, zp / (DEPTH * r_item)))
        if tv > 1.5:                                            # çekirdek: tek parlak nokta
            st.add(X, Y, GLINT * (0.85 + 0.30 * depth) * f * km, shade(el, 1.0, 1.0), 0.92 * opac * am)
            continue
        vq = tv * (WARM + (1.0 - WARM) * depth)
        st.add(X, Y, dot * (0.55 + 1.35 * tv ** 0.8) * (0.80 + 0.40 * depth) * f * km,
               shade(el, vq, (blo + (bhi - blo) * depth) * dark),
               min(0.96, 0.20 + 0.80 * tv ** 0.55) * (0.66 + 0.40 * depth) * opac * am)
        n += 1
    return n


def atom_glows(atoms, ox, oy, et, er, s, r_item, tone, k=1.0):
    """Atomların altına yumuşak ışık (element renginde radyal gradyan), arkadan öne. k: çizim hâlinin çarpanı (owl_style)."""
    out = []
    for a in sorted(atoms, key=lambda a: a["p"][2]):
        x, y, z = a["p"]
        zp = z * s
        f = 1.0 / (1.0 - zp / (CAM * r_item)) if CAM else 1.0
        depth = 0.5 + 0.5 * max(-1.0, min(1.0, zp / (DEPTH * r_item)))
        u, v = x * s * f, y * s * f
        out.append(f'<circle cx="{ox + u * et[0] + v * er[0]:.1f}" cy="{oy + u * et[1] + v * er[1]:.1f}" '
                   f'r="{GLOW_R[a["el"]] * s * f:.1f}" fill="url(#r1g-{a["el"]})" '
                   f'opacity="{GLOW * tone * (0.70 + 0.45 * depth) * k:.3f}"/>')
    return out


def _shade1(el, v):
    return shade(el, v, 1.0)


def atom_silhouette(atoms, ox, oy, et, er, s, r_item, kind, fade=None):
    """Keskin kenarlı gövde (owl_style, C hâli): her atom element renginde mat bir daire; arkadaki atom koyu (üç boyutlu
    okunur). Yarıçap, atomun ışığının yarıçapıdır (GLOW_R) × SIL_ATOM: komşu atomlar örtüşür, molekül tek gövde olur.
    fade: atom başına (görünürlük, boy) — uzaklaşan uç zemine karışır (recede). Döner: SVG parçaları."""
    q = ostyle.SIL[kind]
    bg = ostyle.bg_at(ox, oy)
    discs = []
    for i in sorted(range(len(atoms)), key=lambda j: atoms[j]["p"][2]):
        a = atoms[i]
        x, y, z = a["p"]
        am, km = fade[i] if fade else (1.0, 1.0)
        if am < 0.2:
            continue
        zp = z * s
        f = 1.0 / (1.0 - zp / (CAM * r_item)) if CAM else 1.0
        depth = 0.5 + 0.5 * max(-1.0, min(1.0, zp / (DEPTH * r_item)))
        u, v = x * s * f, y * s * f
        discs.append((ox + u * et[0] + v * er[0], oy + u * et[1] + v * er[1], GLOW_R[a["el"]] * SIL_ATOM * s * f * km * q["grow"],
                      ostyle.matte(_shade1, a["el"], depth, kind, bg, am)))
    out = []
    ostyle.emit(out, discs, kind, ostyle.rim(_shade1, "C", kind, bg))
    return out


# ------------------------------------------------------------------ yerleşim yardımcıları
_MOLS = {}


def molecules():
    if not _MOLS:
        with open(MOL_FILE, encoding="utf-8") as f:
            _MOLS.update(json.load(f))
    return _MOLS["molecules"]


def center_key():
    """Merkezdeki karbonun molekülü: "DNA" ya da "GLC" (owl_r0.CENTER; komşular kapalıysa GLC'deki yerleşim)."""
    import owl_r0 as r0
    return r0.CENTER if r0.BONDS else "GLC"


def center():
    """Merkezdeki karbonun komşularını çizen modül (owl_r0c ya da owl_r0b)."""
    import owl_r0 as r0
    return r0.bonded()


def main_rows():
    """Dış katın satırları; geometrisi henüz üretilmemiş molekül atlanır (missing() onları sayar)."""
    m = molecules()
    rows = list(MAIN)
    if center_key() in MAIN_SWAP:                              # iki yapı taşı açılarını değiş tokuş eder. Listedeki sıraları
        a, b = MAIN_SWAP[center_key()]                         # değişmez: çizim sırası (ve öteki moleküllerin noktaları) aynı kalır
        ia, ib = next(i for i, r in enumerate(rows) if r[0] == a), next(i for i, r in enumerate(rows) if r[0] == b)
        rows[ia], rows[ib] = (rows[ia][0], rows[ia][1], rows[ib][2], rows[ia][3]), (rows[ib][0], rows[ib][1], rows[ia][2], rows[ib][3])
    return [r for r in rows if r[0] in m]


_ROWS = {}


def _tag_len(parts):
    return sum(len(t) * ((F_TAG if lvl == 0 else TAG_SMALL) * 0.602 + TAG_SPACING) for t, lvl in parts)


def inner_rows():
    """İç katın satırları: (anahtar, açı, formül). Açısı verilmemiş olanlar INNER_RUN yayına sırayla dizilir;
    her biri molekülünün ve formül etiketinin kapladığı genişlik kadar yer alır, aradaki boşluklar eşittir."""
    ck = center_key()
    if ("inner", ck) in _ROWS:
        return _ROWS[("inner", ck)]
    m = molecules()
    arcs = INNER_RUN_OF.get(ck) or ((INNER_RUN[0], INNER_RUN[1], None),)
    rows = [r for r in INNER if r[0] in m]
    todo = [r for r in rows if r[1] is None]
    ang = {}
    for a_lo, a_hi, count in arcs:                             # her yay kendi öğelerini sırayla alır
        run, todo = (todo, []) if count is None else (todo[:count], todo[count:])
        if not run:
            continue
        lo, hi = band_limits("in")
        r_mol = 0.5 * (lo + hi)
        r_tag = oc.inner(K_RING) + LANE_IN + 0.5 * grid.CAP * F_TAG
        half = []
        for key, _a, parts in run:
            mol = m[key]
            s = main_scale(mol, "in", "in")
            xs = [a["p"][0] for a in mol["atoms"]]
            half.append(max(0.5 * ((max(xs) - min(xs)) + 2.0 * R_ATOM) * s / r_mol, 0.5 * (_tag_len(parts) + 6.0) / r_tag))
        span = math.radians(a_hi - a_lo)
        g_min = INNER_GAP / r_mol
        total = 2.0 * sum(half)
        gap = (span - total) / max(1, len(run) - 1)
        if gap < g_min:                                        # sığmıyorsa hepsi aynı oranda daralır
            q = (span - (len(run) - 1) * g_min) / total
            half, gap = [h * q for h in half], g_min
        t = math.radians(a_lo)
        for (key, _a, _p), h in zip(run, half):
            ang[key] = math.degrees(t + h)
            t += 2.0 * h + gap
    _ROWS[("inner", ck)] = [(key, ang.get(key, a), parts) for key, a, parts in rows]
    return _ROWS[("inner", ck)]


def missing():
    m = molecules()
    return [r[0] for r in list(MAIN) + list(INNER) if r[0] not in m]


def frame(a_deg):
    """Halka açısında yerel eksenler (ekran): teğet (saat yönü) ve dışa."""
    a = math.radians(a_deg)
    return (-math.sin(a), math.cos(a)), (math.cos(a), math.sin(a))


UP = ((1.0, 0.0), (0.0, -1.0))      # serbest dönen öğeler için: x sağa, y ekranda yukarı


def tier_size(span_A):
    """Çizim boyu (px): gerçek boyun logaritmasıyla büyür (0.1 nm → SIZE[0], 1 nm → SIZE[1]). İki kat tek kuraldadır,
    boy sırası katlar arasında da korunur."""
    return SIZE[0] + (SIZE[1] - SIZE[0]) * math.log10(max(1.0, span_A))


def band_limits(band):
    """Katın yarıçap aralığı (px): atomların içinde kalması gereken şerit."""
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    r_mid = r_in + R_SPLIT * (r_out - r_in)
    if band == "in":                                           # iç kat: formül etiketlerinin sırasının üstünde başlar
        return r_in + LANE_IN + grid.CAP * F_TAG + LANE_PAD, r_mid - 2.0
    return r_mid + 2.0, r_out - EDGE


def main_scale(mol, tier, band="out"):
    s = tier_size(mol["span_A"]) / mol["span_A"]
    if "chain" in mol.get("sites", {}) and "backbone" not in mol.get("sites", {}):
        s *= CHAIN_SCALE
    if band == "in":
        s = min(s, S_IN_MAX)
    ys = [a["p"][1] for a in mol["atoms"]]
    if max(ys) - min(ys) > 1e-6:
        s = min(s, (H_IN if band == "in" else H_OUT) / (max(ys) - min(ys)))
    return s * (DIM_SCALE if tier == "dim" else 1.0)


def recede(dots, x0, k_end, a_end, push, x1=None):
    """Uzun molekülün ucu izleyiciden uzaklaşır: x > x0 olan noktalar giderek küçülür (k_end'e), solar (a_end'e)
    ve derinliğe itilir. Boy, küçülen ölçeğin integraliyle kısalır (perspektif). Döner: [(x, y, z, ton, el, opaklık, boy)]."""
    if x1 is None:
        x1 = max(d[0] for d in dots)
    L = max(1e-6, x1 - x0)
    out = []
    for d in dots:
        x, y, z, tv, el = d[:5]
        if x <= x0:
            out.append((x, y, z, tv, el, 1.0, 1.0))
            continue
        t = min(1.0, (x - x0) / L)
        u = t * t * (3.0 - 2.0 * t)
        k = 1.0 - (1.0 - k_end) * u
        xx = x0 + L * (t - (1.0 - k_end) * (t ** 3 - 0.5 * t ** 4))
        out.append((xx, y * k, z * k - push * u, tv, el, 1.0 - (1.0 - a_end) * u, k ** 0.5))
    return out


class _Hash:
    """Düzlemde daireler için ızgara (yakın komşu sorgusu)."""

    def __init__(self, cell):
        self.c, self.d = cell, {}

    def add(self, x, y, r, tag=None):
        self.d.setdefault((int(x // self.c), int(y // self.c)), []).append((x, y, r, tag))

    def near(self, x, y, reach):
        c = self.c
        i0, i1 = int((x - reach) // c), int((x + reach) // c)
        j0, j1 = int((y - reach) // c), int((y + reach) // c)
        for i in range(i0, i1 + 1):
            for j in range(j0, j1 + 1):
                for it in self.d.get((i, j), ()):
                    yield it

    def hit(self, x, y, r, reach, slack=1.0):
        for (px, py, pr, _t) in self.near(x, y, reach):
            if math.hypot(x - px, y - py) < (r + pr) * slack:
                return True
        return False


def fade(rr):
    """Arka planın dış kenardaki davranışı: (yoğunluk 0..1, ölçek çarpanı). Bant içinde yoğunluk tamdır;
    sınıra yaklaşırken su küçülmeye başlar, sınırın ötesinde seyrelerek söner."""
    r_out = oc.outer(K_RING)
    if rr <= r_out - TAPER:
        return 1.0, 1.0
    d = max(0.0, min(1.0, (r_out + BLEED_OUT - rr) / (BLEED_OUT + TAPER)))
    shrink = SHRINK_MIN + (1.0 - SHRINK_MIN) * d
    if rr <= r_out:
        return 1.0, shrink
    e = max(0.0, min(1.0, (r_out + BLEED_OUT - rr) / BLEED_OUT))
    return e * e * (3.0 - 2.0 * e), shrink


def _ang_overlap(lo1, hi1, lo2, hi2):
    for sh in (-360.0, 0.0, 360.0):
        if lo1 + sh < hi2 and lo2 < hi1 + sh:
            return True
    return False


def zone_gap(z, r, a):
    """(r, a) noktasının bir yazı dilimine uzaklığı (px); içindeyse 0."""
    lo, hi = z["a"]
    if any(lo <= a + sh <= hi for sh in (-360.0, 0.0, 360.0)):
        return max(z["r"][0] - r, r - z["r"][1], 0.0)
    best = 1e9
    for edge in (lo, hi):
        d = math.radians(min(89.0, abs((a - edge + 180.0) % 360.0 - 180.0)))
        rr = max(z["r"][0], min(z["r"][1], r * math.cos(d)))
        best = min(best, math.sqrt(max(0.0, r * r + rr * rr - 2.0 * r * rr * math.cos(d))))
    return best


def in_zone(zones, x, y, rad):
    r, a = oc.to_polar(x, y)
    return any(z["r"][0] - rad < r < z["r"][1] + rad and zone_gap(z, r, a) < rad for z in zones)


# ------------------------------------------------------------------ yerleşim
_LAYOUT = {}


def _labels(zones):
    """On etiketin yay yerleşimi. Dış kenarda yer yoksa (halka adının altı) iç kenara geçer;
    yan yana gelenler saat yönünde itilerek ayrılır."""
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    cap = grid.CAP * F_ITEM
    plan = []
    for key, text, a, _tier in main_rows():
        if key in TAG_ONLY:
            continue
        L = grid.text_len(text, F_ITEM, ITEM_SPACING, mono=True)
        upper = 180.0 < a < 360.0
        band = (r_out - ITEM_GAP - cap, r_out - ITEM_GAP)
        side = "outer"
        span = math.degrees(L / (band[0] if upper else band[1]))
        if key != CANON and any(z["r"][0] < band[1] and band[0] < z["r"][1] and
                                _ang_overlap(a - span / 2, a + span / 2, z["a"][0], z["a"][1]) for z in zones):
            side, band = "inner", (r_in + ITEM_GAP, r_in + ITEM_GAP + cap)
            span = math.degrees(L / (band[0] if upper else band[1]))
        r_base = band[0] if upper else band[1]
        if key == CANON:                                       # kanonik öğe: omurga çentiğinin sağ-iç köşesi
            lo = oc.SPINE_DEG + math.degrees(math.asin(grid.LABEL_X / r_base))
        else:
            lo = a - span / 2
        plan.append({"key": key, "text": text, "side": side, "upper": upper, "r_base": r_base,
                     "band": band, "lo": lo, "span": span})
    for side in ("outer", "inner"):                            # saat yönünde it
        row = sorted((p for p in plan if p["side"] == side), key=lambda p: (p["lo"] - oc.SPINE_DEG) % 360.0)
        for prev, cur in zip(row, row[1:]):
            t_prev = (prev["lo"] - oc.SPINE_DEG) % 360.0 + prev["span"] + LABEL_GAP_DEG
            t_cur = (cur["lo"] - oc.SPINE_DEG) % 360.0
            if t_cur < t_prev:
                cur["lo"] += t_prev - t_cur
        # sabit grid yazılarına (R0, 0.1 nm …) binen etiket geri çekilir; gerekirse önündekiler de sırayla
        fixed = []
        if row:
            band = row[0]["band"]
            for z in zones:
                if z["r"][0] < band[1] + ZGAP and band[0] - ZGAP < z["r"][1]:
                    fixed.append(((z["a"][0] - oc.SPINE_DEG) % 360.0, z["a"][1] - z["a"][0]))
        limit = None                                           # sonraki etiketin başlangıcı (t)
        for cur in reversed(row):
            t = (cur["lo"] - oc.SPINE_DEG) % 360.0
            stops = [zt for zt, zw in fixed if zt + zw > t and zt < t + cur["span"] + LABEL_GAP_DEG]
            if limit is not None:
                stops.append(limit)
            if stops and t + cur["span"] + LABEL_GAP_DEG > min(stops):
                cur["lo"] -= t + cur["span"] + LABEL_GAP_DEG - min(stops)
            limit = (cur["lo"] - oc.SPINE_DEG) % 360.0
    T = grid.Texts()
    for p in plan:
        T.arc(f"r1-{p['key']}", p["text"], p["r_base"], p["lo"] if p["upper"] else p["lo"] + p["span"],
              "start", F_ITEM, oc.INK, mono=True, spacing=ITEM_SPACING, opacity=ITEM_OPACITY,
              inward=not p["upper"])
    return T, plan


def _fit_main(mol, a, s, zones, band="out", obst=None):
    """Molekülün merkez yarıçapı: her atomun yazılara, katın kenarlarına ve engellere (merkezdeki karbonun
    komşuları) uzaklığı ölçülür, en dar boşluğu en geniş yapan yarıçap seçilir. Sığmıyorsa ölçek küçültülür.
    Döner: (ölçek, merkez yarıçapı, en dar boşluk px)."""
    lo, hi = band_limits(band)
    near = [z for z in zones if _ang_overlap(a - 32.0, a + 32.0, z["a"][0], z["a"][1])]
    while True:
        pts = [(p["p"][0] * s, p["p"][1] * s, (R_H if p["el"] == "H" else R_ATOM) * s) for p in mol["atoms"]]
        best, rc = None, lo
        while rc <= hi:
            slack = 1e9
            for x, y, rho in pts:
                r = math.hypot(rc + y, x)
                th = a + math.degrees(math.atan2(x, rc + y))
                slack = min(slack, r - rho - lo, hi - (r + rho))
                for z in near:
                    if z["r"][0] - rho - ZGAP - 1.0 < r < z["r"][1] + rho + ZGAP + 1.0:
                        slack = min(slack, zone_gap(z, r, th) - rho - ZGAP)
                if obst is not None:
                    X, Y = oc.pol(r, th)
                    for (px, py, pr, _t) in obst.near(X, Y, rho + 60.0):
                        slack = min(slack, math.hypot(X - px, Y - py) - rho - pr - ZGAP)
                if best is not None and slack < best[0]:
                    break
            if best is None or slack > best[0]:
                best = (slack, rc)
            rc += 1.0
        if best[0] >= 0.0 or s < 4.0:
            return s, best[1], best[0]
        s *= 0.985


MAIN_GAP = 10.0                     # komşu iki ana molekülün atomları arasında kalması gereken boşluk (px)


def _fit_tier(mols, zones, rows, band, obst, cap0=None):
    """Bir katın moleküllerinin ölçeği ve yeri. rows: [(anahtar, açı, katman)]. Her biri önce kendi başına sığdırılır
    (_fit_main). Komşular birbirine MAIN_GAP'ten yakın düşüyorsa hepsi ortak bir çarpanla küçültülür; boy sırası
    bozulmaz (cap0: bu kattaki hiçbir molekül bundan büyük çizilmez; dış kattaki en küçük çizim boyu).
    Döner: ([(anahtar, açı, katman, ölçek, yarıçap, boşluk)], çarpan, komşu boşluğu)."""
    f = 1.0
    while True:
        res = {}
        for key, a, tier in rows:
            res[key] = list(_fit_main(mols[key], a, main_scale(mols[key], tier, band) * f, zones, band, obst))
        order = sorted(rows, key=lambda m: -mols[m[0]]["span_A"])
        cap = cap0
        for key, a, _tier in order:                            # boy sırası (OWL_SPEC §6.1): küçük olan, büyükten büyük çizilmez
            size = mols[key]["span_A"] * res[key][0]
            if cap is not None and size > cap:
                res[key] = list(_fit_main(mols[key], a, cap / mols[key]["span_A"], zones, band, obst))
                size = mols[key]["span_A"] * res[key][0]
            if res[key][2] >= 0.0:                             # sığmayan öğe (denetimde hata) ötekileri küçültmez
                cap = size
        fits, circles = [], []
        for key, a, tier in rows:
            mol = mols[key]
            s, rc, slack = res[key]
            et, er = frame(a)
            ox, oy = oc.pol(rc, a)
            circles.append((a, [(ox + p["p"][0] * s * et[0] + p["p"][1] * s * er[0],
                                 oy + p["p"][0] * s * et[1] + p["p"][1] * s * er[1],
                                 (R_H if p["el"] == "H" else R_ATOM) * s) for p in mol["atoms"]]))
            fits.append((key, a, tier, s, rc, slack))
        order = sorted(range(len(circles)), key=lambda i: circles[i][0])
        gap = 1e9
        for n, i in enumerate(order):
            A, B = circles[i][1], circles[order[(n + 1) % len(order)]][1]
            gap = min(gap, min(math.hypot(xa - xb, ya - yb) - ra - rb for (xa, ya, ra) in A for (xb, yb, rb) in B))
        if gap >= (MAIN_GAP if band == "out" else INNER_GAP) or f <= 0.5:
            return fits, f, gap
        f = round(f - 0.02, 2)


INNER_GAP = 6.0                     # iç katta komşu iki molekül arasında kalması gereken boşluk (px)


def _fit_mains(mols, zones, obst=None):
    """İki katın yerleşimi: önce dış kat (yapı taşları), sonra iç kat (en küçük moleküller; dış kattaki en küçük
    çizim boyunu aşamaz). Döner: (dış kat, çarpan, boşluk, iç kat, çarpan, boşluk)."""
    out, f_out, gap_out = _fit_tier(mols, zones, [(k, a, t) for k, _x, a, t in main_rows()], "out", obst)
    smallest = min(mols[k]["span_A"] * s for (k, _a, _t, s, _rc, _sl) in out)
    inn, f_in, gap_in = _fit_tier(mols, zones, [(k, a, "in") for k, a, _tag in inner_rows()], "in", obst, cap0=smallest)
    return out, f_out, gap_out, inn, f_in, gap_in


def layout():
    """Bütün yerleşim: yazılar, ön plan, orta plan, arka plan. Bir kez hesaplanır."""
    if _LAYOUT:
        return _LAYOUT
    mols = molecules()
    rng = random.Random(SEED)
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    gz = [z for z in grid.label_zones() if z["r"][0] < r_out and z["r"][1] > r_in]
    T, plan = _labels(gz)
    zones = gz + T.zones
    items, atoms, moat = [], _Hash(24.0), _Hash(24.0)
    sites = []                                                 # yük taşıyan yerler: (x, y, yük)

    def footprint(mol_atoms, rings, ox, oy, et, er, s, tag):
        for a in mol_atoms:
            x, y = a["p"][0] * s, a["p"][1] * s
            X, Y = ox + x * et[0] + y * er[0], oy + x * et[1] + y * er[1]
            atoms.add(X, Y, (R_H if a["el"] == "H" else R_ATOM) * s, tag)
            moat.add(X, Y, (MOAT_H if a["el"] == "H" else MOAT) * s, tag)
        for ring in rings:                                     # halka ortası: su oraya sığmaz
            x = sum(mol_atoms[i]["p"][0] for i in ring) / len(ring) * s
            y = sum(mol_atoms[i]["p"][1] for i in ring) / len(ring) * s
            moat.add(ox + x * et[0] + y * er[0], oy + x * et[1] + y * er[1], MOAT_RING * s, tag)
            if abs(a.get("q", 0.0)) >= 0.45:
                sites.append((X, Y, a["q"]))

    # --- merkezdeki karbonun komşuları (owl_r0b ya da owl_r0c): çemberin dışına taşan atomlar bu halkada yer kaplar
    obst = _Hash(24.0)
    for (X, Y, rad, _el, u) in center().footprint():
        if math.hypot(X - oc.CX, Y - oc.CY) + rad > r_in - 2.0:
            if u < 0.80:                                       # belirgin atomlar: iç kattaki moleküller de uzak durur
                obst.add(X, Y, rad, "R0")
            atoms.add(X, Y, rad, "R0")                         # silikleşen uç: orta ve arka plan üstüne gelmez,
            moat.add(X, Y, rad + R0_CLEAR, "R0")               # atomların arası da boş kalır (yapı tek parça okunsun)

    if center_key() == "DNA":                                  # DNA ipliğinin izi (owl_seam.s0) çemberden çıkıp bu açıda iç katı
        lo_g, hi_g = band_limits("in")                         # geçer: arka plan ve pus bütün yolu, orta plan iç kattaki
        rr = r_in                                              # parçasını açık bırakır (formül sırasında iz, iki formülün
        while rr <= hi_g + 6.0:                                # arasından geçer: etiketlerin yeri değişmez)
            X, Y = oc.pol(rr, S0_GATE[0])
            moat.add(X, Y, 5.5, "S0")
            if lo_g + 7.0 <= rr <= hi_g:
                atoms.add(X, Y, 3.5, "S0")
            rr += 5.0

    # --- ön plan: dış katta etiketli yapı taşları, iç katta en küçük moleküller; sabit açılarda
    fits, main_f, main_gap, fits_in, in_f, in_gap = _fit_mains(mols, zones, obst)
    for key, a, tier, s, rc, slack in fits + fits_in:
        mol = mols[key]
        et, er = frame(a)
        ox, oy = oc.pol(rc, a)
        footprint(mol["atoms"], mol.get("rings", ()), ox, oy, et, er, s, key)
        items.append({"tier": tier, "key": key, "ox": ox, "oy": oy, "et": et, "er": er, "s": s, "rot": None,
                      "a": a, "rc": rc, "slack": slack, "tone": DIM_TONE if tier == "dim" else 1.0,
                      "r_item": 0.5 * mol["span_A"] * s})

    # --- ön plandaki küçük etiketler (orta plandan önce yer tutarlar): iç katın formülleri merkez çemberinin hemen
    #     dışındaki sırada; halka adının altındaki dış kat molekülleri kendi yanlarında
    tags = []
    cap = grid.CAP * F_TAG
    n_tag = {"in": 0, "main": 0, "sec": 0}

    def tag_for(it, parts, color, opacity, where, pads=(3.0, 1.0)):
        """Bir öğenin küçük etiketine boş yer arar (yoksa None; yan etkisi yoktur). pads: öteki yazılara bırakılan
        radyal (px) ve açısal (°) pay."""
        key = it["key"]
        length = _tag_len(parts)
        rc, aa = oc.to_polar(it["ox"], it["oy"])
        if where in ("in", "main"):                            # molekülün radyal yarı boyu (atom yarıçapıyla)
            ys = [a["p"][1] for a in mols[key]["atoms"]]
            R = 0.5 * (max(ys) - min(ys)) * it["s"] + R_ATOM * it["s"]
        else:
            R = it["r_item"] if it.get("ion") else it["r_item"] + R_ATOM * it["s"]
        upper = 180.0 < aa < 360.0
        for side in ((0, 1) if where == "in" else (1, -1)):
            if side == 0:                                      # iç kat: merkez çemberinin hemen dışındaki sıra
                band = (r_in + LANE_IN, r_in + LANE_IN + cap)
            else:
                band = (rc + R + TAG_PAD, rc + R + TAG_PAD + cap) if side > 0 else (rc - R - TAG_PAD - cap, rc - R - TAG_PAD)
            if band[0] < r_in + 4.0 or band[1] > r_out - 4.0:
                continue
            r_base = band[0] if upper else band[1]
            span = math.degrees(length / r_base)
            z = {"key": f"r1-tag-{key}", "r": band, "a": (aa - span / 2, aa + span / 2), "text": "".join(t for t, _l in parts)}
            if any(o["r"][0] < band[1] + pads[0] and band[0] - pads[0] < o["r"][1] and
                   _ang_overlap(z["a"][0] - pads[1], z["a"][1] + pads[1], o["a"][0], o["a"][1]) for o in zones):
                continue
            probe = [oc.pol(0.5 * (band[0] + band[1]), aa + span * (f - 0.5)) for f in (0.0, 0.25, 0.5, 0.75, 1.0)]
            if any(atoms.hit(px, py, 0.5 * cap + 2.0, 40.0) for px, py in probe):
                continue
            return {"zone": z, "r_base": r_base, "a": aa, "span": span, "upper": upper, "parts": parts,
                    "color": color, "opacity": opacity}
        return None

    def commit_tag(tag, where):
        tags.append(tag)
        zones.append(tag["zone"])
        n_tag[where] += 1

    def place_tag(key, parts, color, opacity, where):
        for it in sorted((it for it in items if it["tier"] == where and it["key"] == key), key=lambda it: -it["s"]):
            tag = tag_for(it, parts, color, opacity, where)
            if tag is not None:
                commit_tag(tag, where)
                return True
        return False

    for key, _a, parts in inner_rows():
        place_tag(key, parts, oc.INK, 0.62, "in")
    for key, _t, _a, _tier in main_rows():
        if key in TAG_ONLY:
            place_tag(key, TAG_ONLY[key], oc.INK, 0.70, "main")
    n_tag_in = n_tag["in"] + n_tag["main"]

    # --- orta plan: küçük, sönük tekrarlar; su; serbest Ca2+
    layers = oc.layer_radii(K_RING)
    sec = [(k, n) for k, n in SECONDARY if k in CHARGE or k in mols]
    todo = [k for k, n in sec for _ in range(n) if k not in CHARGE]
    rng.shuffle(todo)
    todo = [k for k, n in sec for _ in range(n) if k in CHARGE] + todo     # iplik önce: Ca2+ yerini garantiye alır
    want_tag = {key: (parts, color, opacity) for key, parts, color, opacity in TAGS}   # etiket alacak türler (ilk yerleşen)
    n_sec = 0
    for key in todo:
        for _try in range(SEC_TRIES):
            u = rng.random()
            tone = SEC_TONE[0] + (SEC_TONE[1] - SEC_TONE[0]) * u
            rot = rot_random(rng)
            if key in CHARGE:
                rad_A = ion_radius(key)
                s = oc.draw_size(2.0 * rad_A * 1e-10, K_RING) / (2.0 * rad_A) * (SEC_SCALE[0] + (SEC_SCALE[1] - SEC_SCALE[0]) * u)
                pts = [{"el": key, "p": (0.0, 0.0, 0.0), "q": float(CHARGE[key])}]
                rads = [rad_A * s * 1.15]
            else:
                mol = mols[key]
                lo, hi = SEC_SCALE_KEY.get(key, SEC_SCALE)
                s = main_scale(mol, "main") * main_f * (lo + (hi - lo) * u)
                pts = [dict(a, p=_mul(rot, a["p"])) for a in mol["atoms"]]
                rads = [(R_H if a["el"] == "H" else R_ATOM) * s for a in pts]
            R = max(math.hypot(a["p"][0], a["p"][1]) * s + r for a, r in zip(pts, rads))
            rr = rng.choice(layers) + rng.uniform(-16.0, 16.0)
            rr = max(r_in + EDGE + R, min(r_out - EDGE - R, rr))
            aa = rng.random() * 360.0
            x, y = oc.pol(rr, aa)
            if abs(x - oc.CX) < SPINE_CLEAR + R and y < oc.CY:
                continue
            xy = [(x + a["p"][0] * s, y - a["p"][1] * s) for a in pts]
            if any(in_zone(zones, X, Y, r + ZGAP) for (X, Y), r in zip(xy, rads)):
                continue
            if any(atoms.hit(X, Y, r + SEC_GAP, r + SEC_GAP + 30.0) for (X, Y), r in zip(xy, rads)):
                continue
            new = {"tier": "sec", "key": key, "ox": x, "oy": y, "et": UP[0], "er": UP[1], "s": s, "tone": tone}
            if key in CHARGE:
                new.update(rot=None, r_item=rads[0], ion=True)
            else:
                new.update(rot=rot, r_item=0.5 * mol["span_A"] * s)
            tag = None
            if key in want_tag:                                # etiket alacak öğe, etiketine de yer olan bir yere konur
                tag = tag_for(new, *want_tag[key], "sec", TAG_CLEAR)
                if tag is None:
                    continue
            n_sec += 1
            for (X, Y), r, a in zip(xy, rads, pts):
                atoms.add(X, Y, r, key)
                moat.add(X, Y, r + 3.0 if key in CHARGE else (MOAT_H if a["el"] == "H" else MOAT) * s, key)
            if key not in CHARGE:
                for ring in mol.get("rings", ()):
                    moat.add(x + sum(pts[i]["p"][0] for i in ring) / len(ring) * s,
                             y - sum(pts[i]["p"][1] for i in ring) / len(ring) * s, MOAT_RING * s, key)
                if abs(a.get("q", 0.0)) >= 0.45:
                    sites.append((X, Y, a["q"]))
            items.append(new)
            if tag is not None:
                commit_tag(tag, "sec")
                del want_tag[key]
            break

    # --- orta plandaki Ca2+ ve suyun küçük etiketi öğeyle birlikte yerleşti; yer bulunamadıysa en yakın boşluğa
    for key, (parts, color, opacity) in list(want_tag.items()):
        place_tag(key, parts, color, opacity, "sec")

    # --- arka plan: su ve iyonlar, Poisson-disk. Yazıların altından da geçer; dış sınırı aşarak söner.
    amb, pts_amb = _Hash(AMB_SPACING), []
    kinds, weights = [k for k, _w in AMBIENT], [w for _k, w in AMBIENT]
    hi_r = r_out + BLEED_OUT
    for _dart in range(AMB_DARTS):
        rr = math.sqrt(rng.random() * (hi_r ** 2 - r_in ** 2) + r_in ** 2)
        aa = rng.random() * 360.0
        if rr < r_in + 4.0:
            continue
        dens, shrink = fade(rr)
        if dens < 1.0 and rng.random() > dens:
            continue
        x, y = oc.pol(rr, aa)
        if abs(x - oc.CX) < SPINE_CLEAR and y < oc.CY:
            continue
        if amb.hit(x, y, AMB_SPACING * 0.5, AMB_SPACING):
            continue
        if moat.hit(x, y, 0.0, 44.0):
            continue
        amb.add(x, y, AMB_SPACING * 0.5)
        pts_amb.append((x, y, rng.choices(kinds, weights)[0], shrink, rr < r_out))
    ions = [(x, y, k) for (x, y, k, _f, _in) in pts_amb if k in CHARGE]
    for (x, y, k) in ions:
        sites.append((x, y, float(CHARGE[k])))
    sh = _Hash(40.0)
    for (x, y, q) in sites:
        sh.add(x, y, 0.0, q)
    for (x, y, k, shrink, _in) in pts_amb:
        s = rng.uniform(*AMB_SCALE) * shrink
        tone = rng.uniform(*AMB_TONE)
        if k in CHARGE:
            items.append({"tier": "amb", "key": k, "ox": x, "oy": y, "et": UP[0], "er": UP[1], "s": s, "rot": None,
                          "tone": tone, "r_item": 6.0, "ion": True})
            continue
        best = None                                            # en yakın yük: su dipolü ona döner
        for (px, py, _r, q) in sh.near(x, y, 26.0):
            d = math.hypot(x - px, y - py)
            if 1e-6 < d < 26.0 and (best is None or d < best[0]):
                best = (d, px, py, q)
        if best is None:
            rot = rot_random(rng)
        else:
            d, px, py, q = best
            sg = 1.0 if q > 0 else -1.0                         # artı yük: O iyona bakar (H'ler dışa); eksi yük: H'ler iyona
            dx, dy = sg * (x - px) / d, sg * (y - py) / d       # dipolün ekrandaki yönü (O'dan H'lere)
            th = math.atan2(-dx, -dy)                           # görünüm +y'si (dx, -dy_ekran)'a dönsün
            tilt = rot_random(rng)
            small = tuple(tuple((1.0 if i == j else 0.0) * 0.75 + 0.25 * tilt[i][j] for j in range(3)) for i in range(3))
            rot = _matmul(rot_z(th), _orthonormal(small))
        items.append({"tier": "amb", "key": k, "ox": x, "oy": y, "et": UP[0], "er": UP[1], "s": s, "rot": rot,
                      "tone": tone, "r_item": 6.0})
    # --- pus: boşlukları dolduran tek tek noktalar (moleküllerin çevresindeki boşluğa girmez; sınırı aşar)
    haze, n_haze_in = [], 0
    while n_haze_in < HAZE_N:
        rr = math.sqrt(rng.random() * (hi_r ** 2 - r_in ** 2) + r_in ** 2)
        x, y = oc.pol(rr, rng.random() * 360.0)
        if rr < r_in + 3.0 or (abs(x - oc.CX) < SPINE_CLEAR - 4.0 and y < oc.CY):
            continue
        dens, shrink = fade(rr)
        if dens < 1.0 and rng.random() > dens:
            continue
        if moat.hit(x, y, 0.0, 44.0):
            continue
        n_haze_in += rr < r_out
        haze.append((x, y, rng.uniform(*HAZE_R) * (0.55 + 0.45 * shrink), "H" if rng.random() < 0.2 else "O",
                     rng.uniform(*HAZE_V), rng.uniform(*HAZE_OP)))
    sec_keys = {}
    for it in items:
        if it["tier"] == "sec":
            sec_keys[it["key"]] = sec_keys.get(it["key"], 0) + 1
    amb_keys = {}
    for (_x, _y, k, _f, inside) in pts_amb:
        if inside:
            amb_keys[k] = amb_keys.get(k, 0) + 1
    n_in = sum(1 for p in pts_amb if p[4])
    _LAYOUT.update(T=T, plan=plan, zones=zones, items=items, n_sec=n_sec, n_amb=n_in, n_bleed=len(pts_amb) - n_in,
                   n_ion=sum(1 for p in pts_amb if p[4] and p[2] in CHARGE), sites=len(sites), tags=tags, haze=haze,
                   n_haze_in=n_haze_in, sec_keys=sec_keys, amb_keys=amb_keys, main_f=main_f, main_gap=main_gap,
                   in_f=in_f, in_gap=in_gap, n_tag_in=n_tag_in, missing=missing())
    return _LAYOUT


def _orthonormal(M):
    """Dönmeye yakın bir matrisi öz dönmeye çek (Gram–Schmidt)."""
    a = M[0]
    n = math.sqrt(sum(c * c for c in a))
    a = tuple(c / n for c in a)
    b = M[1]
    d = sum(a[i] * b[i] for i in range(3))
    b = tuple(b[i] - d * a[i] for i in range(3))
    n = math.sqrt(sum(c * c for c in b))
    b = tuple(c / n for c in b)
    c = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
    return (a, b, c)


def reset():
    """Yerleşimi unut (merkez değişince yeniden kurulur)."""
    _LAYOUT.clear()
    _ROWS.clear()


def label_zones():
    """R1 etiketlerinin kapladığı halka dilimleri (owl_check çakışma denetimi için)."""
    L = layout()
    return L["T"].zones + [t["zone"] for t in L["tags"]]


def _tag_svg(k, t):
    """Küçük etiket: yay üzerinde, alt/üst simgeli (tspan dy ile; her çizicide çalışır)."""
    pad = t["span"] * 0.5 + 3.0
    if t["upper"]:
        d = oc.arc_path(t["r_base"], t["a"] - pad, t["a"] + pad)
    else:
        d = oc.arc_path(t["r_base"], t["a"] + pad, t["a"] - pad)
    body, shift = "", 0.0
    for text, lvl in t["parts"]:
        want = -0.36 * F_TAG * lvl                      # üst simge yukarı (dy eksi), alt simge aşağı
        size = F_TAG if lvl == 0 else TAG_SMALL
        body += f'<tspan dy="{oc.num(want - shift)}" font-size="{oc.num(size)}">{oc.esc(text)}</tspan>'
        shift = want
    head = (f'<text font-family="{oc.FONT_MONO}" font-size="{F_TAG}" letter-spacing="{TAG_SPACING}" text-anchor="middle"')
    tp = f'><textPath xlink:href="#t-r1-tag{k}" startOffset="50%" text-anchor="middle">{body}</textPath></text>'
    return (f'<path id="t-r1-tag{k}" d="{d}"/>',
            f'{head} fill="{grid.HALO}" stroke="{grid.HALO}" stroke-width="4" stroke-linejoin="round" opacity="0.78"{tp}',
            f'{head} fill="{t["color"]}" opacity="{t["opacity"]}"{tp}')


# ------------------------------------------------------------------ çizim
def defs():
    L = layout()
    return "\n".join([
        '<radialGradient id="r1Ca" cx="50%" cy="50%" r="50%">'
        f'<stop offset="0%" stop-color="{oc.CALCIUM}" stop-opacity="0.9"/>'
        f'<stop offset="45%" stop-color="{oc.CALCIUM}" stop-opacity="0.35"/>'
        f'<stop offset="100%" stop-color="{oc.CALCIUM}" stop-opacity="0"/></radialGradient>',
        *[f'<radialGradient id="r1g-{el}" cx="50%" cy="50%" r="50%">'
          f'<stop offset="0%" stop-color="{shade(el, 0.80, 1.0)}" stop-opacity="0.85"/>'
          f'<stop offset="50%" stop-color="{shade(el, 0.55, 1.0)}" stop-opacity="0.38"/>'
          f'<stop offset="100%" stop-color="{shade(el, 0.30, 1.0)}" stop-opacity="0"/></radialGradient>'
          for el in GLOW_R],
        *L["T"].defs,
        *[_tag_svg(k, t)[0] for k, t in enumerate(L["tags"])],
    ])


def _k(s, tier):
    return K0 * s ** KP * {"main": 1.0, "dim": 1.0, "in": 1.0, "sec": K_SEC, "amb": K_AMB}[tier]


def build(info=None, text=True):
    """R1 katmanının SVG parçası. text=False: etiketler yazılmaz (içerik aynı kalır)."""
    L = layout()
    mols = molecules()
    rng = random.Random(SEED + 7)
    groups, glow_sec, stats = [], [], {"main": 0, "dim": 0, "in": 0, "sec": 0, "amb": 0}
    per_item = {}

    def new():
        return oc.Stipple(r_step=0.1, op_step=0.05, by_radius=True)

    Q = ostyle.of(K_RING)                                   # çizim hâli: A'da bütün çarpanlar 1
    ostyle.DRAWN[(K_RING, "adsiz")] = 0
    sil_sec = []
    st_amb, st_sec = new(), new()
    oc.Stipple.count(K_RING, "start")
    oc.Stipple.count(K_RING, "su")
    for (x, y, r, el, v, op) in L["haze"]:
        st_amb.add(x, y, r, shade(el, v, 0.62), op * Q["haze"])
    for it in L["items"]:
        oc.Stipple.count(K_RING, "su" if it["key"] == "HOH" else "diger")
        tier = it["tier"]
        front = tier in ("main", "dim", "in")
        st = st_amb if tier == "amb" else st_sec if tier == "sec" else new()
        K = _k(it["s"], tier)
        q = Q["main" if front else tier]
        if tier == "sec" and (it.get("ion") or it["key"] == "HOH"):
            q = Q["sec_water"] if it["key"] == "HOH" else Q["sec_ion"]   # su her yerde en sönük; iyon bir buluttur, gövdesi yok
        glow, sil = [], []
        if it.get("ion"):
            dots = ion_dots(it["key"], K, rng)
            if tier == "sec" and it["key"] == "Ca" and CA_GLOW > 0:
                glow.append(f'<circle cx="{it["ox"]:.1f}" cy="{it["oy"]:.1f}" r="{it["r_item"] * 1.9:.1f}" '
                            f'fill="url(#r1Ca)" opacity="{CA_GLOW * it["tone"] * Q["ca_glow"]:.3f}"/>')
        else:
            mol = mols[it["key"]]
            dots = molecule_dots(mol, K, rng, it["rot"], glint=front and GLINT > 0)
            if GLOW > 0 and tier != "amb":
                atoms = mol["atoms"] if it["rot"] is None else [dict(a, p=_mul(it["rot"], a["p"])) for a in mol["atoms"]]
                fade = None
                if front and it["key"] in RECEDE:              # ışık da uçla birlikte küçülür ve söner
                    x0, k_end, a_end, push = RECEDE[it["key"]]
                    x1 = max(a["p"][0] for a in atoms)
                    far = recede([(a["p"][0], a["p"][1], a["p"][2], 0.0, a["el"]) for a in atoms], x0, k_end, a_end, push, x1)
                    if q["sil"]:
                        sil = atom_silhouette([dict(a, p=(f[0], f[1], f[2])) for a, f in zip(atoms, far)], it["ox"], it["oy"],
                                              it["et"], it["er"], it["s"], it["r_item"], q["sil"], fade=[(f[5], f[6]) for f in far])
                    atoms = [dict(a, p=(f[0], f[1], f[2])) for a, f in zip(atoms, far) if f[5] > 0.45]
                elif q["sil"]:
                    sil = atom_silhouette(atoms, it["ox"], it["oy"], it["et"], it["er"], it["s"], it["r_item"], q["sil"])
                glow = atom_glows(atoms, it["ox"], it["oy"], it["et"], it["er"], it["s"], it["r_item"], it["tone"],
                                  k=q["glow"]) if q["glow"] > 0.0 else []
            if front and it["key"] in RECEDE:
                x0, k_end, a_end, push = RECEDE[it["key"]]
                dots = recede(dots, x0, k_end, a_end, push, max(a["p"][0] for a in mol["atoms"]))
        n = draw_dots(st, dots, it["ox"], it["oy"], it["et"], it["er"], it["s"], it["r_item"], it["tone"],
                      DOT[tier], OPAC[tier] * q["dot"]) if q["dot"] > 0.0 else 0
        stats[tier] += n
        if front:
            per_item[it["key"]] = n
            groups.append("\n".join([f'<g id="R1-{"in-" if tier == "in" else ""}{it["key"]}">', *glow, *sil, st.svg(), "</g>"]))
        else:
            glow_sec += glow
            sil_sec += sil
    oc.Stipple.count(K_RING)
    T = L["T"]
    if info is not None:
        info.update(dots=sum(stats.values()) + len(L["haze"]), tiers=dict(stats, haze=len(L["haze"])), per_item=per_item,
                    n_sec=L["n_sec"], n_amb=L["n_amb"], n_bleed=L["n_bleed"], n_ion=L["n_ion"],
                    main_f=L["main_f"], main_gap=L["main_gap"], in_f=L["in_f"], in_gap=L["in_gap"], n_tag_in=L["n_tag_in"],
                    missing=L["missing"],
                    tags=[t["zone"]["text"] for t in L["tags"]],
                    sec_keys=L["sec_keys"], amb_keys=L["amb_keys"],
                    items=[{k: it[k] for k in ("key", "tier", "a", "rc", "s", "slack")} for it in L["items"]
                           if it["tier"] in ("main", "dim", "in")])
    return "\n".join([
        '<g id="R1">',
        st_amb.svg("R1-ambient"),
        '<g id="R1-glow">', *glow_sec, "</g>",
        *(['<g id="R1-secondary-body">', *sil_sec, "</g>"] if sil_sec else []),
        st_sec.svg("R1-secondary"),
        *groups,
        *(['<g id="R1-labels">', '<g id="R1-label-halo">', *T.halo, *[_tag_svg(k, t)[1] for k, t in enumerate(L["tags"])],
           "</g>", *T.ink, *[_tag_svg(k, t)[2] for k, t in enumerate(L["tags"])], "</g>"] if text else []),
        "</g>",
    ])
