# -*- coding: utf-8 -*-
"""
owl_r0.py — R0 · KARBON ATOMU (çekirdek disk)

Tez: karbon dört bağ yapar.

Fizik ve örnekleme owl_carbon_reference.py'den gelir. O dosyaya dokunulmaz ve
burada yeniden türetilmez: radyal fonksiyonlar, ters-CDF örnekleyici, taban
kurucu ve renk rampası oradan çağrılır. Bu modül bulutu poster tuvaline taşır.

Gerçeğe sadık sürümler
  A  referans, olduğu gibi
     (psi = +1/2 R2s + 3/2 R2p cos g ; yönler izdüşümde 1'e çekilmiş)
  B  iki geometri düzeltmesi, görünüm aynı
     1. büyük lob bağ yönüne bakar:  psi = -1/2 R2s + 3/2 R2p cos g
        (R2s'nin r > 2/Z kısmı negatiftir; artı işaret büyük lobu -u'ya atar)
     2. yönler gerçek birim vektör: bütün bağ açıları 109.47°
  C  B + doymayan parlaklık eğrisi: her lob kendi tepe yoğunluğuna göre
     tonlanır, dört lob tek tek okunur

  Ölçek: R0 diski log haritanın parçası değil, tek atoma bakan doğrusal bir
  mercektir. Referanstaki oranla valans yoğunluğu diskin %86'sına yayılır;
  disk kenarı ~0.151 nm'ye, valans tepesi (0.074 nm) yarıçapın yarısına düşer.

İllüstratif sürümler  D1 (hafif) · D2 (orta) · D3 (güçlü)
  Amaç: gerçekten sapsa da somut olsun; bağ yapısı daha belirgin olsun.
  Görünüm A'dan gelir (aynı renk rampası, aynı boy aralığında noktalar); yapı,
  çekirdekte birleşen dört damla lob. Ders kitabındaki sp3 çiziminin
  nokta-yoğunluk hâli.

  Gerçekten bilerek sapılan yerler
    1. 2s'nin iç düğümü atılır: 2s için de 2p'nin radyal fonksiyonu kullanılır
       (Slater tipi orbital). Loblar çekirdeğe kadar iner, arada boşluk kalmaz.
    2. keskinleştirme: nokta yoğunluğu, gerçek yoğunluğun n. kuvvetiyle orantılı
    3. inceltme: lob eksenine dik uzaklık q ile çarpılır (gerçek sp3 lobu
       ders kitabı çizimlerinden çok daha şişmandır; dördü üst üste biner)
    4. küçük arka lob çizilmez
    5. hafif perspektif ve derinlik tonu: öne gelen lob büyük ve krem,
       arkaya gidenler küçük ve amber
    6. ölçek: lob ucu diskin %87'sine gelir. Böylece çember karbonun dış sınırına (van der Waals yarıçapı,
       0.170 nm; elektronların ~%98'i içinde) denk düşer: gerçek atomda valans yoğunluğunun %92'si 0.148 nm'lik
       kürenin içindedir, 0.148 / 0.170 = 0.87. Lobların en yoğun yeri yarıçapın %42'sinde (gerçekte 0.067–0.074 /
       0.170 = %40–43). Çemberin üstündeki "0.1 nm" atomun boyu değil, log ölçeğin başladığı çizgidir.

  Korunanlar: dört yön ve 109.47° açılar, -22° eğim (yukarı bağ tam 270°'de),
  nokta nokta yoğunluk dili (çizgi yok, top yok), çekirdeğin bir ışık noktası
  olması, referansın örnekleyicisi ve renk rampası.

  Seviye = (n, q). Lob yarı açıklığı (yoğunluğun yarıya düştüğü açı):
  gerçek ±52°  →  D1 ±43°  ·  D2 ±29°  ·  D3 ±19°

Bağlı karbon  (BONDS = True; 26 Aralık 2026)
  Merkezdeki karbon tek başına değildir: dört lobunun ucunda H, H, O–H ve C durur (β-D-glukozun C6'sı). Komşuları ve
  ondan sonra süren, uzaklaştıkça küçülüp silikleşen yapıyı owl_r0b.py çizer; bu modül karbonun kendi bulutunu çizer
  ve lobları bağ boyuna göre kısaltır (lob ucu bağ boyunun %86'sı). BONDS = False eski, tek başına karbonu verir.

DNA'nın karbonu  (CENTER = "DNA"; 30 Aralık 2026)
  Amaç: tek karbon çemberi doldurmasın; komşuları karbonun sınırının dışında dursun (atomun boşluğu daha net görünür,
  hem de doğrudur); dörtlü orbital küçülsün ve uzasın; atomun boş yapısı ve dörtlü orbital bilimsel gerçekliğe
  yaklaşsın.
  Merkezdeki karbon DNA omurgasındaki bir nükleotidin C5′ karbonudur; komşularını ve iki yanda süren yapıyı owl_r0c.py
  çizer. Bu modülde değişenler (yalnız CENTER = "DNA" iken; "GLC" 26 Aralık'taki glukozlu merkezi bayt bayt aynı verir):
    mercek     çember = 0.230 nm ölçeğinde: karbonun bulutu bağ boylarıyla aynı ölçekte çizilir (owl_r0c.cloud_lens;
               eskiden bağ boylarına göre 1.65 kat büyüktü). Karbonun sınırı kovalent yarıçaptır (0.077 nm):
               çemberin üçte biri. Sınırın dışındaki her şey uzaklaştıkça küçülür (owl_r0c).
    seviye E   loblar D2'den ince ve uzun (yarı açıklık ±14°; D2'de ±29°); her lobun karşısında küçük bir arka lob
               (gerçek sp3 hibridinde vardır; D sürümlerinde çizilmiyordu): BACK_LOBE = (nokta payı, boy, ton).
               Noktalar küçük ve sık, iç kabuk seyrek (FINE).
    boşluk     çemberi dolduran hale yerine karbonun kendi sınırında sönük bir ışık; lobların arası boş kalır.
"""

import math
import random
import re

import owl_core as oc
import owl_carbon_reference as ref

VARIANT = "D2"                # varsayılan; owl_build.py --r0 A|B|C|D1|D2|D3
ILLUS = {"D1": (1.0, 0.72), "D2": (1.4, 0.56), "D3": (2.0, 0.44),   # illüstratif seviyeler: (n keskinlik, q incelik)
         "E": (2.1, 0.32)}    # E: ince ve uzun loblar (yarı açıklık ±14°), küçük arka lob (DNA'nın karbonu; 30 Aralık 2026)
VARIANTS = ("A", "B", "C") + tuple(ILLUS)
N_VALENCE = {"A": 15000, "B": 15000, "C": 36000,   # A, B: referanstaki sayı; C'de sönük nokta çok, gövde için daha fazlası
             "D1": 32000, "D2": 32000, "D3": 32000, "E": 86000}
CENTER = "DNA"                # merkezdeki karbonun molekülü: "DNA" (DNA omurgasının C5′'ü; owl_r0c) | "GLC" (glukozun C6'sı; owl_r0b)
CENTERS = ("DNA", "GLC")
VARIANT_OF = {"DNA": "E", "GLC": VARIANT}   # merkeze göre varsayılan karbon sürümü
BACK_LOBE = {"E": (0.06, 0.30, 0.70)}   # küçük arka lob: (ön lobun nokta sayısının payı, boyunun katı, ton çarpanı)
FINE = {"E": (0.52, 400)}     # küçük bulut ince işlenir: (nokta ölçeğinin katı, 1s iç kabuğun nokta sayısı). Bulut küçülünce
                              # noktalar da küçülür ve sıklaşır; iç kabuk seyrelir (çekirdeğin çevresi boş görünsün)
ATOM_GLOW = 0.16              # DNA'nın karbonu: karbonun kendi sınırındaki (kovalent yarıçap) sönük ışığın opaklığı
HALO_DNA = 0.55               # DNA'nın karbonu: çemberi dolduran halenin opaklığı (GLC'de 1)
N_CORE = 2800
SEED = ref.SEED               # 1204 (C-12)

A0_NM = 0.0529177             # Bohr yarıçapı
R_REF, FILL = 2.45, 0.86      # ref.build() içindeki sabitler
DOT_PX = 1.0                  # nokta ölçeği: referansın kendi boyları (0.5–2.2 px), eski posterdeki gibi
GAMMA_C = 2.0                 # C sürümünün ton eğrisi: ton = (yoğunluk / lob tepesi)^2

# --- illüstratif sürümlerin ortak ayarları (seviyeler yalnız n ve q ile ayrılır)
D_FILL = 0.87                 # lob ucu (3B) = D_FILL × disk yarıçapı  (çember = 0.170 nm; önce 0.76 idi)
D_REF_TIP = 0.76 * 213.6      # N_VALENCE'ın ayarlandığı lob ucu (px): nokta sayısı bulutun alanıyla orantılı tutulur
D_CONT = 0.92                 # "lob ucu": lob ağırlığının bu kadarını içine alan uzaklık
D_CULL = 1.20                 # lob ucunun bu katından uzağa düşen seyrek noktalar çizilmez
D_CAM = 5.0                   # perspektif: kamera uzaklığı (disk yarıçapı cinsinden); 0 = perspektif yok
D_TONE = (3.0, 1.1)           # ton = min(1, k × yoğunluk / lob tepesi) ^ g  → gövde A'daki gibi kreme doyar
D_WARM = 0.45                 # arkadaki noktanın tonu bu kata kadar düşer (krem → amber)
D_SHADE = (0.80, 1.10)        # parlaklık çarpanı: en arkada / en önde
D_DEPTH = 0.55                # derinlik ölçeği: z bu kadar disk yarıçapında doyar
D_GLOW = 0.22                 # her lobun altındaki yumuşak ışığın gücü
D_CORE = (0.35, 0.60)         # 1s iç kabuk noktalarının tonu: taban + yoğunluğa bağlı pay
BONDS = True                  # karbon komşularıyla çizilir (owl_r0b: H, H, O–H, C ve süren yapı); False = tek başına


def bonded():
    """Merkezdeki karbonun komşularını çizen modül: CENTER'a göre owl_r0c (DNA) ya da owl_r0b (glukoz)."""
    if CENTER == "DNA":
        import owl_r0c
        return owl_r0c
    import owl_r0b
    return owl_r0b


def active_variant():
    """Posterdeki karbon sürümü (merkeze göre)."""
    return VARIANT_OF[CENTER] if BONDS else VARIANT


# ---------------------------------------------------------------- fizik
def sp3_true(r, cos_g):
    """Büyük lobu +u yönünde olan sp3 hibridinin yoğunluğu."""
    psi = -0.5 * ref.R2s(r) + 1.5 * ref.R2p(r) * cos_g
    return psi * psi


def density(variant):
    return ref.sp3_density if variant == "A" else sp3_true


def dirs_reference():
    """Referanstaki yönler: (x, y) izdüşümü 1'e çekilip z eklenmiş, sonra
    yeniden normalize edilmiş. Bağ açıları 100.5°–122.6° arasına bozulur."""
    out = []
    for (ux, uy, z, _L) in ref._dirs():
        n = math.sqrt(ux * ux + uy * uy + z * z) or 1e-9
        out.append((ux / n, uy / n, z / n))
    return out


def dirs_true():
    """Gerçek tetrahedron, ekran-x ekseni etrafında ref.TILT (-22°) eğik.
    u1'in x bileşeni sıfır olduğundan yukarı bağ tam 270°'de kalır."""
    h = math.sqrt(1.0 - 1.0 / 9.0)
    raw = [(0.0, -1.0, 0.0)]
    for phi in (90.0, 210.0, 330.0):
        a = math.radians(phi)
        raw.append((h * math.cos(a), 1.0 / 3.0, h * math.sin(a)))
    ca, sa = math.cos(ref.TILT), math.sin(ref.TILT)
    return [(x, y * ca - z * sa, y * sa + z * ca) for (x, y, z) in raw]


def dirs(variant):
    return dirs_reference() if variant == "A" else dirs_true()


def lobe_peak():
    """Bağ ekseni boyunca lobun tepe yoğunluğu (çekirdek dibindeki sivri uç hariç)."""
    return max(sp3_true(0.30 + i * 0.002, 1.0) for i in range(2000))


# ------------------------------------------------------------- örnekleme
def sample(variant, n_val, n_core=N_CORE, seed=SEED):
    """Nokta listesi, a0 biriminde: (x, y, z/|r|, rho, lob).  lob = -1 → 1s çekirdek.

    Örnekleyici referansın kendisidir; B/C için yalnız yoğunluk fonksiyonu ve
    yön listesi değiştirilir, iş bitince referans modülü eski hâline döner."""
    dens, saved = density(variant), (ref.sp3_density, ref.rng)
    ref.sp3_density, ref.rng = dens, random.Random(seed)
    try:
        dots, per = [], n_val // 4
        for li, u in enumerate(dirs(variant)):
            ex, ey = ref._basis(u)
            for (rr, g, ph) in ref.sample_sp3(per):
                s, c = math.sin(g), math.cos(g)
                cp, sp = math.cos(ph), math.sin(ph)
                vx = u[0] * c + (ex[0] * cp + ey[0] * sp) * s
                vy = u[1] * c + (ex[1] * cp + ey[1] * sp) * s
                vz = u[2] * c + (ex[2] * cp + ey[2] * sp) * s
                dots.append((vx * rr, vy * rr, vz, dens(rr, c), li))
        mx1s = max(ref.R1s(i * 0.002) ** 2 for i in range(1, 700))
        for (x, y, z) in ref.sample_1s(n_core):
            rr = math.sqrt(x * x + y * y + z * z) or 1e-9
            dots.append((x, y, z / rr, ref.R1s(rr) ** 2 / mx1s * 0.55, -1))
    finally:
        ref.sp3_density, ref.rng = saved
    return dots


def tone(dots, variant, gamma=None):
    """Yerel yoğunluk → 0..1 ton.  A ve B: referanstaki eğri (en büyük değerin
    1/3.4'ünde doyar; lobun iç yarısı tek tona düşer).  C: valans noktaları
    lobun tepe yoğunluğuna oranlanır ve üssü alınır; 1s çekirdeği aynı kalır."""
    gamma = GAMMA_C if gamma is None else gamma
    mxd = max(d[3] for d in dots)
    if variant != "C":
        return [min(1.0, d[3] / mxd * 3.4) for d in dots]
    pk = lobe_peak()
    return [min(1.0, d[3] / mxd * 3.4) if d[4] < 0 else min(1.0, d[3] / pk) ** gamma
            for d in dots]


def _size(dv, depth):
    """Referanstaki yarıçap çarpanı (birimsiz; ölçek dışarıdan verilir)."""
    return (0.55 + 1.35 * dv ** 0.8) * (0.86 + 0.28 * depth)


def _alpha(dv, depth):
    return min(0.96, 0.20 + 0.80 * dv ** 0.55) * (0.72 + 0.34 * depth)


# ------------------------------------------------------- illüstratif lob
def psi_lobe(r, cos_g):
    """Düğümsüz sp3 lobu. Radyal kısım 2p'ninki (2s için de; Slater tipi),
    açısal kısım (1/2 + 3/2 cos g), eksende 1 olacak şekilde ölçekli.
    Açısal düğüm cos g = -1/3'te, yani öteki üç bağın yönünde."""
    a = (0.5 + 1.5 * cos_g) / 2.0
    return ref.R2p(r) * a if a > 0.0 else 0.0


def _lobe_weight(n):
    """Örnekleme ağırlığı: (yoğunluk)^n, yalnız öndeki yarıküre."""
    def w(r, cos_g):
        if cos_g <= 0.0:
            return 0.0
        p = psi_lobe(r, cos_g)
        return (p * p) ** n
    return w


_CACHE = {}


def lobe_peak_illus():
    """Düğümsüz lobun eksen üzerindeki tepe yoğunluğu (r = 2/Z)."""
    if "peak" not in _CACHE:
        _CACHE["peak"] = max(psi_lobe(i * 0.002, 1.0) ** 2 for i in range(1, 2000))
    return _CACHE["peak"]


def lobe_stats(n, q, cont=None, nr=420, ng=180, rmax=4.0, bins=400):
    """İnceltilmiş lobun (a0 biriminde) radyal dağılımından iki uzaklık:
    mod = noktaların en sık düştüğü uzaklık, uç = ağırlığın `cont` kadarını içeren uzaklık.
    Sayısal integral; örnekleme gürültüsünden bağımsız."""
    cont = D_CONT if cont is None else cont
    key = (n, q, cont)
    if key not in _CACHE:
        w, h = _lobe_weight(n), [0.0] * bins
        for i in range(nr):
            r = (i + 0.5) * rmax / nr
            for j in range(ng // 2):
                g = (j + 0.5) * math.pi / ng
                c, s = math.cos(g), math.sin(g)
                b = int(math.hypot(r * c, q * r * s) / rmax * bins)
                if b < bins:
                    h[b] += w(r, c) * r * r * s
        smooth = [sum(h[max(0, k - 4):k + 5]) for k in range(bins)]
        mode = (max(range(bins), key=lambda k: smooth[k]) + 0.5) * rmax / bins
        total, run, tip = sum(h), 0.0, rmax
        for k in range(bins):
            run += h[k]
            if run >= cont * total:
                tip = (k + 1) * rmax / bins
                break
        _CACHE[key] = (mode, tip)
    return _CACHE[key]


def half_width(n=1.0, q=1.0):
    """Lob yarı açıklığı (derece): çizilen yoğunluğun eksendekinin yarısına düştüğü açı.
    n = 1, q = 1 gerçek (düğümsüz) sp3 lobudur: ±52.4°."""
    a = 0.5 ** (1.0 / (2.0 * n))
    g = math.acos(max(-1.0, min(1.0, (2.0 * a - 0.5) / 1.5)))
    return math.degrees(math.atan(q * math.tan(g)))


def _build_illus(R_px, variant, n_val, n_core, seed, dot_px, clip, cx, cy, info, reach=None, lens=1.0, atom_px=None):
    """İllüstratif sürümlerin çizimi. Noktalar yine referansın ters-CDF
    örnekleyicisinden gelir; değişen, örneklenen yoğunluk ve sonrasındaki inceltmedir.
    lens < 1: bulut çemberin bu kadarına küçülür (çember daha geniş bir yere bakar); atom_px: karbonun sınırı (px)
    verilirse çemberi dolduran hale söner, karbonun kendi sınırına sönük bir ışık gelir."""
    n, q = ILLUS[variant]
    mode, tip = lobe_stats(n, q)
    R_disc, R_px = R_px, R_px * lens                           # çember · bulutun ölçeğini veren yarıçap
    SC = D_FILL * R_px / tip                                   # px / a0
    peak, (kt, gt), (dlo, dhi) = lobe_peak_illus(), D_TONE, D_SHADE
    saved = (ref.sp3_density, ref.rng)
    ref.sp3_density, ref.rng = _lobe_weight(n), random.Random(seed)
    rows = []                                                  # (x, y, z, ton, lob)   px
    try:
        per = n_val // 4
        for li, u in enumerate(dirs_true()):
            ex, ey = ref._basis(u)
            fr = reach[li] if reach else 1.0                    # bağlı karbon: lob komşu çekirdeğin önünde biter
            for (rr, g, ph) in ref.sample_sp3(per):
                c, s = math.cos(g), math.sin(g)
                if c <= 0.0:
                    continue
                t, sp = rr * c, q * rr * s                     # eksen boyunca / eksene dik (inceltilmiş)
                if math.hypot(t, sp) > D_CULL * tip:
                    continue
                cp, sn = math.cos(ph), math.sin(ph)
                dv = min(1.0, kt * psi_lobe(rr, c) ** 2 / peak) ** gt
                rows.append(((u[0] * t + (ex[0] * cp + ey[0] * sn) * sp) * SC * fr,
                             (u[1] * t + (ex[1] * cp + ey[1] * sn) * sp) * SC * fr,
                             (u[2] * t + (ex[2] * cp + ey[2] * sn) * sp) * SC * fr, dv, li))
            if variant in BACK_LOBE:                           # küçük arka lob: ön lobun küçültülmüş aynası (−u yönünde)
                share, length, tone_k = BACK_LOBE[variant]
                for (rr, g, ph) in ref.sample_sp3(int(round(per * share))):
                    c, s = math.cos(g), math.sin(g)
                    if c <= 0.0:
                        continue
                    t, sp = -rr * c * length, q * rr * s * length
                    cp, sn = math.cos(ph), math.sin(ph)
                    dv = tone_k * min(1.0, kt * psi_lobe(rr, c) ** 2 / peak) ** gt
                    rows.append(((u[0] * t + (ex[0] * cp + ey[0] * sn) * sp) * SC,
                                 (u[1] * t + (ex[1] * cp + ey[1] * sn) * sp) * SC,
                                 (u[2] * t + (ex[2] * cp + ey[2] * sn) * sp) * SC, dv, -2))
        mx1s = max(ref.R1s(i * 0.002) ** 2 for i in range(1, 700))
        for (x, y, z) in ref.sample_1s(n_core):                # 1s iç kabuk: çekirdeğin çevresinde sıkı bir düğüm
            rr = math.sqrt(x * x + y * y + z * z) or 1e-9
            rows.append((x * SC, y * SC, z * SC,
                         D_CORE[0] + D_CORE[1] * (ref.R1s(rr) ** 2 / mx1s) ** 0.5, -1))
    finally:
        ref.sp3_density, ref.rng = saved
    rows.sort(key=lambda d: d[2])                              # arkadan öne

    st, kept, acc = oc.Stipple(r_step=0.05, op_step=0.02, by_radius=True), 0, {}
    for (x, y, z, dv, li) in rows:
        f = 1.0 / (1.0 - z / (D_CAM * R_px)) if D_CAM else 1.0  # perspektif: yakın olan büyür
        X, Y = x * f, y * f
        depth = 0.5 + 0.5 * max(-1.0, min(1.0, z / (D_DEPTH * R_px)))
        if li >= 0:                                            # lob ışığı için ton ağırlıklı momentler
            a = acc.setdefault(li, [0.0] * 7)
            a[0] += dv
            a[1] += dv * X
            a[2] += dv * Y
            a[3] += dv * X * X
            a[4] += dv * Y * Y
            a[5] += dv * X * Y
            a[6] += dv * depth
        if clip and math.hypot(X, Y) > R_disc - 1.5:
            continue
        dq = round(depth * 16) / 16
        vq = round(dv * (D_WARM + (1.0 - D_WARM) * dq) * 40) / 40          # uzak nokta rampada aşağı iner
        st.add(cx + X, cy + Y, (0.55 + 1.35 * dv ** 0.8) * (0.80 + 0.40 * depth) * f * dot_px,
               ref.shade(vq, ((dlo + (dhi - dlo) * dq) - 0.78) / 0.32),     # ref.shade'in çarpanı 0.78 + 0.32 × derinlik
               min(0.96, 0.20 + 0.80 * dv ** 0.55) * (0.66 + 0.40 * depth))
        kept += 1

    glows = []                                                 # her lobun altına yumuşak elips ışık, arkadan öne
    for li, a in sorted(acc.items(), key=lambda kv: kv[1][6] / kv[1][0]):
        w = a[0]
        mx, my = a[1] / w, a[2] / w
        sxx, syy, sxy = a[3] / w - mx * mx, a[4] / w - my * my, a[5] / w - mx * my
        th = 0.5 * math.atan2(2.0 * sxy, sxx - syy)
        d = math.sqrt(((sxx - syy) / 2.0) ** 2 + sxy * sxy)
        s1 = math.sqrt(max(1e-9, (sxx + syy) / 2.0 + d))
        s2 = math.sqrt(max(1e-9, (sxx + syy) / 2.0 - d))
        glows.append(f'<ellipse cx="{cx + mx:.1f}" cy="{cy + my:.1f}" rx="{2.3 * s1:.1f}" ry="{2.3 * s2:.1f}" '
                     f'transform="rotate({math.degrees(th):.1f} {cx + mx:.1f} {cy + my:.1f})" '
                     f'fill="url(#r0Lobe)" opacity="{D_GLOW * (0.45 + 0.8 * a[6] / w):.3f}"/>')
    if info is not None:
        info.update(variant=variant, n=len(rows), drawn=kept, dot_px=dot_px, px_per_a0=SC,
                    tip_px=tip * SC, mode_px=mode * SC)
    if atom_px is None:
        halo = f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{R_disc * 0.99:.1f}" fill="url(#r0Halo)"/>'
    else:                                                      # DNA'nın karbonu: hale söner; karbonun sınırında sönük bir ışık
        halo = (f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{R_disc * 0.99:.1f}" fill="url(#r0Halo)" opacity="{HALO_DNA}"/>'
                f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{atom_px:.1f}" fill="url(#r0Atom)" opacity="{ATOM_GLOW}"/>')
    return "\n".join([
        '<g id="R0-carbon">',
        halo,
        *glows,
        st.svg(),
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{R_px * 0.085:.1f}" fill="url(#r0Nuc)"/>',
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{oc.num((2.6 if atom_px is None else 2.2) * dot_px)}" fill="#FFFDF6"/>',
        "</g>",
    ])


# ------------------------------------------------------------------ çizim
LOBE_GLOW = ('<radialGradient id="r0Lobe" cx="50%" cy="50%" r="50%">'
             '<stop offset="0%" stop-color="#FFC873" stop-opacity="1"/>'
             '<stop offset="45%" stop-color="#FF9A3C" stop-opacity="0.5"/>'
             '<stop offset="100%" stop-color="#C7561E" stop-opacity="0"/></radialGradient>')


ATOM_GLOW_DEF = ('<radialGradient id="r0Atom" cx="50%" cy="50%" r="50%">'
                 '<stop offset="0%" stop-color="#FFB45A" stop-opacity="0.9"/>'
                 '<stop offset="72%" stop-color="#FF9A3C" stop-opacity="0.55"/>'
                 '<stop offset="100%" stop-color="#C7561E" stop-opacity="0"/></radialGradient>')


def defs():
    """Hale ve çekirdek ışığı — referanstaki gradyanlar, kimlikleri değiştirilerek;
    artı illüstratif sürümlerin lob ışığı."""
    out = []
    for old, new in (("halo", "r0Halo"), ("nuc", "r0Nuc")):
        m = re.search(r'<radialGradient id="%s".*?</radialGradient>' % old, ref.DEFS, re.S)
        out.append(m.group(0).replace('id="%s"' % old, 'id="%s"' % new))
    out.append(LOBE_GLOW)
    if CENTER == "DNA" and BONDS:
        out.append(ATOM_GLOW_DEF)
    return "\n".join(out)


def build(R_px=None, variant=None, n_val=None, n_core=N_CORE, seed=SEED,
          dot_px=DOT_PX, clip=True, cx=oc.CX, cy=oc.CY, info=None):
    """R0 katmanının SVG parçası.

    dot_px: nokta ölçeği. Referans kendi 1600 px'lik tuvalinde 1.0 kullanır;
            poster de aynı boyları taşır (disk küçüldüğü için bulut daha dolu görünür).
    clip=True → merkezi diskin dışına düşen noktalar çizilmez (mercek orada biter)."""
    R_px = oc.boundary(0) if R_px is None else R_px
    alone = not BONDS or (cx, cy) != (oc.CX, oc.CY)            # tek başına karbon (karşılaştırma kareleri de böyle)
    variant = variant or (VARIANT if alone else active_variant())
    if variant in ILLUS:
        mod = None if alone else bonded()
        lens = mod.cloud_lens(lobe_stats(*ILLUS[variant])[1]) if hasattr(mod, "cloud_lens") else 1.0
        if n_val is None:                                      # nokta boyu sabit: bulut küçülünce sayı alanla azalır
            n_val = 4 * int(round(N_VALENCE[variant] * (D_FILL * R_px * lens / D_REF_TIP) ** 2 / 4.0))
        if alone:
            return _build_illus(R_px, variant, n_val, n_core, seed, dot_px, clip, cx, cy, info)
        if variant in FINE:
            dot_px, n_core = dot_px * FINE[variant][0], (FINE[variant][1] if n_core == N_CORE else n_core)
        # komşu atomlar: arkadakiler karbondan önce, öndekiler sonra
        if lens == 1.0:
            body = _build_illus(R_px, variant, n_val, n_core, seed, dot_px, clip, cx, cy, info, reach=mod.lobe_reach())
        else:
            body = _build_illus(R_px, variant, n_val, n_core, seed, dot_px, clip, cx, cy, info,
                                reach=mod.lobe_reach(lobe_stats(*ILLUS[variant])[1]), lens=lens, atom_px=mod.boundary_px(R_px))
        sub = {}
        back, front = mod.build_parts(R_px, sub)
        if info is not None:
            info.update(sub)
        lines = body.split("\n")                               # hale en altta kalır (arkadaki atomları örtmesin)
        return "\n".join(['<g id="R0-halo">', lines[1], "</g>", back, lines[0], *lines[2:], front])
    n_val = N_VALENCE[variant] if n_val is None else n_val
    SC = R_px * FILL / R_REF
    dots = sample(variant, n_val, n_core, seed)
    dvs = tone(dots, variant)
    rows = sorted(((x * SC, y * SC, zc, dv) for (x, y, zc, _rho, _l), dv in zip(dots, dvs)),
                  key=lambda d: d[2])                        # arkadan öne
    st, kept = oc.Stipple(r_step=0.01, by_radius=True), 0
    for (x, y, zc, dv) in rows:
        if clip and math.hypot(x, y) > R_px - 1.5:
            continue
        depth = 0.5 + 0.5 * zc
        st.add(cx + x, cy + y, round(_size(dv, depth) * dot_px, 2),
               ref.shade(dv, depth), round(_alpha(dv, depth), 2))
        kept += 1
    if info is not None:
        info.update(variant=variant, n=len(rows), drawn=kept, dot_px=dot_px,
                    px_per_a0=SC, edge_nm=R_px / SC * A0_NM)
    return "\n".join([
        '<g id="R0-carbon">',
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{R_px * 0.99:.1f}" fill="url(#r0Halo)"/>',
        st.svg(),
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{R_px * 0.085:.1f}" fill="url(#r0Nuc)"/>',
        f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="{oc.num(2.6 * dot_px)}" fill="#FFFDF6"/>',
        "</g>",
    ])


# --------------------------------------------------------------- doğrulama
def verify(variant):
    """Örnekleme gürültüsünden bağımsız, sayısal integralle ölçülen büyüklükler."""
    dens, us = density(variant), dirs(variant)
    nr, ng, rmax = 600, 180, 6.0
    radial, fwd, tot, zbar = [], 0.0, 0.0, 0.0
    for i in range(nr):
        r = (i + 0.5) * rmax / nr
        shell = 0.0
        for j in range(ng):
            g = (j + 0.5) * math.pi / ng
            w = dens(r, math.cos(g)) * r * r * math.sin(g)
            shell += w
            tot += w
            zbar += w * r * math.cos(g)
            if g < math.pi / 2:
                fwd += w
        radial.append((shell, r))
    angles = sorted(math.degrees(math.acos(max(-1.0, min(1.0, sum(a * b for a, b in zip(us[i], us[j]))))))
                    for i in range(4) for j in range(i))
    # dört hibridin toplam yoğunluğu küresel mi? (r = 1.4 a0 kabuğunda yön dağılımı)
    rnd, vals = random.Random(7), []
    for _ in range(600):
        z = rnd.uniform(-1, 1)
        ph = rnd.uniform(0, 2 * math.pi)
        s = math.sqrt(1 - z * z)
        n = (s * math.cos(ph), s * math.sin(ph), z)
        vals.append(sum(dens(1.4, sum(a * b for a, b in zip(n, u))) for u in us))
    mean = sum(vals) / len(vals)
    cv = math.sqrt(sum((v - mean) ** 2 for v in vals) / len(vals)) / mean
    return {
        "variant": variant,
        "valans_tepe_nm": max(radial)[1] * A0_NM,
        "bag_yonunde_pay": fwd / tot,              # yoğunluğun +u yarıküresindeki payı
        "agirlik_merkezi_a0": zbar / tot,          # <r cos g>; artı = bağ yönünde
        "bag_acilari_deg": [round(a, 2) for a in angles],
        "toplam_yogunluk_cv": cv,                  # 0 = tam küresel
        "ekran": [(round(math.degrees(math.atan2(u[1], u[0])) % 360, 1),
                   round(math.hypot(u[0], u[1]), 3), round(u[2], 3)) for u in us],
    }


def verify_illus(variant):
    """İllüstratif sürümde neyin korunduğu, neyin ne kadar büküldüğü."""
    n, q = ILLUS[variant]
    us = dirs_true()
    angles = sorted(math.degrees(math.acos(max(-1.0, min(1.0, sum(a * b for a, b in zip(us[i], us[j]))))))
                    for i in range(4) for j in range(i))
    mode, tip = lobe_stats(n, q)
    return {
        "variant": variant, "n": n, "q": q,
        "bag_acilari_deg": [round(a, 2) for a in angles],
        "yari_aciklik_deg": half_width(n, q),          # çizilen lob
        "yari_aciklik_gercek_deg": half_width(),       # gerçek (düğümsüz) sp3 lobu
        "uc_oran": D_FILL,                             # lob ucu / disk yarıçapı
        "mod_oran": D_FILL * mode / tip,               # noktaların en sık düştüğü uzaklık / disk yarıçapı
    }
