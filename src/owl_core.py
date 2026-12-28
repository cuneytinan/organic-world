# -*- coding: utf-8 -*-
"""
owl_core.py — ORGANIC WORLD · ortak çekirdek

Posterin her katmanının paylaştığı şeyler burada durur:
geometri sabitleri, halka tablosu, palet, kutupsal yardımcılar,
boyut sıkıştırma, EKG dalgası, nokta (stipple) katmanı ve küçük SVG araçları.

Bağımlılık yok — yalnız standart kütüphane. Şartname: OWL_SPEC.md §1–§7, §9.

Koordinat sözleşmesi (ekran): 0° = sağ, 90° = aşağı, 270° = yukarı = omurga ışını.
"""

import math
from collections import OrderedDict, namedtuple

# ----------------------------------------------------------------- geometri
CANVAS = 4000                 # kare tuval, vektörel
CX = CY = 2000.0
R_MAX = 1780.0                # en dış halka sınırı (R10)
R_RIM = 1885.0                # EKG çerçevesinin taban yarıçapı
MARGIN = 1930.0               # şartnamedeki dış başlık yayı (bkz. owl_grid.TITLE_R)

CORE_FRAC = 1.0 / 11.0        # R0 çekirdek diski = R_MAX / 11 = 161.82 px: merkez de bir bant genişliğinde (on bir eşit adım).
                              # Şartnamede 0.12 (213.6 px) idi; disk log ölçeğin parçası değildir, boyu tasarım seçimidir.
GAMMA = 1.0                   # 1.0 = saf eşit-bant log (dürüst)

SPINE_DEG = 270.0             # omurga ışını


def boundary(k):
    """R_k halkasının DIŞ sınırı (px). R1–R10 için eşit bant: (R_MAX − disk) / 10 = 161.82 px."""
    core = R_MAX * CORE_FRAC
    if k <= 0:
        return core
    return core + (R_MAX - core) * ((k / 10.0) ** GAMMA)


def inner(k):
    return 0.0 if k <= 0 else boundary(k - 1)


def outer(k):
    return boundary(k)


def width(k):
    return outer(k) - inner(k)


def mid(k):
    return 0.5 * (inner(k) + outer(k))


def log_tick(k, m):
    """R_k dekadı içinde m (2..9) katının gerçek log konumu. Dışa doğru sıkışır."""
    return inner(k) + width(k) * math.log10(m)


def radius_of(L_m):
    """Gerçek boyu L_m metre olan uzunluğun haritadaki dürüst log yarıçapı (px).

    0.1 nm → R0 sınırı, 1 m → R_MAX. 1 m'den büyükler aynı adımla dışa taşar
    (insan 1.7 m → 1816 px). 0.1 nm'nin altı log haritanın dışında: R0 çekirdek
    diski kendi doğrusal ölçeğiyle çizilen bir mercektir (bkz. owl_r0)."""
    d = math.log10(L_m) + 10.0                    # 0.1 nm'den itibaren dekad
    if d <= 0.0:
        return boundary(0) * (10.0 ** d)
    k = min(9, int(math.floor(d)))
    return boundary(k) + (boundary(k + 1) - boundary(k)) * (d - k)


def ring_of(L_m):
    """L_m metrelik nesnenin gerçekten düştüğü halka (R_k dış sınırı 10^(k-10) m)."""
    d = math.log10(L_m) + 10.0
    return max(0, min(10, int(math.ceil(d - 1e-12))))


# ------------------------------------------------------------- halka tablosu
Ring = namedtuple("Ring", "k exponent scale name accent")

RINGS = [
    Ring(0, -10, "0.1 nm", "CARBON ATOM", "#FFB23F"),
    Ring(1, -9, "1 nm", "SMALL MOLECULE", "#FFCE6B"),
    Ring(2, -8, "10 nm", "PROTEIN / DNA", "#FF8A5B"),
    Ring(3, -7, "100 nm", "RIBOSOME / CHROMATIN", "#F2594B"),
    Ring(4, -6, "1 µm", "ORGANELLE PART", "#E23A5E"),
    Ring(5, -5, "10 µm", "ORGANELLE", "#C43A82"),
    Ring(6, -4, "100 µm", "CELL", "#9A46A8"),
    Ring(7, -3, "1 mm", "CELL GROUP", "#6B54C6"),
    Ring(8, -2, "1 cm", "TISSUE", "#3F6FD8"),
    Ring(9, -1, "10 cm", "ORGAN", "#2E9AD6"),
    Ring(10, 0, "1 m", "HUMAN ORGANISM", "#4FD6E0"),
]

# Alan etiketleri: (ad, ilk halka, son halka). Etiket, son halkanın iç kenarına yaslanır (bkz. owl_grid).
DOMAINS = [
    ("MOLECULAR", 0, 2),
    ("SUPRAMOLECULAR", 3, 3),
    ("SUBCELLULAR", 4, 4),
    ("CELLULAR", 5, 6),
    ("TISSUE", 7, 8),
    ("ORGAN", 9, 9),
    ("ORGANISM", 10, 10),
]

# -------------------------------------------------------------------- palet
VOID = "#04060E"              # en dış zemin
FIELD = "#0C1426"             # merkez ışıması (radyal gradyan)
FIELD_CORE = "#16223E"        # gradyanın tam merkezi
RULE = "#2E4A6B"              # grid çizgileri
RULE_MINOR = "#24405F"        # ara log tick'leri
SPINE = "#7FA8CC"             # omurga ışını
INK = "#BFD3E8"               # etiket metni
INK_DIM = "#63799A"           # ikincil metin

# Temel kural: grid soğuk, organik olan sıcak.
ELEMENT = {                   # R1 yoğunluk çizimi için, bastırılmış
    "C": "#FFB23F", "N": "#78A6FF", "O": "#FF746E", "P": "#C68AFF",
    "S": "#ECD65C", "H": "#D6E8FF", "Na": "#F2E4A0", "K": "#E8C4F0",
    "Cl": "#9FE8A8", "Mg": "#B8F0D0", "Ca": "#6EE8FF",
}
CALCIUM = ELEMENT["Ca"]       # sinyal ipliği — poster boyunca aynı anlam

FONT_SANS = "'Helvetica Neue', Helvetica, Arial, 'Liberation Sans', 'DejaVu Sans', sans-serif"
FONT_MONO = "'SF Mono', Menlo, Consolas, 'DejaVu Sans Mono', 'Liberation Mono', monospace"


# ---------------------------------------------------------------- çizim hâli
# B: parlaklık kuralı, çizim dili aynı — varsayılan; poster (owl_master.svg) bununla kurulur.
# A: önceki hâl (her şey parlak, adsız lekeler var). C: parlaklık kuralı + keskin kenar.
# A ve C anahtarla durur (owl_build.py --style A | C); ayarlar owl_style.py'de. Hâl, halkalar kurulmadan önce seçilir;
# her hâl ayrı bir çalıştırmada kurulur.
STYLE = "B"
STYLE_KEYS = ("A", "B", "C")


def set_style(name):
    global STYLE
    if name not in STYLE_KEYS:
        raise ValueError(f"bilinmeyen çizim hâli: {name!r} (A, B, C)")
    STYLE = name


# ---------------------------------------------------------- kutupsal yardımcı
def pol(r, a_deg, cx=CX, cy=CY):
    """(yarıçap, ekran açısı) → (x, y)."""
    a = math.radians(a_deg)
    return cx + r * math.cos(a), cy + r * math.sin(a)


def to_polar(x, y, cx=CX, cy=CY):
    """(x, y) → (yarıçap, ekran açısı 0..360)."""
    return math.hypot(x - cx, y - cy), math.degrees(math.atan2(y - cy, x - cx)) % 360.0


def arc_path(r, a0, a1, cx=CX, cy=CY):
    """a0 → a1 arasında yay yolu. a1 > a0 ise saat yönünde (ekranda), değilse tersine."""
    x0, y0 = pol(r, a0, cx, cy)
    x1, y1 = pol(r, a1, cx, cy)
    large = 1 if abs(a1 - a0) > 180.0 else 0
    sweep = 1 if a1 > a0 else 0
    return f"M {x0:.2f} {y0:.2f} A {r:.2f} {r:.2f} 0 {large} {sweep} {x1:.2f} {y1:.2f}"


# -------------------------------------------------------------- boyut politikası
DRAW_FLOOR, DRAW_CEIL = 0.34, 0.92


def draw_size(L_m, k):
    """Gerçek boyu L_m metre olan nesnenin halka k'daki çizim boyu (px).

    Hiçbir nesne bandın %34'ünden küçük, %92'sinden büyük çizilmez; sıralama
    log ölçekte korunur. Mutlak gerçek halka sınırında durur (OWL_SPEC §6.1)."""
    e = RINGS[k].exponent
    t = max(0.0, min(1.0, math.log10(L_m) - (e - 1)))
    return width(k) * (DRAW_FLOOR + (DRAW_CEIL - DRAW_FLOOR) * t)


def layer_radii(k):
    """Üç katmanlı halka dolgusu: (r_iç, r_orta, r_dış)  (OWL_SPEC §6.2)."""
    r0, w = inner(k), width(k)
    return r0 + 0.22 * w, r0 + 0.50 * w, r0 + 0.78 * w


def auto_dot_k(pts, ppa, target=1.65):
    """Nokta yarıçapı çarpanı: medyan nokta ekranda `target` px olsun.

    pts: (…, r, …) üçlüleri, r fiziksel birimde; ppa: birim başına px.
    Asla elle dot_k verme — bkz. OWL_SPEC §9 tuzak 1."""
    rs = sorted(r for (_, r, _) in pts)
    med = rs[len(rs) // 2] * ppa
    return max(0.6, min(6.0, target / max(1e-6, med)))


# ------------------------------------------------------------------------ EKG
ECG_BEATS = 24
ECG_GAIN = 46.0


def ecg(t):
    """Tek atımlık PQRST, t ∈ [0,1). Gauss toplamı (OWL_SPEC §3)."""
    def b(c, w, h):
        return h * math.exp(-((t - c) / w) ** 2)
    return (b(0.13, 0.030, 0.16) - b(0.215, 0.008, 0.13) + b(0.240, 0.009, 1.00)
            - b(0.268, 0.012, 0.30) + b(0.430, 0.055, 0.26))


# --------------------------------------------------------------- renk araçları
def hex_rgb(h):
    h = h.lstrip("#")
    return int(h[0:2], 16), int(h[2:4], 16), int(h[4:6], 16)


def rgb_hex(rgb):
    return "#%02X%02X%02X" % tuple(max(0, min(255, int(round(c)))) for c in rgb)


def mix(h1, h2, f):
    """İki rengin doğrusal karışımı; f=0 → h1, f=1 → h2."""
    a, b = hex_rgb(h1), hex_rgb(h2)
    return rgb_hex(tuple(a[i] + (b[i] - a[i]) * f for i in range(3)))


# ---------------------------------------------------------------- SVG araçları
def num(v, nd=2):
    """Kısa sayı yazımı: 1.50 → 1.5, 2.00 → 2."""
    s = f"{v:.{nd}f}"
    return s.rstrip("0").rstrip(".") if "." in s else s


def esc(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


class Stipple:
    """Nokta katmanı — posterin bütün organik içeriği bundan geçer.

    add(x, y, r, fill, op) ile nokta toplanır; svg() onları (renk, opaklık)
    kovalarına dizer. Opaklık `fill-opacity` olarak yazılır: üst üste gelen
    noktalar birikir (yoğunluk = parlaklık) ve çizici binlerce ara katman
    açmak zorunda kalmaz."""

    tag = None                            # (halka, "su" | "diger"): owl_check'in "su en sönük" ölçümü için; halka kurulurken atanır
    tally = {}                            # tag → [nokta sayısı, opaklık toplamı]

    def __init__(self, r_step=0.05, op_step=0.01, by_radius=False):
        self._b = OrderedDict()
        self.n = 0
        self.r_step = r_step
        self.op_step = op_step
        self.by_radius = by_radius        # True: kova anahtarına yarıçap da girer (çizim sırası korunur)

    @classmethod
    def count(cls, ring, what=None):
        """Sayımı yönet: what "su" ya da "diger" → bundan sonra eklenen noktalar o başlıkta sayılır; None → sayım durur.
        Bir halka kurulmaya başlarken count(k, "start") o halkanın sayımını sıfırlar."""
        if what == "start":
            cls.tally[(ring, "su")], cls.tally[(ring, "diger")] = [0, 0.0], [0, 0.0]
            what = "diger"
        cls.tag = (ring, what) if what else None

    def add(self, x, y, r, fill, op=1.0):
        rq = max(self.r_step, round(r / self.r_step) * self.r_step)
        oq = min(1.0, round(round(op / self.op_step) * self.op_step, 4))
        key = (fill, oq, rq) if self.by_radius else (fill, oq)
        self._b.setdefault(key, []).append((x, y, rq))
        self.n += 1
        if Stipple.tag is not None:
            t = Stipple.tally[Stipple.tag]
            t[0] += 1
            t[1] += oq

    def __len__(self):
        return self.n

    def points(self):
        for key, pts in self._b.items():
            for (x, y, r) in pts:
                yield x, y, r, key[0], key[1]

    def svg(self, gid=None):
        out = [f'<g id="{gid}">' if gid else "<g>"]
        for key, pts in self._b.items():
            fill, op = key[0], key[1]
            head = f'<g fill="{fill}"' + ("" if op >= 1.0 else f' fill-opacity="{num(op)}"') + ">"
            out.append(head + "".join(
                f'<circle cx="{x:.1f}" cy="{y:.1f}" r="{num(r)}"/>' for (x, y, r) in pts) + "</g>")
        out.append("</g>")
        return "\n".join(out)


def svg_document(parts, defs="", box=None, px=None, title=None):
    """SVG belgesi. box=(x, y, w, h) ile kırpılmış görünüm, px ile çıktı genişliği."""
    x, y, w, h = box if box else (0, 0, CANVAS, CANVAS)
    wpx = px if px else w
    hpx = wpx * h / w
    return "\n".join([
        f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
        f'width="{num(wpx)}" height="{num(hpx)}" '
        f'viewBox="{num(x)} {num(y)} {num(w)} {num(h)}" font-family="{FONT_SANS}">',
        f"<title>{esc(title)}</title>" if title else "",
        f"<defs>{defs}</defs>",
        *parts,
        "</svg>",
    ])
