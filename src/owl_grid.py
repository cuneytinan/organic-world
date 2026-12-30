# -*- coding: utf-8 -*-
"""
owl_grid.py — GRID · boş iskelet

Soğuk, ölçüm aleti gibi bir zemin: eşit bantlı on dekad, her dekadın içinde
gerçek log tick'leri, omurga ışını (270°), EKG çerçevesi, başlık.

İki katman verir; halka içerikleri ikisinin arasına girer:

  under()  arka plan → ara log tick'leri → ışınlar → halka sınırları →
           2 m çemberi → omurga çizgisi ve çentikleri → merkez → EKG çerçevesi
  over()   bütün yazılar: alan etiketleri, omurga etiketleri, başlık
           (her yazının altında koyu bir hale kopyası var; nokta bulutunun
           üstünde de okunur, çizgileri kendi çevresinde keser)

Yazı yerleşimi — omurga çentiğinin dört köşesi:
      sol-dış  R indeksi        |  sağ-dış  ölçek değeri
      sol-iç   halka adı        |  sağ-iç   (kanonik öğenin etiketine ayrıldı)
Bütün yazılar halkayı izleyen yaylar üzerindedir; hiçbiri komşu banda taşmaz.

Parlama süzgeç (filter) ile değil, üst üste ince saydam çizgilerle yapılır:
her çizici ve baskı hattı aynı sonucu verir.

Şartname: OWL_SPEC.md §2–§4.
"""

import math

import owl_core as oc

TITLE = "ORGANIC WORLD"
SUBTITLE = "LOGARITHMIC MAP OF LIFE \u00b7 CARBON TO ORGANISM \u00b7 10 DECADES"

RAY_STEP = 7.5                 # 48 ışın; her ikincisi bir EKG atımının sınırı
BEZEL_M = 2.0                  # dış çember: 1 m'den sonraki ilk gerçek log tick (2 m)

# EKG'nin R tepeleri 1931 px'e, S çukurları 1871 px'e uzanır. Şartnamedeki
# yaylar (başlık 1930, alt başlık 1868) iz ile çakışıyordu; başlık izin dışına,
# alt başlık içine alındı.
TITLE_R = 1960.0
SUB_R = 1849.0

F_TITLE, F_VALUE, F_LABEL = 46, 40, 27     # yazı merdiveni (öğe etiketleri: 18)
CAP = 0.716                    # büyük harf yüksekliği / punto
LABEL_X = 52.0                 # omurgadan yatay açıklık (px)
VALUE_GAP, NAME_GAP = 13.0, 33.0
DOMAIN_DEG = 174.0             # alan etiketlerinin ortalandığı açı (sönük taraf; halka adlarının altı)
DOMAIN_GAP = 11.0              # alan etiketinin taban çizgisi, halkanın iç sınırından bu kadar dışarıda
NAME_OPACITY = 0.80            # halka adları: INK, hafif geri çekilmiş
NAME_STYLE = {}                # halka adının boyu bazı halkalarda farklıdır: {halka: (punto, harf aralığı, sınırdan içeri px)}.
                               # owl_build.setup() doldurur: merkez DNA'nın karbonu iken R0'ın adı küçülür (sol kola yer açar)

HALO = "#050912"
BOUND_W, BOUND_OP = 1.4, 0.30      # R1 ve sonrası: halka sınırı çizgisinin kalınlığı ve opaklığı


# ------------------------------------------------------------------ yardımcı
def _halo(el, color, inner_w, spread, strength, n=7):
    """Parlama: genişliği kademeli artan n saydam çizgi (merkezde toplam ≈ strength).
    el: içinde {s} yer tutucusu olan şekil şablonu."""
    return [el.format(s=f'fill="none" stroke="{color}" stroke-width="{oc.num(inner_w + spread * (i + 1) / n)}" '
                        f'stroke-opacity="{oc.num(strength / n, 4)}"') for i in range(n)]


def _glow(el, color, core_w, core_op, spread, strength):
    """Parlama + üstünde keskin çizgi."""
    return _halo(el, color, core_w, spread, strength) + [
        el.format(s=f'fill="none" stroke="{color}" stroke-width="{core_w}" stroke-opacity="{core_op}"')]


def text_len(text, size, spacing=0.0, mono=False):
    """Yaklaşık yazı uzunluğu (px). Yay açıklığı ve yasak bölge hesabı için."""
    return len(text) * (size * (0.602 if mono else 0.66) + spacing)


class _Texts:
    """Yay üzerindeki yazılar: yol tanımları, hale kopyaları, mürekkep ve kapladıkları bölgeler."""

    def __init__(self):
        self.defs, self.halo, self.ink, self.zones = [], [], [], []

    def arc(self, key, text, r_base, a_deg, anchor, size, fill, mono=False, weight=None,
            spacing=0.0, opacity=1.0, inward=False):
        """r_base: taban çizgisinin yarıçapı; a_deg: yazının tutunduğu açı.
        inward=False → saat yönünde akar, harf tepeleri dışa bakar (üst yarı).
        inward=True  → ters yönde akar, tepeler merkeze bakar (alt yarı)."""
        L = text_len(text, size, spacing, mono)
        span = math.degrees(L / r_base)
        pad = span * 0.30 + 2.0
        sgn = -1.0 if inward else 1.0
        if anchor == "start":
            a0, a1, off = a_deg, a_deg + sgn * (span + pad), "0%"
            lo, hi = sorted((a_deg, a_deg + sgn * span))
        elif anchor == "end":
            a0, a1, off = a_deg - sgn * (span + pad), a_deg, "100%"
            lo, hi = sorted((a_deg - sgn * span, a_deg))
        else:
            a0, a1, off = a_deg - sgn * (span + pad) / 2, a_deg + sgn * (span + pad) / 2, "50%"
            lo, hi = a_deg - span / 2, a_deg + span / 2
        pid = f"t-{key}"
        self.defs.append(f'<path id="{pid}" d="{oc.arc_path(r_base, a0, a1)}"/>')
        fam = f' font-family="{oc.FONT_MONO}"' if mono else ""
        wgt = f' font-weight="{weight}"' if weight else ""
        sp = f' letter-spacing="{oc.num(spacing)}"' if spacing else ""
        head = f'<text font-size="{size}"{fam}{wgt}{sp} text-anchor="{anchor}"'
        body = (f'><textPath xlink:href="#{pid}" startOffset="{off}" text-anchor="{anchor}">'
                f'{oc.esc(text)}</textPath></text>')
        hw = oc.num(max(4.0, size * 0.22))
        self.halo.append(f'{head} fill="{HALO}" stroke="{HALO}" stroke-width="{hw}" '
                         f'stroke-linejoin="round" opacity="0.78"{body}')
        op = "" if opacity >= 1.0 else f' opacity="{oc.num(opacity)}"'
        self.ink.append(f'{head} fill="{fill}"{op}{body}')
        cap = CAP * size
        r_lo, r_hi = (r_base - cap, r_base) if inward else (r_base, r_base + cap)
        self.zones.append({"key": key, "r": (r_lo, r_hi), "a": (lo, hi), "text": text})


Texts = _Texts                 # halka modülleri kendi etiketleri için aynı sınıfı kullanır


def _layout():
    """Bütün yazıları yerleştir. over(), defs() ve label_zones() bunu paylaşır."""
    T = _Texts()
    # alan etiketleri — alanın son halkasının iç kenarına yaslanır (bandın ortası içeriğe kalır)
    for i, (name, _k0, k1) in enumerate(oc.DOMAINS):
        T.arc(f"dom{i}", name, oc.inner(k1) + DOMAIN_GAP, DOMAIN_DEG, "middle", F_LABEL,
              oc.INK_DIM, weight=600, spacing=13)
    # omurga etiketleri
    for ring in oc.RINGS:
        b = oc.boundary(ring.k)
        f_name, sp_name, gap_name = NAME_STYLE.get(ring.k, (F_LABEL, 5.5, NAME_GAP))
        r_out, r_in = b + VALUE_GAP, b - gap_name
        da_out = math.degrees(math.asin(LABEL_X / r_out))
        da_in = math.degrees(math.asin(LABEL_X / r_in))
        T.arc(f"val{ring.k}", ring.scale, r_out, oc.SPINE_DEG + da_out, "start", F_VALUE,
              ring.accent, mono=True, spacing=1)
        T.arc(f"idx{ring.k}", f"R{ring.k}", r_out, oc.SPINE_DEG - da_out, "end", F_LABEL,
              oc.INK_DIM, mono=True)
        T.arc(f"name{ring.k}", ring.name, r_in, oc.SPINE_DEG - da_in, "end", f_name,
              oc.INK, weight=500, spacing=sp_name, opacity=NAME_OPACITY)
    # başlık (EKG'nin dışında) ve alt başlık (içinde)
    T.arc("title", TITLE, TITLE_R + CAP * F_TITLE / 2, 90.0, "middle", F_TITLE, oc.INK,
          weight=600, spacing=19, inward=True)
    T.arc("sub", SUBTITLE, SUB_R + CAP * F_LABEL / 2, 90.0, "middle", F_LABEL, oc.INK_DIM,
          spacing=9, inward=True)
    return T


def label_zones():
    """Yazıların kapladığı halka dilimleri: [{key, r:(iç, dış), a:(a0, a1), text}].
    Halka yerleşim motorları bunları yasak bölge olarak kullanır."""
    return _layout().zones


def ecg_path():
    """Kutupsal koordinata sarılmış 24 atımlık PQRST. Atım sınırları omurgada başlar;
    QRS çevresinde örnekleme sıklaşır."""
    ts, t = [], 0.0
    while t < 1.0 - 1e-9:
        ts.append(t)
        t += (1.0 / 1500.0) if 0.185 <= t < 0.305 else (1.0 / 200.0)
    pts = []
    for n in range(oc.ECG_BEATS):
        for t in ts:
            a = oc.SPINE_DEG + (n + t) * 360.0 / oc.ECG_BEATS
            pts.append(oc.pol(oc.R_RIM + oc.ecg(t) * oc.ECG_GAIN, a))
    return "M " + " L ".join(f"{x:.1f},{y:.1f}" for x, y in pts) + " Z"


# -------------------------------------------------------------------- katmanlar
def defs():
    return "\n".join([
        '<radialGradient id="field" cx="50%" cy="50%" r="52%">'
        f'<stop offset="0%" stop-color="{oc.FIELD_CORE}"/>'
        f'<stop offset="34%" stop-color="{oc.FIELD}"/>'
        f'<stop offset="100%" stop-color="{oc.VOID}"/></radialGradient>',
        f'<path id="ecg" d="{ecg_path()}"/>',
        *_layout().defs,
    ])


def under():
    cx, cy = oc.CX, oc.CY
    c = f'cx="{cx:.1f}" cy="{cy:.1f}"'
    out = ['<g id="grid">',
           f'<rect width="{oc.CANVAS}" height="{oc.CANVAS}" fill="{oc.VOID}"/>',
           f'<circle {c} r="2005" fill="url(#field)"/>']

    # ara log tick'leri: her dekadda 2..9 — dışa doğru sıkışır; 2 ve 5 belirgin
    out.append(f'<g fill="none" stroke="{oc.RULE_MINOR}" stroke-width="1.4">')
    for k in range(1, 11):
        for m in range(2, 10):
            out.append(f'<circle {c} r="{oc.log_tick(k, m):.2f}" '
                       f'stroke-opacity="{0.55 if m in (2, 5) else 0.30}"/>')
    out.append("</g>")

    # ışınlar (omurganın yeri boş bırakılır)
    out.append(f'<g stroke="{oc.RULE_MINOR}" stroke-width="1.1" stroke-opacity="0.55">')
    a = 0.0
    while a < 360.0 - 1e-9:
        if abs(a - oc.SPINE_DEG) > 1e-6:
            x1, y1 = oc.pol(oc.boundary(0), a)
            x2, y2 = oc.pol(oc.R_MAX, a)
            out.append(f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}"/>')
        a += RAY_STEP
    out.append("</g>")

    # halka sınırları: çizgi halkanın aksan renginde (grid soğuk, sınırlar ölçeğin rengi).
    # Keskin kenar yalnız R0'a özgü (atom, kendi doğrusal ölçeğiyle çizilen bir mercek). Sonraki sınırlar
    # ince ve silik: içerik sınırı aşarak bir sonraki halkaya karışır.
    for ring in oc.RINGS:
        if ring.k == 0:
            out += _glow(f'<circle {c} r="{oc.boundary(ring.k):.2f}" {{s}}/>', ring.accent, 2.4, 0.50, 26, 0.13)
        else:
            out += _glow(f'<circle {c} r="{oc.boundary(ring.k):.2f}" {{s}}/>', ring.accent, BOUND_W, BOUND_OP, 30, 0.09)

    # 2 m çemberi: ölçeği insan boyunun (1.7 m) hemen üstünde kapatır
    r_bezel = oc.radius_of(BEZEL_M)
    out.append(f'<circle {c} r="{r_bezel:.2f}" fill="none" stroke="{oc.RULE}" '
               f'stroke-width="1.4" stroke-opacity="0.45"/>')

    # omurga ışını
    out += _glow(f'<line x1="{cx:.1f}" y1="{cy:.1f}" x2="{cx:.1f}" y2="{cy - r_bezel:.1f}" {{s}}/>',
                 oc.SPINE, 2.6, 0.55, 11, 0.16)
    out.append(f'<g stroke="{oc.SPINE}" stroke-width="1.5" stroke-opacity="0.40">')
    for k in range(1, 11):
        for m in range(2, 10):
            y, h = cy - oc.log_tick(k, m), (15 if m in (2, 5) else 9)
            out.append(f'<line x1="{cx - h:.1f}" y1="{y:.1f}" x2="{cx + h:.1f}" y2="{y:.1f}"/>')
    out.append("</g>")
    for ring in oc.RINGS:
        y = cy - oc.boundary(ring.k)
        out.append(f'<line x1="{cx - 30:.1f}" y1="{y:.1f}" x2="{cx + 30:.1f}" y2="{y:.1f}" '
                   f'stroke="{ring.accent}" stroke-width="3.4" stroke-opacity="0.95"/>')
        out.append(f'<circle cx="{cx:.1f}" cy="{y:.1f}" r="5.5" fill="{ring.accent}"/>')

    # merkez: log haritada içeri gitmek küçülmektir; burası sonsuz küçüğe giden limit
    out.append(f'<circle {c} r="3" fill="{oc.SPINE}" fill-opacity="0.9"/>')

    # EKG çerçevesi: kalp posterin omurgası, çerçeve de atar
    out += _halo('<use xlink:href="#ecg" stroke-linejoin="round" {s}/>', oc.RINGS[10].accent, 3, 32, 0.15)
    out.append(f'<use xlink:href="#ecg" fill="none" stroke="{oc.RINGS[9].accent}" stroke-width="3" '
               f'stroke-opacity="0.75" stroke-linejoin="round"/>')
    out.append("</g>")
    return "\n".join(out)


def over():
    T = _layout()
    return "\n".join(['<g id="labels">', '<g id="label-halo">', *T.halo, "</g>", *T.ink, "</g>"])
