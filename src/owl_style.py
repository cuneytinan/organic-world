# -*- coding: utf-8 -*-
"""
owl_style.py — çizim hâli: parlaklık kuralı ve keskin kenar  (27 Aralık 2026)

Kural: bir şey ilk göründüğü halkada parlak, keskin kenarlı ve ayrıntılıdır; daha
önce görülmüşse mat, sönük ve yalındır. Su her yerde en sönüktür. Adsız lekeler (odak dışı "kalabalık") çizilmez.
DNA ve RNA iplikleri istisnadır: her halkada izlenebilir kalır. Kalsiyum rengini korur, parlaklığı düşer; yalnız
R4'te kanaldan salındığı yerde parlar. R0'ın elektron bulutu her hâlde aynıdır.

Üç hâl (owl_core.STYLE; owl_build.py --style ile seçilir, her hâl ayrı çalıştırmada kurulur):

    B   kural, çizim dili aynı: ışıklı noktalar ve yumuşak lekeler kalır; yalnız parlaklık kısılır.
        Varsayılan hâl: poster bununla kurulur.
    A   önceki hâl. Buradaki bütün çarpanlar 1'dir, siluet yoktur: çıktı, bu dosya
        eklenmeden önceki posterle bayt bayt aynıdır. Geri dönüş: owl_build.py --style A (owl_master_A.svg).
    C   kural, keskin kenar: ilk görünen öğe mat bir gövde, ince açık bir kenar ve üstünde ışıklı noktalarla çizilir
        (ışık sol üstten: üç boyutlu okunur); aynı halkanın küçük kopyası aynı gövdeyle ama sönük ve noktasız; daha önce
        görülen öğe tek düz renkli, kenarsız bir silüettir (iki boyutlu, yalın). Deneme olarak duruyor
        (owl_build.py --style C).

Halkadaki yeri "katman" söyler: main (bu halkada ilk görünen, etiketli) · sec (bu halkanın küçük kopyası) ·
amb (arka plan; R2'de aynı proteinlerin çok küçükleri, R3'te R2'nin proteinleri, R4'te R3'ün makineleri).

Buradaki bütün çarpanlar seçimdir, ölçüm değil: gözle ayarlandı. Kaldırılan her şey A'da durur; tek bir çarpanı 1'e
(ya da "crowd"u True'ya) çevirmek onu geri getirir.

Bağımlılık yok — yalnız owl_core.
"""

import owl_core as oc

# ------------------------------------------------------------------ zemin
# Mat renkler zemine karıştırılarak söndürülür (saydamlık yok: kenar bulanmaz). Zemin, grid'in radyal gradyanıdır
# (owl_grid.defs: merkez FIELD_CORE, %34'te FIELD, kenarda VOID; yarıçap = 2005 px'lik dairenin kutusunun %52'si).
_BG_R = 0.52 * 2.0 * 2005.0
_BG_STOPS = ((0.0, oc.FIELD_CORE), (0.34, oc.FIELD), (1.0, oc.VOID))


def bg_at(x, y):
    """Tuvalin (x, y) noktasında zeminin rengi."""
    t = min(1.0, ((x - oc.CX) ** 2 + (y - oc.CY) ** 2) ** 0.5 / _BG_R)
    for (a, ca), (b, cb) in zip(_BG_STOPS, _BG_STOPS[1:]):
        if t <= b:
            return oc.mix(ca, cb, (t - a) / (b - a))
    return _BG_STOPS[-1][1]


# ------------------------------------------------------------------ siluet türleri (yalnız C)
# v: gövde tonu (alt, üst) · mix: zemine karışım (büyüdükçe söner) · rim_w: kenar kalınlığı (px; 0 = kenarsız) ·
# rim_v: kenarın tonu · rim_mix: kenarın zemine karışımı · grow: dairelerin büyütmesi
SIL = {
    "new": {"v": (0.12, 0.24), "mix": 0.30, "rim_w": 0.80, "rim_v": 0.84, "rim_mix": 0.06, "grow": 1.15},
    "copy": {"v": (0.20, 0.28), "mix": 0.60, "rim_w": 0.45, "rim_v": 0.46, "rim_mix": 0.60, "grow": 1.15},
    "old": {"v": (0.26, 0.26), "mix": 0.83, "rim_w": 0.0, "rim_v": 0.0, "rim_mix": 0.0, "grow": 1.10},
    "mass": {"v": (0.16, 0.16), "mix": 0.80, "rim_w": 0.50, "rim_v": 0.45, "rim_mix": 0.70, "grow": 1.00},   # R4: kromatin alanı
    # R1: atomun gövdesi koyu kalır (asıl görünen, üstündeki elektron yoğunluğudur; atom ölçeğinde yumuşaklık korunur)
    "atom": {"v": (0.08, 0.20), "mix": 0.50, "rim_w": 0.55, "rim_v": 0.72, "rim_mix": 0.40, "grow": 1.00},
    "atom_copy": {"v": (0.14, 0.24), "mix": 0.66, "rim_w": 0.45, "rim_v": 0.50, "rim_mix": 0.60, "grow": 1.00},
}


def matte(shade, base, t, kind, bg, k=1.0):
    """Mat gövde rengi. shade(base, v): halkanın ton rampası; t ∈ [0, 1]: ışık × derinlik; bg: oradaki zemin;
    k ∈ [0, 1]: görünürlük (sınırda sönen öğe zemine karışır)."""
    q = SIL[kind]
    v = q["v"][0] + (q["v"][1] - q["v"][0]) * max(0.0, min(1.0, t))
    return oc.mix(shade(base, v), bg, 1.0 - (1.0 - q["mix"]) * max(0.0, min(1.0, k)))


def rim(shade, base, kind, bg, k=1.0):
    q = SIL[kind]
    return oc.mix(shade(base, q["rim_v"]), bg, 1.0 - (1.0 - q["rim_mix"]) * max(0.0, min(1.0, k)))


def emit(out, discs, kind, rim_col=None):
    """Keskin kenarlı gövde: örtüşen daireler. discs: arkadan öne [(X, Y, R, renk)]; renk matte() ile hazırlanır.
    Önce bütün daireler biraz büyük ve kenar renginde (birleşimin çevresinde ince bir kenar kalır), sonra gövde.
    out: SVG parçalarının eklendiği liste (Canvas.sil)."""
    if not discs:
        return 0
    q = SIL[kind]
    if q["rim_w"] > 0.0 and rim_col:
        out.append(f'<g fill="{rim_col}">' + "".join(
            f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="{R + q["rim_w"]:.2f}"/>' for (X, Y, R, _c) in discs) + "</g>")
    run, last = [], None
    for (X, Y, R, col) in discs:
        if col != last and run:
            out.append(f'<g fill="{last}">' + "".join(run) + "</g>")
            run = []
        last = col
        run.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="{R:.2f}"/>')
    out.append(f'<g fill="{last}">' + "".join(run) + "</g>")
    return len(discs)


# ------------------------------------------------------------------ halka ayarları
# Katman ayarı: dot (nokta opaklığı; 0 = nokta yok) · val (nokta tonu) · blob (yumuşak hacim lekesi) ·
# glow (gövdenin altındaki ışık) · sil (siluet türü ya da None)
def _t(dot=1.0, val=1.0, blob=1.0, glow=1.0, sil=None):
    return {"dot": dot, "val": val, "blob": blob, "glow": glow, "sil": sil}


SAME = _t()

# R1 · küçük moleküller. haze: su pusu · ca_glow: orta plandaki Ca²⁺'nın ışığı · amb: arka plandaki su ve iyonlar
# · sec_water: orta plandaki su kopyaları (su her yerde en sönük) · sec_ion: orta plandaki iyonlar (iyon bir buluttur;
# C'de de gövdesiz kalır)
R1 = {
    "A": {"haze": 1.0, "ca_glow": 1.0, "main": SAME, "sec": SAME, "sec_ion": SAME, "sec_water": SAME, "amb": SAME},
    "B": {"haze": 0.18, "ca_glow": 0.45, "main": SAME, "sec": _t(dot=0.70, glow=0.45), "sec_ion": _t(dot=0.70),
          "sec_water": _t(dot=0.45, glow=0.40), "amb": _t(dot=0.30)},
    "C": {"haze": 0.18, "ca_glow": 0.45, "main": _t(glow=0.80, sil="atom"), "sec": _t(dot=0.0, glow=0.0, sil="atom_copy"),
          "sec_ion": _t(dot=0.70), "sec_water": _t(dot=0.45, glow=0.40), "amb": _t(dot=0.30)},
}

# R2 · protein / DNA. crowd: adsız lekeler çizilsin mi · small: R1'in molekülleri (daha önce görüldü) · ion: iyonlar ·
# free: serbest ATP ve Ca²⁺ (R1'de görüldü): (nokta, ışık). Bir proteinin içindeki ligand, o proteinle birlikte çizilir.
# DNA turu her hâlde aynıdır.
R2 = {
    "A": {"haze": 1.0, "crowd": True, "small": 1.0, "ion": 1.0, "free": (1.0, 1.0), "main": SAME, "sec": SAME, "amb": SAME},
    "B": {"haze": 0.45, "crowd": False, "small": 0.50, "ion": 0.55, "free": (0.70, 0.40),
          "main": SAME, "sec": _t(dot=0.70, blob=0.55, glow=0.0), "amb": _t(dot=0.55, blob=0.50)},
    "C": {"haze": 0.45, "crowd": False, "small": 0.50, "ion": 0.55, "free": (0.70, 0.40),
          "main": _t(blob=0.0, glow=0.80, sil="new"), "sec": _t(dot=0.0, blob=0.0, glow=0.0, sil="copy"),
          "amb": _t(dot=0.0, blob=0.0, sil="old")},
}

# R3 · ribozom / kromatin. hist: nükleozomdaki histon noktaları (opaklık, ton): histon R2'de görüldü ·
# fglow: lif boyunca ışık · fsoft: histon çekirdeğinin yumuşak lekesi. DNA lifi ve RNA ipliği her hâlde aynıdır.
R3 = {
    "A": {"haze": 1.0, "crowd": True, "hist": (1.0, 1.0), "fglow": 1.0, "fsoft": 1.0, "main": SAME, "sec": SAME, "amb": SAME},
    "B": {"haze": 0.50, "crowd": False, "hist": (0.62, 0.74), "fglow": 0.55, "fsoft": 0.80,
          "main": SAME, "sec": _t(dot=0.66, val=0.86, blob=0.50, glow=0.0), "amb": _t(dot=0.50, val=0.80, glow=0.0)},
    "C": {"haze": 0.50, "crowd": False, "hist": (0.62, 0.74), "fglow": 0.55, "fsoft": 0.80,
          "main": _t(blob=0.0, glow=0.80, sil="new"), "sec": _t(dot=0.0, blob=0.0, glow=0.0, sil="copy"),
          "amb": _t(dot=0.0, glow=0.0, sil="old")},
}

# R4 · organel parçası. crowd, fog: sitoplazmanın adsız lekeleri ve sıcak pusu (çarpan; 0 = çizilmez) · oof: odak dışı
# kromatin bulutları (türü belli: kalır, söner) · nuc: nükleozom ve bağlayıcı noktaları (R3'te görüldü) · dom: kromatin
# alanının siluet türü (R4'te yeni olan, alanın biçimidir) · dglow: alanların altındaki mor ışık · pol, rna, rnp: alan
# yüzeyindeki polimeraz, yeni RNA iplikleri, RNA-protein tanecikleri: (nokta, ışık) · mini: R3'ün makineleri kendi
# boylarında (görüldü) · ribo: ribozomlar (alt birimleri R3'te görüldü) · part: R4'te ilk görünen parçacıklar (por,
# IP3 reseptörü, kaplı kesecik, şaperonin) · ca: lümendeki Ca²⁺ (kanaldan salınan Ca²⁺ her hâlde parlaktır).
# Zarlar, lamina, ER, mitokondri, lifler ve çekirdekçik R4'te ilk görünür: her hâlde aynıdır.
R4 = {
    "A": {"haze": 1.0, "crowd": 1.0, "fog": 1.0, "oof": 1.0, "nuc": 1.0, "dom": None, "dglow": 1.0,
          "pol": (1.0, 1.0), "rna": (1.0, 1.0), "rnp": (1.0, 1.0), "mini": SAME, "ribo": SAME, "part": SAME, "ca": 1.0},
    "B": {"haze": 0.50, "crowd": 0.0, "fog": 0.0, "oof": 0.70, "nuc": 0.60, "dom": None, "dglow": 1.15,
          "pol": (0.60, 1.0), "rna": (0.75, 0.50), "rnp": (0.70, 0.40), "mini": _t(dot=0.55, blob=0.35, glow=0.35),
          "ribo": _t(dot=0.80, glow=0.60), "part": SAME, "ca": 0.55},
    "C": {"haze": 0.50, "crowd": 0.0, "fog": 0.0, "oof": 0.70, "nuc": 0.60, "dom": "mass", "dglow": 0.60,
          "pol": (0.60, 1.0), "rna": (0.75, 0.50), "rnp": (0.70, 0.40), "mini": _t(dot=0.0, blob=0.0, glow=0.0, sil="old"),
          "ribo": _t(dot=0.70, glow=0.0, sil="old"), "part": _t(blob=0.0, glow=0.60, sil="new"), "ca": 0.55},
}

# R5 · organel (yalnız B hâli çizilir; A'da R5 yoktur, C'nin buradaki karşılığı sonraya kaldı).
# Daha önce görülenler (sönük, yalın):
#   haze   su pusu (çekirdek sıvısı, sitozol, hücre dışı sıvı): en sönük
#   ct0    "bizim kromozom"un kromatin taneleri (nokta, alt ışık): DNA ipliğinin devamı; R4'teki kromatinle aynı parlaklık
#   ct     öteki kromozom alanlarının kromatin taneleri (nokta, alt ışık): tür R4'te görüldü, sönük
#   gc     çekirdekçiğin tanecikli bileşeni (kenarı R4'te görüldü)
#   rnp    kanallardaki RNA-protein tanecikleri (nokta, ışık)
#   env    çekirdek zarının iki zarı · pore: porlar · lam: lamina · ribo: ribozom tozu (nokta, ışık) ·
#   er     ER'nin zarı · mt: mikrotübül lifi · act: aktin lifi (kabuğun dokusu)
# R5'te ilk görünenler (benek, çekirdekçiğin içi, Golgi, sentrozom, mitokondri, lizozom, endozom, peroksizom, kesecik,
# ara filament, hücre zarı, aktin kabuğunun biçimi) çarpansız çizilir; "new" onların ortak çarpanıdır (1).
R5 = {
    "B": {"haze": 0.50, "ct0": (0.70, 1.20), "ct": (0.42, 0.55), "gc": 0.60, "rnp": (0.55, 0.30), "env": 0.66, "pore": 0.66,
          "lam": 0.55, "ribo": (0.55, 0.10), "er": 0.58, "mt": 0.55, "act": 0.60, "new": 1.0},
}

# Halkalar arası iplikler (owl_threads) ve R3'teki RNA ipliği. İplikler kuralın istisnasıdır;
# RNA ipliği belirginleşir: nokta yarıçapı, alt ışığın opaklığı ve yarıçapı çarpanları. A'da değişmez.
THREAD = {
    "A": {"rna_dot": 1.0, "rna_glow": 1.0, "rna_glow_r": 1.0},
    "B": {"rna_dot": 1.35, "rna_glow": 1.7, "rna_glow_r": 1.3},
    "C": {"rna_dot": 1.35, "rna_glow": 1.7, "rna_glow_r": 1.3},
}


def thread():
    return THREAD[oc.STYLE]


# Halka kurulurken çizilen adsız öğe sayısı: (halka, "adsiz") → sayı. owl_check B ve C'de 0 olmasını ister.
DRAWN = {}

_RINGS = {1: R1, 2: R2, 3: R3, 4: R4, 5: R5}
DRAWS_R5 = ("B",)                   # R5'in çizildiği hâller


def of(k):
    """Halka k'nın, seçili hâldeki ayarları."""
    return _RINGS[k][oc.STYLE]
