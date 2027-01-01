# -*- coding: utf-8 -*-
"""
owl_check.py — önizleme ve ölçüm

    python owl_check.py              ölçüm dökümü + preview/ altına PNG'ler
    python owl_check.py --r0 D3      posterde hangi R0 sürümü gösterilsin (A, B, C, D1, D2, D3; DNA'lı merkezde E)
    python owl_check.py --size 2000  önizleme kenarı (px); 4000 yavaştır, 2000–2400 yeter
    python owl_check.py --ascii      görsel araç yoksa: biten halkalar için ASCII yoğunluk haritası
    python owl_check.py --r0-compare karbon seçenekleri karşılaştırmasını da yeniden üret
    python owl_check.py --center-compare   yalnız preview/center_compare.png: merkezin iki hâli (GLC | DNA) yan yana

Yazdıkları:
    preview/grid.png          boş iskelet
    preview/poster.png        grid + biten halkalar
    preview/center.png        merkez bölge, tuvalle bire bir (1 px = 1 px)
    preview/center_bonds.png  merkezdeki karbon, komşuları ve süren yapı (4 kat); center_bonds_notext.png: aynı kesit, yalnız çizim
    preview/r1.png            R0 + R1, iki kat büyütülmüş
    preview/r1_notext.png     aynı görünüm, yazısız
    preview/r1_detail.png     altı yakın plan: peptit bağı, glukoz, ATP, yağ asidi, metil fosfat, metan (4.5 kat)
    preview/r2.png            R0–R2, 2.4 kat büyütülmüş
    preview/r2_notext.png     aynı görünüm, yazısız (yazılar silindiğinde boşluk kalıyor mu?)
    preview/r2_detail.png     altı yakın plan: G-aktin, miyozin başı, troponin C, DNA, alfa sarmal, sarmal-sarmal
    preview/r3.png            R0–R3, 1.85 kat büyütülmüş
    preview/r3_notext.png     aynı görünüm, yazısız
    preview/r3_detail.png     altı yakın plan: replizom, kromatin lifi, RNA polimeraz II, Mediator, BAF, büyük alt birim
    preview/r4.png            R0–R4, 1.4 kat büyütülmüş
    preview/r4_notext.png     aynı görünüm, yazısız
    preview/r4_detail.png     altı yakın plan: çekirdek poru, ER'nin dış zardan çıktığı yer, pürüzlü ER, mitokondri ucu,
                              kromatin alanı, çekirdekçiğin kenarı (3.2 kat)
    preview/r0_compare.png    (yalnız --r0-compare ile) karbon seçenekleri: A | 1 hafif | 2 orta | 3 güçlü
    preview/center_compare.png  (yalnız --center-compare ile) merkezin iki hâli, aynı ölçekte, yalnız çizim

Ölçtükleri: halka sınırları, log tick'leri, EKG, yazı çakışmaları, R0 fiziği,
referansla birebirlik, merkezdeki karbonun bağları, R1 molekül geometrisi ve iki katın yerleşimi,
R2 yapıları (kaynak, ölçüler, yerleşim), R3 makineleri, R4'ün zarı (yol, ölçek, ölçülerin kaynak dosyasıyla birliği,
zarın iki yanında ne çizildiği), nokta bütçesi, halka doluluğu.

Rasterleştirici:  pip install resvg-py   (yoksa cairosvg denenir; ikisi de yoksa
yalnız sayısal kontroller çalışır). Doluluk ölçümü için ayrıca numpy ve Pillow.
"""

import sys

sys.dont_write_bytecode = True

import argparse
import collections
import io
import json
import math
import os
import random
import re
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import owl_core as oc
import owl_grid as grid
import owl_r0 as r0
import owl_r1 as r1
import owl_r2 as r2
import owl_r3 as r3
import owl_r4 as r4
import owl_r5 as r5
import owl_seam as seam
import owl_style as ostyle
import owl_threads as threads
import owl_build as ob
import owl_carbon_reference as ref

OUT_DIR = os.path.join(HERE, "preview")
OCC_PX, OCC_LUM = 2000, 16          # doluluk: 2000 px'lik içerik görüntüsünde parlaklığı 16/255'i aşan piksel oranı


def lim():
    """Bütçe ve doluluk sınırları, çizim hâline göre (owl_core.STYLE).
    A: OWL_SPEC §6.3 olduğu gibi (doluluk %50–65, halka başına 30–60 bin nokta, arka planda 500–1000 öğe).
    B ve C (parlaklık kuralı): doluluk alt sınırı %30'a iner; nokta ve arka plan
    sayısında alt sınır kalkar, üst sınırlar kalır; etiketli öğe 8–10 ve çeşitlilik aynı. İki yeni denetim: adsız öğe
    çizilmez, su halkanın en sönüğüdür (report_rule)."""
    if oc.STYLE == "A":
        return {"occ": (50.0, 65.0), "dots": (30000, 60000), "amb": (500, 1000),
                "t_occ": "%50–65", "t_dots": "hedef 30 000–60 000", "t_amb": "hedef 500–1000"}
    return {"occ": (30.0, 65.0), "dots": (0, 60000), "amb": (0, 1000),
            "t_occ": "%30–65", "t_dots": "en çok 60 000", "t_amb": "en çok 1000"}


def drawn_amb(k, n_amb, n_crowd):
    """Arka plan öğe sayısı, çizilmeyen adsız lekeler düşülerek (yerleşim onları sayar; B ve C'de çizilmezler)."""
    return n_amb - (n_crowd - ostyle.DRAWN.get((k, "adsiz"), n_crowd))


# ------------------------------------------------------------ rasterleştirme
def rasterizer():
    try:
        import resvg_py
        return lambda svg: bytes(resvg_py.svg_to_bytes(svg_string=svg))
    except ImportError:
        pass
    try:
        import cairosvg
        return lambda svg: cairosvg.svg2png(bytestring=svg.encode("utf-8"))
    except ImportError:
        return None


PREVIEW_TAG = ""        # varsayılan olmayan merkezde (--center GLC) önizleme adlarına eklenir: posterin önizlemelerinin üstüne yazılmaz


def tagged(name):
    root, ext = os.path.splitext(name)
    return root + PREVIEW_TAG + ext


def save(name, data):
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, tagged(name))
    with open(path, "wb") as f:
        f.write(data)
    return path


# -------------------------------------------------------------------- geometri
def ecg_radius(a_deg):
    beat = 360.0 / oc.ECG_BEATS
    return oc.R_RIM + oc.ecg(((a_deg - oc.SPINE_DEG) / beat) % 1.0) * oc.ECG_GAIN


def _overlap(z1, z2):
    if z1["r"][1] <= z2["r"][0] or z2["r"][1] <= z1["r"][0]:
        return False
    for shift in (-360.0, 0.0, 360.0):
        if z1["a"][0] + shift < z2["a"][1] and z2["a"][0] < z1["a"][1] + shift:
            return True
    return False


def _zones():
    """Bütün yazıların kapladığı yer (R5 yalnız çizildiği hâlde)."""
    return (grid.label_zones() + r1.label_zones() + r2.label_zones() + r3.label_zones() + r4.label_zones()
            + (r5.label_zones() if r5 in ob.RINGS else []))


def report_geometry(p=print):
    ok = True
    p("HALKALAR        dış sınır      bant   ölçek   ad")
    for ring in oc.RINGS:
        p(f"  R{ring.k:<3}        {oc.outer(ring.k):9.2f} {oc.width(ring.k):9.2f}  {ring.scale:>6}   {ring.name}")
    widths = {round(oc.width(k), 6) for k in range(1, 11)}
    ok &= len(widths) == 1
    p(f"  R1–R10 bant genişliği eşit: {'evet' if len(widths) == 1 else 'HAYIR'} ({sorted(widths)[0]:.2f} px)")
    fr = [(oc.log_tick(1, m) - oc.inner(1)) / oc.width(1) for m in range(2, 10)]
    ok &= all(abs(f - math.log10(m)) < 1e-12 for f, m in zip(fr, range(2, 10)))
    p("  dekad içi tick'ler (bant kesri): " + " ".join(f"{f:.3f}" for f in fr) + "  = log10(2…9)")
    p(f"  2 m çemberi {oc.radius_of(grid.BEZEL_M):.1f} px · insan boyu (1.7 m) {oc.radius_of(1.7):.1f} px")

    rs = [ecg_radius(i * 0.005) for i in range(72000)]
    peaks = sum(1 for i in range(len(rs)) if rs[i] > oc.R_RIM + 30 and rs[i] >= rs[i - 1] and rs[i] > rs[(i + 1) % len(rs)])
    ok &= peaks == oc.ECG_BEATS
    p(f"EKG             {peaks} atım · yarıçap {min(rs):.1f}–{max(rs):.1f} px · tuval kenarına {oc.CANVAS / 2 - max(rs):.0f} px")

    zones = _zones()
    bad = [(a["key"], b["key"]) for i, a in enumerate(zones) for b in zones[:i] if _overlap(a, b)]
    ok &= not bad
    p(f"YAZILAR         {len(zones)} yazı (grid {len(grid.label_zones())}, R1 {len(r1.label_zones())}, "
      f"R2 {len(r2.label_zones())}, R3 {len(r3.label_zones())}, R4 {len(r4.label_zones())}"
      + (f", R5 {len(r5.label_zones())}" if r5 in ob.RINGS else "") + f") · birbirine binen: {bad if bad else 'yok'}")
    for key, label, outside in (("title", "başlık EKG izinin dışında", True), ("sub", "alt başlık EKG izinin içinde", False)):
        z = next(z for z in zones if z["key"] == key)
        span = [ecg_radius(z["a"][0] + (z["a"][1] - z["a"][0]) * i / 2000.0) for i in range(2001)]
        gap = (z["r"][0] - max(span)) if outside else (min(span) - z["r"][1])
        ok &= gap > 4
        p(f"  {label} · en dar açıklık {gap:.1f} px")
    z = next(z for z in zones if z["key"] == "title")
    p(f"  başlığın alt kenarı tuval kenarından {oc.CANVAS / 2 - z['r'][1]:.1f} px içeride")
    return ok


# -------------------------------------------------------------------------- R0
def _dots(fragment, opacity_attr):
    c = collections.Counter()
    for m in re.finditer(r'<g fill="(#\w{6})"(?: %s="([\d.]+)")?>(.*?)</g>' % opacity_attr, fragment, re.S):
        for q in re.finditer(r'cx="(-?[\d.]+)" cy="(-?[\d.]+)" r="([\d.]+)"', m.group(3)):
            c[(q.group(1), q.group(2), float(q.group(3)), m.group(1), min(1.0, float(m.group(2) or 1)))] += 1
    return c


def reference_identity():
    """A sürümü referans betiğin çıktısıyla nokta nokta aynı mı?"""
    saved = (ref.rng, ref.CX, ref.CY)
    ref.rng, ref.CX, ref.CY = random.Random(ref.SEED), 800.0, 800.0
    try:
        want = _dots(ref.build(640.0), "opacity")
    finally:
        ref.rng, ref.CX, ref.CY = saved
    got = _dots(r0.build(640.0, "A", dot_px=1.0, clip=False, cx=800.0, cy=800.0), "fill-opacity")
    return want == got, sum(want.values())


def report_r0(p=print):
    same, n = reference_identity()
    p(f"R0 KARBON       A sürümü = referans betik: {'nokta nokta aynı' if same else 'FARKLI'} ({n} nokta)")
    p("  sürüm  valans tepesi   bağ yönündeki pay   bağ açıları            toplam yoğunluk")
    facts = {}
    for v in ("A", "B"):
        d = facts[v] = r0.verify(v)
        ang = d["bag_acilari_deg"]
        p(f"  {v}      {d['valans_tepe_nm']:.4f} nm       %{100 * d['bag_yonunde_pay']:4.1f}"
          f"               {min(ang):.2f}°–{max(ang):.2f}°      "
          f"{'küresel' if d['toplam_yogunluk_cv'] < 1e-6 else '%%%.0f sapma' % (100 * d['toplam_yogunluk_cv'])}")
    p("  C      B ile aynı fizik; yalnız ton eğrisi ve nokta sayısı farklı")
    p("  B/C ekran yönleri (açı°, izdüşüm boyu, derinlik): " +
      "  ".join(f"{a:.1f}/{L:.2f}/{z:+.2f}" for a, L, z in facts["B"]["ekran"]))
    p(f"  karbonun kovalent yarıçapı 0.077 nm · disk kenarı {r0.R_REF / r0.FILL * r0.A0_NM:.3f} nm (doğrusal mercek)")
    ok = same and abs(facts["B"]["valans_tepe_nm"] - 0.074) < 0.002
    p("  illüstratif sürümler (gerçekten bilerek sapar; bkz. owl_r0.py başlığı)")
    p("  sürüm  keskinlik n  incelik q   lob yarı açıklığı   bağ açıları   lob ucu / disk")
    for v in r0.ILLUS:
        d = facts[v] = r0.verify_illus(v)
        ang = d["bag_acilari_deg"]
        ok &= max(abs(a - 109.47) for a in ang) < 0.01
        here = v == r0.active_variant()
        lens = r0.bonded().cloud_lens(r0.lobe_stats(d["n"], d["q"])[1]) if (here and r0.BONDS and r0.CENTER == "DNA") else 1.0
        p(f"  {v:<2}     {d['n']:<11g}  {d['q']:<9g}   ±{d['yari_aciklik_deg']:4.1f}°"
          f"              {min(ang):.2f}°       %{100 * d['uc_oran'] * lens:.0f}"
          + ("   ← posterde" if here else ""))
    p(f"  gerçek sp3 lobunun yarı açıklığı ±{r0.half_width():.1f}°")
    if r0.BONDS and r0.CENTER == "DNA":
        p("  merkez DNA'nın karbonu iken bulut çemberi doldurmaz: bağ boylarıyla aynı ölçekte çizilir (aşağıda, R0 BAĞLAR)")
    return ok, facts


CMP_ORDER = ("A", "D1", "D2", "D3")
CMP_CELL, CMP_CROP = 840, 480        # her kare: posterin merkezinden 480 birimlik kesit, 840 px'e büyütülmüş


def r0_compare_svg(facts, shown=None):
    """Karbon seçenekleri posterin üstünde, yerinde: A | 1 hafif / 2 orta | 3 güçlü.
    Her kare gerçek posterin merkez kesitidir (grid + R0 + yazılar), 1.75× büyütülmüş."""
    shown = shown or r0.VARIANT
    pad, th, foot = 20, 84, 34
    W = pad + (CMP_CELL + pad) * 2
    H = pad + (th + CMP_CELL + pad) * 2 + foot
    z = CMP_CELL / CMP_CROP
    real = facts["D1"]["yari_aciklik_gercek_deg"]
    title = {
        "A": ("A \u00b7 \u00f6nceki",
              "ger\u00e7ek dalga fonksiyonu, oldu\u011fu gibi (referans betik)"),
        "D1": ("1 \u00b7 hafif", f"loblar biraz inceltildi \u00b7 yar\u0131 a\u00e7\u0131kl\u0131k "
                                 f"\u00b1{facts['D1']['yari_aciklik_deg']:.0f}\u00b0 (ger\u00e7ekte \u00b1{real:.0f}\u00b0)"),
        "D2": ("2 \u00b7 orta", f"loblar belirgin balon \u00b7 yar\u0131 a\u00e7\u0131kl\u0131k "
                                f"\u00b1{facts['D2']['yari_aciklik_deg']:.0f}\u00b0"),
        "D3": ("3 \u00b7 g\u00fc\u00e7l\u00fc", f"loblar ince ve keskin \u00b7 yar\u0131 a\u00e7\u0131kl\u0131k "
                                                 f"\u00b1{facts['D3']['yari_aciklik_deg']:.0f}\u00b0"),
    }
    defs = [grid.defs(), r0.defs(), f'<g id="cmpU">{grid.under()}</g>', f'<g id="cmpO">{grid.over()}</g>']
    parts = [f'<rect width="{W}" height="{H}" fill="{oc.VOID}"/>']
    for k, v in enumerate(CMP_ORDER):
        i, j = divmod(k, 2)
        x0, y0 = pad + j * (CMP_CELL + pad), pad + i * (th + CMP_CELL + pad)
        t1, t2 = title[v]
        if v == shown:
            t1 += "  \u2014  posterde \u015fu an bu"
        parts.append(f'<text x="{x0 + 4}" y="{y0 + 36}" font-size="34" font-weight="600" fill="{oc.INK}">{oc.esc(t1)}</text>')
        parts.append(f'<text x="{x0 + 4}" y="{y0 + 68}" font-size="19" font-family="{oc.FONT_MONO}" '
                     f'fill="{oc.INK_DIM}">{oc.esc(t2)}</text>')
        yc = y0 + th
        defs.append(f'<clipPath id="cmp{k}"><rect x="{x0}" y="{yc}" width="{CMP_CELL}" height="{CMP_CELL}"/></clipPath>')
        frag = r0.build(variant=v).replace('<g id="R0-carbon">', "<g>")
        parts.append(f'<g clip-path="url(#cmp{k})"><g transform="translate({x0 + CMP_CELL / 2:.1f} {yc + CMP_CELL / 2:.1f}) '
                     f'scale({z:.4f}) translate({-oc.CX:.1f} {-oc.CY:.1f})">'
                     f'<use xlink:href="#cmpU"/>{frag}<use xlink:href="#cmpO"/></g></g>')
    parts.append(f'<text x="{pad + 4}" y="{H - 14}" font-size="19" font-family="{oc.FONT_MONO}" fill="{oc.INK_DIM}">'
                 f'her kare posterin merkezi, {z:g}\u00d7 b\u00fcy\u00fct\u00fclm\u00fc\u015f \u00b7 1\u20133\'te loblar: '
                 f'yukar\u0131, \u00f6ne do\u011fru a\u015fa\u011f\u0131 (en parlak), arkaya do\u011fru iki yana (amber)</text>')
    return oc.svg_document(parts, defs="\n".join(defs), box=(0, 0, W, H), px=W)


# -------------------------------------------------------------------------- R1
def report_bonds_dna(info, p=print):
    """Merkezdeki karbonun komşuları (owl_r0c; merkez DNA'nın karbonu): parça, hizalama, bağ boyları, yönler, mercek,
    sınırın dışındaki komşular, iki kolun erimi, kaydın iç tutarlılığı."""
    import owl_r0c as r0c
    b = info["bonds"]
    doc = r0c._load()
    src = doc["source"]
    ok = b["align_err"] < 0.05
    p(f"R0 BAĞLAR       merkezdeki karbon = DNA omurgasında bir nükleotidin C5′ karbonu · parça: PDB {src['pdb']} {src['chain']} zinciri, "
      f"{src['residues']['prev']}·{src['residues']['mid']}·{src['residues']['next']} ({src['method'].lower()}, {src['resolution_A']} Å) · "
      f"hizalama hatası {b['align_err']:.3f}")
    lobes = [math.degrees(math.atan2(y, x)) % 360.0 for (x, y, _z) in r0.dirs_true()]
    rng = {"H5'a": (1.08, 1.11), "H5'b": (1.08, 1.11), "O5'": (1.41, 1.46), "C4'": (1.47, 1.54)}
    p("  komşu   bağ boyu     ekran açısı   lobun açısı   fark     lob boyu çarpanı")
    for (key, name), lobe, reach in zip((("H5'a", "H (yukarı)"), ("H5'b", "H (öne)"), ("O5'", "O5′ (fosfata)"), ("C4'", "C4′ (şekere)")),
                                        lobes, b["lobe_reach"]):
        dev = abs((b["dirs_deg"][key] - lobe + 180.0) % 360.0 - 180.0)
        good = rng[key][0] <= b["bond_A"][key] <= rng[key][1] and dev < 3.0
        ok &= good
        p(f"  {name:<13} {b['bond_A'][key]:.3f} Å     {b['dirs_deg'][key]:6.1f}°       {lobe:6.1f}°      {dev:4.1f}°    ×{reach:.3f}"
          + ("" if good else "   ← HEDEF DIŞI"))
    R = oc.boundary(0)
    s0 = R / r0c.EDGE_A
    tip_A = info["tip_px"] / s0
    good = 0.70 <= tip_A <= 0.86 and abs(b["boundary_px"] / R - 1.0 / 3.0) < 0.01
    ok &= good
    p(f"  mercek: {s0:.1f} px/Å · karbonun sınırı (kovalent yarıçap {r0c.R_COV['C']:.2f} Å) {b['boundary_px']:.1f} px = çemberin %{100 * b['boundary_px'] / R:.0f}'i · "
      f"bulut bağ boylarıyla aynı ölçekte: lob ucu {tip_A:.2f} Å = {info['tip_px']:.1f} px (glukozlu merkezde bulut 1.65 kat büyüktü: "
      f"lob ucu {r0.D_FILL * 1.70:.2f} Å)" + ("" if good else "   ← HEDEF DIŞI"))
    P = r0c.placed()
    by = {a["name"]: a for a in P if a["el"] != "H"}
    M = r0c.model()
    first = [a for a in P if a["head"]] + [by["DA6:O5'"], by["DA6:C4'"]]
    out_ok = True
    cells = []
    for a in first:
        if a["head"]:                                       # üç boyutlu yerinde: merceğin ölçeğindeki uzaklık (izdüşüm değil)
            rr = r0c.RHO0 * (1.0 + r0c._G(a["rho"] / r0c.RHO0, r0c.POWER["head"]).real) * s0
        else:
            rr = math.hypot(a["X"] - oc.CX, a["Y"] - oc.CY)
        out_ok &= rr > b["boundary_px"] and a["k"] < 1.0
        cells.append(f"{a['name'].split(':')[-1] if not a['head'] else 'H'} ×{a['k']:.2f}")
    ok &= out_ok
    p("  dört komşu da sınırın dışında ve karbondan küçük çizilir (ölçek, karbonunkinin katı): " + " · ".join(cells)
      + ("" if out_ok else "   ← SINIRIN İÇİNDE"))
    lo_in, lo_out = r1.band_limits("in")[0], r1.band_limits("out")[0]
    for name, label, limit, what in (("left", "sol kol  (O5′ → fosfat → önceki nükleotit → 5′ ucu)", lo_in, "R1'in iç katına girmez"),
                                     ("right", "sağ kol  (C4′ → şeker → adenin; O3′ → fosfat → sonraki nükleotit)", lo_out + 6.0, "R1'in dış katına girmez")):
        mem = [a for a in P if a["arm"] == name]
        far = max(math.hypot(a["X"] - oc.CX, a["Y"] - oc.CY) + (r1.R_H if a["el"] == "H" else r1.R_ATOM) * s0 * a["k"] for a in mem)
        vis = max(math.hypot(a["X"] - oc.CX, a["Y"] - oc.CY) for a in mem if a["u"] < 0.8)
        sc = sorted(s0 * a["k"] for a in mem if a["el"] != "H")
        good = far <= limit
        ok &= good
        p(f"  {label}: {len(mem)} atom · ölçek ∝ uzaklık^−{b['power'][name]:g} · {sc[-1]:.1f} → {sc[0]:.1f} px/Å · en uzak atomun dış kenarı r = {far:.1f} px "
          f"(≤ {limit:.1f}: {what}; belirgin atomlar r ≤ {vis:.1f})" + ("" if good else "   ← TAŞIYOR"))
    el = collections.Counter(a["el"] for a in doc["atoms"])
    per_atom = [a["core"] + sum(l[3] for l in a["lobes"]) for a in doc["atoms"]]
    e_ok = abs(sum(per_atom) - doc["electrons"]) < 5e-3 and all(abs(e - (r1.ZNUM[a["el"]] - a["q"])) < 5e-3 for e, a in zip(per_atom, doc["atoms"]))
    want = {"C1'": "R", "C3'": "S", "C4'": "R"}
    cip_ok = all(doc["cip"].get(f"{res}:{nm}") == lab for res in src["residues"].values() for nm, lab in want.items())
    worst, ring_worst = 0.0, 0.0
    in_ring = {tuple(sorted((r[i], r[(i + 1) % len(r)]))) for r in doc["rings"] for i in range(len(r))}
    for i, j, _o in doc["bonds"]:
        d3, d2 = math.dist(doc["atoms"][i]["p"], doc["atoms"][j]["p"]), math.dist(doc["atoms"][i]["n"], doc["atoms"][j]["n"])
        if tuple(sorted((i, j))) in in_ring:
            ring_worst = max(ring_worst, abs(d3 - d2))
        else:
            worst = max(worst, abs(d3 - d2))
    net_ok = worst < 2e-3 and ring_worst < 0.12
    ok &= e_ok and cip_ok and net_ok
    ms = doc["measured"]
    c5o5, c5c4, po5 = ms["C5'-O5'"], ms["C5'-C4'"], ms["P-O5'"]
    p(f"  kayıt (owl_r0_dna.json): {len(doc['atoms'])} atom ({sum(v for k, v in el.items() if k != 'H')} ağır, {el['H']} H) · {doc['formula']} · yük {doc['charge']:+d} · "
      f"{doc['electrons']} elektron: atom atom {'tutuyor' if e_ok else 'TUTMUYOR'} · şekerler C1′ R, C3′ S, C4′ R (2′-deoksi-D-riboz): "
      f"{'üç nükleotitte de' if cip_ok else 'TUTMUYOR'} · RDKit {doc['rdkit']}")
    p(f"  omurga (kristal yapıdan): C5′–O5′ {c5o5:.3f} Å · C5′–C4′ {c5c4:.3f} Å · P–O5′ {po5:.3f} Å · "
      f"burulmalar α {ms['alpha']:.0f}° β {ms['beta']:.0f}° γ {ms['gamma']:.0f}° δ {ms['delta']:.0f}° ε {ms['epsilon']:.0f}° ζ {ms['zeta']:.0f}° χ {ms['chi']:.0f}° (B-DNA)")
    p(f"  kolların düzeni (yapı formülü; {len(doc.get('net_ops', []))} aynalama): halka dışı bağlar gerçek boyda (en büyük fark {worst:.4f} Å), halka bağlarında en büyük fark "
      f"{ring_worst:.3f} Å" + ("" if net_ok else "   ← HEDEF DIŞI") + f" · sol kol {'aynalı' if M['arms']['left']['flip'] else 'düz'}, sağ kol {'aynalı' if M['arms']['right']['flip'] else 'düz'}"
      f" · nokta: arkada {b['dots']['back']}, önde {b['dots']['front']}")
    return ok


def report_bonds(p=print):
    """Merkezdeki karbonun komşuları (owl_r0b ya da owl_r0c): hangi molekül, hizalama, bağ boyları, yönler, süren yapının erimi."""
    import owl_r0b as r0b
    info = {}
    r0.build(info=info)
    b = info.get("bonds")
    if not b:
        p("R0 BAĞLAR       kapalı (owl_r0.BONDS = False): merkezdeki karbon tek başına")
        return True
    if b.get("center") == "DNA":
        return report_bonds_dna(info, p)
    ok = (not b["stand_in"]) and b["align_err"] < 0.05 and b["rotamer"] in ("gg", "gt")
    p(f"R0 BAĞLAR       merkezdeki karbon = {b['molecule']} molekülünün C6'sı ({b['chebi']})"
      + ("   ← YEDEK MOLEKÜL (glukozun kaydı yok)" if b["stand_in"] else "")
      + f" · hizalama hatası {b['align_err']:.3f} · rotamer {b['rotamer']} (ω {b['omega']:.1f}°)")
    lobes = [math.degrees(math.atan2(y, x)) % 360.0 for (x, y, _z) in r0.dirs_true()]
    rng = {"H6a": (1.08, 1.11), "H6b": (1.08, 1.11), "O6": (1.40, 1.44), "C5": (1.51, 1.55)}
    p("  komşu   bağ boyu     ekran açısı   lobun açısı   fark     lob boyu çarpanı")
    for (key, name), lobe, reach in zip((("H6a", "H (yukarı)"), ("H6b", "H (öne)"), ("O6", "O (–OH)"), ("C5", "C (halka)")),
                                        lobes, b["lobe_reach"]):
        dev = abs((b["dirs_deg"][key] - lobe + 180.0) % 360.0 - 180.0)
        good = rng[key][0] <= b["bond_A"][key] <= rng[key][1] and dev < 3.0
        ok &= good
        p(f"  {name:<10} {b['bond_A'][key]:.3f} Å     {b['dirs_deg'][key]:6.1f}°       {lobe:6.1f}°      {dev:4.1f}°    ×{reach:.3f}"
          + ("" if good else "   ← HEDEF DIŞI"))
    s0 = oc.boundary(0) / r0b.EDGE_A
    far = max(math.hypot(a["X"] - oc.CX, a["Y"] - oc.CY) + (r1.R_H if a["el"] == "H" else r1.R_ATOM) * s0 * a["k"]
              for a in r0b.placed())
    lim = r1.band_limits("out")[0] + 6.0
    ok &= far <= lim
    n_far = sum(1 for a in r0b.placed() if not a["head"])
    p(f"  süren yapı: {n_far} atom, ölçek ∝ uzaklık^−{b['power']:g} · en uzak atomun dış kenarı r = {far:.1f} px"
      f" (R1'in iç katında bitmeli: ≤ {lim:.1f})" + ("" if far <= lim else "   ← TAŞIYOR")
      + f" · nokta: arkada {b['dots']['back']}, önde {b['dots']['front']}")
    return ok


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot3(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _norm(a):
    return math.sqrt(_dot3(a, a))


def _dist(P, i, j):
    return _norm(_sub(P[i], P[j]))


def _angle(P, i, j, k):
    a, b = _sub(P[i], P[j]), _sub(P[k], P[j])
    return math.degrees(math.acos(max(-1.0, min(1.0, _dot3(a, b) / (_norm(a) * _norm(b))))))


def _dihedral(P, i, j, k, l):
    b0, b1, b2 = _sub(P[i], P[j]), _sub(P[k], P[j]), _sub(P[l], P[k])
    n = _norm(b1)
    b1 = (b1[0] / n, b1[1] / n, b1[2] / n)
    v = _sub(b0, tuple(_dot3(b0, b1) * c for c in b1))
    w = _sub(b2, tuple(_dot3(b2, b1) * c for c in b1))
    return math.degrees(math.atan2(_dot3(_cross(b1, v), w), _dot3(v, w)))


def _planarity(pts):
    """Noktaların en uygun düzlemden en büyük sapması (Å). Normal: kovaryansın en küçük özvektörü."""
    n = len(pts)
    c = tuple(sum(q[i] for q in pts) / n for i in range(3))
    d = [_sub(q, c) for q in pts]
    C = [[sum(q[i] * q[j] for q in d) for j in range(3)] for i in range(3)]
    tr = C[0][0] + C[1][1] + C[2][2]
    M = [[(tr if i == j else 0.0) - C[i][j] for j in range(3)] for i in range(3)]
    best = 1e9
    for seed in ((1.0, 0.3, 0.2), (0.2, 1.0, 0.3), (0.3, 0.2, 1.0)):
        v = seed
        for _ in range(400):
            v = tuple(_dot3(M[i], v) for i in range(3))
            m = _norm(v)
            v = (v[0] / m, v[1] / m, v[2] / m)
        best = min(best, max(abs(_dot3(q, v)) for q in d))
    return best


def _aromatic_systems(m):
    """Bütün bağları 1.5 olan halkalar; atom paylaşanlar birleştirilir (pürin = 5'li + 6'lı)."""
    order = {(i, j): b for i, j, b in m["bonds"]}
    order.update({(j, i): b for i, j, b in m["bonds"]})
    rings = [set(r) for r in m["rings"]
             if all(abs(order.get((r[k], r[(k + 1) % len(r)]), 0.0) - 1.5) < 1e-6 for k in range(len(r)))]
    out = []
    for r in rings:
        for o in out:
            if o & r:
                o |= r
                break
        else:
            out.append(set(r))
    return [sorted(o) for o in out]


# owl_mol_make.T_BOND ile aynı: kuvvet alanının iyi vermediği iki küçük molekülde bağ boyu sabitlenir (kaynak: OWL_LOG.md)
FIXED_BOND = {"CO2": 1.160, "O2": 1.208}


def report_r1(p=print):
    import json
    with open(r1.MOL_FILE, encoding="utf-8") as f:
        doc = json.load(f)
    mols, tg = doc["molecules"], doc["targets"]
    ok = True
    later = sorted({k for add in doc.get("added", []) for k in add["keys"]})
    p(f"R1 MOLEKÜLLER   kaynak: {doc['source']['source']} · alındı {doc['source']['retrieved_utc'][:10]} · RDKit {doc['rdkit']}"
      + (f" · sonradan eklenen {len(later)} molekül RDKit {doc['added'][-1]['rdkit']}" if later else ""))
    p("  tür      ChEBI          formül            yük  elektron  atom  boy Å   InChIKey      R/S         el")
    for k in doc["order"]:
        m = mols[k]
        P = [a["p"] for a in m["atoms"]]
        per_atom = [a["core"] + sum(l[3] for l in a["lobes"]) for a in m["atoms"]]
        e_ok = abs(sum(per_atom) - m["electrons"]) < 5e-3 and all(
            abs(e - (r1.ZNUM[a["el"]] - a["q"])) < 5e-3 for e, a in zip(per_atom, m["atoms"]))
        nbr = {}
        for i, j, _b in m["bonds"]:
            nbr.setdefault(i, []).append(j)
            nbr.setdefault(j, []).append(i)
        hand = []                                   # L-amino asit: (N-CA) · [(C-CA) × (CB-CA)] > 0
        for res in m["sites"].get("backbone", []):
            n_, ca, c_ = res[0], res[1], res[2]
            cb = [x for x in nbr[ca] if x not in (n_, c_) and m["atoms"][x]["el"] != "H"]
            if cb:
                hand.append(_dot3(_sub(P[n_], P[ca]), _cross(_sub(P[c_], P[ca]), _sub(P[cb[0]], P[ca]))) > 0)
        ok &= m["inchikey_same"] and e_ok and all(hand)
        cip = " ".join(c for _i, _s, c in m["cip"]) or "–"
        p(f"  {k:<8} {m['chebi']:<14} {m['formula']:<17} {m['charge']:+d}   {m['electrons']:>4} {'✓' if e_ok else '✗'}   {len(P):>3}  "
          f"{m['span_A']:5.2f}   {'kayıtla aynı' if m['inchikey_same'] else 'FARKLI':<13} {cip:<11} "
          f"{('L ' + '✓' * len(hand) if all(hand) else 'AYNA!') if hand else '–'}")
    p("  elektron ✓: her atomda iç kabuk + bağ + yalnız çift = atom numarası − yük")
    p("  InChIKey: dosyadaki koordinatlardan yeniden okunan stereokimyayla hesaplanıp ChEBI kaydıyla karşılaştırıldı (üretici yapar)")
    p("  el: Cα'da (N−Cα)·[(C−Cα)×(Cβ−Cα)] > 0 → L-amino asit; burada koordinatlardan yeniden ölçülür")

    rows = []                                       # (ad, hedef, ölçülenler, birim, tolerans)
    hoh = mols["HOH"]
    o, h1, h2 = hoh["sites"]["water"]
    rows.append(("su H–O–H", tg["H-O-H"], [_angle([a["p"] for a in hoh["atoms"]], h1, o, h2)], "°", 0.05))
    P = [a["p"] for a in mols["GLY"]["atoms"]]
    b = mols["GLY"]["sites"]["backbone"][0]
    rows.append(("glisin N–Cα–C", tg["N-CA-C"], [_angle(P, b[0], b[1], b[2])], "°", 0.05))
    caco, cn, om, ncac = [], [], [], []
    for k in ("GLYGLY", "ALA3"):
        P = [a["p"] for a in mols[k]["atoms"]]
        bb = mols[k]["sites"]["backbone"]
        for r, res in enumerate(bb):
            ncac.append(_angle(P, res[0], res[1], res[2]))
            if res[4] is not None:
                caco.append(_angle(P, res[1], res[2], res[3]))
                cn.append(_dist(P, res[2], res[4]))
                om.append(abs(_dihedral(P, res[1], res[2], res[4], bb[r + 1][1])))
    rows.append(("peptit Cα–C=O", tg["CA-C=O"], caco, "°", 0.05))
    rows.append(("peptit bağı C–N", tg["C-N peptit"], cn, " Å", 0.0006))
    rows.append(("peptit ω (trans)", tg["omega"], om, "°", 0.05))
    rows.append(("peptit N–Cα–C", tg["N-CA-C"], ncac, "°", 0.05))
    planar = []
    for k, nm in (("PHE", "benzen"), ("AMP", "pürin"), ("CMP", "pirimidin")):
        m = mols[k]
        P = [a["p"] for a in m["atoms"]]
        for ring in _aromatic_systems(m):
            planar.append((nm, len(ring), _planarity([P[i] for i in ring])))
            if nm == "benzen":
                bl = [_dist(P, i, j) for i, j, _bo in m["bonds"] if i in ring and j in ring]
                rows.append(("benzen C–C (6 kenar)", tg["benzen C-C"], bl, " Å", 0.0006))
    for k, lab in (("AMP", "AMP N9–C1'"), ("CMP", "CMP N1–C1'")):
        ns = mols[k]["sites"]["nuc"]
        P = [a["p"] for a in mols[k]["atoms"]]
        rows.append((lab, tg["N-glikozidik"], [_dist(P, ns["Ng"], ns["C1'"])], " Å", 0.0006))
        rows.append((f"{k} P–O5'", tg["P-O5'"], [_dist(P, ns["P"], ns["O5'"])], " Å", 0.0006))
    # yeni moleküller: üreticinin sabitlediği bağ boyları, glukozun sandalyesi, yağ asidinin zinciri
    for k, lab in (("CO2", "CO2 C=O (2 bağ)"), ("O2", "O2 O=O")):
        P = [a["p"] for a in mols[k]["atoms"]]
        rows.append((lab, FIXED_BOND[k], [_dist(P, i, j) for i, j, _b in mols[k]["bonds"]], " Å", 0.0006))
    P = [a["p"] for a in mols["MEP"]["atoms"]]
    el = [a["el"] for a in mols["MEP"]["atoms"]]
    nbm = {}
    for i, j, _b in mols["MEP"]["bonds"]:
        nbm.setdefault(i, []).append(j)
        nbm.setdefault(j, []).append(i)
    ester = [(i, j) for i in range(len(el)) for j in nbm[i] if el[i] == "P" and el[j] == "O"
             and any(el[x] == "C" for x in nbm[j])]
    rows.append(("metil fosfat P–O (ester)", tg["P-O5'"], [_dist(P, i, j) for i, j in ester], " Å", 0.0006))
    p("  ölçü (OWL_SPEC §8)          hedef        ölçülen")
    for name, want, got, unit, tol in rows:
        good = all(abs(g - want) <= tol for g in got)
        ok &= good
        nd = 2 if unit == "°" else 3
        lo, hi = f"{min(got):.{nd}f}", f"{max(got):.{nd}f}"
        p(f"  {name:<27} {want:.{nd - 1 if unit == '°' else nd}f}{unit:<3}     {lo if lo == hi else lo + '–' + hi}{unit}"
          + (f"  ({len(got)} yerde)" if len(got) > 1 else "") + ("" if good else "   ← HEDEF DIŞI"))
    for nm, n, dev in planar:
        ok &= dev < 5e-4
        p(f"  {nm + ' düzlem sapması':<27} 0.000 Å     {dev:.3f} Å  ({n} atom)" + ("" if dev < 5e-4 else "   ← HEDEF DIŞI"))

    # glukoz: halka sandalye mi, beş kolu da ekvatoryal mi (β-D-glukozun ayırt edici özelliği)?
    m = mols["GLC"]
    P = [a["p"] for a in m["atoms"]]
    ring = m["rings"][0]
    tors = [_dihedral(P, ring[i], ring[(i + 1) % 6], ring[(i + 2) % 6], ring[(i + 3) % 6]) for i in range(6)]
    chair = all(45.0 <= abs(t) <= 68.0 for t in tors) and all(t1 * t2 < 0 for t1, t2 in zip(tors, tors[1:] + tors[:1]))
    cen = tuple(sum(P[i][t] for i in ring) / 6.0 for t in range(3))
    nrm = (0.0, 0.0, 0.0)
    for a_, b_ in zip(ring, ring[1:] + ring[:1]):
        cr = _cross(_sub(P[a_], cen), _sub(P[b_], cen))
        nrm = (nrm[0] + cr[0], nrm[1] + cr[1], nrm[2] + cr[2])
    nbg = {}
    for i, j, _b in m["bonds"]:
        nbg.setdefault(i, []).append(j)
        nbg.setdefault(j, []).append(i)
    arms = []                                       # halka karbonlarının halka dışı ağır komşuları: bağın halka normaliyle açısı
    for i in ring:
        for j in nbg[i]:
            if j not in ring and m["atoms"][j]["el"] != "H":
                v = _sub(P[j], P[i])
                arms.append(math.degrees(math.acos(max(-1.0, min(1.0, _dot3(v, nrm) / (_norm(v) * _norm(nrm)))))))
    eq = all(55.0 <= a <= 125.0 for a in arms)
    ok &= chair and eq and len(arms) == 5
    p(f"  glukoz halkası: burulmalar {min(abs(t) for t in tors):.0f}°–{max(abs(t) for t in tors):.0f}°, işaret dönüşümlü → "
      f"{'sandalye' if chair else 'SANDALYE DEĞİL'} · {len(arms)} kolun halka normaliyle açısı "
      f"{min(arms):.0f}°–{max(arms):.0f}° → {'hepsi ekvatoryal (β-D-glukoz)' if eq else 'EKSENEL KOL VAR'}")
    m = mols["PALM"]
    P = [a["p"] for a in m["atoms"]]
    ch = m["sites"]["chain"]
    zig = [abs(_dihedral(P, ch[i], ch[i + 1], ch[i + 2], ch[i + 3])) for i in range(len(ch) - 3)]
    ok &= min(zig) > 170.0
    p(f"  yağ asidi zinciri ({len(ch)} karbon): C–C–C–C burulmaları {min(zig):.0f}°–{max(zig):.0f}° → "
      + ("uzanmış (hep trans)" if min(zig) > 170.0 else "KIVRIK"))

    info = {}
    r1.build(info=info)
    L = r1.layout()
    p("R1 YERLEŞİM     kat   tür      açı    merkez r   ölçek px/Å   boy px   yazıya/kenara/engele en dar boşluk")
    by_span = []
    for it in info["items"]:
        m = mols[it["key"]]
        px = m["span_A"] * it["s"]
        ok &= it["slack"] > -0.5
        by_span.append((m["span_A"], px, it["key"]))
        p(f"                  {'dış' if it['tier'] == 'main' else 'iç ':<5} {it['key']:<8} {it['a']:5.0f}°   {it['rc']:6.1f}     {it['s']:6.2f}      {px:6.1f}"
          f"     {it['slack']:5.1f} px" + ("" if it["slack"] > -0.5 else "   ← TAŞIYOR"))
    by_span.sort()
    mono = all(b2[1] >= b1[1] - 1e-6 for b1, b2 in zip(by_span, by_span[1:]))
    ok &= mono
    n_out = sum(1 for it in info["items"] if it["tier"] == "main")
    n_in = sum(1 for it in info["items"] if it["tier"] == "in")
    px_out = [m_px for (_s, m_px, k) in by_span if any(it["key"] == k and it["tier"] == "main" for it in info["items"])]
    px_in = [m_px for (_s, m_px, k) in by_span if any(it["key"] == k and it["tier"] == "in" for it in info["items"])]
    p(f"  boy sırası iki katta birlikte korunuyor ({len(by_span)} molekül; gerçekte küçük olan büyük çizilmez): {'evet' if mono else 'HAYIR'}"
      f" · iç kat {min(px_in):.0f}–{max(px_in):.0f} px, dış kat {min(px_out):.0f}–{max(px_out):.0f} px"
      f" (kural: {r1.SIZE[0]:.0f} + {r1.SIZE[1] - r1.SIZE[0]:.0f}·log10(boy Å) px; iç katta en çok {r1.S_IN_MAX:g} px/Å)")
    gap_ok = info["main_gap"] >= 5.0 and info["in_gap"] >= 5.0
    ok &= gap_ok
    p(f"  komşu moleküller arasında en dar boşluk: dış kat {info['main_gap']:.1f} px, iç kat {info['in_gap']:.1f} px"
      + (f" · dış kat ortak çarpanla ×{info['main_f']:.2f} küçültüldü" if info["main_f"] < 1.0 else "")
      + (f" · iç kat ortak çarpanla ×{info['in_f']:.2f} küçültüldü" if info["in_f"] < 1.0 else "")
      + ("" if gap_ok else "   ← ÜST ÜSTE"))
    t = info["tiers"]
    n_ca = L["sec_keys"].get("Ca", 0) + L["amb_keys"].get("Ca", 0)
    n_tag_want = len(r1.INNER) + len(r1.TAG_ONLY)
    p(f"R1 BÜTÇE        dış kat {n_out} (plan {len(r1.MAIN)}) · iç kat {n_in} (plan {len(r1.INNER)}) · eksik: {', '.join(info['missing']) or 'yok'}"
      f" · orta plan {info['n_sec']} (hedef 30–50) · arka plan {info['n_amb']} ({lim()['t_amb']}; {info['n_amb'] - info['n_ion']} su, "
      f"{info['n_ion']} iyon) · 1 nm sınırını aşıp sönen {info['n_bleed']}")
    p("  orta plan: " + ", ".join(f"{k} {v}" for k, v in sorted(L["sec_keys"].items()))
      + " · arka plan: " + ", ".join(f"{k} {v}" for k, v in sorted(L["amb_keys"].items())))
    p(f"  nokta: dış kat {t['main'] + t['dim']} · iç kat {t['in']} · orta plan {t['sec']} · arka plan {t['amb']} · pus {t['haze']}"
      f" · toplam {info['dots']} ({lim()['t_dots']}; sınırı aşanlar dahil)")
    p(f"  Ca²⁺ (camgöbeği iplik): {n_ca} serbest iyon · küçük etiketler ({info['n_tag_in']}/{n_tag_want} ön plan etiketi yerinde): "
      f"{', '.join(info['tags']) or 'yok'}")
    LIM = lim()
    budget = (LIM["dots"][0] <= info["dots"] <= LIM["dots"][1] and n_out == len(r1.MAIN) and n_in == len(r1.INNER) and not info["missing"]
              and info["n_tag_in"] == n_tag_want and 30 <= info["n_sec"] <= 50 and LIM["amb"][0] <= info["n_amb"] <= LIM["amb"][1] and n_ca > 0)
    ok &= budget
    if not budget:
        p("  ← BÜTÇE DIŞI")
    return ok, info


# -------------------------------------------------------------------------- R2
def _helix_from_points(P):
    """Düzgün bir sarmalın üzerindeki ardışık noktalardan (adım Å, dönüş °, yarıçap Å).
    v_i = (P_i − P_{i+1}) + (P_{i+2} − P_{i+1}) eksene dik ve eksene doğrudur; eksen = v_i × v_{i+1}."""
    rise, turn, rad = [], [], []
    v = [tuple((P[i][k] - P[i + 1][k]) + (P[i + 2][k] - P[i + 1][k]) for k in range(3)) for i in range(len(P) - 2)]
    for i in range(len(v) - 1):
        d = _cross(v[i], v[i + 1])
        n = _norm(d)
        d = tuple(c / n for c in d)
        th = math.acos(max(-1.0, min(1.0, _dot3(v[i], v[i + 1]) / (_norm(v[i]) * _norm(v[i + 1])))))
        step = _sub(P[i + 2], P[i + 1])
        h = abs(_dot3(step, d))
        rise.append(h)
        turn.append(math.degrees(th))
        rad.append(math.sqrt(max(0.0, (_dot3(step, step) - h * h) / (2.0 * (1.0 - math.cos(th))))))
    return rise, turn, rad


def _report_lap(p, tg):
    """LAP düzeni: halkayı dolanan DNA. Ölçüler çizime giren koordinatlardan (perspektif uygulanmadan önceki hâlinden)
    yeniden ölçülür: yol boyunca adım, eksen çevresinde dönüş ve yönü, zincirlerin kapanışı."""
    LP = r2.lap()
    g, N = LP["geo"], LP["bp"]
    ax = g["axis"]
    rise = [math.dist(ax[i], ax[(i + 1) % N]) for i in range(N)]
    psi = []                                        # baz çiftinin eksen çevresindeki açısı: C1'→C1' yönü, (dış normal, izleyici) düzleminde
    for i in range(N):
        a, b = g["C1'"][0][i], g["C1'"][1][i]
        nx, ny = g["normal"][i]
        psi.append(math.degrees(math.atan2(b[2] - a[2], (b[0] - a[0]) * nx + (b[1] - a[1]) * ny)))
    tw = [((psi[(i + 1) % N] - psi[i] + 180.0) % 360.0) - 180.0 for i in range(N)]
    mean_tw, turns = sum(tw) / N, sum(tw) / 360.0
    want = 360.0 * LP["turns"] / N
    l1 = [math.dist(g["O3'"][0][i], g["P"][0][(i + 1) % N]) for i in range(N)]       # zincir 1: O3'(i) → P(i+1)
    l2 = [math.dist(g["O3'"][1][(i + 1) % N], g["P"][1][i]) for i in range(N)]       # zincir 2: O3'(i+1) → P(i)
    rest = l1[:-1] + l2[:-1]
    rows = [
        ("DNA turu adım", f"{tg['dna_rise_A']:.2f} Å/bp", f"{min(rise):.3f}–{max(rise):.3f} Å (yol boyunca {N} adım)",
         all(abs(v - tg["dna_rise_A"]) < 0.005 for v in rise)),
        ("DNA turu dönüş", f"{tg['dna_twist_deg']:.1f}°/bp, sağ elli", f"ortalama {mean_tw:.3f}° ({min(tw):.2f}–{max(tw):.2f})  → "
         f"{360.0 / mean_tw:.2f} bp/tur · toplam {turns:.3f} tur (sağ elli: {'evet' if mean_tw > 0 else 'HAYIR'})",
         mean_tw > 0 and abs(mean_tw - want) < 0.01 and abs(mean_tw - tg["dna_twist_deg"]) < 0.05
         and all(abs(v - want) < 1.5 for v in tw) and abs(turns - LP["turns"]) < 1e-3),
        ("DNA turu kapanış (hesapta)", "son bağ ötekiler gibi (O3'–P 1.60 Å)", f"kapanış bağları {l1[-1]:.2f} ve {l2[-1]:.2f} Å · öteki "
         f"{len(rest)} bağ {min(rest):.2f}–{max(rest):.2f} Å (kıvrımın içinde kısalır, dışında uzar)",
         all(abs(v - 1.60) < 0.35 for v in l1 + l2) and min(rest) - 0.01 <= min(l1[-1], l2[-1]) and max(l1[-1], l2[-1]) <= max(rest) + 0.01),
    ]
    ok = True
    for name, want_txt, got, good in rows:
        ok &= good
        p(f"  {name:<30} {want_txt:<37} {got}" + ("" if good else "   ← HEDEF DIŞI"))
    band = math.pi * (oc.outer(2) ** 2 - oc.inner(2) ** 2)
    p(f"  DNA turu yol: {r2.LAP_LOBES} loblu dalga, bandın ortası ±{r2.LAP_AMP:.0f} px · {LP['length']:.0f} px = gerçek çevre "
      f"{LP['length'] / LP['s'] / 10:.0f} nm · {N} baz çifti, {LP['turns']} tur · ölçek {LP['s']:.3f} px/Å · kalınlık {LP['thick']:.1f} px "
      f"(bant alanındaki payı %{100 * LP['length'] * LP['thick'] / band:.0f}) · en dar kıvrım {LP['r_curve_min'] / LP['s'] / 10:.1f} nm (şematik)")
    if LP["gap"]:
        p(f"  dikiş: tur {seam.R2_GAP[0]:.0f}°–{seam.R2_GAP[1]:.0f}° arasında açık çizilir ({N - LP['bp_drawn']} baz çifti çizilmez, {LP['bp_drawn']} çizilir): "
          f"bir ucuna R1'den nükleotit zinciri gelir, öteki ucu R3'e uzanır (aşağıda İPLİKLER). Yukarıdaki ölçüler bütün turundur.")
    return ok


def report_r2(p=print):
    import json
    with open(r2.FOLD_FILE, encoding="utf-8") as f:
        doc = json.load(f)
    with open(os.path.join(HERE, "owl_r2_pdb.json"), encoding="utf-8") as f:
        src = json.load(f)["entries"]
    FD = r2.folds()
    tg = doc["targets"]
    ok = True
    p("R2 YAPILAR      kaynak: RCSB Protein Data Bank (deneysel koordinatlar, CC0) · DNA parçası OWL_SPEC §8 ölçüleriyle kuruldu")
    p("  öğe      PDB    kaynak                                  boyut Å (en × boy × derinlik)   kalıntı  nükleotit   atom   ligand")
    for k in doc["order"]:
        d = doc["folds"][k]
        if d["kind"] == "small":
            continue
        e = src.get(d["pdb"] or "", {})
        if k == "DNA":
            how = "ölçüden kuruldu (kalıp: 1BNA)"
        else:
            meth = {"X-RAY DIFFRACTION": "X-ışını", "ELECTRON MICROSCOPY": "kriyo-EM", "SOLUTION NMR": "NMR"}.get(
                (e.get("methods") or ["?"])[0], "?")
            c = e.get("citation") or {}
            how = f"{meth} {e.get('resolution_angstrom')} Å · {c.get('journal') or 'yayımlanmamış'} {c.get('year') or ''}".strip()
            ok &= bool(e)                           # her yapının kaynak kaydı olmalı
        tp = d.get("trace_part") or "b" * len(d["trace"])
        nucleic = [t in "PQ" or (d["kind"] == "dna" and t == "b") for t in tp]
        n_res = sum(len(s_) // 3 for s_, na in zip(d["trace"], nucleic) if not na)
        n_nt = sum(len(s_) // 6 for s_, na in zip(d["trace"], nucleic) if na)
        lig = ", ".join(g["name"] for g in d["lig"]) or "–"
        p(f"  {k:<8} {d['pdb'] or '–':<6} {how[:38]:<39} {d['ext'][0]:6.1f} × {d['ext'][1]:5.1f} × {d['ext'][2]:5.1f}"
          f"          {n_res:>4}       {n_nt:>4}  {len(d['atoms']['el']):>5}   {lig}")
        ok &= len(d["atoms"]["el"]) == sum(d["blobs"]["n"]) and len(d["blobs"]["part"]) == len(d["blobs"]["n"])
        ok &= all(c in r2.PART[k] for c in set(d["blobs"]["part"]) | set(tp))       # her sınıf harfinin rengi var

    M = {k: doc["folds"][k]["measured"] for k in doc["order"]}
    rows = []                                       # (ad, hedef metni, ölçülen metni, iyi mi)
    # α-sarmal: şartnamedeki ölçüler gerçek sarmallarda (Fos, Jun ve ubikitinin sarmalı)
    hz = [("Fos", M["FOSJUN"]["helix_rise_A"]["fos"], M["FOSJUN"]["helix_turn_deg"]["fos"]),
          ("Jun", M["FOSJUN"]["helix_rise_A"]["jun"], M["FOSJUN"]["helix_turn_deg"]["jun"]),
          ("ubikitin", M["UBQ"]["helix_rise_A"], M["UBQ"]["helix_turn_deg"])]
    rows.append(("alfa sarmal adım", f"{tg['helix_rise_A']:.2f} Å/kalıntı", " · ".join(f"{n} {r:.2f} Å" for n, r, _t in hz),
                 all(abs(r - tg["helix_rise_A"]) < 0.06 for _n, r, _t in hz)))
    rows.append(("alfa sarmal dönüş", f"{tg['helix_turn_deg']:.0f}°/kalıntı", " · ".join(f"{n} {t:.1f}° ({360.0 / t:.2f} kalıntı/tur)" for n, _r, t in hz),
                 all(abs(t - tg["helix_turn_deg"]) < 2.5 for _n, _r, t in hz)))
    D = M["DNA"]
    for n_seg, seg in enumerate(FD["DNA"]["trace"]):
        rise, turn, rad = _helix_from_points(seg[0::2])     # iz: P, C4', P, C4' …
        rows.append((f"B-DNA adım (zincir {n_seg + 1})", f"{tg['dna_rise_A']:.2f} Å/bp", f"{min(rise):.3f}–{max(rise):.3f} Å",
                     all(abs(v - tg["dna_rise_A"]) < 0.005 for v in rise)))
        tw = sum(turn) / len(turn)
        rows.append((f"B-DNA dönüş (zincir {n_seg + 1})", f"{tg['dna_twist_deg']:.1f}°/bp", f"ortalama {tw:.2f}° ({min(turn):.1f}–{max(turn):.1f})  → "
                     f"{360.0 / tw:.2f} bp/tur, sarmal adımı {360.0 / tw * sum(rise) / len(rise):.1f} Å",
                     abs(tw - tg["dna_twist_deg"]) < 0.05 and all(abs(v - tg["dna_twist_deg"]) < 0.6 for v in turn)))
    rows.append(("B-DNA çap", "20 Å", f"{D['diameter_A']:.1f} Å (en dış atomlar; P yarıçapı {D['p_radius_A']:.2f} Å)",
                 18.0 <= D["diameter_A"] <= 23.0))
    rows.append(("B-DNA oluklar", "küçük < büyük", f"eksen boyunca {D['groove_axial_A'][0]:.1f} Å ve {D['groove_axial_A'][1]:.1f} Å "
                 f"(iki omurga aynı yükseklikte {D['backbone_offset_deg']:.0f}° ayrık)", D["groove_axial_A"][0] < D["groove_axial_A"][1]))
    rows.append(("  omurga ve baz çifti", "O3'–P 1.60 Å · N1···N3 ≈ 2.9 Å", f"O3'–P {D['o3_p_link_A'][0]:.2f}–{D['o3_p_link_A'][1]:.2f} Å · "
                 f"N1···N3 {D['wc_n1_n3_A'][0]:.2f}–{D['wc_n1_n3_A'][2]:.2f} Å",
                 abs(D["o3_p_link_A"][1] - 1.60) < 0.2 and 2.6 <= D["wc_n1_n3_A"][0] and D["wc_n1_n3_A"][2] <= 3.1))
    H = M["HIS"]
    rows.append(("histon oktameri", "sekiz zincir: dört türden ikişer", f"{H['chains']} zincir, {H['residues']} kalıntı · "
                 + ", ".join(f"{t} {'+'.join(c)}" for t, c in H["types"].items()), H["chains"] == 8 and len(H["types"]) == 4))
    rows.append(("  iki katlı bakışım", "180° · eksen DNA'nın ortasından", f"{H['twofold_deg']:.1f}° · DNA'nın sardığı eksene {H['dyad_to_dna_axis_deg']:.1f}° · "
                 f"DNA'nın orta fosfatlarına {H['dyad_to_dna_centre_A']:.1f} Å", abs(H["twofold_deg"] - 180.0) < 0.5
                 and abs(H["dyad_to_dna_axis_deg"] - 90.0) < 3.0 and H["dyad_to_dna_centre_A"] < 8.0
                 and all(abs(v["rotation_deg"] - 180.0) < 2.0 for v in H["symmetry"].values())))
    A = doc["folds"]["ACTIN"]
    atp = [g for g in FD["ACTIN"]["lig"] if g["name"] == "ATP"][0]["atoms"]
    cx, cy = sum(a[1] for a in atp) / len(atp), sum(a[2] for a in atp) / len(atp)
    quad = {k: (v[0] > 0, v[1] > 0) for k, v in A["measured"]["subdomain_xy"].items()}
    rows.append(("G-aktin boyut", "55 × 55 × 35 Å", f"{A['ext'][0]:.0f} × {A['ext'][1]:.0f} × {A['ext'][2]:.0f} Å (ağır atomların kutusu)",
                 all(abs(a / b - 1.0) < 0.20 for a, b in zip(A["ext"], (55.0, 55.0, 35.0)))))
    rows.append(("G-aktin alt alanlar", "dört; yarıkta ATP", f"{len(set(quad.values()))} çeyrekte dört alt alan · ATP merkezden "
                 f"({cx:+.1f}, {cy:+.1f}) Å, {len(atp)} atom", len(set(quad.values())) == 4 and abs(cx) < 10.0 and abs(cy) < 10.0))
    C = M["PCNA"]
    rows.append(("PCNA halkası", "üç zincir, 120°; delikten DNA geçer", f"{C['chains']} zincir · A→C dönmesi {C['threefold_deg']:.1f}° (eksen boyunca {C['threefold_rise_A']:.2f} Å) · "
                 f"delik {C['hole_diameter_A']:.1f} Å (B-DNA {D['diameter_A']:.1f} Å) · dış çap {C['outer_diameter_A']:.0f} Å",
                 C["chains"] == 3 and abs(C["threefold_deg"] - 120.0) < 1.0 and C["threefold_rise_A"] < 1.0
                 and C["hole_diameter_A"] > D["diameter_A"]))
    F = M["FOSJUN"]
    rows.append(("lösin fermuarı", "iki sarmal ~10 Å ayrık; DNA düz", f"{F['fos_residues'][2]} + {F['jun_residues'][2]} kalıntı · eksenler {F['zipper_axis_distance_A']:.1f} Å ayrık · "
                 f"DNA {F['base_pairs']} baz çifti, bükülme {F['dna_bend_deg']:.0f}°", 8.0 <= F["zipper_axis_distance_A"] <= 11.0
                 and F["base_pairs"] >= 18 and F["dna_bend_deg"] < 20.0))
    rows.append(("  bazlara değen kalıntılar", "her iki zincirden", f"Fos {', '.join(map(str, F['base_contacts']['fos']))} · Jun {', '.join(map(str, F['base_contacts']['jun']))}",
                 len(F["base_contacts"]["fos"]) >= 3 and len(F["base_contacts"]["jun"]) >= 3))
    T = M["TBP"]
    rows.append(("TBP", "β-tabakadan eyer; DNA'yı büker", f"{T['residues'][2]} kalıntı, {T['strands']} β-şerit · DNA {T['base_pairs']} baz çifti, iki ucu arasında {T['dna_bend_deg']:.0f}° · "
                 f"bazlara değen {T['residues_on_bases']} kalıntı", T["strands"] >= 8 and T["dna_bend_deg"] > 45.0 and T["base_pairs"] == 16))
    N = M["TRNA"]
    rows.append(("tRNA", "76 nükleotit, L biçimi, 3' ucu CCA", f"{N['nucleotides']} nükleotit ({N['modified']} değiştirilmiş) · antikodon {'-'.join(N['anticodon'])} · "
                 f"3' ucu {''.join(N['acceptor_end'])} · kollar {N['arm_angle_deg']:.0f}° · antikodon–alıcı uç {N['anticodon_to_acceptor_A']:.0f} Å",
                 N["nucleotides"] == 76 and N["acceptor_end"] == ["C", "C", "A"] and 60.0 <= N["arm_angle_deg"] <= 100.0
                 and N["anticodon"][1:] == ["A", "A"]))
    U = M["UBQ"]
    rows.append(("ubikitin", "76 kalıntı, C ucu Gly–Gly, 7 lizin", f"{U['residues']} kalıntı · C ucu {'–'.join(U['c_terminus'])} · lizinler {', '.join(map(str, U['lysines']))} · "
                 f"{U['strands']} β-şerit", U["residues"] == 76 and U["c_terminus"] == ["GLY", "GLY"] and len(U["lysines"]) == 7))
    R = M["RAN"]
    rows.append(("Ran + importin-β", "GTP benzeri + Mg²⁺ Ran'da", f"Ran {R['ran_residues'][2]} kalıntı, importin-β {R['importin_residues'][2]} kalıntı ({R['importin_helices']} sarmal) · "
                 f"{R['nucleotide']} {R['nucleotide_atoms']} atom, Mg {R['mg']} · Ran'a değen {R['importin_residues_touching_ran']} kalıntı",
                 R["nucleotide_atoms"] == 32 and R["mg"] == 1 and R["importin_residues_touching_ran"] >= 10))
    p("  ölçü                           hedef (OWL_SPEC §8 / ders kitabı)     ölçülen")
    for name, want, got, good in rows:
        ok &= good
        p(f"  {name:<30} {want:<37} {got}" + ("" if good else "   ← HEDEF DIŞI"))
    p("  DNA burada dosyadaki koordinatlardan yeniden ölçülür; öteki satırlar üreticinin (owl_fold_make.py) ölçüleridir")
    ok &= _report_lap(p, tg)

    info = {}
    r2.build(info=info)
    L = r2.layout()
    p(f"R2 YERLEŞİM     öğe  açı    merkez r   ölçek px/Å   boy px   bandın %'si   en dar boşluk (kenar, yazı, DNA)")
    by_span = []
    for it in info["items"]:
        px = FD[it["key"]]["size_A"] * it["s"]
        ok &= it["slack"] > -0.5
        if it["tier"] == "main":
            by_span.append((FD[it["key"]]["size_A"], px))
        p(f"                  {it['key']:<8} {it['a']:5.0f}°   {it['rc']:6.1f}     {it['s']:6.2f}      {px:6.1f}     %{100 * px / oc.width(2):4.1f}"
          f"        {it['slack']:5.1f} px" + ("   (sönük)" if it["tier"] == "dim" else "")
          + ("" if it["slack"] > -0.5 else "   ← TAŞIYOR"))
    by_span.sort()
    mono = all(b2[1] >= b1[1] - 1e-6 for b1, b2 in zip(by_span, by_span[1:]))
    ok &= mono
    p(f"  ön plandaki {len(by_span)} öğede boy sırası korunuyor: {'evet' if mono else 'HAYIR'}"
      f" · en küçük {min(px for _s, px in by_span):.0f} px, en büyük {max(px for _s, px in by_span):.0f} px"
      f" (bandın %{100 * oc.DRAW_FLOOR:.0f}–{100 * oc.DRAW_CEIL:.0f}'i = {oc.width(2) * oc.DRAW_FLOOR:.0f}–{oc.width(2) * oc.DRAW_CEIL:.0f} px)")
    t = info["tiers"]
    n_free = L["sec_keys"].get("Ca", 0) + L["amb_keys"].get("Ca", 0)
    n_label = len(info["items"]) + 1
    LIM = lim()
    n_amb = drawn_amb(2, info["n_amb"], len(L["crowd"]))
    p(f"R2 BÜTÇE        etiketli {n_label} ({len(info['items'])} öğe + DNA turu) (hedef 8–10) · orta plan {info['n_sec']} "
      f"(hedef 30–50) · arka plan {n_amb} ({LIM['t_amb']})")
    p("  orta plan: " + ", ".join(f"{k} {v}" for k, v in sorted(L["sec_keys"].items())))
    got = [L["sec_keys"].get(k, 0) for k, _w in r2.SEC_SHARE]
    p("  küçük kopyalar (seçilen pay; ölçüm değil → yerleşen/istenen): " + " · ".join(
        f"{k} {w:g} → {L['sec_keys'].get(k, 0)}/{info['sec_want'][k]}" for k, w in r2.SEC_SHARE)
      + f"  ({info['sec_shrunk']} kopya yer bulmak için küçüldü)")
    share_ok = all(a >= b for a, b in zip(got, got[1:])) and got[0] > got[1]
    if not share_ok:
        p("  ← kopya sayıları seçilen sırayı izlemiyor")
    if info["forced"]:
        p(f"  yer bulamayıp kendi öğesinin üstüne yazılan etiket: {', '.join(info['forced'])}")
    p(f"  arka plan: odak dışı protein {ostyle.DRAWN.get((2, 'adsiz'), len(L['crowd']))} (yerleşimde {len(L['crowd'])}) · küçük protein {sum(1 for i in L['items'] if i['tier'] == 'amb')}"
      f" · küçük molekül {len(L['small'])} · iyon {len(L['ions'])}")
    p(f"  öğe sayısı: ön plan {t['main'] + t['dim']} nokta · orta plan {t['sec']} nokta · arka plan {t['amb']} · "
      f"yumuşak leke {t['blob']} · pus {t['haze']} · toplam {info['dots']} ({LIM['t_dots']})")
    p(f"  Ca²⁺: {n_free} serbest iyon · ATP: serbest {L['sec_keys'].get('ATP', 0) + L['amb_keys'].get('ATP', 0)}, aktinde bağlı · "
      f"GTP benzeri: Ran'da bağlı · küçük etiketler: {', '.join(info['tags']) or 'yok'}")
    budget = (LIM["dots"][0] <= info["dots"] <= LIM["dots"][1] and 8 <= n_label <= 10 and 30 <= info["n_sec"] <= 50
              and LIM["amb"][0] <= n_amb <= LIM["amb"][1] and n_free > 0 and len(set(L["sec_keys"])) >= 4 and share_ok)
    ok &= budget
    if not budget:
        p("  ← BÜTÇE DIŞI")
    return ok, info


# -------------------------------------------------------------------- doluluk
def report_r3(p=print):
    """R3: makinelerin ve kromatin lifinin ölçüleri, yerleşim, boy sırası, bütçe."""
    ok = True
    MC = r3.machines()
    doc = MC["doc"]["machines"]
    M = {k: v["measured"] for k, v in doc.items()}
    p("R3 KAYNAK       owl_machines.json (owl_mach_make.py üretir; RCSB PDB, kayıtlar owl_r3_pdb.json): "
      + ", ".join(f"{k} {v['pdb']}" for k, v in doc.items()))
    p("  hacim öğeleri (düzey aralığı Å → öğe): " + " · ".join(
        f"{k} " + "/".join(str(lv["n"]) for lv in v["lod"]) for k, v in doc.items()))
    n, big, small, rp, md, bf = M["NUC"], M["R60"], M["R40"], M["REPL"], M["MED"], M["BAF"]
    rna60 = sorted(big["rna_chains_nt"].values())
    rows = [
        ("nükleozom DNA'sı", "146–147 baz çifti, sol elli süper sarmal",
         f"{n['base_pairs']} baz çifti · {'sol' if n['left_handed'] else 'sağ'} elli · yarıçap {n['superhelix_radius_A'][0]:.1f} Å · adım "
         f"{n['superhelix_pitch_A']:.1f} Å", n["base_pairs"] in (146, 147) and n["left_handed"] and 38.0 <= n["superhelix_radius_A"][0] <= 46.0),
        ("nükleozom · sarım", "~1.65 tur (eğri kısım: ortadaki 129 bp)",
         f"ortadaki 129 baz çiftinde {n['turns_central_129bp']:.2f} tur · düz uçlarla birlikte eksenin çevresinde {n['superhelix_turns']:.2f} tur",
         1.55 <= n["turns_central_129bp"] <= 1.75),
        ("nükleozom · disk", "çap ~11 nm, kalınlık ~5.5–6 nm",
         f"{n['disc_diameter_A'] / 10:.1f} × {n['disc_height_A'] / 10:.1f} nm (en dıştaki fosfatlar)",
         100.0 <= n["disc_diameter_A"] <= 120.0 and 50.0 <= n["disc_height_A"] <= 70.0),
        ("ribozom · büyük alt birim", "üç rRNA (28S, 5.8S, 5S ~120 nt)",
         " × ".join(f"{v / 10:.1f}" for v in doc["R60"]["ext"]) + f" nm · {big['chains']} zincir · rRNA'lar {', '.join(str(v) for v in rna60)} nt (yapıda görülen) · "
         f"{big['protein_residues']} kalıntı", len(rna60) == 3 and 115 <= rna60[0] <= 125 and 150 <= rna60[1] <= 165 and rna60[2] > 3000),
        ("ribozom · küçük alt birim", "tek rRNA (18S)",
         " × ".join(f"{v / 10:.1f}" for v in doc["R40"]["ext"]) + f" nm · {small['chains']} zincir · rRNA {', '.join(str(v) for v in small['rna_chains_nt'].values())} nt · "
         f"{small['protein_residues']} kalıntı", len(small["rna_chains_nt"]) == 1 and 1500 <= list(small["rna_chains_nt"].values())[0] <= 1900),
        ("  iki alt birim ayrı", "80S'te merkezleri ~12 nm ayrık", f"6Y0G'de {big['subunit_centre_distance_A'] / 10:.1f} nm; burada iki ayrı parçacık olarak çizilir",
         90.0 <= big["subunit_centre_distance_A"] <= 150.0),
        ("proteazom (26S)", "~45 nm, çekirdek + iki başlık", " × ".join(f"{v / 10:.1f}" for v in doc["PROT"]["ext"]) + f" nm · {M['PROT']['chains']} zincir",
         400.0 <= doc["PROT"]["ext"][0] <= 480.0 and M["PROT"]["chains"] == 64),
        ("replizom", "DNA, MCM halkasının içinden geçer",
         " × ".join(f"{v / 10:.1f}" for v in doc["REPL"]["ext"]) + f" nm · {rp['chains']} zincir · DNA ekseni halka ekseninden {rp['dna_to_ring_axis_A']:.1f} Å "
         f"(halkanın ortalama yarıçapı {rp['mcm_ring_radius_A']:.0f} Å) · öncü {rp['dna_nt']['leading']} nt, gecikmeli {rp['dna_nt']['lagging']} nt",
         rp["dna_to_ring_axis_A"] < 0.5 * rp["mcm_ring_radius_A"] and all(rp["class_residues"][k] > 0 for k in "mceatd")),
        ("Mediator + Pol II", "Mediator, Pol II, genel etmenler, TFIIH, DNA",
         " × ".join(f"{v / 10:.1f}" for v in doc["MED"]["ext"]) + f" nm · {md['chains']} zincir · kalıntı: Mediator {md['class_residues']['k']}, Pol II "
         f"{md['class_residues']['p']}, genel etmenler {md['class_residues']['g']}, TFIIH {md['class_residues']['x']} · DNA {md['class_residues']['d']} nt",
         md["unclassified"] == 0 and all(md["class_residues"][k] > 0 for k in "pkgxd") and md["mediator_above_dna_A"] > 0.0),
        ("BAF + nükleozom", "histon oktameri, DNA, aktin modülü",
         " × ".join(f"{v / 10:.1f}" for v in doc["BAF"]["ext"]) + f" nm · {bf['chains']} zincir · histon {bf['class_residues']['h']} kalıntı, DNA {bf['base_pairs']} baz çifti, "
         f"aktin modülü {bf['class_residues']['f']} kalıntı · görünüm: {bf['view']}",
         650 <= bf["class_residues"]["h"] <= 800 and bf["base_pairs"] >= 100 and bf["class_residues"]["f"] > 0),
    ]
    p("  ölçü                           hedef (ders kitabı)                    ölçülen (yapıdan; üretici owl_mach_make.py)")
    for name, want, got, good in rows:
        ok &= good
        p(f"  {name:<30} {want:<38} {got}" + ("" if good else "   ← HEDEF DIŞI"))

    info = {}
    r3.build(info=info)
    L = r3.layout()
    FB = info["fiber"]
    lb = FB["link_bp"]
    closed = FB["n_p"][0] == FB["n_p"][1] == FB["bp_total"]
    pp_ok = all(4.3 <= lo and hi <= 8.6 for lo, hi in FB["pp"])
    turn_ok = 9.3 <= FB["bp_turn"][0] and FB["bp_turn"][1] <= 11.8
    link_ok = 40.0 <= sum(lb) / len(lb) <= 65.0
    ok &= closed and pp_ok and turn_ok and link_ok
    p(f"R3 LİF          {FB['n_nuc']} nükleozom + 1 RNA polimeraz II · yol {FB['length']:.0f} px = {FB['length'] / FB['s'] / 10:.0f} nm gerçek çevre · "
      f"ölçek {FB['s']:.2f} px/Å · disk {FB['disc_px']:.0f} px (bandın %{100 * FB['disc_px'] / oc.width(3):.0f}'i)")
    p(f"  DNA: toplam {FB['bp_total']} baz çifti, iki zincirde {FB['n_p'][0]} + {FB['n_p'][1]} fosfat: kapalı halka: {'evet' if closed else 'HAYIR'}")
    HR = FB.get("hero")
    if HR:                                                  # öne çıkan nükleozom: bandın içinde, komşu öğelere değmeden, ayrıntısı çizilmiş
        hero_ok = HR["inner"] >= 4.0 and HR["outer"] >= 4.0 and HR["clear"] >= 4.0 and HR["dots"] > 800
        ok &= hero_ok
        p(f"  öne çıkan nükleozom: {HR['deg']:.0f}°'de, öbürlerinin {HR['scale']:.2f} katı ({HR['px_per_A']:.2f} px/Å; disk {HR['disc_px']:.0f} px), iki komşusu {HR['near_scale']:.2f} katı · "
          f"{HR['residues']} amino asit (sekiz histon: " + ", ".join(f"{k} {'+'.join(str(v) for v in n)}" for k, n in HR["types"].items()) + f") ve {HR['bp']} baz çifti · {HR['dots']} nokta · "
          f"bandın iç sınırına {HR['inner']:.0f} px, dış sınırına {HR['outer']:.0f} px, en yakın öğeye ({HR['clear_key']}) {HR['clear']:.0f} px"
          + ("" if hero_ok else "   ← HATA"))
    p(f"  bağlayıcı DNA: {min(lb)}–{max(lb)} baz çifti (ortalama {sum(lb) / len(lb):.1f}; hedef ~50) · polimerazın durduğu aralık {FB['link_bp_pol']} baz çifti"
      + ("" if link_ok else "   ← HEDEF DIŞI"))
    p(f"  bağlayıcılarda tur başına {FB['bp_turn'][0]:.2f}–{FB['bp_turn'][1]:.2f} baz çifti (hedef {r3.BP_TURN} ± 1.2: uçlar gerçek fosfatlara bağlanır)"
      + ("" if turn_ok else "   ← HEDEF DIŞI"))
    p(f"  komşu fosfat uzaklığı bütün halka boyunca: zincir 1 {FB['pp'][0][0]:.2f}–{FB['pp'][0][1]:.2f} Å · zincir 2 {FB['pp'][1][0]:.2f}–{FB['pp'][1][1]:.2f} Å "
      f"(3AFA'nın kendi içinde 5.5–7.7 Å; hedef 4.3–8.6)" + ("" if pp_ok else "   ← KOPUK"))

    if FB.get("seam"):
        p(f"  dikiş: lif {FB['seam']['deg'][0]:.0f}°–{FB['seam']['deg'][1]:.0f}° arasında açık çizilir ({FB['seam']['hidden']} nükleozom çizilmez): bir ucuna "
          f"R2'den çift sarmal gelir, öteki ucu küçülen nükleozomlarla R4'e gider (aşağıda İPLİKLER). Yukarıdaki sayılar bütün halkanındır.")
    p("R3 YERLEŞİM     öğe     açı    merkez r   ölçek px/Å   boy px   bandın %'si   en dar boşluk (kenar, yazı, lif)")
    by_span = []
    for it in info["items"]:
        px = doc[it["key"]]["size_A"] * it["s"]
        ok &= it["slack"] > -0.5
        if it["tier"] == "main":
            by_span.append((doc[it["key"]]["size_A"], px))
        p(f"                  {it['key']:<6} {it['a']:5.0f}°   {it['rc']:6.1f}     {it['s']:6.3f}      {px:6.1f}     %{100 * px / oc.width(3):4.1f}"
          f"        {it['slack']:5.1f} px" + ("   (sönük)" if it["tier"] == "dim" else "") + ("" if it["slack"] > -0.5 else "   ← TAŞIYOR"))
    by_span.sort()
    mono = all(b2[1] >= b1[1] - 1e-6 for b1, b2 in zip(by_span, by_span[1:]))
    ok &= mono
    p(f"  ön plandaki {len(by_span)} öğede boy sırası korunuyor: {'evet' if mono else 'HAYIR'}"
      f" · en küçük {min(px for _s, px in by_span):.0f} px, en büyük {max(px for _s, px in by_span):.0f} px"
      f" (bandın %{100 * oc.DRAW_FLOOR:.0f}–{100 * oc.DRAW_CEIL:.0f}'i = {oc.width(3) * oc.DRAW_FLOOR:.0f}–{oc.width(3) * oc.DRAW_CEIL:.0f} px)")
    t = info["tiers"]
    n_label = len(info["items"]) + 1
    LIM = lim()
    n_amb = drawn_amb(3, info["n_amb"], len(L["crowd"]))
    p(f"R3 BÜTÇE        etiketli {n_label} ({len(info['items'])} öğe + kromatin lifi) (hedef 8–10) · orta plan {info['n_sec']} (hedef 30–50) · "
      f"arka plan {n_amb} ({LIM['t_amb']})")
    got = [info["sec_keys"].get(k, 0) for k, _w in r3.SEC_SHARE]
    p("  küçük kopyalar (seçilen pay; ölçüm değil → yerleşen/istenen): " + " · ".join(
        f"{k} {w:g} → {info['sec_keys'].get(k, 0)}/{info['sec_want'][k]}" for k, w in r3.SEC_SHARE)
      + f"  ({info['sec_shrunk']} kopya yer bulmak için küçüldü)")
    share_ok = all(x >= y for x, y in zip(got, got[1:])) and got[0] > got[-1]
    if not share_ok:
        p("  ← kopya sayıları seçilen sırayı izlemiyor")
    if info["forced"]:
        p(f"  yer bulamayıp kendi öğesinin üstüne yazılan etiket: {', '.join(info['forced'])}")
    p(f"  arka plan: odak dışı leke {ostyle.DRAWN.get((3, 'adsiz'), len(L['crowd']))} (yerleşimde {len(L['crowd'])}) · R2'nin proteinleri {sum(1 for i in L['items'] if i['tier'] == 'amb')} ("
      + ", ".join(f"{k} {v}" for k, v in sorted(info["amb_keys"].items())) + ")")
    p(f"  öğe sayısı: kromatin lifi {t['lap']} nokta · ön plan {t['main'] + t['dim']} · orta plan {t['sec']} · arka plan {t['amb']} · "
      f"yumuşak leke {t['blob']} · pus {t['haze']} · toplam {info['dots']} ({LIM['t_dots']})")
    p("  öğe başına (nokta + leke): " + " · ".join(f"{k} {v}" for k, v in info["per_item"].items()))
    budget = (LIM["dots"][0] <= info["dots"] <= LIM["dots"][1] and 8 <= n_label <= 10 and 30 <= info["n_sec"] <= 50
              and LIM["amb"][0] <= n_amb <= LIM["amb"][1] and len(set(info["sec_keys"])) >= 4 and share_ok)
    ok &= budget
    if not budget:
        p("  ← BÜTÇE DIŞI")
    return ok, info


# -------------------------------------------------------------------------- R4
R4_PLACE = {"nuc": "zarın içinde", "cyt": "zarın dışında", "env": "zarda"}
R4_ALLOWED = {"nuc": ("çekirdekte", "ikisinde"), "cyt": ("çekirdek dışında", "ikisinde"), "env": ("zarda",)}


def report_r4(p=print):
    """R4: yapıdan gelen parçaların ölçüleri, ölçülerin kaynak dosyasıyla birliği, zarın yolu, ölçek, zarın iki yanı, bütçe."""
    ok = True
    doc = r4.parts()["doc"]["parts"]
    M = {k: v["measured"] for k, v in doc.items()}
    p("R4 KAYNAK       owl_r4_parts.json (owl_r4_make.py üretir; RCSB PDB, kayıtlar owl_r4_pdb.json): "
      + ", ".join(f"{k} {v['pdb']}" for k, v in doc.items()))
    p("  hacim öğeleri (düzey aralığı Å → öğe): " + " · ".join(
        f"{k} " + "/".join(str(lv["n"]) for lv in v["lod"]) for k, v in doc.items() if "lod" in v))
    npc, rb, mt, ac = M["NPC"], M["RIBO"], M["MT"], M["ACTF"]
    yy = (npc["cytoplasmic_ring_y_A"][2] - npc["nucleoplasmic_ring_y_A"][0]) / 10.0
    rows = [
        ("por · simetri", "sekiz katlı", f"{npc['spokes']} kol × {npc['chains_per_spoke']} zincir · modelde {npc['mass_modelled_MDa']:.1f} MDa "
         f"(modelde olmayanlar: {npc['not_in_model']})", npc["spokes"] == 8),
        ("por · kanal", "çap ~57 nm (hücre içinde)", f"{npc['channel_diameter_A'] / 10:.1f} nm (7R5J'de eksene en yakın kalıntılar)",
         480.0 <= npc["channel_diameter_A"] <= 620.0),
        ("por · zardaki ağız", "zardan zara ~105 nm", f"zara gömülü tutunma noktaları eksenden {npc['membrane_anchor_rho_A'][0] / 10:.1f}–"
         f"{npc['membrane_anchor_rho_A'][2] / 10:.1f} nm · çizilen ağız yarıçapı {r4.PORE_HOLE_NM} nm",
         480.0 <= npc["membrane_anchor_rho_A"][2] <= 580.0 and abs(r4.PORE_HOLE_NM - npc["membrane_anchor_rho_A"][2] / 10.0) < 6.0),
        ("por · yükseklik", "~66 nm (iki dış halkanın dış yüzleri)", f"{yy:.1f} nm · bütün model {npc['height_A'] / 10:.1f} nm (sitoplazma yüzündeki uzantılarla)",
         60.0 <= yy <= 72.0),
        ("ribozom (80S)", "25–30 nm", " × ".join(f"{v / 10:.1f}" for v in doc["RIBO"]["ext"]) + f" nm · {rb['protein_residues']} kalıntı + "
         f"{rb['nucleotides']} nt · iki alt birimin merkezleri {rb['subunit_centre_distance_A'] / 10:.1f} nm ayrık", 250.0 <= doc["RIBO"]["size_A"] <= 330.0),
        ("mikrotübül", "13 protofilament, dış çap ~25 nm, dimer 8 nm", f"{mt['protofilaments_built']} protofilament (açıdan {mt['protofilaments_from_angle']:.2f}) · "
         f"dış çap {mt['outer_diameter_A'] / 10:.1f} nm · dimer {mt['dimer_repeat_A'] / 10:.2f} nm",
         mt["protofilaments_built"] == 13 and 230.0 <= mt["outer_diameter_A"] <= 285.0 and 79.0 <= mt["dimer_repeat_A"] <= 84.0),
        ("aktin lifi", "çap 7–9 nm, protomer başına 2.76 nm", f"çap {ac['diameter_A'] / 10:.1f} nm · protomer başına {ac['rise_per_protomer_A'] / 10:.2f} nm ve "
         f"{ac['rotation_per_protomer_deg']:.1f}°", 70.0 <= ac["diameter_A"] <= 90.0 and 27.0 <= ac["rise_per_protomer_A"] <= 28.2),
        ("ATP sentaz", "~20–22 nm, zara gömülü halka + F1 başı", " × ".join(f"{v / 10:.1f}" for v in doc["ATPS"]["ext"]) + f" nm · c halkası "
         f"{M['ATPS']['c_ring_subunits']} alt birim", 190.0 <= M["ATPS"]["height_A"] <= 250.0),
        ("klatrin kafesi", "D6 fıçı, 36 triskelion, ~70–80 nm", f"dış çap {M['CCV']['cage_outer_diameter_A'] / 10:.1f} nm · {M['CCV']['triskelia']} triskelion · "
         f"içindeki kesecik (şematik) yarıçap {M['CCV']['vesicle_radius_A'] / 10:.1f} nm", M["CCV"]["triskelia"] == 36 and 650.0 <= M["CCV"]["cage_outer_diameter_A"] <= 850.0),
        ("şaperonin TRiC", "~16 nm, iki halka × 8", f"{doc['TRIC']['size_A'] / 10:.1f} nm · {M['TRIC']['subunits']} alt birim",
         M["TRIC"]["subunits"] == 16 and 150.0 <= doc["TRIC"]["size_A"] <= 180.0),
        ("IP3 reseptörü", "tetramer, ~23 nm", f"{M['IP3R']['width_A'] / 10:.1f} × {M['IP3R']['height_A'] / 10:.1f} nm · dönme {M['IP3R']['symmetry_rotation_deg']:.0f}°",
         abs(M["IP3R"]["symmetry_rotation_deg"] - 90.0) < 1.0 and 200.0 <= M["IP3R"]["width_A"] <= 260.0),
    ]
    p("  ölçü                           hedef (kaynak: owl_r4_sources.json)     ölçülen (yapıdan; üretici owl_r4_make.py)")
    for name, want, got, good in rows:
        ok &= good
        p(f"  {name:<30} {want:<38} {got}" + ("" if good else "   ← HEDEF DIŞI"))

    with open(os.path.join(HERE, "owl_r4_sources.json"), encoding="utf-8") as f:
        SRC = json.load(f)
    kinds = collections.Counter(m["kind"] for m in SRC["measures"])
    differ = []
    for m in SRC["measures"]:
        if m.get("constant"):
            have = getattr(r4, m["constant"], None)
            have = list(have) if isinstance(have, (tuple, list)) else have
            if have != m["value"]:
                differ.append(f"{m['constant']} (kod {have}, dosya {m['value']})")
    ok &= not differ
    p(f"R4 ÖLÇÜLER      owl_r4_sources.json: {len(SRC['measures'])} ölçü · " + " · ".join(f"{k} {v}" for k, v in sorted(kinds.items()))
      + f" · koddaki değerlerle aynı: {'evet' if not differ else 'HAYIR: ' + '; '.join(differ)}")
    v_um3 = 4.0 / 3.0 * math.pi * (r4.NUC_RADIUS_NM / 1000.0) ** 3
    a_um2 = 4.0 * math.pi * (r4.NUC_RADIUS_NM / 1000.0) ** 2
    der_ok = abs(v_um3 - SRC["derived"]["nucleus_volume_um3"]) < 2.0 and abs(1000.0 / math.sqrt(SRC["derived"]["pores_per_nucleus"] / a_um2) - r4.PORE_PITCH_NM) < 2.0
    ok &= der_ok
    p(f"  türetilenler: yarıçap {r4.NUC_RADIUS_NM / 1000:.2f} µm → hacim {v_um3:.0f} µm³ (kaynak {SRC['derived']['nucleus_volume_um3']}) · yüzey {a_um2:.0f} µm² · "
      f"{SRC['derived']['pores_per_nucleus']} por → {SRC['derived']['pores_per_nucleus'] / a_um2:.1f} por/µm² → komşu por aralığı "
      f"{1000.0 / math.sqrt(SRC['derived']['pores_per_nucleus'] / a_um2):.0f} nm (kod {r4.PORE_PITCH_NM:.0f})" + ("" if der_ok else "   ← TUTMUYOR"))

    info = {}
    r4.build(info=info)
    E = r4.env()
    far = r4.rad_px(2.0 * r4.NUC_RADIUS_NM - r4.NEAR_NM)
    path_ok = abs(r4.env_d(0.0) - r4.NEAR_NM) < 1e-6 and oc.inner(4) < info["near_r"] < oc.outer(4) and 60.0 < info["psi_cross"] < 120.0
    ok &= path_ok
    p(f"R4 ZAR          çekirdek yarıçapı {r4.NUC_RADIUS_NM / 1000:.2f} µm, karbon zara {r4.NEAR_NM:.0f} nm · en yakın yer {r4.NEAR_DEG:.0f}°'de r = {info['near_r']:.1f} px "
      f"(bandın %{100 * (info['near_r'] - oc.inner(4)) / oc.width(4):.0f}'i) · zar bandı ±{info['psi_cross']:.1f}°'de terk eder · karşı yakası r = {far:.0f} px (R5'te)"
      + ("" if path_ok else "   ← YOL TUTMUYOR"))
    pp = info["pore_pitch_nm"]
    pitch_ok = abs(pp[1] - r4.PORE_PITCH_NM) < 0.08 * r4.PORE_PITCH_NM
    ok &= pitch_ok
    p(f"  porlar: {info['n_pores']} (bantta {info['pores_in_band']}) · zar boyunca komşu aralığı, bulunduğu yerin ölçeğiyle {pp[0]:.0f}–{pp[2]:.0f} nm "
      f"(ortalama {pp[1]:.0f}; hedef {r4.PORE_PITCH_NM:.0f}) · ağız {info['pore_px'][0]:.1f} px (en yakın) → {info['pore_px'][1]:.1f} px (bandın kenarında)"
      + ("" if pitch_ok else "   ← HEDEF DIŞI"))
    sc = info["scale"]
    mono = all(r4.scale(oc.inner(4) + i * 2.0) >= r4.scale(oc.inner(4) + (i + 1) * 2.0) for i in range(int(oc.width(4) / 2.0)))
    floor_ok = abs(sc[0] * 100.0 - oc.draw_size(1e-7, 4)) < 0.5 and r4.NUCLEOSOME_NM * sc[2] >= 1.0
    ok &= mono and floor_ok
    p(f"R4 ÖLÇEK        ölçek(r) = draw_size(d) / d (OWL_SPEC §6.1): iç sınırda {sc[0]:.3f} px/nm · zarın en yakın yerinde {sc[1]:.3f} · dış sınırda {sc[2]:.3f} · "
      f"dışa doğru hep küçülür: {'evet' if mono else 'HAYIR'}")
    p(f"  çizim boyları (iç sınır → dış sınır): nükleozom {r4.NUCLEOSOME_NM * sc[0]:.1f} → {r4.NUCLEOSOME_NM * sc[2]:.1f} px · ribozom "
      f"{doc['RIBO']['size_A'] / 10 * sc[1]:.1f} (zarın dibinde) → {doc['RIBO']['size_A'] / 10 * sc[2]:.1f} px · iki zar arası {r4.PNS_NM * sc[1]:.1f} → {r4.PNS_NM * sc[2]:.1f} px · "
      f"mikrotübül {mt['outer_diameter_A'] / 10 * sc[1]:.1f} → {mt['outer_diameter_A'] / 10 * sc[2]:.1f} px" + ("" if floor_ok else "   ← TABAN TUTMUYOR"))

    with open(os.path.join(HERE, "owl_locations.json"), encoding="utf-8") as f:
        LOC = json.load(f)
    verdict = {}
    for row in LOC["items"]:
        if row["ring"] == "R4" or row["key"] not in verdict:
            verdict[row["key"]] = row["verdict"]
    wrong, unknown, seen = [], [], collections.defaultdict(lambda: [0, 0])
    tol = 0.4 * r4.PNS_NM
    for w in info["where"]:
        v = verdict.get(w["key"])
        if v is None:
            unknown.append(w["key"])
        elif v not in R4_ALLOWED[w["place"]]:
            wrong.append(f"{w['key']} {R4_PLACE[w['place']]} çizildi, tabloda '{v}'")
        for (x, y) in w["pts"]:
            sd = r4.side(x, y)
            good = sd < -tol if w["place"] == "nuc" else sd > tol if w["place"] == "cyt" else abs(sd) < tol
            seen[w["place"]][0] += 1
            if not good:
                seen[w["place"]][1] += 1
                wrong.append(f"{w['key']} ({x:.0f}, {y:.0f}) zarın yanlış yanında ({sd:+.0f} nm)")
    where_ok = not wrong and not unknown
    ok &= where_ok
    by = collections.defaultdict(list)
    for w in info["where"]:
        if w["key"] not in by[w["place"]]:
            by[w["place"]].append(w["key"])
    p("R4 YER          " + " · ".join(f"{R4_PLACE[k]}: {', '.join(by[k])}" for k in ("nuc", "env", "cyt")))
    p(f"  owl_locations.json ile karşılaştırma ve noktaların zara göre yeri: {sum(v[0] for v in seen.values())} örnek nokta "
      f"(içeride {seen['nuc'][0]}, zarda {seen['env'][0]}, dışarıda {seen['cyt'][0]}) · yanlış yerde: "
      f"{'yok' if where_ok else '; '.join(wrong[:8]) + ('; tabloda yok: ' + ', '.join(sorted(set(unknown))) if unknown else '')}")

    st = info["stats"]
    p(f"R4 BÜTÇE        etiketli {info['n_label']} (hedef 8–10) · orta plan {info['n_sec']} (çekirdekteki küçük makineler; hedef 30–50) · "
      f"arka plan {info['n_amb']} (serbest ribozom ve şaperonin; {lim()['t_amb']})")
    p(f"  nokta: kromatin {st['chromatin']} ({st['nucleosomes']} nükleozom, {st['domains']} alan, {st['necks']} boyun) · çekirdekçik {st['nucleolus']} · "
      f"zar {st['membrane']} · lamina {st['lamina']} · porlar {st['npc'] + st['npc_fibrils']} · ER {st['er'] + st['er_ribosome_dots']} · "
      f"mitokondri {st['mitochondrion'] + st['atp_synthase']} · lifler {st['microtubule'] + st['actin']} · serbest ribozom {st['free_dots']} · pus {st['haze']} · "
      f"toplam {info['dots']} ({lim()['t_dots']}) · yumuşak leke {info['glows']}")
    if info["forced"]:
        p(f"  yer bulamayan etiket: {', '.join(info['forced'])}")
    LIM = lim()
    budget = (LIM["dots"][0] <= info["dots"] <= LIM["dots"][1] and 8 <= info["n_label"] <= 10 and 30 <= info["n_sec"] <= 50
              and LIM["amb"][0] <= info["n_amb"] <= LIM["amb"][1] and not info["forced"])
    ok &= budget
    if not budget:
        p("  ← BÜTÇE DIŞI")
    return ok, info


R5_PLACE = {"nuc": "çekirdekte", "env": "çekirdek zarında", "cyt": "sitoplazmada", "pm": "hücre zarında", "out": "hücrenin dışında"}
R5_ALLOWED = {"nuc": ("çekirdekte", "ikisinde"), "env": ("zarda",), "cyt": ("çekirdek dışında", "ikisinde"), "pm": ("hücre zarında",),
              "out": ("hücre dışında",)}


def _plain(v):
    """Koddaki sabitin JSON'daki karşılığı (demetler listeye)."""
    return [_plain(q) for q in v] if isinstance(v, (tuple, list)) else v


def report_r5(p=print):
    """R5: ölçülerin kaynak dosyasıyla birliği, iki zarın yolu, ölçek ve dikiş (R4'ten devir), beş bölgeli yer denetimi,
    kimlik kaydı (adsız çizim yok), bütçe."""
    ok = True
    with open(os.path.join(HERE, "owl_r5_sources.json"), encoding="utf-8") as f:
        SRC = json.load(f)
    kinds = collections.Counter(m["kind"] for m in SRC["measures"])
    differ = []
    for m in SRC["measures"]:
        if m.get("constant"):
            have = _plain(getattr(r5, m["constant"], None))
            if have != m["value"]:
                differ.append(f"{m['constant']} (kod {have}, dosya {m['value']})")
    lost = sorted({k for m in SRC["measures"] for k in m["source"] if k not in SRC["sources"]})
    partial = [k for k, v in SRC["sources"].items() if v.get("how_read", "").startswith("Yalnız özet")]
    bad_doi = [k for k, v in SRC["sources"].items() if "doi" in v and not (v.get("doi_resolves") is True and v.get("retracted") is False)]
    ok &= not differ and not lost and not bad_doi
    p(f"R5 ÖLÇÜLER      owl_r5_sources.json: {len(SRC['measures'])} ölçü · " + " · ".join(f"{k} {v}" for k, v in sorted(kinds.items()))
      + f" · koddaki değerlerle aynı: {'evet' if not differ else 'HAYIR: ' + '; '.join(differ)} · {len(SRC['sources'])} kaynak"
      + (f" (yalnız özeti okunan: {', '.join(partial)})" if partial else "")
      + (f"   ← KAYNAĞI TANIMSIZ: {', '.join(lost)}" if lost else "") + (f"   ← DOI DENETİMİ EKSİK: {', '.join(bad_doi)}" if bad_doi else ""))
    D = SRC["derived"]
    v_cell = 4.0 / 3.0 * math.pi * (r5.CELL_RADIUS_NM / 1000.0) ** 3
    v_ct = 4.0 / 3.0 * math.pi * (r5.NUC_RADIUS_NM / 1000.0) ** 3 / D["territories_per_nucleus"]
    d_ct = 1000.0 * math.pi / 4.0 * (6.0 * v_ct / math.pi) ** (1.0 / 3.0)
    der_ok = (abs(r5.CELL_RADIUS_NM - D["cell_radius_nm"]) < 5.0 and abs(v_cell - D["cell_volume_um3"]) < 15.0 and abs(v_ct - D["territory_volume_um3"]) < 0.1
              and abs(d_ct - r5.CT_PITCH_NM) < 100.0)
    ok &= der_ok
    p(f"  türetilenler: çekirdek hacmin %{100 * r5.NUC_SHARE:.0f}'u → hücre yarıçapı {r5.CELL_RADIUS_NM / 1000:.2f} µm, hacim {v_cell:.0f} µm³ (dosya {D['cell_volume_um3']}) · "
      f"{D['territories_per_nucleus']} kromozom alanı → alan başına {v_ct:.1f} µm³ → kesitte ortalama çap {d_ct:.0f} nm (kod {r5.CT_PITCH_NM:.0f})"
      + ("" if der_ok else "   ← TUTMUYOR"))

    info = {}
    r5.build(info=info)
    st = info["stats"]
    R_IN, R_OUT = oc.inner(5), oc.outer(5)
    same = max(abs(r5.env_r(r4.NEAR_DEG + q) - r4.rad_px(r4.env_d(float(q)))) for q in range(-100, 101, 5))
    path_ok = (abs(info["env_cross"] - D["env_cross_deg"]) < 0.05 and abs(info["env_top"] - D["env_top_r_px"]) < 0.2 and abs(info["mem_near"] - D["mem_near_r_px"]) < 0.2
               and abs(r5.mem_r(0.0) - D["mem_side_r_px"]) < 0.2 and abs(info["mem_top"] - D["mem_top_r_px"]) < 0.2 and abs(info["mem_cross"] - D["mem_cross_deg"]) < 0.05
               and same < 1e-6 and R_IN < info["mem_near"] < R_OUT < info["mem_top"] < R_OUT + r5.BLEED_OUT)
    ok &= path_ok
    p(f"R5 ZARLAR       çekirdek zarı R5'e ±{info['env_cross']:.2f}°'de girer (R4'teki yolun devamı: en büyük fark {same:.1e} px), tepede r = {info['env_top']:.1f} px · "
      f"hücre zarı (yarıçap {r5.CELL_RADIUS_NM / 1000:.2f} µm, çekirdekle eşmerkezli): altta r = {info['mem_near']:.1f} px (karbona {r5.dist_nm(info['mem_near']) / 1000:.2f} µm), "
      f"yanlarda {r5.mem_r(0.0):.1f}, R5'ten ±{info['mem_cross']:.2f}°'de çıkar, tepede r = {info['mem_top']:.1f} px (R6'da; dış sınırın {info['mem_top'] - R_OUT:.0f} px ötesinde "
      f"sönerek kapanır)" + ("" if path_ok else "   ← YOL TUTMUYOR"))
    sc = info["scale"]
    mono = all(r5.scale(R_IN + i * 1.0) >= r5.scale(R_IN + (i + 1) * 1.0) for i in range(int(oc.width(5))))
    seam_ok = (abs(r5.scale(R_IN) - r4.scale(R_IN)) < 1e-9 and abs(r5.scale(R_IN + r5.SEAM_T) - r5.scale_own(R_IN + r5.SEAM_T)) < 1e-9
               and abs(r5.scale_own(R_IN) * 1000.0 - oc.draw_size(1e-6, 5)) < 0.5)
    hand_ok = (r4.HAND is r5.hand and abs(r5.hand(*oc.pol(R_IN + r5.HAND_LO, 0.0)) - 1.0) < 1e-9 and r5.hand(*oc.pol(R_IN + r5.HAND_HI, 0.0)) < 1e-9
               and all(abs(r5.hand(*oc.pol(R_IN + q, 40.0)) + r5.fade_in(R_IN + q) - 1.0) < 1e-9 for q in range(-6, 18)))
    ok &= mono and seam_ok and hand_ok
    p(f"R5 ÖLÇEK        iç sınırda {sc[0]:.3f} px/nm (R4'ün oradaki değeri {r4.scale(R_IN):.3f}; R5'in kendi değeri {r5.scale_own(R_IN):.3f}) · dikiş kuşağının sonunda "
      f"(+{r5.SEAM_T:.0f} px) {sc[1]:.4f} · dış sınırda {sc[2]:.4f} · dışa doğru hep küçülür: {'evet' if mono else 'HAYIR'} · sınırda süreklilik ve kuşağın sonunda "
      f"R5'in kendi büyütmesi: {'evet' if seam_ok else 'HAYIR'}")
    p(f"  devir: R4'ün içeriği iç sınırın {-r5.HAND_LO:.0f} px içinden {r5.HAND_HI:.0f} px dışına sönerek biter, R5'inki aynı yerde belirir (iki çarpanın toplamı 1): "
      f"{'evet' if hand_ok else 'HAYIR'} · çizim boyları (dikişin sonu → dış sınır): mitokondri eni {r5.MITO_W_NM * sc[1]:.1f} → {r5.MITO_W_NM * sc[2]:.1f} px · "
      f"lizozom {r5.LYSO_NM * sc[1]:.1f} → {r5.LYSO_NM * sc[2]:.1f} px · Golgi kesesi {r5.GOLGI_W_NM * sc[1]:.1f} → {r5.GOLGI_W_NM * sc[2]:.1f} px · "
      f"ribozom {r5.RIBO_NM * sc[1]:.1f} → {r5.RIBO_NM * sc[2]:.1f} px")

    with open(os.path.join(HERE, "owl_locations.json"), encoding="utf-8") as f:
        LOC = json.load(f)
    verdict = {}
    for ring in ("R4", "R5"):                               # R5 satırı varsa o, yoksa R4'teki satır
        for row in LOC["items"]:
            if row["ring"] == ring:
                verdict[row["key"]] = row["verdict"]
    wrong, unknown, seen = [], [], collections.defaultdict(lambda: [0, 0])
    tol = 0.4 * r5.PNS_NM
    for w in info["where"]:
        v = verdict.get(w["key"])
        if v is None:
            unknown.append(w["key"])
        elif v not in R5_ALLOWED[w["place"]]:
            wrong.append(f"{w['key']} {R5_PLACE[w['place']]} çizildi, tabloda '{v}'")
        for (x, y) in w["pts"]:
            se, sm = r5.side("env", x, y), r5.side("mem", x, y)
            good = {"nuc": se < -tol, "env": abs(se) < tol, "cyt": se > tol and sm < -tol, "pm": abs(sm) < tol, "out": sm > tol}[w["place"]]
            seen[w["place"]][0] += 1
            if not good:
                seen[w["place"]][1] += 1
                wrong.append(f"{w['key']} ({x:.0f}, {y:.0f}) yanlış yerde (çekirdek zarına {se:+.0f} nm, hücre zarına {sm:+.0f} nm)")
    where_ok = not wrong and not unknown
    ok &= where_ok
    by = collections.defaultdict(list)
    for w in info["where"]:
        if w["key"] not in by[w["place"]]:
            by[w["place"]].append(w["key"])
    p("R5 YER          " + " · ".join(f"{R5_PLACE[k]}: {', '.join(by[k])}" for k in ("nuc", "env", "cyt", "pm", "out")))
    p(f"  owl_locations.json ile karşılaştırma ve noktaların iki zara göre yeri: {sum(v[0] for v in seen.values())} örnek nokta ("
      + ", ".join(f"{R5_PLACE[k]} {seen[k][0]}" for k in ("nuc", "env", "cyt", "pm", "out")) + ") · yanlış yerde: "
      f"{'yok' if where_ok else '; '.join(wrong[:8]) + ('; tabloda yok: ' + ', '.join(sorted(set(unknown))) if unknown else '')}")

    used = collections.Counter(k for (_x, _y, _r, k, _kind) in r5.prepare()["ident"])
    no_id = sorted(k for k in used if k not in r5.IDENT)
    no_src = sorted({q for k, v in r5.IDENT.items() for q in v[5] if q not in SRC["sources"]})
    idle = sorted(k for k in r5.IDENT if k not in used)
    off_place = sorted({w["key"] for w in info["where"] if w["key"] in r5.IDENT and r5.IDENT[w["key"]][3] != w["place"]})
    id_ok = not no_id and not no_src and not off_place and ostyle.DRAWN.get((5, "adsiz")) == 0
    ok &= id_ok
    p(f"R5 KİMLİK       çizilen her nokta ve ışık bir öğeye yazılı: {sum(used.values())} kayıt, {len(used)} öğe (kimlik tablosunda {len(r5.IDENT)}"
      + (f"; çizilmeyen: {', '.join(idle)}" if idle else "") + f") · adsız çizim: {ostyle.DRAWN.get((5, 'adsiz'))} · tabloda olmayan anahtar: {', '.join(no_id) or 'yok'} · "
      f"kaynağı tanımsız: {', '.join(no_src) or 'yok'} · yeri tabloyla uyuşmayan: {', '.join(off_place) or 'yok'}" + ("" if id_ok else "   ← KİMLİK EKSİK"))

    p(f"R5 BÜTÇE        etiketli {info['n_label']} (hedef 8–10): " + ", ".join(t for (_k, t) in info["labels"]))
    p(f"  nokta: kromatin {st['chromatin']} ({st['grains']} tane, {st['territories']} alan) · çekirdekçik {st['nucleolus'] + st['fc_dots']} ({st['fc']} lifli merkez) · "
      f"benek {st['speckle_dots']} ({st['speckles']}) · çekirdek zarı {st['envelope'] + st['lamina'] + st['pore_dots']} ({st['pores']} por) · "
      f"lifler {st['microtubule'] + st['intermediate_filament']} ({st['rays']} ışın) · ER {st['er_sheets'] + st['er_ribosome_dots'] + st['er_net']} · "
      f"serbest ribozom {st['free_dots']} · mitokondri {st['mito_dots']} ({st['mitochondria']}) · lizozom {st['lyso_dots']} ({st['lysosomes']}) · "
      f"peroksizom {st['perox_dots']} ({st['peroxisomes']}) · Golgi ve sentrozom {st['golgi'] + st['centrosome']} · hücre zarı ve kabuk "
      f"{st['membrane'] + st['cortex'] + st['surface_dots'] + st['villus_dots']} · su pusu {st['haze']} · toplam {info['dots']} ({lim()['t_dots']}) · yumuşak leke {info['glows']}")
    share_ok = 0.07 <= st["mito_share"] <= 0.13
    p(f"  mitokondrilerin sitoplazmadaki alan payı %{100 * st['mito_share']:.1f} (kaynak: hacmin %9.4–11.0'ı; kabul %7–13)" + ("" if share_ok else "   ← PAY DIŞI"))
    if info["forced"]:
        p(f"  yer bulamayan etiket: {', '.join(info['forced'])}")
    LIM = lim()
    budget = LIM["dots"][0] <= info["dots"] <= LIM["dots"][1] and 8 <= info["n_label"] <= 10 and not info["forced"] and share_ok
    ok &= budget
    if not budget:
        p("  ← BÜTÇE DIŞI")
    return ok, info


def report_inside(p=print):
    """R2 ve R3 zarın içindedir: çizilen her öğe türü yer tablosunda 'çekirdekte' ya da 'ikisinde' olmalı
    (owl_locations.json; küçük moleküller ve iyonlar her bölmede bulunur, tabloda aranmaz)."""
    with open(os.path.join(HERE, "owl_locations.json"), encoding="utf-8") as f:
        doc = json.load(f)
    allowed = set(doc["allowed_inside_envelope"])
    rows = {(r["ring"], r["key"]): r["verdict"] for r in doc["items"]}
    alias = {"R60": "RIBO", "R40": "RIBO"}
    ok = True
    p(f"YER (R2, R3)    zarın içindeki öğeler yer tablosunda {' ya da '.join(sorted(allowed))} olmalı (owl_locations.json, okuma {doc['read']})")
    for ring, mod, extra in (("R2", r2, ["DNA"]), ("R3", r3, ["NUC", "POL2"])):
        L = mod.layout()
        keys = extra + sorted({it["key"] for it in L["items"] if it["tier"] in ("main", "dim", "sec")} - {"ATP", "Ca"})
        got = [(k, rows.get((ring, alias.get(k, k)) if ring == "R3" else (ring, k))) for k in keys]
        bad = [f"{k} ({v or 'tabloda yok'})" for k, v in got if v not in allowed]
        amb = sorted({it["key"] for it in L["items"] if it["tier"] == "amb"})
        bad += [f"{k} (arka plan; {rows.get(('R2', k)) or 'tabloda yok'})" for k in amb if rows.get(("R2", k)) not in allowed]
        ok &= not bad
        p(f"  {ring}: " + " · ".join(f"{k} {v}" for k, v in got) + (f" · arka plandaki R2 yapıları: {', '.join(amb)}" if amb else "")
          + ("" if not bad else "   ← YERİ UYMUYOR: " + ", ".join(bad)))
    return ok


def report_threads(p=print):
    """Halkalar arası iplikler (owl_seam, owl_threads): uçlar komşu halkaya değiyor mu, büyütme tek yönde mi değişiyor,
    hiçbir iplik bir yazının üstünden geçiyor mu, R4'teki parçalar zarın doğru yanında mı."""
    ok = True
    info = {}
    threads.build(info=info)
    st = info["stats"]
    LP, FB = r2.lap(), r3.fiber()
    zones = _zones()

    def in_text(pts, pad=1.5):
        return sum(1 for (x, y) in pts if r1.in_zone(zones, x, y, pad))

    p(f"İPLİKLER        halkalar arası geçişler (dikiş 90° çevresinde; akış saat yönünün tersine ve dışa) · {info['dots']} nokta ve leke")
    # S0 (yalnız merkez DNA'nın karbonu iken)
    S0 = seam.s0()
    if S0:
        A0 = S0["anchor"]
        tr = S0["trail"]
        pts = [tr["at"](k * 2.0)[:2] for k in range(int(tr["len"] / 2.0) + 1)]
        end = tr["at"](tr["len"])[:2]
        d_end = math.dist(end, A0["O3"]) if A0["O3"] else None
        pol = [oc.to_polar(x, y) for (x, y) in pts]
        lo_in, hi_in = r1.band_limits("in")
        inside = [q for q in pol if q[0] < oc.boundary(0)]
        ccw = all(b_[1] <= a_[1] + 0.35 for a_, b_ in zip(inside, inside[1:]))      # çemberin içinde açı hiç geri dönmez (saat yönünün tersine)
        L1 = r1.layout()
        mols1 = r1.molecules()
        clear = 99.0                                        # R1'in ön plandaki atomlarının kenarına en yakın geçiş
        for it in L1["items"]:
            if it["tier"] not in ("main", "in", "dim") or A0["item"] is it:
                continue
            for a_ in mols1[it["key"]]["atoms"]:
                X = it["ox"] + it["s"] * (a_["p"][0] * it["et"][0] + a_["p"][1] * it["er"][0])
                Y = it["oy"] + it["s"] * (a_["p"][0] * it["et"][1] + a_["p"][1] * it["er"][1])
                rad = (r1.R_H if a_["el"] == "H" else r1.R_ATOM) * it["s"]
                clear = min(clear, min(math.hypot(x - X, y - Y) for (x, y) in pts) - rad)
        lane = [q for q in pol if lo_in + 8.0 < q[0] < hi_in - 12.0]       # iki molekülün atomlarının bulunduğu yarıçaplar
        gate_dev = max((abs(q[1] - S0["gate"]) for q in lane), default=0.0)
        good = ((d_end is None or d_end < 1.0) and ccw and in_text(pts) == 0 and clear > 2.0 and gate_dev <= 0.5 * r1.S0_GATE[1]
                and st["S0"]["trail"] > 20)                 # kenara 2 px: izin noktası (yarıçap ≤ 1.6 px) hiçbir atomun üstüne gelmez
        ok &= good
        p(f"  S0  R0 → R1   merkezdeki DNA parçasının 5′ ucundan ({oc.to_polar(*S0['start'])[0]:.0f} px, {oc.to_polar(*S0['start'])[1]:.0f}°; orada ölçek "
          f"{S0['start_scale']:.1f} px/Å) R1'deki nükleotidin 3′ oksijenine: iz {tr['len']:.0f} px, {st['S0']['trail']} nokta · "
          + (f"ucu oksijene {d_end:.2f} px" if d_end is not None else "R1'de nükleotit bulunamadı: iz çemberin kenarında söner")
          + f" · çemberin içinde saat yönünün tersine: {'evet' if ccw else 'HAYIR'} · iç kattan formiyat ile CO2'nin arasından geçer ({S0['gate']:.2f}°; en çok "
          f"{gate_dev:.2f}° sapma, açıklık ±{0.5 * r1.S0_GATE[1]:.2f}°) · R1'in ön plandaki atomlarının kenarına en yakın {clear:.1f} px · yazı üstünde {in_text(pts)} nokta"
          + ("" if good else "   ← HATA"))
    # S1
    S1, A = seam.s1(), seam.r1_anchor()
    lad = S1["ladder"]
    if lad:                                                 # merdiven: çift zincir, atom atom
        sc = lad["rung_scale"]
        s_r1 = A["item"]["s"] if A["item"] else None
        heavy = [xy for a, xy in zip(lad["mol"]["atoms"], lad["xy"]) if a["el"] != "H"]
        rr = [math.hypot(x - oc.CX, y - oc.CY) for (x, y) in heavy]
        inner, outer_ = min(rr) - oc.outer(1), oc.outer(2) - max(rr)
        tr = S1["trail"]
        end = tr["at"](tr["len"])[:2]
        d_anchor = math.dist(end, A["P"]) if A["P"] else None
        d_tip = math.dist(tr["at"](0.0)[:2], lad["tip"])
        link = [c["len"] for c in lad["links"]]
        pts = heavy + [tr["at"](k * 3.0)[:2] for k in range(int(tr["len"] / 3.0) + 1)] + [c["at"](k * 3.0)[:2] for c in lad["links"] for k in range(int(c["len"] / 3.0) + 1)]
        ms = lad["mol"]["measured"]
        good = (all(a < b for a, b in zip(sc, sc[1:])) and sc[0] > LP["s"] and (s_r1 is None or sc[-1] < s_r1) and inner >= 3.0 and outer_ >= 3.0
                and (d_anchor is None or d_anchor < 1.0) and d_tip < 0.01 and in_text(pts) == 0 and st["S1"]["units"] == len(sc)
                and st["S1"]["atoms"] == len(lad["mol"]["atoms"]) and max(link) < 90.0)
        ok &= good
        p(f"  S1  R1 → R2   merdiven: {len(sc)} baz çifti ({lad['mol']['sequence']['a']}·{lad['mol']['sequence']['b']}), {len(lad['mol']['atoms'])} atom, "
          f"ölçek {sc[0]:.2f} → {sc[-1]:.2f} px/Å (R1'deki nükleotit {s_r1 if s_r1 is None else round(s_r1, 2)}, tur {LP['s']:.2f}) · "
          f"R1 sınırına en yakın atom {inner:.1f} px · tura bağlantılar {link[0]:.0f} ve {link[1]:.0f} px · R1'e iz {tr['len']:.0f} px, "
          + (f"ucu nükleotidin fosforuna {d_anchor:.2f} px" if d_anchor is not None else "R1'de nükleotit bulunamadı: iz sınırda sönerek biter")
          + f" · komşu fosforlar {min(ms['P-P_A']):.1f}–{max(ms['P-P_A']):.1f} Å, hidrojen bağları {min(ms['H-bagi_A']):.2f}–{max(ms['H-bagi_A']):.2f} Å"
          + f" · yazı üstünde {in_text(pts)} nokta" + ("" if good else "   ← HATA"))
    else:
        sc = [u["s"] for u in S1["units"]]
        s_r1 = A["item"]["s"] if A["item"] else None
        last = S1["units"][0]
        tip = (last["x"] + 0.5 * st["S1"].get("d_o3_p_A", 0.0) * last["s"] * last["f"][0], last["y"] + 0.5 * st["S1"].get("d_o3_p_A", 0.0) * last["s"] * last["f"][1])
        gap_px = math.dist(tip, S1["E"])
        tr = S1["trail"]
        end = tr["at"](tr["len"])[:2]
        d_anchor = math.dist(end, A["P"]) if A["P"] else None
        pts = [(u["x"], u["y"]) for u in S1["units"]] + [tr["at"](k * 3.0)[:2] for k in range(int(tr["len"] / 3.0) + 1)]
        good = (all(a < b for a, b in zip(sc, sc[1:])) and sc[0] > LP["s"] and (s_r1 is None or sc[-1] < s_r1) and gap_px < 4.5
                and (d_anchor is None or d_anchor < 1.0) and in_text(pts) == 0 and st["S1"]["units"] == len(sc))
        ok &= good
        p(f"  S1  R1 → R2   {len(sc)} nükleotit, ölçek {sc[-1]:.2f} → {sc[0]:.2f} px/Å (R1'deki nükleotit {s_r1 if s_r1 is None else round(s_r1, 2)}, tur {LP['s']:.2f}) · "
          f"son fosfat turun ilk fosfatına {gap_px:.1f} px (bir bağ boyu) · R1'e iz {tr['len']:.0f} px, "
          + (f"ucu nükleotidin fosforuna {d_anchor:.2f} px" if d_anchor is not None else "R1'de nükleotit bulunamadı: iz sınırda sönerek biter")
          + f" · yazı üstünde {in_text(pts)} nokta" + ("" if good else "   ← HATA"))
    # S2
    S2 = seam.s2()
    bp = S2["bp"]
    rise = [(b[0] - a[0]) / math.sqrt(a[1] * b[1]) for a, b in zip(bp, bp[1:])]
    pts = [S2["curve"]["at"](k * 3.0)[:2] for k in range(int(S2["len"] / 3.0) + 1)]
    good = (all(a[1] > b[1] for a, b in zip(bp, bp[1:])) and abs(bp[-1][1] - FB["s"]) < 0.02 and S2["end_gap"] < 1.6
            and max(abs(v - 3.38) for v in rise) < 0.05 and in_text(pts) == 0 and st["S2"]["bp"] == len(bp))
    ok &= good
    p(f"  S2  R2 → R3   {len(bp)} baz çifti, {S2['len']:.0f} px · ölçek {LP['s']:.2f} → {bp[-1][1]:.2f} px/Å (lif {FB['s']:.2f}) · adım {min(rise):.3f}–{max(rise):.3f} Å "
      f"(yerel ölçekle; hedef 3.38) · dönüş turunki ({LP['twist_deg']:.2f}°/bp) · lifin bağlayıcısına {S2['end_gap']:.1f} px · yazı üstünde {in_text(pts)} nokta"
      + ("" if good else "   ← HATA"))
    # S3
    S3 = seam.s3()
    us = S3["units"]
    c_last = FB["slots"][FB["seam"]["last"]]["c"]
    d0 = math.dist((us[0]["x"], us[0]["y"]), (oc.CX + c_last[0], oc.CY - c_last[1]))
    s_r4 = r4.scale(math.hypot(us[-1]["x"] - oc.CX, us[-1]["y"] - oc.CY)) / 10.0
    land = r4.chrom(*oc.to_polar(us[-1]["x"], us[-1]["y"]))[0]
    pts = [(u["x"], u["y"]) for u in us]
    good = (all(a["s"] > b["s"] for a, b in zip(us, us[1:])) and us[0]["s"] < FB["s"] and abs(us[-1]["s"] / s_r4 - 1.0) < 0.06 and d0 < 1.0
            and r4.side(us[-1]["x"], us[-1]["y"]) < 0.0 and land is not None and in_text(pts, 0.5 * us[1]["disc"]) == 0)
    ok &= good
    p(f"  S3  R3 → R4   {len(us)} nükleozom, disk {us[0]['disc']:.0f} → {us[-1]['disc']:.0f} px (lifte {FB['disc_px']:.0f}) · ölçek {us[0]['s']:.3f} → {us[-1]['s']:.3f} px/Å "
      f"(R4'ün oradaki ölçeği {s_r4:.3f}) · iniş {S3['th']:.1f}°'de, iki porun arasında, zarın {-r4.side(us[-1]['x'], us[-1]['y']):.0f} nm içinde, "
      f"kromatin tabakasında: {'evet' if land else 'HAYIR'}" + ("" if good else "   ← HATA"))
    # RNA
    R = seam.rna4()
    if FB["spl"] and R:
        e3 = FB["rna"][-1]
        r_e, a_e = oc.to_polar(*e3)
        lim = 0.5 * r4.PNS_NM + r4.LAMINA_NM
        nuc_ok = all(r4.side(x, y) < -lim for (x, y) in R["nuc"][3:])
        cyt_ok = all(r4.side(x, y) > 0.5 * r4.PNS_NM for (x, y) in R["cyto"][4:]) and all(r4.side(x, y) > 0.5 * r4.PNS_NM for (x, y, _s, _u) in R["ribo"])
        tg = R["tgt"]
        off = max(abs((x - tg["x"]) * tg["t"][0] + (y - tg["y"]) * tg["t"][1]) for (x, y) in R["pore"])
        pts = FB["rna"] + R["nuc"] + R["pore"] + R["cyto"]
        good = (abs(r_e - oc.outer(3)) < 3.0 and abs(a_e - seam.RNA_GATE_DEG) < 0.3 and math.dist(e3, R["nuc"][0]) < 0.5 and nuc_ok and cyt_ok
                and off < 0.25 * tg["hole"] and in_text(pts) == 0 and st["RNA"]["ribosomes"] == len(R["ribo"]))
        ok &= good
        p(f"  RNA R3 → R4   R3'te polimerazdan küçük spliceosomun içinden {seam.RNA_GATE_DEG:.1f}° kapısına ({len(FB['rna'])} nokta) · R4'te çekirdeğin içinde "
          f"{R['len']['nuc']:.0f} px (bunun {R['cells_in_chromatin'] * R['grid'][2]:.0f} px'i kromatinin içinden: orada ipliğe kanal açılır) · por {tg['th']:.1f}°, "
          f"eksenden sapma {off:.1f} px (kanal {tg['hole']:.1f} px) · sitoplazmada {R['len']['cyto']:.0f} px, {len(R['ribo'])} ribozom · "
          f"çekirdek parçası zarın içinde: {'evet' if nuc_ok else 'HAYIR'} · ribozomlar dışında: {'evet' if cyt_ok else 'HAYIR'} · yazı üstünde {in_text(pts)} nokta"
          + ("" if good else "   ← HATA"))
        X = seam.rna5()
        if r5 in ob.RINGS:                                  # R5 çizilirken iplik R4'te sönmez: ER kesesine dek sürer
            if X:
                ext, part5 = X["ext"], X["r5"]
                sheet = r5.cyto()["sheets"][r5.RNA_SHEET]
                join = math.dist(ext[0], R["cyto"][-1])
                out4 = all(r4.side(x, y) > 0.5 * r4.PNS_NM for (x, y) in ext)
                cyt5 = all(r5.side("env", x, y) > 0.5 * r5.PNS_NM and r5.side("mem", x, y) < 0.0 for (x, y) in part5)
                r_x, a_x = oc.to_polar(*part5[0])
                r_e, a_e = oc.to_polar(*part5[-1])
                s_e = r5.scale(r_e)
                gap_nm = (r5.shell_r(a_e, r5.NUC_RADIUS_NM + sheet["off"]) - r_e) / s_e          # kesenin orta çizgisine (çizim nm'si)
                on_sheet = 0.5 * r5.ER_LUMEN_NM < gap_nm < 0.5 * r5.ER_LUMEN_NM + r5.RIBO_NM + 3.0 / s_e and sheet["th"][0] <= a_e <= sheet["th"][1]
                pts = ext + part5
                good = (join < 0.5 and out4 and cyt5 and on_sheet and len(X["ribo5"]) >= 4 and in_text(pts) == 0
                        and st["RNA5"]["ribosomes"] == len(X["ribo4"]) + len(X["ribo5"]))
                ok &= good
                p(f"  RNA R4 → R5   R4'te zar ile ER kesesi arasında {X['len'][0]:.0f} px daha ({len(X['ribo4'])} ribozom), sınırı {a_x:.1f}°'de geçer · R5'te {X['len'][1]:.0f} px, "
                  f"{a_e:.1f}°'de '{r5.RNA_SHEET}' kesesinin çekirdeğe bakan yüzünde biter (kesenin ortasına {gap_nm:.0f} nm) · kesenin üstünde {len(X['ribo5'])} ribozom "
                  f"(zara bağlı polizom) · R4 parçası zarın dışında: {'evet' if out4 else 'HAYIR'} · R5 parçası sitoplazmada: {'evet' if cyt5 else 'HAYIR'} · "
                  f"yazı üstünde {in_text(pts)} nokta" + ("" if good else "   ← HATA"))
            else:
                ok = False
                p("  RNA R4 → R5   yol bulunamadı   ← HATA")
    else:
        ok = False
        p("  RNA R3 → R4   yol bulunamadı   ← HATA")
    p("  peptit zinciri (Gly–Gly → ubikitin): çizilmedi (R1'deki Gly–Gly omurga ışınının üstünde, ubikitinin iç yanını grid yazısı kaplıyor; "
      "proteinin ucu gerçek bir uçtur, zincir oradan sürmez). OWL_LOG.md'de açıklandı.")
    for ring, mod in (("R2", r2), ("R3", r3)):
        sm = mod.layout()["seam"]
        p(f"  {ring} yerleşimi: yoldan çekilen küçük kopya {len(sm['moved'])} ("
          + ", ".join(f"{m['key']}{'' if m.get('shrink', 1.0) == 1.0 else ' ×%.2f' % m['shrink']}" for m in sm["moved"]) + f"), çıkarılan {len(sm['dropped'])} · "
          f"yoldan kaldırılan arka plan: {sm['swept']['amb'] + sm['swept']['crowd'] + sm['swept']['small'] + sm['swept']['ions']} öğe, {sm['swept']['haze']} pus noktası"
          + (f" · boşalan yere eklenen pus {sm['swept']['fill']}" if sm["swept"].get("fill") else ""))
        ok &= not sm["dropped"]
    return ok


def report_rule(p=print):
    """Parlaklık kuralı (owl_style; B ve C hâlleri): adsız öğe çizilmez; su, halkanın en sönüğüdür.
    Ölçü: halka kurulurken çizilen adsız leke sayısı (0 olmalı) ve noktaların ortalama opaklığı — su (pus ve R1'in su
    molekülleri) öbür bütün noktaların ortalamasından düşük olmalı. Halkalar kurulduktan sonra çağrılır."""
    if oc.STYLE == "A":
        p("KURAL           A hâli (önceki hâl): parlaklık kuralı uygulanmaz")
        return True
    ok = True
    p(f"KURAL           çizim hâli {oc.STYLE} · adsız öğe çizilmez · su halkanın en sönüğüdür (noktaların ortalama opaklığı)")
    for k in range(1, len(ob.RINGS)):
        nameless = ostyle.DRAWN.get((k, "adsiz"))
        su, rest = oc.Stipple.tally.get((k, "su"), [0, 0.0]), oc.Stipple.tally.get((k, "diger"), [0, 0.0])
        m_su, m_rest = (su[1] / su[0] if su[0] else None), (rest[1] / rest[0] if rest[0] else None)
        good = nameless == 0 and m_su is not None and m_rest is not None and m_su < m_rest
        ok &= good
        p(f"  R{k:<3} adsız öğe {nameless} · su {su[0]} nokta, ortalama opaklık {'—' if m_su is None else format(m_su, '.3f')} · "
          f"öbür noktalar {rest[0]}, {'—' if m_rest is None else format(m_rest, '.3f')}" + ("" if good else "   ← KURAL DIŞI"))
    return ok


def occupancy(png, p=print):
    """Halka başına doluluk (%) ve parlaklık. İçerik-yalnız, siyah zeminli görüntüden."""
    try:
        import numpy as np
        from PIL import Image
    except ImportError:
        p("DOLULUK         ölçülemedi (numpy ve Pillow gerekli)")
        return {}
    im = np.asarray(Image.open(io.BytesIO(png)).convert("RGB"), dtype=float)
    n = im.shape[0]
    lum = 0.2126 * im[..., 0] + 0.7152 * im[..., 1] + 0.0722 * im[..., 2]
    yy, xx = np.mgrid[0:n, 0:n]
    d = np.hypot(xx + 0.5 - n / 2, yy + 0.5 - n / 2) * (oc.CANVAS / n)
    out = {}
    lo, hi = lim()["occ"]
    p(f"DOLULUK         içerik görüntüsü {n} px · eşik {OCC_LUM}/255 · hedef R1–R10 için {lim()['t_occ']} (çizim hâli {oc.STYLE})")
    for k in range(len(ob.RINGS)):
        mask = (d < oc.outer(k)) if k == 0 else ((d >= oc.inner(k)) & (d < oc.outer(k)))
        occ = 100.0 * float((lum[mask] > OCC_LUM).mean())
        out[k] = occ
        state = "(çekirdek disk; hedef uygulanmaz)" if k == 0 else (
            "hedefte" if lo <= occ <= hi else "hedefin üstünde" if occ > hi else
            "hedefin altında" if occ >= 30.0 else "YETERSİZ")
        p(f"  R{k:<3} %{occ:5.1f}   en parlak %1'in eşiği {float(np.percentile(lum[mask], 99)):5.1f}/255   {state}")
    return out


def ascii_map(png, box, cols=92, rows=46, p=print):
    """Yedek yöntem (OWL_SPEC §9 tuzak 4): parlaklık örnekleme + ASCII yoğunluk haritası."""
    from PIL import Image
    ramp = " .:-=+*#%@"
    im = Image.open(io.BytesIO(png)).convert("L")
    s = im.size[0] / oc.CANVAS
    g = im.crop(tuple(int(v * s) for v in box)).resize((cols, rows))
    mx = max(1, max(g.getdata()))
    for y in range(rows):
        p("".join(ramp[min(9, int(g.getpixel((x, y)) / mx * 9.6))] for x in range(cols)))


# yakın planlar: (dosya, halka modülü, öğeler, sütun, kare (tuval birimi), büyütme, yazılı mı)
# R2'nin yakın planı yazısızdır (yazılar silinecek; bu ölçekte grid yazıları kareyi kaplıyor). "DNA" LAP düzeninde
# turun bir yeri, "COPIES" küçük kopyalara kalan koydur (owl_r2.view_point).
SEAM_BOX = (oc.CX - 330.0, oc.CY + 240.0, 660.0, 480.0)     # dikişin çevresi: R1'in dış kenarından R4'ün porlarına (90° çevresi)

DETAILS = [
    ("r1_detail.png", r1, ("GLYGLY", "GLC", "ATP", "PALM", "MEP", "CH4"), 3, (224.0, 176.0), 4.5, True),
    ("r2_detail.png", r2, ("HIS", "PCNA", "RAN", "DNA", "FOSJUN", "TBP", "TRNA", "UBQ"), 4, (216.0, 168.0), 3.4, False),
    ("r3_detail.png", r3, ("REPL", "FIBER", "POL2", "MED", "BAF", "R60"), 3, (250.0, 196.0), 3.2, False),
    ("r4_detail.png", r4, ("NPC", "JUNCTION", "ER", "MITO", "CD", "NO"), 3, (250.0, 196.0), 3.2, False),
    ("threads_detail.png", threads, ("S1", "S2", "S3", "RNA3", "RNA4", "PORE"), 3, (250.0, 196.0), 3.2, False),
]
DETAILS_R5 = [                                              # yalnız R5 çizilen hâlde (B)
    ("r5_detail.png", r5, ("CT", "NO", "TOP", "GOLGI", "ENDO", "MITO", "RNA", "PM", "SEAM"), 3, (250.0, 196.0), 3.2, False),
]


def detail_sheet(rast, name, mod, keys, cols, box, zoom, text=True, r0_variant=None):
    """Seçilen öğelerin yakın planı tek sayfada (Pillow gerekir). Her kare posterin kendisinden kesittir."""
    try:
        from PIL import Image
    except ImportError:
        return None
    L = mod.layout()
    w, h = box
    W, H = int(w * zoom), int(h * zoom)
    rows = (len(keys) + cols - 1) // cols
    sheet = Image.new("RGB", (cols * W + (cols - 1) * 12, rows * H + (rows - 1) * 12), oc.hex_rgb(oc.VOID))
    for n, key in enumerate(keys):
        it = next((i for i in L["items"] if i["key"] == key and i["tier"] in ("main", "dim", "in")), None)
        x, y = oc.pol(it["rc"], it["a"]) if it else mod.view_point(key)       # öğe değilse (LAP'ta DNA turu) modülün görüş noktası
        png = rast(ob.assemble(r0_variant=r0_variant, box=(x - w / 2, y - h / 2, w, h), px=W, text=text))
        sheet.paste(Image.open(io.BytesIO(png)).convert("RGB"), ((n % cols) * (W + 12), (n // cols) * (H + 12)))
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, tagged(name))
    sheet.save(path)
    return path


# merkezin iki hâli yan yana: karenin yarı kenarı (tuval birimi) · karenin boyu (px) · başlık şeridi (px) · aralık (px) ·
# alt not şeridi (px)
CENTER_CMP = (230.0, 1150, 64, 16, 46)
CENTER_CMP_TITLE = {"GLC": "önce · glukozun karbonu (C6)", "DNA": "sonra · DNA omurgasının karbonu (C5′)"}


def center_compare(rast, name="center_compare.png"):
    """Merkezin iki hâli yan yana, aynı ölçekte, yalnız çizim (Pillow gerekir). Her kare posterin kendisinden kesittir:
    solda glukozun karbonu (30 Aralık 2026'ya dek posterdeki merkez; owl_build.py --center GLC), sağda DNA'nın karbonu.
    Kesikli ince çember R0'ın sınırıdır: iki karede aynı boydadır, kıyas içindir; çizimin parçası değildir (yalnız çizim
    hâlinde çember çizilmez). Merkez, çağrıdan önceki hâline döndürülür."""
    try:
        from PIL import Image
    except ImportError:
        return None
    half, P, strip, gap, foot = CENTER_CMP
    keep = r0.CENTER
    ring = (f'<circle cx="{oc.CX}" cy="{oc.CY}" r="{oc.boundary(0):.2f}" fill="none" stroke="{oc.INK}" stroke-opacity="0.38" '
            f'stroke-width="0.7" stroke-dasharray="2.4 4.2"/>')
    order = [c for c in ("GLC", "DNA") if c in r0.CENTERS]
    W = len(order) * P + (len(order) - 1) * gap
    sheet = Image.new("RGB", (W, strip + P + foot), oc.hex_rgb(oc.VOID))
    cap = [f'<rect width="{W}" height="{strip}" fill="{oc.VOID}"/>']
    note = [f'<rect width="{W}" height="{foot}" fill="{oc.VOID}"/>',
            f'<text x="6" y="{foot - 15}" font-size="19" font-family="{oc.FONT_MONO}" fill="{oc.INK_DIM}">'
            f'{oc.esc("iki kare de posterin merkezi: yalnız çizim, aynı ölçek · kesikli çember R0’ın sınırıdır (kıyas için; çizimin parçası değil)")}</text>']
    try:
        for n, c in enumerate(order):
            ob.setup(center=c)
            svg = ob.assemble(box=(oc.CX - half, oc.CY - half, 2 * half, 2 * half), px=P, plain=True)
            k = svg.rindex("</svg>")
            sheet.paste(Image.open(io.BytesIO(rast(svg[:k] + ring + svg[k:]))).convert("RGB"), (n * (P + gap), strip))
            cap.append(f'<text x="{n * (P + gap) + 6}" y="{strip - 22}" font-size="30" font-weight="500" fill="{oc.INK}">'
                       f'{oc.esc(CENTER_CMP_TITLE.get(c, c))}</text>')
    finally:
        ob.setup(center=keep)
    for parts, h, y in ((cap, strip, 0), (note, foot, strip + P)):
        png = rast(oc.svg_document(parts, box=(0, 0, W, h), px=W))
        sheet.paste(Image.open(io.BytesIO(png)).convert("RGB"), (0, y))
    os.makedirs(OUT_DIR, exist_ok=True)
    path = os.path.join(OUT_DIR, name)
    sheet.save(path)
    return path


# ------------------------------------------------------------------------ ana
def main(argv=None):
    global PREVIEW_TAG
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    ap = argparse.ArgumentParser(description="ORGANIC WORLD: önizleme ve ölçüm")
    ap.add_argument("--r0", choices=list(r0.VARIANTS), default=None)
    ap.add_argument("--r2", choices=list(r2.COUNTS), default=None, help="R2 düzeni: LAP")
    ap.add_argument("--center", choices=list(r0.CENTERS), default=None,
                    help="merkezdeki karbonun molekülü (varsayılan: owl_r0.CENTER). Öteki merkezde önizlemeler ayrı adla yazılır "
                         "(ör. r1_GLC.png): posterin önizlemelerinin üstüne yazılmaz")
    ap.add_argument("--dna", choices=list(r2.LAP_LOOKS), default=None,
                    help="DNA'nın görünüşü (varsayılan: owl_r2.LAP_LOOK). Öteki görünüşte önizlemeler ayrı adla yazılır (ör. r2_ROPE.png)")
    ap.add_argument("--s1", choices=list(seam.S1_LOOKS), default=None,
                    help="sarmalın R1'e uzanan ucu (varsayılan: owl_seam.S1_LOOK). Öteki görünüşte önizlemeler ayrı adla yazılır (ör. seam_CHAIN.png)")
    ap.add_argument("--no-hero", action="store_true", help="R3'te öne çıkan nükleozom olmadan (ilk hâl); önizlemeler ayrı adla yazılır (ör. r3_NOHERO.png)")
    ap.add_argument("--size", type=int, default=2400)
    ap.add_argument("--ascii", action="store_true")
    ap.add_argument("--r0-compare", action="store_true")
    ap.add_argument("--center-compare", action="store_true",
                    help="yalnız preview/center_compare.png yazılır: merkezin iki hâli (GLC | DNA) yan yana, yalnız çizim; "
                         "ölçümler ve öteki önizlemeler atlanır")
    ap.add_argument("--no-preview", action="store_true", help="önizleme PNG'lerini yazma (ölçümler ve doluluk yine yapılır)")
    ap.add_argument("--only", default=None, metavar="AD[,AD…]",
                    help="yalnız bu önizlemeleri yaz (ör. poster.png,r4.png); ölçümler ve doluluk atlanır. Süre sınırı olan "
                         "ortamlarda önizlemeleri parça parça yazmak için")
    args = ap.parse_args(argv)
    if args.r2 and args.r2 != r2.LAYOUT:
        r2.set_layout(args.r2)
    if args.center:
        ob.setup(center=args.center)
        if args.center != ob.DEFAULT_CENTER:                # öteki merkezin önizlemeleri ayrı adla yazılır (ör. r1_GLC.png)
            PREVIEW_TAG = f"_{args.center}"
    if args.dna:
        ob.setup(dna=args.dna)
        if args.dna != ob.DEFAULT_DNA:                      # DNA'nın öteki görünüşünün önizlemeleri de ayrı adla yazılır
            PREVIEW_TAG += f"_{args.dna.upper()}"
    if args.s1:
        ob.setup(s1=args.s1)
        if args.s1 != ob.DEFAULT_S1:                        # sarmalın ucunun öteki görünüşünün önizlemeleri de ayrı adla yazılır
            PREVIEW_TAG += f"_{args.s1.upper()}"
    if args.no_hero:
        ob.setup(hero=False)
        if ob.DEFAULT_HERO:                                 # öne çıkan nükleozomsuz kurulumun önizlemeleri de ayrı adla yazılır
            PREVIEW_TAG += "_NOHERO"
    if args.center_compare:                                 # tek iş: iki merkez yan yana (ölçüm yapılmaz)
        rast = rasterizer()
        if rast is None:
            print("ÖNİZLEME        atlandı: rasterleştirici yok (pip install resvg-py)")
            return 1
        t = time.time()
        path = center_compare(rast)
        if path is None:
            print("ÖNİZLEME        atlandı: Pillow yok (pip install pillow)")
            return 1
        print(f"ÖNİZLEME\n  {os.path.relpath(path, HERE):<26} {os.path.getsize(path) / 1e6:5.2f} MB  {time.time() - t:4.1f} s")
        return 0
    only = set(args.only.split(",")) if args.only else None

    ok_g = ok_r = ok_1 = ok_2 = ok_3 = ok_4 = ok_5 = ok_in = ok_t = ok_rule = True
    with_r5 = r5 in ob.RINGS
    facts = None
    if only is None:
        ok_g = report_geometry()
        ok_r, facts = report_r0()
        ok_r &= report_bonds()
        ok_1, _info1 = report_r1()
        ok_2, _info2 = report_r2()
        ok_3, _info3 = report_r3()
        ok_4, _info4 = report_r4()
        if with_r5:
            ok_5, _info5 = report_r5()
        ok_in = report_inside()
        ok_t = report_threads()
        ok_rule = report_rule()
    ok_o = True
    rast = rasterizer()
    if rast is None:
        print("ÖNİZLEME        atlandı: rasterleştirici yok (pip install resvg-py)")
    else:
        t0 = time.time()
        if only is None:
            content = rast(ob.assemble(r0_variant=args.r0, with_grid=False, px=OCC_PX))
            occ = occupancy(content)
            ok_o = all(lim()["occ"][0] <= v <= lim()["occ"][1] for k, v in occ.items() if k >= 1)
            if args.ascii:
                edge = oc.outer(len(ob.RINGS) - 1) + 20
                ascii_map(content, (oc.CX - edge, oc.CY - edge, oc.CX + edge, oc.CY + edge))
        edge = round(oc.outer(1) + 40)
        edge2 = round(oc.outer(2) + 48)
        box2 = (oc.CX - edge2, oc.CY - edge2, 2 * edge2, 2 * edge2)
        edge3 = round(oc.outer(3) + 48)
        box3 = (oc.CX - edge3, oc.CY - edge3, 2 * edge3, 2 * edge3)
        edge4 = round(oc.outer(4) + 48)
        box4 = (oc.CX - edge4, oc.CY - edge4, 2 * edge4, 2 * edge4)
        jobs = [
            ("grid.png", lambda: ob.assemble(rings=False, px=args.size)),
            ("poster.png", lambda: ob.assemble(r0_variant=args.r0, px=args.size)),
            ("center.png", lambda: ob.assemble(r0_variant=args.r0, box=(1300, 1300, 1400, 1400), px=1400)),
            ("center_bonds.png", lambda: ob.assemble(r0_variant=args.r0, box=(oc.CX - 260, oc.CY - 260, 520, 520), px=2080)),
            ("center_bonds_notext.png", lambda: ob.assemble(r0_variant=args.r0, box=(oc.CX - 260, oc.CY - 260, 520, 520), px=2080, plain=True)),
            ("r1.png", lambda: ob.assemble(r0_variant=args.r0, box=(oc.CX - edge, oc.CY - edge, 2 * edge, 2 * edge), px=4 * edge)),
            ("r1_notext.png", lambda: ob.assemble(r0_variant=args.r0, box=(oc.CX - edge, oc.CY - edge, 2 * edge, 2 * edge), px=3 * edge,
                                          text=False)),
            ("r2.png", lambda: ob.assemble(r0_variant=args.r0, box=box2, px=round(4.8 * edge2))),
            ("r2_notext.png", lambda: ob.assemble(r0_variant=args.r0, box=box2, px=round(3.2 * edge2), text=False)),
            ("r3.png", lambda: ob.assemble(r0_variant=args.r0, box=box3, px=round(3.7 * edge3))),
            ("r3_notext.png", lambda: ob.assemble(r0_variant=args.r0, box=box3, px=round(2.6 * edge3), text=False)),
            ("r4.png", lambda: ob.assemble(r0_variant=args.r0, box=box4, px=round(2.8 * edge4))),
            ("r4_notext.png", lambda: ob.assemble(r0_variant=args.r0, box=box4, px=round(2.1 * edge4), text=False)),
            ("seam.png", lambda: ob.assemble(r0_variant=args.r0, box=SEAM_BOX, px=round(4.0 * SEAM_BOX[2]))),
            ("seam_notext.png", lambda: ob.assemble(r0_variant=args.r0, box=SEAM_BOX, px=round(4.0 * SEAM_BOX[2]), text=False)),
        ]
        if with_r5:
            edge5 = round(oc.outer(5) + 48)
            box5 = (oc.CX - edge5, oc.CY - edge5, 2 * edge5, 2 * edge5)
            jobs += [
                ("r5.png", lambda: ob.assemble(r0_variant=args.r0, box=box5, px=round(2.4 * edge5))),
                ("r5_notext.png", lambda: ob.assemble(r0_variant=args.r0, box=box5, px=round(1.9 * edge5), text=False)),
            ]
        if args.r0_compare and facts is not None:
            jobs.append(("r0_compare.png", lambda: r0_compare_svg(facts, shown=args.r0)))
        details = DETAILS + (DETAILS_R5 if with_r5 else [])
        if args.no_preview:
            jobs, details = [], []
        elif only is not None:
            jobs, details = [j for j in jobs if j[0] in only], [d for d in details if d[0] in only]
        print("ÖNİZLEME" + ("        yazılmadı (--no-preview)" if args.no_preview else ""))
        for name, svg in jobs:                              # svg: çağrılınca kurulur (yalnız yazılacak önizlemeler kurulsun)
            t = time.time()
            path = save(name, rast(svg()))
            print(f"  {os.path.relpath(path, HERE):<26} {os.path.getsize(path) / 1e6:5.2f} MB  {time.time() - t:4.1f} s")
        for (name, mod, keys, cols, box, zoom, text) in details:
            t = time.time()
            path = detail_sheet(rast, name, mod, keys, cols, box, zoom, text, args.r0)
            if path:
                print(f"  {os.path.relpath(path, HERE):<26} {os.path.getsize(path) / 1e6:5.2f} MB  {time.time() - t:4.1f} s")
        print(f"  toplam {time.time() - t0:.1f} s")
    good = ok_g and ok_r and ok_1 and ok_2 and ok_3 and ok_4 and ok_5 and ok_in and ok_t and ok_rule and ok_o
    print("SONUÇ           " + ("bütün kontroller geçti" if good else "KONTROL BAŞARISIZ — yukarıya bak"))
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
