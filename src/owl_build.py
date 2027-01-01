# -*- coding: utf-8 -*-
"""
owl_build.py — posteri kur

    python owl_build.py              owl_master.svg (grid + biten halkalar) ve owl_grid.svg (boş iskelet)
    python owl_build.py --r0 D3      R0 sürümünü seç: A | B | C | D1 | D2 | D3   (bkz. owl_r0.py)
    python owl_build.py --center GLC merkezdeki karbonun molekülü: DNA (varsayılan; DNA omurgasının C5′ karbonu,
                                     owl_r0c.py) | GLC (26 Aralık'taki glukozlu merkez, owl_r0b.py; önceki
                                     posterle bayt bayt aynı). GLC posterin üzerine yazmaz: owl_master_GLC*.svg
    python owl_build.py --cell       yeni düzen (hücre portresi; yapım aşamasında): owl_hucre.svg, --preview ile preview/hucre.png.
                                     --cell-step 2 ya da 3 önceki adımı kurar (2 çekirdeğin içi, 3 çekirdek zarına dek):
                                     owl_hucre_ADIM2.svg, owl_hucre_ADIM3.svg
    python owl_build.py --s1 chain   sarmalın R1'e uzanan ucu: ladder (seçilen, varsayılan; çift zincir, dört baz çifti atom atom)
                                     | chain (ilk hâl: tek zincir). Öteki görünüş owl_master_CHAIN*.svg yazar.
    python owl_build.py --no-hero    R3'te öne çıkan nükleozom çizilmez (ilk hâl: bütün nükleozomlar eş): owl_master_NOHERO*.svg
    python owl_build.py --r2 LAP     R2 düzeni (tek düzen: halkayı dolanan DNA)
    python owl_build.py --check      ardından owl_check.py: önizleme PNG'leri + ölçümler
    python owl_build.py --no-text    ayrıca owl_master_notext.svg: aynı poster, yazısız
    python owl_build.py --style A    çizim hâli: B (varsayılan) | A (önceki hâl) | C  (owl_style.py).
                                     A ve C posterin üzerine yazmaz: owl_master_A.svg, owl_master_C.svg yazılır;
                                     --check o hâlin sınırlarıyla denetler, önizlemelere dokunmaz.
                                     R5 yalnız B'de çizilir: A ve C, R0–R4'ü eskisi gibi kurar (R4 dışa sönerek biter)
    python owl_build.py --no-r5      B'yi R5'siz kurar (R0–R4; R5'ten önceki hâlle bayt bayt aynı):
                                     owl_master_R4.svg; --no-text ve --plain ile owl_master_R4_notext.svg, owl_master_R4_plain.svg
    python owl_build.py --plain      ayrıca yalnız çizim (zemin var; çember, cetvel, yazı yok): owl_master[_A|_C]_plain.svg
    python owl_build.py --preview    ayrıca preview/tam_A|B|C.png: bütün halkalar, yalnız çizim (resvg-py gerekir);
                                     --center GLC ile tam_B_GLC.png, --no-r5 ile tam_B_R4.png (posterin önizlemesine yazmaz)

Katman sırası:  grid.under  →  halkalar (R0 … R10)  →  halkalar arası iplikler (owl_threads)  →  grid.over (yazılar)

Her halka kendi dosyasında durur (owl_r0.py, owl_r1.py, …) ve iki fonksiyon verir:
    defs()   <defs> içine girecek parçalar
    build()  halkanın SVG grubu
Yeni halka eklemek = dosyasını yazıp aşağıdaki BASE listesine (ya da R5 gibi yalnız bazı hâllerde çiziliyorsa setup()
içine) eklemek. RINGS, seçili hâlde kurulan halkaların listesidir (setup() doldurur).

Yalnız standart kütüphane gerekir. Çıktılar bu dosyanın yanına yazılır.
"""

import sys

sys.dont_write_bytecode = True          # klasöre __pycache__ bırakma

import argparse
import os
import time

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import owl_core as oc
import owl_grid as grid
import owl_cyt as cyt
import owl_nuc as nuc
import owl_r0 as r0
import owl_r1 as r1
import owl_r2 as r2
import owl_r3 as r3
import owl_r4 as r4
import owl_r5 as r5
import owl_seam as seam
import owl_style as ostyle
import owl_threads as threads

MASTER = "owl_master.svg"
MASTER_NOTEXT = "owl_master_notext.svg"
GRID_ONLY = "owl_grid.svg"
PREVIEW_PX = 2400                       # --preview: çizili halkaların yalnız çizim görüntüsünün eni
DEFAULT_STYLE = oc.STYLE                # posterin çizim hâli (owl_core.STYLE): owl_master.svg bununla kurulur
DEFAULT_CENTER = r0.CENTER              # posterin merkezi (owl_r0.CENTER): owl_master.svg bununla kurulur
DEFAULT_DNA = r2.LAP_LOOK               # DNA'nın görünüşü (owl_r2.LAP_LOOK): owl_master.svg bununla kurulur
DEFAULT_S1 = seam.S1_LOOK               # sarmalın R1'e uzanan ucu (owl_seam.S1_LOOK): owl_master.svg bununla kurulur
DEFAULT_HERO = r3.HERO                  # R3'te öne çıkan nükleozom (owl_r3.HERO): owl_master.svg bununla kurulur
R0_NAME_DNA = {0: (16, 3.2, 24.5)}      # merkez DNA'nın karbonu iken R0'ın adı ("CARBON ATOM") küçük yazılır: çemberin sol
                                        # yanında artık yapı var (fosfat ve önceki nükleotit); yazı onun üstüne binmesin
TITLE = "ORGANIC WORLD \u2014 Logarithmic Map of Life"

BASE = [r0, r1, r2, r3, r4]             # her hâlde kurulan halkalar
TUNNEL = [r0, r1, r2, r3]               # yeni düzen (hücre portresi): merkezdeki logaritmik tünel
CELL_PARTS = [nuc, cyt]                 # yeni düzen: tünelin dışı, adım adım eklenir (çekirdek ve zarı, sitoplazma; sonra hücre zarı). set_cell_step() seçer
CELL = False                            # True: yeni düzen kurulur (setup(cell=True); owl_build.py --cell). Poster eski düzendedir
CELL_FILE = "owl_hucre.svg"             # yeni düzenin çıktısı (yalnız çizim); posterin üstüne yazmaz
CELL_STEPS = (2, 3, 4)                  # yeni düzenin çizilmiş adımları: 2 çekirdeğin içi · 3 çekirdek zarı · 4 sitoplazma (sonuncusu varsayılan)
RINGS = list(BASE)                      # seçili hâlde kurulan halkalar, sırayla (setup() doldurur)


R5_ON = True                            # R5 çizilsin mi (yalnız owl_style.DRAWS_R5 hâllerinde). Kapalıyken (--no-r5) poster R0–R4'tür,
                                        # R5'ten önceki hâliyle bayt bayt aynı


def set_center(center):
    """Merkezdeki karbonun molekülünü seç (owl_r0.CENTERS). Değişirse, ona bağlı hesaplar unutulur: R0'ın komşuları,
    R1'in yerleşimi, iplikler ve (R1'e S1 ile bağlı oldukları için) dış halkaların yerleşimleri."""
    if center not in r0.CENTERS:
        raise ValueError(center)
    if center == r0.CENTER:
        return
    r0.CENTER = center
    import owl_r0b
    import owl_r0c
    for mod in (owl_r0b, owl_r0c, r1, r3, r4, r5, seam, threads, nuc):
        mod.reset()
    for cache in (r2._LAYOUT, r2._BUILT):
        cache.clear()


def set_dna(look):
    """DNA'nın görünüşünü seç (owl_r2.LAP_LOOKS: "rungs" basamaklı, "rope" ilk hâl). Değişirse R2 ve iplikler yeniden
    çizilir; yerleşim, geometri ve öteki halkalar aynı kalır."""
    if look not in r2.LAP_LOOKS:
        raise ValueError(look)
    if look != r2.LAP_LOOK:
        r2.set_lap_look(look)
        threads.reset()


def set_s1(look):
    """Sarmalın R1'e uzanan ucunun görünüşünü seç (owl_seam.S1_LOOKS: "ladder" çift zincir, atom atom; "chain" ilk hâl:
    tek zincir). Değişirse iplikler ve R2'nin yerleşimi (ipliğe yer açan küçük kopyalar, arka plan) yeniden kurulur."""
    if look not in seam.S1_LOOKS:
        raise ValueError(look)
    if look != seam.S1_LOOK:
        seam.S1_LOOK = look
        for mod in (r3, r4, r5, seam, threads, nuc):
            mod.reset()
        for cache in (r2._LAYOUT, r2._BUILT):
            cache.clear()


def set_cell_step(n):
    """Yeni düzeni verilen adıma dek kur (CELL_STEPS): 2 → çekirdeğin içi, zarsız (31 Aralık 2026'daki hâl); 3 → çekirdek
    zarıyla (1 Ocak 2027); 4 → sitoplazmayla. Sonraki adımlar eklendikçe burada açılıp kapanır."""
    if n not in CELL_STEPS:
        raise ValueError(n)
    export = "pore" if n >= 4 else "fade"                    # 4. adımda pordan çıkan RNA'yı owl_cyt sürdürür
    if (n >= 3) != nuc.ENVELOPE or export != nuc.EXPORT:
        nuc.ENVELOPE, nuc.EXPORT = n >= 3, export
        nuc.reset()
        cyt.reset()
    CELL_PARTS[:] = [nuc] + ([cyt] if n >= 4 else [])
    if CELL:
        RINGS[:] = TUNNEL + CELL_PARTS


def set_hero(on):
    """R3'teki öne çıkan nükleozomu aç ya da kapat (owl_r3.HERO; kapalı: bütün nükleozomlar eş, ilk hâl). Değişirse
    lif, ona bağlı iplikler ve yerleşimler yeniden kurulur."""
    if bool(on) != r3.HERO:
        r3.HERO = bool(on)
        for mod in (r3, r4, r5, seam, threads, nuc):
            mod.reset()
        for cache in (r2._LAYOUT, r2._BUILT):
            cache.clear()


def setup(style=None, with_r5=None, center=None, dna=None, cell=None, s1=None, hero=None):
    """Çizim hâlini seç ve halkaları ona göre diz. Halkalar kurulmadan önce çağrılır (assemble() de çağırır).
    R5 yalnız owl_style.DRAWS_R5 hâllerinde (B) çizilir. R5 çizilirken R4 dış ucunu R5'e devreder (owl_r4.HAND) ve RNA
    ipliği R4'te sönmeyip R5'e uzanır (owl_seam.RNA5); R5 çizilmezken ikisi de kapalıdır ve R0–R4 eskisiyle aynıdır.
    with_r5=False: R5 hiçbir hâlde çizilmez (R4'e dek olan poster)."""
    global R5_ON, CELL
    if cell is not None and bool(cell) != CELL:              # yeni düzen ↔ eski düzen: iplikler yeniden çizilir
        CELL = bool(cell)
        threads.reset()
    if center is not None:
        set_center(center)
    if dna is not None:
        set_dna(dna)
    if s1 is not None:
        set_s1(s1)
    if hero is not None:
        set_hero(hero)
    if style is not None:
        oc.set_style(style)
    if with_r5 is not None:
        R5_ON = bool(with_r5)
    grid.NAME_STYLE = dict(R0_NAME_DNA) if (r0.CENTER == "DNA" and r0.BONDS) else {}
    on = R5_ON and oc.STYLE in ostyle.DRAWS_R5 and not CELL
    RINGS[:] = (TUNNEL + CELL_PARTS) if CELL else BASE + ([r5] if on else [])
    skip = {"RNA", "RNA5"} if CELL else set()                # yeni düzende RNA'nın çekirdekteki yolunu owl_nuc çizer
    if skip != threads.SKIP:
        threads.SKIP = skip
        threads.reset()
    r4.HAND = r5.hand if on else None
    seam.RNA5 = on
    return RINGS


setup()
set_cell_step(CELL_STEPS[-1])


def _ground():
    """Yalnız zemin: grid'in radyal gradyanı, çizgisiz (owl_grid.defs ve under ile aynı renkler)."""
    return ('<radialGradient id="field" cx="50%" cy="50%" r="52%">'
            f'<stop offset="0%" stop-color="{oc.FIELD_CORE}"/><stop offset="34%" stop-color="{oc.FIELD}"/>'
            f'<stop offset="100%" stop-color="{oc.VOID}"/></radialGradient>',
            f'<rect width="{oc.CANVAS}" height="{oc.CANVAS}" fill="{oc.VOID}"/>'
            f'<circle cx="{oc.CX:.1f}" cy="{oc.CY:.1f}" r="2005" fill="url(#field)"/>')


def assemble(rings=True, r0_variant=None, box=None, px=None, with_grid=True, info=None, text=True, plain=False):
    """SVG metni. rings=False → boş iskelet; with_grid=False → yalnız içerik (ölçüm için);
    box/px → kırpılmış ya da küçültülmüş görünüm; text=False → yazısız (içerik yazılara bağlı değildir);
    plain=True → yalnız çizim: zemin var; çember, cetvel ve yazı yok (nihai çıktı böyle olacak)."""
    setup()
    defs, parts = [], []
    if plain:
        with_grid = text = False
        d, g = _ground()
        defs.append(d)
        parts.append(g)
    elif with_grid:
        defs.append(grid.defs())
        parts.append(grid.under())
    else:
        parts.append(f'<rect width="{oc.CANVAS}" height="{oc.CANVAS}" fill="#000000"/>')
    if rings and CELL:                      # yeni düzen: mat zeminler (çekirdek, sitoplazma) halkaların altında
        for mod in CELL_PARTS:
            d, g = mod.ground()
            defs.append(d)
            parts.append(g)
    if rings:
        threads.prepare()                   # halkalar arası iplikler: gradyanları halkaların defs() çağrısından önce kaydolur
        if r5 in RINGS:
            r5.prepare()                    # R5 dikişte R4'ün parçacık çizimini kullanır: o da R4'ün defs() çağrısından önce
        for mod in RINGS:
            defs.append(mod.defs())
            if mod is r0:
                parts.append(mod.build(variant=r0_variant, info=info))
            else:
                sub = {}
                parts.append(mod.build(info=sub, text=text))
                if info is not None:
                    info[mod.__name__] = sub
        sub = {}
        parts.append(threads.build(info=sub, text=text))    # halkaların üstünde, yazıların altında
        if info is not None:
            info["owl_threads"] = sub
    if with_grid and text:
        parts.append(grid.over())
    return oc.svg_document(parts, defs="\n".join(defs), box=box, px=px, title=TITLE)


def write(name, text):
    path = os.path.join(HERE, name)
    with open(path, "w", encoding="utf-8", newline="\n") as f:
        f.write(text)
    return path, len(text.encode("utf-8"))


def build_cell(args):
    """Yeni düzen (hücre portresi): tünel + şimdiye dek çizilen adımlar. Yalnız çizim yazılır; poster değişmez."""
    t0 = time.time()
    setup(DEFAULT_STYLE, center=args.center, dna=args.dna, cell=True, s1=args.s1, hero=not args.no_hero)
    step = getattr(args, "cell_step", None) or CELL_STEPS[-1]
    set_cell_step(step)
    tag = "" if step == CELL_STEPS[-1] else f"_ADIM{step}"   # önceki adımın kurulumu asıl dosyanın üzerine yazmaz
    name = CELL_FILE.replace(".svg", f"{tag}.svg")
    info = {}
    assemble(r0_variant=args.r0, info=info)                  # sayılar için
    _, n = write(name, assemble(r0_variant=args.r0, plain=True))
    print(f"{name:<18} {n / 1e6:6.2f} MB   yeni düzen ({step}. adıma dek), yalnız çizim: R0–R3"
          + "".join(f" + {m.__name__[4:].upper()} ({info[m.__name__]['dots']} nokta)" for m in RINGS[4:]))
    if args.preview:
        try:
            import resvg_py
        except ImportError:
            print("ÖNİZLEME        atlandı: rasterleştirici yok (pip install resvg-py)")
        else:
            edge = round((nuc.R_PM if cyt in CELL_PARTS else nuc.R_ENV) + 60)
            svg = assemble(r0_variant=args.r0, plain=True, box=(oc.CX - edge, oc.CY - edge, 2 * edge, 2 * edge), px=PREVIEW_PX)
            os.makedirs(os.path.join(HERE, "preview"), exist_ok=True)
            with open(os.path.join(HERE, "preview", f"hucre{tag}.png"), "wb") as f:
                f.write(bytes(resvg_py.svg_to_bytes(svg_string=svg)))
            print(f"preview/hucre{tag}.png  yeni düzen ({step}. adıma dek), yalnız çizim, {PREVIEW_PX} px")
    for mod in CELL_PARTS:
        print(f"ÖLÇÜLER {mod.__name__[4:].upper()}     " + " · ".join(f"{k} {v}" for k, v in mod.facts().items()))
    print(f"süre {time.time() - t0:.1f} s")
    set_cell_step(CELL_STEPS[-1])
    setup(cell=False)
    return 0


def main(argv=None):
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    ap = argparse.ArgumentParser(description="ORGANIC WORLD posterini kur")
    ap.add_argument("--r0", choices=list(r0.VARIANTS), default=None, help="R0 karbon sürümü")
    ap.add_argument("--r2", choices=list(r2.COUNTS), default=None, help="R2 düzeni: LAP (halkayı dolanan DNA)")
    ap.add_argument("--center", choices=list(r0.CENTERS), default=DEFAULT_CENTER,
                    help=f"merkezdeki karbonun molekülü (varsayılan {DEFAULT_CENTER}): DNA omurgası | GLC glukoz (önceki merkez)")
    ap.add_argument("--dna", choices=list(r2.LAP_LOOKS), default=DEFAULT_DNA,
                    help=f"DNA'nın görünüşü (varsayılan {DEFAULT_DNA}): rungs basamaklı (ara yol) | rope ilk hâl "
                         "(owl_master_ROPE*.svg yazılır; posterin üzerine yazmaz)")
    ap.add_argument("--s1", choices=list(seam.S1_LOOKS), default=DEFAULT_S1,
                    help=f"sarmalın R1'e uzanan ucu (varsayılan {DEFAULT_S1}): ladder çift zincir, atom atom | chain ilk hâl "
                         "(owl_master_CHAIN*.svg yazılır; posterin üzerine yazmaz)")
    ap.add_argument("--no-hero", action="store_true",
                    help="R3'te öne çıkan nükleozom çizilmez: bütün nükleozomlar eş (ilk hâl; owl_master_NOHERO*.svg yazılır)")
    ap.add_argument("--cell-step", type=int, choices=list(CELL_STEPS), default=None,
                    help="--cell ile: yeni düzeni bu adıma dek kur (2 çekirdeğin içi · 3 çekirdek zarı · 4 sitoplazma; varsayılan sonuncusu). "
                         "Önceki adımlar owl_hucre_ADIM2.svg, owl_hucre_ADIM3.svg yazar (asıl dosyanın üzerine yazmaz)")
    ap.add_argument("--check", action="store_true", help="kurduktan sonra owl_check.py çalıştır")
    ap.add_argument("--no-text", action="store_true", help="yazısız sürümü de yaz (owl_master_notext.svg)")
    ap.add_argument("--style", choices=list(oc.STYLE_KEYS), default=DEFAULT_STYLE,
                    help=f"çizim hâli (varsayılan {DEFAULT_STYLE}): B parlaklık kuralı, A önceki hâl, C kural + keskin kenar")
    ap.add_argument("--plain", action="store_true", help="yalnız çizimi de yaz: zemin var; çember, cetvel, yazı yok")
    ap.add_argument("--no-r5", action="store_true", help="R5'i çizme: R0–R4, R5'ten önceki hâl (owl_master_R4*.svg yazılır; posterin üzerine yazmaz)")
    ap.add_argument("--preview", action="store_true", help="preview/tam_<hâl>.png: kurulan halkalar, yalnız çizim (resvg-py gerekir)")
    ap.add_argument("--cell", action="store_true",
                    help=f"yeni düzeni kur (hücre portresi; yapım aşamasında): {CELL_FILE} yazılır (yalnız çizim), --preview ile "
                         "preview/hucre.png; poster dosyalarına dokunmaz")
    args = ap.parse_args(argv)
    if args.cell:
        return build_cell(args)
    if args.r2 and args.r2 != r2.LAYOUT:
        r2.set_layout(args.r2)
    setup(args.style, with_r5=not args.no_r5, center=args.center, dna=args.dna, s1=args.s1, hero=not args.no_hero)     # halkalar kurulmadan önce
    tag = "" if args.style == DEFAULT_STYLE else f"_{args.style}"     # öteki hâller posterin üzerine yazmaz
    if args.center != DEFAULT_CENTER:
        tag += f"_{args.center}"                                      # öteki merkez de posterin üzerine yazmaz
    if args.dna != DEFAULT_DNA:
        tag += f"_{args.dna.upper()}"                                 # DNA'nın öteki görünüşü de posterin üzerine yazmaz
    if args.s1 != DEFAULT_S1:
        tag += f"_{args.s1.upper()}"                                  # sarmalın ucunun öteki görünüşü de posterin üzerine yazmaz
    if args.no_hero == DEFAULT_HERO:
        tag += "_NOHERO"                                              # öne çıkan nükleozomsuz kurulum da posterin üzerine yazmaz
    if args.no_r5 and r5 not in RINGS and args.style in ostyle.DRAWS_R5:
        tag += "_R4"                                                  # R5'siz kurulum da posterin üzerine yazmaz
    master, notext = MASTER.replace(".svg", f"{tag}.svg"), MASTER.replace(".svg", f"{tag}_notext.svg")

    t0 = time.time()
    if not tag:
        _, n = write(GRID_ONLY, assemble(rings=False))
        print(f"{GRID_ONLY:<18} {n / 1e6:6.2f} MB   boş iskelet")
    info = {}
    _, n = write(master, assemble(r0_variant=args.r0, info=info))
    print(f"{master:<18} {n / 1e6:6.2f} MB   grid + R0 ({info['variant']}, {info['drawn']} nokta; merkez {r0.CENTER})"
          + "".join(f" + {m.__name__[4:].upper()} ({info[m.__name__]['dots']} nokta)" for m in RINGS[1:])
          + (f"   · çizim hâli {args.style}" if tag else ""))
    if args.no_text:
        _, n = write(notext, assemble(r0_variant=args.r0, text=False))
        print(f"{notext:<18} {n / 1e6:6.2f} MB   aynı poster, yazısız")
    if args.plain:
        name = MASTER.replace(".svg", f"{tag}_plain.svg")
        _, n = write(name, assemble(r0_variant=args.r0, plain=True))
        print(f"{name:<18} {n / 1e6:6.2f} MB   yalnız çizim (çember, cetvel, yazı yok)")
    if args.preview:
        try:
            import resvg_py
        except ImportError:
            print("ÖNİZLEME        atlandı: rasterleştirici yok (pip install resvg-py)")
        else:
            edge = round(oc.outer(len(RINGS) - 1) + 48)
            svg = assemble(r0_variant=args.r0, plain=True, box=(oc.CX - edge, oc.CY - edge, 2 * edge, 2 * edge), px=PREVIEW_PX)
            os.makedirs(os.path.join(HERE, "preview"), exist_ok=True)
            extra = ((f"_{args.center}" if args.center != DEFAULT_CENTER else "")
                     + (f"_{args.dna.upper()}" if args.dna != DEFAULT_DNA else "")
                     + (f"_{args.s1.upper()}" if args.s1 != DEFAULT_S1 else "") + ("_NOHERO" if args.no_hero == DEFAULT_HERO else "")
                     + ("_R4" if tag.endswith("_R4") else ""))
            name = os.path.join("preview", f"tam_{args.style}{extra}.png")     # öteki merkez ve R5'siz kurulum ayrı adla yazılır
            with open(os.path.join(HERE, name), "wb") as f:
                f.write(bytes(resvg_py.svg_to_bytes(svg_string=svg)))
            print(f"{name:<18} R0–R{len(RINGS) - 1}, yalnız çizim, {PREVIEW_PX} px")
    print(f"süre {time.time() - t0:.1f} s")
    if args.check:                          # denetimin sonucu çıkış koduna yansır: 0 = bütün kontroller geçti
        import owl_check                    # sınırlar seçili hâle göredir; öteki hâller önizlemelerin üzerine yazmaz
        return owl_check.main(["--r0", info["variant"], "--r2", r2.LAYOUT, "--center", r0.CENTER, "--dna", r2.LAP_LOOK, "--s1", seam.S1_LOOK] + ([] if r3.HERO else ["--no-hero"])
                              + (["--no-preview"] if tag else []))
    return 0


if __name__ == "__main__":
    sys.exit(main())
