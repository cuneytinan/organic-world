# -*- coding: utf-8 -*-
"""
owl_build.py — posteri kur

    python owl_build.py              owl_master.svg (grid + biten halkalar) ve owl_grid.svg (boş iskelet)
    python owl_build.py --r0 D3      R0 sürümünü seç: A | B | C | D1 | D2 | D3   (bkz. owl_r0.py)
    python owl_build.py --r2 LAP     R2 düzeni (tek düzen: halkayı dolanan DNA)
    python owl_build.py --check      ardından owl_check.py: önizleme PNG'leri + ölçümler
    python owl_build.py --no-text    ayrıca owl_master_notext.svg: aynı poster, yazısız
    python owl_build.py --style A    çizim hâli: B (varsayılan) | A (önceki hâl) | C  (owl_style.py).
                                     A ve C posterin üzerine yazmaz: owl_master_A.svg, owl_master_C.svg yazılır;
                                     --check o hâlin sınırlarıyla denetler, önizlemelere dokunmaz
    python owl_build.py --plain      ayrıca yalnız çizim (zemin var; çember, cetvel, yazı yok): owl_master[_A|_C]_plain.svg
    python owl_build.py --preview    ayrıca preview/tam_A|B|C.png: bütün halkalar, yalnız çizim (resvg-py gerekir)

Katman sırası:  grid.under  →  halkalar (R0 … R10)  →  halkalar arası iplikler (owl_threads)  →  grid.over (yazılar)

Her halka kendi dosyasında durur (owl_r0.py, owl_r1.py, …) ve iki fonksiyon verir:
    defs()   <defs> içine girecek parçalar
    build()  halkanın SVG grubu
Yeni halka eklemek = dosyasını yazıp aşağıdaki RINGS listesine eklemek.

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
import owl_r0 as r0
import owl_r1 as r1
import owl_r2 as r2
import owl_r3 as r3
import owl_r4 as r4
import owl_threads as threads

MASTER = "owl_master.svg"
MASTER_NOTEXT = "owl_master_notext.svg"
GRID_ONLY = "owl_grid.svg"
PREVIEW_PX = 2400                       # --preview: çizili halkaların yalnız çizim görüntüsünün eni
DEFAULT_STYLE = oc.STYLE                # posterin çizim hâli (owl_core.STYLE): owl_master.svg bununla kurulur
TITLE = "ORGANIC WORLD \u2014 Logarithmic Map of Life"

RINGS = [r0, r1, r2, r3, r4]            # sırayla: r0, r1, … r10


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
    if rings:
        threads.prepare()                   # halkalar arası iplikler: gradyanları halkaların defs() çağrısından önce kaydolur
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


def main(argv=None):
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    ap = argparse.ArgumentParser(description="ORGANIC WORLD posterini kur")
    ap.add_argument("--r0", choices=list(r0.VARIANTS), default=None, help="R0 karbon sürümü")
    ap.add_argument("--r2", choices=list(r2.COUNTS), default=None, help="R2 düzeni: LAP (halkayı dolanan DNA)")
    ap.add_argument("--check", action="store_true", help="kurduktan sonra owl_check.py çalıştır")
    ap.add_argument("--no-text", action="store_true", help="yazısız sürümü de yaz (owl_master_notext.svg)")
    ap.add_argument("--style", choices=list(oc.STYLE_KEYS), default=DEFAULT_STYLE,
                    help=f"çizim hâli (varsayılan {DEFAULT_STYLE}): B parlaklık kuralı, A önceki hâl, C kural + keskin kenar")
    ap.add_argument("--plain", action="store_true", help="yalnız çizimi de yaz: zemin var; çember, cetvel, yazı yok")
    ap.add_argument("--preview", action="store_true", help="preview/tam_<hâl>.png: R0–R4, yalnız çizim (resvg-py gerekir)")
    args = ap.parse_args(argv)
    if args.r2 and args.r2 != r2.LAYOUT:
        r2.set_layout(args.r2)
    oc.set_style(args.style)                # halkalar kurulmadan önce
    tag = "" if args.style == DEFAULT_STYLE else f"_{args.style}"     # öteki hâller posterin üzerine yazmaz
    master, notext = MASTER.replace(".svg", f"{tag}.svg"), MASTER.replace(".svg", f"{tag}_notext.svg")

    t0 = time.time()
    if not tag:
        _, n = write(GRID_ONLY, assemble(rings=False))
        print(f"{GRID_ONLY:<18} {n / 1e6:6.2f} MB   boş iskelet")
    info = {}
    _, n = write(master, assemble(r0_variant=args.r0, info=info))
    print(f"{master:<18} {n / 1e6:6.2f} MB   grid + R0 ({info['variant']}, {info['drawn']} nokta)"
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
            name = os.path.join("preview", f"tam_{args.style}.png")
            with open(os.path.join(HERE, name), "wb") as f:
                f.write(bytes(resvg_py.svg_to_bytes(svg_string=svg)))
            print(f"{name:<18} R0–R{len(RINGS) - 1}, yalnız çizim, {PREVIEW_PX} px")
    print(f"süre {time.time() - t0:.1f} s")
    if args.check:                          # denetimin sonucu çıkış koduna yansır: 0 = bütün kontroller geçti
        import owl_check                    # sınırlar seçili hâle göredir; öteki hâller önizlemelerin üzerine yazmaz
        return owl_check.main(["--r0", info["variant"], "--r2", r2.LAYOUT] + (["--no-preview"] if tag else []))
    return 0


if __name__ == "__main__":
    sys.exit(main())
