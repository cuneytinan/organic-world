# -*- coding: utf-8 -*-
"""
owl_r2.py — R2 · PROTEİN / DNA  (1–10 nm)

Tez: zincir kendi üzerine katlanır (protein, DNA ve RNA: üç polimer).
27 Aralık 2026'dan beri halkadaki her şey hücre çekirdeğinde bulunan yapılardır (yer kayıtları: owl_locations.json).

Düzen
  Halkayı tek bir DNA çift sarmalı dolanır: 441 baz çifti, 42 tam tur, kapalı (sayı yolun boyundan çıkar). Yol,
  bandın ortası çevresinde beş loblu yumuşak bir dalgadır; dalganın açtığı on koyun sekizine yapılar oturur, ikisi
  küçük kopyalara kalır.
  Dikiş (owl_seam.py): tur hesapta kapalıdır, ama 88°–100° arasında çizilmez. Poster bir sarmal gibi okunur: turun bir
  ucuna R1'deki nükleotitten gelen küçülen nükleotit zinciri bağlanır, öteki ucu incelerek R3'ün kromatin lifine gider
  (owl_threads.py çizer). Yerleşim dikişsiz hâliyle kurulur; sonra yalnız ipliklerin yoluna düşenler çekilir.

Ne çizilir
  ön plan    DNA turu ve sekiz etiketli öğe. Omurga ışınının üstünde histon oktameri (DNA'nın sarıldığı makara).
             Dış koylarda büyük yapılar: PCNA (DNA'nın üzerinde kayan halka), Ran·GTP + importin-β (çekirdeğe yük
             taşıyan çift), G-aktin (yarığında ATP). İç koylarda DNA'yı okuyanlar ve küçükler: Fos–Jun lösin
             fermuarı (iki α-sarmal DNA'yı maşa gibi tutar), TBP (β-tabakadan eyer, DNA'yı büker), tRNA, ubikitin.
  orta plan  aynı yapıların küçük, sönük, rastgele dönmüş kopyaları (en çok histon); serbest ATP ve birkaç Ca²⁺
  arka plan  moleküler kalabalık: çok küçük proteinler, R1'in molekülleri (on kat küçülmüş) ve iyonlar
  pus        su: bu ölçekte tek tek noktalar

Renk sınıfı söyler (yazılar silindiğinde de)
  protein    sıcak aile. Yapı proteinleri (histon, aktin, PCNA) amber-turuncu, net ve sabit renkli çizilir;
             düzenleyiciler, taşıyıcılar ve etiketler (Fos–Jun, TBP, Ran–importin, ubikitin) mercan-gül tonunda,
             daha yumuşak ışıkla. Çok zincirli yapıda her alt birim türü kendi tonunu taşır (H3, H4, H2A, H2B).
  DNA        omurga fosforun moru, bazlar azotun mavisi
  RNA        omurga orkide pembesi (R3'teki RNA ile aynı), bazlar azotun mavisi
  ligand     ATP, GTP ve iyonlar R1'deki gibi atom atom, element renginde

Nasıl çizilir (şematik, ama yapı gerçek)
  R1'de nokta bir elektron payıydı; burada çözünürlük kabalaşır (OWL_SPEC §5.2):
    hacim öğesi  kalıntı başına iki yumuşak leke (omurga ve yan zincir) — kriyo-EM yoğunluğu gibi.
                 Sol üstten gelen ışıkla aydınlanır: dışa bakan yüzey parlak, içerisi koyu.
    doku         ağır atomlardan seyrek ince noktalar; azot mavi, oksijen kırmızı, kükürt sarı ton taşır
    zincir izi   omurga boyunca biriken yoğunluk: Cα'lardan (nükleik asitte P ve C4') geçen eğri üzerinde sık
                 ince noktalar. Öndeki kısım parlak, arkadaki silik — katlanma böyle okunur. Çizgi çekilmez.
    ligand       atom atom, kendi ışıklarıyla
  Koordinatlar owl_folds.json'dan gelir (owl_fold_make.py üretir; kaynak RCSB PDB ve OWL_SPEC §8).
  DNA turu aynı dille çizilir; yalnız daha kaba (baz çifti başına ~25 öğe): dört leke, iki zincirin izi ve
  bazlardan gelen doku — yandan bakınca her baz çifti ince bir basamak, sarmal bükülmüş bir merdiven gibi okunur.
  Bu, turun ilk görünüşüdür (LAP_LOOK = "rope"). Basamaklar onda tek tek seçilmediği için poster ikinci görünüşle
  kurulur (LAP_LOOK = "rungs", "ara yol": draw_rungs): geometri ve ölçüler aynı kalır, ama her baz çifti iki zincirin
  C1′ atomları arasında görünen bir basamaktır (pürin yarısı açık, pirimidin yarısı koyu), zincirlerde her fosfatta
  bir boncuk vardır ve bazların mavi ışığı kısılır. Fos–Jun ile TBP'nin tuttuğu DNA parçaları şimdilik ilk hâlleriyle
  kalır (COMPLEX_DNA'nın açıklaması). İki görünüş owl_dna_deneme.py ile yan yana görülür; ilk hâl owl_build.py --dna rope
  ile kurulur.

Ölçek
  Her öğe kendi boyuna göre oc.draw_size ile çizilir (OWL_SPEC §6.1). Öğenin kendi içindeki oranlar
  gerçektir; öğeler arasında Å başına piksel değişir.
  DNA turunun ölçeği yolun uzunluğundan çıkar: yol boyunca baz çifti adımı tam 3.38 Å olur (~1.83 px/Å).

Geçişler
  Halkanın dokusu sınırlarda kesilmez: R2'nin arka planı iç sınırın biraz gerisinden belirerek başlar,
  dış sınırı aşıp küçülerek ve seyrelerek söner (bkz. owl_r1: suyun 1 nm sınırını aşması).
  Arka plan ve pus yazıların altından da geçer; yazılar silindiğinde boşluk kalmaz.
  Etiketler öğeler yerleştikten sonra konur ve hiçbir öğeyi küçültmez (yazılar silinecek).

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
import owl_r1 as r1
import owl_seam as seam
import owl_style as ostyle

K_RING = 2
HERE = os.path.dirname(os.path.abspath(__file__))
FOLD_FILE = os.path.join(HERE, "owl_folds.json")
SEED = r1.SEED + 200

# ------------------------------------------------------------------ düzen
LAYOUT = "LAP"                      # halkayı dolanan DNA (tek düzen)

# ------------------------------------------------------------------ içerik
# (anahtar, etiket seçenekleri — sığan ilki yazılır, açı, katman, eğim°). Açılar koyların eksenleridir:
# DNA omurgada (270°) ve her 72°'de içeriden geçer, orada dış koy açılır; aralarında (306°, 18°, …) iç koy.
# 90° ve 198°'deki koylar küçük kopyalara kalır (198°'dekinin dış kenarının yarısını halkanın adı kaplar).
MAIN_LAP = [
    ("HIS", ("HISTONE OCTAMER", "HISTONES"), 270.0, "main", 0.0),
    ("FOSJUN", ("LEUCINE ZIPPER  (Fos \u00b7 Jun)", "LEUCINE ZIPPER", "ZIPPER"), 306.0, "main", 0.0),
    ("PCNA", ("SLIDING CLAMP  (PCNA)", "PCNA"), 342.0, "main", 0.0),
    ("TBP", ("TATA-BINDING PROTEIN", "TBP"), 18.0, "main", 0.0),
    ("RAN", ("RAN\u00b7GTP + IMPORTIN-\u03b2", "RAN + IMPORTIN"), 54.0, "main", 0.0),
    ("ACTIN", ("G-ACTIN + ATP", "G-ACTIN"), 126.0, "main", 0.0),
    ("UBQ", ("UBIQUITIN", "Ub"), 162.0, "main", 0.0),
    ("TRNA", ("tRNA",), 234.0, "main", 0.0),
]
LAP_LABEL = ("LAP", ("B-DNA",), 198.0)                             # turun etiketi: küçük kopyalara kalan koyda
DIM_SCALE, DIM_TONE = 0.78, 0.84

# renk sınıfı söyler. Protein sıcak ailedir: yapı proteinleri amber-turuncu, düzenleyici/taşıyıcı/etiket mercan-gül.
DNA_BB, DNA_BASE = oc.ELEMENT["P"], oc.ELEMENT["N"]                # DNA: omurga fosforun moru, bazlar azotun mavisi
RNA_BB, RNA_BASE = "#FF7FC8", oc.ELEMENT["N"]                      # RNA: orkide pembesi omurga (owl_r3.RNA_COL ile aynı)
BODY = {
    "HIS": "#FFB86B", "ACTIN": "#FFB23F", "PCNA": "#FF9A52", "RAN": "#FF96A6", "FOSJUN": "#FF8A75", "TBP": "#FF7A6B",
    "UBQ": "#F0705A", "TRNA": RNA_BB, "DNA": "#B49BFF", "LAP": "#B49BFF",
}
# alt birim tonları (owl_fold_make sınıf harfleri): a, c, e, g
SUBUNIT = {
    "HIS": {"a": "#FFB86B", "c": "#FFD592", "e": "#FF9C5C", "g": "#F0845A"},       # H3, H4, H2A, H2B
    "PCNA": {"a": "#FF9A52", "c": "#FFB673", "e": "#F28648"},                      # trimerin üç zinciri
    "RAN": {"a": "#FFC08A", "c": "#FF96A6"},                                       # Ran, importin-β
    "FOSJUN": {"a": "#FF7A66", "c": "#FFC4A2"},                                    # Fos, Jun
}
PART = {k: dict({"b": v, "s": v, "P": DNA_BB, "N": DNA_BASE, "Q": RNA_BB, "R": RNA_BASE}, **SUBUNIT.get(k, {})) for k, v in BODY.items()}
PART["DNA"] = dict(PART["DNA"], b=DNA_BB, s=DNA_BASE)              # 21 baz çiftlik parça ve tur: harfleri b (omurga), s (baz)
PART["LAP"] = PART["DNA"]
TINT = {"N": oc.ELEMENT["N"], "O": oc.ELEMENT["O"], "S": oc.ELEMENT["S"], "P": oc.ELEMENT["P"]}
ELEMENT = dict(oc.ELEMENT, Fe="#FF5A3C")

# orta plan: küçük kopyaların adedi. Çekirdek için ölçülmüş kütle payı kullanılmadı (kaynak okunmadı); yalnız sıra
# gözetildi: en çok histon (kromatinin proteini), sonra küçük ve bol olanlar. Sayılar seçimdir, ölçüm değildir.
SEC_SHARE = [("HIS", 12.0), ("UBQ", 5.0), ("ACTIN", 4.0), ("RAN", 3.0), ("PCNA", 2.0), ("TRNA", 2.0), ("TBP", 1.0), ("FOSJUN", 1.0)]
SEC_WEIGHTED_N = 30                 # bu paylarla dağıtılan küçük kopya sayısı
SEC_SMALL = [("ATP", 6), ("Ca", 2)]


def weighted_counts(table, n):
    """Payları, toplamı n olan tam sayılara çevir (en büyük kalan yöntemi)."""
    tot = sum(w for _k, w in table)
    raw = [(k, n * w / tot) for k, w in table]
    out = {k: int(x) for k, x in raw}
    for k, _x in sorted(raw, key=lambda kv: -(kv[1] - int(kv[1])))[:n - sum(out.values())]:
        out[k] += 1
    return [(k, out[k]) for k, _w in table]


SECONDARY_LAP = weighted_counts(SEC_SHARE, SEC_WEIGHTED_N) + SEC_SMALL
SEC_SCALE = (0.36, 0.50)
SEC_TONE = (0.58, 0.82)
SEC_SCALE_KEY = {"ATP": (0.80, 1.00), "UBQ": (0.44, 0.58), "TRNA": (0.40, 0.52)}
ATP_SCALE = 1.9                     # serbest ATP'nin taban ölçeği (px/Å); kendi boyuna göre draw_size onu çok büyütürdü

# arka plan
AMB_FOLD_LAP = SEC_SHARE            # çok küçük proteinler aynı paylarla
AMB_FOLD_SCALE_LAP = (0.22, 0.36)   # px / Å
AMB_MOL = [("GLY", 5), ("SER", 4), ("VAL", 4), ("GLU", 4), ("CYS", 2), ("PHE", 3), ("GLYGLY", 3), ("ALA3", 2),
           ("AMP", 3), ("CMP", 2), ("ATP", 3)]
AMB_MOL_SCALE = (0.85, 1.25)        # px / Å
AMB_ION = [("K", 0.55), ("Cl", 0.20), ("Na", 0.12), ("Mg", 0.08), ("Ca", 0.05)]
AMB_TONE = (0.30, 0.50)
AMB_SPACING = 9.0
CROWD_R = (6.0, 15.0)               # px
CROWD_OP = (0.17, 0.32)
CROWD_COL_LAP = SEC_SHARE

# sayılar (DNA turu bandın dörtte birinden çoğunu kaplar):
#   amb_fold  çok küçük proteinler (biçimi seçilir) · amb_mol  R1'in molekülleri, on kat küçülmüş · amb_ion  iyonlar
#   crowd     odak dışı proteinler: yumuşak lekeler — çekirdeğin kalabalığı · haze  su
#   k_sec, k_blob_sec  küçük kopyalarda doku/iz yoğunluğu ve çizilen hacim öğesi payı (nokta bütçesi için kopyalar
#                      daha seyrek, biraz odak dışı çizilir)
COUNTS = {
    "LAP": {"amb_fold": 84, "amb_mol": 245, "amb_ion": 68, "crowd": 330, "haze": 4300, "k_sec": 0.20, "k_blob_sec": 0.20},
}
HAZE_R, HAZE_OP, HAZE_V = (0.70, 1.30), (0.45, 0.80), (0.16, 0.42)

# geçiş: arka plan iç sınırın gerisinden belirir, dış sınırı aşarak söner
BLEED_IN, BLEED_OUT = 14.0, 34.0
FADE_IN = 26.0                      # iç sınırdan sonra tam yoğunluğa ulaşılan uzaklık (px)

# ------------------------------------------------------------------ çizim ayarları
LIGHT = (-0.45, -0.60, 0.66)        # ekranda ışık: sol üstten, izleyiciden yana (x sağa, y aşağı, z izleyiciye)
CAM = 6.0
STYLE_DEF = {
    "blob_r": 2.3,                  # hacim öğesinin yarıçapı (Å); atom sayısıyla biraz büyür
    "blob_op": 0.34,                # ön planda lekenin opaklığı
    "k_cloud": 0.12,                # atom başına doku noktası = k_cloud × (px/Å)²
    "sig_c": 0.55,                  # doku noktasının atomdan sapması (Å)
    "k_bb": 0.75,                   # zincir izi: iz boyunca px başına nokta
    "sig_b": 0.28,                  # iz noktasının eğriden sapması (Å)
    "bb_tone": (0.42, 1.00),        # izin tonu: en arkada / en önde
    "bb_k": 0.80,                   # iz noktasının boy çarpanı
    "tint": 0.60,                   # doku noktasında element renginin payı
    "glow": 0.13, "glow_r": 9.0, "glow_every": 7,       # gövdenin altındaki yumuşak ışık
    "off": (1.5, 6.0),              # açıklık eşikleri (Å): altı içeride, üstü tam yüzeyde
}
# sert yapı proteini: az ışık, keskin doku, sabit renk · yumuşak (düzenleyici, taşıyıcı, etiket): geniş ışık, dağınık doku
RIGID = {"glow": 0.07, "glow_r": 7.0, "sig_c": 0.42, "sig_b": 0.22, "blob_op": 0.40, "tint": 0.40}
SOFT = {"glow": 0.21, "glow_r": 11.5, "glow_every": 5, "sig_c": 0.68, "sig_b": 0.36, "blob_op": 0.27, "bb_tone": (0.38, 0.96)}
NUCLEIC = {"k_bb": 1.10, "blob_op": 0.30, "k_cloud": 0.34, "sig_c": 0.40, "tint": 0.0, "bb_tone": (0.50, 1.0),
           "glow_every": 6, "glow_r": 8.0, "off": (1.0, 4.5)}
STYLE = {
    "HIS": dict(RIGID), "ACTIN": dict(RIGID), "PCNA": dict(RIGID),
    "RAN": dict(SOFT), "TBP": dict(SOFT, k_cloud=0.16, sig_c=0.55, sig_b=0.28, k_bb=0.95, blob_op=0.30),
    "FOSJUN": dict(SOFT, k_bb=1.70, bb_k=1.05, k_cloud=0.20, sig_c=0.45, sig_b=0.24, blob_op=0.20, off=(0.8, 3.5), glow_r=8.0),
    "UBQ": dict(SOFT, k_bb=1.25, k_cloud=0.20, sig_c=0.50, sig_b=0.26, glow_r=9.0),
    "TRNA": dict(NUCLEIC, k_cloud=0.26), "DNA": dict(NUCLEIC),
}
BLOB_LEVELS = 9                     # lekelerin ton basamağı (renk başına bu kadar gradyan)
BLOB_SPREAD = 1.30                  # lekenin çizilen yarıçapı / hacim öğesinin yarıçapı (kenarı yumuşak söner)
BLOB_MID = (0.60, 0.78)             # gradyanın ara durağı: (konum, opaklık)
BLOB_TIER = {"main": 1.0, "dim": 1.0, "sec": 0.80, "amb": 0.62}    # lekenin opaklık çarpanı
DOT = {"main": 0.72, "dim": 0.72, "sec": 0.70, "amb": 0.78}
OPAC = {"main": 1.0, "dim": 0.94, "sec": 0.90, "amb": 0.85}
K_TIER = {"main": 1.0, "dim": 1.0, "sec": 0.42, "amb": 1.0}        # doku ve iz yoğunluğu çarpanı
K_BLOB = {"main": 1.0, "dim": 1.0, "sec": 0.36}                    # hacim öğelerinin çizilen payı
AMB_BLOBS, AMB_BB = 26, 18          # arka plandaki çok küçük bir proteinin leke ve iz noktası sayısı
SIL_R_MIN = 1.1                     # keskin kenarlı gövdede (owl_style, C hâli) bir hacim öğesinin en küçük yarıçapı (px)
LIG_DOT = 0.24                      # ligand atomu başına nokta = LIG_DOT × (px/Å)², en az 2
LIG_GLOW = 0.42
LIG_GLOW_R = {"P": 2.3, "Fe": 2.6, "Mg": 2.2, "Ca": 3.3}           # ışık yarıçapı (Å); ötekiler 1.5
CA_GLOW = 0.55

H_MAX = 114.0                       # bir öğenin radyal boyu en çok bu kadar px
EDGE, ZGAP = 7.0, 3.0
R_SITE = 3.0                        # yerleşimde bir hacim öğesinin kapladığı yarıçap (Å)
MOAT = 4.2                          # arka planın bir hacim öğesine en çok yaklaşabildiği uzaklık (Å)
SPINE_CLEAR = 12.0
SEC_TRIES, SEC_GAP = 500, 5.0

F_ITEM, ITEM_SPACING, ITEM_OPACITY, ITEM_GAP = 18, 3.2, 0.66, 12.0   # OWL_SPEC §7
LABEL_GAP_DEG = 4.0
SEAM_LABEL_GAP = 14.0               # dikiş: yoldan çekilip taşınan küçük kopyanın yazılara bıraktığı pay (px)
F_TAG, TAG_SMALL, TAG_SPACING, TAG_PAD = 13, 9.5, 1.2, 5.0
TAGS = [("Ca", [("Ca", 0), ("2+", 1)], oc.CALCIUM, 0.92), ("ATP", [("ATP", 0)], "#D9B8FF", 0.85)]

# ------------------------------------------------------------------ DNA turu (LAP düzeni)
LAP_SCALE = 1.8306                 # px/Å: turun hedef ölçeği (proteinlerle aynı mertebe). Tur sayısı yolun boyuna göre seçilir
LAP_BP_PER_TURN = 10.5              # çift sayıda tam tur → baz çifti sayısı tam sayı olur (34.29°/bp); halka kapanır
LAP_LOBES, LAP_AMP = 5, 45.0        # yol: bandın ortası çevresinde beş loblu dalga, ±45 px
LAP_PHASE = oc.SPINE_DEG            # omurgada ve her 72°'de DNA içeriden geçer
LAP_TABLE = 7200                    # yol tablosu: 0.05°'lik adım
LAP_GAP = 4.0                       # ana öğenin DNA'ya en çok yaklaşabildiği uzaklık (px)
LAP_K_BB, LAP_K_CLOUD = 0.46, 0.44  # zincir izi: px başına nokta · doku: baz atomu başına nokta  (baz çifti başına ~25 öğe)
LAP_SIG_C = 0.25                    # doku noktasının atomdan sapması (Å): bazlar ince basamaklar olarak okunur
LAP_OFF = (4.3, 3.4)                # hacim öğesinin açıklığı (Å): omurga dışta (21 bp'lik parçadaki ortalama); bazlar biraz içeride
LAP_CAM_R = 66.0                    # perspektifin başvuru yarıçapı (px): öndeki zincir biraz büyük görünür
LAP_STYLE = {"blob_op": 0.30, "tint": 0.0, "bb_tone": (0.50, 1.00), "bb_k": 1.05, "glow_every": 6, "off": (1.0, 4.5)}
LAP_SEC_TRIES, LAP_SEC_ROTS = 1500, 10                 # bir küçük kopya için deneme ve rastgele duruş sayısı
LAP_SEC_SHRINK = (1.0, 0.86, 0.74, 0.64)               # yer bulamayan kopya küçülerek yeniden dener
LABEL_PAD = 9.0                     # LAP: etiketin öğeye ve öteki yazılara açıklığı (px); dar yerde yarısı, sonra çeyreği
LAP_VIEW_DEG = 288.0                # yakın plan için turun bir noktası (histon ile lösin fermuarı arasındaki yamaç)

# DNA'nın görünüşü (anahtar). Geometri, ölçü ve yerleşim iki görünüşte de aynıdır; değişen yalnız neyin çizildiğidir.
#   "rungs"  ara yol (31 Aralık 2026'dan beri posterdeki hâl): gerçek B-DNA ölçüleri korunur, ama her baz çifti görünen
#            bir basamaktır (bükülmüş merdiven). DNA turu ve R2 → R3 geçişindeki incelen sarmal (owl_threads, S2) böyle
#            çizilir; DNA tutan katıların parçaları için yol hazırdır (COMPLEX_DNA, complex_rungs).
#   "rope"   ilk hâl: iki zincir parlak boncuk dizisi, arası bazlardan gelen mavi ışık (basamaklar tek tek seçilmez)
LAP_LOOKS = ("rungs", "rope")
LAP_LOOK = "rungs"                  # posterin görünüşü (owl_build.set_dna ile değişir; owl_build.py --dna rope ilk hâli kurar)
LAP_RUNGS = {                       # seçilen doz: "belirgin"
    "strand": (DNA_BB, "#A294FF"),  # iki zincirin rengi: ikisi de DNA'nın moru; biri maviye yakın (hangisi önde, okunur)
    "base": ("#BAD3FF", "#7FA8FF"), # basamağın iki yarısı: pürin (uzun, açık) · pirimidin (kısa, koyu)
    "haze": (1.00, 0.55),           # lekelerin opaklık çarpanı: omurga · bazlar (bazların ışığı kısılır: basamakların arası seçilsin)
    "blob_r": (0.85, 0.90),         # lekelerin yarıçap çarpanı: omurga · bazlar (zincirler biraz incelir: iki ayrı şerit)
    "glow": 1.00,                   # gövdenin altındaki ışığın çarpanı
    "reach": 1.2,                   # basamağın C1′ atomlarından dışa uzatılması (Å): basamak zincire değer
    "step": 1.20,                   # basamak boyunca nokta aralığı (px): noktalar birbirine değer, basamak kesintisiz okunur
    "sig": 0.08,                    # basamak noktasının çizgiden sapması (px)
    "tone": 0.85, "k": 1.00,        # basamak noktasının tonu ve boy çarpanı
    "bb_k": 1.05, "bb_sig": 0.80,   # zincir izi: nokta boyu çarpanı · eğriden sapmanın çarpanı (ilk hâle göre)
    "bb_tone": (0.56, 1.00),        # zincir izinin tonu: en arkada / en önde
    "bb_op": 0.32,                  # zincir izinin en arkadaki opaklığı (ilk hâlde 0.22: arkadaki zincir de izlenir)
    "bead": 1.45,                   # her fosfatta bir boncuk: boy çarpanı (0: boncuk yok)
}
# aynı görünüşün yumuşak dozu (seçilmedi; owl_dna_deneme.py yan yana gösterir): gövdenin ışığı kalır, basamaklar mavi
LAP_RUNGS_SOFT = {"haze": (1.00, 0.85), "blob_r": (1.00, 1.00), "tone": 0.66, "k": 0.95, "bead": 1.25}
COMPLEX_DNA = ()                    # tuttuğu DNA parçası basamaklı çizilen katılar (yalnız ön planda). Şimdilik boş: Fos–Jun ve
                                    # TBP'de DNA'ya neredeyse ekseninden bakılıyor (eksen izleyiciye 58° ve 38° dönük); basamaklar
                                    # yıldız gibi üst üste biniyor. İkisi DNA yandan görünecek biçimde döndürülünce buraya yazılır
RUNG_EXT = (3.0, 1.4)               # katılarda basamağın ucu: bazın ağırlık merkezinden C1′ hizasına uzaklık (Å): pürin · pirimidin
RUNG_SPLIT = 0.58                   # katılarda pürin yarısının basamaktaki payı (kalıpta ölçülen: 0.57)


# ------------------------------------------------------------------ veri
_FOLDS = {}


def folds():
    """owl_folds.json → çizime hazır listeler (Å, görünüm çerçevesi)."""
    if not _FOLDS:
        with open(FOLD_FILE, encoding="utf-8") as f:
            doc = json.load(f)
        _FOLDS["doc"] = doc
        for key, d in doc["folds"].items():
            if d["kind"] == "small":
                x = d["xyz"]
                _FOLDS[key] = {"kind": "small", "ext": d["ext"], "size_A": d["size_A"],
                               "atoms": [(d["el"][i], x[3 * i] / 100.0, x[3 * i + 1] / 100.0, x[3 * i + 2] / 100.0)
                                         for i in range(len(d["el"]))]}
                continue
            b = d["blobs"]
            nb = len(b["n"])
            blobs = [(b["xyz"][3 * i] / 100.0, b["xyz"][3 * i + 1] / 100.0, b["xyz"][3 * i + 2] / 100.0, b["n"][i],
                      b["part"][i], (b["nrm"][3 * i] / 9.0, b["nrm"][3 * i + 1] / 9.0, b["nrm"][3 * i + 2] / 9.0),
                      b["off"][i] / 10.0) for i in range(nb)]
            a, atoms, k = d["atoms"], [], 0
            for i in range(nb):
                for _ in range(b["n"][i]):
                    atoms.append((a["el"][k], a["xyz"][3 * k] / 100.0, a["xyz"][3 * k + 1] / 100.0, a["xyz"][3 * k + 2] / 100.0, i))
                    k += 1
            trace = [[(s[3 * i] / 100.0, s[3 * i + 1] / 100.0, s[3 * i + 2] / 100.0) for i in range(len(s) // 3)]
                     for s in d["trace"]]
            lig = [{"name": g["name"], "atoms": [(g["el"][i], g["xyz"][3 * i] / 100.0, g["xyz"][3 * i + 1] / 100.0,
                                                  g["xyz"][3 * i + 2] / 100.0) for i in range(len(g["el"]))]}
                   for g in d["lig"]]
            _FOLDS[key] = {"kind": d["kind"], "ext": d["ext"], "size_A": d["size_A"], "blobs": blobs, "atoms": atoms,
                           "trace": trace, "trace_part": d.get("trace_part") or "b" * len(trace), "lig": lig,
                           "measured": d["measured"], "name": d["name"], "pdb": d["pdb"]}
        u = doc.get("dna_unit")
        if u:                                                  # tek baz çifti kalıbı: (ad, element, x, y, z) Å, sarmal çerçevesi (z: eksen)
            def ua(t):
                return [(t["names"][i], t["el"][i], t["xyz"][3 * i] / 100.0, t["xyz"][3 * i + 1] / 100.0,
                         t["xyz"][3 * i + 2] / 100.0) for i in range(len(t["names"]))]
            _FOLDS["dna_unit"] = dict({k: u[k] for k in ("rise_A", "twist_deg", "template", "sequence", "p_radius_A", "radius_max_A")},
                                      strand=[ua(t) for t in u["strand"]], base={b: [ua(t) for t in u["base"][b]] for b in "ACGT"})
    return _FOLDS


def style(key):
    return dict(STYLE_DEF, **STYLE.get(key, {}))


# ------------------------------------------------------------------ renk
_RAMP, _SHADE = {}, {}


def _ramp(base):
    if base not in _RAMP:
        r, g, b = (c / 255.0 for c in oc.hex_rgb(base))
        h, s, v = colorsys.rgb_to_hsv(r, g, b)

        def hsv(ss, vv):
            return tuple(255.0 * c for c in colorsys.hsv_to_rgb(h, max(0.0, min(1.0, ss)), vv))

        rgb = (255.0 * r, 255.0 * g, 255.0 * b)
        _RAMP[base] = [(0.00, hsv(s * 1.5 + 0.18, 0.40 * v)), (0.35, hsv(s * 1.25 + 0.10, 0.74 * v)), (0.68, rgb),
                       (0.88, tuple(c + (255.0 - c) * 0.50 for c in rgb)),
                       (1.00, tuple(c + (255.0 - c) * 0.84 for c in rgb))]
    return _RAMP[base]


def shade(base, v, bright=1.0):
    """Taban rengin ton rampası (koyu doygun → taban → sıcak beyaz), R1'deki element rampasıyla aynı yapıda."""
    key = (base, round(max(0.0, min(1.0, v)) * 16), round(bright * 20))
    if key not in _SHADE:
        t, stops = (key[1] / 16.0) ** 0.62, _ramp(base)
        rgb = stops[-1][1]
        for k in range(len(stops) - 1):
            a, ca = stops[k]
            b, cb = stops[k + 1]
            if t <= b or k == len(stops) - 2:
                f = max(0.0, min(1.0, (t - a) / (b - a)))
                rgb = tuple(ca[i] + (cb[i] - ca[i]) * f for i in range(3))
                break
        _SHADE[key] = oc.rgb_hex(tuple(min(255.0, c * key[2] / 20.0) for c in rgb))
    return _SHADE[key]


_MIX = {}


def mixed(a, b, f):
    if (a, b, f) not in _MIX:
        _MIX[(a, b, f)] = oc.mix(a, b, f)
    return _MIX[(a, b, f)]


# ------------------------------------------------------------------ geometri yardımcıları
IDENT = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))


def _rot(R, p):
    return (R[0][0] * p[0] + R[0][1] * p[1] + R[0][2] * p[2],
            R[1][0] * p[0] + R[1][1] * p[1] + R[1][2] * p[2],
            R[2][0] * p[0] + R[2][1] * p[1] + R[2][2] * p[2])


def catmull(p0, p1, p2, p3, t):
    t2, t3 = t * t, t * t * t
    return tuple(0.5 * ((2.0 * p1[i]) + (-p0[i] + p2[i]) * t + (2.0 * p0[i] - 5.0 * p1[i] + 4.0 * p2[i] - p3[i]) * t2 +
                        (-p0[i] + 3.0 * p1[i] - 3.0 * p2[i] + p3[i]) * t3) for i in range(3))


def local_light(et, er):
    """Ekrandaki ışık yönünün öğe çerçevesindeki bileşenleri (x: teğet, y: dışa, z: izleyiciye)."""
    return (LIGHT[0] * et[0] + LIGHT[1] * et[1], LIGHT[0] * er[0] + LIGHT[1] * er[1], LIGHT[2])


def _count(x, rng):
    n = int(x)
    return n + (1 if rng.random() < x - n else 0)


# ------------------------------------------------------------------ bir katın çizimi
class Canvas:
    """Bir katmanın parçaları: yumuşak lekeler (gradyanlı daireler), ışıklar ve nokta katmanı."""

    def __init__(self):
        self.glow, self.blob, self.lig = [], [], []
        self.sil = []                   # keskin kenarlı gövdeler (owl_style; yalnız C hâlinde dolar): ışığın üstünde, noktaların altında
        self.st = oc.Stipple(r_step=0.1, op_step=0.05, by_radius=True)
        self.n_blob = 0


_GRADS = set()                      # kullanılan leke gradyanları: (renk anahtarı, basamak)


def _blob_fill(base, v):
    lvl = max(0, min(BLOB_LEVELS - 1, int(round(v * (BLOB_LEVELS - 1)))))
    _GRADS.add((base, lvl))
    return f"r2b-{base[1:]}-{lvl}"


def _shade1(base, v):
    return shade(base, v, 1.0)


def draw_fold(cv, key, it, rng, tier, q=None):
    """Bir katı tuvale koy. it: {ox, oy, et, er, s, rot, tone, r_item}. q: katman ayarı (owl_style; None: A hâli,
    çıktı değişmez). Döner: nokta sayıları."""
    F = folds()[key]
    S = style(key)
    s, R, tone = it["s"], it["rot"] or IDENT, it["tone"]
    ox, oy, et, er, r_item = it["ox"], it["oy"], it["et"], it["er"], it["r_item"]
    front = tier in ("main", "dim")
    L = local_light(et, er)
    body = BODY[key]
    part = PART.get(key)
    dark = tone ** 0.6
    kt = K_TIER[tier]
    sty = q or ostyle.SAME                                 # (q adı aşağıda iz noktası için kullanılıyor)
    dna = LAP_LOOK == "rungs" and tier == "main" and key in COMPLEX_DNA   # tuttuğu DNA parçası basamaklı çizilir

    def project(p):
        zp = p[2] * s
        f = 1.0 / (1.0 - zp / (CAM * r_item))
        u, v = p[0] * s * f, p[1] * s * f
        return ox + u * et[0] + v * er[0], oy + u * et[1] + v * er[1], f

    blobs = [(_rot(R, b[:3]), b) for b in F["blobs"]]
    zs = [p[2] for p, _b in blobs]
    zlo, zhi = min(zs) - 1.0, max(zs) + 1.0
    zr = max(1e-6, zhi - zlo)
    n = {"blob": 0, "cloud": 0, "bb": 0, "lig": 0}

    # gövdenin altındaki yumuşak ışık
    tparts = F.get("trace_part") or "b" * len(F["trace"])
    if S["glow"] > 0 and tier != "amb" and sty["glow"] > 0.0:
        for seg, tp in zip(F["trace"], tparts):
            gid = _glow_fill(part[tp] if part else body)
            for p in seg[::S["glow_every"] * (1 if front else 2)]:
                X, Y, f = project(_rot(R, p))
                cv.glow.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="{S["glow_r"] * s * f:.1f}" fill="url(#{gid})" '
                               f'opacity="{S["glow"] * tone * sty["glow"]:.3f}"/>')

    # hacim öğeleri: arkadan öne
    lo, hi = S["off"]
    lit = []                                               # leke başına (ton, görünürlük): doku noktaları da kullanır
    order = sorted(range(len(blobs)), key=lambda i: blobs[i][0][2])
    for i in range(len(blobs)):
        p, b = blobs[i]
        nx, ny, nz = _rot(R, b[5])
        expo = max(0.0, min(1.0, (b[6] - lo) / (hi - lo)))
        lam = max(0.0, nx * L[0] + ny * L[1] + nz * L[2])
        face = max(0.0, min(1.0, 0.55 + 0.9 * nz))
        lit.append((0.16 + 0.10 * (1.0 - expo) + expo * (0.08 + 0.72 * lam ** 1.2),
                    (0.35 + 0.65 * face) if expo > 0.2 else 0.55, expo, lam))
    discs = []                                             # keskin kenarlı gövde (owl_style, C hâli): bütün hacim öğeleri
    sq = ostyle.SIL[sty["sil"]] if sty["sil"] else None
    bg = ostyle.bg_at(ox, oy) if sq else None
    for i in order:
        p, b = blobs[i]
        depth = (p[2] - zlo) / zr
        tv = lit[i][0]
        col = part[b[4]] if part else body
        X, Y, f = project(p)
        rad = S["blob_r"] * (0.85 + 0.05 * b[3]) * s * f
        if sq:
            discs.append((X, Y, max(rad, SIL_R_MIN) * sq["grow"], ostyle.matte(_shade1, col, tv * (0.55 + 0.45 * depth), sty["sil"], bg)))
        keep = K_BLOB[tier] if tier != "amb" else min(1.0, AMB_BLOBS / len(blobs))
        if keep < 1.0 and rng.random() > keep:
            continue
        if sty["blob"] <= 0.0:
            continue
        grow = min(3.0, keep ** -0.5)                          # seyrek çizilen leke büyür: kaplanan alan aynı kalır
        haze = 1.0
        if dna and b[4] in "PN":                               # DNA parçası: DNA turundaki gibi (omurga ince, bazların ışığı kısık)
            haze = LAP_RUNGS["haze"][b[4] == "N"]
            grow *= LAP_RUNGS["blob_r"][b[4] == "N"]
        cv.blob.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="{rad * grow * BLOB_SPREAD:.1f}" '
                       f'fill="url(#{_blob_fill(col, tv * (0.72 + 0.28 * depth) * dark)})" '
                       f'opacity="{S["blob_op"] * BLOB_TIER[tier] * (0.62 + 0.50 * depth) * lit[i][1] / 0.75 * sty["blob"] * haze:.2f}"/>')
        cv.n_blob += 1
        n["blob"] += 1
    if sq:
        ostyle.emit(cv.sil, discs, sty["sil"], ostyle.rim(_shade1, body, sty["sil"], bg))

    # doku: ağır atomlardan seyrek ince noktalar
    dots = []
    npa = S["k_cloud"] * s * s * kt
    if tier != "amb":
        for (e, x, y, z, bi) in F["atoms"]:
            k = _count(npa, rng)
            if not k:
                continue
            tv, vis, _expo, _lam = lit[bi]
            base = part[F["blobs"][bi][4]] if part else body
            col = mixed(base, TINT[e], S["tint"]) if (e in TINT and S["tint"] > 0) else base
            p = _rot(R, (x, y, z))
            drop = dna and F["blobs"][bi][4] == "N"            # baz dokusu çizilmez, yerini basamak alır (rastgele dizi aynı ilerler)
            for _ in range(k):
                d = (p[0] + rng.gauss(0.0, S["sig_c"]), p[1] + rng.gauss(0.0, S["sig_c"]),
                     p[2] + rng.gauss(0.0, S["sig_c"]), 0.10 + tv * (0.95 + 0.25 * rng.random()), col, 0.80, vis)
                if not drop:
                    dots.append(d)
    # zincir izi: omurga boyunca biriken yoğunluk
    kb = S["k_bb"] * kt
    if tier == "amb":
        kb = AMB_BB / max(1.0, sum(math.dist(a, b) for seg in F["trace"] for a, b in zip(seg, seg[1:])) * s)
    closed = F.get("closed", False)                        # kapalı iz (DNA turu): son nokta ilkine bağlanır
    for seg, tp in zip(F["trace"], tparts):
        pts = [_rot(R, p) for p in seg]
        npt = len(pts)
        seg_col = part[tp] if part else body
        for i in range(npt if closed else npt - 1):
            if closed:
                p0, p1, p2, p3 = pts[i - 1], pts[i], pts[(i + 1) % npt], pts[(i + 2) % npt]
            else:
                p0, p1, p2, p3 = pts[max(0, i - 1)], pts[i], pts[i + 1], pts[min(npt - 1, i + 2)]
            m = _count(math.dist(p1, p2) * s * kb, rng)
            for j in range(m):
                q = catmull(p0, p1, p2, p3, (j + rng.random()) / m)
                dots.append((q[0] + rng.gauss(0.0, S["sig_b"]), q[1] + rng.gauss(0.0, S["sig_b"]),
                             q[2] + rng.gauss(0.0, S["sig_b"]), -1.0, seg_col, S["bb_k"], 1.0))
    if dna:
        dots += complex_rungs(key, R, s)                   # basamaklar (ton ≥ 0) ve fosfat boncukları (ton −2)
    dots.sort(key=lambda d: d[2])
    dot, opac = DOT[tier], OPAC[tier] * sty["dot"]
    t0, t1 = S["bb_tone"]
    for (x, y, z, tv, col, k, vis) in (dots if sty["dot"] > 0.0 else ()):
        X, Y, f = project((x, y, z))
        depth = max(0.0, min(1.0, (z - zlo) / zr))
        if tv < -1.5:                                      # fosfat boncuğu (yalnız basamaklı görünüşte vardır)
            cv.st.add(X, Y, dot * k * (0.80 + 0.40 * depth) * f,
                      shade(col, 0.60 + 0.40 * depth ** 1.4, (0.84 + 0.28 * depth) * dark),
                      min(0.96, (0.42 + 0.58 * depth ** 1.2) * opac))
            n["bb"] += 1
        elif tv < 0.0:
            cv.st.add(X, Y, dot * k * (0.75 + 0.45 * depth) * f,
                      shade(col, t0 + (t1 - t0) * depth ** 1.6, (0.80 + 0.30 * depth) * dark),
                      min(0.96, (0.22 + 0.78 * depth ** 1.4) * opac))
            n["bb"] += 1
        else:
            vq = tv * (0.55 + 0.45 * depth)
            cv.st.add(X, Y, dot * k * (0.70 + 0.70 * tv) * (0.85 + 0.30 * depth) * f,
                      shade(col, vq, (0.70 + 0.40 * depth) * dark),
                      min(0.96, (0.30 + 0.70 * tv ** 0.6) * vis * (0.70 + 0.35 * depth) * opac))
            n["cloud"] += 1

    # ligandlar: atom atom, kendi ışıklarıyla (içeride kalsalar da görünür: yapının işleyen yeri)
    if tier != "amb":
        for g in F["lig"]:
            n["lig"] += draw_small(cv, [(e,) + _rot(R, (x, y, z)) for (e, x, y, z) in g["atoms"]], ox, oy, et, er, s,
                                   r_item, rng, tone=tone * (1.0 if front else 0.9), glow=LIG_GLOW * (1.0 if front else 0.7) * sty["dot"],
                                   zrange=(zlo, zhi), big=True, opac=sty["dot"])
    return n


def draw_small(cv, atoms, ox, oy, et, er, s, r_item, rng, tone=1.0, glow=0.0, zrange=None, big=False, dot=None, opac=1.0):
    """Küçük molekül ya da iyon: atom başına birkaç nokta, element renginde. atoms: [(element, x, y, z)] (Å).
    opac: çizim hâlinin opaklık çarpanı (owl_style; 1: değişmez, 0: nokta konmaz ama rastgele dizi aynı ilerler)."""
    zs = [a[3] for a in atoms]
    zlo, zhi = zrange if zrange else (min(zs) - 1.0, max(zs) + 1.0)
    zr = max(1e-6, zhi - zlo)
    dark = tone ** 0.6
    k = max(2.0 if big else 1.0, LIG_DOT * s * s)
    n = 0
    for (e, x, y, z) in sorted(atoms, key=lambda a: a[3]):
        zp = z * s
        f = 1.0 / (1.0 - zp / (CAM * r_item)) if r_item else 1.0
        X = ox + x * s * f * et[0] + y * s * f * er[0]
        Y = oy + x * s * f * et[1] + y * s * f * er[1]
        depth = max(0.0, min(1.0, (z - zlo) / zr))
        col = ELEMENT.get(e, ELEMENT["C"])
        metal = e in ("Ca", "Mg", "Fe")
        if glow > 0 and (big or metal):
            gr = LIG_GLOW_R.get(e, 1.5) * s * f
            cv.lig.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="{gr:.1f}" fill="url(#{_glow_fill(col, strong=metal)})" '
                          f'opacity="{(CA_GLOW if e == "Ca" else glow) * tone * (0.75 + 0.35 * depth):.3f}"/>')
        m = _count(k * (2.2 if metal else 1.0), rng)
        sig = (0.45 if metal else 0.38) * s
        base = dot if dot else DOT["main"]
        for _ in range(max(1, m)):
            v = 0.62 + 0.38 * rng.random()
            px, py = X + rng.gauss(0.0, sig), Y + rng.gauss(0.0, sig)
            if opac > 0.0:
                cv.st.add(px, py, base * (0.75 + 0.45 * v) * (0.85 + 0.30 * depth) * f,
                          r1.shade(e, v * (0.70 + 0.30 * depth), 1.0 * dark) if e in oc.ELEMENT else shade(col, v, dark),
                          min(0.96, (0.55 + 0.40 * v) * (0.70 + 0.35 * depth)) * opac)
            n += 1
        if big or metal:                                   # atomun ortasında tek parlak nokta
            if opac > 0.0:
                cv.st.add(X, Y, base * (1.15 if metal else 0.95) * f,
                          r1.shade(e, 1.0, 1.0) if e in oc.ELEMENT else shade(col, 1.0, 1.0), 0.90 * min(1.0, tone + 0.1) * opac)
            n += 1
    return n


_GLOWS = set()


def _glow_fill(base, strong=False):
    _GLOWS.add((base, strong))
    return f"r2g-{base[1:]}{'s' if strong else ''}"


# ------------------------------------------------------------------ yerleşim
def base_scale(key, tier):
    F = folds()[key]
    if key == "ATP":
        return ATP_SCALE
    s = oc.draw_size(F["size_A"] * 1e-10, K_RING) / F["size_A"]
    s = min(s, H_MAX / max(1e-6, F["ext"][1]))
    return s * (DIM_SCALE if tier == "dim" else 1.0)


def sites_of(key, rot):
    """Yerleşim için öğenin kapladığı noktalar (Å, görünüm düzleminde): hacim öğeleri ya da atomlar."""
    F = folds()[key]
    R = rot or IDENT
    if F["kind"] == "small":
        return [_rot(R, a[1:])[:2] for a in F["atoms"]]
    return [_rot(R, b[:3])[:2] for b in F["blobs"]]


def _t(a):
    """Omurgadan saat yönünde ölçülen açı, 0..360."""
    return (a - oc.SPINE_DEG) % 360.0


# ------------------------------------------------------------------ DNA turu (LAP düzeni)
_LAP = {}


def lap_r(a_deg):
    """Tur yolunun yarıçapı (px): bandın ortası çevresinde LAP_LOBES loblu dalga; LAP_PHASE açısında en içtedir."""
    return oc.mid(K_RING) - LAP_AMP * math.cos(math.radians(LAP_LOBES * (a_deg - LAP_PHASE)))


def lap_slope(a_deg):
    """Yolun eğimi: dr/dθ (radyan başına px)."""
    return LAP_AMP * LAP_LOBES * math.sin(math.radians(LAP_LOBES * (a_deg - LAP_PHASE)))


def lap_dist(r, a_deg):
    """(r, açı) noktasının tur eksenine uzaklığı (px). Yol yerel olarak doğru sayılır: radyal fark × eğimin
    kosinüsü. Eksene 30 px'e kadar olan uzaklıklarda hata 1 px'in altındadır (en dar kıvrım ~150 px yarıçaplı)."""
    rp, dr = lap_r(a_deg), lap_slope(a_deg)
    return abs(r - rp) * rp / math.hypot(rp, dr)


def lap_counts(length):
    """Yolun boyuna (px) göre (tur, baz çifti): ölçeği LAP_SCALE'e en yakın tutan çift tur sayısı."""
    rise = folds()["dna_unit"]["rise_A"]
    turns = max(2, 2 * int(round(length / (LAP_BP_PER_TURN * rise * LAP_SCALE) / 2.0)))
    return turns, int(round(turns * LAP_BP_PER_TURN))


def lap():
    """Halkayı dolanan DNA: yol tablosu, ölçek ve çizime hazır kat. Bir kez hesaplanır.

    Kalıp baz çifti (owl_folds.json → dna_unit) yol boyunca eşit adımlarla dizilir ve her adımda eksen çevresinde
    360° × tur / baz çifti kadar döner (lap_counts). Sarmalın kesiti yolun dış normaline ve izleyiciye doğru açılır (sağ elli kalır);
    eksen boyunca konum yol üzerinde ilerler, yani kıvrımın içinde omurga biraz sıkışır, dışında açılır.
    Çizilen kat piksel birimindedir: tuval merkezine göre (x sağa, y yukarı, z izleyiciye)."""
    if _LAP:
        return _LAP
    U = folds()["dna_unit"]
    n = LAP_TABLE
    ang = [LAP_PHASE + 360.0 * i / n for i in range(n + 1)]
    xy = [oc.pol(lap_r(a), a) for a in ang]
    cum = [0.0]
    for i in range(n):
        cum.append(cum[-1] + math.dist(xy[i], xy[i + 1]))
    length = cum[-1]
    n_turns, n_bp = lap_counts(length)
    s = length / (n_bp * U["rise_A"])                      # px/Å: yol boyunca baz çifti adımı tam rise_A olur
    step = length / n_bp
    twist = 2.0 * math.pi * n_turns / n_bp

    def at(sig):
        """Yol üzerinde sig px'teki nokta: (x, y, teğet x, teğet y, açı). Teğet saat yönündedir; dış normal (ty, −tx)."""
        sig %= length
        i = min(n - 1, bisect.bisect_right(cum, sig) - 1)
        a = ang[i] + (ang[i + 1] - ang[i]) * (sig - cum[i]) / (cum[i + 1] - cum[i])
        th = math.radians(a)
        rp, dr = lap_r(a), lap_slope(a)
        tx, ty = dr * math.cos(th) - rp * math.sin(th), dr * math.sin(th) + rp * math.cos(th)
        h = math.hypot(tx, ty)
        return oc.CX + rp * math.cos(th), oc.CY + rp * math.sin(th), tx / h, ty / h, a

    seq = (U["sequence"] * (n_bp // len(U["sequence"]) + 1))[:n_bp]
    comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
    # dikiş (owl_seam): bu aralıktaki baz çiftleri çizilmez; tur orada bir iç halkadan gelir, bir dış halkaya gider
    gap = [i for i in range(n_bp) if seam.in_gap(at(i * step)[4], seam.R2_GAP)]
    assert not gap or gap[-1] - gap[0] + 1 == len(gap), "dikiş aralığı tek parça olmalı"
    hidden = set(gap)
    blobs, atoms, tr = [], [], ({}, {})
    # denetim için perspektifsiz koordinatlar (Å; x, y ekranda, z izleyiciye)
    geo = {"axis": [], "normal": [], "P": ([], []), "O3'": ([], []), "C1'": ([], [])}
    rho_blob = 0.0
    for i in range(n_bp):
        c, sn = math.cos(i * twist), math.sin(i * twist)
        sig0 = i * step
        show = i not in hidden
        X0, Y0, tx0, ty0, _a = at(sig0)
        geo["axis"].append((X0 / s, Y0 / s))
        geo["normal"].append((ty0, -tx0))
        for st in (0, 1):
            base = seq[i] if st == 0 else comp[seq[i]]
            for part, group, off in (("b", U["strand"][st], LAP_OFF[0]), ("s", U["base"][base][st], LAP_OFF[1])):
                k, pos, mx, my = len(blobs), [], 0.0, 0.0
                for (name, el, hx, hy, hz) in group:
                    xh, yh = hx * c - hy * sn, hx * sn + hy * c          # baz çiftinin eksen çevresindeki dönüşü
                    X, Y, tx, ty, _a = at(sig0 + hz * s)
                    f = 1.0 / (1.0 - yh * s / (CAM * LAP_CAM_R))
                    pos.append((X + ty * xh * s * f - oc.CX, oc.CY - (Y - tx * xh * s * f), yh * s))
                    if part == "s" and show:                   # doku yalnız bazlardan: yandan bakınca her baz çifti ince bir basamak
                        atoms.append((el, pos[-1][0], pos[-1][1], pos[-1][2], k))
                    mx += xh
                    my += yh
                    if name in geo:
                        geo[name][st].append(((X + ty * xh * s) / s, (Y - tx * xh * s) / s, yh))
                m = len(pos)
                mx, my = mx / m, my / m
                rho = math.hypot(mx, my)
                rho_blob = max(rho_blob, rho)
                # dış normal: sarmalın kesitinde eksenden lekeye doğru (bazlarda da; onlar açıklıkla koyulaşır)
                nrm = (ty0 * mx / rho, tx0 * mx / rho, my / rho) if rho > 1e-6 else (0.0, 0.0, 1.0)
                if not show:
                    continue
                blobs.append((sum(p[0] for p in pos) / m, sum(p[1] for p in pos) / m, sum(p[2] for p in pos) / m,
                              m, part, nrm, off))
                if part == "b":
                    names = [g[0] for g in group]
                    tr[st][i] = (pos[names.index("P")], pos[names.index("C4'")])
    # zincir izi: her zincir kendi 5'→3' yönünde. Dikiş yoksa kapalı; varsa aralığın bir ucundan ötekine tek parça
    order = (list(range(gap[-1] + 1, n_bp)) + list(range(0, gap[0]))) if gap else list(range(n_bp))
    trace = [[p for i in order for p in tr[0][i]], [p for i in reversed(order) for p in tr[1][i]]]
    r_min = 1e9                                            # yolun en dar kıvrımı (eğrilik yarıçapı, px)
    for a in ang[:-1]:
        rp, dr = lap_r(a), lap_slope(a)
        d2 = LAP_AMP * LAP_LOBES ** 2 * math.cos(math.radians(LAP_LOBES * (a - LAP_PHASE)))
        kappa = abs(rp * rp + 2.0 * dr * dr - rp * d2) / (rp * rp + dr * dr) ** 1.5
        r_min = min(r_min, 1.0 / max(1e-12, kappa))
    _FOLDS["LAP"] = {"kind": "dna", "closed": not gap, "blobs": blobs, "atoms": atoms, "trace": trace, "lig": [],
                     "name": "DNA turu", "pdb": "1BNA"}
    STYLE["LAP"] = dict(LAP_STYLE, blob_r=STYLE_DEF["blob_r"] * s, k_cloud=LAP_K_CLOUD, sig_c=LAP_SIG_C * s, k_bb=LAP_K_BB,
                        sig_b=STYLE_DEF["sig_b"] * s, glow_r=8.0 * s)
    nc = int(length / 4.0)
    _LAP.update(bp=n_bp, turns=n_turns, s=s, length=length, step=step, twist_deg=math.degrees(twist), at=at, geo=geo, sequence=seq,
                half=(rho_blob + R_SITE) * s,              # yerleşimde turun yarı kalınlığı (px): en dıştaki leke + yarıçapı
                thick=2.0 * U["radius_max_A"] * s,         # görünen kalınlık (px): en dıştaki atomlar
                centre=[at(k * length / nc)[:2] for k in range(nc)], r_curve_min=r_min,
                n_blob=len(blobs), n_atom=len(atoms), gap=(gap[0], gap[-1]) if gap else None, bp_drawn=n_bp - len(gap),
                item={"ox": oc.CX, "oy": oc.CY, "et": r1.UP[0], "er": r1.UP[1], "s": 1.0, "rot": None, "tone": 1.0,
                      "r_item": 1e9})
    return _LAP


_RUNG_UNIT = {}


def rung_unit(base0):
    """Kalıptaki bir baz çiftinin basamağı, sarmalın kendi ekseninde (Å): (uç 0, uç 1, bölünme payı, P 0, P 1).
    base0: zincir 0'daki baz.

    Basamak, iki zincirin C1′ atomları (şekerin baza bağlandığı atom) arasındaki doğrudur: B-DNA'da her baz çiftinde aynı
    boydadır (kalıpta 10.23 Å; sarmalın eni bu yüzden sabittir). Uçları LAP_RUNGS["reach"] kadar uzatılır: basamak zincire
    değer. Eşleşme yerinde (pürinin N1'i ile pirimidinin N3'ü arasındaki hidrojen bağının ortası) iki tona bölünür."""
    key = (base0, LAP_RUNGS["reach"])
    if key not in _RUNG_UNIT:
        U = folds()["dna_unit"]
        bases = (base0, {"A": "T", "T": "A", "G": "C", "C": "G"}[base0])
        c1, hb, ph = [], [], []
        for st in (0, 1):
            sugar = {name: (hx, hy, hz) for (name, _el, hx, hy, hz) in U["strand"][st]}
            ring = {name: (hx, hy, hz) for (name, _el, hx, hy, hz) in U["base"][bases[st]][st]}
            c1.append(sugar["C1'"])
            ph.append(sugar["P"])
            hb.append(ring["N1" if bases[st] in "AG" else "N3"])
        d = [c1[1][k] - c1[0][k] for k in range(3)]
        ln = math.sqrt(sum(v * v for v in d))
        u = [v / ln for v in d]
        reach = LAP_RUNGS["reach"]
        mid = [0.5 * (hb[0][k] + hb[1][k]) for k in range(3)]
        tj = (sum((mid[k] - c1[0][k]) * u[k] for k in range(3)) + reach) / (ln + 2.0 * reach)
        _RUNG_UNIT[key] = (tuple(c1[0][k] - reach * u[k] for k in range(3)), tuple(c1[1][k] + reach * u[k] for k in range(3)),
                           max(0.25, min(0.75, tj)), ph[0], ph[1])
    return _RUNG_UNIT[key]


def lap_rungs():
    """DNA turunun basamakları ve fosfatları (LAP_LOOK = "rungs"). Yerleştirme lap() ile aynıdır: aynı kalıp, aynı adım,
    aynı dönüş, aynı perspektif (koordinatlar px; tuval merkezine göre x sağa, y yukarı, z izleyiciye). Baz çifti yandan
    görünürken basamak zincirden zincire uzanır; izleyiciye dönükken (iki zincirin üst üste geldiği yerde) kısalır —
    bükülmüş merdiven böyle okunur.
    Döner: (basamaklar, fosfatlar) — basamak: (uç 0, uç 1, bölünme payı 0–1, zincir 0'ın bazı, zincir 1'in bazı);
    fosfat: ((x, y, z), zincir)."""
    LP = lap()
    s, step, at = LP["s"], LP["step"], LP["at"]
    twist = math.radians(LP["twist_deg"])
    seq = LP["sequence"]
    comp = {"A": "T", "T": "A", "G": "C", "C": "G"}
    hidden = set(range(LP["gap"][0], LP["gap"][1] + 1)) if LP["gap"] else set()
    rungs, beads = [], []
    for i in range(LP["bp"]):
        if i in hidden:
            continue
        c, sn = math.cos(i * twist), math.sin(i * twist)
        sig0 = i * step

        def place(h):
            xh, yh = h[0] * c - h[1] * sn, h[0] * sn + h[1] * c
            X, Y, tx, ty, _a = at(sig0 + h[2] * s)
            f = 1.0 / (1.0 - yh * s / (CAM * LAP_CAM_R))
            return (X + ty * xh * s * f - oc.CX, oc.CY - (Y - tx * xh * s * f), yh * s)

        e0, e1, tj, p0, p1 = rung_unit(seq[i])
        rungs.append((place(e0), place(e1), tj, seq[i], comp[seq[i]]))
        beads += [(place(p0), 0), (place(p1), 1)]
    return rungs, beads


def draw_rungs(cv, key, it, rng, rungs, beads, q=1.0):
    """Çift sarmalın basamaklı görünüşü ("rungs": ara yol). key: "LAP" (DNA turu) ya da S2'nin bir parçası; rungs ve beads:
    lap_rungs biçiminde. q: parçanın ölçeği / turun ölçeği (S2 incelirken basamaklar küçülür ve söner). Geometri ilk
    görünüşle aynıdır; değişen yalnız neyin çizildiğidir:
      · iki zincir ayrı tonda: omurga lekeleri biraz ince, iz (P ve C4′'ten geçen eğri) üzerinde her fosfatta bir boncuk;
      · her baz çifti tek bir basamak: pürin yarısı açık, pirimidin yarısı koyu;
      · bazların mavi ışığı kısılır; baz atomlarından gelen doku noktaları çizilmez (yerlerini basamak noktaları alır).
    Öndeki parlak, arkadaki silik (draw_fold ile aynı kural). Döner: draw_fold ile aynı sayılar."""
    F, S, V = folds()[key], style(key), LAP_RUNGS
    s, tone = it["s"], it["tone"]
    ox, oy, et, er, r_item = it["ox"], it["oy"], it["et"], it["er"], it["r_item"]
    L = local_light(et, er)
    dark = tone ** 0.6

    def project(p):
        f = 1.0 / (1.0 - p[2] * s / (CAM * r_item))
        u, v = p[0] * s * f, p[1] * s * f
        return ox + u * et[0] + v * er[0], oy + u * et[1] + v * er[1], f

    blobs = F["blobs"]
    zs = [b[2] for b in blobs]
    zlo, zhi = min(zs) - 1.0, max(zs) + 1.0
    zr = max(1e-6, zhi - zlo)
    n = {"blob": 0, "cloud": 0, "bb": 0, "lig": 0}

    # gövdenin altındaki yumuşak ışık: her zincir kendi renginde
    if S["glow"] > 0 and V["glow"] > 0:
        for st, seg in enumerate(F["trace"]):
            gid = _glow_fill(V["strand"][st])
            for p in seg[::S["glow_every"]]:
                X, Y, f = project(p)
                cv.glow.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="{S["glow_r"] * s * f:.1f}" fill="url(#{gid})" '
                               f'opacity="{S["glow"] * tone * V["glow"]:.3f}"/>')

    # hacim öğeleri, arkadan öne. Sıra baz çifti başına dörttür: zincir 0 omurga, zincir 0 baz, zincir 1 omurga, zincir 1 baz
    lo, hi = S["off"]
    for i in sorted(range(len(blobs)), key=lambda k: blobs[k][2]):
        b = blobs[i]
        bb = b[4] == "b"
        haze = V["haze"][0 if bb else 1]
        if haze <= 0.0:
            continue
        nx, ny, nz = b[5]
        expo = max(0.0, min(1.0, (b[6] - lo) / (hi - lo)))
        lam = max(0.0, nx * L[0] + ny * L[1] + nz * L[2])
        face = max(0.0, min(1.0, 0.55 + 0.9 * nz))
        tv = 0.16 + 0.10 * (1.0 - expo) + expo * (0.08 + 0.72 * lam ** 1.2)
        vis = (0.35 + 0.65 * face) if expo > 0.2 else 0.55
        depth = (b[2] - zlo) / zr
        X, Y, f = project(b[:3])
        rad = S["blob_r"] * (0.85 + 0.05 * b[3]) * s * f * V["blob_r"][0 if bb else 1]
        col = V["strand"][(i % 4) // 2] if bb else DNA_BASE
        cv.blob.append(f'<circle cx="{X:.1f}" cy="{Y:.1f}" r="{rad * BLOB_SPREAD:.1f}" '
                       f'fill="url(#{_blob_fill(col, tv * (0.72 + 0.28 * depth) * dark)})" '
                       f'opacity="{S["blob_op"] * (0.62 + 0.50 * depth) * vis / 0.75 * haze:.2f}"/>')
        cv.n_blob += 1
        n["blob"] += 1

    dots = []                                              # (x, y, z, tür, renk, boy, ton): tür 0 iz, 1 basamak, 2 boncuk
    k_rung, t_rung, fade = V["k"] * q ** 0.4, V["tone"] * (0.70 + 0.30 * q), min(1.0, q ** 0.6)
    for (a, b, tj, base0, base1) in rungs:                 # basamak: eşit aralıklı noktalar; eşleşme yerinde iki ton
        m = max(1, int(round(math.dist(a[:2], b[:2]) / V["step"])))
        for j in range(m):
            t = (j + 0.5) / m
            col = V["base"][0 if (base0 if t < tj else base1) in "AG" else 1]
            dots.append((a[0] + (b[0] - a[0]) * t + rng.gauss(0.0, V["sig"]), a[1] + (b[1] - a[1]) * t + rng.gauss(0.0, V["sig"]),
                         a[2] + (b[2] - a[2]) * t, 1, col, k_rung, t_rung * (0.92 + 0.16 * rng.random())))
    kb, sig_b = S["k_bb"], S["sig_b"] * V["bb_sig"]
    closed = F.get("closed", False)
    for st, pts in enumerate(F["trace"]):                  # zincir izi: omurga boyunca biriken yoğunluk
        npt = len(pts)
        for i in range(npt if closed else npt - 1):
            if closed:
                p0, p1, p2, p3 = pts[i - 1], pts[i], pts[(i + 1) % npt], pts[(i + 2) % npt]
            else:
                p0, p1, p2, p3 = pts[max(0, i - 1)], pts[i], pts[i + 1], pts[min(npt - 1, i + 2)]
            m = _count(math.dist(p1, p2) * s * kb, rng)
            for j in range(m):
                c = catmull(p0, p1, p2, p3, (j + rng.random()) / m)
                dots.append((c[0] + rng.gauss(0.0, sig_b), c[1] + rng.gauss(0.0, sig_b), c[2] + rng.gauss(0.0, sig_b),
                             0, V["strand"][st], V["bb_k"], 0.0))
    if V["bead"] > 0.0 and q >= 0.45:                      # incelen sarmalda boncuk, zincir izinden ayırt edilmez olunca çizilmez
        for (p, st) in beads:
            dots.append((p[0], p[1], p[2], 2, V["strand"][st], V["bead"] * q ** 0.5, 0.0))
    dots.sort(key=lambda d: d[2])
    dot, opac = DOT["main"], OPAC["main"]
    t0, t1 = V["bb_tone"]
    for (x, y, z, kind, col, k, tv) in dots:
        X, Y, f = project((x, y, z))
        depth = max(0.0, min(1.0, (z - zlo) / zr))
        if kind == 1:
            cv.st.add(X, Y, dot * k * (0.70 + 0.70 * tv) * (0.85 + 0.30 * depth) * f,
                      shade(col, tv * (0.55 + 0.45 * depth), (0.70 + 0.40 * depth) * dark),
                      min(0.96, (0.30 + 0.70 * tv ** 0.6) * (0.70 + 0.35 * depth) * opac * fade))
            n["cloud"] += 1
        elif kind == 2:
            cv.st.add(X, Y, dot * k * (0.80 + 0.40 * depth) * f,
                      shade(col, 0.60 + 0.40 * depth ** 1.4, (0.84 + 0.28 * depth) * dark),
                      min(0.96, (0.42 + 0.58 * depth ** 1.2) * opac))
            n["bb"] += 1
        else:
            cv.st.add(X, Y, dot * k * (0.75 + 0.45 * depth) * f,
                      shade(col, t0 + (t1 - t0) * depth ** 1.6, (0.80 + 0.30 * depth) * dark),
                      min(0.96, (V["bb_op"] + (1.0 - V["bb_op"]) * depth ** 1.4) * opac))
            n["bb"] += 1
    return n


def complex_rungs(key, R, s):
    """Bir katının tuttuğu DNA parçasının basamak ve boncuk noktaları (draw_fold'un nokta biçiminde; koordinat Å, R ile
    döndürülmüş). Katıda atom adları yoktur; baz çiftleri iki zincirin baz lekelerinden bulunur: zincirler sırayla
    dizilidir ve ters yönlüdür (i. baz, öteki zincirin sondan i. bazıyla eşleşir). Basamak, iki bazın ağırlık
    merkezinden geçen doğrudur; uçları C1′ hizasına (RUNG_EXT) ve LAP_RUNGS["reach"] kadar uzatılır. Pürin, baz
    lekesinin atom sayısından tanınır (≥ 10). Boncuklar P atomlarının yerindedir. Kendi rastgele dizisini kullanır:
    halkanın öteki öğeleri etkilenmez."""
    F, V = folds()[key], LAP_RUNGS
    rng = random.Random(SEED + 13 + sum(ord(c) for c in key))
    q = s / lap()["s"]
    bases = [b for b in F["blobs"] if b[4] == "N"]
    half = len(bases) // 2
    step, sig = V["step"] / s, V["sig"] / s
    k_rung = V["k"] * q ** 0.4
    out = []
    for a, b in zip(bases[:half], reversed(bases[half:])):
        d = [b[k] - a[k] for k in range(3)]
        ln = math.sqrt(sum(v * v for v in d))
        if not 4.0 < ln < 7.5:                             # eşi olmayan uç ya da bozulmuş çift: basamak çizilmez
            continue
        u = [v / ln for v in d]
        pur_a, pur_b = a[3] >= 10, b[3] >= 10
        ea, eb = RUNG_EXT[0 if pur_a else 1] + V["reach"], RUNG_EXT[0 if pur_b else 1] + V["reach"]
        p0 = _rot(R, tuple(a[k] - ea * u[k] for k in range(3)))
        p1 = _rot(R, tuple(b[k] + eb * u[k] for k in range(3)))
        tj = RUNG_SPLIT if pur_a else 1.0 - RUNG_SPLIT
        m = max(1, int(round(math.dist(p0[:2], p1[:2]) / step)))
        for j in range(m):
            t = (j + 0.5) / m
            col = V["base"][0 if (pur_a if t < tj else pur_b) else 1]
            out.append((p0[0] + (p1[0] - p0[0]) * t + rng.gauss(0.0, sig), p0[1] + (p1[1] - p0[1]) * t + rng.gauss(0.0, sig),
                        p0[2] + (p1[2] - p0[2]) * t, V["tone"] * (0.92 + 0.16 * rng.random()), col, k_rung, 1.0))
    if V["bead"] > 0.0:
        for (e, x, y, z, _bi) in F["atoms"]:
            if e == "P":
                p = _rot(R, (x, y, z))
                out.append((p[0], p[1], p[2], -2.0, DNA_BB, V["bead"] * q ** 0.5, 1.0))
    return out


def set_lap_look(name):
    """DNA'nın görünüşünü seç (LAP_LOOKS) ve R2'nin çizilmiş katmanını unut. Yerleşim ve geometri değişmez. DNA turu ve
    katıların DNA parçaları kendi rastgele dizilerini kullandığı için halkanın öteki öğeleri aynı kalır. S2 ipliği
    owl_threads'te çizilir: görünüşü bütün posterde değiştirmek için owl_build.set_dna kullanılır (iplikleri de unutur)."""
    global LAP_LOOK
    if name not in LAP_LOOKS:
        raise ValueError(f"bilinmeyen DNA görünüşü: {name!r} ({', '.join(LAP_LOOKS)})")
    if name != LAP_LOOK:
        LAP_LOOK = name
        for cache in (_BUILT, _GRADS, _GLOWS):
            cache.clear()


def view_point(key):
    """Yakın plan için öğe olmayan bir görüş noktası (tuval birimi): "DNA" turun bir yeri (LAP düzeninde),
    "COPIES" küçük kopyalara kalan koy; ötekiler bandın ortası."""
    if key in ("DNA", "LAP") and LAYOUT == "LAP":
        return oc.pol(lap_r(LAP_VIEW_DEG), LAP_VIEW_DEG)
    if key == "COPIES":
        return oc.pol(oc.mid(K_RING) + 14.0, LAP_LABEL[2])
    return oc.pol(oc.mid(K_RING), LAP_VIEW_DEG)


def _fit_lap(pts, a, s0, zones):
    """LAP düzeninde öğenin ölçeği ve merkez yarıçapı. Engeller: bandın kenarları, grid yazıları ve DNA turu.
    Öğe koyun ekseninde durur; en dar boşluğu en geniş yapan yarıçap seçilir. Taban ölçek sığmıyorsa sığan en
    büyük ölçek ikiye bölerek bulunur. pts: [(x, y)] Å. Döner: (ölçek, yarıçap, boşluk)."""
    LP = lap()
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    near = [z for z in zones if r1._ang_overlap(a - 34.0, a + 34.0, z["a"][0], z["a"][1])]
    pts = pts[::max(1, len(pts) // 260)]
    rp = lap_r(a)
    lo_rc, hi_rc = (rp, r_out - EDGE) if rp < oc.mid(K_RING) else (r_in + EDGE, rp)      # dış koy / iç koy

    def best_at(s):
        rho = R_SITE * s
        need = LP["half"] + rho + LAP_GAP
        best, rc = (-1e9, lo_rc), lo_rc
        while rc <= hi_rc:
            slack = 1e9
            for x, y in pts:
                X, Y = x * s, y * s
                r = math.hypot(rc + Y, X)
                th = a + math.degrees(math.atan2(X, rc + Y))
                slack = min(slack, r - rho - (r_in + EDGE), (r_out - EDGE) - (r + rho), lap_dist(r, th) - need)
                for z in near:
                    if z["r"][0] - rho - ZGAP - 1.0 < r < z["r"][1] + rho + ZGAP + 1.0:
                        slack = min(slack, r1.zone_gap(z, r, th) - rho - ZGAP)
                if slack < best[0]:
                    break
            if slack > best[0]:
                best = (slack, rc)
            rc += 1.0
        return best

    b = best_at(s0)
    if b[0] >= 0.0:
        return s0, b[1], b[0]
    lo, hi = 0.25 * s0, s0
    for _ in range(9):
        mid = 0.5 * (lo + hi)
        if best_at(mid)[0] >= 0.0:
            lo = mid
        else:
            hi = mid
    b = best_at(lo)
    return lo, b[1], b[0]


def _labels_lap(gz, fits):
    """LAP düzeninde etiketler öğeler yerleştikten sonra konur ve hiçbir öğeyi küçültmez (yazılar silinecek).
    Dış koydaki öğenin etiketi dış kenarda, iç koydakinin iç kenarda durur. Her metin seçeneği için sırayla
    denenir: öğenin ekseninde ortalı; olmazsa öğenin saat yönündeki yanında (koyun köşesi); olmazsa öteki yanında;
    olmazsa koy boyunca en yakın boş yer. Kenar dolu ise etiket öğe ile DNA arasında yüzer; o da olmazsa kenarda
    daha dar açıklıkla denenir. Hiçbiri sığmazsa etiket kendi öğesinin üstüne biner (forced listesine girer);
    başka bir yazının üstüne hiçbir zaman konmaz.
    fits: {anahtar: (açı, ölçek, yarıçap, noktalar Å)}. Döner: (Texts, plan, zorlananlar)."""
    LP = lap()
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    cap = grid.CAP * F_ITEM
    bands = {"outer": (r_out - ITEM_GAP - cap, r_out - ITEM_GAP), "inner": (r_in + ITEM_GAP, r_in + ITEM_GAP + cap)}
    T, plan, forced, zones = grid.Texts(), [], [], list(gz)
    polar = {}                                              # öğe başına (açı, nokta yarıçapı, [(r, açı farkı°)])
    for key, (a, s, rc, pts) in fits.items():
        thin = pts[::max(1, len(pts) // 400)]
        polar[key] = (a, R_SITE * s, [(math.hypot(rc + y * s, x * s), math.degrees(math.atan2(x * s, rc + y * s)))
                                      for x, y in thin])

    def blocked(band, lo, hi, pad_px=LABEL_PAD):
        """lo..hi (derece) yayında bandı dolduranların kümesi: "yazı", "DNA" ya da bir öğenin anahtarı. Boşsa boş küme.
        pad_px: öteki yazılara bırakılan açıklık."""
        hit = set()
        r_mid = 0.5 * (band[0] + band[1])
        pad = math.degrees(pad_px / r_mid)
        for z in zones:
            if (z["r"][0] < band[1] + ZGAP and band[0] - ZGAP < z["r"][1]
                    and r1._ang_overlap(lo - pad, hi + pad, z["a"][0], z["a"][1])):
                hit.add("yazı")
                break
        m = max(4, int((hi - lo) / 1.5))
        for k in range(m + 1):
            aa = lo + (hi - lo) * k / m
            if min(lap_dist(band[0], aa), lap_dist(band[1], aa)) < LP["half"] + ZGAP:
                hit.add("DNA")
                break
        for key, (a0, rho, P) in polar.items():
            if abs((0.5 * (lo + hi) - a0 + 180.0) % 360.0 - 180.0) > 60.0:
                continue
            for (r, th) in P:
                if band[0] - ZGAP - rho < r < band[1] + ZGAP + rho:
                    pad_i = math.degrees((rho + ZGAP) / r)
                    d = (a0 + th - lo) % 360.0
                    if d < (hi - lo) + pad_i or d > 360.0 - pad_i:
                        hit.add(key)
                        break
        return hit

    def put(key, text, side, band, upper, lo, span):
        r_base = band[0] if upper else band[1]
        T.arc(f"r2-{key}", text, r_base, lo if upper else lo + span, "start", F_ITEM, oc.INK, mono=True,
              spacing=ITEM_SPACING, opacity=ITEM_OPACITY, inward=not upper)
        zones.append({"key": f"r2-{key}", "r": band, "a": (lo, lo + span), "text": text})
        plan.append({"key": key, "text": text, "side": side, "upper": upper, "r_base": r_base, "band": band,
                     "lo": lo, "span": span})

    scan = sorted((k * 0.5 for k in range(-64, 65)), key=abs)       # koy boyunca tarama: eksene en yakın yer önce
    fine = sorted((k * 0.125 for k in range(-256, 257)), key=abs)
    near = sorted((k * 0.5 for k in range(-12, 13)), key=abs)
    for n_item, (key, texts, a, _tier, _tilt) in enumerate(MAIN):
        side = "outer" if lap_r(a) < oc.mid(K_RING) else "inner"
        upper = 180.0 < a < 360.0
        a0, rho, P = polar[key]
        r_lo, r_hi = min(r for r, _th in P) - rho, max(r for r, _th in P) + rho
        # yüzen bant: öğe ile DNA arasında, öğenin hemen üstünde (iç koy) ya da altında (dış koy)
        fl = ((r_hi + LABEL_PAD, r_hi + LABEL_PAD + cap) if side == "inner" else (r_lo - LABEL_PAD - cap, r_lo - LABEL_PAD))
        tried, done = [], False
        for band, name, pad_px, offs in ((bands[side], side, LABEL_PAD, scan), (fl, "float", LABEL_PAD, near),
                                         (bands[side], side, 0.5 * LABEL_PAD, fine), (bands[side], side, 0.25 * LABEL_PAD, fine)):
            r_base = band[0] if upper else band[1]
            own = [th for (r, th) in P if band[0] - ZGAP - rho < r < band[1] + ZGAP + rho]      # öğenin banda giren kısmı
            pad_i = math.degrees((rho + ZGAP + pad_px) / r_base)
            for text in texts:
                span = math.degrees(grid.text_len(text, F_ITEM, ITEM_SPACING, mono=True) / r_base)
                cands = []
                if n_item == 0 and name != "float":         # kanonik öğe: omurga çentiğinin sağ köşesi
                    t0 = math.degrees(math.asin(grid.LABEL_X / r_base))
                    cands.append(a + max(t0, (max(own) + pad_i) if own else t0))
                cands.append(a - span / 2.0)
                if own:
                    cands += [a + max(own) + pad_i, a + min(own) - pad_i - span]
                cands += [a + o - span / 2.0 for o in offs]
                for lo in cands:
                    hit = blocked(band, lo, lo + span, pad_px)
                    if not hit:
                        put(key, text, name, band, upper, lo, span)
                        done = True
                        break
                    tried.append((text, span, lo, hit, name, band))
                if done:
                    break
            if done:
                break
        if not done:                                        # boş yer yok: yalnız kendi öğesine binen yer; yazıya asla binmez
            pick = next((t for t in tried if t[3] <= {key}), None) or next((t for t in tried if "yazı" not in t[3]), None)
            if pick:
                put(key, pick[0], pick[4], pick[5], upper, pick[2], pick[1])
            forced.append(key)

    # turun kendi etiketi: boş kalan koyda, koyun eksenine en yakın boş yerde
    key, texts, a = LAP_LABEL
    side = "outer" if lap_r(a) < oc.mid(K_RING) else "inner"
    band = bands[side]
    upper = 180.0 < a < 360.0
    r_base = band[0] if upper else band[1]
    for text in texts:
        span = math.degrees(grid.text_len(text, F_ITEM, ITEM_SPACING, mono=True) / r_base)
        lo = next((a + o - span / 2.0 for o in scan if not blocked(band, a + o - span / 2.0, a + o + span / 2.0)), None)
        if lo is not None:
            put(key, text, side, band, upper, lo, span)
            break
    return T, plan, forced


def fade(rr):
    """Arka planın yoğunluk çarpanı (0..1) ve ölçek çarpanı: iç sınırın gerisinden belirir, dış sınırı aşarak söner."""
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    if rr < r_in + FADE_IN:
        d = max(0.0, min(1.0, (rr - (r_in - BLEED_IN)) / (FADE_IN + BLEED_IN)))
        return d * d * (3.0 - 2.0 * d), 1.0
    if rr > r_out - 8.0:
        d = max(0.0, min(1.0, (r_out + BLEED_OUT - rr) / (BLEED_OUT + 8.0)))
        return d * d * (3.0 - 2.0 * d), 0.45 + 0.55 * d
    return 1.0, 1.0


_LAYOUT = {}


def layout():
    """Bütün yerleşim: yazılar, ön plan, orta plan, arka plan, pus. Bir kez hesaplanır (LAYOUT'a göre)."""
    if not _LAYOUT:
        _layout_lap()
    return _LAYOUT


def _tag_spot(it, key, parts, color, opacity, zones, taken):
    """Bir öğenin dışında ya da içinde küçük etikete yer ara; bulunursa etiketi döndür (zones'a eklemez)."""
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    cap = grid.CAP * F_TAG
    length = sum(len(t) * ((F_TAG if lvl == 0 else TAG_SMALL) * 0.602 + TAG_SPACING) for t, lvl in parts)
    rc, aa = oc.to_polar(it["ox"], it["oy"])
    upper = 180.0 < aa < 360.0
    for side in (1, -1):
        band = ((rc + it["R"] + TAG_PAD, rc + it["R"] + TAG_PAD + cap) if side > 0
                else (rc - it["R"] - TAG_PAD - cap, rc - it["R"] - TAG_PAD))
        if band[0] < r_in + 4.0 or band[1] > r_out - 4.0:
            continue
        r_base = band[0] if upper else band[1]
        span = math.degrees(length / r_base)
        z = {"key": f"r2-tag-{key}", "r": band, "a": (aa - span / 2, aa + span / 2),
             "text": "".join(t for t, _l in parts)}
        if any(o["r"][0] < band[1] + 3 and band[0] - 3 < o["r"][1] and
               r1._ang_overlap(z["a"][0] - 1, z["a"][1] + 1, o["a"][0], o["a"][1]) for o in zones):
            continue
        probe = [oc.pol(0.5 * (band[0] + band[1]), aa + span * (f - 0.5)) for f in (0.0, 0.25, 0.5, 0.75, 1.0)]
        if any(taken.hit(px, py, 0.5 * cap + 2.0, 40.0) for px, py in probe):
            continue
        return {"zone": z, "r_base": r_base, "a": aa, "span": span, "upper": upper, "parts": parts,
                "color": color, "opacity": opacity}
    return None


def _ambient(rng, moat, items):
    """Arka plan (moleküler kalabalık) ve pus. Yazıların altından da geçer; sınırlarda belirir ve söner.
    Çok küçük proteinler items listesine eklenir. Döner: (crowd, small, ions, amb_keys, haze)."""
    FD = folds()
    mols = r1.molecules()
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    fold_scale = AMB_FOLD_SCALE_LAP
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

    def weighted(table):
        keys, w = [k for k, _w in table], [w for _k, w in table]
        return rng.choices(keys, w)[0]

    amb_keys = {}
    crowd = []
    for _ in range(CROWD_N):                                   # odak dışı proteinler
        rad0 = rng.uniform(*CROWD_R)
        got = place(rad0 * 0.72, 40)
        if not got:
            continue
        x, y, shrink = got
        rad = rad0 * shrink
        th = rng.random() * 2.0 * math.pi
        ell = rng.uniform(0.25, 0.75) * rad                    # iki-üç leke yan yana: uzunca, düzensiz bir gövde
        parts = [(0.0, 0.0, rad, 1.0), (math.cos(th) * ell, math.sin(th) * ell, rad * rng.uniform(0.55, 0.80), 0.85)]
        if rng.random() < 0.55:
            th2 = th + rng.uniform(1.6, 4.0)
            parts.append((math.cos(th2) * ell * 0.9, math.sin(th2) * ell * 0.9, rad * rng.uniform(0.45, 0.70), 0.75))
        crowd.append({"x": x, "y": y, "parts": parts, "col": BODY[weighted(CROWD_COL)],
                      "op": rng.uniform(*CROWD_OP) * (0.55 + 0.45 * shrink),
                      "glint": [(rng.gauss(0.0, 0.45) * rad, rng.gauss(0.0, 0.45) * rad, rng.random()) for _g in range(rng.randint(2, 5))]})
    for _ in range(AMB_FOLD_N):                                # çok küçük proteinler
        key = weighted(AMB_FOLD)
        s0 = rng.uniform(*fold_scale)
        got = place(0.5 * FD[key]["size_A"] * s0 * 0.80, 60)
        if not got:
            continue
        x, y, shrink = got
        items.append({"tier": "amb", "key": key, "ox": x, "oy": y, "et": r1.UP[0], "er": r1.UP[1], "s": s0 * shrink,
                      "rot": r1.rot_random(rng), "tone": rng.uniform(*AMB_TONE) + 0.10,
                      "r_item": 0.5 * FD[key]["size_A"] * s0 * shrink})
        amb_keys[key] = amb_keys.get(key, 0) + 1
    small = []
    for _ in range(AMB_MOL_N):                                 # R1'in molekülleri, on kat küçülmüş
        key = weighted(AMB_MOL)
        s0 = rng.uniform(*AMB_MOL_SCALE)
        span = FD["ATP"]["size_A"] if key == "ATP" else mols[key]["span_A"]
        got = place(max(AMB_SPACING * 0.5, 0.5 * span * s0), 40)
        if not got:
            continue
        x, y, shrink = got
        small.append({"key": key, "x": x, "y": y, "s": s0 * shrink, "rot": r1.rot_random(rng),
                      "tone": rng.uniform(*AMB_TONE) + 0.18})
        amb_keys[key] = amb_keys.get(key, 0) + 1
    ions = []
    for _ in range(AMB_ION_N):
        key = weighted(AMB_ION)
        got = place(AMB_SPACING * 0.5, 40)
        if not got:
            continue
        x, y, shrink = got
        ions.append({"key": key, "x": x, "y": y, "k": shrink, "tone": rng.uniform(*AMB_TONE) + 0.25})
        amb_keys[key] = amb_keys.get(key, 0) + 1

    # --- pus: su. Sınırların ötesine de taşar; öğelerin çevresindeki ince boşluğa girmez.
    haze = []
    guard = 0
    while len(haze) < HAZE_N and guard < HAZE_N * 30:
        guard += 1
        rr = math.sqrt(rng.random() * (hi_r ** 2 - lo_r ** 2) + lo_r ** 2)
        dens, shrink = fade(rr)
        if rng.random() > dens:
            continue
        x, y = oc.pol(rr, rng.random() * 360.0)
        if abs(x - oc.CX) < SPINE_CLEAR - 4.0 and y < oc.CY:
            continue
        if moat.hit(x, y, 0.0, 60.0):
            continue
        haze.append((x, y, rng.uniform(*HAZE_R) * (0.7 + 0.3 * shrink), "H" if rng.random() < 0.2 else "O",
                     rng.uniform(*HAZE_V), rng.uniform(*HAZE_OP)))
    return crowd, small, ions, amb_keys, haze


def _finish_layout(T, plan, zones, items, n_sec, tags, ambient, **more):
    crowd, small, ions, amb_keys, haze = ambient
    sec_keys = {}
    for it in items:
        if it["tier"] == "sec":
            sec_keys[it["key"]] = sec_keys.get(it["key"], 0) + 1
    _LAYOUT.update(T=T, plan=plan, zones=zones, items=items, n_sec=n_sec, small=small, ions=ions, haze=haze,
                   crowd=crowd, tags=tags, sec_keys=sec_keys, amb_keys=amb_keys,
                   n_amb=sum(1 for it in items if it["tier"] == "amb") + len(small) + len(ions) + len(crowd), **more)


def _layout_lap():
    """LAP düzeni: halkayı dolanan DNA, koylarda ana öğeler, boşluklarda kütle payına göre küçük kopyalar."""
    FD = folds()
    LP = lap()
    rng = random.Random(SEED)
    r_in, r_out = oc.inner(K_RING), oc.outer(K_RING)
    gz = [z for z in grid.label_zones() if z["r"][0] < r_out and z["r"][1] > r_in]
    items, taken, moat = [], r1._Hash(24.0), r1._Hash(24.0)

    def footprint(pts, ox, oy, et, er, s, tag, rad, moat_r):
        step = max(1, len(pts) // 500)
        for (x, y) in pts[::step]:
            X, Y = ox + x * s * et[0] + y * s * er[0], oy + x * s * et[1] + y * s * er[1]
            taken.add(X, Y, rad, tag)
            moat.add(X, Y, moat_r, tag)

    # --- DNA turu: yerini ayır (ekseni boyunca daireler)
    for (x, y) in LP["centre"]:
        taken.add(x, y, LP["half"], "LAP")
        moat.add(x, y, LP["half"] + (MOAT - R_SITE) * LP["s"], "LAP")

    # --- ön plan: dokuz öğe koyların ekseninde. Engeller: bant kenarı, grid yazıları, DNA. Etiketler sonra konur.
    fit = {}
    for key, _texts, a, tier, tilt in MAIN:
        rot = r1.rot_z(math.radians(tilt)) if tilt else None
        pts = sites_of(key, rot)
        fit[key] = [rot, pts, *_fit_lap(pts, a, base_scale(key, tier), gz)]
    # boy sırası korunur (OWL_SPEC §6.1): koya sığsın diye küçülen bir öğeden küçük olan, ondan büyük çizilmez
    mains = sorted((m for m in MAIN if m[3] == "main"), key=lambda m: -FD[m[0]]["size_A"])
    for big, small in zip(mains, mains[1:]):
        cap = FD[big[0]]["size_A"] * fit[big[0]][2]
        if FD[small[0]]["size_A"] * fit[small[0]][2] > cap:
            rot, pts = fit[small[0]][:2]
            fit[small[0]] = [rot, pts, *_fit_lap(pts, small[2], cap / FD[small[0]]["size_A"], gz)]
    for key, _texts, a, tier, tilt in MAIN:
        rot, pts, s, rc, slack = fit[key]
        et, er = r1.frame(a)
        ox, oy = oc.pol(rc, a)
        footprint(pts, ox, oy, et, er, s, key, R_SITE * s, MOAT * s)
        items.append({"tier": tier, "key": key, "ox": ox, "oy": oy, "et": et, "er": er, "s": s, "rot": rot,
                      "a": a, "rc": rc, "slack": slack, "tone": DIM_TONE if tier == "dim" else 1.0,
                      "r_item": 0.5 * FD[key]["size_A"] * s})
    T, plan, forced = _labels_lap(gz, {m[0]: (m[2], fit[m[0]][2], fit[m[0]][3], fit[m[0]][1]) for m in MAIN})
    zones = gz + T.zones

    # --- orta plan: küçük kopyalar boşluklara; adetler kütle payından (SECONDARY). Büyükler önce yerleşir
    # (yer bulmaları daha zor), sonra serbest ATP ve Ca2+. Kopyanın ölçeği ana öğeninkine bağlıdır.
    ref = {it["key"]: it["s"] / (DIM_SCALE if it["tier"] == "dim" else 1.0) for it in items}
    todo = [k for k, n in SECONDARY for _ in range(n) if k not in ("Ca", "ATP")]
    todo.sort(key=lambda k: -FD[k]["size_A"] * ref[k])
    small = [k for k, n in SECONDARY for _ in range(n) if k in ("ATP", "Ca")]
    first = [k for k in ("ATP", "Ca") if k in small]           # birer tane en başta: yanına küçük etiket sığan bir yere
    for k in first:
        small.remove(k)
    todo = first + todo + small
    n_sec, shrunk, tags = 0, 0, []
    for n_item, key in enumerate(todo):
        want_tag = next((t for t in TAGS if t[0] == key), None) if n_item < len(first) else None
        u = rng.random()
        tone = SEC_TONE[0] + (SEC_TONE[1] - SEC_TONE[0]) * u
        placed = False
        for n_shrink, shrink in enumerate(LAP_SEC_SHRINK):
            if key == "Ca":
                rad_A = r1.ion_radius("Ca")
                s = 3.4 + 1.6 * u                              # px/Å: iyon küçük ama iplik görünür kalmalı
                rad, mrad = rad_A * s * 1.2, rad_A * s * 1.2 + 3.0
                shapes = [(None, [(0.0, 0.0)], 0.0, [(0.0, 0.0)])]
            else:
                lo, hi = SEC_SCALE_KEY.get(key, SEC_SCALE)
                s = (ATP_SCALE if key == "ATP" else ref[key]) * (lo + (hi - lo) * u) * shrink
                rad = (1.6 if key == "ATP" else R_SITE) * s
                mrad = (2.2 if key == "ATP" else MOAT) * s
                shapes = []                                    # rastgele duruşlar: (dönme, noktalar, kapsayan yarıçap, seyrek noktalar)
                for _ in range(LAP_SEC_ROTS):
                    rot = r1.rot_random(rng)
                    pts = sites_of(key, rot)
                    shapes.append((rot, pts, max(math.hypot(x, y) for x, y in pts) * s, pts[::max(1, len(pts) // 120)]))
            lo_r, hi_r = r_in + EDGE + rad, r_out - EDGE - rad
            gap = SEC_GAP
            for n_try in range(LAP_SEC_TRIES):
                rot, pts, r_box, thin = shapes[n_try % len(shapes)]
                R = r_box + rad
                rr = math.sqrt(rng.random() * (hi_r ** 2 - lo_r ** 2) + lo_r ** 2)
                aa = rng.random() * 360.0
                if lap_dist(rr, aa) < LP["half"] + gap + rad:                  # merkez DNA'nın içinde ya da dibinde
                    continue
                x, y = oc.pol(rr, aa)
                if abs(x - oc.CX) < SPINE_CLEAR + R and y < oc.CY:
                    continue
                if taken.hit(x, y, rad + gap, rad + gap + 30.0):
                    continue
                xy = [(x + px * s, y - py * s) for (px, py) in thin]
                if any(not (lo_r <= math.hypot(X - oc.CX, Y - oc.CY) <= hi_r) for (X, Y) in xy):
                    continue
                if any(r1.in_zone(zones, X, Y, rad + ZGAP) for (X, Y) in xy):
                    continue
                if any(taken.hit(X, Y, rad + gap, rad + gap + 30.0) for (X, Y) in xy):
                    continue
                if want_tag:                                   # etiketin yeri şimdi ayrılır; sonraki kopyalar oraya girmez
                    tag = _tag_spot({"ox": x, "oy": y, "R": R}, *want_tag, zones, taken)
                    if tag is None:
                        continue
                    tags.append(tag)
                    zones.append(tag["zone"])
                n_sec += 1
                shrunk += 1 if n_shrink else 0
                footprint(pts, x, y, r1.UP[0], r1.UP[1], s, key, rad, mrad)
                items.append({"tier": "sec", "key": key, "ox": x, "oy": y, "et": r1.UP[0], "er": r1.UP[1], "s": s,
                              "rot": None if key == "Ca" else rot, "tone": tone,
                              "r_item": rad if key == "Ca" else 0.5 * FD[key]["size_A"] * s, "R": R})
                placed = True
                break
            if placed or key == "Ca":
                break

    _finish_layout(T, plan, zones, items, n_sec, tags, _ambient(rng, moat, items),
                   lap=LP, forced=forced, sec_shrunk=shrunk, sec_want=dict(SECONDARY))

    # --- dikiş (owl_seam): halkalar arası ipliklerin yolu. Yerleşim yukarıda dikişsiz hâliyle kurulur (düzen
    # ve rastgele dizi aynı kalır); sonra yalnız yola düşen küçük kopyalar başka bir boşluğa taşınır, yoldaki arka
    # plan öğeleri çıkarılır.
    discs = seam.corridor("S1") + seam.corridor("S2")
    tagged = {(round(t["a"], 3)) for t in tags}
    srng = random.Random(SEED + 23)
    moved, dropped = [], []
    cand = []                                                  # aday yerler: bant içinde rastgele noktalar (kendi dizisiyle)
    for _ in range(9000):
        cand.append((math.sqrt(srng.random() * ((r_out - EDGE) ** 2 - (r_in + EDGE) ** 2) + (r_in + EDGE) ** 2), srng.random() * 360.0))
    for it in [i for i in items if i["tier"] == "sec" and seam.hit(i["ox"], i["oy"], i["R"], discs)]:
        key, s = it["key"], it["s"]
        if round(oc.to_polar(it["ox"], it["oy"])[1], 3) in tagged:
            continue                                           # etiketli kopya yerinde kalır (etiketi oraya göre kondu)
        pts = [(0.0, 0.0)] if key == "Ca" else sites_of(key, it["rot"])
        thin = pts[::max(1, len(pts) // 120)]
        order = sorted(cand, key=lambda q: math.dist(oc.pol(q[0], q[1]), (it["ox"], it["oy"])))          # en yakın uygun boşluk
        spot = None
        for shrink in ((1.0,) if key in ("Ca", "ATP") else LAP_SEC_SHRINK):          # yer bulamayan kopya küçülerek yeniden dener
            s, R = it["s"] * shrink, it["R"] * shrink
            rad = it["r_item"] if key == "Ca" else (1.6 if key == "ATP" else R_SITE) * s
            mrad = rad + 3.0 if key == "Ca" else (2.2 if key == "ATP" else MOAT) * s
            lo_r, hi_r = r_in + EDGE + rad, r_out - EDGE - rad
            for (rr, aa) in order:
                if not (lo_r <= rr <= hi_r) or lap_dist(rr, aa) < LP["half"] + SEC_GAP + rad:
                    continue
                x, y = oc.pol(rr, aa)
                if abs(x - oc.CX) < SPINE_CLEAR + R and y < oc.CY:
                    continue
                if seam.hit(x, y, R + 4.0, discs) or taken.hit(x, y, rad + SEC_GAP, rad + SEC_GAP + 30.0):
                    continue
                xy = [(x + px * s, y - py * s) for (px, py) in thin]
                if any(not (lo_r <= math.hypot(X - oc.CX, Y - oc.CY) <= hi_r) for (X, Y) in xy):
                    continue
                if any(r1.in_zone(zones, X, Y, rad + SEAM_LABEL_GAP) for (X, Y) in xy):    # bir yazının dibine de oturmaz (yanlış etiket gibi durmasın)
                    continue
                if any(taken.hit(X, Y, rad + SEC_GAP, rad + SEC_GAP + 30.0) for (X, Y) in xy):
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
            it["s"], it["R"], it["r_item"] = s, R, it["r_item"] * shrink
            _LAYOUT["sec_shrunk"] += 1
        it["ox"], it["oy"] = spot
        footprint(pts, spot[0], spot[1], r1.UP[0], r1.UP[1], s, key, rad, mrad)
        discs.append((spot[0], spot[1], it["R"]))
    gone = seam.sweep(_LAYOUT, discs, sec=False, n_amb_lists=("small", "ions", "crowd"))
    _LAYOUT["seam"] = {"moved": moved, "dropped": dropped, "swept": gone}


def label_zones():
    """R2 etiketlerinin kapladığı halka dilimleri (owl_check çakışma denetimi için)."""
    L = layout()
    return L["T"].zones + [t["zone"] for t in L["tags"]]


def _tag_svg(k, t):
    pad = t["span"] * 0.5 + 3.0
    if t["upper"]:
        d = oc.arc_path(t["r_base"], t["a"] - pad, t["a"] + pad)
    else:
        d = oc.arc_path(t["r_base"], t["a"] + pad, t["a"] - pad)
    body, shift = "", 0.0
    for text, lvl in t["parts"]:
        want = -0.36 * F_TAG * lvl
        size = F_TAG if lvl == 0 else TAG_SMALL
        body += f'<tspan dy="{oc.num(want - shift)}" font-size="{oc.num(size)}">{oc.esc(text)}</tspan>'
        shift = want
    head = f'<text font-family="{oc.FONT_MONO}" font-size="{F_TAG}" letter-spacing="{TAG_SPACING}" text-anchor="middle"'
    tp = f'><textPath xlink:href="#t-r2-tag{k}" startOffset="50%" text-anchor="middle">{body}</textPath></text>'
    return (f'<path id="t-r2-tag{k}" d="{d}"/>',
            f'{head} fill="{grid.HALO}" stroke="{grid.HALO}" stroke-width="4" stroke-linejoin="round" opacity="0.78"{tp}',
            f'{head} fill="{t["color"]}" opacity="{t["opacity"]}"{tp}')


# ------------------------------------------------------------------ çizim
_BUILT = {}


def _build():
    """Katmanı bir kez kur: gradyan tanımları çizim sırasında toplandığı için defs() de bunu kullanır."""
    if _BUILT:
        return _BUILT
    L = layout()
    FD = folds()
    mols = r1.molecules()
    rng = random.Random(SEED + 7)
    stats = {"main": 0, "dim": 0, "sec": 0, "amb": 0, "blob": 0}
    per_item = {}
    Q = ostyle.of(K_RING)                                       # çizim hâli: A'da bütün çarpanlar 1
    ostyle.DRAWN[(K_RING, "adsiz")] = len(L["crowd"]) if Q["crowd"] else 0
    cv_amb, cv_sec = Canvas(), Canvas()
    oc.Stipple.count(K_RING, "start")
    oc.Stipple.count(K_RING, "su")
    for (x, y, r, el, v, op) in L["haze"]:
        cv_amb.st.add(x, y, r, r1.shade(el, v, 0.62), op * Q["haze"])
    oc.Stipple.count(K_RING, "diger")
    for m in L["small"]:                                       # R1'in molekülleri: ağır atom başına bir-iki nokta
        if m["key"] == "ATP":
            atoms = [(e,) + _rot(m["rot"], (x, y, z)) for (e, x, y, z) in FD["ATP"]["atoms"]]
        else:
            atoms = [(a["el"],) + _rot(m["rot"], a["p"]) for a in mols[m["key"]]["atoms"] if a["el"] != "H"]
        stats["amb"] += draw_small(cv_amb, atoms, m["x"], m["y"], r1.UP[0], r1.UP[1], m["s"], 0.0, rng,
                                   tone=m["tone"], dot=DOT["amb"], opac=Q["small"])
    for c in (L["crowd"] if Q["crowd"] else ()):               # odak dışı proteinler: yumuşak lekeler + birkaç parıltı (adsız: B ve C'de yok)
        gid = _glow_fill(c["col"])
        for (dx, dy, rad, k) in c["parts"]:
            cv_amb.glow.append(f'<circle cx="{c["x"] + dx:.1f}" cy="{c["y"] + dy:.1f}" r="{rad * 1.35:.1f}" '
                               f'fill="url(#{gid})" opacity="{c["op"] * k:.3f}"/>')
        for (dx, dy, v) in c["glint"]:
            cv_amb.st.add(c["x"] + dx, c["y"] + dy, 0.55 + 0.35 * v, shade(c["col"], 0.55 + 0.35 * v, 0.9), 0.35 + 0.35 * v)
        stats["amb"] += len(c["parts"]) + len(c["glint"])
    for q in L["ions"]:
        cv_amb.st.add(q["x"], q["y"], 2.6 * q["k"], r1.shade(q["key"], 0.55, 0.8), 0.14 * Q["ion"])
        cv_amb.st.add(q["x"], q["y"], 1.7 * q["k"], r1.shade(q["key"], 0.70, 0.9), 0.30 * Q["ion"])
        cv_amb.st.add(q["x"], q["y"], 0.95 * q["k"], r1.shade(q["key"], 0.85 * q["tone"] + 0.25, 1.0), 0.90 * Q["ion"])
        stats["amb"] += 3
    groups = []
    if LAYOUT == "LAP":                                        # DNA turu: ön planın ilk grubu; kendi rastgele dizisiyle
        cv = Canvas()
        if LAP_LOOK == "rungs":
            c = draw_rungs(cv, "LAP", L["lap"]["item"], random.Random(SEED + 11), *lap_rungs())
        else:
            c = draw_fold(cv, "LAP", L["lap"]["item"], random.Random(SEED + 11), "main")
        stats["main"] += c["cloud"] + c["bb"]
        stats["blob"] += c["blob"]
        per_item["DNA"] = c["cloud"] + c["bb"] + c["blob"]
        groups.append("\n".join(['<g id="R2-DNA">', *cv.glow, *cv.sil, *cv.blob, cv.st.svg(), "</g>"]))
    for it in L["items"]:
        tier = it["tier"]
        front = tier in ("main", "dim")
        cv = Canvas() if front else (cv_sec if tier == "sec" else cv_amb)
        blob = 0
        if it["key"] == "Ca":
            cv.lig.append(f'<circle cx="{it["ox"]:.1f}" cy="{it["oy"]:.1f}" r="{it["r_item"] * 2.4:.1f}" '
                          f'fill="url(#{_glow_fill(oc.CALCIUM, strong=True)})" opacity="{CA_GLOW * it["tone"] * Q["free"][1]:.3f}"/>')
            dots = r1.ion_dots("Ca", 0.10 * it["s"] ** 2 * 0.75, rng)
            n = r1.draw_dots(cv.st, dots, it["ox"], it["oy"], it["et"], it["er"], it["s"], it["r_item"], it["tone"],
                             0.66, 0.90 * Q["free"][0])
        elif it["key"] == "ATP":                               # serbest ATP ve Ca²⁺ R1'de görüldü: B ve C'de sönük
            atoms = [(e,) + _rot(it["rot"], (x, y, z)) for (e, x, y, z) in FD["ATP"]["atoms"]]
            n = draw_small(cv, atoms, it["ox"], it["oy"], it["et"], it["er"], it["s"], it["r_item"], rng,
                           tone=it["tone"], glow=LIG_GLOW * 0.8 * Q["free"][1], big=True, opac=Q["free"][0])
        else:
            c = draw_fold(cv, it["key"], it, rng, tier, q=Q["main" if front else tier])
            n, blob = c["cloud"] + c["bb"] + c["lig"], c["blob"]
        stats[tier] += n
        stats["blob"] += blob
        if front:
            per_item[it["key"]] = n + blob
            groups.append("\n".join([f'<g id="R2-{it["key"]}">', *cv.glow, *cv.sil, *cv.blob, cv.st.svg(), *cv.lig, "</g>"]))
    oc.Stipple.count(K_RING)
    _BUILT.update(L=L, groups=groups, cv_amb=cv_amb, cv_sec=cv_sec, stats=stats, per_item=per_item)
    return _BUILT


def defs():
    B = _build()
    L = B["L"]
    out = []
    for (base, lvl) in sorted(_GRADS):
        c = shade(base, lvl / (BLOB_LEVELS - 1.0), 1.0)
        out.append(f'<radialGradient id="r2b-{base[1:]}-{lvl}" cx="50%" cy="50%" r="50%">'
                   f'<stop offset="0%" stop-color="{c}" stop-opacity="1"/>'
                   f'<stop offset="{BLOB_MID[0] * 100:.0f}%" stop-color="{c}" stop-opacity="{BLOB_MID[1]}"/>'
                   f'<stop offset="100%" stop-color="{c}" stop-opacity="0"/></radialGradient>')
    for (base, strong) in sorted(_GLOWS):
        a = (0.95, 0.40) if strong else (0.85, 0.36)
        out.append(f'<radialGradient id="r2g-{base[1:]}{"s" if strong else ""}" cx="50%" cy="50%" r="50%">'
                   f'<stop offset="0%" stop-color="{shade(base, 0.74, 1.0)}" stop-opacity="{a[0]}"/>'
                   f'<stop offset="50%" stop-color="{shade(base, 0.50, 1.0)}" stop-opacity="{a[1]}"/>'
                   f'<stop offset="100%" stop-color="{shade(base, 0.30, 1.0)}" stop-opacity="0"/></radialGradient>')
    return "\n".join(out + L["T"].defs + [_tag_svg(k, t)[0] for k, t in enumerate(L["tags"])])


def build(info=None, text=True):
    """R2 katmanının SVG parçası. text=False: etiketler yazılmaz (içerik aynı kalır)."""
    B = _build()
    L, stats, cv_amb, cv_sec = B["L"], B["stats"], B["cv_amb"], B["cv_sec"]
    T = L["T"]
    if info is not None:
        info.update(dots=stats["main"] + stats["dim"] + stats["sec"] + stats["amb"] + stats["blob"] + len(L["haze"]),
                    tiers=dict(stats, haze=len(L["haze"])), per_item=B["per_item"], n_sec=L["n_sec"], n_amb=L["n_amb"],
                    tags=[t["zone"]["text"] for t in L["tags"]], sec_keys=L["sec_keys"], amb_keys=L["amb_keys"],
                    items=[{k: it[k] for k in ("key", "tier", "a", "rc", "s", "slack")} for it in L["items"]
                           if it["tier"] in ("main", "dim")], layout=LAYOUT)
        if LAYOUT == "LAP":
            LP = L["lap"]
            info.update(lap={"bp": LP["bp"], "turns": LP["turns"], "length_px": LP["length"], "scale": LP["s"],
                             "thick_px": LP["thick"], "half_px": LP["half"], "elements": B["per_item"]["DNA"],
                             "r_curve_min_px": LP["r_curve_min"], "gap": LP["gap"], "bp_drawn": LP["bp_drawn"],
                             "gap_deg": seam.R2_GAP},
                        seam=L["seam"],
                        forced=L["forced"], sec_want=L["sec_want"], sec_shrunk=L["sec_shrunk"])
    return "\n".join([
        '<g id="R2">',
        '<g id="R2-ambient">', *cv_amb.glow, *cv_amb.sil, *cv_amb.blob, cv_amb.st.svg(), "</g>",
        '<g id="R2-secondary">', *cv_sec.glow, *cv_sec.sil, *cv_sec.blob, cv_sec.st.svg(), *cv_sec.lig, "</g>",
        *B["groups"],
        *(['<g id="R2-labels">', '<g id="R2-label-halo">', *T.halo, *[_tag_svg(k, t)[1] for k, t in enumerate(L["tags"])],
           "</g>", *T.ink, *[_tag_svg(k, t)[2] for k, t in enumerate(L["tags"])], "</g>"] if text else []),
        "</g>",
    ])


# ------------------------------------------------------------------ düzen seçimi
def set_layout(name):
    """Düzeni kur ve hesaplanmış her şeyi sıfırla. Tek düzen "LAP"tır."""
    global LAYOUT, MAIN, SECONDARY, AMB_FOLD, CROWD_COL, AMB_FOLD_N, AMB_MOL_N, AMB_ION_N, CROWD_N, HAZE_N
    if name not in COUNTS:
        raise ValueError(f"bilinmeyen düzen: {name!r} (yalnız LAP)")
    LAYOUT = name
    MAIN, SECONDARY, AMB_FOLD, CROWD_COL = MAIN_LAP, SECONDARY_LAP, AMB_FOLD_LAP, CROWD_COL_LAP
    c = COUNTS[name]
    AMB_FOLD_N, AMB_MOL_N, AMB_ION_N, CROWD_N, HAZE_N = c["amb_fold"], c["amb_mol"], c["amb_ion"], c["crowd"], c["haze"]
    K_TIER["sec"], K_BLOB["sec"] = c["k_sec"], c["k_blob_sec"]
    for cache in (_LAYOUT, _BUILT, _LAP, _GRADS, _GLOWS):
        cache.clear()
    _FOLDS.pop("LAP", None)
    STYLE.pop("LAP", None)


set_layout(LAYOUT)
