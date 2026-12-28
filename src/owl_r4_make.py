# -*- coding: utf-8 -*-
"""
owl_r4_make.py — R4 için parçalar  →  owl_r4_parts.json

Posteri kurmak için gerekmez; owl_r4.py yalnız ürettiği JSON'u okur.
Gerekenler: numpy ve yanındaki owl_mach_make.py, owl_fold_make.py (okuma, kabalaştırma ve geometri yardımcıları).

R4'te (0.1–1 µm) çizilenlerin çoğu ölçülerden kurulur (zar, lamina, kromatin, ER: bkz. owl_r4.py ve
owl_r4_sources.json). Yapısı bilinen parçacıklar burada, koordinat dosyalarından hazırlanır:

  NPC    7R5J            insan çekirdek poru (hücre içinde, genişlemiş hâl): iskeletin modeli. Kayıt tek bir "tekerlek
                         dilimidir" (101 zincir); sekiz katlı eksen çevresinde çoğaltılır, sonra eksenden geçen
                         düzlemin hemen arkasındaki 24 nm'lik dilim tutulur: kanal ve iki duvar kesitte görünür.
                         FG tekrarları, çekirdek sepeti (TPR, NUP153, NUP50) ve POM121 modelde yoktur.
  RIBO   6Y0G            insan 80S ribozomu (iki alt birim birlikte; sitoplazmadaki hâli)
  ATPS   8H9S            insan mitokondri ATP sentazı
  CCV    1XI4            klatrin kafesi (D6 fıçı, 36 triskelion) + içinde şematik kesecik
  TRIC   7LUM            insan şaperonini TRiC/CCT
  IP3R   6DQJ            insan IP3 reseptörü tip 3 (ER'nin Ca2+ kanalı)
  MT     6EVZ            mikrotübül: yalnız örgünün ölçüleri alınır (13 protofilament, dimer adımı, vida kayması);
                         owl_r4.py tübü bu ölçülerden kurar
  ACTF   6DJO            aktin filamenti: yalnız vidanın ölçüleri alınır

Son altısı sitoplazma makineleridir. R4'te ölçek küçüktür (bir ribozom birkaç piksel), bu yüzden ayrıntı düzeyleri daha kabadır:
d = 31.5 · 50.4 · 80.6 · 129 · 206 · 330 Å.

Her parça kendi görünüm çerçevesindedir (x: yatay/teğet, y: dikey/dışa, z: izleyiciye); çerçeveler öz dönmedir.
JSON'da uzunluklar 0.1 Å tam sayıdır.
"""

import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)

import owl_fold_make as fm
import owl_mach_make as mm
from owl_mach_make import (read_cif, xyz, unit, perp, rodrigues, frame, common, beads, level, lods, weights, extent,
                           counts, i10, MEMBRANE_HALF)

OUT = os.path.join(HERE, "owl_r4_parts.json")
SEED = 4004
LEVELS = (31.5, 50.4, 80.6, 129.0, 206.4, 330.2)          # Å: hacim öğelerinin aralığı (düzey 0…5)

# çekirdek poru: varlık açıklamasındaki parçaya göre sınıf (ilk eşleşen). Eşleşmeyenler "y": dış halkaların Y kompleksi.
NPC_CLASS = (("RanBP2", "f"), ("Nup214", "f"), ("Nup88", "f"),                       # sitoplazma yüzü (NUP358 ve NUP214 kompleksi)
             ("glycoprotein 210", "l"),                                               # zarın lümenindeki halka (NUP210)
             ("Aladin", "m"), ("NDC1", "m"),                                          # zara gömülü tutunma noktası
             ("Nup93", "i"), ("NUP188", "i"), ("Nup205", "i"), ("Nup155", "i"), ("NUP35", "i"),   # iç halkanın iskeleti
             ("p54", "c"), ("p58", "c"), ("p62", "c"), ("Nup98", "c"))               # kanalı çevreleyenler (FG tekrarlarının kökü)
NPC_CUT_A = 0.0                                            # kesit düzlemi (görünüm z'si): önündeki yarı atılır
NPC_SLAB_A = 240.0                                         # düzlemin arkasında tutulan dilimin kalınlığı


def pore(rng):
    name = "7R5J.cif.gz"
    D = read_cif(name)
    A = D["atoms"]
    X = xyz(A)
    cls = mm.by_entity(D, NPC_CLASS, default="y")
    ops = fm.cif_loop(os.path.join(mm.PDB_DIR, name), "_pdbx_struct_oper_list")
    sym = []
    for o in ops:
        Rk = np.array([[float(o[f"matrix[{i}][{j}]"]) for j in (1, 2, 3)] for i in (1, 2, 3)])
        tk = np.array([float(o[f"vector[{i}]"]) for i in (1, 2, 3)])
        sym.append((Rk, tk))
    assert len(sym) == 8, len(sym)
    ax, ang, rise, c = fm.screw(*sym[1])                    # ikinci işlem: eksen çevresinde 45°
    h = (X - c) @ ax
    if h[cls == "f"].mean() < h.mean():                     # sitoplazma yüzü (NUP358, NUP214) +y olsun
        ax = -ax
        h = -h
    y0 = float(h[cls == "l"].mean())                        # zarın orta düzlemi: lümendeki NUP210 halkasının ortası
    c0 = c + y0 * ax
    Q = (X - c0) - np.outer((X - c0) @ ax, ax)
    xdir = unit(Q.mean(0))                                  # kesit düzlemi bir dilimin ortasından geçer
    R = np.array([xdir, ax, np.cross(xdir, ax)])            # x: kesit düzleminde yatay, y: eksen (sitoplazmaya), z: izleyiciye
    full = np.vstack([X @ Rk.T + tk for Rk, tk in sym])
    cfull = np.tile(cls, len(sym))
    P = (full - c0) @ R.T
    w = np.full(len(P), mm.VOL["CA"])
    rho = np.hypot(P[:, 0], P[:, 2])
    keep = (P[:, 2] <= NPC_CUT_A) & (P[:, 2] >= NPC_CUT_A - NPC_SLAB_A)
    Ph, wh, ch = P[keep], w[keep], cfull[keep]
    lod = []
    for d in LEVELS:
        C, V, K = beads(Ph, wh, ch, d, rng)
        lod.append(level(C, V, K, d))

    def rr(m):
        return [round(float(rho[m].min()), 1), round(float(rho[m].mean()), 1), round(float(rho[m].max()), 1)]

    core = cfull != "l"
    mid = np.abs(P[:, 1]) < 60.0
    n_cls = {k: int((cfull == k).sum()) for k in sorted(set(cfull.tolist()))}
    return {
        "name": "çekirdek poru (iskelet, eksenden geçen dilim)", "pdb": "7R5J", "size_A": round(2.0 * float(rho[core].max()), 1),
        "ext": extent(Ph), "lod": lod, "cut": f"eksenden geçen düzlemin arkasındaki {NPC_SLAB_A / 10:.0f} nm'lik dilim",
        "measured": dict(
            chains_per_spoke=len(set(A["chain"].tolist())), spokes=len(sym), symmetry_rotation_deg=round(ang, 2),
            symmetry_rise_A=round(abs(rise), 3), residues_modelled=int(len(P)), mass_modelled_MDa=round(len(P) * mm.MASS["CA"] / 1000.0, 1),
            residues_in_slice=int(keep.sum()),
            class_residues=n_cls,
            channel_diameter_A=round(2.0 * float(rho[cfull == "c"].min()), 1),                 # kanalı çevreleyen proteinlerin en iç Cα'ları
            inner_ring_rho_A=rr((cfull == "i") & mid),
            membrane_anchor_rho_A=rr(cfull == "m"),                                           # NDC1 ve ALADIN: zarın ağzı bu yarıçapta
            scaffold_outer_diameter_A=round(2.0 * float(rho[core].max()), 1),
            luminal_ring_rho_A=rr(cfull == "l"),
            luminal_ring_thickness_A=round(float(P[cfull == "l"][:, 1].max() - P[cfull == "l"][:, 1].min()), 1),
            height_A=round(float(P[core][:, 1].max() - P[core][:, 1].min()), 1),
            cytoplasmic_top_A=round(float(P[core][:, 1].max()), 1), nucleoplasmic_bottom_A=round(float(P[core][:, 1].min()), 1),
            cytoplasmic_ring_y_A=[round(float(v), 1) for v in np.percentile(P[(cfull == "y") & (P[:, 1] > 0)][:, 1], (5, 50, 95))],
            nucleoplasmic_ring_y_A=[round(float(v), 1) for v in np.percentile(P[(cfull == "y") & (P[:, 1] < 0)][:, 1], (5, 50, 95))],
            outer_ring_rho_A=rr(cfull == "y"),
            not_in_model="FG tekrarları, çekirdek sepeti (TPR, NUP153, NUP50), POM121, CG1, DDX19, GLE1"),
    }


def ribosome(rng):
    D = read_cif("6Y0G.cif.gz")
    A = D["atoms"]
    A = A[A["chain"] != "C4"]                               # yeni doğan zincirin iki kalıntısı: çizilmez
    X = xyz(A)
    ch, nm = A["chain"], A["name"]
    big, small = np.char.startswith(ch, "L"), np.char.startswith(ch, "S")
    cls = np.full(len(A), "?")
    cls[big & (nm == "P")], cls[big & (nm == "CA")] = "R", "L"
    cls[small & (nm == "P")], cls[small & (nm == "CA")] = "r", "S"
    cls[ch == "A4"] = "m"
    cls[np.isin(ch, ("B4", "D4"))] = "t"
    assert not (cls == "?").any(), sorted(set(ch[cls == "?"].tolist()))
    c60, c40 = X[big].mean(0), X[small].mean(0)
    mr = A[ch == "A4"]
    mx = xyz(mr[np.argsort(mr["seq"])])
    y = unit(c60 - c40)                                     # büyük alt birim +y'de
    R = frame(perp(mx[-1] - mx[0], y), y)                   # mRNA yatay: 5' ucu solda, 3' ucu sağda
    R = np.array([R[0], y, np.cross(R[0], y)])
    V = X @ R.T
    c0 = (0.5 * (V.max(0) + V.min(0))) @ R
    tf = lambda q: (np.asarray(q) - c0) @ R.T
    w, mass = weights(A)
    P = tf(X)
    body = np.isin(cls, ("R", "L", "r", "S"))               # R4'te mRNA ve tRNA öğeleri çizilmez (iplik ayrıca kurulur)
    return {
        "name": "80S ribozom", "pdb": "6Y0G", "size_A": round(float(max(extent(P)[:2])), 1), "ext": extent(P),
        "lod": lods(X[body], w[body], cls[body], R, c0, LEVELS, rng),
        "ports": {"m5": i10(tf(mx[0])), "m3": i10(tf(mx[-1])), "c60": i10(tf(c60)), "c40": i10(tf(c40))},
        "measured": dict(counts(A), mass_kDa=round(mass, 0),
                         large_subunit=dict(counts(A[big]), ext_A=extent(P[big])),
                         small_subunit=dict(counts(A[small]), ext_A=extent(P[small])),
                         subunit_centre_distance_A=round(float(np.linalg.norm(c60 - c40)), 1)),
    }


def microtubule(rng, n_pf=13):
    """Yalnız örgünün ölçüleri (owl_r4.py tübü bunlardan kurar)."""
    D = read_cif("6EVZ.cif.gz")
    A = D["atoms"]
    ent_a = next(e for e, d in D["entity"].items() if "alpha" in d.lower())
    al = sorted(set(A["chain"][A["ent"] == ent_a].tolist()))
    be = sorted(set(A["chain"][A["ent"] != ent_a].tolist()))
    cen = {c: xyz(A[A["chain"] == c]).mean(0) for c in al + be}
    lat, lon = [], []
    for i, a in enumerate(al):
        for b in al[i + 1:]:
            P, Q = common(A, a, b)
            Rm, t = fm.kabsch(P, Q)
            ax, ang, rise, c = fm.screw(Rm, t)
            if 20.0 < ang < 32.0 and abs(rise) < 15.0:      # yan komşu (bir protofilament öte)
                lat.append((a, b, ax, ang, rise, c))
            elif ang < 2.0 and 70.0 < np.linalg.norm(Q.mean(0) - P.mean(0)) < 95.0:   # aynı protofilamentte bir dimer öte
                lon.append((a, b, Q.mean(0) - P.mean(0)))
    axis = unit(sum(l[2] * (1.0 if l[2] @ lat[0][2] > 0 else -1.0) for l in lat))
    pt = np.mean([l[5] - (l[5] @ l[2]) * l[2] for l in lat], axis=0)
    pt = pt - (pt @ axis) * axis
    ang_obs = [l[3] for l in lat]
    rise_obs = [l[4] for l in lat]
    Ld = float(np.mean([abs(float(t @ axis)) for (_a, _b, t) in lon]))
    rise = math.copysign(1.5 * Ld / n_pf, float(np.mean(rise_obs)))     # 3 başlangıçlı sarmal: 13 adımda 1.5 dimer
    a0 = lat[0][0]
    b0 = min(be, key=lambda b: np.linalg.norm(cen[b] - cen[a0]))
    U = A[np.isin(A["chain"], (a0, b0))]
    XU = xyz(U)
    radial = np.linalg.norm((XU - pt) - np.outer((XU - pt) @ axis, axis), axis=1)
    ha, hb = float((cen[a0] - pt) @ axis), float((cen[b0] - pt) @ axis)
    n_a, n_b = int((U["chain"] == a0).sum()), int((U["chain"] == b0).sum())
    return {
        "name": "mikrotübül, 13 protofilament (örgü ölçüleri)", "pdb": "6EVZ", "size_A": round(2.0 * float(np.percentile(radial, 99.5)), 1),
        "measured": dict(unit=counts(U), lateral_angle_deg=[round(float(np.mean(ang_obs)), 2), round(min(ang_obs), 2), round(max(ang_obs), 2)],
                         protofilaments_from_angle=round(360.0 / float(np.mean(ang_obs)), 2), protofilaments_built=n_pf,
                         lateral_rise_obs_A=round(float(np.mean(rise_obs)), 2), lateral_rise_built_A=round(rise, 2),
                         dimer_repeat_A=round(Ld, 2), monomer_offset_A=round(abs(hb - ha), 2), left_handed_3start=bool(rise < 0.0),
                         wall_radius_A=round(float(radial.mean()), 1),
                         outer_diameter_A=round(2.0 * float(np.percentile(radial, 99.5)), 1),
                         inner_diameter_A=round(2.0 * float(np.percentile(radial, 0.5)), 1),
                         monomer_bead_radius_A=round((3.0 * 0.5 * (n_a + n_b) * mm.VOL["CA"] / (4.0 * math.pi)) ** (1.0 / 3.0), 1)),
    }


def actin_filament(rng):
    """Yalnız vidanın ölçüleri (owl_r4.py lifi bunlardan kurar)."""
    D = read_cif("6DJO.cif.gz")
    A = D["atoms"]
    P, Q = common(A, "A", "B")
    Rm, t = fm.kabsch(P, Q)
    ax, ang, rise, c = fm.screw(Rm, t)
    U = A[A["chain"] == "A"]
    XU = xyz(U)
    pt = c - (c @ ax) * ax
    radial = np.linalg.norm((XU - pt) - np.outer((XU - pt) @ ax, ax), axis=1)
    cen = XU.mean(0) - pt
    return {
        "name": "aktin filamenti (vida ölçüleri)", "pdb": "6DJO", "size_A": round(2.0 * float(np.percentile(radial, 99.5)), 1),
        "measured": dict(unit=counts(U), rotation_per_protomer_deg=round(ang, 2), rise_per_protomer_A=round(abs(rise), 2),
                         crossover_A=round(180.0 / (180.0 - ang) * abs(rise), 1),
                         diameter_A=round(2.0 * float(np.percentile(radial, 99.5)), 1),
                         protomer_centre_radius_A=round(float(np.linalg.norm(cen - (cen @ ax) * ax)), 1),
                         protomer_bead_radius_A=round((3.0 * len(U) * mm.VOL["CA"] / (4.0 * math.pi)) ** (1.0 / 3.0), 1)),
    }


def atp_synthase(rng):
    D = read_cif("8H9S.cif.gz")
    A = D["atoms"]
    A = A[A["name"] == "CA"]
    X = xyz(A)
    part = {"4": "F", "5": "F", "7": "F", "6": "g", "10": "g", "11": "g", "9": "c", "1": "s", "2": "s", "3": "s", "8": "s"}
    cls = np.array([part.get(e, "o") for e in A["ent"]])
    cF, cc = X[cls == "F"].mean(0), X[cls == "c"].mean(0)
    y = unit(cF - cc)                                       # dönen eksen: zardan F1 başına (matriks yönü)
    R = frame(perp(X[cls == "s"].mean(0) - cc, y), y)
    R = np.array([R[0], y, np.cross(R[0], y)])
    V = X @ R.T
    c0 = (0.5 * (V.max(0) + V.min(0))) @ R
    P = (X - c0) @ R.T
    w, mass = weights(A)
    ring = P[cls == "c"]
    return {
        "name": "ATP sentaz (mitokondri iç zarı)", "pdb": "8H9S", "size_A": extent(P)[1], "ext": extent(P),
        "lod": lods(X, w, cls, R, c0, LEVELS, rng),
        "membrane": {"y": round(float(0.5 * (np.percentile(ring[:, 1], 5) + np.percentile(ring[:, 1], 95))), 1), "half": MEMBRANE_HALF},
        "measured": dict(counts(A), mass_kDa=round(mass, 0), c_ring_subunits=len(set(A["chain"][cls == "c"].tolist())),
                         f1_head_ext_A=extent(P[cls == "F"]), f1_head_centre_y_A=round(float(P[cls == "F"][:, 1].mean()), 1),
                         height_A=extent(P)[1]),
    }


def coated_vesicle(rng):
    D = read_cif("1XI4-assembly1.cif.gz")
    A = D["atoms"]
    X = xyz(A)
    heavy = A["ent"] == "1"
    cls = np.where(heavy, "h", "l")
    c0 = X[heavy].mean(0)
    R = fm.pca_frame(X[heavy])
    P = (X - c0) @ R.T
    rad = np.linalg.norm(P[heavy], axis=1)
    r_term = float(np.percentile(rad, 2.0))                 # uç alanlar içe bakar
    r_ves = r_term - 35.0                                   # kesecik: uç alanların 3.5 nm içinde (aradaki bağdaştırıcı katman çizilmez)

    def vesicle(d):
        n = max(12, int(round(4.0 * math.pi * r_ves ** 2 / (0.9 * d * d))))
        i = np.arange(n) + 0.5
        ph, th = np.arccos(1.0 - 2.0 * i / n), math.pi * (1.0 + 5.0 ** 0.5) * i
        C = r_ves * np.stack([np.cos(th) * np.sin(ph), np.sin(th) * np.sin(ph), np.cos(ph)], 1)
        return C, np.full(n, d ** 3 * 0.5), np.full(n, "v")

    w, mass = weights(A)
    return {
        "name": "klatrin kaplı kesecik (D6 fıçı kafes, 36 triskelion)", "pdb": "1XI4", "size_A": extent(P)[0],
        "ext": extent(P), "lod": lods(X, w, cls, R, c0, LEVELS[:5], rng, more=vesicle, radial=("v",)),
        "see_through": True,
        "measured": dict(counts(A), mass_MDa=round(mass / 1000.0, 1), heavy_chains=len(set(A["chain"][heavy].tolist())),
                         triskelia=len(set(A["chain"][heavy].tolist())) // 3,
                         cage_outer_diameter_A=round(2.0 * float(np.percentile(rad, 99.5)), 1),
                         cage_shell_radius_A=round(float(np.median(rad)), 1), terminal_domain_radius_A=round(r_term, 1),
                         vesicle_radius_A=round(r_ves, 1), vesicle="şematik: kafesin içine ölçüyle yerleştirilmiş küre"),
    }


def chaperonin(rng):
    D = read_cif("7LUM.cif.gz")
    A = D["atoms"]
    X = xyz(A)
    ring1 = np.isin(A["chain"], list("ABCDEFGH"))
    y = unit(X[ring1].mean(0) - X[~ring1].mean(0))          # fıçının ekseni dikey
    R = frame(perp(np.array([1.0, 0.31, 0.17]), y), y)
    R = np.array([R[0], y, np.cross(R[0], y)])
    c0 = X.mean(0)
    P = (X - c0) @ R.T
    w, mass = weights(A)
    return {
        "name": "şaperonin TRiC/CCT", "pdb": "7LUM", "size_A": round(float(max(extent(P)[:2])), 1), "ext": extent(P),
        "lod": lods(X, w, np.where(ring1, "p", "q"), R, c0, LEVELS, rng),
        "measured": dict(counts(A), mass_kDa=round(mass, 0), subunits=len(set(A["chain"].tolist())),
                         ring_centre_distance_A=round(float(np.linalg.norm(X[ring1].mean(0) - X[~ring1].mean(0))), 1)),
    }


def ip3_receptor(rng):
    D = read_cif("6DQJ.cif.gz")
    A = D["atoms"]
    X = xyz(A)
    P_, Q_ = common(A, "A", "B")
    Rm, t = fm.kabsch(P_, Q_)
    ax, ang, rise, c = fm.screw(Rm, t)
    tm = (A["seq"] >= 2190) & (A["seq"] < 2540)             # zarı geçen bölge (kalıntı 2190–2540)
    pt = c - (c @ ax) * ax
    y = -ax if ((X[tm] - pt) @ ax).mean() > ((X[~tm] - pt) @ ax).mean() else ax      # zar altta, sitozol alanı üstte
    R = frame(perp(X[A["chain"] == "A"].mean(0) - pt, y), y)
    R = np.array([R[0], y, np.cross(R[0], y)])
    V = X @ R.T
    c0 = pt + y * float(0.5 * (V[:, 1].max() + V[:, 1].min()))
    P = (X - c0) @ R.T
    w, mass = weights(A)
    ym = P[tm][:, 1]
    return {
        "name": "IP3 reseptörü (ER Ca2+ kanalı)", "pdb": "6DQJ", "size_A": round(float(max(extent(P)[:2])), 1), "ext": extent(P),
        "lod": lods(X, w, np.where(tm, "u", "p"), R, c0, LEVELS, rng),
        "membrane": {"y": round(float(0.5 * (np.percentile(ym, 5) + np.percentile(ym, 95))), 1), "half": MEMBRANE_HALF},
        "measured": dict(counts(A), mass_kDa=round(mass, 0), symmetry_rotation_deg=round(ang, 2), symmetry_rise_A=round(abs(rise), 2),
                         tm_region_span_A=[round(float(np.percentile(ym, 5)), 1), round(float(np.percentile(ym, 95)), 1)],
                         height_A=extent(P)[1], width_A=extent(P)[0]),
    }


BUILD = [("NPC", pore), ("RIBO", ribosome), ("ATPS", atp_synthase), ("CCV", coated_vesicle), ("TRIC", chaperonin),
         ("IP3R", ip3_receptor), ("MT", microtubule), ("ACTF", actin_filament)]


def main():
    doc = {"note": "owl_r4_make.py üretir; görünüm çerçevesinde 0.1 Å tam sayılar. Kaynak kayıtları: owl_r4_pdb.json",
           "levels_A": list(LEVELS), "volume_A3": mm.VOL, "order": [k for k, _f in BUILD], "parts": {}}
    for i, (key, fn) in enumerate(BUILD):
        m = fn(np.random.default_rng(SEED + i))
        doc["parts"][key] = m
        if "lod" in m:
            ex0 = m["lod"][0]["ex"]
            print(f"{key:<5} {m['pdb']}  {m['name']:<52} {m['ext'][0]:6.0f} × {m['ext'][1]:4.0f} × {m['ext'][2]:4.0f} Å   "
                  f"öğe {[(lv['d'], lv['n']) for lv in m['lod']]}   açık payı %{100.0 * sum(c >= '5' for c in ex0) / len(ex0):.0f}")
        else:
            print(f"{key:<5} {m['pdb']}  {m['name']}")
        print("        " + json.dumps(m["measured"], ensure_ascii=False))
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, separators=(",", ":"))
    print(f"\n{os.path.basename(OUT)}: {os.path.getsize(OUT) / 1024:.0f} kB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
