# -*- coding: utf-8 -*-
"""
owl_s1_ladder_make.py — çift sarmalın açılmış ucu: dört baz çifti, atom atom   (çıktı: owl_s1_ladder.json)

Posteri kurmak için GEREKMEZ: owl_build.py yalnız owl_s1_ladder.json'u okur.
Bu betik o dosyayı yeniden üretmek içindir; rdkit ve numpy ister, pdb/1BNA.cif'i okur.

    python owl_s1_ladder_make.py

Ne     R1 → R2 geçişinde (S1) çift sarmalın ucu atom atom çizilir: iki zincir, dört baz çifti; her nükleotidin fosfat
       grubu, şekeri ve bazı, bazların arasındaki hidrojen bağları okunur. Bu dosya o parçanın bütün atomlarını verir.
Kaynak PDB 1BNA: B-DNA onikilisi d(CGCGAATTCGCG). A zincirinin 2–5. nükleotitleri (5′-G C G A-3′) ve karşılarındaki
       B zincirinin 20–23. nükleotitleri (5′-T C G C-3′). A zincirinde sıradaki nükleotit dA6'dır: R1'deki nükleotit ve
       merkezdeki karbon ondadır (owl_r0_dna_make.py); çizimde iz, dA5'in O3′ atomundan R1'deki nükleotidin fosforuna gider.
Hâl    "Merdiven": sarmalın burkulması açılmış ve zincir gerilmiş hâli. Baz çiftleri birbirine koşuttur; her basamak
       bir öncekinden çiftin düzlemine dik yönde RISE kadar uzakta ve kısa ekseni boyunca SHIFT kadar kaymıştır.
       İzleyici merdivene çiftlerin dikmesinden VIEW_TILT kadar eğik bakar: basamaklar üst üste binmez, halkalar
       okunur (kısa eksenleri resimde cos(VIEW_TILT) kadar kısalır), iki yandaki şeker–fosfat omurgası görünür.
       Komşu fosforların arası gerçek DNA'daki gibi 6–7,5 Å kalır. DNA hücrede bu hâlde DURMAZ; ders kitaplarındaki
       yassı şemanın üç boyutlu karşılığıdır (çekilerek uzatılmış DNA'ya yakın). Gerçek olanlar: bağ düzeni, bağ
       boyları, kiral merkezler ve her baz çiftinin kendi geometrisi (kristaldeki gibi).
Yöntem Her baz çifti (bazlar ve C1′ atomları) kristaldeki hâliyle, katı cisim olarak yeni yerine konur. Şeker–fosfat
       omurgası önce burulma açılarıyla kapatılır (katı dönmeler: glikozit bağı çevresinde bütün şeker–fosfat; sonra
       her bağlantıda C4′–C5′ ve C5′–O5′ bağları çevresinde): bağ boyları ve kiral merkezler bozulmaz. Her zincir için
       en iyi TRY duruş denenir, MMFF94 ile gevşetilir (elektrostatik kapalı), kiral merkezleri koruyan en düşük
       enerjili olan seçilir. Sonda bazlar ve C1′ atomları tam yerlerine sabitlenir, gerisi son kez gevşetilir.
Denetim Bağ boyları, karbonlardaki kiral merkezlerin kristaldekiyle aynılığı, bağ açılarının kristaldekinden sapması,
       bağsız atomların en yakın arası, elektron sayısı.
Uçlar  5′ uçlarındaki fosfatın dördüncü oksijeni önceki nükleotidin O3′ atomudur (hidrojenle kapanır); 3′ uçlarındaki
       O3′ de hidrojenle kapanır. Zincirler iki yönde de sürer (çizimde sarmala ve R1'e bağlanır).
Loblar owl_mol_make.py'nin bağ modeli ve lob hesabı (R1'in molekülleriyle aynı elektron muhasebesi).
Çerçeve Å. Başlangıç ilk çiftin (sarmala yakın olan) iki C1′ atomunun ortası; X: A zincirinden B zincirine; Y: resimde
       merdiven boyunca, uca doğru; Z: izleyiciye. Uç, izleyiciye en yakın basamaktır.
"""

import sys

sys.dont_write_bytecode = True

import hashlib
import json
import math
import os
import time

import numpy as np
from rdkit import Chem
from rdkit import rdBase
from rdkit.Chem import AllChem
from rdkit.Chem import rdMolDescriptors

import owl_fold_make as fm
import owl_mol_make as mm
import owl_r0_dna_make as dm

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "owl_s1_ladder.json")
PDB_ID = "1BNA"
STRAND_A = ("A", (2, 3, 4, 5))          # 5′→3′ uca doğru; sıradaki nükleotit dA6 (R1'de ve merkezde)
STRAND_B = ("B", (20, 21, 22, 23))      # 5′→3′ uçtan sarmala; çiftler: A(2+k) · B(23−k)
SHIFT, RISE = 2.5, 5.8                  # basamaktan basamağa: çiftin kısa ekseni boyunca kayma ve düzlemine dik yükselme (Å)
VIEW_TILT = 32.0                        # izleyicinin bakışı çiftlerin dikmesinden bu kadar eğik (°): merdivene biraz yukarıdan bakılır
SGN = 1                                 # kaymanın yönü (+1: çiftlerin büyük oluk kenarı uca bakar; A zinciri resimde solda kalır)
TRY = 6                                 # her zincir için denenen duruş sayısı (ön kapatmada en iyi olanlar)
SUGAR = ("P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'", "O3'p")
BASE = dict(dm.BASE)                    # bazların bağ düzeni: (şekere bağlanan atom, bağlar); DA ve DT owl_r0_dna_make.py'den
BASE["DG"] = ("N9", [("N9", "C8", 1), ("C8", "N7", 2), ("N7", "C5", 1), ("C5", "C6", 1), ("C6", "O6", 2), ("C6", "N1", 1),
                     ("N1", "C2", 1), ("C2", "N2", 1), ("C2", "N3", 2), ("N3", "C4", 1), ("C4", "C5", 2), ("C4", "N9", 1)])
BASE["DC"] = ("N1", [("N1", "C2", 1), ("C2", "O2", 2), ("C2", "N3", 1), ("N3", "C4", 2), ("C4", "N4", 1), ("C4", "C5", 1),
                     ("C5", "C6", 2), ("C6", "N1", 1)])
RING = {"DA": ("N9", "C8", "N7", "C5", "C6", "N1", "C2", "N3", "C4"), "DG": ("N9", "C8", "N7", "C5", "C6", "N1", "C2", "N3", "C4"),
        "DT": ("N1", "C2", "N3", "C4", "C5", "C6"), "DC": ("N1", "C2", "N3", "C4", "C5", "C6")}
HB = {("DA", "DT"): (("N6", "O4"), ("N1", "N3")), ("DG", "DC"): (("O6", "N4"), ("N1", "N3"), ("N2", "O2"))}


def graph():
    rw, names, pos, idx, meta = Chem.RWMol(), [], [], {}, []
    for strand, (chain, seqs) in (("a", STRAND_A), ("b", STRAND_B)):
        rr = {r["seq"]: r for r in fm.polymer(PDB_ID, chain, seqs[0] - 1, seqs[-1])}
        for n, seq in enumerate(seqs):
            k = n if strand == "a" else len(seqs) - 1 - n
            todo = ([("O3'p",) + a[1:] for a in rr[seq - 1]["atoms"] if a[0] == "O3'"] if n == 0 else []) + list(rr[seq]["atoms"])
            for (nm, el, p) in todo:
                a = Chem.Atom(el)
                if nm == "OP2":
                    a.SetFormalCharge(-1)
                idx[(strand, k, nm)] = rw.AddAtom(a)
                names.append(f"{strand}:{rr[seq]['name']}{seq}:{nm}")
                meta.append((strand, k, nm, rr[seq]["name"]))
                pos.append(p)
            for a, b, o in dm.BACKBONE:
                rw.AddBond(idx[(strand, k, a)], idx[(strand, k, b)], dm.ORDER[o])
            ng, bonds = BASE[rr[seq]["name"]]
            rw.AddBond(idx[(strand, k, "C1'")], idx[(strand, k, ng)], dm.ORDER[1])
            for a, b, o in bonds:
                rw.AddBond(idx[(strand, k, a)], idx[(strand, k, b)], dm.ORDER[o])
            if n == 0:
                rw.AddBond(idx[(strand, k, "O3'p")], idx[(strand, k, "P")], dm.ORDER[1])
            else:
                rw.AddBond(idx[(strand, k - 1 if strand == "a" else k + 1, "O3'")], idx[(strand, k, "P")], dm.ORDER[1])
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return m, names, np.array(pos, float), idx, meta


def frames(X, idx, meta, n):
    """Her çiftin çerçevesi: başlangıç iki C1′'ün ortası; x: A'dan B'ye; z: çiftin düzlemine dik, A'nın 5′→3′ yönünde."""
    out = []
    for k in range(n):
        c1a, c1b = X[idx[("a", k, "C1'")]], X[idx[("b", k, "C1'")]]
        ex = (c1b - c1a) / np.linalg.norm(c1b - c1a)
        ring = [i for i, (s, kk, nm, res) in enumerate(meta) if kk == k and nm in RING[res]]
        nz = np.linalg.svd(X[ring] - X[ring].mean(0))[2][2]
        nz = nz - np.dot(nz, ex) * ex
        nz /= np.linalg.norm(nz)
        if np.dot(X[idx[("a", k, "O3'")]] - X[idx[("a", k, "P")]], nz) < 0:
            nz = -nz
        out.append((0.5 * (c1a + c1b), np.array([ex, np.cross(nz, ex), nz])))
    return out


def rot_axis(P, a0, a1, ang):
    u = (a1 - a0) / np.linalg.norm(a1 - a0)
    c, s = math.cos(ang), math.sin(ang)
    v = P - a0
    return a0 + v * c + np.cross(u, v) * s + np.outer(v @ u, u) * (1 - c)


def place(X0, idx, meta, n):
    """Merdiven: çiftler birbirine koşut; her basamak bir öncekinden çiftin kısa ekseni boyunca SHIFT kadar kaymış ve
    düzlemine dik yönde RISE kadar yükselmiş. Şeker–fosfatlar şimdilik kristaldeki (B-DNA) duruşlarıyla gelir."""
    F = frames(X0, idx, meta, n)
    L = np.zeros_like(X0)
    for i, (s, k, nm, res) in enumerate(meta):
        org, R = F[k]
        v = R @ (X0[i] - org)
        L[i] = (v[0], v[1] + SGN * SHIFT * k, v[2] + RISE * k)
    return L


TORSION = {"gamma": (("C4'", "C5'"), ("O5'", "P", "OP1", "OP2", "O3'p")), "beta": (("C5'", "O5'"), ("P", "OP1", "OP2", "O3'p")),
           "alpha": (("O5'", "P"), ("OP1", "OP2", "O3'p"))}


def _angle(a, b, c):
    u, v = a - b, c - b
    return math.degrees(math.acos(max(-1.0, min(1.0, float(u @ v / np.linalg.norm(u) / np.linalg.norm(v))))))


def preclose(L, idx, meta, n, s, phi, grid=15):
    """Zinciri burulma açılarıyla kapat (katı dönmeler: bağ boyları, açılar ve kiral merkezler bozulmaz):
    bütün şeker–fosfatlar glikozit bağı çevresinde phi kadar döner; sonra her bağlantıda sonraki nükleotidin
    C4′–C5′ (γ) ve C5′–O5′ (β) bağları çevresindeki dönüşlerle fosfor önceki nükleotidin O3′ atomuna getirilir.
    Dönüş: (yerler, bağlantıların ortalama hatası)."""
    X = L.copy()
    for k in range(n):
        res = [r for (ss, kk, nm, r) in meta if ss == s and kk == k][0]
        mv = [idx[(s, k, nm)] for nm in SUGAR if nm != "C1'" and (s, k, nm) in idx]
        X[mv] = rot_axis(X[mv], X[idx[(s, k, "C1'")]], X[idx[(s, k, BASE[res][0])]], math.radians(phi))
    total = 0.0
    for kp, kn in ([(k, k + 1) for k in range(n - 1)] if s == "a" else [(k + 1, k) for k in range(n - 1)]):
        o3, c3 = X[idx[(s, kp, "O3'")]], X[idx[(s, kp, "C3'")]]
        best = None
        (ga, gb), gset = TORSION["gamma"]
        (ba, bb), bset_ = TORSION["beta"]
        gi = [idx[(s, kn, nm)] for nm in gset if (s, kn, nm) in idx]
        bi = [idx[(s, kn, nm)] for nm in bset_ if (s, kn, nm) in idx]
        iP, iO5 = idx[(s, kn, "P")], idx[(s, kn, "O5'")]
        for g in range(0, 360, grid):
            Xg = X.copy()
            Xg[gi] = rot_axis(X[gi], X[idx[(s, kn, ga)]], X[idx[(s, kn, gb)]], math.radians(g))
            for b in range(0, 360, grid):
                Pb = rot_axis(Xg[[iP]], Xg[idx[(s, kn, ba)]], Xg[idx[(s, kn, bb)]], math.radians(b))[0]
                d = float(np.linalg.norm(Pb - o3))
                c = (d - 1.60) ** 2 + ((_angle(c3, o3, Pb) - 119.0) / 35.0) ** 2 + ((_angle(o3, Pb, Xg[iO5]) - 104.0) / 35.0) ** 2
                if best is None or c < best[0]:
                    best = (c, g, b)
        c, g, b = best
        X[gi] = rot_axis(X[gi], X[idx[(s, kn, ga)]], X[idx[(s, kn, gb)]], math.radians(g))
        X[bi] = rot_axis(X[bi], X[idx[(s, kn, ba)]], X[idx[(s, kn, bb)]], math.radians(b))
        (aa, ab), aset = TORSION["alpha"]
        ai = [idx[(s, kn, nm)] for nm in aset if (s, kn, nm) in idx]
        besta = None
        for al in range(0, 360, grid):
            Q = rot_axis(X[ai], X[idx[(s, kn, aa)]], X[idx[(s, kn, ab)]], math.radians(al))
            ca = sum((_angle(o3, X[iP], q) - 109.5) ** 2 for q in Q)
            if besta is None or ca < besta[0]:
                besta = (ca, al)
        X[ai] = rot_axis(X[ai], X[idx[(s, kn, aa)]], X[idx[(s, kn, ab)]], math.radians(besta[1]))
        total += c
    return X, total / (n - 1)


def minimize(mol, soft=(), hard=(), kfix=300.0, rounds=60, tol=(1e-4, 1e-7)):
    """MMFF94, elektrostatik kapalı. soft: yerine yayla bağlı atomlar; hard: yerinden oynamayan atomlar."""
    mp = AllChem.MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94")
    assert mp is not None, "MMFF94 bu parçayı tanımadı"
    mp.SetMMFFEleTerm(False)
    ff = AllChem.MMFFGetMoleculeForceField(mol, mp, confId=0)
    for i in soft:
        ff.MMFFAddPositionConstraint(i, 0.0, kfix)
    for i in hard:
        ff.AddFixedPoint(i)
    ff.Initialize()
    for _ in range(rounds):
        if ff.Minimize(maxIts=1000, forceTol=tol[0], energyTol=tol[1]) == 0:
            break
    return ff.CalcEnergy()


def cip(m, X):
    """Kiral merkezlerin etiketleri (yeni CIP kuralları), verilen yerlerden."""
    w = Chem.Mol(m)
    conf = w.GetConformer(0)
    for i, p in enumerate(X):
        conf.SetAtomPosition(i, [float(v) for v in p])
    Chem.AssignStereochemistryFrom3D(w)
    return dict(Chem.FindMolChiralCenters(w, includeUnassigned=True, useLegacyImplementation=False))


def angles(m, X):
    out = {}
    for a in m.GetAtoms():
        nb = sorted(x.GetIdx() for x in a.GetNeighbors())
        for p in range(len(nb)):
            for q in range(p + 1, len(nb)):
                u, v = X[nb[p]] - X[a.GetIdx()], X[nb[q]] - X[a.GetIdx()]
                out[(nb[p], a.GetIdx(), nb[q])] = math.degrees(math.acos(max(-1.0, min(1.0, float(u @ v / np.linalg.norm(u) / np.linalg.norm(v))))))
    return out


def build():
    m, names, X0, idx, meta = graph()
    n = len(STRAND_A[1])
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, p in enumerate(X0):
        conf.SetAtomPosition(i, [float(v) for v in p])
    m.AddConformer(conf, assignId=True)
    lab0, ang0 = cip(m, X0), angles(m, X0)
    base = [i for i, (s, k, nm, res) in enumerate(meta) if nm not in SUGAR or nm == "C1'"]
    bset = set(base)
    L = place(X0, idx, meta, n)
    start, picks, n_heavy = L.copy(), {}, m.GetNumAtoms()
    for st in "ab":
        cand = sorted((preclose(L, idx, meta, n, st, phi)[1], phi) for phi in range(0, 360, 5))[:TRY]
        best = None
        for cost, phi in cand:
            Xc, _ = preclose(L, idx, meta, n, st, phi)
            for i in range(n_heavy):
                if meta[i][0] == st:
                    m.GetConformer(0).SetAtomPosition(i, [float(v) for v in Xc[i]])
            mh_ = Chem.AddHs(m, addCoords=True)
            fr = sorted(next(f for f in Chem.GetMolFrags(mh_, asMols=False) if meta[min(f)][0] == st))
            fmol = Chem.RWMol(mh_)
            for i in sorted(set(range(mh_.GetNumAtoms())) - set(fr), reverse=True):
                fmol.RemoveAtom(i)
            fmol = fmol.GetMol()
            Chem.SanitizeMol(fmol)
            loc = {g: l for l, g in enumerate(fr)}
            e = minimize(fmol, soft=[loc[g] for g in fr if g in bset])
            Xf = np.array(fmol.GetConformer(0).GetPositions())
            heavy = [g for g in fr if g < n_heavy]
            lab = cip(m, np.array([Xf[loc[g]] if g in loc else L[g] for g in range(n_heavy)]))
            ok = all(lab0[i] == lab.get(i) for i in lab0 if meta[i][0] == st and meta[i][2] != "P")
            if ok and (best is None or e < best[0]):
                best = (e, phi, cost, {g: Xf[loc[g]] for g in fr})
        assert best is not None, ("zincir kapanmadı", st)
        picks[st] = {"phi": best[1], "on_hata": round(best[2], 3), "enerji": round(float(best[0]), 1)}
        for g, p in best[3].items():
            if g < n_heavy:
                start[g] = p
    for i, p in enumerate(start):
        m.GetConformer(0).SetAtomPosition(i, [float(v) for v in p])
    mh = Chem.AddHs(m, addCoords=True)
    for a in mh.GetAtoms():
        if a.GetSymbol() == "H":
            names.append("H@" + names[a.GetNeighbors()[0].GetIdx()])
    energy = {st + ":tek": picks[st]["enerji"] for st in "ab"}
    energy["hepsi:yayli"] = minimize(mh, soft=base)
    out = np.array(mh.GetConformer(0).GetPositions())
    out[base] = L[base]                                           # bazlar ve C1′: kristaldeki çift geometrisi, tam yerinde
    for i, p in enumerate(out):
        mh.GetConformer(0).SetAtomPosition(i, [float(v) for v in p])
    energy["birlikte"] = minimize(mh, hard=base, rounds=200, tol=(1e-6, 1e-9))
    X = np.array(mh.GetConformer(0).GetPositions())
    assert float(np.abs(X[base] - L[base]).max()) < 1e-9
    ct, st_ = math.cos(math.radians(VIEW_TILT)), math.sin(math.radians(VIEW_TILT))
    X = X @ np.array([[1.0, 0.0, 0.0], [0.0, ct, st_], [0.0, -st_, ct]]).T      # izleyici merdivene VIEW_TILT kadar eğik bakar
    for i, p in enumerate(X):
        mh.GetConformer(0).SetAtomPosition(i, [float(v) for v in p])
    sym = [a.GetSymbol() for a in mh.GetAtoms()]
    # denetimler
    lab1 = cip(m, X[:n_heavy])
    diff = [names[i] for i in lab0 if lab0[i] != lab1.get(i) and sym[i] != "P"]
    assert not diff, ("kiral merkez değişti", diff)
    blen = {}
    for b in mh.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        d = float(np.linalg.norm(X[i] - X[j]))
        lo, hi = (0.93, 1.13) if "H" in (sym[i], sym[j]) else (1.19, 1.70)
        assert lo <= d <= hi, (names[i], names[j], d)
        if i < n_heavy and j < n_heavy:
            blen[(i, j)] = d - float(np.linalg.norm(X0[i] - X0[j]))
    ang1 = angles(m, X[:n_heavy])
    dang = np.array([ang1[k] - ang0[k] for k in ang0])
    worst = sorted(((abs(ang1[k] - ang0[k]), k) for k in ang0), reverse=True)[:6]
    worst = [f"{names[k[0]].split(':', 1)[1]}–{meta[k[1]][2]}–{meta[k[2]][2]} {ang0[k]:.0f}°→{ang1[k]:.0f}°" for _, k in worst]
    ref = Chem.Mol(mh)
    order, q = mm.bond_model(ref)
    lob, totals = mm.lobes(ref, X, order, q)
    charge = int(sum(a.GetFormalCharge() for a in ref.GetAtoms()))
    electrons = int(sum(dm.Z[s_] for s_ in sym) - charge)
    assert abs(sum(totals) - electrons) < 1e-6, (sum(totals), electrons)
    g = lambda s, k, nm: idx[(s, k, nm)]
    resn = {(s, k): r for (s, k, nm, r) in meta}
    hb, hlen = [], []
    for k in range(n):
        pur, pyr = ("a", "b") if resn[("a", k)] in ("DA", "DG") else ("b", "a")
        for (x, y) in HB[(resn[(pur, k)], resn[(pyr, k)])]:
            hb.append([g(pur, k, x), g(pyr, k, y), k])
            hlen.append(float(np.linalg.norm(X[hb[-1][0]] - X[hb[-1][1]])))
            assert 2.5 < hlen[-1] < 3.3, (k, x, y, hlen[-1])
    pp = [float(np.linalg.norm(X[g(s, k, "P")] - X[g(s, k + 1, "P")])) for s in "ab" for k in range(n - 1)]
    topo, hset = Chem.GetDistanceMatrix(m), {(min(i, j), max(i, j)) for i, j, _ in hb}
    close = min((float(np.linalg.norm(X[i] - X[j])), names[i], names[j]) for i in range(n_heavy) for j in range(i + 1, n_heavy)
                if topo[i][j] > 3 and (i, j) not in hset)            # arada üçten çok bağ olan, hidrojen bağıyla da bağlı olmayan ağır atomlar
    assert close[0] > 2.8, close
    part = lambda nm: "baz" if nm not in SUGAR else ("fosfat" if nm in ("P", "OP1", "OP2", "O3'p") else "şeker")
    pack = lambda ll: [[round(float(l[0]), 4), round(float(l[1]), 4), round(float(l[2]), 4),
                        round(float(l[3]), 4), l[4], round(float(l[5]), 4)] for l in ll]
    atoms = []
    for i in range(len(sym)):
        h = i if i < n_heavy else mh.GetAtomWithIdx(i).GetNeighbors()[0].GetIdx()
        atoms.append({"el": sym[i], "name": names[i], "p": [round(float(v), 4) for v in X[i]], "q": round(float(q[i]), 4),
                      "core": mm.CORE[sym[i]], "lobes": pack(lob[i]), "strand": meta[h][0], "k": meta[h][1], "part": part(meta[h][2])})
    measured = {"basamak": n, "kayma_A": SHIFT, "yukselme_A": RISE, "P-P_A": [round(v, 2) for v in pp],
                "H-bagi_A": [round(v, 2) for v in hlen],
                "bag_boyu_sapmasi_A": [round(float(min(blen.values())), 3), round(float(max(blen.values())), 3)],
                "bag_acisi_sapmasi_derece": {"en_buyuk": round(float(np.abs(dang).max()), 1), "karekok_ortalama": round(float(np.sqrt((dang ** 2).mean())), 1), "en_cok_sapanlar": worst},
                "en_yakin_bagsiz_A": [round(close[0], 2), close[1], close[2]],
                "enerji_kcal_mol": {k: round(float(v), 1) for k, v in energy.items()}, "durus": picks, "bakis_egimi_derece": VIEW_TILT,
                "resimde_basamak_arasi_A": round(SHIFT * ct + RISE * st_, 2), "izleyiciye_yaklasma_A": round(-SHIFT * st_ + RISE * ct, 2),
                "X": [round(float(X[:, 0].min()), 2), round(float(X[:, 0].max()), 2)], "Y": [round(float(X[:, 1].min()), 2), round(float(X[:, 1].max()), 2)],
                "Z": [round(float(X[:, 2].min()), 2), round(float(X[:, 2].max()), 2)]}
    return {"name": "1BNA: A2–A5 · B20–B23, merdiven hâli (dört baz çifti)", "formula": rdMolDescriptors.CalcMolFormula(ref),
            "charge": charge, "electrons": electrons, "n_heavy": n_heavy, "rungs": n, "shift_A": SHIFT, "rise_A": RISE,
            "sequence": {"a": "".join(resn[("a", k)][1] for k in range(n)), "b": "".join(resn[("b", k)][1] for k in range(n))},
            "sites": {"a": {"P": [g("a", k, "P") for k in range(n)], "O3": [g("a", k, "O3'") for k in range(n)], "C1": [g("a", k, "C1'") for k in range(n)],
                            "C4": [g("a", k, "C4'") for k in range(n)], "cap": g("a", 0, "O3'p")},
                      "b": {"P": [g("b", k, "P") for k in range(n)], "O3": [g("b", k, "O3'") for k in range(n)], "C1": [g("b", k, "C1'") for k in range(n)],
                            "C4": [g("b", k, "C4'") for k in range(n)], "cap": g("b", n - 1, "O3'p")}},
            "hbonds": hb, "measured": measured, "atoms": atoms,
            "bonds": [[int(i), int(j), round(float(b), 4)] for (i, j), b in sorted(order.items())],
            "rings": [[int(i) for i in r] for r in ref.GetRingInfo().AtomRings()]}


def main(argv=None):
    global SHIFT, RISE, VIEW_TILT, TRY
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    argv = list(sys.argv[1:] if argv is None else argv)
    if argv and argv[0] == "--scan":                         # deneme: kayma,yükselme[,eğim] çiftleri; dosya yazılmaz
        TRY = 3
        for item in argv[1:]:
            v = [float(x) for x in item.split(",")]
            SHIFT, RISE = v[0], v[1]
            VIEW_TILT = v[2] if len(v) > 2 else VIEW_TILT
            try:
                ms = build()["measured"]
                print(f"kayma {SHIFT} yükselme {RISE} eğim {VIEW_TILT} | enerji {ms['enerji_kcal_mol']} | açı sapması {ms['bag_acisi_sapmasi_derece']['en_buyuk']} "
                      f"(kök ort. {ms['bag_acisi_sapmasi_derece']['karekok_ortalama']}) {ms['bag_acisi_sapmasi_derece']['en_cok_sapanlar'][:3]} | P–P {ms['P-P_A']} | "
                      f"resimde {ms['resimde_basamak_arasi_A']} | duruş {ms['durus']}", flush=True)
            except AssertionError as e:
                print(f"kayma {SHIFT} yükselme {RISE}: olmadı {str(e)[:120]}", flush=True)
        return 0
    out = OUT
    if argv and argv[0] == "--set":                          # deneme: kayma,yükselme,eğim ve çıktı dosyası (asıl dosyaya dokunmaz)
        SHIFT, RISE, VIEW_TILT = [float(x) for x in argv[1].split(",")]
        out, TRY = argv[2], 3
    with open(os.path.join(HERE, "owl_r2_pdb.json"), encoding="utf-8") as f:
        rec = json.load(f)["entries"][PDB_ID]
    with open(os.path.join(HERE, "pdb", f"{PDB_ID}.cif"), "rb") as f:
        cif_sha = hashlib.sha256(f.read()).hexdigest()
    lad = build()
    doc = {"about": "ORGANIC WORLD S1: çift sarmalın açılmış ucu, dört baz çifti atom atom (Å; çerçeve ve yöntem belge dizgisinde)",
           "made_by": "owl_s1_ladder_make.py", "rdkit": rdBase.rdkitVersion, "made_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "source": {"pdb": PDB_ID, "method": rec["methods"][0], "resolution_A": rec["resolution_angstrom"], "title": rec["title"],
                      "record": "owl_r2_pdb.json", "file": f"pdb/{PDB_ID}.cif", "file_sha256": cif_sha},
           "method": "baz çiftleri (bazlar ve C1′) kristaldeki geometrileriyle, katı cisim olarak merdiven dizilişine kondu; şeker–fosfat "
                     "omurgası MMFF94 ile gevşetildi (elektrostatik kapalı); hidrojenler RDKit ile eklendi; loblar owl_mol_make.py'nin bağ modeliyle",
           "note": "DNA hücrede bu hâlde durmaz: burkulması açılmış, gerilmiş merdiven; ders kitabındaki yassı şemanın üç boyutlu karşılığı",
           "frame": "başlangıç ilk çiftin iki C1′'ünün ortası; X: A zincirinden B'ye; Y: resimde merdiven boyunca uca; Z: izleyiciye",
           "ladder": lad}
    with open(out, "w", encoding="utf-8", newline="\n") as f:
        json.dump(doc, f, ensure_ascii=False, separators=(",", ":"))
        f.write("\n")
    ms = lad["measured"]
    print(f"{lad['name']} · {len(lad['atoms'])} atom ({lad['n_heavy']} ağır) · {lad['formula']} · yük {lad['charge']} · {lad['electrons']} elektron")
    print(json.dumps(ms, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
