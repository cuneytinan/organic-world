# -*- coding: utf-8 -*-
"""
owl_mol_make.py — R1 moleküllerinin geometrisi   (çıktı: owl_molecules.json)

Posteri kurmak için GEREKMEZ: owl_build.py yalnız owl_molecules.json'u okur.
Bu betik o dosyayı yeniden üretmek içindir; rdkit ve numpy ister.

    python owl_mol_make.py

Girdi   owl_r1_chebi.json — ChEBI kayıtları (kimlik, ad, SMILES, InChIKey).
        Türler hücredeki hâlleriyle alındı: amino asitler zwitteriyon, glutamat −1,
        nükleotitlerin fosfatı −2. Ala-Ala-Ala'nın ChEBI'de zwitteriyon kaydı yok;
        nötr kayıt alınıp uç grupları burada iyonlaştırılır (N-ucu NH3+, C-ucu COO−).

Yöntem  1. SMILES → RDKit molekülü, hidrojenler eklenir.
        2. ETKDGv3 ile konformerler (tohum 1204), MMFF94 ile gevşetme. Elektrostatik
           terim kapalıdır: boşlukta yüklü uçlar birbirine yapışıp molekülü büker;
           suda bu olmaz.
        3. Şartnamedeki ölçüler (OWL_SPEC §8) sert kısıt olarak tutturulur; poz
           seçimleri (uzatılmış omurga, anti baz) yumuşak kısıttır.
        4. Aromatik halkalar en uygun düzleme izdüşürülür (sapma 0.000 Å).
        5. Her atom için bağ lobları ve yalnız çiftler hesaplanır (aşağıda).
        6. Molekül görünüm çerçevesine döndürülür: x teğet (uzun eksen), y halkanın
           dışına, z izleyiciye. Döndürme hep öz dönmedir (det = +1): ayna görüntüsü
           oluşmaz. Dosyaya yazılan koordinatlardan stereokimya yeniden okunur ve
           InChIKey ChEBI kaydıyla karşılaştırılır.

Elektron muhasebesi (nokta sayısı ∝ elektron sayısı için)
        iç kabuk     H 0 · C, N, O 2 · P, S 10
        bağ          her atom her bağa bağ derecesi kadar elektron verir
                     (aromatik 1.5; karboksilat 1.5 + 1.5; fosfat ucu 3 × 4/3;
                     peptit bağı C=O 1.6, C–N 1.4 — kısmi çift bağ)
        yalnız çift  geri kalan değerlik elektronları; yönleri atomun komşularından
                     (dört yüzlü ya da düzlemsel yerleşimin boş köşeleri); düzlemsel
                     azotun paylaşılmış çifti düzlemin iki yanında (π)
        Atom başına toplam = atom numarası − yük. Kontrol edilir.

Glisin  Cα'nın dört bağı R0'daki karbonun dört lobuyla aynı yöne bakar
        (owl_r1.py glisini omurga ışınının üstüne, Cα'yı tam ışına koyar):
        N sol-arka, C sağ-arka, bir H yukarı, bir H öne-aşağı.
"""

import sys

sys.dont_write_bytecode = True

import json
import math
import os
import time

import numpy as np
from rdkit import Chem
from rdkit import rdBase
from rdkit.Chem import AllChem, rdCIPLabeler
from rdkit.Chem import rdMolDescriptors
from rdkit.Chem import rdMolTransforms as MT

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "owl_r1_chebi.json")
OUT = os.path.join(HERE, "owl_molecules.json")

SEED = 1204
ORDER = ["GLY", "GLYGLY", "PHE", "AMP", "SER", "ALA3", "CMP", "GLU", "VAL", "CYS", "HOH"]
N_CONF = {"GLY": 8, "GLYGLY": 24, "PHE": 60, "AMP": 150, "SER": 40, "ALA3": 60, "CMP": 150,
          "GLU": 80, "VAL": 40, "CYS": 40, "HOH": 1}

# İkinci dalga (26 Aralık 2026): genel ökaryot hücresi. İç kat (en küçük moleküller) ve dış katın yeni yapı taşları.
# İlk dalganın kayıtları yeniden üretilmez (main: dosyada olan molekül olduğu gibi kalır; --force ANAHTAR ile yenilenir).
ORDER_2 = ["O2", "CO2", "CH4", "MEOH", "H2CO", "FORM", "NH4", "MEA", "UREA", "MESH", "SO4", "PI", "MEP",
           "LYS", "GLC", "PALM", "ATP", "ADE", "DAMP", "ASC", "NAM"]
ORDER = ORDER + ORDER_2
N_CONF.update({"O2": 1, "CO2": 1, "CH4": 1, "MEOH": 4, "H2CO": 1, "FORM": 1, "NH4": 1, "MEA": 4, "UREA": 4,
               "MESH": 4, "SO4": 1, "PI": 4, "MEP": 8, "LYS": 60, "GLC": 60, "PALM": 40, "ATP": 200,
               "ADE": 4, "DAMP": 150, "ASC": 80, "NAM": 20})
CHAIN_TRANS = ("PALM", "LYS")       # zincir boyunca burulmalar 180° (uzatılmış duruş; ölçü değil, poz seçimi)
# MMFF94'ün iyi tutmadığı iki küçük molekülde bağ boyu deneysel değere sabitlenir (gaz fazı; kaynak OWL_LOG.md'de).
# Kısıtsız MMFF94 CO2'de C=O'yu 1.405 Å verir (gerçeği 1.16 Å); O2 için MMFF94 türü yok (UFF kullanılır).
T_BOND = {"CO2": 1.160, "O2": 1.208}
GAMMA_KEY = {"ATP": 180.0}          # ATP'de C5' trans: baz, şeker ve üç fosfat tek eksende uzanır (poz seçimi)
SELECT_LONG = ("ATP",)              # konformer seçimi: en uzun (trifosfat zinciri baz–şeker ekseninde uzansın)
FF_USED = {}                        # molekül → gevşetmede kullanılan kuvvet alanı
# ChEBI'nin adenin SMILES'ında halka azotunun hidrojeni yazılmamış (RDKit okuyamaz). 9H tautomeri yazılır;
# InChIKey tautomerden bağımsızdır ve kayıtla karşılaştırılır.
SMILES_FIX = {"ADE": ("Nc1ncnc2[nH]cnc12", "ChEBI SMILES'ı okunamadı (halka N–H yazılmamış); 9H tautomeri yazıldı")}

# --- şartnamedeki hedefler (OWL_SPEC §8) — sert kısıt
T_NCAC = 111.0          # N–Cα–C (derece)
T_CACO = 120.5          # Cα–C=O (peptit karbonili)
T_PEPT = 1.329          # peptit bağı C–N (Å)
T_OMEGA = 180.0         # ω, trans
T_BENZ = 1.390          # benzen C–C
T_GLYC = 1.470          # N-glikozidik bağ (AMP N9–C1'; CMP'de N1–C1' için de aynı hedef)
T_PO5 = 1.610           # P–O5'
T_HOH = 104.5           # su H–O–H

# --- poz seçimleri (ölçü değil, duruş) — yumuşak kısıt
PHI, PSI = -139.0, 135.0            # uzatılmış omurga (β-iplikçik benzeri)
CHI, GAMMA, BETA = -160.0, 55.0, 180.0   # nükleotit: anti baz, gauche+ C5', trans fosfat
GLY_COO = 90.0          # glisin: karboksilat düzlemi omurga düzlemine dik (iki O da görünsün)
AA_COO = 0.0            # öteki serbest amino asitler: karboksilat N ile aynı düzlemde

K_HARD_D, K_HARD_A, K_HARD_T, K_SOFT_T = 1.0e6, 1.0e5, 1.0e4, 60.0

# Görünüm ince ayarı: çerçeve kurulduktan sonra teğet eksen (x) etrafında eğim, derece.
# Tripeptitte karbonil oksijenleri izleyiciye doğru bakar ve karbonun üstüne düşer; eğim onları açar.
VIEW_TILT = {"ALA3": 40.0}

# R0'daki dört sp3 yönü, görünüm çerçevesinde (x sağ, y yukarı/dışa, z izleyiciye).
# owl_r0.dirs_true() ile aynı tetrahedron; orada y ekranda aşağıdır, burada işareti çevrilir.
def r0_dirs(tilt_deg=-22.0):
    h = math.sqrt(1.0 - 1.0 / 9.0)
    raw = [(0.0, -1.0, 0.0)]
    for phi in (90.0, 210.0, 330.0):
        a = math.radians(phi)
        raw.append((h * math.cos(a), 1.0 / 3.0, h * math.sin(a)))
    ca, sa = math.cos(math.radians(tilt_deg)), math.sin(math.radians(tilt_deg))
    return np.array([(x, -(y * ca - z * sa), y * sa + z * ca) for (x, y, z) in raw])


VALENCE = {"H": 1, "C": 4, "N": 5, "O": 6, "P": 5, "S": 6}
CORE = {"H": 0, "C": 2, "N": 2, "O": 2, "P": 10, "S": 10}
ZNUM = {"H": 1, "C": 6, "N": 7, "O": 8, "P": 15, "S": 16}


# ------------------------------------------------------------------ yardımcı
def unit(v):
    n = float(np.linalg.norm(v))
    return v / n if n > 1e-12 else v * 0.0


def angle(X, i, j, k):
    a, b = unit(X[i] - X[j]), unit(X[k] - X[j])
    return math.degrees(math.acos(max(-1.0, min(1.0, float(a @ b)))))


def dist(X, i, j):
    return float(np.linalg.norm(X[i] - X[j]))


def dihedral(X, i, j, k, l):
    b0, b1, b2 = X[i] - X[j], X[k] - X[j], X[l] - X[k]
    b1 = unit(b1)
    v, w = b0 - (b0 @ b1) * b1, b2 - (b2 @ b1) * b1
    return math.degrees(math.atan2(float(np.cross(b1, v) @ w), float(v @ w)))


def first(mol, smarts):
    m = mol.GetSubstructMatches(Chem.MolFromSmarts(smarts))
    return m[0] if m else None


def to_zwitterion(m):
    """Nötr peptit → uçları iyonlaşmış hâl: serbest α-amin NH3+, karboksil COO−."""
    m = Chem.RWMol(m)
    for (n, _c) in m.GetSubstructMatches(Chem.MolFromSmarts("[NX3;H2;!$(NC=O)][CX4]")):
        a = m.GetAtomWithIdx(n)
        a.SetFormalCharge(1)
        a.SetNumExplicitHs(3)
        a.SetNoImplicit(True)
    for (_c, _o, oh) in m.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=O)[OX2H1]")):
        a = m.GetAtomWithIdx(oh)
        a.SetFormalCharge(-1)
        a.SetNumExplicitHs(0)
        a.SetNoImplicit(True)
    m = m.GetMol()
    Chem.SanitizeMol(m)
    return Chem.MolFromSmiles(Chem.MolToSmiles(m))


# ------------------------------------------------------------ yapı taşları
def backbone(mh):
    """Amino asit / peptit omurgası: [(N, CA, C, O, sonraki N ya da None, OXT ya da None)]."""
    start = first(mh, "[NX4+;H3][CX4][CX3](~[OX1])")
    if start is None:
        return []
    res, n = [], start[0]
    while n is not None:
        N = mh.GetAtomWithIdx(n)
        ca = next(a.GetIdx() for a in N.GetNeighbors()
                  if a.GetSymbol() == "C" and a.GetDegree() == 4 and
                  any(b.GetSymbol() == "C" and b.GetDegree() == 3 and
                      any(o.GetSymbol() == "O" for o in b.GetNeighbors()) for b in a.GetNeighbors()))
        CA = mh.GetAtomWithIdx(ca)
        cands = [b.GetIdx() for b in CA.GetNeighbors() if b.GetSymbol() == "C" and b.GetDegree() == 3 and
                 sum(1 for o in b.GetNeighbors() if o.GetSymbol() == "O" and o.GetDegree() == 1) >= 1 and
                 all(x.GetSymbol() in ("O", "N") or x.GetIdx() == ca for x in b.GetNeighbors())]
        c = cands[0]
        C = mh.GetAtomWithIdx(c)
        oxy = [o.GetIdx() for o in C.GetNeighbors() if o.GetSymbol() == "O"]
        nxt = [x.GetIdx() for x in C.GetNeighbors() if x.GetSymbol() == "N"]
        res.append((n, ca, c, oxy[0], nxt[0] if nxt else None, oxy[1] if len(oxy) > 1 else None))
        n = nxt[0] if nxt else None
    return res


def nucleotide_sites(mh):
    """Nükleotit: glikozidik N, C1', O4', C4', C3', C2', C5', O5', P ve χ için baz atomu."""
    ri = mh.GetRingInfo()
    for b in mh.GetBonds():
        a1, a2 = b.GetBeginAtom(), b.GetEndAtom()
        for n, c in ((a1, a2), (a2, a1)):
            if n.GetSymbol() == "N" and n.GetIsAromatic() and c.GetSymbol() == "C" and not c.GetIsAromatic() and c.IsInRing():
                ng, c1 = n.GetIdx(), c.GetIdx()
                o4 = next(x.GetIdx() for x in c.GetNeighbors() if x.GetSymbol() == "O" and x.IsInRing())
                c2 = next(x.GetIdx() for x in c.GetNeighbors() if x.GetSymbol() == "C" and x.IsInRing())
                c4 = next(x.GetIdx() for x in mh.GetAtomWithIdx(o4).GetNeighbors() if x.GetIdx() != c1)
                C4 = mh.GetAtomWithIdx(c4)
                c3 = next(x.GetIdx() for x in C4.GetNeighbors() if x.GetSymbol() == "C" and x.IsInRing())
                c5 = next(x.GetIdx() for x in C4.GetNeighbors() if x.GetSymbol() == "C" and not x.IsInRing())
                o5 = next(x.GetIdx() for x in mh.GetAtomWithIdx(c5).GetNeighbors() if x.GetSymbol() == "O")
                p = next(x.GetIdx() for x in mh.GetAtomWithIdx(o5).GetNeighbors() if x.GetSymbol() == "P")
                ring_nb = [x for x in n.GetNeighbors() if x.GetIsAromatic()]
                fused = [x.GetIdx() for x in ring_nb if ri.NumAtomRings(x.GetIdx()) == 2]          # pürin: C4
                keto = [x.GetIdx() for x in ring_nb
                        if any(o.GetSymbol() == "O" and o.GetDegree() == 1 for o in x.GetNeighbors())]  # pirimidin: C2
                base = (fused or keto)[0]
                return {"Ng": ng, "C1'": c1, "O4'": o4, "C4'": c4, "C3'": c3, "C2'": c2,
                        "C5'": c5, "O5'": o5, "P": p, "Cbase": base, "purine": bool(fused)}
    return None


def aromatic_systems(mh):
    """Aromatik atomların bağlı bileşenleri (benzen 6, pirimidin 6, pürin 9 atom)."""
    seen, out = set(), []
    for a in mh.GetAtoms():
        if a.GetIsAromatic() and a.GetIdx() not in seen:
            comp, stack = [], [a.GetIdx()]
            seen.add(a.GetIdx())
            while stack:
                i = stack.pop()
                comp.append(i)
                for nb in mh.GetAtomWithIdx(i).GetNeighbors():
                    if nb.GetIsAromatic() and nb.GetIdx() not in seen:
                        seen.add(nb.GetIdx())
                        stack.append(nb.GetIdx())
            out.append(sorted(comp))
    return out


# ------------------------------------------------------------------ kısıtlar
def constraints(key, mh):
    """(sert, yumuşak) kısıt listeleri ve adlandırılmış atomlar."""
    hard, soft, sites = [], [], {}
    bb = backbone(mh)
    if bb:
        sites["backbone"] = [[int(v) if v is not None else None for v in r] for r in bb]
        for r, (n, ca, c, o, nxt, oxt) in enumerate(bb):
            hard.append(("a", n, ca, c, T_NCAC))
            if nxt is not None:
                ca2 = bb[r + 1][1]
                c2 = bb[r + 1][2]
                hard += [("a", ca, c, o, T_CACO), ("d", c, nxt, T_PEPT), ("t", ca, c, nxt, ca2, T_OMEGA)]
                soft += [("t", n, ca, c, nxt, PSI), ("t", c, nxt, ca2, c2, PHI)]
            elif len(bb) > 1:
                soft.append(("t", n, ca, c, oxt, PSI))                    # C-ucu: OXT bir sonraki N'nin yerinde
            else:
                soft.append(("t", n, ca, c, o, GLY_COO if key == "GLY" else AA_COO))
    for ring in aromatic_systems(mh):
        if len(ring) == 6 and all(mh.GetAtomWithIdx(i).GetSymbol() == "C" for i in ring):   # benzen
            for b in mh.GetBonds():
                i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
                if i in ring and j in ring:
                    hard.append(("d", i, j, T_BENZ))
    ns = nucleotide_sites(mh)
    if ns:
        sites["nuc"] = {k: (bool(v) if isinstance(v, bool) else int(v)) for k, v in ns.items()}
        hard += [("d", ns["Ng"], ns["C1'"], T_GLYC), ("d", ns["P"], ns["O5'"], T_PO5)]
        soft += [("t", ns["O4'"], ns["C1'"], ns["Ng"], ns["Cbase"], CHI),
                 ("t", ns["O5'"], ns["C5'"], ns["C4'"], ns["C3'"], GAMMA_KEY.get(key, GAMMA)),
                 ("t", ns["P"], ns["O5'"], ns["C5'"], ns["C4'"], BETA)]
    if key == "HOH":
        o = next(a.GetIdx() for a in mh.GetAtoms() if a.GetSymbol() == "O")
        h = [a.GetIdx() for a in mh.GetAtoms() if a.GetSymbol() == "H"]
        hard.append(("a", h[0], o, h[1], T_HOH))
        sites["water"] = [o, h[0], h[1]]
    if key in T_BOND:
        for b in mh.GetBonds():
            hard.append(("d", b.GetBeginAtomIdx(), b.GetEndAtomIdx(), T_BOND[key]))
    if key == "MEP":                                # metil fosfat: P–O(ester), nükleotitteki P–O5' ile aynı hedef
        c, o, pp = first(mh, "[CH3][OX2][PX4]")
        hard.append(("d", pp, o, T_PO5))
    if key == "ATP" and ns:                         # trifosfat zinciri uzatılmış (trans): C5'–O5'–Pα–O–Pβ–O–Pγ
        walk = [ns["C5'"], ns["O5'"], ns["P"]]
        while True:
            pa = mh.GetAtomWithIdx(walk[-1])
            ob = [o.GetIdx() for o in pa.GetNeighbors() if o.GetSymbol() == "O" and o.GetDegree() == 2 and o.GetIdx() not in walk
                  and any(x.GetSymbol() == "P" and x.GetIdx() != walk[-1] for x in o.GetNeighbors())]
            if not ob:
                break
            nxt = next(x.GetIdx() for x in mh.GetAtomWithIdx(ob[0]).GetNeighbors() if x.GetSymbol() == "P" and x.GetIdx() != walk[-1])
            walk += [ob[0], nxt]
        sites["triphosphate"] = [int(i) for i in walk]
        for w in range(len(walk) - 3):
            soft.append(("t", walk[w], walk[w + 1], walk[w + 2], walk[w + 3], 180.0))
    if key in CHAIN_TRANS:
        path = chain_path(mh)
        sites["chain"] = [int(i) for i in path]
        for w in range(len(path) - 3):
            soft.append(("t", path[w], path[w + 1], path[w + 2], path[w + 3], 180.0))
    return hard, soft, sites


def chain_path(mh):
    """En uzun zincir: iç atomları sp3 karbon olan en uzun yol (palmitat C16…C1; lizin Nζ…Cα–N).
    Eşitlikte iki ucu azot olan yol seçilir (lizin: χ1 N–Cα–Cβ–Cγ üzerinden)."""
    heavy = [a.GetIdx() for a in mh.GetAtoms() if a.GetSymbol() != "H"]
    sp3 = {a.GetIdx() for a in mh.GetAtoms() if a.GetSymbol() == "C" and a.GetDegree() == 4}
    best = None
    for a in heavy:
        for b in heavy:
            if b <= a:
                continue
            path = list(Chem.GetShortestPath(mh, a, b))
            if len(path) < 4 or any(i not in sp3 for i in path[1:-1]):
                continue
            n_end = sum(1 for i in (path[0], path[-1]) if mh.GetAtomWithIdx(i).GetSymbol() == "N")
            score = (len(path), n_end, -a, -b)
            if best is None or score > best[0]:
                best = (score, path)
    return best[1] if best else []


def minimize(mh, cid, hard, soft, fixed=(), key=None):
    mp = AllChem.MMFFGetMoleculeProperties(mh, mmffVariant="MMFF94")
    if mp is None:                                  # MMFF94'te türü olmayan atom (ör. O2): UFF'e düşülür
        ff = AllChem.UFFGetMoleculeForceField(mh, confId=cid)
        add_d, add_a, add_t = ff.UFFAddDistanceConstraint, ff.UFFAddAngleConstraint, ff.UFFAddTorsionConstraint
        FF_USED[key] = "UFF"
    else:
        mp.SetMMFFEleTerm(False)
        ff = AllChem.MMFFGetMoleculeForceField(mh, mp, confId=cid)
        add_d, add_a, add_t = ff.MMFFAddDistanceConstraint, ff.MMFFAddAngleConstraint, ff.MMFFAddTorsionConstraint
        FF_USED[key] = "MMFF94"
    for i in fixed:
        ff.AddFixedPoint(int(i))
    for c in hard:
        if c[0] == "d":
            add_d(c[1], c[2], False, c[3], c[3], K_HARD_D)
        elif c[0] == "a":
            add_a(c[1], c[2], c[3], False, c[4], c[4], K_HARD_A)
        else:
            add_t(c[1], c[2], c[3], c[4], False, c[5], c[5], K_HARD_T)
    for c in soft:
        add_t(c[1], c[2], c[3], c[4], False, c[5], c[5], K_SOFT_T)
    ff.Initialize()
    for _ in range(60):
        if ff.Minimize(maxIts=4000, forceTol=1e-6, energyTol=1e-9) == 0:
            break
    return ff.CalcEnergy()


def preset(mh, cid, soft):
    """Poz burulmalarını önce doğrudan ayarla (halka dışı bağlar), sonra gevşetme onları tutar."""
    conf = mh.GetConformer(cid)
    for c in soft:
        b = mh.GetBondBetweenAtoms(c[2], c[3])
        if b is not None and not b.IsInRing():
            try:
                MT.SetDihedralDeg(conf, c[1], c[2], c[3], c[4], c[5])
            except Exception:
                pass


def flatten(mh, X):
    """Aromatik halka sistemlerini en uygun düzleme izdüşür. Döner: en büyük sapma (önce, sonra)."""
    before = after = 0.0
    for ring in aromatic_systems(mh):
        P = X[ring]
        c = P.mean(0)
        _u, _s, vt = np.linalg.svd(P - c)
        n = vt[2]
        d = (P - c) @ n
        before = max(before, float(np.abs(d).max()))
        X[ring] = P - np.outer(d, n)
        after = max(after, float(np.abs((X[ring] - X[ring].mean(0)) @ n).max()))
    return before, after


# ------------------------------------------------------- bağ dereceleri, yükler
def bond_model(mh):
    """Rezonansı paylaştırılmış bağ dereceleri ve kısmi biçimsel yükler."""
    n = mh.GetNumAtoms()
    q = np.array([float(a.GetFormalCharge()) for a in mh.GetAtoms()])
    order = {}
    for b in mh.GetBonds():
        i, j = sorted((b.GetBeginAtomIdx(), b.GetEndAtomIdx()))
        order[(i, j)] = 1.5 if b.GetIsAromatic() else float(b.GetBondTypeAsDouble())

    def setb(i, j, v):
        order[tuple(sorted((i, j)))] = v

    for (c, o1, o2) in mh.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[OX1])[OX1-]")):   # karboksilat
        setb(c, o1, 1.5)
        setb(c, o2, 1.5)
        q[o1] = q[o2] = -0.5
    for (p, o1, o2, o3) in mh.GetSubstructMatches(Chem.MolFromSmarts("[PX4](=[OX1])([OX1-])[OX1-]")):   # fosfat ucu
        for o in (o1, o2, o3):
            setb(p, o, 4.0 / 3.0)
            q[o] = -2.0 / 3.0
    for (sa, o1, o2, o3, o4) in mh.GetSubstructMatches(Chem.MolFromSmarts("[SX4](=[OX1])(=[OX1])([OX1-])[OX1-]")):   # sülfat
        for o in (o1, o2, o3, o4):
            setb(sa, o, 1.5)
            q[o] = -0.5
    for (p, o1, o2, _b1, _b2) in mh.GetSubstructMatches(Chem.MolFromSmarts("[PX4](=[OX1])([OX1-])([OX2])[OX2]")):   # zincir içi fosfat
        for o in (o1, o2):
            setb(p, o, 1.5)
            q[o] = -0.5
    urea_c = set()
    for (c, o, n1, n2) in mh.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[OX1])([NX3])[NX3]")):   # üre: iki azot paylaşır
        setb(c, o, 1.5)
        setb(c, n1, 1.25)
        setb(c, n2, 1.25)
        q[o] -= 0.5
        q[n1] += 0.25
        q[n2] += 0.25
        urea_c.add(c)
    for (c, o, nn) in mh.GetSubstructMatches(Chem.MolFromSmarts("[CX3](=[OX1])[NX3]")):   # peptit / amit
        if c in urea_c:
            continue
        setb(c, o, 1.6)
        setb(c, nn, 1.4)
        q[o] -= 0.4
        q[nn] += 0.4
    return order, q


# ------------------------------------------------------------------ loblar
def lobes(mh, X, order, q):
    """Atom başına lob listesi: [yön(3), elektron, tür, bağ boyu].
    tür: 'b' bağ (σ) · 'p' bağın π payı · 'l' yalnız çift · 'q' düzlemin iki yanındaki π çifti · 's' küre (H 1s)"""
    n = mh.GetNumAtoms()
    nbrs = [[] for _ in range(n)]
    for (i, j), b in order.items():
        nbrs[i].append((j, b))
        nbrs[j].append((i, b))
    sym = [a.GetSymbol() for a in mh.GetAtoms()]

    def normal_at(i):
        u = [unit(X[j] - X[i]) for j, _ in nbrs[i]]
        if len(u) >= 3:
            return unit(np.cross(u[1] - u[0], u[2] - u[0]))
        if len(u) == 2:
            return unit(np.cross(u[0], u[1]))
        return None

    out, totals = [], []
    for i in range(n):
        el = sym[i]
        V = VALENCE[el] - q[i]
        if el == "H":
            out.append([[0.0, 0.0, 0.0, V, "s", 0.0]])
            totals.append(CORE[el] + V)
            continue
        give = [b for _, b in nbrs[i]]
        scale = min(1.0, V / sum(give)) if give else 1.0
        L = max(0.0, V - scale * sum(give))
        lob = []
        us = []
        for (j, b) in nbrs[i]:
            d = X[j] - X[i]
            u = unit(d)
            us.append(u)
            c = b * scale
            sig = min(c, 1.0)
            lob.append([*u, sig, "b", float(np.linalg.norm(d))])
            if c - sig > 1e-9:
                lob.append([*u, c - sig, "p", float(np.linalg.norm(d))])
        m = len(us)
        if L > 1e-9:
            if el == "N" and m == 3:
                planar = sum(math.degrees(math.acos(max(-1, min(1, float(us[a] @ us[b])))))
                             for a, b in ((0, 1), (0, 2), (1, 2))) > 350.0
                sn = 3 if planar else 4
            elif el == "N":
                sn = 3 if m == 2 else 4
            elif el == "O" and m == 1:
                sn = 4 if sym[nbrs[i][0][0]] in ("P", "S") else 3
            else:
                sn = 4
            if sn == 4:
                if m == 3:
                    dirs = [unit(-(us[0] + us[1] + us[2]))]
                elif m == 2:
                    b0, nn = unit(-(us[0] + us[1])), unit(np.cross(us[0], us[1]))
                    al = math.radians(54.75)
                    dirs = [unit(math.cos(al) * b0 + math.sin(al) * nn), unit(math.cos(al) * b0 - math.sin(al) * nn)]
                elif m == 1:
                    u = us[0]
                    j = nbrs[i][0][0]
                    others = [unit(X[k] - X[j]) for k, _ in nbrs[j] if k != i]
                    e1 = unit(others[0] - (others[0] @ u) * u) if others else unit(np.cross(u, [0.3, 0.5, 0.8]))
                    e2 = np.cross(u, e1)
                    th = math.radians(109.47)
                    dirs = [unit(math.cos(th) * u + math.sin(th) * (math.cos(ph) * e1 + math.sin(ph) * e2))
                            for ph in (math.radians(60), math.radians(180), math.radians(300))]
                else:
                    dirs = []
                for d in dirs:
                    lob.append([*d, L / len(dirs), "l", 0.0])
            else:
                if m == 2:
                    inpl, nn = [unit(-(us[0] + us[1]))], normal_at(i)
                elif m == 1:
                    j = nbrs[i][0][0]
                    nn = normal_at(j)
                    u = us[0]
                    if nn is None or float(np.linalg.norm(nn)) < 1e-6:      # doğrusal ya da iki atomlu: düzlem keyfî
                        a0 = np.array([1.0, 0.0, 0.0]) if abs(u[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
                        nn = unit(np.cross(u, a0))
                    t = unit(np.cross(nn, u))
                    inpl = [unit(-0.5 * u + math.sqrt(0.75) * t), unit(-0.5 * u - math.sqrt(0.75) * t)]
                else:
                    inpl, nn = [], normal_at(i)
                e_in = min(2.0, L / len(inpl)) if inpl else 0.0
                for d in inpl:
                    lob.append([*d, e_in, "l", 0.0])
                rest = L - e_in * len(inpl)
                if rest > 1e-9:
                    lob.append([*nn, rest / 2.0, "q", 0.0])
                    lob.append([*(-nn), rest / 2.0, "q", 0.0])
        out.append(lob)
        totals.append(CORE[el] + sum(l[3] for l in lob))
    return out, totals


# ----------------------------------------------------------- görünüm çerçevesi
def pca_frame(X, w):
    c = (X * w[:, None]).sum(0) / w.sum()
    _u, _s, vt = np.linalg.svd((X - c) * np.sqrt(w)[:, None], full_matrices=False)
    ex, ey = vt[0], vt[1]
    return np.array([ex, ey, np.cross(ex, ey)])


def kabsch(A, B):
    """A'nın satırlarını B'nin satırlarına taşıyan öz dönme R (R @ a ≈ b) ve artık hata."""
    H = A.T @ B
    U, _S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, float(np.sqrt((((R @ A.T).T - B) ** 2).sum(1).mean()))


def view(key, mh, X, sites):
    """Görünüm çerçevesine öz dönme matrisi (satırlar: x teğet, y dışa, z izleyiciye)."""
    sym = [a.GetSymbol() for a in mh.GetAtoms()]
    if key == "GLY":
        n, ca, c, _o, _nx, _ox = sites["backbone"][0]
        hs = [a.GetIdx() for a in mh.GetAtomWithIdx(ca).GetNeighbors() if a.GetSymbol() == "H"]
        u = r0_dirs()                                   # u[0] yukarı, u[1] öne-aşağı, u[2] sol-arka, u[3] sağ-arka
        best = None
        for h_up, h_front in ((hs[0], hs[1]), (hs[1], hs[0])):
            A = np.array([unit(X[n] - X[ca]), unit(X[c] - X[ca]), unit(X[h_up] - X[ca]), unit(X[h_front] - X[ca])])
            R, err = kabsch(A, np.array([u[2], u[3], u[0], u[1]]))
            if best is None or err < best[1]:
                best = (R, err)
        return best[0], {"r0_hizalama_hata": best[1]}
    if key == "HOH":
        o, h1, h2 = sites["water"]
        ey = unit(unit(X[h1] - X[o]) + unit(X[h2] - X[o]))        # dipol yönü: O'dan H'lere
        ex = unit((X[h2] - X[h1]) - ((X[h2] - X[h1]) @ ey) * ey)
        return np.array([ex, ey, np.cross(ex, ey)]), {}
    w = np.array([1.0 if s != "H" else 0.25 for s in sym])
    R = pca_frame(X, w)
    V = (X - X.mean(0)) @ R.T
    sx = sy = 1.0
    if "backbone" in sites:
        bb = sites["backbone"]
        n0, c_last = bb[0][0], bb[-1][2]
        if V[n0, 0] > V[c_last, 0]:
            sx = -1.0                                            # N ucu solda (saat yönünün tersinde)
        back = {i for r in bb for i in r if i is not None}
        side = [i for i, s in enumerate(sym) if s != "H" and i not in back]
        ref = (V[side, 1].mean() if side else V[bb[0][3], 1]) - V[sorted(back), 1].mean()
        if ref < 0:
            sy = -1.0                                            # yan zincir (yoksa ilk karbonil O) dışa
    elif "nuc" in sites:
        ns = sites["nuc"]
        if V[ns["P"], 0] > V[ns["Cbase"], 0]:
            sx = -1.0                                            # fosfat solda, baz sağda
        if V[ns["O4'"], 1] < V[ns["C2'"], 1]:
            sy = -1.0                                            # şeker halkasının oksijeni dışa
    elif "chain" in sites and "backbone" not in sites:
        head = first(mh, "[CX3](~[OX1])~[OX1]")
        if head is not None and V[head[0], 0] > 0:
            sx = -1.0                                            # yağ asidi: karboksilat solda, kuyruk sağa uzanır
    return np.diag([sx, sy, sx * sy]) @ R, {}


# --------------------------------------------------------------------- kurulum
def build(key, rec):
    m = Chem.MolFromSmiles(rec["smiles"])
    note = ""
    if m is None and key in SMILES_FIX:
        m, note = Chem.MolFromSmiles(SMILES_FIX[key][0]), SMILES_FIX[key][1]
    if key == "ALA3":
        m = to_zwitterion(m)
        note = "ChEBI kaydı nötr; uçlar burada iyonlaştırıldı (NH3+ / COO-)"
    mh = Chem.AddHs(m)
    ps = AllChem.ETKDGv3()
    ps.randomSeed = SEED
    ps.pruneRmsThresh = 0.25
    cids = list(AllChem.EmbedMultipleConfs(mh, numConfs=N_CONF[key], params=ps))
    ref = Chem.Mol(mh)            # MMFF kurulurken molekülün aromatiklik bayraklarını kendi modeline çevirir
    hard, soft, sites = constraints(key, ref)   # (sitozin halkası orada aromatik sayılmaz); algılama hep bu kopyadan
    sym = [a.GetSymbol() for a in mh.GetAtoms()]
    heavy = [i for i, s in enumerate(sym) if s != "H"]
    best = None
    for cid in cids:
        preset(mh, cid, [c for c in hard if c[0] == "t"] + soft)
        minimize(mh, cid, hard, soft, key=key)
        X = np.array(mh.GetConformer(cid).GetPositions())
        P = X[heavy] - X[heavy].mean(0)
        s = np.linalg.svd(P, compute_uv=False) / math.sqrt(len(heavy))
        thick = float(s[2]) if len(s) > 2 else 0.0
        score = (round(thick, 2), -float(s[0]))               # önce en yassı, sonra en uzun
        if key in SELECT_LONG:                                 # uzun zincirli nükleotit: önce en uzun, sonra en yassı
            score = (-round(float(s[0]), 1), round(thick, 2))
        if best is None or score < best[0]:
            best = (score, cid, X)
    _score, cid, X = best
    X = X.copy()
    dev_before, dev_after = flatten(ref, X)
    ring_atoms = sorted({i for ring in aromatic_systems(ref) for i in ring})
    if ring_atoms:                                   # halkalar yerinde sabit; gerisi yeniden gevşer, kısıtlar yeniden tutar
        conf = mh.GetConformer(cid)
        for i in range(mh.GetNumAtoms()):
            conf.SetAtomPosition(i, [float(v) for v in X[i]])
        minimize(mh, cid, hard, soft, fixed=ring_atoms, key=key)
        X = np.array(conf.GetPositions())

    order, q = bond_model(ref)
    R, vinfo = view(key, ref, X, sites)
    if key in VIEW_TILT:
        t = math.radians(VIEW_TILT[key])
        R = np.array([[1.0, 0.0, 0.0], [0.0, math.cos(t), -math.sin(t)], [0.0, math.sin(t), math.cos(t)]]) @ R
    assert abs(np.linalg.det(R) - 1.0) < 1e-9, "görünüm dönmesi öz dönme değil"
    V = (X - X.mean(0)) @ R.T
    if key == "GLY":
        V = V - V[sites["backbone"][0][1]]                     # Cα tam başlangıçta (omurga ışınının üstünde)
    elif key == "HOH":
        V = V - V[sites["water"][0]]
    else:
        V[:, 0] -= 0.5 * (V[:, 0].min() + V[:, 0].max())
        V[:, 1] -= 0.5 * (V[:, 1].min() + V[:, 1].max())
        V[:, 2] -= V[heavy, 2].mean()
    lob, totals = lobes(ref, V, order, q)

    # --- kontrol: yazılan koordinatlardan stereokimya ve kimlik
    chk = Chem.Mol(ref)
    conf = chk.GetConformer(cid)
    for i in range(chk.GetNumAtoms()):
        conf.SetAtomPosition(i, [float(v) for v in V[i]])
    Chem.AssignStereochemistryFrom3D(chk, confId=cid, replaceExistingTags=True)
    key3d = Chem.MolToInchiKey(chk)
    rdCIPLabeler.AssignCIPLabels(chk)
    cip = [(a.GetIdx(), a.GetSymbol(), a.GetProp("_CIPCode")) for a in chk.GetAtoms() if a.HasProp("_CIPCode")]
    formula = rdMolDescriptors.CalcMolFormula(chk)
    charge = int(sum(a.GetFormalCharge() for a in chk.GetAtoms()))
    electrons = int(sum(ZNUM[s] for s in sym) - charge)
    assert abs(sum(totals) - electrons) < 1e-6, (key, sum(totals), electrons)
    for i, s in enumerate(sym):
        assert abs(totals[i] - (ZNUM[s] - q[i])) < 1e-6, (key, i, s, totals[i])

    # --- ölçüler
    meas = {}
    for r, (n, ca, c, o, nxt, oxt) in enumerate(sites.get("backbone", [])):
        meas[f"N-CA-C[{r + 1}]"] = angle(V, n, ca, c)
        if nxt is not None:
            ca2 = sites["backbone"][r + 1][1]
            c2 = sites["backbone"][r + 1][2]
            meas[f"CA-C=O[{r + 1}]"] = angle(V, ca, c, o)
            meas[f"C-N peptit[{r + 1}]"] = dist(V, c, nxt)
            meas[f"omega[{r + 1}]"] = abs(dihedral(V, ca, c, nxt, ca2))
            meas[f"psi[{r + 1}]"] = dihedral(V, n, ca, c, nxt)
            meas[f"phi[{r + 2}]"] = dihedral(V, c, nxt, ca2, c2)
        else:
            meas[f"CA-C-O[{r + 1}]"] = angle(V, ca, c, o)
            meas[f"CA-C-OXT[{r + 1}]"] = angle(V, ca, c, oxt)
            meas[f"N-CA-C-O[{r + 1}]"] = dihedral(V, n, ca, c, o)
    for ring in aromatic_systems(ref):
        nm = "benzen" if all(sym[i] == "C" for i in ring) else ("purin" if len(ring) == 9 else "pirimidin")
        bl = [dist(V, b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in ref.GetBonds()
              if b.GetBeginAtomIdx() in ring and b.GetEndAtomIdx() in ring]
        P = V[ring] - V[ring].mean(0)
        nrm = np.linalg.svd(P)[2][2]
        meas[f"{nm} duzlem sapmasi"] = float(np.abs(P @ nrm).max())
        meas[f"{nm} duzlem sapmasi (izdusumden once)"] = dev_before
        if nm == "benzen":
            meas["benzen C-C en kisa"] = min(bl)
            meas["benzen C-C en uzun"] = max(bl)
    if "nuc" in sites:
        ns = sites["nuc"]
        meas["N-glikozidik"] = dist(V, ns["Ng"], ns["C1'"])
        meas["P-O5'"] = dist(V, ns["P"], ns["O5'"])
        meas["chi"] = dihedral(V, ns["O4'"], ns["C1'"], ns["Ng"], ns["Cbase"])
        meas["gamma"] = dihedral(V, ns["O5'"], ns["C5'"], ns["C4'"], ns["C3'"])
        meas["beta"] = dihedral(V, ns["P"], ns["O5'"], ns["C5'"], ns["C4'"])
    if "water" in sites:
        o, h1, h2 = sites["water"]
        meas["H-O-H"] = angle(V, h1, o, h2)
        meas["O-H"] = dist(V, o, h1)
    span = max(dist(V, i, j) for i in range(len(V)) for j in range(i))
    meas.update(vinfo)

    atoms = [{"el": sym[i], "p": [round(float(v), 4) for v in V[i]], "q": round(float(q[i]), 4),
              "core": CORE[sym[i]],
              "lobes": [[round(float(l[0]), 4), round(float(l[1]), 4), round(float(l[2]), 4),
                         round(float(l[3]), 4), l[4], round(float(l[5]), 4)] for l in lob[i]]}
             for i in range(len(sym))]
    return {
        "chebi": rec["chebi_id"], "name": rec["name"], "formula": formula, "charge": charge,
        "electrons": electrons, "span_A": round(span, 4), "n_conformers": len(cids),
        "inchikey_chebi": rec["inchikey"], "inchikey_3d": key3d, "inchikey_same": key3d == rec["inchikey"],
        "cip": [[i, s, c] for (i, s, c) in cip], "note": note, "ff": FF_USED.get(key),
        "atoms": atoms, "bonds": [[int(i), int(j), round(float(b), 4)] for (i, j), b in sorted(order.items())],
        "rings": [[int(i) for i in ring] for ring in ref.GetRingInfo().AtomRings()],
        "sites": sites, "measured": {k: round(float(v), 4) for k, v in meas.items()},
    }


def main():
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    src = json.load(open(SRC, encoding="utf-8"))
    force = set(sys.argv[sys.argv.index("--force") + 1:]) if "--force" in sys.argv else set()
    old_doc = json.load(open(OUT, encoding="utf-8")) if os.path.exists(OUT) else {}
    old = old_doc.get("molecules", {})
    t0 = time.time()
    mols, added = {}, []
    for key in ORDER:
        if key in old and key not in force:
            mols[key] = old[key]                       # eldeki geometri olduğu gibi kalır
            continue
        if key not in src["records"]:
            print(f"{key:<7}kaydı yok, atlandı")
            continue
        mols[key] = d = build(key, src["records"][key])
        added.append(key)
        cip = " ".join(f"{s}{i}:{c}" for i, s, c in d["cip"]) or "-"
        print(f"{key:<7}{d['chebi']:<13}{d['formula']:<16}yük {d['charge']:+d}  e {d['electrons']:>3}  atom {len(d['atoms']):>2}"
              f"  boy {d['span_A']:.2f} Å  InChIKey {'=' if d['inchikey_same'] else 'FARKLI'}  CIP {cip}")
    doc = {
        "about": "ORGANIC WORLD R1: molekül geometrileri, görünüm çerçevesinde (x teğet, y dışa, z izleyiciye), Å",
        "made_by": "owl_mol_make.py", "rdkit": old_doc.get("rdkit", rdBase.rdkitVersion), "seed": SEED,
        "added": (old_doc.get("added", []) + ([{"keys": added, "rdkit": rdBase.rdkitVersion}] if added and old else [])),
        "source": {k: src.get(k) for k in ("source", "how", "retrieved_utc")},
        "method": "ETKDGv3 konformerleri + MMFF94 (elektrostatik kapalı), OWL_SPEC §8 ölçüleri kısıt; aromatik halkalar düzleme izdüşürüldü",
        "targets": {"N-CA-C": T_NCAC, "CA-C=O": T_CACO, "C-N peptit": T_PEPT, "omega": T_OMEGA, "benzen C-C": T_BENZ,
                    "N-glikozidik": T_GLYC, "P-O5'": T_PO5, "H-O-H": T_HOH},
        "pose": {"phi": PHI, "psi": PSI, "chi": CHI, "gamma": GAMMA, "beta": BETA, "glisin N-CA-C-O": GLY_COO},
        "order": [k for k in ORDER if k in mols], "molecules": mols,
    }
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(doc, f, ensure_ascii=False, separators=(",", ":"))
    print(f"{os.path.basename(OUT)}  {os.path.getsize(OUT) / 1e3:.0f} kB  ·  {time.time() - t0:.1f} s")
    return doc


if __name__ == "__main__":
    main()
