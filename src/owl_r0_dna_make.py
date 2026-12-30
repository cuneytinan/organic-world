# -*- coding: utf-8 -*-
"""
owl_r0_dna_make.py — merkezdeki karbonun DNA'sı   (çıktı: owl_r0_dna.json)

Posteri kurmak için GEREKMEZ: owl_build.py yalnız owl_r0_dna.json'u okur.
Bu betik o dosyayı yeniden üretmek içindir; rdkit ve numpy ister, pdb/1BNA.cif'i okur.

    python owl_r0_dna_make.py

Ne     Merkezdeki karbon, DNA omurgasındaki bir nükleotidin C5′ karbonudur.
       Bu dosya o karbonun çevresindeki DNA parçasını verir: önceki nükleotit, merkezdeki nükleotit, sonraki nükleotit.
Kaynak PDB 1BNA: B-DNA onikilisi d(CGCGAATTCGCG) (yöntemi, çözünürlüğü ve kaynak bilgisi owl_r2_pdb.json'daki kayıttan okunur).
       A zincirinin 5., 6. ve 7. nükleotitleri olduğu gibi alınır: dA5 (önceki) · dA6 (merkezdeki; karbon onun C5′'ü) ·
       dT7 (sonraki). Ağır atomların yeri kristal yapıdandır: bağ boyları, açılar ve burulmalar gerçek B-DNA'nındır.
       R2'deki DNA turu da aynı yapının dizisini taşır (…CGCGAATTCGCG…).
Uçlar  5′ ucu: dA5'in fosfatının dördüncü oksijeni ve ona bağlı karbon (dG4'ün O3′ ve C3′ atomları; yerleri kristalden)
       metil ester olarak kalır. 3′ ucu: dT7'nin O3′ atomu hidrojenle kapanır. Zincir iki yönde de sürer; uçlar çizimde
       görünmeyecek kadar küçük ve sönüktür.
H      Kristal yapıda hidrojen yoktur. RDKit ekler (standart yerler), sonra yalnız hidrojenler MMFF94 ile gevşetilir
       (ağır atomlar sabit; elektrostatik terim kapalı, owl_mol_make.py'deki gibi).
Yük    Her fosfat −1 (zincir içi fosfat): iki uç oksijeni yükü paylaşır (bağ derecesi 1.5, yük −0.5).
Loblar owl_mol_make.py'nin bağ modeli ve lob hesabı (aynı elektron muhasebesi): atom başına toplam = atom numarası − yük.
Çerçeve Koordinatlar Å; başlangıç merkezdeki karbon (dA6 C5′). Yönelim kristaldeki gibidir; owl_r0c.py karbonun dört
       bağını R0'ın dört lobuna oturtur.
Düzen  Karbonun ilk komşularından sonrası posterde üç boyutlu duruşuyla değil, yapı formülü gibi düzleme açılmış
       çizilir (sarmal üç boyutta kendi üstüne döner; izdüşümde atomlar üst üste biner). Bu dosya o düzeni de taşır
       (atom başına "n": düzlemdeki yer, "nl": o düzene göre loblar):
         1. Ağır atomların yeri RDKit'in iki boyutlu düzen algoritmasından (Compute2DCoords; CoordGen kapalı).
         2. Bağ boyları gerçeğe çekilir: halka dışı her bağ kristaldeki boyuna; her halka sistemi (şeker, pürin,
            pirimidin) kendi ortalama gerçek bağ boyuna (halkalar düzgün çokgen kalır).
         3. Formülün duruşu NET_OPS ile düzeltilir (bir dalın bir bağın ekseninde aynalanması; bağ boyları ve
            bağlantılar değişmez): kolların posterdeki akışı için.
         4. Hidrojenler bağlı oldukları atomun çevresindeki en geniş boşluğa, gerçek bağ boyuyla dizilir.
       Düzende doğru olanlar: hangi atomun hangisine bağlı olduğu, halkalar, bağ boyları. Bağ açıları ve burulmalar
       formülün düzenine göredir; stereokimya gösterilmez. Karbonun kendisi ve iki hidrojeni gerçek üç boyutlu
       geometrisiyle çizilir ("p" ve "lobes"); dört bağın yönü de oradan gelir.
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
from rdkit.Chem import AllChem, rdCIPLabeler, rdDepictor
from rdkit.Chem import rdMolDescriptors

import owl_fold_make as fm
import owl_mol_make as mm

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "owl_r0_dna.json")
PDB_ID, CHAIN = "1BNA", "A"
PREV, MID, NEXT = 5, 6, 7                     # dA5 · dA6 · dT7
# Yapı formülünün duruşu (apply_ops): önceki nükleotit (dA5), fosfatın öte yanına aynalanır. Böylece sol kolda
# omurga (C5′–O5′–P) karbondan uzaklaşırken saat yönünün tersine kıvrılır, baz dış yanda kalır (owl_r0c).
NET_OPS = [("mirror", (6, "P"), (5, "O3'"))]
CAP5 = 4                                     # dG4: yalnız O3′ ve C3′ (5′ ucundaki metil ester)

BACKBONE = [("P", "OP1", 2), ("P", "OP2", 1), ("P", "O5'", 1), ("O5'", "C5'", 1), ("C5'", "C4'", 1), ("C4'", "O4'", 1),
            ("C4'", "C3'", 1), ("C3'", "O3'", 1), ("C3'", "C2'", 1), ("C2'", "C1'", 1), ("C1'", "O4'", 1)]
BASE = {
    "DA": ("N9", [("N9", "C8", 1), ("C8", "N7", 2), ("N7", "C5", 1), ("C5", "C6", 1), ("C6", "N6", 1), ("C6", "N1", 2),
                  ("N1", "C2", 1), ("C2", "N3", 2), ("N3", "C4", 1), ("C4", "C5", 2), ("C4", "N9", 1)]),
    "DT": ("N1", [("N1", "C2", 1), ("C2", "O2", 2), ("C2", "N3", 1), ("N3", "C4", 1), ("C4", "O4", 2), ("C4", "C5", 1),
                  ("C5", "C7", 1), ("C5", "C6", 2), ("C6", "N1", 1)]),
}
ORDER = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE}
Z = {"H": 1, "C": 6, "N": 7, "O": 8, "P": 15}


def fragment():
    """RDKit molekülü (hidrojensiz, kristal koordinatlarıyla), atom adları ve yerleri."""
    res = {r["seq"]: r for r in fm.polymer(PDB_ID, CHAIN, CAP5, NEXT)}
    assert [res[k]["name"] for k in (CAP5, PREV, MID, NEXT)] == ["DG", "DA", "DA", "DT"], [res[k]["name"] for k in sorted(res)]
    rw, names, pos, idx = Chem.RWMol(), [], [], {}
    for seq in (CAP5, PREV, MID, NEXT):
        for (nm, el, p) in res[seq]["atoms"]:
            if seq == CAP5 and nm not in ("O3'", "C3'"):
                continue
            a = Chem.Atom(el)
            if nm == "OP2":
                a.SetFormalCharge(-1)
            a.SetNoImplicit(False)
            idx[(seq, nm)] = rw.AddAtom(a)
            names.append(f"{res[seq]['name']}{seq}:{nm}")
            pos.append(p)
    rw.AddBond(idx[(CAP5, "C3'")], idx[(CAP5, "O3'")], ORDER[1])
    for seq in (PREV, MID, NEXT):
        for a, b, o in BACKBONE:
            rw.AddBond(idx[(seq, a)], idx[(seq, b)], ORDER[o])
        ng, bonds = BASE[res[seq]["name"]]
        rw.AddBond(idx[(seq, "C1'")], idx[(seq, ng)], ORDER[1])
        for a, b, o in bonds:
            rw.AddBond(idx[(seq, a)], idx[(seq, b)], ORDER[o])
        rw.AddBond(idx[(seq - 1, "O3'")], idx[(seq, "P")], ORDER[1])
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    conf = Chem.Conformer(m.GetNumAtoms())
    for i, p in enumerate(pos):
        conf.SetAtomPosition(i, [float(v) for v in p])
    m.AddConformer(conf, assignId=True)
    return m, names, idx


def relax_h(mh):
    """Yalnız hidrojenler gevşer (MMFF94, elektrostatik kapalı); ağır atomlar kristaldeki yerinde kalır."""
    work = Chem.Mol(mh)                      # MMFF aromatiklik bayraklarını kendi modeline çevirir: kopya üzerinde
    mp = AllChem.MMFFGetMoleculeProperties(work, mmffVariant="MMFF94")
    assert mp is not None, "MMFF94 bu parçayı tanımadı"
    mp.SetMMFFEleTerm(False)
    ff = AllChem.MMFFGetMoleculeForceField(work, mp, confId=0)
    for a in work.GetAtoms():
        if a.GetSymbol() != "H":
            ff.AddFixedPoint(a.GetIdx())
    ff.Initialize()
    for _ in range(40):
        if ff.Minimize(maxIts=4000, forceTol=1e-6, energyTol=1e-9) == 0:
            break
    return np.array(work.GetConformer(0).GetPositions())


def layout2d(m, mh, V, order):
    """Yapı formülü düzeni: bütün atomların düzlemdeki yeri (Å; başlangıç merkezdeki karbon değil, RDKit'in çerçevesi).
    m: hidrojensiz molekül (atom sırası mh'nin başıyla aynı); V: üç boyutlu yerler (gerçek bağ boyları için)."""
    rdDepictor.SetPreferCoordGen(False)
    m2 = Chem.Mol(m)
    m2.RemoveAllConformers()
    rdDepictor.Compute2DCoords(m2)
    nh = m.GetNumAtoms()
    X = np.zeros((mh.GetNumAtoms(), 2))
    X[:nh] = np.array(m2.GetConformer().GetPositions())[:, :2]
    nb = {i: [] for i in range(nh)}
    for b_ in m.GetBonds():
        i, j = b_.GetBeginAtomIdx(), b_.GetEndAtomIdx()
        nb[i].append(j)
        nb[j].append(i)
    system = {}                                               # atom → halka sistemi (kaynaşmış halkalar tek sistem)
    for ring in m.GetRingInfo().AtomRings():
        ids = {system[i] for i in ring if i in system}
        k = min(ids) if ids else len(system) + 1000
        for i in list(system):
            if system[i] in ids:
                system[i] = k
        for i in ring:
            system[i] = k

    def same(i, j):
        return i in system and j in system and system[i] == system[j]

    def subtree(start, block):
        """start'tan, block atomuna (ve start'ın halka sistemindeki öteki atomlara block üzerinden) geçmeden ulaşılanlar."""
        seen, stack = {start}, [start]
        while stack:
            i = stack.pop()
            for j in nb[i]:
                if j not in seen and not (i == start and j == block):
                    seen.add(j)
                    stack.append(j)
        return seen

    real = lambda i, j: float(np.linalg.norm(V[i] - V[j]))
    done_sys, seen = set(), set()

    def fix(a, parent):
        seen.add(a)
        for b_ in nb[a]:
            if b_ == parent or b_ in seen:
                continue
            if not same(a, b_):                               # halka dışı bağ: ötesi bağ boyunca kayar
                v = X[b_] - X[a]
                d = (real(a, b_) / float(np.linalg.norm(v)) - 1.0) * v
                for i in subtree(b_, a):
                    X[i] += d
                if b_ in system and system[b_] not in done_sys:   # halka sistemine giriş: sistem giriş atomu çevresinde ölçeklenir
                    k = system[b_]
                    done_sys.add(k)
                    ring = [i for i in system if system[i] == k]
                    pairs = [(i, j) for i in ring for j in nb[i] if j > i and same(i, j)]
                    f = (sum(real(i, j) for i, j in pairs) / len(pairs)) / (sum(float(np.linalg.norm(X[i] - X[j])) for i, j in pairs) / len(pairs))
                    move = {i: (f - 1.0) * (X[i] - X[b_]) for i in ring if i != b_}
                    for i, d in move.items():
                        for s_ in nb[i]:                      # halka atomuna asılı dallar onunla birlikte taşınır
                            if not same(i, s_) and s_ != a:
                                for t in subtree(s_, i):
                                    X[t] += d
                    for i, d in move.items():
                        X[i] += d
            fix(b_, a)

    return X, fix, nb, subtree, same


def apply_ops(X, ops, idx, subtree, same):
    """Yapı formülünün serbestliği: bir bağın ötesindeki dal, bağın ekseninde aynalanır ya da bağın başındaki atomun
    çevresinde döndürülür. Bağ boyları, halkalar ve bağlantılar değişmez; yalnız formülün kâğıttaki duruşu değişir.
    ops: [("mirror", (dizi no, atom), (dizi no, atom))] ya da [("turn", (…), (…), derece)]: ilk atom sabit kalır, ikincisi ve
    ötesi hareket eder. Halka içi bağda kullanılamaz."""
    for op in ops:
        a, b_ = idx[tuple(op[1])], idx[tuple(op[2])]
        assert not same(a, b_), ("halka içi bağ", op)
        part = sorted(subtree(b_, a))
        assert a not in part, ("dal kapalı değil", op)
        if op[0] == "mirror":
            u = X[b_] - X[a]
            u = u / float(np.linalg.norm(u))
            for i in part:
                v = X[i] - X[a]
                X[i] = X[a] + 2.0 * float(v @ u) * u - v
        elif op[0] == "turn":
            t = math.radians(float(op[3]))
            R = np.array([[math.cos(t), -math.sin(t)], [math.sin(t), math.cos(t)]])
            for i in part:
                X[i] = X[a] + R @ (X[i] - X[a])
        else:
            raise ValueError(op)
    return X


def place_h(mh, X, V, nh):
    """Hidrojenler: bağlı oldukları ağır atomun çevresindeki en geniş açısal boşluğa, gerçek bağ boyuyla."""
    hs = {}
    for a in mh.GetAtoms():
        if a.GetSymbol() == "H":
            hs.setdefault(a.GetNeighbors()[0].GetIdx(), []).append(a.GetIdx())
    for i, hl in hs.items():
        heavy = [x.GetIdx() for x in mh.GetAtomWithIdx(i).GetNeighbors() if x.GetSymbol() != "H"]
        angs = sorted(math.atan2(X[j][1] - X[i][1], X[j][0] - X[i][0]) for j in heavy)
        k = len(hl)
        if len(angs) == 1:                                    # uç atom: bağın karşı yanına yelpaze (–OH: 120°)
            a0 = angs[0]
            dirs = [a0 + math.radians(120.0)] if k == 1 else [a0 + math.radians(d) for d in ((120.0, 240.0) if k == 2 else (90.0, 180.0, 270.0))]
        else:
            gaps = [((angs[(n + 1) % len(angs)] - angs[n]) % (2.0 * math.pi) or 2.0 * math.pi, angs[n]) for n in range(len(angs))]
            g, a0 = max(gaps)
            dirs = [a0 + g * (n + 1) / (k + 1) for n in range(k)]
        for h, th in zip(hl, dirs):
            L = float(np.linalg.norm(V[h] - V[i]))
            X[h] = X[i] + L * np.array([math.cos(th), math.sin(th)])
    return X


def dih(X, i, j, k, l):
    return mm.dihedral(X, i, j, k, l)


def main(argv=None):
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    argv = sys.argv[1:] if argv is None else argv
    ops, out_path = NET_OPS, OUT
    if "--ops" in argv:                                       # deneme: düzen işlemleri komut satırından (JSON)
        ops = json.loads(argv[argv.index("--ops") + 1])
    if "--out" in argv:
        out_path = argv[argv.index("--out") + 1]
    m, names, idx = fragment()
    with open(os.path.join(HERE, "owl_r2_pdb.json"), encoding="utf-8") as f:       # yapının kaydı (R2 ile ortak)
        rec = json.load(f)["entries"][PDB_ID]
    with open(os.path.join(HERE, "pdb", f"{PDB_ID}.cif"), "rb") as f:
        cif_sha = hashlib.sha256(f.read()).hexdigest()
    X0 = np.array(m.GetConformer(0).GetPositions())
    mh = Chem.AddHs(m, addCoords=True)
    n_heavy = m.GetNumAtoms()
    for a in mh.GetAtoms():                   # hidrojenlerin adı: bağlı olduğu atomdan
        if a.GetSymbol() == "H":
            names.append("H@" + names[a.GetNeighbors()[0].GetIdx()])
    X = relax_h(mh)
    assert float(np.abs(X[:n_heavy] - X0).max()) < 1e-9, "ağır atomlar yerinden oynadı"
    ref = Chem.Mol(mh)
    sym = [a.GetSymbol() for a in ref.GetAtoms()]
    order, q = mm.bond_model(ref)
    c0 = idx[(MID, "C5'")]
    V = X - X[c0]                             # başlangıç: merkezdeki karbon
    lob, totals = mm.lobes(ref, V, order, q)
    N2, fix, _nb, subtree, same = layout2d(m, mh, V, order)   # yapı formülü düzeni (kollar için)
    fix(c0, None)
    N2 = apply_ops(N2, ops, idx, subtree, same)
    N2 = place_h(mh, N2, V, n_heavy)
    N2 = N2 - N2[c0]
    N3 = np.concatenate([N2, np.zeros((len(N2), 1))], axis=1)
    lob2, totals2 = mm.lobes(ref, N3, order, q)
    assert max(abs(a - b) for a, b in zip(totals, totals2)) < 1e-6
    worst = 0.0
    for b_ in ref.GetBonds():                                 # düzende bağ boyları: halka dışı bağlar tam, halkalar ortalamada
        i, j = b_.GetBeginAtomIdx(), b_.GetEndAtomIdx()
        d3, d2 = float(np.linalg.norm(V[i] - V[j])), float(np.linalg.norm(N2[i] - N2[j]))
        if not b_.IsInRing():
            assert abs(d3 - d2) < 1e-6, (names[i], names[j], d3, d2)
        worst = max(worst, abs(d3 - d2))
    close = min(float(np.linalg.norm(N2[i] - N2[j])) for i in range(len(N2)) for j in range(i) if sym[i] != "H" and sym[j] != "H")

    # --- kontrol: elektron sayısı, stereokimya (yazılan koordinatlardan), bağ boyları
    charge = int(sum(a.GetFormalCharge() for a in ref.GetAtoms()))
    electrons = int(sum(Z[s] for s in sym) - charge)
    assert abs(sum(totals) - electrons) < 1e-6, (sum(totals), electrons)
    for i, s in enumerate(sym):
        assert abs(totals[i] - (Z[s] - q[i])) < 1e-6, (i, s, totals[i])
    chk = Chem.Mol(ref)
    conf = chk.GetConformer(0)
    for i in range(chk.GetNumAtoms()):
        conf.SetAtomPosition(i, [float(v) for v in V[i]])
    Chem.AssignStereochemistryFrom3D(chk, confId=0, replaceExistingTags=True)
    rdCIPLabeler.AssignCIPLabels(chk)
    cip = {names[a.GetIdx()]: a.GetProp("_CIPCode") for a in chk.GetAtoms() if a.HasProp("_CIPCode")}
    want = {"C1'": "R", "C3'": "S", "C4'": "R"}          # 2′-deoksi-D-riboz (dAMP kaydındaki etiketlerle aynı)
    for seq, rn in ((PREV, "DA"), (MID, "DA"), (NEXT, "DT")):
        for nm, lab in want.items():
            got = cip.get(f"{rn}{seq}:{nm}")
            assert got == lab, (seq, nm, got, cip)
    for b in ref.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        d = float(np.linalg.norm(V[i] - V[j]))
        lo, hi = (0.93, 1.13) if "H" in (sym[i], sym[j]) else (1.19, 1.70)
        assert lo <= d <= hi, (names[i], names[j], d)

    g = lambda seq, nm: idx[(seq, nm)]
    nb = {i: [] for i in range(len(sym))}
    for (i, j) in order:
        nb[i].append(j)
        nb[j].append(i)
    hs = [j for j in nb[c0] if sym[j] == "H"]
    o5, c4 = g(MID, "O5'"), g(MID, "C4'")
    meas = {
        "C5'-H": [mm.dist(V, c0, h) for h in hs], "C5'-O5'": mm.dist(V, c0, o5), "C5'-C4'": mm.dist(V, c0, c4),
        "P-O5'": mm.dist(V, g(MID, "P"), o5), "O3'(dA5)-P": mm.dist(V, g(PREV, "O3'"), g(MID, "P")),
        "O3'-P(dT7)": mm.dist(V, g(MID, "O3'"), g(NEXT, "P")), "C1'-N9": mm.dist(V, g(MID, "C1'"), g(MID, "N9")),
        "O5'-C5'-C4'": mm.angle(V, o5, c0, c4), "H-C5'-H": mm.angle(V, hs[0], c0, hs[1]),
        "alpha": dih(V, g(PREV, "O3'"), g(MID, "P"), o5, c0), "beta": dih(V, g(MID, "P"), o5, c0, c4),
        "gamma": dih(V, o5, c0, c4, g(MID, "C3'")), "delta": dih(V, c0, c4, g(MID, "C3'"), g(MID, "O3'")),
        "epsilon": dih(V, c4, g(MID, "C3'"), g(MID, "O3'"), g(NEXT, "P")),
        "zeta": dih(V, g(MID, "C3'"), g(MID, "O3'"), g(NEXT, "P"), g(NEXT, "O5'")),
        "chi": dih(V, g(MID, "O4'"), g(MID, "C1'"), g(MID, "N9"), g(MID, "C4")),
    }
    ring = [g(MID, k) for k in ("C4'", "O4'", "C1'", "C2'", "C3'")]
    base = [g(MID, k) for k in ("N9", "C8", "N7", "C5", "C6", "N6", "N1", "C2", "N3", "C4")]
    for label, at in (("seker", ring), ("baz", base)):
        P = V[at] - V[at].mean(0)
        meas[f"{label} duzlem sapmasi"] = float(np.abs(P @ np.linalg.svd(P)[2][2]).max())
    pack = lambda ll: [[round(float(l[0]), 4), round(float(l[1]), 4), round(float(l[2]), 4),
                        round(float(l[3]), 4), l[4], round(float(l[5]), 4)] for l in ll]
    atoms = [{"el": sym[i], "name": names[i], "p": [round(float(v), 4) for v in V[i]], "q": round(float(q[i]), 4),
              "core": mm.CORE[sym[i]], "lobes": pack(lob[i]),
              "n": [round(float(v), 4) for v in N2[i]], "nl": pack(lob2[i])}
             for i in range(len(sym))]
    meas["duzen: halka baginda en buyuk fark"] = worst
    meas["duzen: en yakin iki agir atom"] = close
    doc = {
        "about": "ORGANIC WORLD R0: merkezdeki karbonun çevresindeki DNA parçası (Å; başlangıç dA6 C5′; yönelim kristaldeki gibi)",
        "made_by": "owl_r0_dna_make.py", "rdkit": rdBase.rdkitVersion,
        "made_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "source": {"pdb": PDB_ID, "chain": CHAIN, "residues": {"prev": f"DA{PREV}", "mid": f"DA{MID}", "next": f"DT{NEXT}"},
                   "method": rec["methods"][0], "resolution_A": rec["resolution_angstrom"], "title": rec["title"],
                   "record": "owl_r2_pdb.json", "file": f"pdb/{PDB_ID}.cif", "file_sha256": cif_sha},
        "method": "ağır atomlar kristal yapıdan; hidrojenler RDKit ile eklendi ve MMFF94 ile gevşetildi (ağır atomlar sabit, "
                  "elektrostatik kapalı); loblar owl_mol_make.py'nin bağ modeliyle",
        "net": "n, nl: yapı formülü düzeni (RDKit Compute2DCoords; halka dışı bağlar gerçek boyda, halka sistemleri gerçek "
               "ortalama bağ boyunda; hidrojenler en geniş boşlukta). Başlangıç merkezdeki karbon. net_ops: formülün "
               "duruşunu değiştiren aynalama ve döndürmeler (bağ boyları ve bağlantılar değişmez).",
        "net_ops": [list(o) for o in ops],
        "name": "d(…pApApT…): 1BNA A zinciri, 5–7. nükleotitler; 5′ ucu metil ester, 3′ ucu –OH",
        "formula": rdMolDescriptors.CalcMolFormula(ref), "charge": charge, "electrons": electrons,
        "center": c0, "roles": {"C5'": c0, "H5'": hs, "O5'": o5, "C4'": c4, "P": g(MID, "P"), "O3'": g(MID, "O3'"),
                                 "P_prev": g(PREV, "P"), "O3'_prev": g(PREV, "O3'"), "P_next": g(NEXT, "P"),
                                 "N9": g(MID, "N9"), "C1'": g(MID, "C1'")},
        "cip": cip, "measured": {k: ([round(float(x), 4) for x in v] if isinstance(v, list) else round(float(v), 4)) for k, v in meas.items()},
        "atoms": atoms, "bonds": [[int(i), int(j), round(float(b), 4)] for (i, j), b in sorted(order.items())],
        "rings": [[int(i) for i in r] for r in ref.GetRingInfo().AtomRings()],
        "ring_mid": ring, "base_mid": base,
    }
    with open(out_path, "w", encoding="utf-8", newline="\n") as f:
        json.dump(doc, f, ensure_ascii=False, separators=(",", ":"))
        f.write("\n")
    print(f"{os.path.basename(out_path)}  {len(atoms)} atom ({n_heavy} ağır, {len(atoms) - n_heavy} H) · {doc['formula']} · yük {charge} · {electrons} elektron")
    print("  merkez: " + names[c0] + " · komşular: " + ", ".join(f"{names[j]} {mm.dist(V, c0, j):.3f} Å" for j in nb[c0]))
    print("  " + " · ".join(f"{k} {v:.1f}°" for k, v in meas.items() if k in ("alpha", "beta", "gamma", "delta", "epsilon", "zeta", "chi")))
    o3p, o3pn, po5 = meas["O3'(dA5)-P"], meas["O3'-P(dT7)"], meas["P-O5'"]
    print(f"  O3′(dA5)–P {o3p:.3f} Å · O3′–P(dT7) {o3pn:.3f} Å · P–O5′ {po5:.3f} Å · "
          f"şeker düzleminden sapma {meas['seker duzlem sapmasi']:.3f} Å · baz {meas['baz duzlem sapmasi']:.3f} Å")
    print("  CIP: " + ", ".join(f"{k} {v}" for k, v in cip.items()))
    print(f"  düzen: halka dışı bağlar gerçek boyda; halka bağlarında en büyük fark {worst:.3f} Å; en yakın iki ağır atom {close:.2f} Å")
    return 0


if __name__ == "__main__":
    sys.exit(main())
