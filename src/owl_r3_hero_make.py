# -*- coding: utf-8 -*-
"""
owl_r3_hero_make.py — öne çıkan nükleozomun ayrıntısı   (çıktı: owl_r3_hero.json)

Posteri kurmak için GEREKMEZ: owl_build.py yalnız owl_r3_hero.json'u okur.
Bu betik o dosyayı yeniden üretmek içindir; numpy ister, pdb/3AFA.cif.gz'yi okur.

    python owl_r3_hero_make.py

Ne     R3'teki kromatin lifinin nükleozomlarından biri izleyiciye yakın, daha büyük ve ayrıntılı çizilir (owl_r3.HERO).
       Öteki nükleozomlar 12 Å aralıklı kaba noktalarla çizilir; bu dosya öne çıkan için ince düzeyi verir:
       sekiz histonun her amino asidi (Cα atomu, histonun türüyle) ve DNA'nın her baz çiftinin iki C1′ atomu
       (basamaklar için; pürinin hangi zincirde olduğuyla).
Kaynak PDB 3AFA: insan nükleozom çekirdek parçacığı (histon oktameri + 146 baz çifti DNA). Zincirler: A, E histon H3;
       B, F histon H4; C, G histon H2A; D, H histon H2B; I, J DNA.
Çerçeve owl_machines.json'daki NUC ile AYNI (owl_mach_make.nucleosome): başlangıç süper sarmalın ekseni üstünde, z o
       eksen, y ikili eksen. Aynılık burada denetlenir: bu betiğin bulduğu fosfat yerleri owl_machines.json'dakilerle
       karşılaştırılır.
"""

import sys

sys.dont_write_bytecode = True

import hashlib
import json
import os
import time

import numpy as np

import owl_fold_make as fm
import owl_mach_make as mk

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "owl_r3_hero.json")
PDB_ID, PDB_FILE = "3AFA", "3AFA.cif.gz"
TYPES = ("H3", "H4", "H2A", "H2B")
PURINE = ("DA", "DG")


def build():
    D = mk.read_cif(PDB_FILE, ("CA", "P", "C1'"))
    A = D["atoms"]
    X = mk.xyz(A)

    def sel(chain, name, field=None):
        m = (A["chain"] == chain) & (A["name"] == name)
        return dict(zip(A["seq"][m].tolist(), (X[m] if field is None else A[field][m].tolist())))

    c1i, c1j, pi, pj = sel("I", "C1'"), sel("J", "C1'"), sel("I", "P"), sel("J", "P")
    comp_i = sel("I", "C1'", "comp")
    n_bp = len(c1i)
    bpc = np.array([0.5 * (c1i[k] + c1j[293 - k]) for k in range(1, n_bp + 1)])
    # çerçeve: owl_mach_make.nucleosome ile aynı işlem
    Q = bpc - bpc.mean(0)
    _w, Vv = np.linalg.eigh(Q.T @ Q)
    a0, e1, e2 = Vv[:, 0], Vv[:, 2], Vv[:, 1]

    def geom(p):
        a = mk.unit(a0 + p[0] * e1 + p[1] * e2)
        c = bpc.mean(0) + 40.0 * (p[2] * e1 + p[3] * e2)
        h = (bpc - c) @ a
        return a, c, h, np.linalg.norm((bpc - c) - np.outer(h, a), axis=1)

    p, _f = fm.nelder_mead(lambda q: float(np.var(geom(q)[3])), [0.0, 0.0, 0.0, 0.0], 0.05, iters=600)
    a, c, h, _rad = geom(p)
    mid = 0.5 * (bpc[n_bp // 2 - 1] + bpc[n_bp // 2])
    y = mk.perp(mid - c, a)
    R = np.array([np.cross(y, a), y, a])
    c0 = c + a * float(h.mean())
    tf = lambda q: (np.asarray(q) - c0) @ R.T
    # aynılık: owl_machines.json'daki fosfatlarla
    with open(os.path.join(HERE, "owl_machines.json"), encoding="utf-8") as f:
        ref = json.load(f)["machines"]["NUC"]["dna"]
    mine = np.array([tf(pi[k]) for k in range(1, n_bp + 1) if k in pi])
    dev = float(np.abs(mine - np.array(ref["p1"]["xyz"], float).reshape(-1, 3) / 10.0).max())     # orada 0,1 Å'lük tam sayılar
    assert dev < 0.08, ("çerçeve owl_machines.json ile aynı değil", dev)
    # histonlar: varlığın adından tür
    kind = {}
    for ent, (_typ, chains) in D["poly"].items():
        name = D["entity"].get(ent, "").upper()
        for t in sorted(TYPES, key=len, reverse=True):               # H2A ve H2B, H3 ve H4'ten önce
            if t in name.replace("HISTONE ", "").replace(" ", ""):
                for ch in chains:
                    kind[ch] = TYPES.index(t)
                break
    hist = sorted(ch for ch in kind)
    assert len(hist) == 8 and sorted(kind[ch] for ch in hist) == [0, 0, 1, 1, 2, 2, 3, 3], kind
    ca, chains = [], []
    for ch in hist:
        m = (A["chain"] == ch) & (A["name"] == "CA")
        order = np.argsort(A["seq"][m])
        P = tf(X[m][order])
        seq = A["seq"][m][order]
        chains.append({"chain": ch, "type": kind[ch], "first": len(ca), "n": int(len(P)), "seq": [int(seq[0]), int(seq[-1])]})
        ca += [[round(float(v), 1) for v in q] for q in P]
    step = [float(np.linalg.norm(np.array(ca[i + 1]) - np.array(ca[i]))) for cdef in chains for i in range(cdef["first"], cdef["first"] + cdef["n"] - 1)]
    bp = []
    for k in range(1, n_bp + 1):
        bp.append([[round(float(v), 1) for v in tf(c1i[k])], [round(float(v), 1) for v in tf(c1j[293 - k])], 0 if comp_i[k] in PURINE else 1])
    return {"name": "nükleozom çekirdek parçacığı: amino asitler ve baz çiftleri", "types": list(TYPES), "chains": chains, "ca": ca, "bp": bp,
            "measured": {"amino_asit": len(ca), "baz_cifti": n_bp, "cerceve_sapmasi_A": round(dev, 3),
                         "ca_ca_A": [round(min(step), 2), round(float(np.median(step)), 2), round(max(step), 2)],
                         "c1_c1_A": [round(min(float(np.linalg.norm(np.array(b[0]) - np.array(b[1]))) for b in bp), 2),
                                     round(max(float(np.linalg.norm(np.array(b[0]) - np.array(b[1]))) for b in bp), 2)],
                         "tur_basina": {TYPES[t]: [c_["n"] for c_ in chains if c_["type"] == t] for t in range(4)}}}


def main(argv=None):
    try:
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    except Exception:
        pass
    with open(os.path.join(HERE, "owl_r3_pdb.json"), encoding="utf-8") as f:
        rec = json.load(f)["entries"][PDB_ID]
    with open(os.path.join(HERE, "pdb", PDB_FILE), "rb") as f:
        sha = hashlib.sha256(f.read()).hexdigest()
    hero = build()
    doc = {"about": "ORGANIC WORLD R3: öne çıkan nükleozomun ince düzeyi (Å; çerçeve owl_machines.json'daki NUC ile aynı)",
           "made_by": "owl_r3_hero_make.py", "made_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
           "source": {"pdb": PDB_ID, "title": rec.get("title"), "record": "owl_r3_pdb.json", "file": f"pdb/{PDB_FILE}", "file_sha256": sha},
           "frame": "başlangıç süper sarmalın ekseni üstünde; z: süper sarmal ekseni; y: ikili eksen (owl_mach_make.nucleosome)",
           "hero": hero}
    with open(OUT, "w", encoding="utf-8", newline="\n") as f:
        json.dump(doc, f, ensure_ascii=False, separators=(",", ":"))
        f.write("\n")
    print(hero["name"], "·", json.dumps(hero["measured"], ensure_ascii=False), "·", [(c["chain"], hero["types"][c["type"]], c["n"], c["seq"]) for c in hero["chains"]])
    return 0


if __name__ == "__main__":
    sys.exit(main())
