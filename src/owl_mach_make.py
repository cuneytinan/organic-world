# -*- coding: utf-8 -*-
"""
owl_mach_make.py — R3 için hücre makineleri  →  owl_machines.json

Posteri kurmak için gerekmez; owl_r3.py yalnız ürettiği JSON'u okur.
Gerekenler: yalnız numpy (ve yanındaki owl_fold_make.py'nin geometri yardımcıları).

Kaynak
  pdb/ klasöründeki koordinat dosyaları (RCSB Protein Data Bank, CC0; kayıtları owl_r3_pdb.json'da).
  27 Aralık 2026'dan beri liste hücre çekirdeğinde bulunan makinelerdir (yer kayıtları: owl_locations.json).
  Deneysel yapılar olduğu gibi alınır:
    NUC    3AFA           insan nükleozom çekirdek parçacığı: histon oktameri + 146 baz çifti DNA
    R60    6Y0G (L…)      insan ribozomunun büyük alt birimi (60S): 80S yapısından ayrılmış hâli
    R40    6Y0G (S…)      küçük alt birim (40S). Çekirdekteki ön-parçacıklar bunlara yakındır ama birleştirme etmenleri
                          taşır; burada olgun alt birimlerin yapısı kullanılır (mRNA ve tRNA'lar alınmaz).
    PROT   5GJR           insan 26S proteazomu (20S çekirdek + iki 19S başlık)
    SPL    5YZG           insan spliceosomu (C kompleksi)
    POL2   5FLM           RNA polimeraz II uzama kompleksi (sığır), DNA–RNA iskelesiyle
    REPL   7PFO           insan replizomunun çekirdeği: CMG helikazı (MCM2–7, CDC45, GINS), Pol ε, AND-1, TIMELESS–TIPIN,
                          Claspin; çatal DNA'sıyla
    MED    7LBM           insan Mediator'ı ile transkripsiyon başlama kompleksi: Pol II, genel etmenler (TFIIA, B, D'nin
                          TBP'si, E, F), TFIIH ve promotör DNA'sı
    BAF    6LTJ           insan BAF (SWI/SNF) kromatin yeniden düzenleyicisi, tuttuğu nükleozomla (aktin modülü içinde)

Kabalaştırma (OWL_SPEC §5.2: R3'te nokta bir protein alt birimi ölçüsünde hacim öğesidir)
  Kalıntı başına tek nokta alınır (proteinde Cα, nükleik asitte P) ve hacmiyle tartılır (kalıntı 134 Å³, nükleotit
  320 Å³). Noktalar eşit hacimli kümelere bölünür (en uzak nokta örneklemesi, sonra üç Lloyd adımı): her küme bir
  hacim öğesidir, sayısı toplam hacim / d³. Beş ayrıntı düzeyi yazılır (d = 12.3 · 19.7 · 31.5 · 50.4 · 80.6 Å);
  çizici, ekranda öğeler ~3 px aralıkla dursun diye ölçeğe uyan düzeyi seçer. En ince düzeyde öğe ~14 kalıntıdır
  (1.5 kDa). Her öğeye dış normal ve açıklık verilir: çevresindeki 2.6 aralık yarıçaplı kürenin
  ne kadarı doluysa o kadar gömülüdür.

Her makine kendi görünüm çerçevesine çevrilir (x: yatay/teğet, y: dikey/dışa, z: izleyiciye); çerçeveler öz
dönmedir (ayna yok), yani el yönü korunur. JSON'da uzunluklar 0.1 Å tam sayıdır.
"""

import gzip
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PDB_DIR = os.path.join(HERE, "pdb")
OUT = os.path.join(HERE, "owl_machines.json")

if HERE not in sys.path:
    sys.path.insert(0, HERE)

import owl_fold_make as fm                                  # kabsch, screw, pca_frame, nelder_mead

SEED = 3003
LEVELS = (12.3, 19.7, 31.5, 50.4, 80.6)                    # Å: hacim öğelerinin aralığı (düzey 0…4)
VOL = {"CA": 134.0, "P": 320.0}                            # Å³: kalıntı / nükleotit (kısmi özgül hacimden)
MASS = {"CA": 0.110, "P": 0.330}                           # kDa
EXPO = (0.42, 0.78)                                        # doluluk: altı tam açık, üstü tam gömülü
R_FIELD = 2.6                                              # normal ve doluluk için komşuluk yarıçapı (aralık cinsinden)
MEMBRANE_HALF = 19.0                                       # Å: zarın ortasından lipit başlarına (fosfat düzlemi)

WANT_CATS = ("_entity", "_entity_poly", "_struct_asym")
_STOP = ("#", "loop_", "_", "data_")


# ------------------------------------------------------------------ mmCIF
def cif_tokens(line):
    out, i, n = [], 0, len(line)
    while i < n:
        c = line[i]
        if c in " \t":
            i += 1
            continue
        if c in "'\"":
            j = i + 1
            while j < n and not (line[j] == c and (j + 1 == n or line[j + 1] in " \t")):
                j += 1
            out.append(line[i + 1:j])
            i = j + 1
        else:
            j = i
            while j < n and line[j] not in " \t":
                j += 1
            out.append(line[i:j])
            i = j
    return out


def read_cif(name, atom_names=("CA", "P")):
    """Bir mmCIF dosyasını tek geçişte oku (pdb/<name>, .gz olabilir).

    Döner: {"entity": {id: açıklama}, "poly": {varlık id: (tür, [zincirler])}, "atoms": yapılandırılmış dizi}.
    atoms: ilk model, ilk alternatif konum; yalnız atom_names içindeki atomlar (Cα ve P: kalıntı başına bir nokta).
    Alanlar: chain (auth_asym_id), ent (varlık), seq (auth_seq_id), comp, name, x, y, z."""
    path = os.path.join(PDB_DIR, name)
    op = gzip.open if path.endswith(".gz") else open
    cats = {c: [] for c in WANT_CATS}
    single = {c: {} for c in WANT_CATS}
    rows = []
    with op(path, "rt", encoding="utf-8", errors="replace") as f:
        it = iter(f)
        ln = next(it, None)

        def text_block(first):
            txt = [first[1:].rstrip("\n")]
            nx = next(it, None)
            while nx is not None and not nx.startswith(";"):
                txt.append(nx.rstrip("\n"))
                nx = next(it, None)
            return " ".join(s.strip() for s in txt).strip()

        while ln is not None:
            if ln.startswith("loop_"):
                names = []
                ln = next(it, None)
                while ln is not None and ln.startswith("_"):
                    names.append(ln.strip())
                    ln = next(it, None)
                cat = names[0].split(".", 1)[0] if names else ""
                cols = [n.split(".", 1)[1] for n in names]
                if cat == "_atom_site":
                    ix = {c: i for i, c in enumerate(cols)}
                    ia, ialt, imod = ix["label_atom_id"], ix["label_alt_id"], ix.get("pdbx_PDB_model_num")
                    ic, ie, isq, icm = ix["auth_asym_id"], ix["label_entity_id"], ix["auth_seq_id"], ix["label_comp_id"]
                    jx, jy, jz = ix["Cartn_x"], ix["Cartn_y"], ix["Cartn_z"]
                    m0 = None
                    while ln is not None and not ln.startswith(_STOP):
                        t = ln.split()
                        nm = t[ia].strip('"')
                        if nm in atom_names and t[ialt] in (".", "A", "?"):
                            if m0 is None:
                                m0 = t[imod] if imod is not None else "1"
                            if imod is None or t[imod] == m0:
                                rows.append((t[ic], t[ie], int(t[isq]), t[icm], nm, float(t[jx]), float(t[jy]), float(t[jz])))
                        ln = next(it, None)
                elif cat in cats:
                    buf = []
                    while ln is not None and not ln.startswith(_STOP):
                        if ln.startswith(";"):
                            buf.append(text_block(ln))
                        else:
                            buf += cif_tokens(ln.rstrip("\n"))
                        ln = next(it, None)
                        while len(buf) >= len(cols):
                            cats[cat].append(dict(zip(cols, buf[:len(cols)])))
                            buf = buf[len(cols):]
                else:
                    while ln is not None and not ln.startswith(_STOP):
                        if ln.startswith(";"):
                            text_block(ln)
                        ln = next(it, None)
                continue
            if ln.startswith("_"):
                cat = ln.split(".", 1)[0]
                if cat in single:
                    t = cif_tokens(ln.rstrip("\n"))
                    key = t[0].split(".", 1)[1]
                    if len(t) >= 2:
                        single[cat][key] = t[1]
                    else:
                        nx = next(it, None)
                        if nx is not None and nx.startswith(";"):
                            single[cat][key] = text_block(nx)
                        elif nx is not None:
                            tt = cif_tokens(nx.rstrip("\n"))
                            single[cat][key] = tt[0] if tt else ""
            ln = next(it, None)
    for c in WANT_CATS:
        if not cats[c] and single[c]:
            cats[c] = [single[c]]
    entity = {r["id"]: r.get("pdbx_description", "") for r in cats["_entity"]}
    poly = {r["entity_id"]: (r.get("type", ""), r.get("pdbx_strand_id", "").replace(" ", "").split(","))
            for r in cats["_entity_poly"]}
    A = np.array(rows, dtype=[("chain", "U12"), ("ent", "U6"), ("seq", "i4"), ("comp", "U4"), ("name", "U4"),
                              ("x", "f8"), ("y", "f8"), ("z", "f8")])
    return {"entity": entity, "poly": poly, "atoms": A}


def xyz(A):
    return np.stack([A["x"], A["y"], A["z"]], axis=1)


# ------------------------------------------------------------------ geometri
def unit(v):
    return v / np.linalg.norm(v)


def perp(v, a):
    """v'nin a'ya dik bileşeni, birim boyda."""
    return unit(v - (v @ a) * a)


def rodrigues(ax, ang):
    """ax çevresinde ang (radyan) dönme."""
    K = np.array([[0.0, -ax[2], ax[1]], [ax[2], 0.0, -ax[0]], [-ax[1], ax[0], 0.0]])
    return np.eye(3) + math.sin(ang) * K + (1.0 - math.cos(ang)) * (K @ K)


def rand_rot(rng):
    Q, R = np.linalg.qr(rng.normal(size=(3, 3)))
    Q = Q * np.sign(np.diag(R))
    if np.linalg.det(Q) < 0:
        Q[:, 0] *= -1.0
    return Q


def frame(x, y):
    """Satırları (x, y, z = x × y) olan öz dönme; y, x'e dikleştirilir."""
    x = unit(np.asarray(x, float))
    y = perp(np.asarray(y, float), x)
    return np.array([x, y, np.cross(x, y)])


def common(A, c1, c2):
    """İki zincirin ortak kalıntılarının Cα'ları (aynı sırada)."""
    m1 = (A["chain"] == c1) & (A["name"] == "CA")
    m2 = (A["chain"] == c2) & (A["name"] == "CA")
    s = np.intersect1d(A["seq"][m1], A["seq"][m2])
    i1 = np.searchsorted(A["seq"][m1], s)
    i2 = np.searchsorted(A["seq"][m2], s)
    return xyz(A[m1])[i1], xyz(A[m2])[i2]


# ------------------------------------------------------------------ kabalaştırma
def nearest(X, C):
    out = np.empty(len(X), dtype=np.int64)
    C32 = C.astype(np.float32)
    c2 = (C32 ** 2).sum(1)
    step = max(1, int(1e7 // max(1, len(C))))
    for i in range(0, len(X), step):
        x = X[i:i + step].astype(np.float32)
        out[i:i + step] = ((x ** 2).sum(1)[:, None] - 2.0 * x @ C32.T + c2[None, :]).argmin(1)
    return out


def cluster(X, w, d, rng, iters=3):
    """Noktaları hacmi d³ olan öğelerde topla: öğe sayısı = toplam hacim / d³. Tohumlar en uzak nokta
    örneklemesiyle seçilir (eşit aralıklı dağılır), sonra Lloyd adımlarıyla dengelenir. Döner: (merkezler, hacimler)."""
    k = max(1, int(round(float(w.sum()) / d ** 3)))
    if k >= len(X):
        return X.astype(float).copy(), w.astype(float).copy()
    X32 = X.astype(np.float32)
    idx = np.empty(k, dtype=np.int64)
    idx[0] = int(rng.integers(len(X)))
    dist = ((X32 - X32[idx[0]]) ** 2).sum(1)
    for i in range(1, k):
        idx[i] = int(dist.argmax())
        dist = np.minimum(dist, ((X32 - X32[idx[i]]) ** 2).sum(1))
    C = X[idx].astype(float)
    ww = np.ones(k)
    for _ in range(iters):
        lab = nearest(X, C)
        ww = np.bincount(lab, weights=w, minlength=len(C))
        Cn = np.stack([np.bincount(lab, weights=w * X[:, j], minlength=len(C)) for j in range(3)], 1)
        ok = ww > 0
        C, ww = Cn[ok] / ww[ok][:, None], ww[ok]
    return C, ww


def beads(X, w, cls, d, rng):
    """Sınıf sınıf kabalaştır (bir öğe tek sınıftandır). Döner: (merkez, hacim, sınıf)."""
    Cs, Vs, Ks = [], [], []
    for c in sorted(set(cls.tolist())):
        m = cls == c
        C, V = cluster(X[m], w[m], d, rng)
        Cs.append(C)
        Vs.append(V)
        Ks += [c] * len(C)
    return np.vstack(Cs), np.concatenate(Vs), np.array(Ks)


def fields(C, V, d):
    """Öğe başına dış normal ve açıklık (0…1)."""
    rn = R_FIELD * d
    full = 4.0 / 3.0 * math.pi * rn ** 3
    n = len(C)
    nrm, bur = np.zeros((n, 3)), np.zeros(n)
    C32, V32 = C.astype(np.float32), V.astype(np.float32)
    step = max(1, int(4e6 // max(1, n)))
    for i in range(0, n, step):
        dv = C32[None, :, :] - C32[i:i + step, None, :]
        wv = (np.linalg.norm(dv, axis=2) < rn) * V32[None, :]
        tot = wv.sum(1)
        nrm[i:i + step] = -(dv * wv[:, :, None]).sum(1) / np.maximum(1e-6, tot)[:, None]
        bur[i:i + step] = tot / full
    ln = np.linalg.norm(nrm, axis=1)
    nrm = np.where(ln[:, None] > 1e-3, nrm / np.maximum(1e-9, ln)[:, None], np.array([0.0, 0.0, 1.0]))
    ex = np.clip((EXPO[1] - bur) / (EXPO[1] - EXPO[0]), 0.0, 1.0)
    return nrm, ex


def i10(a):
    return [int(round(float(v) * 10.0)) for v in np.asarray(a).ravel()]


def level(C, V, K, d, radial=None):
    """Bir düzeyin JSON kaydı. radial: sınıf → True ise o sınıfın normali merkezden dışa alınır (kesecik)."""
    nrm, ex = fields(C, V, d)
    if radial:
        for c in radial:
            m = K == c
            if m.any():
                nrm[m] = C[m] / np.maximum(1e-9, np.linalg.norm(C[m], axis=1))[:, None]
                ex[m] = 1.0
    r = (3.0 * V / (4.0 * math.pi)) ** (1.0 / 3.0)
    return {"d": d, "n": int(len(C)), "xyz": i10(C), "r": i10(r), "cls": "".join(K.tolist()),
            "nrm": [int(round(float(v) * 9.0)) for v in nrm.ravel()],
            "ex": "".join(str(int(round(float(e) * 9.0))) for e in ex)}


def lods(X, w, cls, R, c0, levels, rng, sym=None, more=None, radial=None):
    """Düzeyleri kur. X: yapının kendi çerçevesinde noktalar (asimetrik birim); sym: çoğaltma dönüşümleri [(R, t)];
    more(d) → düzeye eklenecek hazır öğeler (merkez, hacim, sınıf), görünüm çerçevesinde."""
    out = []
    for d in levels:
        C, V, K = beads(X, w, cls, d, rng)
        if sym:
            C = np.vstack([C @ Rk.T + tk for Rk, tk in sym])
            V, K = np.tile(V, len(sym)), np.tile(K, len(sym))
        C = (C - c0) @ R.T
        if more:
            C2, V2, K2 = more(d)
            C, V, K = np.vstack([C, C2]), np.concatenate([V, V2]), np.concatenate([K, K2])
        out.append(level(C, V, K, d, radial))
    return out


def weights(A):
    return np.array([VOL[n] for n in A["name"]]), float(sum(MASS[n] for n in A["name"]))


def extent(P):
    return [round(float(v), 1) for v in (P.max(0) - P.min(0))]


def counts(A):
    return {"protein_residues": int((A["name"] == "CA").sum()), "nucleotides": int((A["name"] == "P").sum())}


# ------------------------------------------------------------------ makineler
def nucleosome(rng):
    D = read_cif("3AFA.cif.gz", ("CA", "P", "C1'"))
    A = D["atoms"]
    X = xyz(A)

    def sel(chain, name):
        m = (A["chain"] == chain) & (A["name"] == name)
        return dict(zip(A["seq"][m].tolist(), X[m]))

    c1i, c1j, pi, pj = sel("I", "C1'"), sel("J", "C1'"), sel("I", "P"), sel("J", "P")
    n_bp = len(c1i)
    pair = [float(np.linalg.norm(c1i[k] - c1j[293 - k])) for k in range(1, n_bp + 1)]
    bpc = np.array([0.5 * (c1i[k] + c1j[293 - k]) for k in range(1, n_bp + 1)])      # baz çifti merkezleri (C1' orta noktası)
    # süper sarmalın ekseni: yarıçapın değişintisini en küçük yapan doğru
    Q = bpc - bpc.mean(0)
    _w, Vv = np.linalg.eigh(Q.T @ Q)
    a0, e1, e2 = Vv[:, 0], Vv[:, 2], Vv[:, 1]

    def geom(p):
        a = unit(a0 + p[0] * e1 + p[1] * e2)
        c = bpc.mean(0) + 40.0 * (p[2] * e1 + p[3] * e2)
        h = (bpc - c) @ a
        return a, c, h, np.linalg.norm((bpc - c) - np.outer(h, a), axis=1)

    p, _f = fm.nelder_mead(lambda q: float(np.var(geom(q)[3])), [0.0, 0.0, 0.0, 0.0], 0.05, iters=600)
    a, c, h, rad = geom(p)
    mid = 0.5 * (bpc[n_bp // 2 - 1] + bpc[n_bp // 2])       # ikili eksen: ortadaki iki baz çiftinin arası
    y = perp(mid - c, a)
    R = np.array([np.cross(y, a), y, a])                    # x = y × z, z = süper sarmal ekseni (izleyiciye)
    c0 = c + a * float(h.mean())
    V = (bpc - c0) @ R.T
    phi = np.unwrap(np.arctan2(V[:, 1], V[:, 0]))
    slope = float(np.polyfit(phi, V[:, 2], 1)[0])            # dz/dφ: eksi ise sol elli
    tf = lambda q: (np.asarray(q) - c0) @ R.T
    p1 = [tf(pi[k]) if k in pi else None for k in range(1, n_bp + 1)]
    p2 = [tf(pj[293 - k]) if (293 - k) in pj else None for k in range(1, n_bp + 1)]
    f1, f2 = next(i for i, q in enumerate(p1) if q is not None), next(i for i, q in enumerate(p2) if q is not None)
    s1 = np.array([q for q in p1 if q is not None])
    s2 = np.array([q for q in p2 if q is not None])
    Pall = np.vstack([s1, s2])
    m = np.isin(A["name"], ("CA", "P"))
    B = A[m]
    cls = np.where(B["name"] == "P", "d", "h")
    w, mass = weights(B)
    step = np.linalg.norm(np.diff(V, axis=0), axis=1)
    return {
        "name": "nükleozom çekirdek parçacığı", "pdb": "3AFA", "size_A": 110.0, "ext": extent(tf(xyz(B))),
        "lod": lods(xyz(B), w, cls, R, c0, LEVELS, rng),
        "dna": {"n_bp": n_bp, "bpc": i10(V), "p1": {"first": f1, "xyz": i10(s1)}, "p2": {"first": f2, "xyz": i10(s2)}},
        "measured": dict(counts(B), mass_kDa=round(mass, 1), base_pairs=n_bp,
                         c1_c1_A=[round(min(pair), 2), round(max(pair), 2)],
                         superhelix_turns=round(abs(float(phi[-1] - phi[0])) / (2.0 * math.pi), 3),
                         turns_central_129bp=round(abs(float(phi[-9] - phi[8])) / (2.0 * math.pi), 3),
                         superhelix_radius_A=[round(float(rad.mean()), 2), round(float(rad.std()), 2)],
                         superhelix_pitch_A=round(abs(slope) * 2.0 * math.pi, 2), left_handed=bool(slope < 0.0),
                         bp_step_A=[round(float(step.mean()), 2), round(float(step.min()), 2), round(float(step.max()), 2)],
                         disc_diameter_A=round(2.0 * float(np.hypot(Pall[:, 0], Pall[:, 1]).max()), 1),
                         disc_height_A=round(float(Pall[:, 2].max() - Pall[:, 2].min()), 1)),
    }


def by_entity(D, table, default="p"):
    """Nokta başına sınıf harfi: varlığın açıklamasında (_entity.pdbx_description) tablodaki ilk eşleşen parçaya göre."""
    A = D["atoms"]
    cls = np.full(len(A), default)
    for e, desc in D["entity"].items():
        for part, letter in table:
            if part in desc:
                cls[A["ent"] == e] = letter
                break
    return cls


def centred(X, R):
    """Görünüm çerçevesinde kutunun ortası başlangıç olsun: (c0, P)."""
    V = X @ R.T
    c0 = (0.5 * (V.max(0) + V.min(0))) @ R
    return c0, (X - c0) @ R.T


def _subunit(rng, big):
    """6Y0G'den tek alt birim: büyük (60S; zincir adları L…) ya da küçük (40S; S…). Öteki alt birime bakan yüz izleyiciye."""
    D = read_cif("6Y0G.cif.gz")
    A = D["atoms"]
    Xa = xyz(A)
    m_big, m_small = np.char.startswith(A["chain"], "L"), np.char.startswith(A["chain"], "S")
    c60, c40 = Xa[m_big].mean(0), Xa[m_small].mean(0)
    sel = m_big if big else m_small
    B, X = A[sel], Xa[sel]
    z = unit(c40 - c60) if big else unit(c60 - c40)
    rna = {c: int(((B["chain"] == c) & (B["name"] == "P")).sum()) for c in sorted(set(B["chain"].tolist()))}
    rna = {c: n for c, n in rna.items() if n > 0}
    if big:                                                 # merkezî çıkıntı (5S rRNA: en kısa RNA zinciri) yukarı
        c5s = X[B["chain"] == min(rna, key=rna.get)].mean(0)
        y = unit(perp(c5s - X.mean(0), z))
    else:                                                   # uzun eksen gövde–baş; baş (küçük uç) yukarı
        Q = X - X.mean(0)
        Qp = Q - np.outer(Q @ z, z)
        _w, Vv = np.linalg.eigh(Qp.T @ Qp)
        y = unit(perp(Vv[:, 2], z))
        h = Qp @ y
        if h.mean() - 0.5 * (h.max() + h.min()) > 0.0:      # kütlenin çoğu gövdededir: ağırlık merkezi gövdeye yakın
            y = -y
    R = np.array([np.cross(y, z), y, z])
    c0, P = centred(X, R)
    cls = np.where(B["name"] == "P", "R" if big else "r", "L" if big else "S")
    w, mass = weights(B)
    return {
        "name": "ribozomun büyük alt birimi (60S)" if big else "ribozomun küçük alt birimi (40S)", "pdb": "6Y0G",
        "size_A": round(float(max(extent(P)[:2])), 1), "ext": extent(P), "lod": lods(X, w, cls, R, c0, LEVELS, rng),
        "measured": dict(counts(B), mass_kDa=round(mass, 0), chains=len(set(B["chain"].tolist())), rna_chains_nt=rna,
                         subunit_centre_distance_A=round(float(np.linalg.norm(c60 - c40)), 1)),
    }


def large_subunit(rng):
    return _subunit(rng, True)


def small_subunit(rng):
    return _subunit(rng, False)


REPL_CLASS = (("MCM", "m"), ("Cell division control protein 45", "c"), ("GINS", "c"), ("polymerase epsilon", "e"),
              ("WD repeat and HMG-box", "a"), ("imeless", "t"), ("TIMELESS", "t"), ("Claspin", "t"))


def replisome(rng):
    """7PFO: DNA ekseni dikey; çatalın önü (henüz açılmamış çift sarmal) yukarıda. Yandan görünüm."""
    D = read_cif("7PFO.cif.gz")
    A = D["atoms"]
    X = xyz(A)
    dna = A["name"] == "P"
    cls = by_entity(D, REPL_CLASS)
    cls[dna] = "d"
    Xd = X[dna]
    _w, Vv = np.linalg.eigh((Xd - Xd.mean(0)).T @ (Xd - Xd.mean(0)))
    y = Vv[:, 2]
    names = {e: d for e, d in D["entity"].items()}
    lag = np.array([names[e].lower().startswith("lagging") for e in A["ent"]]) & dna
    lead = dna & ~lag
    if (X[lag].mean(0) - X[lead].mean(0)) @ y < 0.0:        # gecikmeli zincirin eşleştiği uç: çift sarmal — öne (yukarı)
        y = -y
    prot = X[~dna]
    Q = prot - prot.mean(0)
    Qp = Q - np.outer(Q @ y, y)
    _w2, V2 = np.linalg.eigh(Qp.T @ Qp)
    x = unit(perp(V2[:, 2], y))
    R = np.array([x, y, np.cross(x, y)])
    c0, P = centred(X, R)
    pd = P[dna]
    w, mass = weights(A)
    ring = X[cls == "m"]
    hr = (ring - ring.mean(0)) - np.outer((ring - ring.mean(0)) @ y, y)
    return {
        "name": "replizom (CMG helikazı + Pol ε + çatal koruyucular)", "pdb": "7PFO", "size_A": round(float(max(extent(P)[:2])), 1),
        "ext": extent(P), "lod": lods(X, w, cls, R, c0, LEVELS, rng),
        "ports": {"dna_front": i10(pd[np.argmax(pd[:, 1])]), "dna_back": i10(pd[np.argmin(pd[:, 1])])},
        "measured": dict(counts(A), mass_kDa=round(mass, 0), chains=len(set(A["chain"].tolist())),
                         class_residues={k: int((cls == k).sum()) for k in "mceatd"},
                         dna_nt={"leading": int(lead.sum()), "lagging": int(lag.sum())},
                         mcm_ring_radius_A=round(float(np.linalg.norm(hr, axis=1).mean()), 1),
                         dna_to_ring_axis_A=round(float(np.linalg.norm(((Xd.mean(0) - ring.mean(0)) - ((Xd.mean(0) - ring.mean(0)) @ y) * y))), 1)),
    }


MED_CLASS = (("Mediator", "k"), ("DNA-directed RNA polymerase", "p"), ("TFIIH", "x"), ("IIH", "x"), ("MAT1", "x"),
             ("Cyclin", "x"), ("kinase 7", "x"), ("TATA", "g"), ("initiation factor", "g"), ("transcription factor", "g"))


def mediator_pic(rng):
    """7LBM: promotör DNA'sı yatay, Mediator üstte."""
    D = read_cif("7LBM.cif.gz")
    A = D["atoms"]
    X = xyz(A)
    dna = A["name"] == "P"
    cls = by_entity(D, MED_CLASS)
    cls[dna] = "d"
    Xd = X[dna]
    _w, Vv = np.linalg.eigh((Xd - Xd.mean(0)).T @ (Xd - Xd.mean(0)))
    x = Vv[:, 2]
    y = unit(perp(X[cls == "k"].mean(0) - Xd.mean(0), x))
    R = np.array([x, y, np.cross(x, y)])
    c0, P = centred(X, R)
    pd = P[dna]
    w, mass = weights(A)
    return {
        "name": "Mediator + Pol II başlama kompleksi", "pdb": "7LBM", "size_A": round(float(max(extent(P)[:2])), 1),
        "ext": extent(P), "lod": lods(X, w, cls, R, c0, LEVELS, rng),
        "ports": {"dna_a": i10(pd[np.argmin(pd[:, 0])]), "dna_b": i10(pd[np.argmax(pd[:, 0])])},
        "measured": dict(counts(A), mass_kDa=round(mass, 0), chains=len(set(A["chain"].tolist())),
                         class_residues={k: int((cls == k).sum()) for k in "pkgxd"},
                         unclassified=int((cls == "p").sum() - sum(int((A["ent"] == e).sum()) for e, d_ in D["entity"].items()
                                                                     if "DNA-directed RNA polymerase" in d_)),
                         mediator_above_dna_A=round(float((P[cls == "k"].mean(0) - pd.mean(0))[1]), 0)),
    }


BAF_CLASS = (("Histone", "h"), ("Actin", "f"), ("BRG1", "a"))


def baf(rng):
    """6LTJ: BAF kompleksi ve tuttuğu nükleozom. BAF üstte; nükleozom, konumuna göre yüzünden ya da kenarından görünür."""
    D = read_cif("6LTJ.cif.gz")
    A = D["atoms"]
    X = xyz(A)
    dna = A["name"] == "P"
    cls = by_entity(D, BAF_CLASS)
    cls[dna] = "d"
    Xd = X[dna]
    _w, Vv = np.linalg.eigh((Xd - Xd.mean(0)).T @ (Xd - Xd.mean(0)))
    z0 = Vv[:, 0]                                           # nükleozomun diski: DNA'nın sardığı eksen
    body = X[(cls != "h") & ~dna]
    v = body.mean(0) - X[cls == "h"].mean(0)
    tilt = math.degrees(math.acos(min(1.0, abs(float(unit(v) @ z0)))))
    if tilt >= 55.0:                                        # BAF diskin kenarında: disk yüzünden görünür
        y = unit(perp(v, z0))
        R = np.array([np.cross(y, z0), y, z0])
        view = "disk yüzünden"
    else:                                                   # BAF diskin yüzünde: yandan bakılır, disk kenarından görünür
        y = unit(v)
        x = unit(perp(Vv[:, 2], y))
        R = np.array([x, y, np.cross(x, y)])
        view = "disk kenarından"
    c0, P = centred(X, R)
    w, mass = weights(A)
    return {
        "name": "BAF kromatin yeniden düzenleyicisi + nükleozom", "pdb": "6LTJ", "size_A": round(float(max(extent(P)[:2])), 1),
        "ext": extent(P), "lod": lods(X, w, cls, R, c0, LEVELS, rng),
        "measured": dict(counts(A), mass_kDa=round(mass, 0), chains=len(set(A["chain"].tolist())),
                         class_residues={k: int((cls == k).sum()) for k in "hdfap"}, base_pairs=int(dna.sum()) // 2,
                         baf_to_disc_axis_deg=round(tilt, 0), view=view),
    }


def proteasome(rng):
    D = read_cif("5GJR.cif.gz")
    A = D["atoms"]
    X = xyz(A)
    core = np.array([D["entity"].get(e, "").startswith("Proteasome subunit") for e in A["ent"]])
    cls = np.where(core, "c", "k")
    R = fm.pca_frame(X)
    V = X @ R.T
    c0 = (0.5 * (V.max(0) + V.min(0))) @ R
    P = (X - c0) @ R.T
    w, mass = weights(A)
    return {
        "name": "26S proteazom (20S çekirdek + iki 19S başlık)", "pdb": "5GJR", "size_A": extent(P)[0], "ext": extent(P),
        "lod": lods(X, w, cls, R, c0, LEVELS, rng),
        "measured": dict(counts(A), mass_kDa=round(mass, 0), chains=len(set(A["chain"].tolist())),
                         core_20S=dict(counts(A[core]), ext_A=extent(P[core])),
                         caps_19S=dict(counts(A[~core]))),
    }


def spliceosome(rng):
    D = read_cif("5YZG.cif.gz")
    A = D["atoms"]
    X = xyz(A)
    R = fm.pca_frame(X)
    V = X @ R.T
    c0 = (0.5 * (V.max(0) + V.min(0))) @ R
    P = (X - c0) @ R.T
    w, mass = weights(A)
    return {
        "name": "spliceosom (C kompleksi)", "pdb": "5YZG", "size_A": extent(P)[0], "ext": extent(P),
        "lod": lods(X, w, np.where(A["name"] == "P", "r", "p"), R, c0, LEVELS, rng),
        "measured": dict(counts(A), mass_kDa=round(mass, 0), chains=len(set(A["chain"].tolist()))),
    }


def polymerase(rng):
    D = read_cif("5FLM.cif.gz")
    A = D["atoms"]
    X = xyz(A)
    dna, rna = np.isin(A["chain"], ("N", "T")), A["chain"] == "P"
    cls = np.where(dna, "d", np.where(rna, "q", "p"))
    Xd = X[dna]
    _w, Vv = np.linalg.eigh((Xd - Xd.mean(0)).T @ (Xd - Xd.mean(0)))
    xax = Vv[:, 2]                                          # DNA iskelesinin uzun ekseni: lif buradan geçer
    r5 = xyz(A[rna][np.argsort(A[rna]["seq"])])[0]          # RNA'nın 5' ucu: çıkış kanalının ağzı
    prot = X[~dna & ~rna]
    c0 = prot.mean(0)
    R = frame(xax, perp(r5 - Xd.mean(0), xax))
    P = (X - c0) @ R.T
    pd = P[dna]
    w, mass = weights(A)
    return {
        "name": "RNA polimeraz II (uzama kompleksi)", "pdb": "5FLM", "size_A": round(float(max(extent(P[~dna & ~rna])[:2])), 1),
        "ext": extent(P[~dna & ~rna]), "lod": lods(X, w, cls, R, c0, LEVELS, rng),
        "ports": {"dna_a": i10(pd[np.argmin(pd[:, 0])]), "dna_b": i10(pd[np.argmax(pd[:, 0])]), "dna_mid": i10(pd.mean(0)),
                  "rna5": i10((r5 - c0) @ R.T)},
        "measured": dict(counts(A), mass_kDa=round(mass, 0), dna_nt=int(dna.sum()), rna_nt=int(rna.sum())),
    }


BUILD = [("NUC", nucleosome), ("R60", large_subunit), ("R40", small_subunit), ("PROT", proteasome), ("SPL", spliceosome),
         ("POL2", polymerase), ("REPL", replisome), ("MED", mediator_pic), ("BAF", baf)]


def main():
    doc = {"note": "owl_mach_make.py üretir; görünüm çerçevesinde 0.1 Å tam sayılar. Kaynak kayıtları: owl_r3_pdb.json",
           "levels_A": list(LEVELS), "volume_A3": VOL, "order": [k for k, _f in BUILD], "machines": {}}
    for i, (key, fn) in enumerate(BUILD):
        m = fn(np.random.default_rng(SEED + i))
        doc["machines"][key] = m
        ex0 = m["lod"][0]["ex"]
        print(f"{key:<5} {m['pdb']}  {m['name']:<48} {m['ext'][0]:6.0f} × {m['ext'][1]:4.0f} × {m['ext'][2]:4.0f} Å   "
              f"öğe {[(lv['d'], lv['n']) for lv in m['lod']]}   açık payı %{100.0 * sum(c >= '5' for c in ex0) / len(ex0):.0f}")
        print("        " + json.dumps(m["measured"], ensure_ascii=False))
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, separators=(",", ":"))
    print(f"\n{os.path.basename(OUT)}: {os.path.getsize(OUT) / 1024:.0f} kB")
    return 0


if __name__ == "__main__":
    sys.exit(main())
