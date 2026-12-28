# -*- coding: utf-8 -*-
"""
owl_fold_make.py — R2 için katlanmış yapılar  →  owl_folds.json

Posteri kurmak için gerekmez; owl_r2.py yalnız ürettiği JSON'u okur.
Gerekenler: yalnız numpy.

Kaynak
  pdb/ klasöründeki koordinat dosyaları (RCSB Protein Data Bank, CC0; kayıtları owl_r2_pdb.json'da).
  27 Aralık 2026'dan beri liste hücre çekirdeğinde bulunan yapılardır (yer kayıtları: owl_locations.json).
  Deneysel yapılar olduğu gibi alınır:
    HIS     3AFA  A–H      insan histon oktameri (H3, H4, H2A, H2B ikişer; nükleozomun DNA'sı alınmaz)
    ACTIN   3HBT  A        G-aktin + ATP (tavşan iskelet kası aktini; çekirdekte de monomer olarak bulunur)
    PCNA    1AXC  A,C,E    insan PCNA'sı: DNA'nın üzerinde kayan halka (trimer; p21 peptitleri alınmaz)
    RAN     1IBR  A,B      Ran·GppNHp (GTP benzeri) + importin-β (1–462): çekirdekte oluşan durum
    FOSJUN  1FOS  E,F+DNA  insan c-Fos · c-Jun lösin fermuarı, 20 baz çiftlik DNA üzerinde (iki α-sarmal)
    TBP     1CDW  A+DNA    insan TATA bağlayan proteini: β-tabakadan eyer, büktüğü 16 baz çiftlik DNA üzerinde
    TRNA    1EHZ  A        maya fenilalanin tRNA'sı (76 nükleotit, değiştirilmiş bazlarıyla)
    UBQ     1UBQ  A        insan ubikitini (76 kalıntı; C ucu Gly75–Gly76)
  Bir öğe ölçüden kurulur (OWL_SPEC §8):
    DNA     1BNA'nın bir baz çiftinin omurgası kalıp alınır, 3.38 Å ve 34.3° adımla 21 baz çifti dizilir
  α-sarmalın şartnamedeki ölçüleri (adım 1.50 Å, dönüş 100°) artık kurulan bir peptitte değil, Fos ve Jun'un
  gerçek sarmallarında ölçülür (measured.helix_*).

Her öğe kendi görünüm çerçevesine çevrilir (x: yatay/teğet, y: dikey/dışa, z: izleyiciye).
JSON'da öğe başına
  trace       zincir izi parçaları (Cα; nükleik asitte P ve C4')
  trace_part  parça başına sınıf harfi (aşağıda)
  blobs       kalıntı başına hacim öğeleri (omurga ve yan zincir; nükleik asitte omurga ve baz):
              yer, atom sayısı, sınıf harfi, dış normal, açıklık
  atoms       ağır atomlar, hacim öğesi sırasıyla
  lig         bağlı küçük moleküller ve iyonlar
  measured    denetim için ölçüler
Sınıf harfleri (renk owl_r2.py'de verilir; renk sınıfı söyler):
  b, s        tek zincirli protein: omurga, yan zincir
  a, c, e, g  çok zincirli yapıda alt birim türü (ör. H3, H4, H2A, H2B)
  P, N        DNA: şeker-fosfat omurgası, baz          Q, R   RNA: omurga, baz
Ayrıca dna_unit: tek baz çifti kalıbı (iki zincirin şeker-fosfat omurgası ve dört bazın iki zincirdeki yeri).
owl_r2.py halkayı dolanan DNA'yı bundan kurar: kalıbı yol boyunca 3.38 Å ve 360°/10.5 adımla dizer.
"""

import gzip
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PDB_DIR = os.path.join(HERE, "pdb")
OUT = os.path.join(HERE, "owl_folds.json")

MODRES = {"HIC": "HIS", "HYP": "PRO", "MSE": "MET"}      # zincirin parçası olan değiştirilmiş kalıntılar
BACKBONE = {"N", "CA", "C", "O", "OXT"}
NA_BACKBONE = {"P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1'"}

# OWL_SPEC §8 hedefleri
DNA_RISE, DNA_TWIST = 3.38, 34.3
DNA_SEQ = "CGCGAATTCGCGCGCGAATTC"                        # 1BNA dizisi, 21 baz çiftine uzatılmış
HELIX_RISE, HELIX_TURN = 1.50, 100.0                     # α-sarmal: kalıntı başına adım (Å) ve dönüş (°)
RNA_BACKBONE = NA_BACKBONE | {"O2'"}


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


def cif_loop(path, prefix):
    """Bir mmCIF kategorisinin satırları: [dict]."""
    with (gzip.open(path, "rt", encoding="utf-8") if path.endswith(".gz") else open(path, encoding="utf-8")) as f:
        lines = f.read().split("\n")
    single, i = {}, 0
    while i < len(lines):
        ln = lines[i]
        if ln.startswith("loop_"):
            j, cols = i + 1, []
            while j < len(lines) and lines[j].startswith("_"):
                cols.append(lines[j].strip())
                j += 1
            if cols and cols[0].startswith(prefix + "."):
                names = [c.split(".", 1)[1] for c in cols]
                rows, buf = [], []
                while j < len(lines) and not lines[j].startswith(("#", "loop_", "_")):
                    if lines[j].startswith(";"):
                        k, txt = j + 1, [lines[j][1:]]
                        while not lines[k].startswith(";"):
                            txt.append(lines[k])
                            k += 1
                        buf.append("\n".join(txt))
                        j = k + 1
                    else:
                        buf += cif_tokens(lines[j])
                        j += 1
                    while len(buf) >= len(names):
                        rows.append(dict(zip(names, buf[:len(names)])))
                        buf = buf[len(names):]
                return rows
            i = j
            continue
        if ln.startswith(prefix + "."):
            t = cif_tokens(ln)
            if len(t) >= 2:
                single[t[0].split(".", 1)[1]] = t[1]
        i += 1
    return [single] if single else []


_ATOMS = {}


def cif_path(pid):
    p = os.path.join(PDB_DIR, pid + ".cif")
    return p if os.path.exists(p) else p + ".gz"


def atoms_of(pid):
    """İlk model, ilk alternatif konum; hidrojen ve su yok."""
    if pid not in _ATOMS:
        rows = cif_loop(cif_path(pid), "_atom_site")
        m0 = rows[0].get("pdbx_PDB_model_num", "1")
        out = []
        for r in rows:
            if r.get("pdbx_PDB_model_num", "1") != m0 or r["label_alt_id"] not in (".", "A", "?"):
                continue
            el = r["type_symbol"].capitalize()
            if el == "H" or r["label_comp_id"] == "HOH":
                continue
            name = r["label_atom_id"]
            if r["label_comp_id"] == "MSE" and el == "Se":      # selenometiyonin kristalografi içindir: metiyonin olarak alınır
                el, name = "S", "SD"
            out.append({"het": r["group_PDB"] == "HETATM", "el": el, "name": name, "ent": r.get("label_entity_id", "?"),
                        "res": r["label_comp_id"], "chain": r["auth_asym_id"], "seq": int(r["auth_seq_id"]),
                        "p": (float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"]))})
        _ATOMS[pid] = out
    return _ATOMS[pid]


def polymer(pid, chain, lo=None, hi=None, na_het=False):
    """Zincirin kalıntıları: [{seq, name, atoms: [(ad, element, yer)]}].
    na_het: zincirin içindeki değiştirilmiş nükleotitler (HETATM yazılır) de alınır; iyonlar ve su dışarıda kalır."""
    res = {}
    for a in atoms_of(pid):
        if a["chain"] != chain or (a["het"] and a["res"] not in MODRES and not na_het):
            continue
        if (lo is not None and a["seq"] < lo) or (hi is not None and a["seq"] > hi):
            continue
        r = res.setdefault(a["seq"], {"seq": a["seq"], "name": a["res"], "atoms": []})
        r["atoms"].append((a["name"], a["el"], np.array(a["p"])))
    out = [res[k] for k in sorted(res)]
    if na_het:
        out = [r for r in out if any(n == "C1'" for (n, _e, _p) in r["atoms"])]
    return out


def het_any(pid, chain, name):
    """Zincire bağlı, adı verilen ilk küçük molekül ya da iyon: [(ad, element, yer)]."""
    seqs = sorted({a["seq"] for a in atoms_of(pid) if a["chain"] == chain and a["res"] == name and a["het"]})
    return hetero(pid, chain, name, seqs[0]) if seqs else []


def entity_names(pid):
    """Zincir (auth_asym_id) → varlığın adı (_entity.pdbx_description)."""
    ent = {r["id"]: r.get("pdbx_description", "") for r in cif_loop(cif_path(pid), "_entity")}
    return {a["chain"]: ent.get(a["ent"], "") for a in atoms_of(pid) if not a["het"]}


def hetero(pid, chain, name, seq):
    return [(a["name"], a["el"], np.array(a["p"])) for a in atoms_of(pid)
            if a["chain"] == chain and a["res"] == name and a["seq"] == seq]


# ------------------------------------------------------------------ geometri
def unit(v):
    return v / np.linalg.norm(v)


def kabsch(P, Q):
    """P'yi Q'ya taşıyan öz dönme ve öteleme (en küçük kareler): Q ≈ P @ R.T + t."""
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, _S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, qc - R @ pc


def screw(R, t):
    """Katı dönüşümün vida bileşenleri: (eksen, açı°, eksen boyunca öteleme, eksen üzerinde bir nokta)."""
    ang = math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(R) - 1.0) / 2.0))))
    ax = unit(np.array([R[2, 1] - R[1, 2], R[0, 2] - R[2, 0], R[1, 0] - R[0, 1]]))
    rise = float(t @ ax)
    tp = t - rise * ax                                   # eksene dik öteleme
    # eksen noktası c:  (I − R) c = tp   (eksene dik düzlemde)
    A = np.eye(3) - R
    c, *_ = np.linalg.lstsq(A, tp, rcond=None)
    c = c - (c @ ax) * ax
    return ax, ang, rise, c


def twofold(R, t):
    """180°'ye yakın bir dönmenin ekseni ve eksen üzerinde bir nokta. Bu açıda screw()'nun kullandığı ters bakışımlı
    kısım sıfıra gider; eksen, dönmenin bakışımlı kısmının en büyük özdeğerli özvektöründen alınır."""
    _w, V = np.linalg.eigh(0.5 * (R + R.T))
    n = V[:, 2]
    tp = t - (t @ n) * n
    c, *_ = np.linalg.lstsq(np.eye(3) - R, tp, rcond=None)
    return n, c - (c @ n) * n, float(t @ n)


def pca_frame(P):
    """Satırları (x: en uzun, y: ikinci, z: en kısa eksen) olan öz dönme."""
    Q = P - P.mean(0)
    _w, V = np.linalg.eigh(Q.T @ Q)
    ex, ey = V[:, 2], V[:, 1]
    ez = np.cross(ex, ey)
    return np.array([ex, ey, ez])


def flip(R, axis):
    """Çerçeveyi verilen eksen etrafında 180° çevir (öz dönme kalır)."""
    S = {"x": np.diag([1.0, -1.0, -1.0]), "y": np.diag([-1.0, 1.0, -1.0]), "z": np.diag([-1.0, -1.0, 1.0])}[axis]
    return S @ R


def rot_y(deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])


def rot_x(deg):
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])


def surface_fields(V, r_n):
    """Nokta başına dış normal ve açıklık: r_n içindeki komşuların merkezinden noktaya giden yön ve boyu (Å)."""
    n = len(V)
    nrm, off = np.zeros((n, 3)), np.zeros(n)
    for i in range(0, n, 400):
        d = V[None, :, :] - V[i:i + 400, None, :]
        m = np.linalg.norm(d, axis=2) < r_n
        cen = (d * m[:, :, None]).sum(1) / np.maximum(1, m.sum(1))[:, None]
        nrm[i:i + 400] = -cen
    off = np.linalg.norm(nrm, axis=1)
    return nrm / np.maximum(1e-9, off)[:, None], off


def nelder_mead(f, x0, step, iters=400):
    """Küçük, bağımsız Nelder–Mead (scipy gerekmesin diye)."""
    n = len(x0)
    S = [np.array(x0, float)] + [np.array(x0, float) + step * np.eye(n)[i] for i in range(n)]
    F = [f(s) for s in S]
    for _ in range(iters):
        o = np.argsort(F)
        S, F = [S[i] for i in o], [F[i] for i in o]
        c = np.mean(S[:-1], axis=0)
        xr = c + (c - S[-1])
        fr = f(xr)
        if fr < F[0]:
            xe = c + 2.0 * (c - S[-1])
            fe = f(xe)
            S[-1], F[-1] = (xe, fe) if fe < fr else (xr, fr)
        elif fr < F[-2]:
            S[-1], F[-1] = xr, fr
        else:
            xc = c + 0.5 * (S[-1] - c)
            fc = f(xc)
            if fc < F[-1]:
                S[-1], F[-1] = xc, fc
            else:
                S = [S[0]] + [S[0] + 0.5 * (s - S[0]) for s in S[1:]]
                F = [F[0]] + [f(s) for s in S[1:]]
    o = int(np.argmin(F))
    return S[o], F[o]


# ------------------------------------------------------------------ kat kaydı
def r2(v):
    return [int(round(float(c) * 100.0)) for c in v]


def record(pieces, R, c0, kind="protein", ligands=(), r_blob=12.0, classes=None):
    """pieces: zincir parçaları, her biri kalıntı listesi. Görünüm çerçevesine çevir, hacim öğelerini kur.
    classes: parça başına (tür, omurga harfi, yan zincir/baz harfi); verilmezse hepsi (kind, "b", "s")."""
    def tf(p):
        return (np.asarray(p) - c0) @ R.T

    classes = list(classes) if classes else [(kind, "b", "s")] * len(pieces)
    assert len(classes) == len(pieces)
    blobs, parts, counts, atoms_el, atoms_xyz, trace, trace_part = [], [], [], [], [], [], []
    for piece, (knd, l_bb, l_side) in zip(pieces, classes):
        na = knd in ("dna", "rna")
        bb_names = (RNA_BACKBONE if knd == "rna" else NA_BACKBONE) if na else BACKBONE
        seg, last = [], None
        for r in piece:
            for part, sel in ((l_bb, [a for a in r["atoms"] if a[0] in bb_names]),
                              (l_side, [a for a in r["atoms"] if a[0] not in bb_names])):
                if not sel:
                    continue
                blobs.append(tf(np.mean([p for (_n, _e, p) in sel], axis=0)))
                parts.append(part)
                counts.append(len(sel))
                for (_n, e, p) in sel:
                    atoms_el.append(e)
                    atoms_xyz.append(tf(p))
            if na:
                key = [p for (n, _e, p) in r["atoms"] if n in ("P", "C4'")]
            else:
                key = [p for (n, _e, p) in r["atoms"] if n == "CA"]
            if not key:
                continue
            if seg and last is not None and r["seq"] - last != 1:
                trace.append(seg)
                trace_part.append(l_bb)
                seg = []
            seg += [tf(p) for p in key]
            last = r["seq"]
        if seg:
            trace.append(seg)
            trace_part.append(l_bb)
    B = np.array(blobs)
    nrm, off = surface_fields(B, r_blob)
    A = np.array(atoms_xyz)
    lo, hi = A.min(0), A.max(0)
    assert all(len(e) == 1 for e in atoms_el), sorted({e for e in atoms_el if len(e) != 1})
    assert all(len(c) == 1 for c in parts + trace_part)
    lig = []
    for name, as_el, at in ligands:
        lig.append({"name": name, "el": [as_el or e for (_n, e, _p) in at], "xyz": [c for (_n, _e, p) in at for c in r2(tf(p))]})
    return {
        "kind": kind,
        "ext": [round(float(c), 2) for c in (hi - lo)],
        "mid": [round(float(c), 2) for c in (0.5 * (hi + lo))],
        "trace": [[c for p in seg for c in r2(p)] for seg in trace],
        "trace_part": "".join(trace_part),
        "blobs": {"xyz": [c for p in B for c in r2(p)], "n": counts, "part": "".join(parts),
                  "nrm": [int(round(float(c) * 9.0)) for v in nrm for c in v],
                  "off": [int(round(float(c) * 10.0)) for c in off]},
        "atoms": {"el": "".join(atoms_el), "xyz": [c for p in A for c in r2(p)]},
        "lig": lig,
    }


def centre_of(pieces):
    P = np.array([p for piece in pieces for r in piece for (_n, _e, p) in r["atoms"]])
    return P, 0.5 * (P.max(0) + P.min(0))


def finish(pieces, R, **kw):
    """Görünüm çerçevesindeki kutunun ortası başlangıç olsun."""
    P, _c = centre_of(pieces)
    V = P @ R.T
    mid = 0.5 * (V.max(0) + V.min(0))
    return record(pieces, R, mid @ R, **kw)              # R ortonormal: mid = c0 @ R.T  →  c0 = mid @ R


# ------------------------------------------------------------------ öğeler
def actin():
    res = polymer("3HBT", "A")

    def sd(q):                                           # alt alanlar (Kabsch ve ark. 1990)
        if q <= 32 or 70 <= q <= 144 or q >= 338:
            return 1
        if q <= 69:
            return 2
        if q <= 180 or 270 <= q <= 337:
            return 3
        return 4

    cen = {k: np.mean([p for r in res if sd(r["seq"]) == k for (_n, _e, p) in r["atoms"]], axis=0) for k in (1, 2, 3, 4)}
    ey = unit((cen[2] + cen[4]) / 2 - (cen[1] + cen[3]) / 2)                  # sivri uç yukarı
    ex = (cen[1] + cen[2]) / 2 - (cen[3] + cen[4]) / 2                        # küçük (dış) alan sağda
    ex = unit(ex - (ex @ ey) * ey)
    R = np.array([ex, ey, np.cross(ex, ey)])
    atp, cat = hetero("3HBT", "A", "ATP", 1380), hetero("3HBT", "A", "CA", 1401)
    f = finish([res], R, ligands=[("ATP", None, atp), ("Mg", "Mg", cat)])
    P, c0 = centre_of([res])
    V = (P - P.mean(0)) @ R.T
    cleft = np.mean([p for (_n, _e, p) in atp], axis=0)
    d_sd = {k: float(np.linalg.norm(cen[k] - cleft)) for k in cen}
    f["measured"] = {"residues": len(res), "ext_A": f["ext"], "subdomains": 4,
                     "subdomain_xy": {str(k): [round(float(c), 1) for c in ((cen[k] - P.mean(0)) @ R.T)[:2]] for k in cen},
                     "atp_to_subdomain_A": {str(k): round(v, 1) for k, v in d_sd.items()},
                     "atp_atoms": len(atp), "note": "kristalde ATP'nin yanındaki katyon Ca2+; hücrede Mg2+ — Mg olarak çizilir"}
    return f


def atom_of(r, name):
    return [p for (n, _e, p) in r["atoms"] if n == name][0]


def frame_from(ey, ex_hint):
    """ey korunur, ex_hint ona dikleştirilir; satırları (x, y, z) olan öz dönme."""
    ey = unit(np.asarray(ey, float))
    ex = unit(ex_hint - (ex_hint @ ey) * ey)
    return np.array([ex, ey, np.cross(ex, ey)])


def all_atoms(res):
    return np.array([p for r in res for (_n, _e, p) in r["atoms"]])


def helix_params(res, w=4):
    """Zincir boyunca yerel sarmal: ardışık (w+1) Cα'lık pencereyi bir kalıntı kaydıran katı dönüşümün vidası.
    Döner: [(dönüş°, adım Å)] — kalıntı başına."""
    ca = {r["seq"]: atom_of(r, "CA") for r in res if any(n == "CA" for (n, _e, _p) in r["atoms"])}
    out = []
    for q in sorted(ca):
        if all(q + j in ca for j in range(w + 2)):
            A = np.array([ca[q + j] for j in range(w + 1)])
            B = np.array([ca[q + 1 + j] for j in range(w + 1)])
            Rm, t = kabsch(A, B)
            _ax, ang, rise, _c = screw(Rm, t)
            out.append((ang, abs(rise)))
    return out


def base_pairs(s1, s2):
    """İki zincirin Watson–Crick çiftleri. s2 ters sırayla s1'e eşlenir; uçlardaki çıkıntılar için ±3 kayma denenir ve
    C1'–C1' uzaklığının ortancası 10.5 Å'a en yakın olan seçilir. Uzaklığı 9.4–11.6 Å dışında kalan çiftler sayılmaz.
    Döner: [(seq1, seq2, uzaklık Å, orta nokta, düzlem normali)] — normal, iki bazın atomlarına oturtulan düzleminki."""
    a, b = list(s1), list(reversed(s2))
    best = None
    for off in range(-3, 4):
        prs = [(a[k], b[k + off]) for k in range(len(a)) if 0 <= k + off < len(b)]
        d = [float(np.linalg.norm(atom_of(x, "C1'") - atom_of(y, "C1'"))) for x, y in prs]
        score = (abs(float(np.median(d)) - 10.5), -len(prs))
        if best is None or score < best[0]:
            best = (score, prs, d)
    out = []
    for (x, y), d in zip(best[1], best[2]):
        if not 9.4 < d < 11.6:
            continue
        B = np.array([p for r in (x, y) for (n, _e, p) in r["atoms"] if n not in NA_BACKBONE])
        _u, _s, Vt = np.linalg.svd(B - B.mean(0))
        out.append((x["seq"], y["seq"], d, 0.5 * (atom_of(x, "C1'") + atom_of(y, "C1'")), Vt[2]))
    return out


def bend_deg(bp, n=3):
    """DNA'nın iki ucu arasındaki açı: ilk ve son n baz çiftinin düzlem normallerinin ortalamaları arasında."""
    d = unit(bp[-1][3] - bp[0][3])
    def mean_normal(part):
        return unit(np.sum([q[4] if q[4] @ d > 0 else -q[4] for q in part], axis=0))
    step = [unit(bp[k + 1][3] - bp[k][3]) for k in range(len(bp) - 1)]
    def orient(part, ref):
        return unit(np.sum([q[4] if q[4] @ ref > 0 else -q[4] for q in part], axis=0))
    n0 = orient(bp[:n], unit(np.sum(step[:n], axis=0)))
    n1 = orient(bp[-n:], unit(np.sum(step[-n:], axis=0)))
    return math.degrees(math.acos(max(-1.0, min(1.0, float(n0 @ n1)))))


HISTONE_PART = (("H3", "a"), ("H4", "c"), ("H2A", "e"), ("H2B", "g"))
FOSJUN_TURN = 58.0                                       # ° — görünüm: DNA ekseni yataydan bu kadar izleyiciye döner; iki kol DNA'nın iki yanında görünür
TBP_TURN = 38.0                                          # ° — aynı dönme TBP için: eyerin DNA'ya oturuşu görünür


def histone_octamer():
    """3AFA'nın sekiz histon zinciri, DNA'sız. Görünüm: DNA'nın sardığı eksen izleyiciye, ikili eksen (dyad) yukarı."""
    names = entity_names("3AFA")
    chains = sorted(c for c, d in names.items() if "istone" in d)
    kind = {c: next(t for t in HISTONE_PART if t[0] in names[c].upper().replace("HISTONE ", "")) for c in chains}
    pieces = [polymer("3AFA", c) for c in chains]
    P, _c = centre_of(pieces)
    dna_chains = sorted(c for c, d in names.items() if "DNA" in d.upper() and c not in chains)
    # ikili eksen: her zincirin kendi türünden eşine çakıştırılması (iki yönde): 180°'lik dönmenin ekseni
    X, Y, sym = [], [], {}
    for t, _l in HISTONE_PART:
        a, b = [c for c in chains if kind[c][0] == t]
        ca_a = {r["seq"]: atom_of(r, "CA") for r in polymer("3AFA", a)}
        ca_b = {r["seq"]: atom_of(r, "CA") for r in polymer("3AFA", b)}
        common = sorted(set(ca_a) & set(ca_b))
        A, B = np.array([ca_a[q] for q in common]), np.array([ca_b[q] for q in common])
        X += [A, B]
        Y += [B, A]
        Rm, tr = kabsch(A, B)
        _ax, ang, _rise, _c0 = screw(Rm, tr)
        sym[t] = {"chains": [a, b], "residues": [len(ca_a), len(ca_b)], "rotation_deg": round(ang, 1)}
    Rm, tr = kabsch(np.vstack(X), np.vstack(Y))
    ang = math.degrees(math.acos(max(-1.0, min(1.0, (np.trace(Rm) - 1.0) / 2.0))))
    dyad, c0, rise = twofold(Rm, tr)
    # DNA: sardığı eksen (P atomlarının en dar yayılımı) ve ortası (dyad'ın DNA'yı kestiği yer)
    dna = [a for a in atoms_of("3AFA") if a["chain"] in dna_chains and a["name"] == "P"]
    dp = np.array([a["p"] for a in dna])
    Q = dp - dp.mean(0)
    _w, V = np.linalg.eigh(Q.T @ Q)
    seqs = sorted({a["seq"] for a in dna if a["chain"] == dna_chains[0]})
    mid_seq = seqs[len(seqs) // 2]
    mid = np.mean([a["p"] for a in dna if a["chain"] == dna_chains[0] and abs(a["seq"] - mid_seq) <= 3], axis=0)
    if (mid - P.mean(0)) @ dyad < 0:
        dyad = -dyad
    ez = unit(V[:, 0] - (V[:, 0] @ dyad) * dyad)
    R = np.array([np.cross(dyad, ez), dyad, ez])         # dyad yukarı: DNA'nın ortası üstte, uçları üst yanlardan çıkar
    f = finish(pieces, R, classes=[("protein", kind[c][1], kind[c][1]) for c in chains])
    f["measured"] = {"chains": len(chains), "types": {t: sym[t]["chains"] for t in sym}, "residues": sum(len(p) for p in pieces),
                     "ext_A": f["ext"], "symmetry": sym, "twofold_deg": round(ang, 1), "twofold_rise_A": round(abs(rise), 2),
                     "dyad_to_dna_axis_deg": round(math.degrees(math.acos(min(1.0, abs(float(V[:, 0] @ dyad))))), 1),
                     "dyad_to_dna_centre_A": round(float(np.linalg.norm((mid - c0) - ((mid - c0) @ dyad) * dyad)), 1),
                     "dna_chains_left_out": dna_chains}
    return f


def ubiquitin():
    res = polymer("1UBQ", "A")
    P, _c = centre_of([res])
    body = np.mean([p for r in res if r["seq"] <= 72 for (_n, _e, p) in r["atoms"]], axis=0)
    tail = atom_of(res[-1], "CA") - body                 # C ucu (Gly75–Gly76): hedef proteinin lizinine bağlanan uç
    R = frame_from(-tail, pca_frame(P)[0])               # kuyruk aşağı: halkada içe, R1'deki Gly–Gly'ye doğru
    hel = np.mean([p for r in res if 23 <= r["seq"] <= 34 for (_n, _e, p) in r["atoms"]], axis=0) - P.mean(0)
    if (R @ hel)[2] < 0:                                 # sarmal öne gelsin
        R = flip(R, "y")
    f = finish([res], R)
    sheet = [r for r in cif_loop(cif_path("1UBQ"), "_struct_sheet_range")]
    hp = helix_params([r for r in res if 23 <= r["seq"] <= 34])
    f["measured"] = {"residues": len(res), "ext_A": f["ext"], "c_terminus": [r["name"] for r in res[-2:]],
                     "lysines": [r["seq"] for r in res if r["name"] == "LYS"],
                     "tail_reach_A": round(float(np.linalg.norm(tail)), 1), "strands": len(sheet),
                     "helix_turn_deg": round(float(np.median([h[0] for h in hp])), 1),
                     "helix_rise_A": round(float(np.median([h[1] for h in hp])), 2)}
    return f


def fos_jun():
    """1FOS: c-Fos (E) ve c-Jun (F) lösin fermuarı ve tuttukları DNA. Görünüm: DNA ekseni yatay, fermuar yukarı."""
    fos, jun = polymer("1FOS", "E"), polymer("1FOS", "F")
    names = entity_names("1FOS")
    dna_ch = sorted(c for c, d in names.items() if d.upper().startswith("DNA"))
    strands = [polymer("1FOS", c) for c in dna_ch]
    PA = all_atoms(fos + jun)                            # asimetrik birimde iki kopya var: bu iki zincirin tuttuğu çift
    near = [int(sum(float(np.linalg.norm(PA - p, axis=1).min()) < 4.0 for p in all_atoms(st))) for st in strands]
    order = sorted(range(len(strands)), key=lambda i: -near[i])[:2]
    d1, d2 = (strands[i] for i in sorted(order))
    dp = np.array([atom_of(r, "P") for r in d1 + d2 if any(n == "P" for (n, _e, _p) in r["atoms"])])
    axis = pca_frame(dp)[0]
    tip = np.mean([atom_of(r, "CA") for r in fos[-12:] + jun[-12:]], axis=0)     # fermuarın C ucu
    R = frame_from(tip - dp.mean(0), axis)
    R = rot_y(FOSJUN_TURN) @ R                           # fermuarın ekseni çevresinde çevir: iki kol ayrı görünsün
    f = finish([fos, jun, d1, d2], R, r_blob=10.0,
               classes=[("protein", "a", "a"), ("protein", "c", "c"), ("dna", "P", "N"), ("dna", "P", "N")])
    hp = {"fos": helix_params(fos), "jun": helix_params(jun)}
    bp = base_pairs(d1, d2)
    # büyük olukta bazlara değen kalıntılar (4 Å içinde): DNA'yı "okuyan" bazik bölge
    base_at = np.array([p for r in d1 + d2 for (n, _e, p) in r["atoms"] if n not in NA_BACKBONE])
    touch = {}
    for nm, ch in (("fos", fos), ("jun", jun)):
        touch[nm] = sorted(r["seq"] for r in ch if min(float(np.linalg.norm(base_at - p, axis=1).min()) for (_n, _e, p) in r["atoms"]) < 4.0)
    # iki sarmalın eksenleri arasındaki uzaklık (fermuar bölgesi: son 25 kalıntı)
    def axis_pts(ch):
        ca = [atom_of(r, "CA") for r in ch[-28:]]
        return np.array([np.mean(ca[i:i + 4], axis=0) for i in range(len(ca) - 3)])
    A, B = axis_pts(fos), axis_pts(jun)
    gap = float(np.median(np.linalg.norm(A[:, None] - B[None], axis=2).min(1)))
    f["measured"] = {"fos_residues": [fos[0]["seq"], fos[-1]["seq"], len(fos)], "jun_residues": [jun[0]["seq"], jun[-1]["seq"], len(jun)],
                     "dna_chains": [dna_ch[i] for i in sorted(order)], "dna_atoms_within_4A": dict(zip(dna_ch, near)),
                     "base_pairs": len(bp),
                     "nucleotides": [len(d1), len(d2)], "c1_c1_A": round(float(np.median([b[2] for b in bp])), 2),
                     "dna_bend_deg": round(bend_deg(bp), 0),
                     "helix_turn_deg": {k: round(float(np.median([h[0] for h in v])), 1) for k, v in hp.items()},
                     "helix_rise_A": {k: round(float(np.median([h[1] for h in v])), 2) for k, v in hp.items()},
                     "helix_windows": {k: len(v) for k, v in hp.items()},
                     "zipper_axis_distance_A": round(gap, 1), "base_contacts": touch, "ext_A": f["ext"]}
    return f


def tbp():
    """1CDW: TATA bağlayan protein DNA'nın üzerinde. Görünüm: DNA yatay, eyer üstte; yandan."""
    prot = polymer("1CDW", "A")
    d1, d2 = polymer("1CDW", "B"), polymer("1CDW", "C")
    dp = np.array([atom_of(r, "P") for r in d1 + d2 if any(n == "P" for (n, _e, _p) in r["atoms"])])
    axis = pca_frame(dp)[0]
    R = rot_y(TBP_TURN) @ frame_from(all_atoms(prot).mean(0) - dp.mean(0), axis)
    f = finish([prot, d1, d2], R, r_blob=10.0, classes=[("protein", "b", "s"), ("dna", "P", "N"), ("dna", "P", "N")])
    bp = base_pairs(d1, d2)
    bend = bend_deg(bp)
    sheet = [r for r in cif_loop(cif_path("1CDW"), "_struct_sheet_range") if r.get("beg_auth_asym_id") == "A"]
    base_at = np.array([p for r in d1 + d2 for (n, _e, p) in r["atoms"] if n not in NA_BACKBONE])
    near = sorted(r["seq"] for r in prot if min(float(np.linalg.norm(base_at - p, axis=1).min()) for (_n, _e, p) in r["atoms"]) < 4.0)
    f["measured"] = {"residues": [prot[0]["seq"], prot[-1]["seq"], len(prot)], "base_pairs": len(bp),
                     "nucleotides": [len(d1), len(d2)], "c1_c1_A": round(float(np.median([b[2] for b in bp])), 2),
                     "dna_bend_deg": round(bend, 0), "strands": len(sheet), "sheets": len({r["sheet_id"] for r in sheet}),
                     "residues_on_bases": len(near), "ext_A": f["ext"]}
    return f


def pcna():
    """1AXC: PCNA trimeri (A, C, E). Görünüm: halkanın ekseni izleyiciye; öne bakan yüz, peptitlerin bağlandığı yüz."""
    chains = ("A", "C", "E")
    pieces = [polymer("1AXC", c) for c in chains]
    ca = [{r["seq"]: atom_of(r, "CA") for r in p} for p in pieces]
    common = sorted(set(ca[0]) & set(ca[1]) & set(ca[2]))
    Rm, t = kabsch(np.array([ca[0][q] for q in common]), np.array([ca[1][q] for q in common]))
    ax, ang, rise, c0 = screw(Rm, t)                     # A→C: üç katlı eksen
    P, _c = centre_of(pieces)
    pep = np.array([a["p"] for a in atoms_of("1AXC") if a["chain"] in ("B", "D", "F") and not a["het"]])
    if (pep.mean(0) - P.mean(0)) @ ax < 0:
        ax = -ax
    cA = all_atoms(pieces[0]).mean(0) - P.mean(0)
    ey = unit(cA - (cA @ ax) * ax)                       # A alt birimi üstte
    R = np.array([np.cross(ey, ax), ey, ax])
    f = finish(pieces, R, classes=[("protein", l, l) for l in "ace"])
    CA = np.array([p for d in ca for p in d.values()])
    rad = np.linalg.norm((CA - P.mean(0)) - np.outer((CA - P.mean(0)) @ ax, ax), axis=1)
    f["measured"] = {"chains": 3, "residues": [len(p) for p in pieces], "threefold_deg": round(ang, 1),
                     "threefold_rise_A": round(abs(rise), 2), "hole_diameter_A": round(2.0 * float(rad.min()), 1),
                     "outer_diameter_A": round(2.0 * float(rad.max()), 1), "ext_A": f["ext"],
                     "peptides_left_out": ["B", "D", "F"]}
    return f


def trna():
    """1EHZ: maya fenilalanin tRNA'sı. Görünüm: L düzlemi izleyiciye dik değil, karşıdan; antikodon altta, alıcı uç sağ üstte."""
    res = polymer("1EHZ", "A", na_het=True)
    by = {r["seq"]: r for r in res}
    Pn = np.array([atom_of(r, "P") for r in res if any(n == "P" for (n, _e, _p) in r["atoms"])])
    ez = pca_frame(Pn)[2]
    cen = lambda qs: np.mean([p for q in qs for (_n, _e, p) in by[q]["atoms"]], axis=0)
    anti, elbow, acc = cen((34, 35, 36)), cen((19, 56)), cen((76,))
    ey = elbow - anti
    ey = unit(ey - (ey @ ez) * ez)
    if (acc - elbow) @ np.cross(ey, ez) < 0:             # alıcı kol sağa uzansın
        ez = -ez
    R = np.array([np.cross(ey, ez), ey, ez])
    f = finish([res], R, kind="rna", r_blob=10.0, classes=[("rna", "Q", "R")])
    std = {"A", "C", "G", "U"}
    v1, v2 = unit(anti - elbow), unit(acc - elbow)
    f["measured"] = {"nucleotides": len(res), "modified": sum(1 for r in res if r["name"] not in std),
                     "modified_names": sorted({r["name"] for r in res if r["name"] not in std}),
                     "anticodon": [by[q]["name"] for q in (34, 35, 36)], "acceptor_end": [by[q]["name"] for q in (74, 75, 76)],
                     "anticodon_to_acceptor_A": round(float(np.linalg.norm(anti - acc)), 1),
                     "arm_angle_deg": round(math.degrees(math.acos(float(v1 @ v2))), 0),
                     "thickness_A": f["ext"][2], "ext_A": f["ext"]}
    return f


def ran_importin():
    """1IBR: Ran·GppNHp (A) ve importin-β'nın 1–462 parçası (B). Görünüm: Ran önde, importinin kavisi çevresinde."""
    ran, imp = polymer("1IBR", "A"), polymer("1IBR", "B")
    P, _c = centre_of([ran, imp])
    R = pca_frame(P)
    if (R @ (all_atoms(ran).mean(0) - P.mean(0)))[2] < 0:
        R = flip(R, "x")
    gnp, mg = het_any("1IBR", "A", "GNP"), het_any("1IBR", "A", "MG")
    f = finish([ran, imp], R, classes=[("protein", "a", "a"), ("protein", "c", "c")],
               ligands=[("GTP", None, gnp), ("Mg", None, mg)])
    RA = all_atoms(ran)
    touch = sorted(r["seq"] for r in imp if min(float(np.linalg.norm(RA - p, axis=1).min()) for (_n, _e, p) in r["atoms"]) < 4.0)
    hel = [h for h in cif_loop(cif_path("1IBR"), "_struct_conf") if h.get("beg_auth_asym_id") == "B"]
    f["measured"] = {"ran_residues": [ran[0]["seq"], ran[-1]["seq"], len(ran)], "importin_residues": [imp[0]["seq"], imp[-1]["seq"], len(imp)],
                     "nucleotide": "GppNHp (GTP benzeri)", "nucleotide_atoms": len(gnp), "mg": len(mg),
                     "importin_residues_touching_ran": len(touch), "importin_helices": len(hel), "ext_A": f["ext"]}
    return f


# ------------------------------------------------------------------ DNA: kalıptan ideal B sarmalı
DNA_PAIR = 7                                             # 1BNA'da omurga kalıbı alınan baz çifti (T7·A18)
DNA_BASE_SRC = {"A": 6, "C": 9, "G": 4, "T": 7}          # baz kalıpları (1BNA A zinciri)
COMPLEMENT = {"A": "T", "T": "A", "G": "C", "C": "G"}
_DNA_UNIT = {}                                           # dna() doldurur; main() JSON'a yazar


def dna():
    """İdeal B-DNA. 1BNA'nın sarmal ekseni bulunur; bir baz çiftinin (T7·A18) şeker-fosfat omurgası
    silindirik koordinatlarda kalıp alınır ve OWL_SPEC §8'deki adımla (3.38 Å, 34.3°) dizilir.
    Bazlar, kendi türlerinin 1BNA'daki örneğinden glikozit bağı çevresindeki üç atom çakıştırılarak takılır."""
    A = {r["seq"]: r for r in polymer("1BNA", "A")}
    B = {r["seq"]: r for r in polymer("1BNA", "B")}
    pairs = [(i, 25 - i) for i in range(3, 11)]          # uçlar dışında sekiz baz çifti

    def atom(r, name):
        return [p for (n, _e, p) in r["atoms"] if n == name][0]

    Pp = np.array([atom(A[i], "P") for i, _j in pairs] + [atom(B[j], "P") for _i, j in pairs])
    C1 = np.array([atom(A[i], "C1'") for i, _j in pairs] + [atom(B[j], "C1'") for _i, j in pairs])
    d0 = pca_frame(np.vstack([Pp, C1]))[0]
    u0 = unit(np.cross(d0, [1.0, 0.3, 0.2]))
    v0 = np.cross(d0, u0)
    g0 = np.vstack([Pp, C1]).mean(0)

    def axis_of(x):
        d = unit(d0 + x[0] * u0 + x[1] * v0)
        u = unit(u0 - (u0 @ d) * d)
        return d, u, np.cross(d, u), g0 + x[2] * u + x[3] * np.cross(d, u)

    def cost(x):                                         # P'ler ve C1'ler eksenden eşit uzaklıkta olsun
        d, u, v, c = axis_of(x)
        return sum(float(np.var(np.hypot((G - c) @ u, (G - c) @ v))) for G in (Pp, C1))

    x, fx = nelder_mead(cost, [0.0, 0.0, 0.0, 0.0], 0.3, iters=600)
    d, u, v, c = axis_of(x)
    if (atom(A[10], "C1'") - atom(A[3], "C1'")) @ d < 0:  # eksen, A zincirinin 5'→3' yönünde
        d, v = -d, -v

    def cyl(p):
        q = p - c
        return math.hypot(q @ u, q @ v), math.atan2(q @ v, q @ u), float(q @ d)

    tw = math.radians(DNA_TWIST)

    def place(cy, k):
        rho, phi, z = cy
        return np.array([rho * math.cos(phi + k * tw), rho * math.sin(phi + k * tw), z + k * DNA_RISE])

    i0, j0 = DNA_PAIR, 25 - DNA_PAIR
    sugar = [[(n, e, cyl(p)) for (n, e, p) in r["atoms"] if n in NA_BACKBONE] for r in (A[i0], B[j0])]

    def triad(r):
        names = ("C1'", "N9", "C4") if any(n == "N9" for (n, _e, _p) in r["atoms"]) else ("C1'", "N1", "C2")
        return np.array([atom(r, n) for n in names])

    tri_cyl = [[cyl(p) for p in triad(r)] for r in (A[i0], B[j0])]

    # tur için kalıp (owl_r2: halkayı dolanan DNA): k = 0'daki bir baz çifti, sarmal çerçevesinde
    # (z: eksen, zincir 1'in 5'→3' yönü; başlangıç iki C1' atomunun ortalama yüksekliği)
    z0 = 0.5 * sum(cy[2] for s_ in (0, 1) for (n, _e, cy) in sugar[s_] if n == "C1'")

    def unit_atoms(at):
        return {"names": [n for (n, _e, _p) in at], "el": "".join(e for (_n, e, _p) in at),
                "xyz": [c for (_n, _e, p) in at for c in r2(np.asarray(p) - np.array([0.0, 0.0, z0]))]}

    _DNA_UNIT.clear()
    _DNA_UNIT.update(
        note="Tek baz çifti kalıbı (sarmal çerçevesi: z eksen, Å×100). strand: iki zincirin şeker-fosfat omurgası; "
             "base[X][s]: X bazının s zincirindeki yeri. Zincir 1 artan baz çifti numarasıyla 5'→3' gider, zincir 2 tersine.",
        rise_A=DNA_RISE, twist_deg=DNA_TWIST, template="1BNA T7·A18", sequence=DNA_SEQ,
        strand=[unit_atoms([(n, e, place(cy, 0)) for (n, e, cy) in sugar[s_]]) for s_ in (0, 1)], base={})
    for base in "ACGT":
        src = A[DNA_BASE_SRC[base]]
        pair = []
        for s_ in (0, 1):
            Rm, t = kabsch(triad(src), np.array([place(cy, 0) for cy in tri_cyl[s_]]))
            pair.append(unit_atoms([(n, e, Rm @ p + t) for (n, e, p) in src["atoms"] if n not in NA_BACKBONE]))
        _DNA_UNIT["base"][base] = pair

    chain1, chain2, wc = [], [], []
    for k, b in enumerate(DNA_SEQ):
        pair = []
        for s, base in ((0, b), (1, COMPLEMENT[b])):
            src = A[DNA_BASE_SRC[base]]
            target = np.array([place(cy, k) for cy in tri_cyl[s]])
            Rm, t = kabsch(triad(src), target)
            atoms = [(n, e, place(cy, k)) for (n, e, cy) in sugar[s]]
            atoms += [(n, e, Rm @ p + t) for (n, e, p) in src["atoms"] if n not in NA_BACKBONE]
            pair.append({"seq": k + 1, "name": "D" + base, "atoms": atoms})
        chain1.append(pair[0])
        chain2.append(pair[1])
        pur, pyr = (pair[0], pair[1]) if b in "AG" else (pair[1], pair[0])
        wc.append(float(np.linalg.norm(atom(pur, "N1") - atom(pyr, "N3"))))       # Watson–Crick'in orta hidrojen bağı
    link = []
    for k in range(len(DNA_SEQ) - 1):
        link.append(float(np.linalg.norm(atom(chain1[k], "O3'") - atom(chain1[k + 1], "P"))))
        link.append(float(np.linalg.norm(atom(chain2[k + 1], "O3'") - atom(chain2[k], "P"))))
    chain2 = [dict(r, seq=len(DNA_SEQ) + 1 - r["seq"]) for r in reversed(chain2)]    # 5'→3'
    P1 = np.array([atom(r, "P") for r in chain1])
    P2 = np.array([atom(r, "P") for r in chain2])
    PP = np.vstack([P1, P2])
    rad = float(np.mean(np.hypot(PP[:, 0], PP[:, 1])))
    allp = np.array([p for ch in (chain1, chain2) for r in ch for (_n, _e, p) in r["atoms"]])
    rmax = float(np.hypot(allp[:, 0], allp[:, 1]).max())
    Dm = np.linalg.norm(P1[:, None] - P2[None], axis=2)
    minor = float(np.median(np.sort(Dm, axis=1)[4:-4, 0]))                    # karşı zincirdeki en yakın P: küçük oluk
    # aynı yükseklikte iki omurga arasındaki açı: her zincirin P'lerinde açı = a + ω·z doğrusu, iki doğrunun farkı
    w = math.radians(DNA_TWIST) / DNA_RISE
    a1 = np.arctan2(P1[:, 1], P1[:, 0]) - w * P1[:, 2]
    a2 = np.arctan2(P2[:, 1], P2[:, 0]) - w * P2[:, 2]
    m1 = math.atan2(np.sin(a1).mean(), np.cos(a1).mean())
    m2 = math.atan2(np.sin(a2).mean(), np.cos(a2).mean())
    offs = math.degrees((m2 - m1) % (2 * math.pi))
    offs = min(offs, 360.0 - offs)
    _DNA_UNIT.update(p_radius_A=round(rad, 2), radius_max_A=round(rmax, 2))
    R = np.array([[0.0, 0.0, 1.0], [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]])         # sarmal ekseni x olsun
    f = finish([chain1, chain2], R, kind="dna", r_blob=10.0)
    pitch = 360.0 / DNA_TWIST * DNA_RISE
    f["measured"] = {
        "base_pairs": len(DNA_SEQ), "sequence": DNA_SEQ, "rise_A": DNA_RISE, "twist_deg": DNA_TWIST,
        "bp_per_turn": round(360.0 / DNA_TWIST, 2), "pitch_A": round(pitch, 2),
        "p_radius_A": round(rad, 2), "diameter_A": round(2.0 * rmax, 1), "ext_A": f["ext"],
        "backbone_offset_deg": round(offs, 1),
        "groove_axial_A": [round(pitch * offs / 360.0, 1), round(pitch * (1.0 - offs / 360.0), 1)],     # küçük, büyük
        "minor_groove_pp_A": round(minor, 1),
        "o3_p_link_A": [round(min(link), 2), round(max(link), 2)],
        "wc_n1_n3_A": [round(min(wc), 2), round(float(np.median(wc)), 2), round(max(wc), 2)],
        "backbone_template": "1BNA T7·A18", "axis_fit_var_A2": round(fx, 4),
    }
    return f


def atp_alone():
    """Serbest ATP: 3HBT'deki ATP'nin kendi çerçevesinde hâli (R2'de küçük, parlak yakıt molekülü)."""
    at = hetero("3HBT", "A", "ATP", 1380)
    P = np.array([p for (_n, _e, p) in at])
    R = pca_frame(P)
    V = (P - P.mean(0)) @ R.T
    mid = 0.5 * (V.max(0) + V.min(0))
    V = V - mid
    return {"kind": "small", "ext": [round(float(c), 2) for c in (V.max(0) - V.min(0))],
            "el": [e for (_n, e, _p) in at], "xyz": [c for p in V for c in r2(p)],
            "measured": {"atoms": len(at), "ext_A": [round(float(c), 2) for c in (V.max(0) - V.min(0))]}}


BUILD = [
    ("HIS", histone_octamer, "3AFA", "histon oktameri"),
    ("ACTIN", actin, "3HBT", "G-aktin + ATP"),
    ("PCNA", pcna, "1AXC", "PCNA kayan kıskacı"),
    ("RAN", ran_importin, "1IBR", "Ran·GTP + importin-β"),
    ("FOSJUN", fos_jun, "1FOS", "Fos–Jun lösin fermuarı + DNA"),
    ("TBP", tbp, "1CDW", "TATA bağlayan protein + DNA"),
    ("TRNA", trna, "1EHZ", "fenilalanin tRNA'sı"),
    ("UBQ", ubiquitin, "1UBQ", "ubikitin"),
    ("DNA", dna, "1BNA", "ideal B-DNA, 21 baz çifti"),
    ("ATP", atp_alone, "3HBT", "serbest ATP"),
]


def main():
    doc = {"note": "owl_fold_make.py üretir; görünüm çerçevesinde Å×100 tam sayılar. Kaynak kayıtları: owl_r2_pdb.json",
           "targets": {"dna_rise_A": DNA_RISE, "dna_twist_deg": DNA_TWIST, "helix_rise_A": HELIX_RISE,
                       "helix_turn_deg": HELIX_TURN},
           "order": [k for k, *_r in BUILD], "folds": {}}
    for key, fn, pid, name in BUILD:
        f = fn()
        f["name"], f["pdb"] = name, pid
        f["size_A"] = round(max(f["ext"][0], f["ext"][1]), 1)
        doc["folds"][key] = f
        nb = len(f["blobs"]["n"]) if "blobs" in f else 0
        na = len(f["atoms"]["el"]) if "atoms" in f else len(f["el"])
        print(f"{key:<7} {name:<34} {f['ext'][0]:6.1f} × {f['ext'][1]:5.1f} × {f['ext'][2]:5.1f} Å   "
              f"hacim öğesi {nb:4d}  atom {na:5d}  iz {[len(s) // 3 for s in f.get('trace', [])]}")
        for k, v in f["measured"].items():
            if k not in ("ext_A",):
                print(f"          {k}: {v}")
    doc["dna_unit"] = dict(_DNA_UNIT)
    u = doc["dna_unit"]
    print(f"dna_unit  kalıp {u['template']}: omurga atomu {[len(t['names']) for t in u['strand']]}, "
          f"baz atomu { {b: [len(t['names']) for t in u['base'][b]] for b in 'ACGT'} }, "
          f"P yarıçapı {u['p_radius_A']} Å, en dış atom {u['radius_max_A']} Å")
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, ensure_ascii=False, separators=(",", ":"))
    print(f"\n{os.path.basename(OUT)}: {os.path.getsize(OUT) / 1024:.0f} kB")


if __name__ == "__main__":
    sys.exit(main())
