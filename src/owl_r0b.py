# -*- coding: utf-8 -*-
"""
owl_r0b.py — R0 · KARBONUN BAĞLARI

Tez: merkezdeki karbon tek başına değil. Dört lobunun ucunda iki hidrojen, bir oksijen (–OH) ve bir
karbon durur; o karbondan sonra yapı sürer ve uzaklaştıkça küçülerek silikleşir.

Hangi molekül   β-D-glukoz (owl_molecules.json → GLC; ChEBI kaydı, RDKit geometrisi). Merkezdeki karbon
                glukozun C6'sıdır (–CH2OH): komşuları H, H, O6 ve C5. Yalnız C, H ve O içerir.
Yerleşim        C6'nın dört bağı owl_r0.dirs_true()'daki dört loba oturtulur (öz dönme, Kabsch):
                yukarı H · öne-aşağı H · sol-arka O6 · sağ-arka C5. C5'ten sonrası (halka) C6–C5 bağı
                etrafında döndürülebilir: üç basamaklı duruştan (gg, gt, tg) biri seçilir (ROTAMER).
Mercek          Çember = 0.170 nm (owl_r0, D_FILL) → S0 = R / 1.70 px/Å. İlk komşular (H, H, O6 ve hidrojeni,
                C5) bu ölçekte, owl_r0'ın zayıf perspektifiyle, üç boyutlu yerlerinde çizilir.
Uzaklaşma       C5'ten sonrası (halka ve kolları) iki adımda çizilir:
                1. Halka izleyiciye döndürülür: atomlar halka düzlemine yukarıdan, biraz yandan bakılarak dizilir
                   (z = t + i·b; t: C6'dan C5'e doğru, b: yana; Å; başlangıç C6; düzlemden yükseklik TILT oranında
                   yana kayar, böylece eksenel hidrojenler karbonların tam üstüne binmez).
                2. Düzlem, C6 merkezli ve açıları koruyan bir dönüşümle küçültülür: w = w∞ − c · z^(1−γ) / (γ−1).
                   Ölçek uzaklığın γ'ıncı kuvvetiyle düşer (c / |z|^γ; γ = POWER). γ = 2 ters çevirmedir; γ = 1
                   posterin logaritmik kuralı olurdu. Atomlar yuvarlak, halka halka kalır; uzaktaki küçük görünür ve
                   kaçış noktasına (w∞) doğru sıkışır. c, C5'in mercekteki ölçeğine ve yerine göre seçilir
                   (geçiş C5'te süreklidir; ölçek orada INV_K kadar küçülür).
Çizim           Atomlar R1'in diliyle (owl_r1.molecule_dots: bağ lobları, yalnız çiftler, H'nin 1s küresi),
                element renginde. Bağ lobları komşunun ekrandaki yerine çevrilir ve ekrandaki bağ boyuna uydurulur.
                Uzaklaştıkça noktalar seyrelir, biraz irileşir ve solar (odak dışı). Karbonun arkasındaki atomlar
                karbondan önce, önündekiler sonra çizilir.

Bilerek sapılan yerler
  1. Merkezdeki karbonun lobları bağ boyunun %86'sında biter (R1'deki kural); owl_r0'daki serbest atomun
     lobları daha uzundu. Komşu çekirdekler karbonun kendi küresinin (0.170 nm) içindedir: bağ boyları
     0.110 (C–H), 0.142 (C–O) ve 0.153 nm (C–C).
  2. Uzaklaşma bir kameranın perspektifi değildir. İlk komşular üç boyutlu yerlerinde durur; C5'ten sonrası
     halka düzlemine yatırılıp uzaklığa göre küçültülür (C5 bir menteşe gibi davranır). Bağ boyları ve açıları
     molekülün gerçek geometrisinden gelir; ekranda değişen, uzaklaştıkça küçülen ölçektir.
"""

import json
import math
import os
import random

import owl_core as oc

HERE = os.path.dirname(os.path.abspath(__file__))
MOL_FILE = os.path.join(HERE, "owl_molecules.json")
KEY = "GLC"
SEED = 1204

EDGE_A = 1.70                 # çemberin karşılığı (Å): karbonun van der Waals yarıçapı
CAM_FRONT = 5.0 * EDGE_A      # zayıf perspektif: owl_r0.D_CAM ile aynı kamera (5 disk yarıçapı)
POWER = 1.5                   # uzaklaşmanın üssü γ: ölçek ∝ uzaklık^(−γ)  (2 = ters çevirme, 1 = logaritmik kural)
INV_K = 0.9                   # dönüşümün C5'teki ölçeği: mercek ölçeğinin katı (1 = geçiş tam sürekli)
TILT = 0.70                   # halka düzleminden yükseklik (Å) ekranda bu oranda yana kayar: eksenel H karbonun tam üstüne binmez
SINK = 0.5                    # derinlik tonu: C6'dan uzaklaştıkça Å başına geriye gidiş (Å)
FAR_RHO = (2.2, 6.0)          # uzaklık ölçüsü u: C6'ya uzaklık (Å) bu aralıkta 0 → 1
BOND_REACH = 0.86             # karbonun lobu bağ boyunun bu kadarında biter (owl_r1.BOND_REACH ile aynı kural)
ROTAMER = "auto"              # "gg" | "gt" | "tg" | "auto" (gg ile gt'den, halkası izleyiciye yüzünü daha çok döneni)
AIM = (0.30, 1.50)            # bağ lobu ekrandaki bağa uydurulurken boy çarpanının sınırları
K_E = 1500.0                  # mercek ölçeğinde elektron başına nokta; küçülen atomda ölçeğin karesiyle azalır
K_FLOOR = 45.0                # en uzak atomlarda bile elektron başına en az bu kadar nokta (seçilebilsin)
THIN, BLUR, FADE = 0.20, 0.45, 0.70   # u = 1'de: noktaların bu kadarı atılır · nokta bu kadar irileşir · bu kadar solar
DOT_PX, DOT_K, DOT_MIN = 1.0, 0.55, 0.60   # nokta tabanı (owl_r0 ile aynı), ölçek üssü, en küçük taban (R1'in noktası)
GLINT = 1.5                   # çekirdekteki parlak nokta (px, ölçek 1)
GLOW = 0.26                   # atomun altındaki yumuşak ışık
DEPTH_A = 2.2                 # derinlik tonunun doyduğu uzaklık (Å)
WARM, BRIGHT = 0.55, (0.74, 1.08)

_C = {}


def _rot_axis(axis, deg):
    """Rodrigues: birim eksen etrafında dönme matrisi (3×3 tuple)."""
    x, y, z = axis
    c, s = math.cos(math.radians(deg)), math.sin(math.radians(deg))
    C = 1.0 - c
    return ((c + x * x * C, x * y * C - z * s, x * z * C + y * s),
            (y * x * C + z * s, c + y * y * C, y * z * C - x * s),
            (z * x * C - y * s, z * y * C + x * s, c + z * z * C))


def _mul(R, v):
    return (R[0][0] * v[0] + R[0][1] * v[1] + R[0][2] * v[2],
            R[1][0] * v[0] + R[1][1] * v[1] + R[1][2] * v[2],
            R[2][0] * v[0] + R[2][1] * v[1] + R[2][2] * v[2])


def _sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


def _dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


def _cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


def _unit(v):
    n = math.sqrt(_dot(v, v)) or 1.0
    return (v[0] / n, v[1] / n, v[2] / n)


def _dihedral(a, b, c, d):
    b0, b1, b2 = _sub(a, b), _unit(_sub(c, b)), _sub(d, c)
    v = _sub(b0, tuple(_dot(b0, b1) * t for t in b1))
    w = _sub(b2, tuple(_dot(b2, b1) * t for t in b1))
    return math.degrees(math.atan2(_dot(_cross(b1, v), w), _dot(v, w)))


def targets():
    """owl_r0.dirs_true() yönleri, R1'in görünüm çerçevesinde (x sağa, y yukarı, z izleyiciye):
    [yukarı, öne-aşağı, sol-arka, sağ-arka]."""
    import owl_r0 as r0
    return [(x, -y, z) for (x, y, z) in r0.dirs_true()]


def _kabsch(A, B):
    """A'nın satırlarını B'ye taşıyan öz dönme ve artık hata (dört birim vektör; numpy)."""
    import numpy as np
    A, B = np.array(A), np.array(B)
    H = A.T @ B
    U, _S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    err = float(np.sqrt((((R @ A.T).T - B) ** 2).sum(1).mean()))
    return tuple(tuple(float(v) for v in row) for row in R), err


def ends(mol):
    """Glukozun (ya da –CH2OH taşıyan bir molekülün) uç atomları: (C6, O6, HO6, [H6, H6], C5, O5) dizinleri."""
    atoms = mol["atoms"]
    nb = {i: [] for i in range(len(atoms))}
    for i, j, _o in mol["bonds"]:
        nb[i].append(j)
        nb[j].append(i)
    ring = set(mol["rings"][0]) if mol.get("rings") else set()
    el = [a["el"] for a in atoms]
    c6 = next(i for i in range(len(atoms)) if el[i] == "C" and i not in ring
              and sorted(el[j] for j in nb[i]) == ["C", "H", "H", "O"])
    o6 = next(j for j in nb[c6] if el[j] == "O")
    c5 = next(j for j in nb[c6] if el[j] == "C")
    hs = [j for j in nb[c6] if el[j] == "H"]
    ho6 = next(j for j in nb[o6] if el[j] == "H")
    o5 = sorted((j for j in nb[c5] if j != c6), key=lambda j: "ONCH".index(el[j]))[0]      # glukozda O5
    return c6, o6, ho6, hs, c5, o5


def model():
    """Glukoz, merkezdeki karbonun çerçevesinde (x sağa, y yukarı, z izleyiciye; Å; başlangıç = C6 çekirdeği).
    Döner: {"atoms": [{el, p, lobes, core, q, role, idx, head, nb}] (C6 hariç), "c5": C5'in yeri,
    "frame": halka düzleminin çerçevesi (t, b, n birim vektörleri; n izleyiciye bakan yüzün normali),
    "info": hizalama hatası, rotamer, burulma, bağ boyları}.
    head: mercek ölçeğinde, üç boyutlu yerinde çizilen ilk komşular (O6 ve hidrojeni, iki H, C5)."""
    if "atoms" in _C:
        return _C
    with open(MOL_FILE, encoding="utf-8") as f:
        mols = json.load(f)["molecules"]
    stand_in = KEY not in mols                                 # glukozun kaydı yoksa: serinin –CH2OH karbonu (yalnız geliştirme)
    mol = mols["SER" if stand_in else KEY]
    atoms = mol["atoms"]
    nb = {i: [] for i in range(len(atoms))}
    for i, j, _o in mol["bonds"]:
        nb[i].append(j)
        nb[j].append(i)
    ring = list(mol["rings"][0]) if mol.get("rings") else []
    c6, o6, ho6, hs, c5, o5 = ends(mol)
    P = [tuple(a["p"]) for a in atoms]
    u = targets()
    best = None
    for h_up, h_front in ((hs[0], hs[1]), (hs[1], hs[0])):
        A = [_unit(_sub(P[k], P[c6])) for k in (o6, c5, h_up, h_front)]
        R, err = _kabsch(A, [u[2], u[3], u[0], u[1]])
        if best is None or err < best[1]:
            best = (R, err, h_up, h_front)
    R, err, h_up, h_front = best
    Q = [_mul(R, _sub(p, P[c6])) for p in P]
    L = [[(*_mul(R, l[:3]), *l[3:]) for l in a["lobes"]] for a in atoms]
    fixed = {c6, o6, ho6, h_up, h_front}                       # C6–C5 etrafındaki dönmeden etkilenmeyenler
    axis = _unit(Q[c5])                                        # C6 → C5

    def turned(deg):
        Rz = _rot_axis(axis, deg)
        q = [Q[i] if i in fixed else _mul(Rz, Q[i]) for i in range(len(atoms))]
        l = [L[i] if i in fixed else [(*_mul(Rz, t[:3]), *t[3:]) for t in L[i]] for i in range(len(atoms))]
        return q, l

    def name(w):
        return "tg" if abs(abs(w) - 180.0) < 45.0 else ("gg" if w < 0 else "gt")

    def normal(q):
        """Halka düzleminin normali (izleyiciye bakan yüz: z bileşeni artı). Halka yoksa: bağa dik, izleyiciye en yakın yön."""
        if len(ring) >= 3:
            c = tuple(sum(q[i][t] for i in ring) / len(ring) for t in range(3))
            n = (0.0, 0.0, 0.0)
            for a_, b_ in zip(ring, ring[1:] + ring[:1]):
                cr = _cross(_sub(q[a_], c), _sub(q[b_], c))
                n = (n[0] + cr[0], n[1] + cr[1], n[2] + cr[2])
            n = _unit(n)
        else:
            n = _unit(_sub((0.0, 0.0, 1.0), tuple(axis[2] * t for t in axis)))
        return n if n[2] >= 0.0 else (-n[0], -n[1], -n[2])

    cands = []
    for deg in (0.0, 120.0, -120.0):
        q, l = turned(deg)
        cands.append({"deg": deg, "omega": _dihedral(q[o5], q[c5], q[c6], q[o6]), "face": normal(q)[2], "q": q, "l": l})
        cands[-1]["name"] = name(cands[-1]["omega"])
    if ROTAMER == "auto":
        pick = max((c for c in cands if c["name"] in ("gg", "gt")), key=lambda c: c["face"])
    else:
        pick = next(c for c in cands if c["name"] == ROTAMER)
    q, l = pick["q"], pick["l"]
    n = normal(q)
    t_ax = _unit(_sub(axis, tuple(_dot(axis, n) * v for v in n)))   # bağın halka düzlemindeki yönü
    b_ax = _cross(n, t_ax)                                     # izleyiciden bakınca t'den saat yönünün tersine 90°
    head = fixed | {c5}
    role = {o6: "O6", ho6: "HO6", c5: "C5", h_up: "H6a", h_front: "H6b", o5: "O5"}
    out = []
    for i, a in enumerate(atoms):
        if i == c6:
            continue
        out.append({"el": a["el"], "p": q[i], "lobes": l[i], "core": a["core"], "q": a.get("q", 0.0),
                    "role": role.get(i, ("ring-" if i in ring else "") + a["el"]), "idx": i,
                    "head": i in head, "nb": list(nb[i])})
    _C.update(atoms=out, c5=q[c5], frame=(t_ax, b_ax, n), info={
        "molecule": mol.get("name"), "chebi": mol.get("chebi"), "align_err": err, "stand_in": stand_in,
        "rotamers": [{k: (round(c[k], 2) if isinstance(c[k], float) else c[k]) for k in ("deg", "omega", "name", "face")}
                     for c in cands],
        "rotamer": pick["name"], "omega": pick["omega"],
        "bond_A": {role[k]: math.sqrt(_dot(q[k], q[k])) for k in (o6, c5, h_up, h_front)},
        "dirs_deg": {role[k]: math.degrees(math.atan2(-q[k][1], q[k][0])) % 360.0 for k in (o6, c5, h_up, h_front)},
    })
    return _C


def persp(z):
    """owl_r0'ın zayıf perspektifi: öndeki büyür, arkadaki küçülür. z: izleyiciye doğru (Å)."""
    return 1.0 / (1.0 - z / CAM_FRONT)


def _flat(v):
    """Bir vektörün halka düzlemi çerçevesindeki bileşenleri: (t, b, yükseklik)."""
    t_ax, b_ax, n = model()["frame"]
    return _dot(v, t_ax), _dot(v, b_ax), _dot(v, n)


def inversion(R_px=None):
    """Küçültme dönüşümünün sabitleri: (c, w∞ px, eksenin açısı rad (y yukarı), C5'in düzlemdeki uzaklığı Å, C5'in yüksekliği Å).
    C5 hem mercekte hem dönüşümde aynı yere ve aynı ölçeğe (× INV_K) düşer."""
    R_px = oc.boundary(0) if R_px is None else R_px
    s0 = R_px / EDGE_A
    c5 = model()["c5"]
    k5 = persp(c5[2])
    x5, y5 = s0 * k5 * c5[0], s0 * k5 * c5[1]
    t5, _b5, h5 = _flat(c5)
    cc = INV_K * s0 * k5 * t5 ** POWER
    return cc, math.hypot(x5, y5) + cc * t5 ** (1.0 - POWER) / (POWER - 1.0), math.atan2(y5, x5), t5, h5


def vanish(R_px=None):
    """Kaçış noktası (w∞), merkeze göre (px; ekran: y aşağı)."""
    _cc, w_inf, alpha, _t5, _h5 = inversion(R_px)
    return w_inf * math.cos(alpha), -w_inf * math.sin(alpha)


def placed(R_px=None):
    """Komşu atomların tuvaldeki yeri, ölçeği (k), uzaklık ölçüsü (u) ve derinliği (zc). Döner: [atom sözlüğü + X, Y, k, u, zc];
    "lobes" çizim çerçevesindedir (x sağa, y yukarı, z izleyiciye): bağ lobları komşunun ekrandaki yerine çevrilmiş
    ve ekrandaki bağ boyuna uydurulmuştur."""
    R_px = oc.boundary(0) if R_px is None else R_px
    key = ("placed", round(R_px, 3))
    if key in _C:
        return _C[key]
    s0 = R_px / EDGE_A
    M = model()
    cc, w_inf, alpha, t5, h5 = inversion(R_px)
    turn = complex(math.cos(alpha), math.sin(alpha))
    out = {}
    for a in M["atoms"]:
        p = a["p"]
        if a["head"]:                                          # mercek: üç boyutlu yerinde
            k = persp(p[2])
            out[a["idx"]] = dict(a, X=oc.CX + s0 * k * p[0], Y=oc.CY - s0 * k * p[1], k=k, u=0.0, zc=p[2],
                                 disp=[list(l) for l in a["lobes"]])
            continue
        t, b, h = _flat(p)
        z = complex(t, b + TILT * (h - h5))
        rho, phi = abs(z), math.atan2(z.imag, z.real)
        w = (w_inf - cc * z ** (1.0 - POWER) / (POWER - 1.0)) * turn
        psi = alpha - POWER * phi                              # dönüşümün yerel dönmesi
        cs, sn = math.cos(psi), math.sin(psi)
        disp = []
        for l in a["lobes"]:
            va, vb, vn = _flat(l[:3])
            disp.append([va * cs - vb * sn, va * sn + vb * cs, vn, *l[3:]])
        f = min(1.0, max(0.0, (rho - FAR_RHO[0]) / (FAR_RHO[1] - FAR_RHO[0])))
        out[a["idx"]] = dict(a, X=oc.CX + w.real, Y=oc.CY - w.imag, k=cc * rho ** -POWER / s0, u=f * f * (3.0 - 2.0 * f),
                             zc=M["c5"][2] + (h - h5) - SINK * (rho - t5), disp=disp)
    lo, hi = AIM
    for a in out.values():
        for l3, l in zip(a["lobes"], a["disp"]):
            if l[4] == "s" or l[5] <= 0.0:                     # yalnız bağ lobları
                continue
            for j in a["nb"]:
                b = out.get(j)
                if b is None or (a["head"] and b["head"]):     # merkeze bakan lob ve mercekteki bağlar olduğu gibi kalır
                    continue
                d = _sub(b["p"], a["p"])
                dist = math.sqrt(_dot(d, d))
                if _dot(d, l3[:3]) / dist < 0.985:
                    continue
                sx, sy = b["X"] - a["X"], b["Y"] - a["Y"]
                sd = math.hypot(sx, sy)
                hinge = a["head"] != b["head"]                 # menteşe (C5): lob ekran düzlemine yatar
                m = 1.0 if hinge else math.hypot(l[0], l[1])
                if m > 0.25 and sd > 1e-6:
                    l[0], l[1] = m * sx / sd, -m * sy / sd      # lob, komşunun ekrandaki yerine bakar
                    if hinge:
                        l[2] = 0.0
                    rho_ = sd / (s0 * a["k"] * dist * m)
                else:
                    rho_ = math.sqrt(b["k"] / a["k"])
                l[5] *= max(lo, min(hi, rho_))
                break
    res = []
    for a in out.values():
        a = dict(a, lobes=[tuple(l) for l in a["disp"]])
        del a["disp"]
        res.append(a)
    _C[key] = res
    return res


def lobe_reach():
    """Karbonun dört lobunun boy çarpanı, owl_r0.dirs_true() sırasıyla [yukarı, öne-aşağı, sol-arka, sağ-arka]:
    lob ucu (owl_r0'da D_FILL × çember) bağ boyunun BOND_REACH katına çekilir."""
    import owl_r0 as r0
    tip = r0.D_FILL * EDGE_A
    b = model()["info"]["bond_A"]
    return [min(1.0, BOND_REACH * b[k] / tip) for k in ("H6a", "H6b", "O6", "C5")]


def footprint(R_px=None):
    """Komşu atomların tuvaldeki yeri ve kapladığı yarıçap: [(X, Y, r_px, element, u)].
    R1 yerleşimi arka planı ve iç kattaki molekülleri buradan uzak tutar."""
    import owl_r1 as r1
    R_px = oc.boundary(0) if R_px is None else R_px
    s0 = R_px / EDGE_A
    return [(a["X"], a["Y"], (r1.R_H if a["el"] == "H" else r1.R_ATOM) * s0 * a["k"] * 1.25, a["el"], a["u"])
            for a in placed(R_px)]


def build_parts(R_px=None, info=None):
    """(arka grup, ön grup): karbonun arkasında ve önünde çizilecek SVG parçaları."""
    import owl_r1 as r1
    R_px = oc.boundary(0) if R_px is None else R_px
    s0 = R_px / EDGE_A
    M = model()
    rng = random.Random(SEED + 61)
    blo, bhi = BRIGHT
    parts = {"back": "", "front": ""}
    n_dots = {"back": 0, "front": 0}
    per_atom = []
    for side in ("back", "front"):
        st = oc.Stipple(r_step=0.05, op_step=0.02, by_radius=True)
        glows = []
        todo = [a for a in placed(R_px) if (a["zc"] < 0.0 or not a["head"]) == (side == "back")]
        todo.sort(key=lambda a: (-a["u"], a["zc"]))             # önce en uzaktakiler, sonra arkadan öne
        for a in todo:
            k_atom, u = a["k"], a["u"]
            K = max(K_FLOOR, K_E * k_atom * k_atom)
            dots = r1.molecule_dots({"atoms": [dict(a, p=(0.0, 0.0, 0.0))]}, K, rng, None, glint=True)
            dots.sort(key=lambda d: d[2])
            X0, Y0, zc = a["X"], a["Y"], a["zc"]
            glows.append(f'<circle cx="{X0:.1f}" cy="{Y0:.1f}" r="{r1.GLOW_R[a["el"]] * s0 * k_atom * 1.15:.1f}" '
                         f'fill="url(#r1g-{a["el"]})" opacity="{GLOW * (1.0 - 0.75 * u):.3f}"/>')
            n0 = n_dots[side]
            base = max(DOT_MIN, DOT_PX * k_atom ** DOT_K)
            for (x, y, z, tv, el) in dots:
                k = k_atom * persp(z)
                X, Y = X0 + s0 * k * x, Y0 - s0 * k * y
                depth = 0.5 + 0.5 * max(-1.0, min(1.0, (zc + z) / DEPTH_A))
                if tv > 1.5:                                    # çekirdek
                    st.add(X, Y, max(DOT_MIN, GLINT * k ** DOT_K), r1.shade(el, 1.0, 1.0), 0.95 * (1.0 - FADE * u))
                    continue
                if u > 0.0 and rng.random() < THIN * u:
                    continue
                vq = tv * (WARM + (1.0 - WARM) * depth)
                st.add(X, Y, base * (0.55 + 1.35 * tv ** 0.8) * (0.80 + 0.40 * depth) * (1.0 + BLUR * u),
                       r1.shade(el, vq, blo + (bhi - blo) * depth),
                       min(0.96, 0.20 + 0.80 * tv ** 0.55) * (0.66 + 0.40 * depth) * (1.0 - FADE * u))
                n_dots[side] += 1
            per_atom.append((a["role"], round(k_atom, 3), round(u, 3), n_dots[side] - n0,
                             round(math.hypot(X0 - oc.CX, Y0 - oc.CY), 1)))
        parts[side] = "\n".join([f'<g id="R0-bonds-{side}">', *glows, st.svg(), "</g>"])
    if info is not None:
        cc, w_inf, alpha, t5, _h5 = inversion(R_px)
        info.update(bonds=dict(M["info"], dots=n_dots, per_atom=per_atom, k_e=K_E, power=POWER, inv_c=cc, w_inf=w_inf,
                               axis_deg=(-math.degrees(alpha)) % 360.0, rho_c5=t5,
                               lobe_reach=[round(v, 3) for v in lobe_reach()]))
    return parts["back"], parts["front"]


def reset():
    _C.clear()
