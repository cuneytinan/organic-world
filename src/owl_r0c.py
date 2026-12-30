# -*- coding: utf-8 -*-
"""
owl_r0c.py — R0 · DNA'NIN KARBONU  (30 Aralık 2026)

Tez: merkezdeki karbon DNA'nın bir atomudur. Küçüktür; dört komşusu kendi sınırının dışında durur; iki yanında
yapı sürer: solda fosfat ve önceki nükleotit, sağda şeker halkası ve baz. DNA ipliği bu atomdan geçer.

Amaç: tek karbon çemberi doldurmasın; hidrojen ve oksijen bulutları karbonun sınırının dışında dursun (atomun boşluğu
daha net görünür, hem de doğrudur); karbonun bağları havada bitmesin, sınırın dışında anlamlı bir moleküle bağlansın;
dörtlü orbital küçülsün ve uzasın; iki yan da aynı dille çizilsin: süren halka, fosfat, komşu nükleotitler.

Hangi molekül   B-DNA'nın bir parçası (owl_r0_dna.json; PDB 1BNA'nın A zinciri: dA5 · dA6 · dT7; ağır atomların yeri
                kristal yapıdan). Merkezdeki karbon dA6'nın C5′ karbonudur: komşuları H, H, O5′ ve C4′ (26 Aralık'ta
                seçilen düzenle aynı: H, H, O, C).
Yerleşim        C5′'nün dört bağı owl_r0.dirs_true()'daki dört loba oturtulur (öz dönme, Kabsch): yukarı H ·
                öne-aşağı H · sol-arka O5′ · sağ-arka C4′.
Mercek          Karbon çemberin üçte biridir: ölçek S0 = R / 2.30 px/Å (çember = C–C bağı 0.153 + karbonun kovalent
                yarıçapı 0.077 nm; owl_r0b'de çember 0.170 nm idi). Karbonun bulutu bağ boylarıyla AYNI ölçekte
                çizilir (cloud_lens): glukozlu merkezde bulut, bağ boylarına göre 1.65 kat büyüktü; komşuların
                "karbonun içinde" görünmesinin nedeni buydu. Karbonun sınırı kovalent yarıçaptır (RHO0).
Uzaklaşma       Sınırın dışındaki her şey karbondan uzaklaştıkça küçülür: ölçek (ρ / RHO0)^−γ (γ = POWER). Karbon
                merceğin ortasındadır; komşuları daha küçük, onların komşuları daha da küçük görünür. Çemberin
                kenarına gelindiğinde ölçek R1'deki moleküllerin ölçeğine iner: iki halka arasında sıçrama kalmaz.
Hidrojenler     Karbonun iki hidrojeni üç boyutlu yerlerindedir (owl_r0'ın zayıf perspektifiyle); uzaklıkları ve
                ölçekleri aynı kuralla küçülür. 1s küresi toplanmış çizilir (H_SHRINK): lobun ucunda küçük bir top.
Kollar          Yapı iki yandan sürer. Sarmal üç boyutta kendi üstüne döndüğü için kollar üç boyutlu duruşlarıyla
                değil, yapı formülü gibi düzleme açılmış çizilir (owl_r0_dna.json'daki düzen: bağlar, halkalar ve bağ
                boyları gerçek; bağ açıları formülün düzeninde). Kolun düzlemi, karbonun o yöndeki lobunun ucunda
                (sınırda) başlar ve açıları koruyan dönüşümle küçülür:
                    w = B + c · (1 − ζ^(1−γ)) / (γ − 1),   ζ = z / RHO0     (γ = 1'de c · log ζ)
                Bu, kolun düzlemini karbonun çevresinde açıp bir şerit gibi serer: uzaklık şeridin boyu, karbonun
                çevresindeki açı şeridin eni olur. Her atom kendi yerindeki ölçekle, yuvarlak çizilir; halkalar halka
                kalır; uzaktaki küçülür, seyrelir ve solar. Hidrojenler bağlı oldukları atomla tek parça durur.
                  sol kol   O5′ → fosfat (P, iki uç oksijeni) → önceki nükleotit (dA5: şeker, adenin) → 5′ ucu
                  sağ kol   C4′ → şeker halkası → baz (adenin); O3′ → fosfat → sonraki nükleotit (dT7)
                İki kolun ucu da saat yönünün tersine kıvrılır (solda omurga aşağı, sağda yukarı; bazlar öteki
                yanda): karbonun çevresinde bir S çizerler. Zincirin yönü: sol kol 5′ yanı, sağ kol 3′ yanıdır.
Bağlar          Komşu iki atomun lobu bağın ortasında buluşur (R1'deki moleküllerle aynı dil). Karbonun lobu sınırda
                biter; menteşe atomunun (O5′, C4′) karbona bakan lobu o noktaya dek uzatılır (MEET): bağ kopuk
                görünmez, komşu da sınırın dışında kalır.
İplik           Sol kolun ucundan (5′ ucu) R1'deki nükleotidin 3′ oksijenine ince bir iz gider (owl_seam.s0,
                owl_threads): R1'deki nükleotit, zincirde dA5'ten önceki nükleotittir. Oradan S1 ile R2'deki çift
                sarmala bağlanır. Sağ kol (3′ yanı) R1'e doğru solarak biter.

Bilerek sapılan yerler
  1. Karbon ve iki hidrojeni üç boyutlu yerlerinde (gerçek B-DNA geometrisi); kollar yapı formülü gibi düzleme açılmış
     çizilir. Kollarda stereokimya ve üç boyutlu duruş gösterilmez.
  2. Küçülme bir kameranın perspektifi değildir: karbon merkezli bir mercektir (logaritmik haritanın yerel hâli).
     İki kolun üssü farklıdır (POWER): sağ kol R1'in boş dilimine uzanır, sol kol çemberin içinde kalır.
  3. Hidrojenin küresi serbest atomunkinden küçük çizilir (kovalent yarıçapına yakın): "komşu, karbonun sınırının
     dışındadır" okunsun diye. Karbonun yanındaki atomların bağ lobları inceltilir (THIN_NEAR).
  4. Çift sarmalın öteki zinciri burada çizilmez (S1'de de çizilmez); çift sarmal R2'de görünür.
"""

import cmath
import json
import math
import os
import random

import owl_core as oc
from owl_r0b import _dot, _kabsch, _mul, _sub, _unit, persp, targets

HERE = os.path.dirname(os.path.abspath(__file__))
DNA_FILE = os.path.join(HERE, "owl_r0_dna.json")
SEED = 1204

R_COV = {"C": 0.77, "H": 0.31, "O": 0.66, "N": 0.71, "P": 1.07}     # kovalent yarıçap (Å); C: C–C bağının yarısı
EDGE_A = 1.53 + R_COV["C"]    # merceğin ölçeği: çember bu kadar Å'a karşılık gelir (karbon çemberin üçte biri)
RHO0 = R_COV["C"]             # uzaklaşma karbonun sınırında başlar (Å)
# Uzaklaşmanın üssü γ: ölçek (ρ/RHO0)^−γ; γ = 1 saf logaritmik haritadır. Sağ kol (karbonun kendi nükleotidinin şekeri
# ve bazı) daha yavaş küçülür, R1'in bu yöndeki boş dilimine uzanır; sol kol (fosfat ve önceki nükleotit) çemberin
# içinde kalır: R1'in iç katı ve formül sırası yerinde durur. Karbonun iki hidrojeni ortadaki değerle küçülür.
POWER = {"left": 1.16, "right": 0.92, "head": 1.00}
INV_K = 1.0                   # kolun, sınırdaki ölçeği: mercek ölçeğinin katı
SINK = 0.5                    # derinlik tonu: karbondan uzaklaştıkça Å başına geriye gidiş (Å)
FAR_RHO = (5.0, 15.0)         # uzaklık ölçüsü u: karbona uzaklık (Å) bu aralıkta 0 → 1
BOND_REACH = 0.86             # karbonun lobu bağ boyunun en çok bu kadarına uzanır (owl_r1.BOND_REACH ile aynı kural)
AIM = (0.30, 1.50)            # bağ lobu ekrandaki bağa uydurulurken boy çarpanının sınırları
AIM_FLAT = 0.55               # kollarda bağ lobunun ekran düzlemindeki payı en az bu kadar (lob komşusuna uzansın)
H_SHRINK = (0.58, 0.50)       # hidrojenin 1s küresi bu kadarına toplanır: karbonun iki hidrojeni · kollardakiler
                              # (owl_r1'deki boyun katı): lobun ucunda küçük, derli toplu bir top; havada asılı bir bulut değil
THIN_NEAR = (0.74, 30.0, 12.0)    # karbonun yanındaki atomlarda bağ lobu bu kadar incelir: (çarpan, bu px/Å'dan büyükte tam,
                              # bu px/Å'dan küçükte hiç). Küçük ölçekte loblar R1'deki gibi dolgun kalır (bağ çizgisi okunur)
MEET = 1.08                   # menteşenin karbona bakan lobu, karbonun sınırındaki noktaya bu payla uzanır (iki lob buluşur)
K_REL = 1.6                   # elektron başına nokta: owl_r1'in kuralının (K0 × (px/Å)^KP) bu katı
K_FLOOR, K_FLOOR_PX = 45.0, 9.0   # uzaktaki atomlarda elektron başına en az nokta; K_FLOOR_PX px/Å'nın altında ölçeğin karesiyle azalır
K_MIN = 3.0
THIN, BLUR, FADE = 0.20, 0.45, 0.70   # u = 1'de: noktaların bu kadarı atılır · nokta bu kadar irileşir · bu kadar solar
DOT_PX, DOT_K, DOT_MIN = 0.92, 0.55, 0.60
GLINT = 1.5
GLOW = 0.26
DEPTH_A = 2.2
WARM, BRIGHT = 0.55, (0.74, 1.08)
# Kolun düzeni (yapı formülünün serbestliği): menteşenin çevresinde döndürülür (PIVOT: adı verilen atom ya da halkanın
# ortası kolun eksenine gelir) ve gerekirse aynalanır (FLIP: adı verilen atom eksenin bu yanına düşer; +: saat yönünün
# tersi yan). İki kolun ucu da saat yönünün tersine kıvrılır: solda omurga aşağı (iplik oradan R1'e gider), sağda
# omurga yukarı; bazlar öteki yanda kalır. Karbonun çevresinde bir S çizerler.
PIVOT = {"left": None, "right": "ring"}
FLIP = {"left": ("P_prev", +1.0), "right": ("N9", -1.0)}
BEND_PX = {"left": None, "right": None}     # kol bu yarıçaplı bir yay boyunca saat yönünün tersine kıvrılır (px; None = düz)

CAP_NAME = "DG4:C3'"          # zincirin 5′ ucundaki metil karbonu (owl_r0_dna.json'daki adı): iplik buradan sürer

_C = {}


def _load():
    if "doc" not in _C:
        with open(DNA_FILE, encoding="utf-8") as f:
            _C["doc"] = json.load(f)
    return _C["doc"]


def model():
    """DNA parçası, merkezdeki karbonun çerçevesinde (x sağa, y yukarı, z izleyiciye; Å; başlangıç = C5′ çekirdeği).
    Döner: {"atoms": [{el, name, p, lobes, core, q, idx, head, arm, nb, net, net_lobes}] (C5′ hariç),
    "arms": {ad: {hinge, t0 (menteşenin karbona uzaklığı), flip, members}}, "info": {...}}.
    head: üç boyutlu yerinde çizilen iki hidrojen. Öteki atomlar bir kola aittir (menteşe O5′ ya da C4′ dahil);
    "net" o atomun kolun düzlemindeki yeridir (t + i·b; Å; başlangıç karbon, menteşe +t ekseninde)."""
    if "atoms" in _C:
        return _C
    doc = _load()
    atoms, role = doc["atoms"], doc["roles"]
    nb = {i: [] for i in range(len(atoms))}
    for i, j, _o in doc["bonds"]:
        nb[i].append(j)
        nb[j].append(i)
    c0, o5, c4, hs = role["C5'"], role["O5'"], role["C4'"], role["H5'"]
    P = [tuple(a["p"]) for a in atoms]
    u = targets()
    best = None
    for h_up, h_front in ((hs[0], hs[1]), (hs[1], hs[0])):
        A = [_unit(_sub(P[k], P[c0])) for k in (o5, c4, h_up, h_front)]
        R, err = _kabsch(A, [u[2], u[3], u[0], u[1]])
        if best is None or err < best[1]:
            best = (R, err, h_up, h_front)
    R, err, h_up, h_front = best
    Q = [_mul(R, _sub(p, P[c0])) for p in P]
    L = [[(*_mul(R, l[:3]), *l[3:]) for l in a["lobes"]] for a in atoms]
    head = {h_up, h_front}

    def reach(start):
        """start'tan, merkezden geçmeden ulaşılan atomlar."""
        seen, stack = {start}, [start]
        while stack:
            i = stack.pop()
            for j in nb[i]:
                if j != c0 and j not in seen:
                    seen.add(j)
                    stack.append(j)
        return seen

    arm_of = {}
    for name, hinge in (("left", o5), ("right", c4)):
        for i in reach(hinge):
            arm_of[i] = name

    N = [tuple(a["n"]) for a in atoms]                         # yapı formülü düzeni (Å; başlangıç C5′)
    NL = [a["nl"] for a in atoms]
    arms, net, net_l = {}, {}, {}
    for name, hinge in (("left", o5), ("right", c4)):
        members = sorted(i for i, nm in arm_of.items() if nm == name)
        t0 = math.hypot(*N[hinge])
        turn = complex(N[hinge][0], -N[hinge][1]) / t0         # menteşe +t eksenine gelir
        z = {i: complex(*N[i]) * turn for i in members}
        piv = 1.0 + 0.0j
        if PIVOT[name] == "ring":
            ring = [i for i in doc["ring_mid"] if i != hinge]
            target = (sum(z[i] for i in ring) + t0) / (len(ring) + 1)
            piv = (target - t0).conjugate() / abs(target - t0)
        elif PIVOT[name] is not None:
            target = z[role[PIVOT[name]]]
            piv = (target - t0).conjugate() / abs(target - t0)
        z = {i: t0 + (v - t0) * piv for i, v in z.items()}     # menteşenin çevresinde: hedef eksene gelir
        who, side = FLIP[name]
        flip = z[role[who]].imag * side < 0.0
        for i in members:
            net[i] = (z[i].real, -z[i].imag if flip else z[i].imag)
            ll = []
            for l in NL[i]:
                v = complex(l[0], l[1]) * turn
                if not (i == hinge and v.real < -0.985 * abs(v) and l[5] > 0.0):     # menteşenin karbona bakan lobu yerinde kalır
                    v *= piv
                ll.append((v.real, -v.imag if flip else v.imag, *l[2:]))
            net_l[i] = ll
        arms[name] = {"hinge": hinge, "t0": t0, "flip": flip, "pivot_deg": math.degrees(math.atan2(piv.imag, piv.real)), "members": members}
    out = []
    for i, a in enumerate(atoms):
        if i == c0:
            continue
        out.append({"el": a["el"], "name": a["name"], "p": Q[i], "lobes": L[i], "core": a["core"], "q": a.get("q", 0.0),
                    "idx": i, "head": i in head, "arm": arm_of.get(i), "nb": list(nb[i]),
                    "net": net.get(i), "net_lobes": net_l.get(i)})
    names = {o5: "O5'", c4: "C4'", h_up: "H5'a", h_front: "H5'b"}
    _C.update(atoms=out, arms=arms, role=dict(role, h_up=h_up, h_front=h_front), center=c0, info={
        "molecule": doc["name"], "source": doc["source"], "align_err": err, "measured": doc["measured"],
        "bond_A": {names[k]: math.sqrt(_dot(Q[k], Q[k])) for k in (o5, c4, h_up, h_front)},
        "dirs_deg": {names[k]: math.degrees(math.atan2(-Q[k][1], Q[k][0])) % 360.0 for k in (o5, c4, h_up, h_front)},
        "n_arm": {k: len(v["members"]) for k, v in arms.items()},
    })
    return _C


def _G(zeta, power):
    """Sınırın dışındaki yol: ∫₁^ζ t^−γ dt (karmaşık; γ = 1'de log ζ). Gerçel kısmı uzaklaşma, sanal kısmı yana açılma."""
    e = power - 1.0
    L = cmath.log(zeta)
    return L if abs(e) < 1e-9 else (1.0 - cmath.exp(-e * L)) / e


def arm_frame(arm, R_px=None):
    """Kolun dönüşümünün sabitleri: (B px, c px, eksenin açısı rad (y yukarı), sınırdaki ölçek, sınır noktasının derinliği Å).
    Kol, karbonun o yöndeki lobunun sınırdaki (RHO0) ucunda başlar: orada yer ve ölçek mercekle aynıdır."""
    R_px = oc.boundary(0) if R_px is None else R_px
    s0 = R_px / EDGE_A
    M = model()
    h = next(a for a in M["atoms"] if a["idx"] == M["arms"][arm]["hinge"])["p"]
    e = _unit(h)
    kb = persp(e[2] * RHO0)
    bx, by = s0 * kb * e[0] * RHO0, s0 * kb * e[1] * RHO0
    return math.hypot(bx, by), INV_K * s0 * kb * RHO0, math.atan2(by, bx), INV_K * kb, e[2] * RHO0


def _bend(arm, S):
    """Kolun şeridini (S: eksen boyunca + i·yana; px; sınır noktasından ölçülür) yay boyunca kıvırır (açıları korur).
    Döner: (kıvrılmış yer, ölçek çarpanı, ek dönme rad)."""
    rc = BEND_PX.get(arm)
    if not rc:
        return S, 1.0, 0.0
    kq = 1.0 / rc
    return (cmath.exp(1j * kq * S) - 1.0) / (1j * kq), math.exp(-kq * S.imag), kq * S.real


def place_net(arm, t, b, R_px=None):
    """Kolun düzlemindeki bir noktanın (t, b; Å) tuvaldeki yeri, ölçeği ve yerel dönmesi: (X, Y, k, psi)."""
    B, c, alpha, kb, _zb = arm_frame(arm, R_px)
    z, g = complex(t, b), POWER[arm]
    S, ks, rot = _bend(arm, c * _G(z / RHO0, g))
    w = (B + S) * complex(math.cos(alpha), math.sin(alpha))
    return (oc.CX + w.real, oc.CY - w.imag, kb * (abs(z) / RHO0) ** -g * ks,
            alpha - g * math.atan2(z.imag, z.real) + rot)


def reach_px(arm, R_px=None):
    """Kolun şeridinin boyu (px; sınır noktasından, kıvrılmadan önce): γ > 1'de sonlu, γ ≤ 1'de sınırsız (None)."""
    _B, c, _alpha, _kb, _zb = arm_frame(arm, R_px)
    return c / (POWER[arm] - 1.0) if POWER[arm] > 1.0 + 1e-9 else None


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
    out = {}
    frame = {name: arm_frame(name, R_px) for name in M["arms"]}
    for a in M["atoms"]:
        p = a["p"]
        if a["head"]:                                          # karbonun hidrojeni: üç boyutlu yerinde, aynı küçülme kuralıyla
            rho = math.sqrt(_dot(p, p))
            g = RHO0 * (1.0 + _G(rho / RHO0, POWER["head"]).real) / rho       # sınırın dışındaki yol kısalır
            q = (p[0] * g, p[1] * g, p[2] * g)
            k = persp(q[2]) * (rho / RHO0) ** -POWER["head"]
            out[a["idx"]] = dict(a, X=oc.CX + s0 * persp(q[2]) * q[0], Y=oc.CY - s0 * persp(q[2]) * q[1], k=k, u=0.0, zc=q[2],
                                 disp=[list(l) for l in a["lobes"]], rho=rho)
            continue
        zb = frame[a["arm"]][4]
        z = complex(*a["net"])                                 # düzlemdeki yer (t + i·b; başlangıç karbon, menteşe +t'de)
        rho = abs(z)
        X, Y, k, psi = place_net(a["arm"], z.real, z.imag, R_px)
        cs, sn = math.cos(psi), math.sin(psi)
        disp = [[l[0] * cs - l[1] * sn, l[0] * sn + l[1] * cs, l[2], *l[3:]] for l in a["net_lobes"]]
        f = min(1.0, max(0.0, (rho - FAR_RHO[0]) / (FAR_RHO[1] - FAR_RHO[0])))
        out[a["idx"]] = dict(a, X=X, Y=Y, k=k, u=f * f * (3.0 - 2.0 * f),
                             zc=zb - SINK * (rho - RHO0), disp=disp, rho=rho, psi=psi)
    for a in out.values():                                     # kollardaki hidrojen, bağlı olduğu atomla tek parça durur:
        if a["head"] or a["el"] != "H":                        # onun ölçeğinde, ona gerçek bağ boyu kadar uzakta
            continue
        par = out[a["nb"][0]]
        dx, dy = a["net"][0] - par["net"][0], a["net"][1] - par["net"][1]
        cs, sn = math.cos(par["psi"]), math.sin(par["psi"])
        a.update(X=par["X"] + s0 * par["k"] * (dx * cs - dy * sn), Y=par["Y"] - s0 * par["k"] * (dx * sn + dy * cs),
                 k=par["k"], u=par["u"], zc=par["zc"], rho=par["rho"])
    lo, hi = AIM
    c0 = M["center"]
    for a in out.values():
        if a["head"]:
            continue
        B, c, alpha, kb, zb = frame[a["arm"]]
        for l3, l in zip(a["net_lobes"], a["disp"]):
            if l[4] == "s" or l[5] <= 0.0:                     # yalnız bağ lobları
                continue
            for j in a["nb"]:
                if j == c0:                                    # menteşe → karbon: lob, karbonun sınırındaki noktaya (B) uzanır
                    d = (-a["net"][0], -a["net"][1], 0.0)
                    tx, ty = oc.CX + B * math.cos(alpha), oc.CY - B * math.sin(alpha)
                    dist = max(1e-6, math.hypot(*a["net"]) - RHO0)
                else:
                    b = out.get(j)
                    if b is None or b["net"] is None:
                        continue
                    d = (b["net"][0] - a["net"][0], b["net"][1] - a["net"][1], 0.0)
                    tx, ty = b["X"], b["Y"]
                    dist = math.sqrt(_dot(d, d))
                dn = math.sqrt(_dot(d, d))
                if _dot(d, l3[:3]) / dn < 0.985:
                    continue
                sx_, sy_ = tx - a["X"], ty - a["Y"]
                sd = math.hypot(sx_, sy_)
                if sd > 1e-6:
                    m = 1.0 if j == c0 else max(AIM_FLAT, math.hypot(l[0], l[1]))
                    l[0], l[1] = m * sx_ / sd, -m * sy_ / sd    # lob, komşunun ekrandaki yerine bakar
                    l[2] = math.copysign(math.sqrt(max(0.0, 1.0 - m * m)), l[2])
                    rho_ = sd / (s0 * a["k"] * dist * m)
                else:
                    rho_ = 1.0
                if j == c0:                                    # sınıra kadar: lobun ucu doğrudan verilir (7. öğe; Å, atomun ölçeğinde)
                    l.append(MEET * sd / (s0 * a["k"]))
                else:
                    l[5] *= max(lo, min(hi, rho_))
                break
    res = []
    for a in out.values():
        a = dict(a, lobes=[tuple(l) for l in a["disp"]])
        del a["disp"]
        res.append(a)
    _C[key] = res
    return res


def cloud_lens(tip_a0, R_px=None):
    """owl_r0'a: karbonun bulutu çemberin ne kadarına küçülsün ki bağ boylarıyla aynı ölçekte olsun.
    tip_a0: bulutun lob ucu (a0; owl_r0.lobe_stats). owl_r0 lob ucunu D_FILL × R × lens'e koyar."""
    import owl_r0 as r0
    import owl_r1 as r1
    return tip_a0 * r1.A0 / (r0.D_FILL * EDGE_A)


def lobe_reach(tip_a0=None):
    """Karbonun dört lobunun boy çarpanı, owl_r0.dirs_true() sırasıyla [yukarı, öne-aşağı, sol-arka, sağ-arka]:
    lob ucu bağ boyunun BOND_REACH katını geçmez. Bulut gerçek ölçeğinde olduğu için çoğu kez 1'dir."""
    import owl_r0 as r0
    import owl_r1 as r1
    if tip_a0 is None:
        tip_a0 = r0.lobe_stats(*r0.ILLUS[r0.active_variant()])[1]
    tip = tip_a0 * r1.A0
    b = model()["info"]["bond_A"]
    return [min(1.0, BOND_REACH * b[k] / tip) for k in ("H5'a", "H5'b", "O5'", "C4'")]


def boundary_px(R_px=None):
    """Karbonun sınırı (kovalent yarıçap), px."""
    R_px = oc.boundary(0) if R_px is None else R_px
    return R_COV["C"] * R_px / EDGE_A


def thread_start(R_px=None):
    """DNA ipliğinin merkezdeki parçadan çıktığı yer: sol kolun ucu, yani 5′ ucundaki fosfata bağlı metil karbonu (zincirde
    bir önceki nükleotidin C3′ atomunun yerini tutar; R1'deki nükleotit odur): (X, Y, ölçek px/Å)."""
    R_px = oc.boundary(0) if R_px is None else R_px
    P = placed(R_px)
    a = next((q for q in P if q["name"] == CAP_NAME), None) or next(q for q in P if q["idx"] == model()["role"]["P_prev"])
    return a["X"], a["Y"], a["k"] * R_px / EDGE_A


def footprint(R_px=None):
    """Komşu atomların tuvaldeki yeri ve kapladığı yarıçap: [(X, Y, r_px, element, u)].
    R1 yerleşimi arka planı ve iç kattaki molekülleri buradan uzak tutar."""
    import owl_r1 as r1
    R_px = oc.boundary(0) if R_px is None else R_px
    s0 = R_px / EDGE_A
    return [(a["X"], a["Y"], (r1.R_H if a["el"] == "H" else r1.R_ATOM) * s0 * a["k"] * 1.25, a["el"], a["u"])
            for a in placed(R_px)]


def _atom_dots(a, K, rng, thin=1.0, h_shrink=1.0):
    """Tek atomun noktaları, atom merkezli (Å): [(x, y, z, ton, element)]. owl_r1.molecule_dots ile aynı havuzlar, aynı
    tonlar ve aynı nokta paylaşımı; farkı: bağ lobları `thin` kadar incelir, hidrojenin küresi `h_shrink` kadar toplanır,
    lobun 7. öğesi varsa (hedef uç, Å) lob ekseni boyunca o boya getirilir (uzar ya da kısalır; kalınlığı değişmez)."""
    import owl_r1 as r1
    P = r1.pools()
    el = a["el"]
    zv, nv, zc, nc = r1.atom_params(el)
    e_val = sum(l[3] for l in a["lobes"])
    unit_n = K * (a["core"] + e_val) / (r1.CORE_W * a["core"] + e_val)
    out = []
    if a["core"]:
        out.append((0.0, 0.0, 0.0, 2.0, el))                   # çekirdek parıltısı
        sc, pool = r1.A0 / zc, P["sph"][nc]
        for _ in range(r1._count(unit_n * r1.CORE_W * a["core"], rng)):
            rho, tv = pool[int(rng.random() * len(pool))]
            ux, uy, uz = r1._unit(rng)
            out.append((ux * rho * sc, uy * rho * sc, uz * rho * sc, r1.CORE_TONE[0] + r1.CORE_TONE[1] * tv, el))
    for l in a["lobes"]:
        dx, dy, dz, e, kind, blen = l[:6]
        n = r1._count(unit_n * e, rng)
        if kind == "s":                                        # hidrojen: 1s küresi
            sc, pool = r1.A0 / zv * r1.H_SCALE * h_shrink, P["h"]
            for _ in range(n):
                rho, tv = pool[int(rng.random() * len(pool))]
                ux, uy, uz = r1._unit(rng)
                out.append((ux * rho * sc, uy * rho * sc, uz * rho * sc, 0.9 * tv, el))
            continue
        q, f, tk = r1.KIND[kind]
        sc, pool = r1.A0 / zv * f, P["lobe"][nv]
        tip, ax = P["tip"][(nv, q)] * sc, 1.0
        if len(l) > 6 and l[6]:
            ax = l[6] / tip
        elif blen > 0.0 and tip > r1.BOND_REACH * blen:
            sc *= r1.BOND_REACH * blen / tip
        if kind == "b":
            q *= thin
        ex, ey = r1.ref._basis((dx, dy, dz))
        for _ in range(n):
            t, sp, tv = pool[int(rng.random() * len(pool))]
            ph = rng.random() * 2.0 * math.pi
            c, s_ = math.cos(ph) * q * sp * sc, math.sin(ph) * q * sp * sc
            t *= sc * ax
            out.append((dx * t + ex[0] * c + ey[0] * s_, dy * t + ex[1] * c + ey[1] * s_,
                        dz * t + ex[2] * c + ey[2] * s_, tk * tv, el))
    return out


def build_parts(R_px=None, info=None):
    """(arka grup, ön grup): karbonun arkasında ve önünde çizilecek SVG parçaları."""
    import owl_r1 as r1
    R_px = oc.boundary(0) if R_px is None else R_px
    s0 = R_px / EDGE_A
    M = model()
    rng = random.Random(SEED + 67)
    blo, bhi = BRIGHT
    parts = {"back": "", "front": ""}
    n_dots = {"back": 0, "front": 0}
    per_atom = []
    for side in ("back", "front"):
        st = oc.Stipple(r_step=0.05, op_step=0.02, by_radius=True)
        glows = []
        todo = [a for a in placed(R_px) if (not a["head"] or a["zc"] < 0.0) == (side == "back")]
        todo.sort(key=lambda a: (-a["u"], a["zc"]))             # önce en uzaktakiler, sonra arkadan öne
        for a in todo:
            k_atom, u = a["k"], a["u"]
            px_a = s0 * k_atom                                  # bu atomda Å başına piksel
            floor = max(K_MIN, K_FLOOR * min(1.0, (px_a / K_FLOOR_PX) ** 2))
            K = max(floor, K_REL * r1.K0 * px_a ** r1.KP)
            tq, p_hi, p_lo = THIN_NEAR
            thin = 1.0 - (1.0 - tq) * min(1.0, max(0.0, (px_a - p_lo) / (p_hi - p_lo)))
            shrink = (H_SHRINK[0] if a["head"] else H_SHRINK[1]) if a["el"] == "H" else 1.0
            dots = _atom_dots(a, K, rng, thin, shrink)
            dots.sort(key=lambda d: d[2])
            X0, Y0, zc = a["X"], a["Y"], a["zc"]
            glows.append(f'<circle cx="{X0:.1f}" cy="{Y0:.1f}" r="{r1.GLOW_R[a["el"]] * s0 * k_atom * 1.15 * (shrink if a["el"] == "H" else 1.0):.1f}" '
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
            per_atom.append((a["name"], round(k_atom, 3), round(u, 3), n_dots[side] - n0,
                             round(math.hypot(X0 - oc.CX, Y0 - oc.CY), 1)))
        parts[side] = "\n".join([f'<g id="R0-bonds-{side}">', *glows, st.svg(), "</g>"])
    if info is not None:
        fr = {name: arm_frame(name, R_px) for name in M["arms"]}
        info.update(bonds=dict(M["info"], dots=n_dots, per_atom=per_atom, k_rel=K_REL, power=POWER, center="DNA",
                               arms={name: {"start_px": fr[name][0], "c": fr[name][1], "axis_deg": (-math.degrees(fr[name][2])) % 360.0,
                                            "reach_px": reach_px(name, R_px), "t0": M["arms"][name]["t0"], "flip": M["arms"][name]["flip"]}
                                     for name in M["arms"]},
                               lobe_reach=[round(v, 3) for v in lobe_reach()], boundary_px=boundary_px(R_px)))
    return parts["back"], parts["front"]


def reset():
    _C.clear()
