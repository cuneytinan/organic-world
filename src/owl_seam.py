# -*- coding: utf-8 -*-
"""
owl_seam.py — halkalar arası iplikler: dikişin yeri ve yolları (yalnız geometri; çizim owl_threads.py'de)

Poster iç içe çemberler değil, bir sarmaldır. DNA ipliği R1'deki nükleotitten çıkar, R2'de çift sarmal olarak bir tur
atar, dışa geçip R3'te kromatin lifi olarak bir tur daha atar ve R4'te zarın altındaki kromatin tabakasına karışır.
Her turun bir dış halkaya geçtiği yer aşağıdadır (90° çevresi): ölçek omurgasının (270°) karşısındaki "dikiş".
İplik saat yönünün tersine akar; her geçişte büyütme sürekli değişir (yakından uzağa: birim küçülür).

    S0  R0 → R1   yalnız merkez DNA'nın karbonu iken (owl_r0.CENTER = "DNA"): merkezdeki DNA parçasının 5′ ucundan
                  (sol kolun ucu; owl_r0c.thread_start) R1'deki nükleotidin 3′ oksijenine giden iz. Çemberin içinde saat
                  yönünün tersine döner, iç katın bıraktığı kapıdan (owl_r1.S0_GATE) dışarı çıkar
    S1  R1 → R2   sarmalın açılmış ucu (S1_LOOK = "ladder"; 31 Aralık 2026): turun açık ucundan (88°) çıkan iki zincir
                  R2'nin 90° koyunda dört basamaklı bir "merdivene" açılır: iki zincirin şeker–fosfat omurgası ve
                  aralarındaki baz çiftleri atom atom (owl_s1_ladder.json; PDB 1BNA). Merdiven R1'e doğru büyür; uçtaki
                  nükleotidin 3′ oksijeninden çıkan iz, yazıların arasındaki kapıdan geçip R1'deki nükleotidin fosfatına
                  varır (zincirde sıradaki nükleotit odur).
                  İlk hâl (S1_LOOK = "chain"): tek zincir; R1'deki nükleotidin küçülen beş kopyası turun ucuna bağlanır
    R2            DNA turu 88°–100° arasında açıktır (R2_GAP): 88° ucundan başlar, 100° ucunda biter
    S2  R2 → R3   çift sarmal, turun 100° ucundan R3'ün 90° koyunu geçerek kromatin lifinin ilk nükleozomuna; yol
                  boyunca 1.83 px/Å'dan 0.36 px/Å'a küçülür (baz çifti adımı ve dönüşü aynı kalır)
    R3            kromatin lifi 81°–104° arasında açıktır (R3_GAP)
    S3  R3 → R4   lifin son nükleozomundan küçülen nükleozomlarla zarın altındaki kromatin tabakasına (iki por arası)
    RNA R3 → R4   RNA polimeraz II'nin ipliği R3'ten RNA_GATE_DEG açısında çıkar (yazıların arası); R4'te kromatin
                  alanlarının arasından bir pora gider (yol owl_r4.py'de hesaplanır)

Halkaların yerleşimi korunur: yollar hesaplandıktan sonra yalnız yola düşen küçük kopyalar ve arka plan
öğeleri çıkarılır (sweep); öteki öğelerin yeri ve rastgele dizisi değişmez.

Yalnız standart kütüphane gerekir. Halka modülleri işlevlerin içinde yüklenir (karşılıklı bağımlılık olmasın diye).
"""

import bisect
import math

import owl_core as oc

SEAM_DEG = 90.0
R2_GAP = (88.0, 100.0)              # DNA turunun açık aralığı (°). Tur 90°'de en dıştadır: 100° ucu dışa doğru bakar (S2 oradan
                                    # düz çıkar), 88° ucu neredeyse teğettir (S1 içeriden gelip oraya yatar)
R3_GAP = (81.0, 104.0)              # kromatin lifinin açık aralığı (°)
S0_ARC_R = 150.0                    # S0: iz çemberin içinde bu yarıçapta döner (px; iç katın formül sırasına girmez)
S0_KNOTS = ((-1.0, 15.0), (4.0, 6.5), (18.0, 1.6))   # S0: kapıya dönüş, yumuşak bir dirsek: (yaydan dışa px, kapıdan açı farkı °)
S1_UNITS = 5                        # R1 → R2 zincirindeki nükleotit sayısı
S1_PITCH_A = 7.0                    # zincirde komşu nükleotitler arası (Å; B-DNA'da komşu fosfatlar ~7 Å)
S1_START = (346.0, -1.5)            # zincirin R1 yanındaki ucu: (yarıçap px, kapının ortasından açı farkı °)
S1_GATE_FALLBACK = 99.0             # R1'in yazıları bulunamazsa kapının açısı
S1_LOOKS = ("ladder", "chain")
S1_LOOK = "ladder"                  # "ladder": çift zincir, atom atom (31 Aralık 2026) · "chain": ilk hâl (tek zincir: R1'deki nükleotidin beş kopyası)
S1_LADDER_FILE = "owl_s1_ladder.json"       # sarmalın açılmış ucu: dört baz çifti, atom atom (owl_s1_ladder_make.py; PDB 1BNA)
S1_LADDER_TIP = (360.0, -5.6)       # uçtaki (R1'e en yakın) basamağın merkezi: yarıçap (px), kapıya göre açı (°)
S1_LADDER_LEAN = 12.0               # merdivenin yönü: merkeze doğru yönden bu kadar (°) yatık (ucu kapıya, başı turun ucuna yaklaşır)
S1_LADDER_S = (2.6, 4.2)            # ilk (tura yakın) ve son basamağın ölçeği (px/Å); arası üstel büyür (yaklaşan merdiven)
S2_TAN = (1.00, 0.85)               # Hermite teğet boyu / kiriş (R2 ucu, R3 ucu)
S2_CHUNK = 6                        # sarmal bu kadar baz çiftlik parçalarla çizilir (her parça kendi ölçeğinde)
S3_UNITS = 7                        # R3 → R4 kuyruğundaki nükleozom sayısı
S3_LAND = (95.0, 9.0)               # iniş: bu açıya en yakın iki por arasının ortası; R4'ün iç sınırından derinlik (px)
S3_TAN = (0.95, 0.70)
RNA_GATE_DEG = 190.5                # RNA ipliğinin R3'ten R4'e geçtiği açı ("CHROMATIN" ile "SUBCELLULAR" yazılarının arası)
RNA_PORE_DEG = 171.0                # hedef por: bu açıya en yakın olan (ipliğin yolundaki, dışında sitoplazmaya yer kalan ilk por)
RNA_GRID = 2.5                      # R4'te yol aramasının ızgarası (px)
RNA_IN_NM, RNA_OUT_NM = 70.0, 62.0  # ipliğin porun ekseninde izlediği parça: çekirdek yüzünde sepetin altından, sitoplazma yüzüne (nm)
RNA_SMOOTH = 12                     # yolun basamaklarını yumuşatan geçiş sayısı
RNA_WAVE = (1.5, 5.5, 0.9, 2.9)     # ipliğin kıvrımı: (genlik px, dalga boyu / 2π px) × 2
RNA_COST = {"chromatin": 4.5, "near": 7.0, "clear_px": 11.0}      # yol maliyeti: kromatinin içinden geçmek, engele yakın geçmek
RNA_RIBO = 3                        # sitoplazmada ipliğin üzerindeki ribozom sayısı (polizom)
RNA_RIBO_PITCH_NM = 35.2            # ribozomlar arası (R4'ün polizomlarındaki gibi: iki yarı boy + 5 nm)
RNA_CYTO_OFF_NM = 72.0              # sitoplazmada ipliğin zarın orta eğrisinden uzaklığı (zar ile ER kesesi arasındaki boşluğun ortası)
RNA_TAIL_NM = 55.0                  # son ribozomdan sonra ipliğin sönerek bittiği boy
RNA_SPL = (596.0, 191.0, 0.125)     # RNA ipliği üzerindeki küçük spliceosom: (yarıçap px, açı °, ölçek px/Å)
# RNA R4 → R5 (yalnız R5 çizilirken: RNA5 = True; owl_build ayarlar). İplik R4'te sönmez: zar ile ER kesesi arasındaki
# boşlukta sürer, kesenin ucunu dolanıp dışa döner, sınırı geçer ve R5'te bir ER kesesinin yüzüne oturur (zara bağlı polizom).
RNA5 = False
RNA5_GAP = ((163.0, 14.5), (159.0, 18.0), (156.9, 17.0))      # R4'te boşlukta: (θ, zarın orta eğrisinden uzaklık px)
RNA5_TURN = ((154.9, 771.0), (153.8, 788.0), (153.3, 809.0), (153.0, 829.0))     # kesenin ucunu dolanıp dışa: (θ, yarıçap px)
RNA5_END_DEG = 146.9                # R5'teki kesenin üstünde ipliğin bittiği açı
RNA5_RIBO4 = (0.22, 0.47, 0.71)     # R4'teki uzantıda ek ribozomlar (uzantının yol payı)
RNA5_PITCH_NM = 65.0                # R5'te zara bağlı polizomda ribozom aralığı (seçim)

_C = {}


def reset():
    _C.clear()


def unit2(vx, vy):
    h = math.hypot(vx, vy) or 1.0
    return vx / h, vy / h


def in_gap(a_deg, gap):
    return gap[0] < a_deg % 360.0 < gap[1]


def curve(p0, d0, p1, d1, k0, k1, n=400):
    """Hermite eğrisi (2B, tuval birimi) ve yay boyu tablosu. d0, d1: birim yönler; k0, k1: teğet boyu / kiriş.
    at(σ) → (x, y, akış yönü x, akış yönü y)."""
    ch = math.dist(p0, p1)
    m0, m1 = k0 * ch, k1 * ch
    pts = []
    for i in range(n + 1):
        u = i / n
        u2, u3 = u * u, u * u * u
        a, b, c, e = 2 * u3 - 3 * u2 + 1, u3 - 2 * u2 + u, -2 * u3 + 3 * u2, u3 - u2
        pts.append((a * p0[0] + b * m0 * d0[0] + c * p1[0] + e * m1 * d1[0], a * p0[1] + b * m0 * d0[1] + c * p1[1] + e * m1 * d1[1]))
    cum = [0.0]
    for i in range(n):
        cum.append(cum[-1] + math.dist(pts[i], pts[i + 1]))

    def at(sig):
        sig = max(0.0, min(cum[-1] - 1e-9, sig))
        i = min(n - 1, bisect.bisect_right(cum, sig) - 1)
        f = (sig - cum[i]) / max(1e-12, cum[i + 1] - cum[i])
        tx, ty = unit2(pts[i + 1][0] - pts[i][0], pts[i + 1][1] - pts[i][1])
        return pts[i][0] + (pts[i + 1][0] - pts[i][0]) * f, pts[i][1] + (pts[i + 1][1] - pts[i][1]) * f, tx, ty

    return {"len": cum[-1], "at": at, "pts": pts}


def join(curves):
    """Art arda gelen eğrileri tek yol yap: at(σ) ve toplam boy."""
    starts, total = [], 0.0
    for c in curves:
        starts.append(total)
        total += c["len"]

    def at(sig):
        sig = max(0.0, min(total - 1e-9, sig))
        i = max(0, bisect.bisect_right(starts, sig) - 1)
        return curves[i]["at"](sig - starts[i])

    return {"len": total, "at": at}


# ------------------------------------------------------------------ S2: R2 → R3 (çift sarmal)
def s2():
    """Turun açık (100°) ucundan lifin ilk nükleozomuna. Baz çiftleri yol boyunca kendi ölçeklerinin adımıyla dizilir;
    sıra numaraları turunkilerin devamıdır (dönüş açısı sürer)."""
    if "s2" in _C:
        return _C["s2"]
    import owl_r2 as r2
    import owl_r3 as r3
    LP, FB = r2.lap(), r3.fiber()
    U = r2.folds()["dna_unit"]
    i_a = LP["gap"][1] + 1                                   # turun dikişteki son baz çifti (100° yanı)
    x0, y0, tx, ty, _a = LP["at"](i_a * LP["step"])
    # varış: çizilmeyen ilk nükleozomun giriş ucu. R3 oraya kadar olan bağlayıcıyı (k_start'tan gelen) çizer; sarmal o
    # bağlayıcının ucuna, bağlayıcının geliş yönünde ulaşır
    S = FB["slots"][FB["seam"]["first"]]
    b0, b4 = S["bpc"][0], S["bpc"][4]
    B = (oc.CX + b0[0], oc.CY - b0[1])
    d1 = unit2(b0[0] - b4[0], -(b0[1] - b4[1]))
    C = curve((x0, y0), (-tx, -ty), B, d1, S2_TAN[0], S2_TAN[1])
    L, s_a, s_b = C["len"], LP["s"], FB["s"]
    k = math.log(s_b / s_a)

    def scale(sig):
        return s_a * math.exp(k * sig / L)

    # baz çiftleri: ardışık ikisi arasında yol boyunca tam bir adım (rise_A) kalır; yani ∫ dσ / s(σ) = rise_A.
    # s(σ) = s_a · e^(kσ/L) için kapalı çözüm: e^(qσ) her adımda rise_A · q · s_a kadar artar (q = −k/L)
    q = -k / L
    bp, e, m = [], 1.0, 0
    while True:
        e += U["rise_A"] * q * s_a
        sig = math.log(e) / q
        if sig > L - 0.4 * U["rise_A"] * s_b:
            break
        m += 1
        bp.append((sig, scale(sig), i_a - m))
    _C["s2"] = {"curve": C, "len": L, "A": (x0, y0), "B": B, "i_a": i_a, "bp": bp, "s": (s_a, s_b), "scale": scale,
                "end_gap": L - (bp[-1][0] if bp else 0.0)}
    return _C["s2"]


def s2_folds():
    """S2'nin çizime hazır parçaları: r2.draw_fold'un okuduğu biçimde (piksel, tuval merkezine göre, y yukarı)."""
    if "s2f" in _C:
        return _C["s2f"]
    import owl_r2 as r2
    S2, LP = s2(), r2.lap()
    U = r2.folds()["dna_unit"]
    C, s_a = S2["curve"], LP["s"]
    twist, seq, n_bp = math.radians(LP["twist_deg"]), LP["sequence"], LP["bp"]
    comp = {"A": "T", "T": "A", "G": "C", "C": "G"}

    def one(sig, s, idx):
        x, y, fx, fy = C["at"](sig)
        tcx, tcy = -fx, -fy                                  # turun "saat yönü" teğetinin devamı
        nx, ny = tcy, -tcx                                   # dış normal (tuval, y aşağı)
        c, sn = math.cos(idx * twist), math.sin(idx * twist)
        out = []
        for st in (0, 1):
            base = seq[idx % n_bp] if st == 0 else comp[seq[idx % n_bp]]
            for part, group, off in (("b", U["strand"][st], r2.LAP_OFF[0]), ("s", U["base"][base][st], r2.LAP_OFF[1])):
                pos, mx, my, ats = [], 0.0, 0.0, []
                for (name, el, hx, hy, hz) in group:
                    xh, yh = hx * c - hy * sn, hx * sn + hy * c
                    f = 1.0 / (1.0 - yh * s_a / (r2.CAM * r2.LAP_CAM_R))
                    X = x + nx * xh * s * f + tcx * hz * s
                    Y = y + ny * xh * s * f + tcy * hz * s
                    pos.append((X - oc.CX, oc.CY - Y, yh * s))
                    if part == "s":
                        ats.append((el, pos[-1]))
                    mx += xh
                    my += yh
                m = len(pos)
                mx, my = mx / m, my / m
                rho = math.hypot(mx, my)
                nrm = (nx * mx / rho, -ny * mx / rho, my / rho) if rho > 1e-6 else (0.0, 0.0, 1.0)
                blob = (sum(p[0] for p in pos) / m, sum(p[1] for p in pos) / m, sum(p[2] for p in pos) / m, m, part, nrm, off)
                pair = None
                if part == "b":
                    names = [g[0] for g in group]
                    pair = (pos[names.index("P")], pos[names.index("C4'")])
                out.append((st, blob, ats, pair))

        def put(h):                                          # basamaklı görünüş için: sarmal eksenindeki bir nokta (Å) → çizim
            xh, yh = h[0] * c - h[1] * sn, h[0] * sn + h[1] * c
            f = 1.0 / (1.0 - yh * s_a / (r2.CAM * r2.LAP_CAM_R))
            X = x + nx * xh * s * f + tcx * h[2] * s
            Y = y + ny * xh * s * f + tcy * h[2] * s
            return (X - oc.CX, oc.CY - Y, yh * s)

        b0 = seq[idx % n_bp]
        e0, e1, tj, p0, p1 = r2.rung_unit(b0)
        return out, (put(e0), put(e1), tj, b0, comp[b0]), [(put(p0), 0), (put(p1), 1)]

    items = [(0.0, s_a, S2["i_a"], True)] + [(sg, s, i, False) for (sg, s, i) in S2["bp"]]
    recs = [(it, one(it[0], it[1], it[2])) for it in items]
    folds = []
    for j in range(0, len(recs), S2_CHUNK):
        blobs, atoms, tr, own_s, rungs, beads = [], [], ([], []), [], [], []
        for q, (it, (rec, rung, bead)) in enumerate(recs[j:j + S2_CHUNK + 1]):   # +1: sonraki parçanın ilk baz çifti (iz kopmasın)
            own = q < S2_CHUNK and not it[3]
            if own:
                own_s.append(it[1])
                rungs.append(rung)
                beads += bead
            for (st, blob, ats, pair) in rec:
                if own:
                    kb = len(blobs)
                    blobs.append(blob)
                    atoms += [(el, p[0], p[1], p[2], kb) for (el, p) in ats]
                if pair:
                    tr[st].append(pair)
        if not blobs:
            continue
        s_mean = math.exp(sum(math.log(v) for v in own_s) / len(own_s))
        trace = [[p for pair in tr[0] for p in pair], [p for pair in reversed(tr[1]) for p in pair]]
        folds.append({"s": s_mean, "n_bp": len(own_s),
                      "rungs": rungs, "beads": beads,       # basamaklı görünüş (owl_r2.draw_rungs); ilk görünüş bunları okumaz
                      "fold": {"kind": "dna", "closed": False, "blobs": blobs, "atoms": atoms, "trace": trace, "lig": [],
                               "name": "DNA (R2 \u2192 R3)", "pdb": "1BNA"}})
    _C["s2f"] = folds
    return folds


# ------------------------------------------------------------------ S3: R3 → R4 (küçülen nükleozomlar)
def s3():
    """Lifin açık ucundan zarın altındaki kromatin tabakasına: küçülen nükleozomlar. İlki, çizilmeyen son
    nükleozomun yerinde durur (R3 ona gelen bağlayıcıyı çizer); ötekiler yol boyunca geometrik olarak küçülür:
    lifin ölçeğinden (0.36 px/Å) R4'ün iniş yerindeki ölçeğine."""
    if "s3" in _C:
        return _C["s3"]
    import owl_r3 as r3
    import owl_r4 as r4
    FB = r3.fiber()
    c1, c0 = FB["slots"][FB["seam"]["last"]]["c"], FB["slots"][FB["seam"]["k_end"]]["c"]
    C0 = (oc.CX + c1[0], oc.CY - c1[1])
    d0 = unit2(c1[0] - c0[0], -(c1[1] - c0[1]))              # lifin akış yönü (saat yönünün tersine)
    P = sorted(r4.pores(), key=lambda p: p["th"])
    pairs = [(a, b) for a, b in zip(P, P[1:]) if 0.0 < b["th"] - a["th"] < 30.0]
    pa, pb = min(pairs, key=lambda ab: abs(0.5 * (ab[0]["th"] + ab[1]["th"]) - S3_LAND[0]))
    th_l = 0.5 * (pa["th"] + pb["th"])
    r_l = oc.inner(4) + S3_LAND[1]
    D = oc.pol(r_l, th_l)
    a = math.radians(th_l)
    tac = (math.sin(a), -math.cos(a))                        # saat yönünün tersine teğet (tuval, y aşağı)
    rad = (math.cos(a), math.sin(a))
    d1 = unit2(tac[0] + 0.22 * rad[0], tac[1] + 0.22 * rad[1])
    C = curve(C0, d0, D, d1, S3_TAN[0], S3_TAN[1])
    L = C["len"]
    s0, s1 = FB["s"], r4.scale(r_l) / 10.0
    n = S3_UNITS
    rho = (s1 / s0) ** (1.0 / n)
    sc = [s0 * rho ** k for k in range(n + 1)]
    d = [r3.FIBER_REPEAT * math.sqrt(sc[k - 1] * sc[k]) for k in range(2, n + 1)]      # birim 1 → 2, 2 → 3, …
    q = (L - 1.0) / sum(d)                                   # aralıklar yolun boyuna oturtulur
    units, sig = [], 0.0
    for k in range(1, n + 1):
        if k > 1:
            sig += d[k - 2] * q
        x, y, fx, fy = C["at"](sig)
        units.append({"sig": sig, "x": x, "y": y, "f": (fx, fy), "s": sc[k], "disc": FB["disc_px"] * sc[k] / s0})
    _C["s3"] = {"curve": C, "len": L, "C": C0, "D": D, "th": th_l, "r": r_l, "units": units, "s": (s0, s1), "fit": q,
                "pores": (pa["th"], pb["th"])}
    return _C["s3"]


# ------------------------------------------------------------------ S1: R1 → R2 (nükleotit zinciri)
def r1_anchor():
    """R1'e bağlantı tek yerden: nükleotit öğesi (DAMP), fosforunun ve 3' oksijeninin tuvaldeki yeri, kapının açısı.
    R1'in başka bir sürümünde öğe ya da etiket yoksa eksik alanlar None döner; iplik o zaman sınırda sönerek biter."""
    if "r1" in _C:
        return _C["r1"]
    import owl_r1 as r1
    out = {"item": None, "P": None, "O3": None, "gate": S1_GATE_FALLBACK, "mol": None}
    try:
        L = r1.layout()
        it = next((i for i in L["items"] if i["key"] == "DAMP" and i["tier"] == "main"), None)
        mol = r1.molecules().get("DAMP")
    except Exception:
        it, mol = None, None
    if it and mol:
        at = mol["atoms"]
        ip = next((i for i, a in enumerate(at) if a["el"] == "P"), None)
        io = None
        for i, a in enumerate(at):                           # 3' hidroksili: bir karbona ve bir hidrojene bağlı oksijen
            if a["el"] != "O" or ip is None or math.dist(a["p"], at[ip]["p"]) < 1.9:
                continue
            nc = sum(1 for b in at if b["el"] == "C" and math.dist(a["p"], b["p"]) < 1.6)
            nh = sum(1 for b in at if b["el"] == "H" and math.dist(a["p"], b["p"]) < 1.2)
            if nc == 1 and nh == 1:
                io = i
        if ip is not None and io is not None:
            R = it["rot"]

            def view(p):
                return r1._mul(R, p) if R is not None else tuple(p)

            def canvas(p):
                q = view(p)
                return (it["ox"] + it["s"] * (q[0] * it["et"][0] + q[1] * it["er"][0]),
                        it["oy"] + it["s"] * (q[0] * it["et"][1] + q[1] * it["er"][1]))

            out.update(item=it, mol=mol, P=canvas(at[ip]["p"]), O3=canvas(at[io]["p"]), iP=ip, iO3=io, view=view)
        try:
            zs = {z["key"]: z for z in r1.label_zones()}
            z = zs.get("r1-DAMP")
            if z:
                lo = z["a"][0] % 360.0
                prev = [w["a"][1] % 360.0 for w in zs.values() if w is not z and abs(w["r"][0] - z["r"][0]) < 6.0 and 0.0 < lo - w["a"][1] % 360.0 < 25.0]
                if prev:
                    out["gate"] = 0.5 * (lo + max(prev))
                    out["gate_width"] = lo - max(prev)
        except Exception:
            pass
    _C["r1"] = out
    return out


def s0():
    """Merkezdeki DNA parçasının 5′ ucundan R1'deki nükleotidin 3′ oksijenine giden iz (yoksa çemberin kenarında söner).
    Merkez DNA'nın karbonu değilse None."""
    if "s0" in _C:
        return _C["s0"]
    import owl_r0 as r0
    out = None
    if r0.BONDS and r0.CENTER == "DNA":
        import owl_r0c as r0c
        import owl_r1 as r1
        A = r1_anchor()
        x0, y0, k0 = r0c.thread_start()
        r_s, a_s = oc.to_polar(x0, y0)
        gate = r1.S0_GATE[0]
        r_arc = min(S0_ARC_R, r_s - 2.0)
        knots = [(x0, y0), oc.pol(r_arc + 0.35 * (r_s - r_arc), a_s - 7.0), oc.pol(r_arc, 0.5 * (a_s + gate + S0_KNOTS[0][1]))]
        knots += [oc.pol(r_arc + dr, gate + da) for dr, da in S0_KNOTS]
        if A["O3"]:
            r_e, a_e = oc.to_polar(*A["O3"])
            lo, hi = r1.band_limits("in")                  # iç katı kapının açısında dümdüz geçer, sonra nükleotide döner
            knots += [oc.pol(lo + 8.0, gate), oc.pol(hi - 12.0, gate + 0.3), oc.pol(r_e - 7.0, a_e + 0.45 * (gate - a_e)), A["O3"]]
        segs = []
        for i in range(len(knots) - 1):
            p, q = knots[i], knots[i + 1]
            dp = unit2(q[0] - knots[max(0, i - 1)][0], q[1] - knots[max(0, i - 1)][1])
            dq = unit2(knots[min(len(knots) - 1, i + 2)][0] - p[0], knots[min(len(knots) - 1, i + 2)][1] - p[1])
            segs.append(curve(p, dp, q, dq, 0.35, 0.35, n=80))
        out = {"trail": join(segs), "start": (x0, y0), "start_scale": k0, "anchor": A, "knots": knots, "gate": gate}
    _C["s0"] = out
    return out


def s1():
    """Turun açık (88°) ucundan R1'e doğru büyüyen nükleotit zinciri ve R1'deki nükleotide uzanan iz."""
    if "s1" in _C:
        return _C["s1"]
    import owl_r2 as r2
    LP = r2.lap()
    A = r1_anchor()
    i_b = LP["gap"][0] - 1                                   # turun dikişteki ilk baz çifti (88° yanı)
    x1, y1, tx, ty, _a = LP["at"](i_b * LP["step"])
    g = LP["geo"]
    ends = [(g["P"][st][i_b][0] * LP["s"], g["P"][st][i_b][1] * LP["s"]) for st in (0, 1)]
    E = min(ends, key=lambda p: math.hypot(p[0] - oc.CX, p[1] - oc.CY))      # iç yandaki zincirin fosfatı
    th0 = A["gate"] + S1_START[1]
    Q0 = oc.pol(S1_START[0], th0)
    a = math.radians(th0)
    d0 = unit2(math.cos(a) + 0.35 * math.sin(a), math.sin(a) - 0.35 * math.cos(a))        # dışa ve biraz saat yönünün tersine
    C = curve(Q0, d0, E, (-tx, -ty), 0.75, 0.80)
    L = C["len"]
    lo, hi = 1.0001, 2.0                                     # büyüme katı: birimlerin toplam boyu yolun boyuna eşit olsun
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        tot = sum(S1_PITCH_A * LP["s"] * mid ** k for k in range(1, S1_UNITS + 1))
        lo, hi = (mid, hi) if tot < L else (lo, mid)
    grow = 0.5 * (lo + hi)
    units, back = [], 0.0
    for k in range(1, S1_UNITS + 1):                         # k = 1 tura en yakın (en küçük) birim
        s = LP["s"] * grow ** k
        ln = S1_PITCH_A * s
        x, y, fx, fy = C["at"](L - back - 0.5 * ln)
        units.append({"x": x, "y": y, "f": (fx, fy), "s": s, "len": ln})
        back += ln
    # iz: en büyük birimin gerisinden kapıya, kapıdan R1'deki nükleotidin fosforuna (yoksa sınırın içinde sönerek biter)
    r_b = oc.outer(1)
    G1 = oc.pol(r_b - 6.0, A["gate"])
    lad = _s1_ladder(A, LP, ends) if S1_LOOK == "ladder" else None
    Q_tr = lad["tip"] if lad else Q0                         # merdivende iz, uçtaki nükleotidin O3′ atomundan çıkar
    if A["P"]:
        rp, ap = oc.to_polar(*A["P"])
        G2 = oc.pol(min(r_b - 22.0, rp + 14.0), A["gate"] + 0.25 * (ap - A["gate"]))
        knots = [Q_tr, G1, G2, A["P"]]
    else:
        knots = [Q_tr, G1, oc.pol(r_b - 30.0, A["gate"])]
    segs = []
    for i in range(len(knots) - 1):
        p, q = knots[i], knots[i + 1]
        dp = unit2(q[0] - knots[max(0, i - 1)][0], q[1] - knots[max(0, i - 1)][1])
        dq = unit2(knots[min(len(knots) - 1, i + 2)][0] - p[0], knots[min(len(knots) - 1, i + 2)][1] - p[1])
        segs.append(curve(p, dp, q, dq, 0.35, 0.35, n=60))
    _C["s1"] = {"curve": C, "len": L, "E": E, "Q0": Q0, "units": units, "grow": grow, "trail": join(segs), "anchor": A,
                "i_b": i_b, "ladder": lad}
    return _C["s1"]


_LAD = {}


def ladder_mol():
    """Sarmalın açılmış ucu: dört baz çifti, atom atom (owl_s1_ladder.json; bir kez okunur)."""
    if "mol" not in _LAD:
        import json
        import os
        with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), S1_LADDER_FILE), encoding="utf-8") as f:
            _LAD["mol"] = json.load(f)["ladder"]
    return _LAD["mol"]


def _s1_ladder(A, LP, ends):
    """Merdiven hâlindeki S1: her atomun tuvaldeki yeri ve ölçeği.
    Merdiven düz bir eksen boyunca uzanır ve R1'e doğru üstel büyür (yaklaşan merdiven). Baz çiftleri (bazlar ve C1′)
    kendi basamaklarının ölçeğinde, biçimleri bozulmadan çizilir; şeker–fosfat atomlarının yeri eksen boyunca akıcı
    büyür (zincir kopmaz). Atomların kendi nokta bulutları her zaman bozulmadan, bulundukları yerin ölçeğinde çizilir."""
    mol = ladder_mol()
    atoms, n, st = mol["atoms"], mol["rungs"], mol["sites"]
    mid = lambda k, j: 0.5 * (atoms[st["a"]["C1"][k]]["p"][j] + atoms[st["b"]["C1"][k]]["p"][j])
    Yk, Zk = [mid(k, 1) for k in range(n)], [mid(k, 2) for k in range(n)]
    s_lo, s_hi = S1_LADDER_S
    kap = math.log(s_hi / s_lo) / (Yk[-1] - Yk[0])
    sc = lambda Y: s_hi * math.exp(kap * (Y - Yk[-1]))
    th = A["gate"] + S1_LADDER_TIP[1]
    Ct = oc.pol(S1_LADDER_TIP[0], th)
    a = math.radians(th - S1_LADDER_LEAN)
    d = (-math.cos(a), -math.sin(a))                         # Y: merdiven boyunca, uca (merkeze doğru)
    e = (-d[1], d[0])                                        # X: A zincirinden B'ye (resim aynalanmaz)
    axis = lambda Y: (Ct[0] + d[0] * (sc(Y) - s_hi) / kap, Ct[1] + d[1] * (sc(Y) - s_hi) / kap)
    slope = (Zk[-1] - Zk[0]) / (Yk[-1] - Yk[0])
    xy, scale, depth = [], [], []
    for at in atoms:
        X, Y, Z = at["p"]
        if at["part"] == "baz" or at["name"].endswith(":C1'"):
            k = at["k"]
            c, s = axis(Yk[k]), sc(Yk[k])
            xy.append((c[0] + s * (X * e[0] + (Y - Yk[k]) * d[0]), c[1] + s * (X * e[1] + (Y - Yk[k]) * d[1])))
        else:
            c, s = axis(Y), sc(Y)
            xy.append((c[0] + s * X * e[0], c[1] + s * X * e[1]))
        scale.append(s)
        depth.append(Z - slope * Y)                          # derinlik: basamağın kendi düzeyine göre (merdivenin eğimi düşülür)
    # turun iki zincirinin ucu merdivenin iki zincirine bağlanır: A'nın 5′ ucundaki fosfata ve B'nin 3′ ucundaki O3′'ye
    i_b, j_b = LP["gap"][0] - 1, LP["gap"][1]
    pa, pb = LP["at"](i_b * LP["step"]), LP["at"](j_b * LP["step"])
    leave = unit2(pb[0] - pa[0], pb[1] - pa[1])              # turun ucundan açıklığa doğru
    heads = (xy[st["a"]["cap"]], xy[st["b"]["O3"][0]])
    order = min(((0, 1), (1, 0)), key=lambda o: math.dist(ends[o[0]], heads[0]) + math.dist(ends[o[1]], heads[1]))
    links = [curve(ends[order[j]], leave, heads[j], d, 0.30, 0.45, n=80) for j in (0, 1)]
    return {"mol": mol, "xy": xy, "scale": scale, "depth": depth, "e": e, "d": d, "centres": [axis(Y) for Y in Yk],
            "rung_scale": [sc(Y) for Y in Yk], "tip": xy[st["a"]["O3"][n - 1]], "stub": xy[st["b"]["cap"]], "links": links,
            "hb": [(xy[i], xy[j], sc(Yk[k])) for i, j, k in mol["hbonds"]]}



# ------------------------------------------------------------------ RNA ipliği: R4'te pora giden yol
def rna4():
    """RNA ipliğinin R4'teki yolu (R3'teki ucundan sitoplazmaya). Üç parça:
        nuc    çekirdeğin içinde: R3'ün sınırındaki kapıdan, kromatin alanlarının arasındaki boşluklardan hedef porun
               önüne. Izgara üzerinde en ucuz yol (A*): boşluk ucuz, kromatinin içi pahalı (gerekirse dar bir yerinden
               geçer; R4 orada ipliğe yer açar), zar, yazılar ve çekirdek içi makineler kapalı.
        pore   porun ekseni boyunca düz: sepetin altından sitoplazma yüzüne
        cyto   sitoplazmada: zar ile ER kesesi arasındaki boşlukta, üzerinde RNA_RIBO ribozom; ucu sönerek biter
    Döner: None (R3'te kapı yoksa) ya da {"nuc", "pore", "cyto": [(x, y)], "ribo": [(x, y, px/nm)], "tgt", ...}."""
    if "rna4" in _C:
        return _C["rna4"]
    import heapq
    import owl_grid as grid
    import owl_r1 as r1
    import owl_r3 as r3
    import owl_r4 as r4
    FB = r3.fiber()
    if not FB.get("spl"):
        _C["rna4"] = None
        return None
    L4, P = r4.layout(), r4.pores()
    tgt = min(P, key=lambda q: abs(q["th"] - RNA_PORE_DEG))
    nrm, s_p = tgt["n"], tgt["s"]
    sx, sy = FB["rna"][-1]
    entry = (tgt["x"] - nrm[0] * RNA_IN_NM * s_p, tgt["y"] - nrm[1] * RNA_IN_NM * s_p)
    zones = grid.label_zones() + r4.label_zones() + r3.label_zones()
    MC = r3.machines()
    minis = [(m["x"], m["y"], 0.5 * MC[m["key"]]["size_A"] * m["s_a"] + 4.0) for m in L4["minis"]]
    step = RNA_GRID
    x0, x1 = min(sx, entry[0]) - 90.0, max(sx, entry[0]) + 90.0
    y0, y1 = min(sy, entry[1]) - 50.0, max(sy, entry[1]) + 50.0
    nx, ny = int((x1 - x0) / step) + 1, int((y1 - y0) / step) + 1
    lim_nm = 0.5 * r4.PNS_NM + r4.LAMINA_NM + 10.0
    HARD, CHROM = 2, 1
    code = [[0] * nx for _ in range(ny)]
    for j in range(ny):
        for i in range(nx):
            x, y = x0 + i * step, y0 + j * step
            r, th = oc.to_polar(x, y)
            if r < r4.R_IN - 3.0 or r > r4.R_OUT - 4.0 or r4.side(x, y) > -lim_nm or r1.in_zone(zones, x, y, 6.0) \
                    or any((x - mx) ** 2 + (y - my) ** 2 < mr * mr for (mx, my, mr) in minis):
                code[j][i] = HARD
            elif r4.chrom(r, th, x, y)[1] > 0.0:
                code[j][i] = CHROM
    nb = [(1, 0, 1.0), (-1, 0, 1.0), (0, 1, 1.0), (0, -1, 1.0), (1, 1, 1.414), (1, -1, 1.414), (-1, 1, 1.414), (-1, -1, 1.414)]
    INF = 1e18
    clear = [[INF] * nx for _ in range(ny)]                   # engele (kromatin ya da kapalı) uzaklık, px
    q = [(0.0, i, j) for j in range(ny) for i in range(nx) if code[j][i]]
    for (_d, i, j) in q:
        clear[j][i] = 0.0
    heapq.heapify(q)
    cap = RNA_COST["clear_px"] + 3.0
    while q:
        d, i, j = heapq.heappop(q)
        if d > clear[j][i] or d > cap:
            continue
        for di, dj, w in nb:
            a, b = i + di, j + dj
            if 0 <= a < nx and 0 <= b < ny and d + w * step < clear[b][a]:
                clear[b][a] = d + w * step
                heapq.heappush(q, (clear[b][a], a, b))

    def cell(x, y):
        return max(0, min(nx - 1, int(round((x - x0) / step)))), max(0, min(ny - 1, int(round((y - y0) / step))))

    (si, sj), (ti, tj) = cell(sx, sy), cell(*entry)
    a0 = math.radians(oc.to_polar(sx, sy)[1])
    for k in range(0, 4):                                    # ipliğin R3'teki ucu sınırın içindedir: ilk hücreler açılır
        i, j = cell(sx + math.cos(a0) * k * step, sy + math.sin(a0) * k * step)
        if code[j][i] == HARD:
            code[j][i] = 0
    if code[tj][ti] == HARD:
        code[tj][ti] = 0
    best, prev, pq = {(si, sj): 0.0}, {}, [(0.0, si, sj)]
    found = False
    while pq:
        _f, i, j = heapq.heappop(pq)
        if (i, j) == (ti, tj):
            found = True
            break
        g = best[(i, j)]
        for di, dj, w in nb:
            a, b = i + di, j + dj
            if not (0 <= a < nx and 0 <= b < ny) or code[b][a] == HARD:
                continue
            if code[b][a] == CHROM:
                cost = w * RNA_COST["chromatin"]
            else:
                cost = w * (1.0 + RNA_COST["near"] * max(0.0, 1.0 - min(clear[b][a], cap) / RNA_COST["clear_px"]) ** 2)
            if g + cost < best.get((a, b), INF):
                best[(a, b)] = g + cost
                prev[(a, b)] = (i, j)
                heapq.heappush(pq, (g + cost + math.hypot(a - ti, b - tj), a, b))
    if not found:
        _C["rna4"] = None
        return None
    cells = [(ti, tj)]
    while cells[-1] != (si, sj):
        cells.append(prev[cells[-1]])
    cells.reverse()
    raw = [(sx, sy)] + [(x0 + i * step, y0 + j * step) for i, j in cells[1:-1]] + [entry]
    n_chrom = sum(1 for (i, j) in cells if code[j][i] == CHROM)
    for _ in range(RNA_SMOOTH):                              # basamakları yumuşat (uçlar yerinde kalır)
        raw = [raw[0]] + [(0.25 * a[0] + 0.5 * b[0] + 0.25 * c[0], 0.25 * a[1] + 0.5 * b[1] + 0.25 * c[1])
                          for a, b, c in zip(raw, raw[1:], raw[2:])] + [raw[-1]]

    def resample(pts, d):
        cum = [0.0]
        for a, b in zip(pts, pts[1:]):
            cum.append(cum[-1] + math.dist(a, b))
        m, out = max(1, int(cum[-1] / d)), []
        for k in range(m + 1):
            sg = cum[-1] * k / m
            i = min(len(pts) - 2, bisect.bisect_right(cum, sg) - 1)
            f = (sg - cum[i]) / max(1e-9, cum[i + 1] - cum[i])
            out.append((pts[i][0] + (pts[i + 1][0] - pts[i][0]) * f, pts[i][1] + (pts[i + 1][1] - pts[i][1]) * f))
        return out, cum[-1]

    nuc, len_nuc = resample(raw, 2.0)
    wav = []                                                 # hafif kıvrım (RNA düz bir çizgi değildir); uçlarda sıfıra iner
    for k, (x, y) in enumerate(nuc):
        a, b = nuc[max(0, k - 1)], nuc[min(len(nuc) - 1, k + 1)]
        tx, ty = unit2(b[0] - a[0], b[1] - a[1])
        sg = 2.0 * k
        w = (RNA_WAVE[0] * math.sin(sg / RNA_WAVE[1] + 1.3) + RNA_WAVE[2] * math.sin(sg / RNA_WAVE[3] + 4.1)) \
            * min(1.0, sg / 14.0) * min(1.0, (len_nuc - sg) / 14.0)
        wav.append((x - ty * w, y + tx * w))
    nuc = wav
    out0 = (tgt["x"] + nrm[0] * RNA_OUT_NM * s_p, tgt["y"] + nrm[1] * RNA_OUT_NM * s_p)
    pore, len_pore = resample([entry, out0], 2.0)
    # sitoplazma: pordan çıkan iplik zar boyunca (saat yönünün tersine) döner; zardan RNA_CYTO_OFF_NM uzakta ilerler
    tac = (-tgt["t"][0], -tgt["t"][1]) if (tgt["t"][0] * -math.sin(math.radians(tgt["th"])) + tgt["t"][1] * math.cos(math.radians(tgt["th"]))) > 0.0 else tgt["t"]
    run = (RNA_RIBO * RNA_RIBO_PITCH_NM + RNA_TAIL_NM) * s_p
    k1 = (tgt["x"] + nrm[0] * RNA_CYTO_OFF_NM * s_p + tac[0] * 0.42 * run, tgt["y"] + nrm[1] * RNA_CYTO_OFF_NM * s_p + tac[1] * 0.42 * run)
    k2 = (tgt["x"] + nrm[0] * (RNA_CYTO_OFF_NM + 6.0) * s_p + tac[0] * run, tgt["y"] + nrm[1] * (RNA_CYTO_OFF_NM + 6.0) * s_p + tac[1] * run)
    c1 = curve(out0, nrm, k1, tac, 0.55, 0.55, n=60)
    c2 = curve(k1, tac, k2, unit2(tac[0] + 0.12 * nrm[0], tac[1] + 0.12 * nrm[1]), 0.33, 0.33, n=40)
    way = join([c1, c2])
    cyto = [way["at"](way["len"] * k / max(1, int(way["len"] / 1.9)))[:2] for k in range(max(1, int(way["len"] / 1.9)) + 1)]
    ribo = []
    for k in range(RNA_RIBO):
        sg = min(way["len"] - 1.0, (0.62 + k) * RNA_RIBO_PITCH_NM * s_p + 0.35 * RNA_OUT_NM * s_p)
        x, y, _fx, _fy = way["at"](sg)
        ribo.append((x, y, r4.scale(math.hypot(x - oc.CX, y - oc.CY)), sg / way["len"]))
    _C["rna4"] = {"nuc": nuc, "pore": pore, "cyto": cyto, "ribo": ribo, "tgt": tgt, "entry": entry, "exit": out0,
                  "len": {"nuc": len_nuc, "pore": len_pore, "cyto": way["len"]}, "cells_in_chromatin": n_chrom,
                  "cells": len(cells), "grid": (nx, ny, step)}
    return _C["rna4"]


def rna5():
    """RNA ipliğinin R4'ten R5'e uzantısı (RNA5 açıkken). Döner: None ya da
    {"ext": R4'teki uzantı [(x, y)], "r5": R5'teki parça [(x, y)], "ribo4": [(x, y, px/nm)], "ribo5": [(x, y, px/nm)]}."""
    if "rna5" in _C:
        return _C["rna5"]
    R = rna4() if RNA5 else None
    if not R:
        _C["rna5"] = None
        return None
    import owl_r4 as r4
    import owl_r5 as r5
    sheet = r5.cyto()["sheets"][r5.RNA_SHEET]

    def face(th):
        """Kesenin çekirdeğe bakan yüzünde, ribozomların dizildiği yer (tuval)."""
        r = r5.shell_r(th, r5.NUC_RADIUS_NM + sheet["off"])
        sc = r5.scale(r)
        return oc.pol(r - (0.5 * r5.ER_LUMEN_NM * sc + 0.5 * r5.RIBO_NM * sc + 1.2), th)

    th_land = RNA5_TURN[-1][0] - 0.45
    knots = [R["cyto"][-1]] + [r4._off_point(th, off)[:2] for (th, off) in RNA5_GAP] + [oc.pol(r, th) for (th, r) in RNA5_TURN] + [face(th_land)]
    raw = []
    for a, b in zip(knots, knots[1:]):
        m = max(2, int(math.dist(a, b) / 3.0))
        raw += [(a[0] + (b[0] - a[0]) * i / m, a[1] + (b[1] - a[1]) * i / m) for i in range(m)]
    n_fix = len(raw)
    th = th_land
    while th > RNA5_END_DEG:
        raw.append(face(th))
        th -= 0.2
    for _ in range(14):                                      # köşeleri yumuşat (uçlar ve kesenin üstündeki parça yerinde kalır)
        raw = [raw[0]] + [(0.25 * a[0] + 0.5 * b[0] + 0.25 * c[0], 0.25 * a[1] + 0.5 * b[1] + 0.25 * c[1]) if i < n_fix + 6 else b
                          for i, (a, b, c) in enumerate(zip(raw, raw[1:], raw[2:]), start=1)] + [raw[-1]]
    cum = [0.0]
    for a, b in zip(raw, raw[1:]):
        cum.append(cum[-1] + math.dist(a, b))
    m = max(1, int(cum[-1] / 2.0))
    path = []
    for k in range(m + 1):
        sg = cum[-1] * k / m
        i = min(len(raw) - 2, bisect.bisect_right(cum, sg) - 1)
        f = (sg - cum[i]) / max(1e-9, cum[i + 1] - cum[i])
        path.append((raw[i][0] + (raw[i + 1][0] - raw[i][0]) * f, raw[i][1] + (raw[i + 1][1] - raw[i][1]) * f))
    r_b = oc.outer(4)
    cut = next((i for i, (x, y) in enumerate(path) if math.hypot(x - oc.CX, y - oc.CY) >= r_b), len(path) - 1)
    ext, part5 = path[:cut + 1], path[cut:]
    ribo4 = []
    for u in RNA5_RIBO4:
        x, y = ext[int(u * (len(ext) - 1))]
        ribo4.append((x, y, r4.scale(math.hypot(x - oc.CX, y - oc.CY))))
    ribo5, acc, nxt = [], 0.0, None
    land = next((i for i, (x, y) in enumerate(part5) if oc.to_polar(x, y)[1] <= th_land + 0.3 and math.hypot(x - oc.CX, y - oc.CY) > r_b + 30.0), len(part5) - 1)
    for i in range(land, len(part5) - 2):
        x, y = part5[i]
        sc = r5.scale(math.hypot(x - oc.CX, y - oc.CY))
        if nxt is None or acc >= nxt:
            ribo5.append((x, y, sc))
            acc, nxt = 0.0, max(3.4, RNA5_PITCH_NM * sc)
        acc += 2.0
    _C["rna5"] = {"ext": ext, "r5": part5, "ribo4": ribo4, "ribo5": ribo5, "land": land, "len": (2.0 * len(ext), 2.0 * len(part5))}
    return _C["rna5"]


# ------------------------------------------------------------------ yolların kapladığı yer
def corridor(name):
    """Bir ipliğin kapladığı yer: [(x, y, yarıçap)] (tuval birimi)."""
    key = "cor-" + name
    if key in _C:
        return _C[key]
    out = []
    if name == "S2":
        S = s2()
        sig = 0.0
        while sig <= S["len"]:
            x, y, _fx, _fy = S["curve"]["at"](sig)
            out.append((x, y, 10.8 * S["scale"](sig) + 6.0))
            sig += 5.0
    elif name == "S3":
        S = s3()
        for u in S["units"]:
            out.append((u["x"], u["y"], 0.5 * u["disc"] + 4.0))
        sig = 0.0
        while sig <= S["len"]:
            x, y, _fx, _fy = S["curve"]["at"](sig)
            out.append((x, y, 5.0))
            sig += 5.0
    elif name == "RNA3":                                     # R3'te: ipliğin yeni yolu ve üzerindeki küçük spliceosom
        import owl_r3 as r3
        FB = r3.fiber()
        if FB["spl"]:
            out.append((FB["spl"]["ox"], FB["spl"]["oy"], FB["spl"]["r_item"] + 3.0))
            out += [(x, y, 4.5) for (x, y) in FB["rna"][::2]]
    elif name == "RNA4n":                                    # R4'te çekirdeğin içi: kromatin ipliğe yer açar
        R = rna4()
        if R:
            out += [(x, y, 5.0) for (x, y) in R["nuc"][::2] + R["pore"][::2]]
    elif name == "RNA4c":                                    # R4'te sitoplazma: serbest ribozomlar ipliğin ribozomlarına yer açar
        R = rna4()
        if R:
            out += [(x, y, 0.5 * 30.2 * s + 2.5) for (x, y, s, _u) in R["ribo"]]
            out += [(x, y, 3.0) for (x, y) in R["cyto"][::3]]
            X = rna5()                                       # R5'e uzanan parça (yalnız R5 çizilirken)
            if X:
                out += [(x, y, 0.5 * 30.2 * s + 2.5) for (x, y, s) in X["ribo4"]]
                out += [(x, y, 3.4) for (x, y) in X["ext"][::2]]
    elif name == "S0":
        S = s0()
        if S:
            sig = 0.0
            while sig <= S["trail"]["len"]:
                x, y, _fx, _fy = S["trail"]["at"](sig)
                out.append((x, y, 4.0))
                sig += 5.0
    elif name == "S1":
        S = s1()
        lad = S["ladder"]
        if lad:                                              # merdiven: her ağır atomun çevresi ve tura bağlantılar
            for a, (x, y), sc in zip(lad["mol"]["atoms"], lad["xy"], lad["scale"]):
                if a["el"] != "H":
                    out.append((x, y, 2.0 * sc + 4.5))
            for c in lad["links"]:
                sig = 0.0
                while sig <= c["len"]:
                    out.append(c["at"](sig)[:2] + (4.0,))
                    sig += 5.0
        for u in (() if lad else S["units"]):
            for t in (-0.3, 0.0, 0.3):
                out.append((u["x"] + t * u["len"] * u["f"][0], u["y"] + t * u["len"] * u["f"][1], 5.2 * u["s"] + 5.0))
        sig = 0.0
        while sig <= S["trail"]["len"]:
            x, y, _fx, _fy = S["trail"]["at"](sig)
            out.append((x, y, 4.0))
            sig += 5.0
    _C[key] = out
    return out


def hit(x, y, rad, discs):
    return any((x - dx) ** 2 + (y - dy) ** 2 < (rad + dr) ** 2 for (dx, dy, dr) in discs)


def sweep(L, discs, sec=True, n_amb_lists=("crowd",)):
    """Bir halkanın hazır yerleşiminden ipliklerin yoluna düşenleri çıkar (yerinde). Öteki öğelere dokunulmaz.
    sec=False: küçük kopyalara dokunulmaz (onları halka kendisi taşır). Döner: çıkarılanların dökümü."""
    gone = {"sec": [], "amb": 0, "crowd": 0, "small": 0, "ions": 0, "haze": 0}
    keep = []
    for it in L["items"]:
        if sec and it["tier"] == "sec" and hit(it["ox"], it["oy"], it.get("R", it["r_item"]), discs):
            gone["sec"].append(it["key"])
            continue
        if it["tier"] == "amb" and hit(it["ox"], it["oy"], 0.8 * it["r_item"], discs):
            gone["amb"] += 1
            continue
        keep.append(it)
    L["items"][:] = keep
    if "crowd" in L:
        k0 = len(L["crowd"])
        L["crowd"][:] = [c for c in L["crowd"] if not hit(c["x"], c["y"], max(p[2] for p in c["parts"]), discs)]
        gone["crowd"] = k0 - len(L["crowd"])
    for name, rad in (("small", 3.0), ("ions", 2.0)):
        if name in L and L[name]:
            k0 = len(L[name])
            L[name][:] = [q for q in L[name] if not hit(q["x"], q["y"], rad, discs)]
            gone[name] = k0 - len(L[name])
    if "haze" in L:
        k0 = len(L["haze"])
        L["haze"][:] = [h for h in L["haze"] if not hit(h[0], h[1], 0.0, discs)]
        gone["haze"] = k0 - len(L["haze"])
    sec = {}
    for it in L["items"]:
        if it["tier"] == "sec":
            sec[it["key"]] = sec.get(it["key"], 0) + 1
    L["n_sec"] = sum(sec.values())
    L["sec_keys"] = sec
    L["n_amb"] = sum(1 for it in L["items"] if it["tier"] == "amb") + sum(len(L.get(n) or []) for n in n_amb_lists)
    return gone
