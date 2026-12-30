#!/usr/bin/env python3
"""
BPE-1 calculations. Run it with plain Python 3, no installs:

    python bpe_calcs.py

It prints the numbers used in BPE-1_review_and_calculations.pdf.
Sizes marked CAD were measured from the STEP files in ../step.
These are paper calculations. Nothing here has been tested on a real engine.
"""
import math

BAR = 1e5
G0 = 9.80665
R = 8.314462618

# ------------------------------------------------------------------ inputs
PC = 15.0            # chamber pressure, bar (design choice)
P_FUEL = 25.0        # fuel manifold pressure, bar (sheet 1)
P_N2O = 50.0         # N2O feed pressure, bar (sheet 1)
PA = 1.01325         # air pressure at sea level, bar
RHO_ETH = 789.0      # ethanol, kg/m3
RHO_N2O = 785.0      # liquid N2O at about 20 C, kg/m3
BURN = 6.8           # burn time, s (sheet 1)

DT_DRAWING = 20.38   # throat on the drawing, mm
DT_CAD = 21.01       # throat in the STEP file and FreeCAD file, mm (CAD)
DE_SHEET = 34.64     # end of the graphite, mm (sheet 1 calls this the exit)
DE_CAD = 39.73       # end of the steel lip after the graphite, mm (CAD)
D_CH = 42.04         # chamber bore, mm
VOL = 232.7          # space from throat to the top of the graphite, cm3 (CAD)

CSTAR = 1450.0       # c* assumed in the first sizing, m/s
CF_OLD = 1.39        # Cf assumed in the first sizing


def area(d, n=1):
    """area of n round holes, mm2"""
    return n * math.pi / 4 * d * d


def title(t):
    print("\n" + t + "\n" + "-" * len(t))


# ------------------------------------------------- hot gas chemistry
# NASA 7-term data (GRI-Mech 3.0 set, 1000 K and up) and what each gas is made of
GAS = {
    "CO2": ([3.85746029, 4.41437026e-3, -2.21481404e-6, 5.23490188e-10, -4.72084164e-14, -4.87591660e4, 2.27163806], dict(C=1, O=2)),
    "CO": ([2.71518561, 2.06252743e-3, -9.98825771e-7, 2.30053008e-10, -2.03647716e-14, -1.41518724e4, 7.81868772], dict(C=1, O=1)),
    "H2O": ([3.03399249, 2.17691804e-3, -1.64072518e-7, -9.70419870e-11, 1.68200992e-14, -3.00042971e4, 4.96677010], dict(H=2, O=1)),
    "H2": ([3.33727920, -4.94024731e-5, 4.99456778e-7, -1.79566394e-10, 2.00255376e-14, -9.50158922e2, -3.20502331], dict(H=2)),
    "OH": ([3.09288767, 5.48429716e-4, 1.26505228e-7, -8.79461556e-11, 1.17412376e-14, 3.85865700e3, 4.47669610], dict(H=1, O=1)),
    "H": ([2.50000001, -2.30842973e-11, 1.61561948e-14, -4.73515235e-18, 4.98197357e-22, 2.54736599e4, -4.46682914e-1], dict(H=1)),
    "O": ([2.56942078, -8.59741137e-5, 4.19484589e-8, -1.00177799e-11, 1.22833691e-15, 2.92175791e4, 4.78433864], dict(O=1)),
    "O2": ([3.28253784, 1.48308754e-3, -7.57966669e-7, 2.09470555e-10, -2.16717794e-14, -1.08845772e3, 5.45323129], dict(O=2)),
    "N2": ([2.92664, 1.4879768e-3, -5.68476e-7, 1.0097038e-10, -6.753351e-15, -9.227977e2, 5.980528], dict(N=2)),
    "NO": ([3.26060560, 1.19110430e-3, -4.29170480e-7, 6.94576690e-11, -4.03360990e-15, 9.92097460e3, 6.36930270], dict(N=1, O=1)),
}
M_N2O, M_ETH = 44.013, 46.069
H_N2O, H_ETH = 72e3, -277.6e3   # J/mol. liquid N2O near 20 C (about), liquid ethanol


def cp(s, T):
    a = GAS[s][0]
    return R * (a[0] + a[1] * T + a[2] * T**2 + a[3] * T**3 + a[4] * T**4)


def enth(s, T):
    a = GAS[s][0]
    return R * T * (a[0] + a[1] * T / 2 + a[2] * T**2 / 3 + a[3] * T**3 / 4 + a[4] * T**4 / 5 + a[5] / T)


def entr(s, T):
    a = GAS[s][0]
    return R * (a[0] * math.log(T) + a[1] * T + a[2] * T**2 / 2 + a[3] * T**3 / 3 + a[4] * T**4 / 4 + a[6])


def solve(A, b):
    n = len(b)
    A = [r[:] + [v] for r, v in zip(A, b)]
    for i in range(n):
        k = max(range(i, n), key=lambda r: abs(A[r][i]))
        A[i], A[k] = A[k], A[i]
        for r in range(n):
            if r != i:
                f = A[r][i] / A[i][i]
                for c in range(i, n + 1):
                    A[r][c] -= f * A[i][c]
    return [A[i][n] / A[i][i] for i in range(n)]


def equil(b, T, P, start=None):
    """What the gas is made of at T (K) and P (Pa): lowest Gibbs energy for atoms b."""
    els = [e for e in b if b[e] > 0]
    sp = [s for s in GAS if all(e in els for e in GAS[s][1])]
    n = dict(start) if start else {s: sum(b.values()) / len(sp) / 2 for s in sp}
    num = lambda e, s: GAS[s][1].get(e, 0)
    lnp = math.log(P / 101325)
    g0 = {s: enth(s, T) / (R * T) - entr(s, T) / R + lnp for s in sp}
    for _ in range(300):
        N = sum(n.values())
        g = {s: g0[s] + math.log(n[s] / N) for s in sp}
        A = [[sum(num(e, s) * num(f, s) * n[s] for s in sp) for f in els] + [sum(num(e, s) * n[s] for s in sp)] for e in els]
        B = [b[e] - sum(num(e, s) * n[s] * (1 - g[s]) for s in sp) for e in els]
        A.append([sum(num(f, s) * n[s] for s in sp) for f in els] + [0.0])
        B.append(sum(n[s] * g[s] for s in sp))
        x = solve(A, B)
        d = {s: sum(num(e, s) * x[i] for i, e in enumerate(els)) + x[-1] - g[s] for s in sp}
        big = max(abs(v) for s, v in d.items() if n[s] / N > 1e-8)
        lam = min(1.0, 2.0 / max(big, 1e-9))
        for s in sp:
            n[s] = max(n[s] * math.exp(max(-20, min(20, lam * d[s]))), 1e-25)
        if max(abs(d[s]) * n[s] / N for s in sp) < 1e-10:
            break
    return n


def H_of(n, T):
    return sum(n[s] * enth(s, T) for s in n)


def S_of(n, T, P):
    N = sum(n.values())
    return sum(n[s] * (entr(s, T) - R * math.log(n[s] / N * P / 101325)) for s in n)


def find_T(func, T, start, target):
    """Move T until func(n, T) hits the target (secant steps)."""
    n = equil(*start(T))
    y = func(n, T) - target
    T2 = T * 1.01
    for _ in range(40):
        n = equil(*start(T2), n)
        y2 = func(n, T2) - target
        if abs(T2 - T) < 1e-6 or y2 == y:
            break
        step = -y2 * (T2 - T) / (y2 - y)
        T, y, T2 = T2, y2, T2 + max(-400, min(400, step))
    return T2, n


def engine(of, pc_bar, ratios, pa_bar=PA):
    """Perfect engine: chamber gas, c*, then Cf and Isp for each nozzle area ratio."""
    P = pc_bar * BAR
    eth = 1000 / (1 + of) / M_ETH
    n2o = 1000 * of / (1 + of) / M_N2O
    b = dict(C=2 * eth, H=6 * eth, O=eth + n2o, N=2 * n2o)
    H = n2o * H_N2O + eth * H_ETH
    Tc, n = find_T(H_of, 2800.0, lambda T: (b, T, P), H)
    S = S_of(n, Tc, P)

    def state(p, guess):
        T, m = find_T(lambda m, T: S_of(m, T, p), guess, lambda T: (b, T, p), S)
        rho = p / (sum(m.values()) * R * T)
        return T, rho, math.sqrt(max(2 * (H - H_of(m, T)), 0.0))

    flux = lambda p: (lambda s: s[1] * s[2])(state(p, Tc * (p / P) ** 0.13))
    lo, hi = 0.45 * P, 0.68 * P
    while hi - lo > 1e-4 * P:
        a, c = lo + 0.382 * (hi - lo), lo + 0.618 * (hi - lo)
        if flux(a) < flux(c):
            lo = a
        else:
            hi = c
    pt = (lo + hi) / 2
    G = flux(pt)
    cs = P / G
    out = []
    for e in ratios:
        lo, hi = 0.004 * P if e > 6 else 0.02 * P, 0.98 * pt
        for _ in range(24):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if G / flux(mid) > e else (lo, mid)
        pe = (lo + hi) / 2
        Te, _, v = state(pe, Tc * (pe / P) ** 0.13)
        cf = v / cs + (pe - pa_bar * BAR) / P * e
        out.append(dict(e=e, pe=pe / BAR, Te=Te, cf=cf, isp=cf * cs / G0))
    N = sum(n.values())
    cpm = sum(n[s] * cp(s, Tc) for s in n)          # J/K per kg, composition held fixed
    gam = cpm / (cpm - N * R)
    return dict(Tc=Tc, cs=cs, mw=1000 / N, cp=cpm, gam=gam, nozzle=out)


def orifice(cd, a_mm2, rho, dp_bar):
    """mdot = Cd * A * sqrt(2 * rho * dP), kg/s"""
    return cd * a_mm2 * 1e-6 * math.sqrt(2 * rho * dp_bar * BAR)


def main():
    At1, At2 = area(DT_DRAWING), area(DT_CAD)
    e1, e2 = area(DE_SHEET) / At1, area(DE_CAD) / At2

    title("1. Sizes")
    print(f"throat on drawing {DT_DRAWING} mm -> {At1:.1f} mm2")
    print(f"throat in CAD     {DT_CAD} mm -> {At2:.1f} mm2  ({100*(At2/At1-1):.1f} % more area)")
    print(f"area ratio on sheet {e1:.2f}, area ratio in CAD (steel lip included) {e2:.2f}")
    print(f"contraction ratio {area(D_CH)/At1:.2f} drawing, {area(D_CH)/At2:.2f} CAD")
    print(f"L* {VOL/At1:.3f} m drawing, {VOL/At2:.3f} m CAD")

    title("2. Mixture ratio where everything burns (C2H5OH + 6 N2O -> 2 CO2 + 3 H2O + 6 N2)")
    print(f"6 x {M_N2O} / {M_ETH} = {6*M_N2O/M_ETH:.2f}")

    title(f"3. Perfect engine at {PC:.0f} bar, sea level, area ratio {e1:.2f}")
    print(" O/F   flame K   c* m/s   Cf     Isp s   Isp in vacuum s")
    for of in (2, 2.5, 3, 3.5, 4, 4.57, 5, 5.7, 6.5):
        r = engine(of, PC, (e1,))
        z = r["nozzle"][0]
        vac = (z["cf"] + e1 * PA / PC) * r["cs"] / G0
        print(f"{of:5.2f} {r['Tc']:8.0f} {r['cs']:8.0f}  {z['cf']:.3f} {z['isp']:7.0f} {vac:10.0f}")
    best = engine(4.57, PC, (e1, e2))
    cf1, cf2 = best["nozzle"][0]["cf"], best["nozzle"][1]["cf"]
    print(f"at O/F 4.57: exit pressure {best['nozzle'][0]['pe']:.2f} bar at area ratio {e1:.2f}, "
          f"{best['nozzle'][1]['pe']:.2f} bar at {e2:.2f} (Cf {cf2:.3f})")

    title("4. Checks of the maths")
    print("flame temperatures at 1 atm against book values (about):")
    for name, atoms, h, book in (("H2 + O2", dict(C=0, H=2, O=1, N=0), 0.0, 3080),
                                 ("CH4 + O2", dict(C=1, H=4, O=4, N=0), -74600.0, 3050),
                                 ("CH4 + air", dict(C=1, H=4, O=4, N=15.05), -74600.0, 2226)):
        T, _ = find_T(H_of, 2500.0, lambda T: (atoms, T, 101325.0), h)
        print(f"  {name}: this script {T:.0f} K, book {book} K")
    print("a real tested engine (Sandia SAND2016-9426R), best nozzle size for each case:")
    global H_N2O
    keep = H_N2O
    for pc, of, meas in ((63.2, 4.71, 262), (64.4, 4.97, 251)):
        got = []
        for H_N2O, pa in ((72e3, PA), (82e3, 0.86)):    # cold liquid at sea level, warm N2O up a mountain
            got.append(max(engine(of, pc, (e,), pa)["nozzle"][0]["isp"] for e in (7.5, 8.5, 9.5)))
        print(f"  {pc} bar, O/F {of}: this script {got[0]:.0f} to {got[1]:.0f} s, their NASA CEA number 265 s, they measured {meas} s")
    H_N2O = keep

    title("5. Thrust and flow")
    at_first = area(21.2)
    print(f"where 737 N comes from: Cf {CF_OLD} x 15 bar x the first throat (21.2 mm, {at_first:.0f} mm2) = {CF_OLD*PC*BAR*at_first*1e-6:.0f} N")
    for name, At, cf in (("drawing", At1, cf1), ("CAD", At2, cf2)):
        m = PC * BAR * At * 1e-6 / CSTAR
        for eff in (0.95, 0.98):
            F = eff * cf * PC * BAR * At * 1e-6
            print(f"{name:8s} throat: flow {m:.3f} kg/s, nozzle {eff:.0%} of perfect -> {F:.0f} N, Isp {F/m/G0:.0f} s")
    print(f"c* of {CSTAR:.0f} m/s is {CSTAR/best['cs']:.0%} of the perfect {best['cs']:.0f} m/s at O/F 4.57")
    print(f"sheet flows: 0.294 / 0.058 = O/F {0.294/0.058:.2f}, 0.294 / (0.052+0.011) = O/F {0.294/0.063:.2f}")
    print(f"propellant for {BURN} s at 0.352 kg/s: {0.352*BURN:.2f} kg ({0.294*BURN:.2f} N2O, {0.058*BURN:.2f} ethanol)")

    title("6. Fuel holes")
    a_inj, a_film = area(0.82, 6), area(0.40, 32)
    dp = P_FUEL - PC
    print(f"6 x 0.82 mm = {a_inj:.2f} mm2, 32 x 0.40 mm = {a_film:.2f} mm2, dP {dp:.0f} bar")
    for cd in (0.62, 0.70, 0.75):
        f, w = orifice(cd, a_inj, RHO_ETH, dp), orifice(cd, a_film, RHO_ETH, dp)
        print(f"Cd {cd}: main {f:.3f} kg/s (O/F {0.294/f:.1f}), film with nothing limiting it {w:.3f} kg/s, O/F with both {0.294/(f+w):.1f}")
    v = math.sqrt(2 * dp * BAR / RHO_ETH)
    print(f"jet speed up to {v:.0f} m/s. Holes needed for 0.0515 kg/s at Cd 0.70: 6 x {math.sqrt(0.0515/orifice(0.70,1,RHO_ETH,dp)/6*4/math.pi):.2f} mm")
    print(f"film grooves at their narrowest (CAD): 8 x (0.406 x 1.6 + 0.415 x 0.6) = {8*(0.406*1.6+0.415*0.6):.1f} mm2")
    half = 6.94 / 2
    print(f"jets start 6.94 mm apart and lean in 30 deg each (60 between them), so they meet {half/math.tan(math.radians(30)):.1f} mm below the face")
    print(f"if they were 30 deg between them (15 each) they would meet {half/math.tan(math.radians(15)):.1f} mm below")

    title("6b. Fuel with the inline limiters from sheet 1 (1.60 mm main, 0.95 mm film)")
    grooves = 8 * (0.406 * 1.6 + 0.415 * 0.6)
    # limiter and holes one after the other: 1/A^2 adds up
    a_main = 1 / math.sqrt(1 / area(1.60) ** 2 + 1 / a_inj ** 2)
    a_wall = 1 / math.sqrt(1 / area(0.95) ** 2 + 1 / grooves ** 2 + 1 / a_film ** 2)
    p_main = P_FUEL - dp * (a_main / area(1.60)) ** 2
    p_wall = P_FUEL - dp * (a_wall / area(0.95)) ** 2
    print(f"pressure after the limiter: main {p_main:.1f} bar, film {p_wall:.1f} bar")
    for cd in (0.62, 0.70, 0.75):
        f, w = orifice(cd, a_main, RHO_ETH, dp), orifice(cd, a_wall, RHO_ETH, dp)
        print(f"Cd {cd}: main {f:.3f} kg/s, film {w:.3f} kg/s ({w/(f+w):.0%} of the fuel), O/F main only {0.294/f:.1f}, O/F with film {0.294/(f+w):.1f}")

    title("7. N2O hole")
    dpn = P_N2O - PC
    for cd in (0.40, 0.50):
        m = orifice(cd, area(6.0), RHO_N2O, dpn)
        need = 0.294 / orifice(cd, 1.0, RHO_N2O, dpn)
        print(f"Cd {cd}: 6 mm bore passes {m:.2f} kg/s = {m/0.294:.1f} x the 0.294 target. One hole for 0.294 kg/s: {math.sqrt(need*4/math.pi):.1f} mm")

    title("8. Wall stress, thin wall: stress = pressure x radius / wall")
    for wall in (1.0, 2.5):
        print(f"{wall} mm wall: {PC/10*25.21/wall:.1f} MPa at 15 bar, {37.5/10*25.21/wall:.1f} MPa at the 37.5 bar water test")

    title("9. Flange bolts, 6 x M3 A4-70")
    A = area(50.42)
    for p in (15.0, 37.5):
        F = p / 10 * A
        print(f"{p} bar pushes the joint apart with {F:.0f} N. Clamp: greased {6*1698} N (x{6*1698/F:.2f}), dry {6*906} N (x{6*906/F:.2f}). Yield of 6 bolts {6*2264} N (x{6*2264/F:.2f})")

    title("10. A thicker wall against the bolts")
    r_b = 59.72 / 2
    for wall in (1.0, 2.5):
        r_t = 25.21 + wall
        print(f"{wall} mm wall: outside of tube r {r_t:.2f}, inside edge of 5.5 mm bolt head r {r_b-2.75:.2f}, room {r_b-2.75-r_t:+.2f} mm; 7 mm washer room {r_b-3.5-r_t:+.2f} mm (before the 1 mm fillet)")
    r_new = 25.21 + 2.5 + 1.0 + 3.5
    print(f"smallest bolt circle that clears a 7 mm washer and the 1 mm fillet: {2*r_new:.1f} mm, flange about {2*(r_new+4.35):.0f} mm")

    title("11. Heat (Bartz)")
    r = engine(4.57, PC, (e2,))
    mu = 1.184e-7 * math.sqrt(r["mw"]) * r["Tc"] ** 0.6
    pr = 4 * r["gam"] / (9 * r["gam"] - 5)
    print(f"gas: {r['Tc']:.0f} K, cp {r['cp']:.0f} J/kgK, gamma {r['gam']:.3f}, viscosity {mu:.2e} Pa s, Pr {pr:.2f}")
    D = DT_CAD / 1000
    h_t = 0.026 / D**0.2 * (mu**0.2 * r["cp"] / pr**0.6) * (PC * BAR / CSTAR) ** 0.8 * (D / 0.006) ** 0.1
    Taw = 0.95 * r["Tc"] * (CSTAR / r["cs"]) ** 2
    # radius of the inside of the graphite along its length (CAD), mm
    prof = [(-7.53, 17.32), (25.4, 10.61), (26.5, 10.505), (29.38, 11.22), (47.47, 21.02), (203.47, 21.02)]

    def rad(z):
        for (za, ra), (zb, rb) in zip(prof, prof[1:]):
            if za <= z <= zb:
                return ra + (rb - ra) * (z - za) / (zb - za)
    for Tw in (1000, 1500):
        q_t = h_t * (Taw - Tw)
        Q, dz = 0.0, 0.25
        z = prof[0][0] + dz / 2
        while z < prof[-1][0]:
            rr = rad(z)
            Q += h_t * (10.505 / rr) ** 1.8 * (Taw - Tw) * 2 * math.pi * rr * dz * 1e-6
            z += dz
        print(f"wall at {Tw} K: throat {q_t/1e6:.1f} MW/m2, whole graphite {Q/1000:.0f} kW with no film cooling")
    E = 67.0 * BURN
    mg, cg, ms, css = 0.2586, 1.5, 0.488, 0.55
    print(f"67 kW x {BURN} s = {E:.0f} kJ. If it all stays in the graphite it heats up by about {E/(mg*cg):.0f} C")
    print(f"if that heat then spreads into the two jackets, everything ends up about {E/(mg*cg+ms*css):.0f} C hotter than it started")

    title("12. Graphite growing")
    for dT in (500, 1000):
        ax, ra = 4.5e-6 * 211 * dT, 4.5e-6 * 25.07 * dT
        st = 17.3e-6 * 211 * 100
        print(f"graphite {dT} C hotter: {ax:.2f} mm longer, {ra:.2f} mm bigger in radius. Steel 100 C hotter: {st:.2f} mm longer")
    print("room in the CAD: about 0.2 mm end to end, 0.14 mm in radius")


if __name__ == "__main__":
    main()
