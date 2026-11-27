"""Experimentos del artículo: banco de pruebas, robustez Monte Carlo y dos
aplicaciones de redes (inversión de la ecuación de throughput de TCP y
dimensionamiento con Erlang B continua). Uso: python3 -I experimentos.py <salida>"""
import json
import math
import os
import statistics
import sys
import time

import mpmath as mp
import numpy as np
from scipy import integrate, optimize, special

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from metodos import acoc, coc, biseccion, falsa_posicion, newton, secante  # noqa: E402

OUT = sys.argv[1] if len(sys.argv) > 1 else "resultados"
os.makedirs(OUT, exist_ok=True)
TOL = 1e-12

# ---------------------------------------------------------------------------
# 1. Banco de funciones de prueba (cada una con f, f', intervalo, raíz)
# ---------------------------------------------------------------------------

def banco(M):
    """Devuelve el banco usando la librería matemática M (math o mpmath)."""
    e, s, c = M.exp, M.sin, M.cos
    return [
        ("f1", "x^3+4x^2-10", lambda x: x**3 + 4*x**2 - 10, lambda x: 3*x**2 + 8*x, (1, 2)),
        ("f2", "sin^2 x - x^2 + 1", lambda x: s(x)**2 - x**2 + 1, lambda x: 2*s(x)*c(x) - 2*x, (1, 2)),
        ("f3", "x^2 - e^x - 3x + 2", lambda x: x**2 - e(x) - 3*x + 2, lambda x: 2*x - e(x) - 3, (0, 1)),
        ("f4", "cos x - x", lambda x: c(x) - x, lambda x: -s(x) - 1, (0, 1)),
        ("f5", "(x-1)^3 - 1", lambda x: (x - 1)**3 - 1, lambda x: 3*(x - 1)**2, (1.5, 3)),
        ("f6", "x^3 - 10", lambda x: x**3 - 10, lambda x: 3*x**2, (2, 3)),
        ("f7", "x e^{x^2} - sin^2 x + 3cos x + 5", lambda x: x*e(x**2) - s(x)**2 + 3*c(x) + 5,
         lambda x: e(x**2)*(1 + 2*x**2) - 2*s(x)*c(x) - 3*s(x), (-2, -1)),
        ("f8", "e^{x^2+7x-30} - 1", lambda x: e(x**2 + 7*x - 30) - 1,
         lambda x: (2*x + 7)*e(x**2 + 7*x - 30), (2.8, 3.5)),
        ("f9", "x^10 - 1", lambda x: x**10 - 1, lambda x: 10*x**9, (0, 1.3)),
        ("f10", "(x-1)^3 (raíz triple)", lambda x: (x - 1)**3, lambda x: 3*(x - 1)**2, (0, 2.5)),
    ]


METODOS = ["Bisección", "Falsa posición", "Illinois", "Newton-Raphson", "Secante", "Brent"]


def resolver(nombre, f, df, a, b, tol=TOL, absf=abs, max_iter=1000):
    if nombre == "Bisección":
        return biseccion(f, a, b, tol, max_iter, absf=absf)
    if nombre == "Falsa posición":
        return falsa_posicion(f, a, b, tol, max_iter, absf=absf)
    if nombre == "Illinois":
        return falsa_posicion(f, a, b, tol, max_iter, illinois=True, absf=absf)
    if nombre == "Newton-Raphson":
        return newton(f, df, b, tol, max_iter, absf=absf)   # x0 = extremo derecho
    if nombre == "Secante":
        return secante(f, a, b, tol, max_iter, absf=absf)    # x0 = a, x1 = b
    if nombre == "Brent":
        x, r = optimize.brentq(f, a, b, xtol=tol, rtol=tol, maxiter=max_iter, full_output=True)
        return {"x": x, "hist": [], "iter": r.iterations, "nevals": r.function_calls,
                "ok": r.converged, "motivo": ""}
    raise ValueError(nombre)


# Raíces de referencia con 50 dígitos (mpmath.findroot sobre el intervalo)
mp.mp.dps = 50
B_MP = banco(mp)
RAICES = {}
for nom, _, f, df, (a, b) in B_MP:
    if nom == "f10":
        RAICES[nom] = mp.mpf(1)
    else:
        RAICES[nom] = mp.findroot(f, (mp.mpf(a), mp.mpf(b)), solver="anderson")

B = banco(math)
tabla = []
for nom, expr, f, df, (a, b) in B:
    alfa = float(RAICES[nom])
    for met in METODOS:
        r = resolver(met, f, df, a, b)
        reps = 300
        t = []
        for _ in range(7):
            t0 = time.perf_counter()
            for _ in range(reps):
                resolver(met, f, df, a, b)
            t.append((time.perf_counter() - t0) / reps * 1e6)
        err = abs(r["x"] - alfa) if r["x"] is not None else float("nan")
        if r["ok"] and not err < 1e-6:
            r["ok"], r["motivo"] = False, "convergencia falsa"

        tabla.append({"f": nom, "expr": expr, "metodo": met, "iter": r["iter"], "nevals": r["nevals"],
                      "ok": bool(r["ok"]), "error": err, "t_us": statistics.median(t), "x": r["x"],
                      "motivo": r["motivo"]})

# ACOC en alta precisión (60 dígitos, tolerancia 1e-45) para los métodos con historial
mp.mp.dps = 120
B_MP = banco(mp)
acocs = {}
for nom, _, f, df, (a, b) in B_MP:
    a_, b_ = mp.mpf(a), mp.mpf(b)
    for met in METODOS[:-1]:
        r = resolver(met, f, df, a_, b_, tol=mp.mpf("1e-90"), absf=abs, max_iter=5000)
        alfa_mp = mp.mpf(1) if nom in ("f10",) else mp.findroot(f, (a_, b_), solver="anderson")
        h_ = [x for x in r["hist"] if abs(x - alfa_mp) > mp.mpf("1e-100")]
        vals = coc(h_, alfa_mp)
        # se toma la mediana de los últimos tres valores para evitar ruido
        acocs[(nom, met)] = statistics.median(vals[-3:]) if len(vals) >= 3 else (vals[-1] if vals else float("nan"))
for fila in tabla:
    fila["acoc"] = acocs.get((fila["f"], fila["metodo"]), float("nan"))

# Historial de errores para la figura de convergencia (f1, f8 y f10) en alta precisión
mp.mp.dps = 120
curvas = {}
for nom in ["f1", "f8", "f10"]:
    _, _, f, df, (a, b) = [t for t in B_MP if t[0] == nom][0]
    alfa = RAICES[nom] if nom != "f10" else mp.mpf(1)
    if nom != "f10":
        alfa = mp.findroot(f, (mp.mpf(a), mp.mpf(b)), solver="anderson")
    curvas[nom] = {}
    for met in METODOS[:-1]:
        r = resolver(met, f, df, mp.mpf(a), mp.mpf(b), tol=mp.mpf("1e-40"), max_iter=200)
        errs = [float(max(abs(x - alfa), mp.mpf("1e-100"))) for x in r["hist"]]
        curvas[nom][met] = errs[:200]

# ---------------------------------------------------------------------------
# 2. Robustez frente al punto inicial (Newton y secante), Monte Carlo
# ---------------------------------------------------------------------------
rng = np.random.default_rng(20261127)
N_MC = 2000
robustez = []
for nom, expr, f, df, (a, b) in B:
    alfa = float(RAICES[nom])
    L = b - a
    x0s = rng.uniform(a - L, b + L, N_MC)
    for met in ["Newton-Raphson", "Secante"]:
        exito = otra = fallo = 0
        iters = []
        for x0 in x0s:
            try:
                if met == "Newton-Raphson":
                    r = newton(f, df, float(x0), TOL, 100)
                else:
                    r = secante(f, float(x0), float(x0) + 0.01 * L, TOL, 100)
            except (OverflowError, ZeroDivisionError, ValueError):
                fallo += 1
                continue
            if r["ok"] and abs(r["x"] - alfa) < 1e-6 * (1 + abs(alfa)):
                exito += 1
                iters.append(r["iter"])
            elif r["ok"]:
                otra += 1
            else:
                fallo += 1
        robustez.append({"f": nom, "metodo": met, "exito": exito / N_MC, "otra_raiz": otra / N_MC,
                         "fallo": fallo / N_MC, "iter_mediana": statistics.median(iters) if iters else None})

# ---------------------------------------------------------------------------
# 3. Aplicación A: tasa de pérdida máxima tolerable según la ecuación de TCP
#    (Padhye et al.; forma de RFC 5348 con b = 1 y t_RTO = 4R)
# ---------------------------------------------------------------------------
S_BITS = 1460 * 8


def tcp_X(p, R, b=1.0):
    tRTO = 4 * R
    D = R * math.sqrt(2 * b * p / 3) + tRTO * 3 * math.sqrt(3 * b * p / 8) * p * (1 + 32 * p**2)
    return S_BITS / D


def tcp_dD(p, R, b=1.0):
    tRTO = 4 * R
    k1 = R * math.sqrt(2 * b / 3)
    k2 = tRTO * 3 * math.sqrt(3 * b / 8)
    return k1 * 0.5 * p**-0.5 + k2 * (1.5 * p**0.5 + 32 * 3.5 * p**2.5)


def tcp_D(p, R, b=1.0):
    return S_BITS / tcp_X(p, R, b)


RTTS = np.linspace(0.01, 0.30, 30)            # 10 ms a 300 ms
TASAS = {"1 Mb/s": 1e6, "5 Mb/s": 5e6, "25 Mb/s": 25e6}
P_LO, P_HI = 1e-9, 0.5
tcp_res = {"lineal": {m: [] for m in METODOS}, "log": {m: [] for m in METODOS}}
tcp_curvas = {k: [] for k in TASAS}
for etq, Xs in TASAS.items():
    for R in RTTS:
        # formulación lineal: g(p) = X(p) - X*
        g = lambda p, R=R, Xs=Xs: tcp_X(p, R) - Xs
        dg = lambda p, R=R: -S_BITS * tcp_dD(p, R) / tcp_D(p, R) ** 2
        # formulación logarítmica: h(u) = ln X(e^u) - ln X*,  u = ln p
        h = lambda u, R=R, Xs=Xs: math.log(tcp_X(math.exp(u), R)) - math.log(Xs)
        dh = lambda u, R=R: -tcp_dD(math.exp(u), R) * math.exp(u) / tcp_D(math.exp(u), R)
        ref = optimize.brentq(h, math.log(P_LO), math.log(P_HI), xtol=1e-15, rtol=1e-15)
        p_ref = math.exp(ref)
        tcp_curvas[etq].append(p_ref)
        for met in METODOS:
            for forma, (fun, dfun, a, b) in {"lineal": (g, dg, P_LO, P_HI),
                                              "log": (h, dh, math.log(P_LO), math.log(P_HI))}.items():
                try:
                    r = resolver(met, fun, dfun, a, b, max_iter=1000)
                    x = r["x"] if forma == "lineal" else math.exp(r["x"])
                    ok = r["ok"] and abs(x - p_ref) <= 1e-6 * p_ref
                    tcp_res[forma][met].append({"iter": r["iter"], "nevals": r["nevals"], "ok": ok,
                                                "relerr": abs(x - p_ref) / p_ref})
                except (OverflowError, ValueError, ZeroDivisionError):
                    tcp_res[forma][met].append({"iter": None, "nevals": None, "ok": False, "relerr": None})

# ---------------------------------------------------------------------------
# 4. Aplicación B: dimensionamiento con la función de Erlang B continua
#    1/B(x, A) = A * int_0^inf e^{-A t} (1 + t)^x dt   (Jagerman, 1974)
# ---------------------------------------------------------------------------

def I(x, A, k):
    """int_0^inf e^{-At}(1+t)^x ln(1+t)^k dt evaluada con cuadratura adaptativa,
    escalada por el máximo del integrando para evitar desbordamiento."""
    tpk = max(x / A - 1, 0.0)
    lg = lambda t: x * math.log1p(t) - A * t
    c = lg(tpk)
    integrando = lambda t: math.exp(lg(t) - c) * (math.log1p(t) ** k)
    val, _ = integrate.quad(integrando, 0, np.inf, limit=200, epsabs=0, epsrel=1e-13)
    return val, c


def erlang_inv_log(x, A):
    """ln(1/B(x,A))"""
    v, c = I(x, A, 0)
    return math.log(A) + math.log(v) + c


def erlang_B_gamma(x, A):
    """Verificación independiente: B = A^x e^{-A} / Gamma(x+1, A)."""
    lq = math.log(special.gammaincc(x + 1, A)) + special.gammaln(x + 1)
    return math.exp(x * math.log(A) - A - lq)


def erlang_B_entero(n, A):
    B_ = 1.0
    for k in range(1, n + 1):
        B_ = A * B_ / (k + A * B_)
    return B_


B_OBJ = 0.01
CARGAS = [1, 2, 5, 10, 20, 30, 50, 75, 100, 150, 200]
erl_res = {m: [] for m in METODOS}
erl_tabla = []
for A in CARGAS:
    q = lambda x, A=A: erlang_inv_log(x, A) - math.log(1 / B_OBJ)

    def dq(x, A=A):
        v0, c0 = I(x, A, 0)
        v1, c1 = I(x, A, 1)
        return v1 / v0  # las constantes de escalado coinciden (c0 == c1)

    a, b = 0.0, A + 6 * math.sqrt(A) + 10
    ref = optimize.brentq(q, a, b, xtol=1e-13, rtol=1e-14)
    n_ent = math.ceil(ref)
    erl_tabla.append({"A": A, "x_cont": ref, "n": n_ent, "B_n": erlang_B_entero(n_ent, A),
                      "B_n_1": erlang_B_entero(n_ent - 1, A), "B_gamma": erlang_B_gamma(ref, A)})
    for met in METODOS:
        t0 = time.perf_counter()
        if met == "Newton-Raphson":
            r = newton(q, dq, float(A), TOL, 1000)
        elif met == "Secante":
            r = secante(q, float(A), float(A) + math.sqrt(A), TOL, 1000)
        else:
            r = resolver(met, q, dq, a, b)
        dt = time.perf_counter() - t0
        erl_res[met].append({"A": A, "iter": r["iter"], "nevals": r["nevals"], "ok": bool(r["ok"]),
                             "abserr": abs(r["x"] - ref) if r["x"] is not None else None, "t_ms": dt * 1e3})

# ---------------------------------------------------------------------------
with open(os.path.join(OUT, "resultados.json"), "w", encoding="utf-8") as fh:
    json.dump({"tabla": tabla, "robustez": robustez, "tcp": tcp_res,
               "tcp_curvas": {k: v for k, v in tcp_curvas.items()}, "rtts": RTTS.tolist(),
               "erlang_tabla": erl_tabla, "erlang": erl_res, "curvas": curvas,
               "raices": {k: mp.nstr(v, 20) for k, v in RAICES.items()}}, fh, ensure_ascii=False, indent=1,
              default=float)
print("listo")
