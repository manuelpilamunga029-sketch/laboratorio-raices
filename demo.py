"""Demostración visible de los métodos del artículo.
Ejecutar:  python demo.py
Muestra (1) las iteraciones paso a paso, (2) una tabla comparativa y
(3) los dos casos de aplicación (TCP y Erlang B)."""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from metodos import biseccion, falsa_posicion, newton, secante  # noqa: E402

linea = "=" * 72

# ---------------------------------------------------------------- 1
print(linea)
print("1) ITERACIONES PASO A PASO  -  f(x) = x^3 + 4x^2 - 10  en [1, 2]")
print(linea)
f = lambda x: x**3 + 4*x**2 - 10
df = lambda x: 3*x**2 + 8*x
alfa = 1.3652300134140969

for nombre, r in [("Bisección", biseccion(f, 1, 2)),
                  ("Newton-Raphson", newton(f, df, 2.0)),
                  ("Secante", secante(f, 1.0, 2.0))]:
    print(f"\n{nombre}:")
    print(f"  {'k':>3}  {'x_k':>22}  {'error |x_k - raíz|':>20}")
    hist = r["hist"]
    mostrar = hist if len(hist) <= 10 else hist[:6] + [None] + hist[-3:]
    for i, x in enumerate(mostrar):
        if x is None:
            print("  ...")
            continue
        k = i if len(hist) <= 10 or i < 6 else len(hist) - (len(mostrar) - i)
        print(f"  {k:>3}  {x:>22.16f}  {abs(x - alfa):>20.3e}")
    print(f"  -> raíz = {r['x']:.15f}   iteraciones = {r['iter']}   evaluaciones = {r['nevals']}")

# ---------------------------------------------------------------- 2
print("\n" + linea)
print("2) COMPARACIÓN EN VARIAS FUNCIONES  (iteraciones / evaluaciones)")
print(linea)
banco = [
    ("x^3+4x^2-10", f, df, 1, 2),
    ("cos x - x", lambda x: math.cos(x) - x, lambda x: -math.sin(x) - 1, 0, 1),
    ("e^(x^2+7x-30)-1", lambda x: math.exp(x*x + 7*x - 30) - 1,
     lambda x: (2*x + 7)*math.exp(x*x + 7*x - 30), 2.8, 3.5),
    ("x^10 - 1", lambda x: x**10 - 1, lambda x: 10*x**9, 0, 1.3),
]
cab = ["Función", "Bisección", "Falsa pos.", "Illinois", "Newton", "Secante"]
print(f"{cab[0]:<17}" + "".join(f"{c:>11}" for c in cab[1:]))
for nom, fn, dfn, a, b in banco:
    res = [biseccion(fn, a, b), falsa_posicion(fn, a, b),
           falsa_posicion(fn, a, b, illinois=True), newton(fn, dfn, b), secante(fn, a, b)]
    celdas = []
    for r in res:
        if r["ok"] and abs(fn(r["x"])) < 1e-6:
            celdas.append(f"{r['iter']}/{r['nevals']}")
        elif r["ok"]:
            celdas.append("FALSA")
        else:
            celdas.append("NO CONV")
    print(f"{nom:<17}" + "".join(f"{c:>11}" for c in celdas))
print("NO CONV = no converge en 1000 iteraciones; FALSA = se detuvo lejos de la raíz")

# ---------------------------------------------------------------- 3
print("\n" + linea)
print("3) CASO TCP: pérdida máxima tolerable para mantener una tasa objetivo")
print(linea)
S = 1460 * 8


def X(p, R):
    t = 4 * R
    return S / (R*math.sqrt(2*p/3) + t*3*math.sqrt(3*p/8)*p*(1 + 32*p*p))


R = 0.100
for etq, Xs in [("1 Mb/s", 1e6), ("5 Mb/s", 5e6), ("25 Mb/s", 25e6)]:
    h = lambda u: math.log(X(math.exp(u), R)) - math.log(Xs)
    r = secante(h, math.log(1e-9), math.log(0.5))
    print(f"  RTT = 100 ms, tasa {etq:>7}:  p* = {100*math.exp(r['x']):8.4f} %"
          f"   ({r['nevals']} evaluaciones, secante en escala logarítmica)")

print("\n  Misma tarea en escala LINEAL (falla, como se reporta en el artículo):")
g = lambda p: X(p, R) - 5e6
try:
    r = newton(g, lambda p: (g(p + 1e-12) - g(p)) / 1e-12, 0.5)
    print("   Newton:", "converge" if r["ok"] else f"no converge ({r['motivo']})")
except ValueError as e:
    print(f"   Newton: ERROR -> {e} (el iterado salió a p < 0)")

# ---------------------------------------------------------------- 4
print("\n" + linea)
print("4) CASO ERLANG B: canales necesarios para un bloqueo máximo del 1 %")
print(linea)


def erlang_B(n, A):
    B = 1.0
    for k in range(1, n + 1):
        B = A * B / (k + A * B)
    return B


for A in [10, 50, 100]:
    n = 1
    while erlang_B(n, A) > 0.01:
        n += 1
    print(f"  Tráfico {A:>3} Erlang -> {n:>3} canales   (B = {100*erlang_B(n, A):.3f} %,"
          f" con {n-1} serían {100*erlang_B(n-1, A):.3f} %)")

print("\nDemostración terminada. Para regenerar TODO el artículo:")
print("  python experimentos.py resultados   y luego   python figuras.py resultados/resultados.json .")
