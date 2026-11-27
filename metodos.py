"""Implementaciones de los métodos de búsqueda de raíces evaluados en el artículo.

Todos los métodos devuelven un diccionario con la aproximación final, la
sucesión de iterados, el número de iteraciones, el número de evaluaciones de
f (y f') y un indicador de convergencia. El criterio de parada es común:
|x_{k+1} - x_k| <= tol * (1 + |x_{k+1}|)  (para bisección: semiancho del
intervalo), o f(x) == 0 exactamente, con un máximo de max_iter iteraciones.
"""
import math


class Contador:
    """Envuelve una función y cuenta cuántas veces se evalúa."""

    def __init__(self, f):
        self.f = f
        self.n = 0

    def __call__(self, x):
        self.n += 1
        return self.f(x)


def _res(x, hist, it, nf, ok, motivo=""):
    return {"x": x, "hist": hist, "iter": it, "nevals": nf, "ok": ok, "motivo": motivo}


def biseccion(f, a, b, tol=1e-12, max_iter=1000, absf=abs):
    F = Contador(f)
    fa, fb = F(a), F(b)
    if fa * fb > 0:
        return _res(None, [], 0, F.n, False, "sin cambio de signo")
    hist = []
    for k in range(1, max_iter + 1):
        m = a + (b - a) / 2
        fm = F(m)
        hist.append(m)
        if fm == 0 or (b - a) / 2 <= tol * (1 + absf(m)):
            return _res(m, hist, k, F.n, True)
        if fa * fm < 0:
            b, fb = m, fm
        else:
            a, fa = m, fm
    return _res(m, hist, max_iter, F.n, False, "max_iter")


def falsa_posicion(f, a, b, tol=1e-12, max_iter=1000, illinois=False, absf=abs):
    """Regula falsi clásica; con illinois=True aplica la modificación de
    Dowell y Jarratt (se divide a la mitad el valor del extremo retenido)."""
    F = Contador(f)
    fa, fb = F(a), F(b)
    if fa * fb > 0:
        return _res(None, [], 0, F.n, False, "sin cambio de signo")
    hist = []
    x_prev = None
    for k in range(1, max_iter + 1):
        x = b - fb * (b - a) / (fb - fa)
        fx = F(x)
        hist.append(x)
        if fx == 0 or (x_prev is not None and absf(x - x_prev) <= tol * (1 + absf(x))):
            return _res(x, hist, k, F.n, True)
        if fx * fb < 0:          # x y b tienen signos opuestos: b pasa a ser el extremo retenido
            a, fa = b, fb
        elif illinois:           # el extremo a se retiene otra vez: se divide f(a) entre 2
            fa = fa / 2
        b, fb = x, fx
        x_prev = x
    return _res(x, hist, max_iter, F.n, False, "max_iter")


def newton(f, df, x0, tol=1e-12, max_iter=1000, absf=abs):
    F, DF = Contador(f), Contador(df)
    x = x0
    hist = [x0]
    for k in range(1, max_iter + 1):
        fx = F(x)
        if fx == 0:
            return _res(x, hist, k - 1, F.n + DF.n, True)
        d = DF(x)
        if d == 0:
            return _res(x, hist, k, F.n + DF.n, False, "derivada nula")
        xn = x - fx / d
        hist.append(xn)
        if not _finito(xn):
            return _res(xn, hist, k, F.n + DF.n, False, "divergencia")
        if absf(xn - x) <= tol * (1 + absf(xn)):
            return _res(xn, hist, k, F.n + DF.n, True)
        x = xn
    return _res(x, hist, max_iter, F.n + DF.n, False, "max_iter")


def secante(f, x0, x1, tol=1e-12, max_iter=1000, absf=abs):
    F = Contador(f)
    f0, f1 = F(x0), F(x1)
    hist = [x0, x1]
    for k in range(1, max_iter + 1):
        if f1 == 0:
            return _res(x1, hist, k - 1, F.n, True)
        if f1 == f0:
            return _res(x1, hist, k, F.n, False, "denominador nulo")
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0)
        hist.append(x2)
        if not _finito(x2):
            return _res(x2, hist, k, F.n, False, "divergencia")
        if absf(x2 - x1) <= tol * (1 + absf(x2)):
            return _res(x2, hist, k, F.n, True)
        x0, f0 = x1, f1
        x1, f1 = x2, F(x2)
    return _res(x1, hist, max_iter, F.n, False, "max_iter")


def _finito(x):
    try:
        return math.isfinite(float(x)) and abs(float(x)) < 1e150
    except (OverflowError, TypeError, ValueError):
        return False


def acoc(hist):
    """Orden computacional de convergencia aproximado (ACOC), Cordero y
    Torregrosa (2007): rho = ln|e_{k+1}/e_k| / ln|e_k/e_{k-1}| con e_k = x_k - x_{k-1}.
    Se devuelve el último valor calculable con pasos no nulos."""
    vals = []
    for k in range(3, len(hist)):
        e1 = abs(hist[k] - hist[k - 1])
        e0 = abs(hist[k - 1] - hist[k - 2])
        em = abs(hist[k - 2] - hist[k - 3])
        if e1 == 0 or e0 == 0 or em == 0 or e0 == em:
            continue
        try:
            import mpmath as mp
            vals.append(float(mp.log(e1 / e0) / mp.log(e0 / em)))
        except Exception:
            vals.append(math.log(e1 / e0) / math.log(e0 / em))
    return vals


def coc(hist, alfa, paso=3):
    """Orden computacional de convergencia (COC) con la raíz conocida alfa,
    calculado sobre ventanas de `paso` iteraciones para que también sea
    estable en métodos con patrón periódico (p. ej. Illinois):
    rho = ( ln|e_{k+1}/e_k| / ln|e_{k+1-paso}/e_{k-paso}| )^(1/paso)."""
    import mpmath as mp
    e = [abs(x - alfa) for x in hist]
    vals = []
    for k in range(paso + 1, len(e) - 1):
        if min(e[k + 1], e[k], e[k + 1 - paso], e[k - paso]) == 0:
            continue
        num = mp.log(e[k + 1] / e[k])
        den = mp.log(e[k + 1 - paso] / e[k - paso])
        if den == 0 or num / den <= 0:
            continue
        vals.append(float((num / den) ** (mp.mpf(1) / paso)))
    return vals
