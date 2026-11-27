# Laboratorio de raíces

Métodos numéricos de búsqueda de raíces aplicados a problemas de ingeniería de redes: comparación experimental de **bisección, falsa posición, Illinois, Newton-Raphson, secante y Brent**, con dos casos de aplicación: la inversión de la **ecuación de throughput de TCP** y el dimensionamiento de enlaces con la **función de Erlang B**.

**Artículo:** [articulo.pdf](articulo.pdf) · [versión Word](articulo.docx) — *Desempeño de métodos numéricos de búsqueda de raíces en problemas de ingeniería de redes: estudio experimental con la ecuación de throughput de TCP y la función de Erlang B continua*.

**Aplicación interactiva:** https://manuelpilamunga029-sketch.github.io/laboratorio-raices/

La aplicación permite:
- ver paso a paso cómo cada método se acerca a la raíz (intervalo, rectas secantes y tangentes);
- comparar la velocidad de convergencia y el número de evaluaciones de cada método;
- calcular la pérdida máxima tolerable por una conexión TCP según el RTT y la velocidad objetivo;
- calcular cuántos canales se necesitan para un tráfico dado y un bloqueo máximo (Erlang B).

## Contenido del repositorio

| Archivo | Descripción |
|---|---|
| `articulo.pdf`, `articulo.docx` | Artículo de investigación en formato IEEE |
| `index.html` | Aplicación web interactiva (funciona sola en cualquier navegador) |
| `metodos.py` | Implementación de los métodos y del orden computacional de convergencia (COC) |
| `experimentos.py` | Experimentos completos: banco de 10 funciones, robustez Monte Carlo, caso TCP y caso Erlang B |
| `figuras.py` | Genera las figuras a partir de `resultados.json` |
| `demo.py` | Demostración rápida con salida legible en la consola |
| `resultados.json` | Resultados de los experimentos |
| `fig1`–`fig4` `.png` | Figuras de convergencia, robustez, TCP y Erlang B |
| `ejecutar_demo.bat` | En Windows: instala las librerías y ejecuta la demostración con doble clic |

## Cómo ejecutarlo

Requiere Python 3.10 o superior.

```
pip install -r requirements.txt
python demo.py
```

Para regenerar todos los resultados y las figuras:

```
python experimentos.py resultados
python figuras.py resultados/resultados.json .
```

## Resultados principales

- Los órdenes de convergencia medidos coinciden con la teoría: 2,000 (Newton), 1,618 (secante), 1,442 (Illinois) y 1,000 (falsa posición).
- En la formulación lineal del problema de TCP, Newton, la secante y la falsa posición fallan en los 90 escenarios; con el cambio de variable *u* = ln *p* los seis métodos convergen en todos.
- La pérdida máxima tolerable por TCP depende solo del producto velocidad × RTT.
- En Erlang B, donde cada evaluación es una integral numérica, la secante es la opción más rápida.

## Autor

Manuel Pilamunga — Carrera de Ingeniería en Tecnologías de la Información, Universidad Nacional de Chimborazo (UNACH), Riobamba, Ecuador.

Desarrollado con apoyo de Claude (Anthropic) en la implementación del código y la redacción.
