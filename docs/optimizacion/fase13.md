# Fase 13: multiplicidades de `factor()` a partir del cofactor

Fecha: 15 de noviembre de 2026. Rama `feature/multiplicidad-por-cofactor`, sobre
`feature/gcd-ext-en-sitio` (`2fcd3b3`, la fase 12, sin integrar en `develop`). Es una fase
corta: una mejora pequeña de `factor()` que salió del perfil, y un prototipo que se midió y se
descartó.

**Las cifras son mediciones en la máquina del proyecto (Zen 3) con el portátil en batería; valen
los cocientes, medidos alternando las dos versiones dentro del mismo proceso, y solo los que
coinciden en las dos pasadas. Deben revisarse antes de citarlas.**

## 1. Multiplicidades a partir del cofactor

`factor()` calcula el radical g (el producto de los factores irreducibles distintos), lo
factoriza y busca la multiplicidad de cada factor u. Hasta ahora dividía f entero por u una y
otra vez: al menos dos divisiones de grado completo por factor. En el perfil
(`radical` / DDF / EDF / multiplicidad) eso era entre el 3 % y el 16 % del tiempo, más cuanto
más pequeño el cuerpo.

Como g contiene cada factor exactamente una vez, w = f / g = c·∏ u^(e−1), y la multiplicidad
de u en f es 1 más su multiplicidad en w. Si f es libre de cuadrados (grado de g = grado de
f) no se divide nada; si no, w suele tener grado pequeño y solo se dividen por u los w de
grado suficiente. Las multiplicidades son las mismas y el generador aleatorio no interviene.

`factor()` frente a una copia del flujo anterior (`bench/calibra_multiplicidad.cpp`, dos
pasadas en `bench/results/fase13/`):

| Cuerpo | libre de cuadrados | forma de la suite | multiplicidades altas |
|---|---|---|---|
| F_7 | 1,04x / 1,05x | 1,04x / 1,05x | 1,03x / 1,03x |
| F_101 | 1,08x / 1,07x | 1,09x / 1,10x | 1,03x / 1,03x |
| F_(2^61−1) | 1,06x / 1,02x | 1,02x / 1,01x | 1,02x / 1,02x |
| F_(2^127−1), 255 bits | 1,01x | 1,01x | 1,01x |
| F_256 | 1,02x / 1,02x | 1,02x / 1,00x | 1,02x / 1,00x |
| F_(3^30) | 1,01x / 1,01x | 1,03x / 1,05x | 1,08x / 1,06x |

Es decir: entre un 3 % y un 10 % en `factor` con cuerpos pequeños y neutro en el resto, donde
domina la potencia x^q. En F_998244353, F_(7^4) y F_((2^61−1)^2) las dos pasadas no coinciden
(entre 0,92x y 1,18x en la misma casilla): no se dan.

## 2. Descartado: `FpN<2>` en forma de Montgomery

La fase 11 ganó cerca de 2x en `FpN<3>` y `FpN<4>` guardando los elementos en forma de
Montgomery. Se midió un prototipo de lo mismo para `FpN<2>` (la plantilla general instanciada
con N = 2, frente al `FpN<2>` actual, con p = 2^127 − 1):

| Operación | actual / Montgomery |
|---|---|
| producto de elementos | 1,75x |
| suma | 0,43x |
| acumulador: 2 / 3 / 8 productos y una reducción | 0,83x / 0,89x / 0,99x |
| producto escolar 4 a 32 coeficientes | 1,04-1,31x |
| `gcd` de grado 16 a 128 | 0,96-1,14x |
| `pow_mod` x^p, grado 12 a 32 | 1,21-1,29x |
| `factor`, grado 12 a 32 | 1,07-1,20x |

Con dos palabras el código escrito a mano sobre `unsigned __int128` ya es muy ajustado: la
suma genérica sale 2,3 veces más lenta y la reducción de sumas cortas pierde, porque el
pliegue de los bits altos pesa más cuanto menos palabras hay. La ganancia que queda (10-30 %
en `pow_mod` y `factor`) exigiría además rutas a mano para N = 2 y rehacer los tests de un
componente validado. No compensa; `FpN<2>` se queda como está.

## Verificación

| Comprobación | Resultado |
|---|---|
| `test_fase13_multiplicidad`: `factor()` frente a una copia del flujo anterior | 1.365 comprobaciones |
| Mutantes (`bench/results/fase13/mutantes.txt`) | 4 de 4 detectados |

El test cubre `Fp64`, `FpN<2>`, `FpN<3>`, `FpN<4>`, `Fp` y `Fq` con GMP, `Fq64`, `FqTab` y
`FqSwar`, con polinomios libres de cuadrados, multiplicidades 2, 3 y 4, multiplicidades p,
p + 1, 2p y p² (las que la derivada no ve), potencias p-ésimas f = h^p y f = h(x^p) y potencias
de un lineal; compara factores, multiplicidades, orden y estado del generador, y comprueba
cada multiplicidad con `multiplicity` sobre f.

La batería completa de esta fase se pasó junto con la de la fase 14, sobre la rama que las
contiene a las dos (ver `fase14.md`).
