# Fase 10: producto modular fusionado y Euclides en sitio genérico

Fecha: 12-13 de noviembre de 2026. Rama `feature/mulmod-fusionado`, sobre `develop`
(`3f26c63`, con la fase 9 integrada). Tras la fase 9, lo que queda en `is_irreducible` y
`factor` con grados pequeños ya no es aritmética sino sobrecoste: reservas de memoria,
reducciones repetidas e inversiones. Esta fase lo quita en dos sitios.

**Las cifras son mediciones en la máquina del proyecto (Zen 3). Durante la sesión hubo picos
de carga ajenos que multiplicaban por diez un escenario entero; las medidas se repitieron y
aquí solo figuran las que coinciden entre pasadas. Deben revisarse antes de citarlas.**

## Resumen

| # | Cambio | Dónde | Medido |
|---|---|---|---|
| 1 | **Producto modular fusionado.** `Reducer::mulmod(a, b)` hace el producto escolar y la división escolar sobre los mismos acumuladores perezosos, en un búfer que el `Reducer` reutiliza, y reduce cada coeficiente una vez. Con módulos de grado ≤ 32 (según el cuerpo); si no, lo de antes | `Reducer::mulmod`, `mulmod_no_rng`, `mulmod_fusion`, `mulmod_fusionable` | Producto modular 1,9-4,5x con grado ≤ 8, 1,2-2,1x con 16 |
| 2 | **Euclides en sitio en los cuerpos que no son `Fp64`** (FpN2, Fp con GMP, Fq, Fq64, FqTab, FqSwar): dos vectores que se intercambian y, con cociente de grado 1, paso sin inversión (divisor pequeño) o exacto en sitio | `gcd_classic_perezoso`, `param_euclides` | mcd 2,6x en FpN2 (grado 8-32), 1,8-2,2x con GMP, 1,5-1,75x en F_((2^61−1)^2) |
| 3 | **Umbrales del half-GCD de los cuerpos genéricos**, recalibrados con el clásico nuevo | `umbral_hgcd` | Ver «Umbrales» |

## Medidas

**Suite C++, escenarios de las operaciones tocadas** (`gcd`, `gcd_ext`, `is_irreducible`,
`factor`, `pow_mod`; `develop` frente a la rama, intercalados por escenario, 7 rondas, dos
pasadas completas). Solo figuran los escenarios en que las dos pasadas coinciden; las tablas
completas están en `bench/results/fase10/develop-vs-fase10-pasada-{a,b}.md`.

| Escenario | develop | fase 10 | pasada A / B |
|---|---|---|---|
| `fp.p256.factor.d12` | 11,9 ms | 5,7 ms | 2,07x / 2,23x |
| `fp.p256.is_irreducible.d12` | 4,62 ms | 2,58 ms | 1,79x / 1,76x |
| `fp.p256.gcd.d300` | 10,9 ms | 6,9 ms | 1,59x / 1,63x |
| `fp.m61.factor.d26` | 554 µs | 307 µs | 1,98x / 1,80x |
| `fp.m61.is_irreducible.d24` | 167 µs | 121 µs | 1,38x / 1,39x |
| `fp.m127.factor.d19` | 2,03 ms | 1,28 ms | 1,59x / 1,40x |
| `fp.m127.is_irreducible.d16` | 466 µs | 325 µs | 1,44x / 1,44x |
| `fq.q2e8.is_irreducible.d16` | 37,8 µs | 22,4 µs | 1,69x / 1,58x |
| `fq.q7e4.factor.d20` | 106 µs | 70 µs | 1,52x / 1,82x |
| `fq.m61e2.gcd.d150` | 1,39 ms | 0,88 ms | 1,43x / 1,58x |
| `fq.q3e30.factor.d5` | 792 µs | 568 µs | 1,39x / 1,39x |
| `fp.p101.factor.d100` | 394 µs | 376 µs | 1,05x / 1,05x |
| `pow_mod` (cinco de los seis; módulos de grado 64 y 128, sin fusión) | | | 0,99-1,02x |
| `gcd` de `Fp64` (cuatro) y `fp.m127.gcd.d400` | | | 0,98-1,02x |

El sexto `pow_mod`, `fp.p101.pow_mod.d128_k20`, cuyo camino tampoco cambia (módulo de grado
128 con tabla), dio 1,02x, 1,09x, 0,95x y 0,80x en cuatro pasadas: ruido de esta sesión.

En una sola pasada limpia: `fq.m61e2.factor.d7` 2,2x (1,73 → 0,78 ms), `fp.ntt.is_irreducible.d32`
1,36x, `fp.ntt.factor.d40` 1,16x y `fq.q2e8.factor.d28` 1,17x. Con F_7 y F_101 casi nada
cambia: sus módulos de grado ≥ 8 ya tenían la tabla de la fase 8.

Los escenarios de `gcd_ext`, cuyo código no se ha tocado, oscilan entre 0,86x y 1,31x según
el cuerpo y la pasada (`fp.p7.gcd_ext.d400` 0,93x en las dos; `fp.p101.gcd_ext.d400` 1,13x y
1,31x). **No se ha investigado.**

**No hay una pasada limpia de los 128 escenarios.** La que se hizo (5 rondas, 15 minutos) tiene
escenarios de código no tocado a 0,1x y a 14x: durante la sesión la máquina sufrió paradas
largas que no se llegaron a identificar. Se guarda como
`bench/results/fase10/suite-completa-con-ruido.md` solo porque confirma que **los 128
checksums coinciden** con los de `develop`. Conviene repetirla con la máquina en reposo.

**Perfil de `factor`** (ms, media de 20 entradas con la forma de la suite; `develop` → fase 10;
medido dentro de un mismo proceso y estable entre dos pasadas):

| Cuerpo y grado | DDF | EDF | `factor` |
|---|---|---|---|
| primo de 255 bits (Fp), 12 | 4,07 → 2,24 | 4,02 → 1,66 | 8,71 → 4,20 (2,07x) |
| F_(2^61−1), 26 | 0,201 → 0,154 | 0,330 → 0,170 | 0,517 → 0,322 (1,61x) |
| F_(2^127−1) (FpN2), 19 | 0,507 → 0,483 | 0,972 → 0,596 | 1,52 → 1,11 (1,37x) |
| F_(7^4), 20 | 0,085 → 0,076 | 0,090 → 0,063 | 0,185 → 0,146 (1,27x) |
| F_998244353, 40 | 0,277 → 0,233 | 0,135 → 0,092 | 0,428 → 0,342 (1,25x) |
| F_256, 28 | 0,034 → 0,026 | 0,063 → 0,054 | 0,122 → 0,102 (1,19x) |
| F_101, 100 | 0,263 → 0,248 | 0,098 → 0,086 | 0,42 → 0,41 |
| F_7, 62 | 0,069 → 0,072 | 0,059 → 0,058 | 0,155 → 0,152 |

**Desde Python** (`compare_libs.py`, tiempos de alcp frente a los de la fase 9, que se
midieron en otra sesión): `fp127.factor.d20` 774 → 608 µs, `f2e8.factor.d30` 156 → 113 µs,
`f3e30.factor.d5` 815 → 588 µs y `fp101.factor.d40` 71,8 → 67,6 µs; el resto, sin cambios
(±3 %, salvo `f3e30.mul.d200`, 284 → 304 µs, que ya oscilaba entre 281 y 294 µs en la fase 9).
**No hay comparativa con FLINT en esta fase:** python-flint dejó de poder importarse a mitad de
sesión («An Application Control policy has blocked this file»), y esa configuración del
sistema no se toca.

## 1. Producto modular fusionado

`pow_mod`, la EDF y la DDF hacen miles de productos `reduce(a * b)` con módulos de grado
pequeño. Cada uno reservaba los acumuladores y el resultado del producto, reducía cada
coeficiente, y la división volvía a reservar acumuladores, cociente y resto: cinco o seis
reservas y dos reducciones por coeficiente. `mulmod_fusion` acumula el producto (por simetría
si es un cuadrado) y resta los múltiplos de m sobre los mismos acumuladores, de mayor a menor
grado, reduciendo solo el coeficiente principal de cada paso y, al final, los deg m restantes.

`bench/calibra_mulmod.cpp` con la fusión forzada hasta grado 32 (`reduce(a·b)` / `mulmod`;
producto y cuadrado):

| Cuerpo | n = 2 | 8 | 16 | 32 | Se fusiona |
|---|---|---|---|---|---|
| F_(2^61−1) | 4,5x | 2,6-2,8x | 1,9-2,1x | 1,4-1,5x | hasta 32 |
| F_998244353 | 3,8x | 1,9-2,1x | 1,3-1,4x | 2,1-2,2x | hasta 16 y desde 19 |
| F_65537, F_1048573 | 3,7x | 1,9-2,1x | 1,2-1,4x | 0,82-1,08x | hasta 16 |
| F_7, F_101 | 3,7x | (tabla de la fase 8) | | | hasta 7 |
| F_(2^127−1) (FpN2) | 2,0x | 2,1-2,2x | 1,7-1,9x | 1,6-1,7x | hasta 32 |
| primo de 255 bits (GMP) | 2,8x | 2,0-2,1x | 1,7x | 1,1-1,25x | hasta 32 |
| F_256 (FqTab), producto | 3,3x | 2,7x | 2,0x | 1,7x | hasta 32 (cuadrados, hasta 6) |
| F_(7^4) (FqTab) | 3,9x | 2,0x | 1,4x | 1,05-1,14x | hasta 32 |
| F_((2^61−1)^2) | 3,2x | 2,7x | 2,0x | 1,8x | hasta 32 |
| F_(3^30) (FqSwar) | 1,8x | 1,07-1,12x | 0,86-0,98x | 0,70-0,86x | hasta 7 |

**Generador aleatorio.** Solo se fusiona con deg m ≤ 32, es decir, con productos de menos de
64 coeficientes, que la regla Auto nunca resuelve pidiendo la raíz de la FFT: ni el producto de
antes ni el fusionado tocan el generador, con la caché llena o vacía. Fuera de ese rango
`mulmod` hace exactamente `reduce(a * b)` y `mulmod_no_rng`, `reduce(a.mul_no_rng(b))`.

**Sin `thread_local`.** El búfer vive en el `Reducer` (cada copia tiene el suyo). Con MinGW-w64
y enlace estático, un `thread_local` con destructor no trivial corrompe el montón (lo advierte
`fq.hpp`).

## 2. Euclides en sitio genérico

El mcd de los cuerpos que no son `Fp64` hacía cada paso con polinomios: `a % b` reserva
acumuladores, cociente y resto e invierte el coeficiente principal (un `mpz_invert` en FpN2 y
Fp, un Euclides extendido de polinomios en F_q). Ahora, con cociente de grado 1, cada paso es
una pasada con un solo acumulador: sin inversión (l²·(a mod b), como en `Fp64` desde la fase
9) si el divisor tiene grado ≤ `sin_inv_max`, y exacta en sitio si no. Los demás cocientes
siguen con `a % b`.

`bench/calibra_mcd_sitio.cpp` (mcd de grados n y n − 1; antes / exacto en sitio / sin
inversión):

| Cuerpo | n = 8 | 32 | 128 | 256-380 | `sin_inv_max` |
|---|---|---|---|---|---|
| F_(2^127−1) (FpN2) | 1,13x / 2,6x | 1,2x / 2,6x | 1,25x / 1,6-1,85x | 1,1x / 1,06-1,25x | 160 |
| primo de 255 bits (GMP) | 1,3x / 1,8-1,9x | 1,5x / 1,9x | 1,55x / 1,6x | 1,57x / 1,52x | bits/2 = 127 |
| F_998244353 (GMP) | 1,7x / 1,85x | 2,1x / 2,1x | 2,3x / 2,15x (n = 150) | | bits/2 = 15 |
| F_((2^61−1)^2) | 1,3x / 1,7x | 1,4x / 1,6x | 1,45x / 1,45x (n = 150) | | 64 |
| F_256 (FqTab) | 2,0x / 2,2x | 1,9x / 2,1x | 1,1x / 1,2x | 0,90x / 0,97x | 64, y por encima el bucle de antes |
| F_(3^30) (FqSwar) | 1,08x / 1,28x | 1,08x / 1,03x | | | 16 |

`gcd_ext` y el half-GCD necesitan los cocientes exactos y no cambian.

## 3. Umbrales del half-GCD en los cuerpos genéricos

Con el clásico más rápido hay que volver a medir desde qué grado compensa un nivel de
half-GCD en `gcd`. `bench/calibra_hgcd_nivel.cpp -DOTROS_CUERPOS`, en serie (clásico / un nivel
de half-GCD seguido del clásico):

| n | 256 | 384 | 512 | 640 | 768 | 1024 | 2048 | 3072-4096 | 8192 | 16384 |
|---|---|---|---|---|---|---|---|---|---|---|
| F_(2^127−1) (FpN2) | 0,45 | 0,51 | 0,58 | 0,62 | 0,65 | 0,74 | **1,01** | 1,28-1,43 | 1,97 | 2,50 |
| F_998244353 (GMP) | 0,55 | 0,76 | 0,82 | **1,07** | 1,14 | 1,24 | 1,84 | | | |
| primo de 255 bits (GMP) | 0,61 | 0,76 | 0,81 | **1,01** | 1,08 | 1,20 | 1,68 | | | |
| F_9 (Fq64) | 0,81 | **1,05** | 1,16 | 1,47 | 1,53 | 1,68 | 2,25 | | | |
| F_((2^61−1)^2) (Fq64) | 0,54 | 0,67 | 0,76 | 0,91 | 0,96 | **1,07** | 1,51 | | | |
| F_(3^30) (FqSwar) | 0,93 | **1,17** | 1,29 | | | | | | | |
| F_256 (FqTab) | 0,31 | 0,32 | 0,35 | 0,32 | 0,36 | 0,40 | 0,47 | 0,56-0,67 | 0,99 | 0,23 |
| F_(7^4) (FqTab) | 0,29 | 0,31 | 0,32 | 0,33 | 0,35 | 0,39 | 0,50 | 0,55-0,65 | 0,22 | 0,31 |

| Cuerpo | Umbral de `gcd` antes | Ahora |
|---|---|---|
| Fp con GMP | 384 | 640 |
| FpN2 | 4096 | 2048 |
| Fq, Fq64 con p de más de 32 bits | 384 | 1024 |
| Fq, Fq64 con p pequeño; FqSwar | 384 | 384 |
| FqTab | 384 | nunca |

**En FqTab el half-GCD no gana en ningún grado medido.** Con el umbral anterior, `gcd` en
F_256 o F_(7^4) era unas tres veces más lento que el Euclides clásico desde grado 384, y eso
ya ocurría antes de esta fase (FqTab se añadió en la fase 7 heredando el umbral de Fq64). Los
umbrales de `gcd_ext` no se han tocado; es probable que el de FqTab (192) también esté mal,
pero no se ha medido.

## Invariantes

- **Resultados idénticos bit a bit.** El resto de a·b entre m y el mcd mónico son únicos. El
  diferencial de 6974 líneas contra `develop` (el de la fase 9) es idéntico tras cada cambio.
- **Consumo idéntico del generador.** El cambio 1 solo actúa donde ningún producto puede pedir
  la raíz de la FFT; el 2 no hace productos de polinomios; el 3 solo elige camino.

## Verificación

| Test | Comprobaciones | Mutantes que fallan |
|---|---|---|
| `test_fase10_mulmod` | 36.655 | 5 de 5 (búfer sin limpiar: fallos y caída; 3012; 6704; 2; 1384) |
| `test_fase10_mcd` | 1.515 | 3 de 3 (282; 122; excepción) |

Los seis tests de la fase 9, que comparan `pow_mod` y la EDF con copias del algoritmo anterior
en frío, siguen pasando con el producto fusionado.

**Batería completa** (`build.py all`) en un checkout limpio, sobre el último commit de código
(`d4ed662`): «TODO CORRECTO», con 29 tests C++, el oráculo y 837 pruebas de pytest con
cobertura del 100 %.

Como en la fase 9, el trabajo se hizo en una sola sesión y sin revisión independiente: el
diferencial, los tests contra copias del algoritmo anterior y los mutantes la sustituyen solo
en parte.

## Pendiente

- **Repetir la suite completa** con la máquina en reposo, y la comparativa con FLINT cuando
  python-flint vuelva a cargarse.
- **`gcd_ext` de FqTab:** su umbral de half-GCD (192) es el heredado de Fq64 y probablemente
  esté tan mal como lo estaba el de `gcd`; no se ha medido. En general, `gcd_ext` sigue con
  polinomios en los cuerpos genéricos (cada paso reserva e invierte).
- **Oscilación de los escenarios de `gcd_ext`** (0,86-1,31x sin haberse tocado).
- **Producto modular con la tabla de la fase 8** (F_7, F_101 con grado ≥ 8): sigue reservando
  cuatro vectores por producto; una versión fusionada con la tabla ganaría en grados 8-32.
- **`mulmod_fusionable` sin AVX2** y con p ≤ 2^16 y grado ≥ 8: sin medir (no se fusiona).
- De la fase 9 siguen abiertos: las rutas en frío, F_2[x] empaquetado en bits, agrupar los mcd
  de `is_irreducible`, y de la fase 8, `prefer_newton` con 2^16 < p < 2^32 sin NTT.
