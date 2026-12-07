# Fase 16: NTT AVX2 en las transformadas fijas y umbral de hilos de la NTT

> **Origen.** Lo escribió otra sesión de IA que trabajó en paralelo (14-nov a 3-dic-2026)
> desde `develop` en `76a769c`, sin las fases 9 a 15 de este repositorio. Su «fase 9» es
> aquí la **fase 16** y su «investigación 2 (propuesta de fase 10)» es
> [investigacion-fase17.md](investigacion-fase17.md). El original completo, con la
> conversación y los prototipos, está en la rama `traspaso/fase9-fase10`.

Fecha: 15 de noviembre de 2026. Rama `traspaso/fase9-fase10` (en local, `feature/fase9-ntt`),
sobre `develop` en `76a769c` (las cabeceras de v1.0.0). Implementa las propuestas 1 y 2 de
[investigacion-fase16.md](investigacion-fase16.md). Las propuestas 3 a 9 siguen pendientes.

**Máquina:** Intel Core i5-1145G7 (4 núcleos / 8 hilos), Windows 11, g++ 16.2.0, GMP 6.3.0.
No es el Zen 3 de las fases anteriores: los tiempos absolutos no son comparables con los de
otros informes, y los umbrales nuevos están calibrados solo aquí.

## Resumen

| # | Cambio | Dónde | Medido |
|---|---|---|---|
| 1 | **Transformadas fijas por la NTT AVX2 de 32 bits** (p < 2^30 impar, con NTT y CPU con AVX2). `Reducer::reduce_ntt`, la división de Newton (`inverse_series_medio`, `divmod_with_inverse_medio`), el `Composer` y los productos de matrices del half-GCD usaban la NTT escalar radix 2; ahora despachan igual que `fft::convolve` | `polynomial.hpp` (`namespace medio`, `namespace hgcdw`) | `fp.ntt.divmod.d2000_1000` **4,24x**, `fp.ntt.pow_mod.d128_k5` **2,12x**, `fp.ntt.is_irreducible.d32` 1,29x, `fp.ntt.gcd_ext.d400` 1,12x |
| 1b | **Newton recalibrado para ese camino.** La reducción con módulo fijo usa la NTT desde grado 21 o 41 (antes 113) y la división aislada desde 73 o 125 (antes 225). Con p ≤ 2^16 la tabla del `Reducer` de la fase 8 se mantiene hasta grado 200: antes la NTT escalar la desplazaba desde grado 81, siendo más lenta | `polynomial.hpp` (`prefer_newton`, `medio::minimo`) | `reduce` 2-8x en F_998244353 entre grado 24 y 512; 3,5-5,9x en F_12289 y F_7681 entre grado 96 y 192 (con batería, ver abajo) |
| 2 | **Umbral de hilos de la NTT en palabras.** La segunda transformada directa se lanzaba en otro hilo desde 2^13 puntos, y crear el hilo (79 µs) costaba más que la transformada. Ahora desde 2^16 (radix 4 y radix 2 escalares) y desde 2^18 (AVX2) | `fft.hpp` (`kParWordMin`, `kParWord32Min`) | `fp.ntt.mul_auto.d2048` **2,37x**, `fp.ntt.mul_fft.d4096` 1,83x, `fast.ntt.toeplitz_lower_vec.n4096` 1,95x, `fast.ntt.toeplitz_lower_inverse.n8192` 1,71x |

**Suite C++** (128 escenarios, `run_bench.py interleave --per-scenario`, 3 rondas × 5
repeticiones, enchufado): **1,041x** de media geométrica sobre v1.0.0 y **los 128 checksums
iguales**. Datos en [`bench/results/fase16/`](../../bench/results/fase16/base-vs-fase16.md).

| Grupo / operación | Speedup |
|---|---|
| `fp.ntt` | **1,28x** |
| `fast` | 1,14x |
| `divmod` / `pow_mod` / `mul_auto` / `mul_fft` | 1,22x / 1,12x / 1,14x / 1,10x |
| `toeplitz_lower_vec` / `toeplitz_lower_inverse` | 1,95x / 1,21x |
| `fp.p7`, `fp.p101`, `fp.m61`, `fp.m127`, `fp.p256`, `fq.*` | 0,99-1,04x (sin cambios) |

El efecto se concentra en F_p con p primo NTT menor que 2^30, que en la suite es solo el
grupo `fp.ntt` y parte de `fast`. El resto del código no cambia.

| Escenario | v1.0.0 | Fase 16 | Speedup |
|---|---:|---:|---:|
| `fp.ntt.divmod.d2000_1000` | 201,8 µs | 47,6 µs | 4,24x |
| `fp.ntt.mul_auto.d2048` | 158,1 µs | 66,7 µs | 2,37x |
| `fp.ntt.pow_mod.d128_k5` | 1,439 ms | 679,5 µs | 2,12x |
| `fast.ntt.toeplitz_lower_vec.n4096` | 191,4 µs | 98,4 µs | 1,95x |
| `fp.ntt.mul_fft.d4096` | 244,5 µs | 134,0 µs | 1,83x |
| `fast.ntt.toeplitz_lower_inverse.n8192` | 1,318 ms | 769,7 µs | 1,71x |
| `fp.ntt.is_irreducible.d32` | 268,6 µs | 208,4 µs | 1,29x |
| `fast.ntt.toeplitz_lower_inverse.n1024` | 64,2 µs | 56,0 µs | 1,15x |
| `fp.ntt.gcd_ext.d400` | 293,6 µs | 262,9 µs | 1,12x |
| `fp.ntt.factor.d40` | 919,8 µs | 864,4 µs | 1,06x |
| `fp.ntt.mul_fft.d32768` | 1,500 ms | 1,473 ms | 1,02x |

**Regresiones.** Los diez escenarios que salieron por debajo de 0,95x se repitieron con 8
rondas ([repeticion_regresiones.md](../../bench/results/fase16/repeticion_regresiones.md)).
Ocho quedaron entre 0,99x y 1,07x. Dos siguen algo por debajo, los dos en código que esta
fase no toca:

- `fp.ntt.gcd.d500`: 0,95x (114,7 → 120,5 µs; 0,93x en la primera medida). Es el Euclides
  clásico en sitio de la fase 8; la misma rutina en F_101 y F_7 salió a 1,05x y 1,02x.
- `fp.p256.gcd_ext.d200`: 0,96x (GMP).

No se ha buscado la causa. Lo más probable es la colocación del código en el binario, pero
no está comprobado.

## Qué cambia

### 1. `namespace medio`: un espectro, dos representaciones

Hasta la fase 8 todas las rutas de transformada fija pasaban por `medio::directa` y
`medio::inversa`, que llamaban a `fft::word::transform` (escalar, radix 2, orden natural).
Ahora el espectro es un tipo, `medio::Esp`, con dos formas:

- `w`: 64 bits en orden natural, como antes (cualquier Fp64 con NTT);
- `v`: 8 carriles de 32 bits en el orden de la DIF (`fft::word::avx2::dif/dit/punto`).

Se elige con `medio::carriles32(tablas)`, que es la misma condición que usa
`fft::detail::convolve_word` (`t.word.w32.p != 0`: p < 2^30, n ≥ 16 y AVX2 en la CPU). El
orden de la DIF no importa porque todos los usos son «transformar, operar punto a punto,
invertir». Sin AVX2, o con p ≥ 2^30, el código que se ejecuta es el de antes.

- `medio::directa`, `inversa`, `producto`, `Fija` y `aplica` trabajan sobre `Esp`.
- `hgcdw::directa`, `fma2` y `final_` (productos de matrices 2×2 del half-GCD) también.
- **Invariante del camino de 32 bits:** el factor n⁻¹ va dentro de `avx2::punto`, no en la
  inversa. Todo espectro que llega a `medio::inversa` tiene que ser un producto de
  exactamente dos transformadas directas, o una suma de productos así. Está documentado en
  el código y lo cubre el test (el control negativo de abajo rompe justo eso).
- **Generador aleatorio:** las tablas se piden en los mismos puntos y con las mismas
  funciones (`fft::tablas_sin_rng` en las rutas que no deben consumirlo). El test comprueba
  que con la caché de FFT vacía no se consume el generador.

### 1b. Umbrales de Newton y tamaño mínimo

Con la transformada 4-9 veces más barata, Newton gana mucho antes. `prefer_newton` tiene una
rama nueva para Fp64 con el camino de 32 bits y NTT disponible para los dos tamaños:

| Uso | Antes | Ahora (sobre `small` = min(grado del divisor, grado del cociente + 1)) |
|---|---|---|
| Amortizada (`Reducer`), la escolar no acumula en 64 bits (F_998244353) | 112 | **20** |
| Amortizada, la escolar sí acumula en 64 bits (F_469762049, F_65537) | 112 | **40** |
| Amortizada, con tabla del `Reducer` (p ≤ 2^16, grado ≤ 384) | 80 | **200** |
| Aislada (`divmod`), la escolar no acumula en 64 bits | 224 | **72** |
| Aislada, la escolar sí acumula en 64 bits | 224 (384 con p < 2^16) | **124** |

`medio::minimo(p)` baja de 64 a 16 en ese camino para `Reducer`, `inverse_series` y
`divmod_with_inverse`. El `Composer` y el half-GCD conservan el mínimo de 64: no se han
recalibrado.

**Valores del i5.** Los que quedan en el código son los del Zen 3: ver
[Recalibración en el Zen 3](#recalibración-en-el-zen-3-5-dic-2026).

El 80 → 200 corrige además un despacho malo de v1.0.0: con p ≤ 2^16 primo NTT (F_12289,
F_7681) y grado entre 81 y 384, el `Reducer` prefería la NTT escalar a la tabla de la
fase 8, que es más rápida hasta grado 200 aproximadamente.

### 2. Umbral de hilos

`kParWordMin` pasa de 2^13 a 2^16 y se añade `kParWord32Min` = 2^18 para el camino AVX2
(valores del i5; en el Zen 3 quedan en 2^15 y 2^17, ver la recalibración).
`kParLimbMin`, `kParChunk` y el umbral del Karatsuba paralelo no se tocan. No se ha
implementado el grupo de hilos persistente que menciona la propuesta 2.

## Calibración

Todo en `bench/results/fase16/`. Las tres se pueden repetir en otra máquina.

**Newton** ([calibra_newton32.txt](../../bench/results/fase16/calibra_newton32.txt),
`bench/calibra_newton32.cpp` compilado con la NTT forzada, desactivada y por defecto).
Cociente sin NTT / con NTT, enchufado:

| Cuerpo | Amortizada (`Reducer::reduce`) | Aislada (`divmod`) |
|---|---|---|
| F_998244353 | 0,70x a 16, 1,24x a 20, 2,5x a 32, 4,8x a 64, 9,7x a 128, 19,7x a 256 | 0,88x a 56, 1,08x a 64, 1,52x a 96, 2,4x a 128, 5,7x a 256 |
| F_469762049, F_65537 | 1,02x a 32, 1,03-1,11x a 40, 1,5-1,6x a 48, 2,2-2,4x a 64 | F_469762049: 0,51x a 80, 1,47x a 96. F_65537: 0,87-0,93x a 112, 1,06-1,14x a 128 |
| F_12289, F_7681 (frente a la tabla) | 0,79-0,85x a 128, 0,90-1,00x a 192, 1,17-1,24x a 224, 1,4-1,6x a 256 | como F_65537 |

Comprobación con los umbrales finales (mínimo de 2-4 pasadas por compilación): la
compilación por defecto queda a menos de un 10 % de la mejor de las dos rutas en todas las
filas salvo en las fronteras (F_998244353 a grado 20: 1,15x) y en tres filas bimodales (ver
«Incidencias»).

**Antes y después** ([antes-despues-newton32.txt](../../bench/results/fase16/antes-despues-newton32.txt)),
el mismo programa contra las cabeceras de v1.0.0 y las de esta fase. **Medido con batería**,
con el procesador limitado: solo valen los cocientes de cada fila.

| Cuerpo | `reduce`, v1.0.0 / fase 16 | `divmod`, v1.0.0 / fase 16 |
|---|---|---|
| F_998244353 | 1,0x hasta grado 20; 1,4-2,4x de 24 a 40; 3,1-8,0x de 48 a 112; 3,1-3,8x de 128 a 512 | 1,0x hasta 80; 1,5-2,5x de 96 a 128; 1,9-5,1x de 160 a 512 |
| F_469762049, F_65537 | 1,0x hasta 40; 1,5x a 48; 1,8-2,4x de 56 a 80; a 96 y 112, 2,8-2,9x en F_65537 y 5,7-8,1x en F_469762049; 2,6-3,9x desde 128 | F_469762049: 1,5-2,4x de 96 a 128 y 2,1-3,5x desde 160. F_65537: sin cambio claro hasta 160, 1,2-1,4x a 192 y 224, 3,2-4,0x desde 256 |
| F_12289, F_7681 | 1,0x hasta 80 (tabla); 3,5-5,9x de 96 a 192; 2,9-3,5x desde 224 | 1,0x hasta 160; 1,4-2,5x de 192 a 256 |

**Hilos** ([calibra_hilos.txt](../../bench/results/fase16/calibra_hilos.txt),
`bench/calibra_hilos.cpp` con `-DALCP_PAR_WORD_MIN=4096`). Tiempo con un hilo / tiempo con
hilos; mayor que 1 significa que los hilos ganan:

| Transformada | AVX2 (F_998244353) | Radix 4 (F_(29·2^57+1)), en reposo | Radix 4, tras 40 min de carga |
|---|---|---|---|
| 2^13 | 0,39x | 0,76x | 0,70x |
| 2^14 | 0,57-0,66x | 0,91x | 0,81x |
| 2^15 | 0,73-0,81x | 1,04x | 0,92x |
| 2^16 | 0,78-0,85x | 1,20x | 0,92x |
| 2^17 | 0,99-1,04x | 1,23x | 0,97x |
| 2^18 | 1,08-1,12x | 1,32x | 1,08x |
| 2^19 | 1,14-1,17x | 1,26x | 1,09x |
| 2^20 | 1,02-1,05x | 1,39x | 1,18x |

En la segunda tanda los tiempos de un hilo eran los mismos y los de dos hilos un 20-30 %
peores: el portátil reparte peor el turbo entre núcleos cuando está caliente. El umbral del
radix 4 (2^16) es el cruce en reposo; en caliente pierde un 3-8 % en 2^16 y 2^17. El del
AVX2 (2^18) sale igual en las dos tandas.

**Half-GCD** ([calibra_hgcd_i5.txt](../../bench/results/fase16/calibra_hgcd_i5.txt),
`-DSOLO_FP64 -DALCP_HGCD_UMBRAL=512`). Con los productos de matrices ya en AVX2, en
F_998244353 el half-GCD forzado sigue perdiendo en `gcd` hasta grado 1536 (0,83-0,88x),
empata a 2048 (1,02x) y gana 1,62x a 4096; en `gcd_ext` gana desde 512 (1,6x; 2,2x a 1024).
**`umbral_hgcd` no cambia** (1792 / 256).

## Recalibración en el Zen 3 (5-dic-2026)

Medido en el Zen 3 de referencia (Ryzen 7 7730U, 8 núcleos y 16 hilos), **en batería**, con el
mínimo de tres pasadas alternadas de cada variante. Valen los cocientes. Resultados en
[calibra_hilos_zen3.txt](../../bench/results/fase16/calibra_hilos_zen3.txt) y
[calibra_newton32_zen3.txt](../../bench/results/fase16/calibra_newton32_zen3.txt).

**Hilos** (un hilo / con hilos; > 1, ganan los hilos):

| Tamaño | radix 4 | AVX2 |
|---|---|---|
| 2^14 | 1,01x | 0,46x |
| 2^15 | 1,17x | 0,73x |
| 2^16 | 1,37x | 0,92x |
| 2^17 | 1,29x | 1,13x |
| 2^18-2^19 | 1,37x | 1,22-1,27x |

Quedan `kParWordMin` = 2^15 y `kParWord32Min` = 2^17. En el i5 eso pierde un 3-8 % en esos
dos tamaños.

**Newton** (escolar / Newton por la NTT; > 1, gana Newton). Los cinco umbrales tienen nombre en
`medio::UmbralesNewton32`; `prefer_newton` y `tests/test_fase16_ntt32.cpp` leen las mismas
constantes, y el test prueba u − 1, u y u + 1 de cada una.

| Uso | i5 | Zen 3 | Cruce medido en el Zen 3 |
|---|---|---|---|
| Amortizada, la escolar no acumula en 64 bits | 20 | **20** | F_998244353: 1,06x a 20 |
| Amortizada, la escolar acumula | 40 | **48** | F_469762049 y F_65537: 0,93x a 40, 1,15x a 48 |
| Amortizada, con tabla del `Reducer` | 200 | **224** | F_12289 y F_7681: 0,84x a 192, 1,05x a 224 |
| Aislada, la escolar no acumula | 72 | **88** | F_998244353: 0,97x a 80, 1,33x a 96 |
| Aislada, la escolar acumula | 124 | **192** | F_65537, F_12289 y F_7681: 0,75x a 160, 1,01x a 192 |

Con los valores del Zen 3, el i5 pierde como mucho un 10 % entre los umbrales de cada máquina.
Los umbrales eligen el camino, no el resultado: test_fase16_ntt32 (58), test_fase8_reducer (219)
y test_fase6_newton (30) pasan sin fallos.

## Comparativa con FLINT (5-dic-2026)

En el Zen 3, **enchufado**, con todo lo de la rama `refactor/limpieza` (fases 9 a 16):
`bench/compare_libs.py --libs alcp_native,flint` (python-flint 0.9.0), dos pasadas que
coinciden en un ±2 %, y el mínimo de las dos. Los 16 escenarios dan el mismo hash del
resultado en las dos librerías. Datos en
[fase16_zen3.txt](../../bench/results/comparativa/fase16_zen3.txt).

| Escenario | alcp | FLINT | FLINT / alcp | Fase 9 |
|---|---|---|---|---|
| `fp30.mul.d100` | 1,5 µs | 3,6 µs | 2,40x | |
| `fp30.mul.d1000` | 9,8 µs | 69,1 µs | 7,05x | |
| `fp30.mul.d10000` | 174 µs | 1680 µs | **9,64x** | |
| `fp30.divmod.d4000` | 75 µs | 679 µs | **9,05x** | |
| `fp30.gcd.d1000` | 261 µs | 579 µs | 2,22x | 2,33x |
| `fp30.irred.d400` | 35,8 ms | 220 ms | **6,15x** | 3,63x |
| `fp30.factor.d300` | 5,38 ms | 23,4 ms | **4,35x** | 1,11x |
| `fp101.factor.d40` | 60,4 µs | 70,9 µs | 1,17x | 1,00x |
| `fp101.factor.d100` | 316 µs | 449 µs | 1,42x | 1,42x |
| `fp101.irred.d200` | 3,42 ms | 7,61 ms | 2,23x | |
| `fp127.mul.d500` | 255 µs | 325 µs | 1,27x | |
| `fp127.factor.d20` | 606 µs | 2,60 ms | 4,29x | 3,35x |
| `f2e8.mul.d1000` | 261 µs | 762 µs | 2,92x | |
| `f2e8.factor.d30` | 111 µs | 8,41 ms | **75,6x** | 54x |
| `f3e30.mul.d200` | 292 µs | 520 µs | 1,78x | 1,84x |
| `f3e30.factor.d5` | 557 µs | 2,08 ms | 3,73x | 2,57x |

**Media geométrica: 3,88x** (mínimo 1,17x, máximo 75,6x). alcp es más rápido en los 16
escenarios. La columna «Fase 9» viene de `fase9.md` (otra sesión de medida, otro estado de la
máquina): sirve como orientación, no como comparación exacta.

## Método e incidencias

- **Deriva dentro de una pasada.** La primera comparación alternaba ejecuciones completas
  de la suite (base, fase 16, base, …). Tres escenarios de `fq.m61e2`, que no usan nada de lo
  cambiado, salieron a 0,67-0,73x. Repetido solo ese grupo con 8 rondas y alternando el
  orden, quedó en 0,98-1,04x. Por eso las cifras de este documento son del intercalado
  escenario a escenario de `run_bench.py`.
- **Filas bimodales.** En `calibra_newton32`, alguna fila suelta cambia un 20-90 % entre
  ejecuciones del mismo binario (F_7681 a grado 32: 0,23 o 0,42 µs; también F_469762049 a
  28 y F_65537 a 32). Aparece en rutas idénticas en las tres compilaciones, así que no es
  el umbral; lo más probable es la alineación de la memoria de cada ejecución. No se ha
  investigado más.
- **Batería.** La tabla «Antes y después» se midió al final, ya sin corriente. El resto de
  medidas se hicieron enchufado.
- **Rutas largas en Windows.** El clon estaba en una ruta de 188 caracteres y `build.py
  module` fallaba al escribir su sello en `build/` (límite de 260). `build.py all` se pasó
  sobre una copia del árbol de trabajo en una ruta corta.
- **Sin revisión independiente.** Las fases 6 a 8 pasaron una revisión adversaria por
  rama; esta no. Lo que hay es el test nuevo, el control negativo y la batería completa.

## Pruebas

- **`tests/test_fase16_ntt32.cpp`** (58 comprobaciones):
  - primitivas de `medio` por los dos caminos, con siete primos (998244353, 469762049,
    1004535809, 65537, 12289, 2013265921 y 29·2^57 + 1), entradas aleatorias y con todos
    los coeficientes a p − 1;
  - `Reducer`, `divmod` e `inverse_series` frente a la escolar alrededor de cada umbral
    nuevo (los de `medio::UmbralesNewton32`, a los dos lados de cada uno);
  - `pow_mod` y `Composer` frente a referencias escolares; `gcd` y `gcd_ext` por half-GCD
    frente al clásico;
  - producto NTT frente a Kronecker en `kParWordMin`, `kParWord32Min` y la mitad de cada uno;
  - con la caché de FFT vacía, las rutas nuevas no consumen el generador aleatorio.
- **Control negativo:** cambiando en `hgcdw::fma2` la suma de los dos productos por una
  asignación, el test falla en 7 comprobaciones.
- **`tests/test_fase7_hgcd.cpp`** adaptado a la nueva firma de `hgcdw::fma2`.
- **`build.py all`: «TODO CORRECTO»** (entorno virtual con Python 3.13, pybind11 3.1.0,
  pytest 9.2.0, hypothesis 6.170, numpy 2.5 y pytest-cov 7.1):
  - 22 tests C++;
  - oráculo: `xcheck`, 924 comprobaciones contra las prácticas Python originales;
  - el módulo `alcp_native` compila y se importa;
  - pytest: **837 pruebas correctas** y 1 omitida por diseño, con **cobertura del 100 %**
    en líneas y ramas del paquete `alcp`.
- **No ejecutado en esta sesión de la otra IA:** la cobertura C++ y la comparativa con FLINT.
  Las dos se hicieron después (ver «Comparativa con FLINT» y «Puertas de calidad»).

## Puertas de calidad (7-dic-2026)

Puertas de ub-mode sobre la rama integrada, antes de publicar la versión 1.1.0.

- **Cobertura C++** (`build.py cov-cpp`, `-O0`, 77 pasos correctos): **89,2 %** de líneas,
  97,0 % de funciones y 79,8 % de ramas. Con `-O0` no se compilan las rutas AVX2 ni las
  tablas de 32 bits (dependen de `__OPTIMIZE__`): `build_tables32`, `usa_tabla` o `de_filas`
  salen a 0 % aquí, pero las ejecuta la batería normal (`-O2`). gcov pierde además las
  cuentas de las lambdas genéricas que recibe `detail::con_acc_fma` (sus líneas salen a 0
  aunque la línea que las llama se ejecute cientos de miles de veces).
- **Hueco real cerrado:** la rama multi-limb de `fft::transform` (Fp con p ≥ 2^62) no la
  ejecutaba ningún test. `test_fase5` la compara ahora con la DFT por definición; un mutante
  que se salta la transformada falla (la sola identidad directa + inversa no lo detectaba).
- **CRAP en C++:** crapper no trata C++; se calculó con la misma fórmula, la complejidad
  ciclomática de cada función (contando `if`, `for`, `while`, `case`, `catch`, `&&`, `||` y
  `?`) y la cobertura de sus líneas en el LCOV. De 647 funciones, 57 tienen CRAP ≥ 10:
  - unas 10 por falta de cobertura, todas explicadas por lo anterior (rutas de `-O2` o
    lambdas);
  - el resto, cubiertas al 100 % y con CC de 10 a 34: despachadores (`Poly::mul`,
    `prefer_newton`, `umbral_hgcd`) y núcleos calientes (`mul_extension`, `resto`,
    `convolve_word`, `FqTab::construir`).
- **CRAP ≥ 10 partido (rama `refactor/crap`, 7-dic-2026):** como CRAP ≥ CC, se partieron
  todas las funciones propias con CC ≥ 10; ninguna queda por encima de 9 (las lambdas cuentan
  dentro de su función). Diez commits, de `5c89e40` a `95b2fe2`. Cómo se probó:
  - pins byte a byte contra las cabeceras de `main` (mismos resultados y mismo consumo del
    generador), en perfil portable y `-march=native`: políticas de despacho, tablas FFT,
    convolución, Kronecker, productos de `Poly`, mcd/DDF/factorización y `FpN::pow` con
    `toeplitz_divmod`;
  - `build.py tests` tras cada commit;
  - la suite intercalada frente a `main`: 1,003x y 1,002x de media global en dos pasadas,
    con todos los checksums iguales.
- **Trampa de rendimiento al partir:** sacar un bucle caliente a una función aparte puede
  cambiar cómo lo compila GCC aunque el bucle sea idéntico. `mul_school64` (1000 × 1000 en
  F_7) pasó de 306 a unos 500 µs, y la suite no lo veía porque solo mide grados 64 y 512.
  Se arregló con `[[gnu::always_inline]]` en todos los núcleos escolares separados. Los
  escenarios que aún salen por debajo de 0,95x en la suite (`fp.p7.elem_pow`,
  `fast.p7.toeplitz_divmod`, `fq.q7e4.mul_school.d128`) no se reproducen en programas
  aislados, o su código no cambió: son efectos de colocación del código en la unidad de
  compilación grande (con `-falign-functions=64 -falign-loops=64` desaparece la diferencia
  de `elem_pow`).
- **CRAP en Python:** ninguna función del paquete `alcp` llega a 10; la mayor es 9.
- **Mutantes** (mutator falla en Windows al borrar sus trabajadores, así que se aplicaron con
  un script sobre una copia, con los mismos sitios que da `mutator --scan`):
  - `include/alcp/field.hpp`: 22 sitios, 21 muertos. Los tres supervivientes iniciales
    (reservas de `fields_match` para tipos de terceros y `bits_entre` con p = 0) mueren con
    `test_reservas_de_cuerpo` en `test_robustez`. Queda uno equivalente: en `pow_binaria`,
    `if (e > 0)` → `e >= 0` solo añade un cuadrado final que no se usa. La rama `q == 2` de
    `fft_capacidad` era código muerto (v2(1) = 0) y se ha quitado.
  - `python-bindings/alcp/_pretty.py`: 61 sitios, 61 muertos tras añadir el caso `2a·x²` a
    `test_representacion`.
  - El resto del paquete Python (unos 500 sitios) no se ha mutado.
- **Duplicados:** dryer no encuentra ninguno ≥ 0,8 en `include/` ni en `tests/`.
- **Rendimiento de `str()`:** partir `_pretty.polinomio` en piezas lo hizo un 22-25 % más
  lento; con el bucle de nuevo en un solo método (`_Terminos.textos`) queda igual con
  grado 20000 (9,1 ms) y un 5 % más lento con 200 polinomios de grado 299 (35,5 frente a
  33,7 ms).

## Pendiente

- Integrar `refactor/crap` en `main` (ver «Puertas de calidad»).
- Añadir a la suite un producto escolar de grado ~1000, para que detecte regresiones como
  la de `mul_school64`.
- Mutar el resto del paquete Python y otras cabeceras C++.
- La suite `run_bench.py` en el Zen 3 frente a `cf91b5b`.
- Repetir enchufado la recalibración del Zen 3 (se hizo en batería) y la calibración del
  half-GCD. Los umbrales de hilos dependen del número de núcleos y de lo que cueste crear un
  hilo en cada sistema.
- Recalibrar el tamaño mínimo del `Composer` y del half-GCD (siguen en 64) con el camino AVX2.
- Llevar el radix 4 (`dif_r4`/`dit_r4`, 2^30 ≤ p < 2^62) a las transformadas fijas, que
  para esos primos siguen en radix 2.
- Grupo de hilos persistente en lugar de `std::async`: abarataría también el Karatsuba
  paralelo y la FFT genérica (`fq.m61e2.mul_fft.d1024` es 1,33x más rápido con un hilo).
- Buscar la causa de `fp.ntt.gcd.d500` a 0,95x.
- Propuestas 3 a 9 de [investigacion-fase16.md](investigacion-fase16.md).
