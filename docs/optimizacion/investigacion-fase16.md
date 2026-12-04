# Investigación: siguientes optimizaciones (propuesta de fase 9)

> **Origen.** Lo escribió otra sesión de IA que trabajó en paralelo (14-nov a 3-dic-2026)
> desde `develop` en `76a769c`, sin las fases 9 a 15 de este repositorio. Su «fase 9» es
> aquí la **fase 16** y su «investigación 2 (propuesta de fase 10)» es
> [investigacion-fase17.md](investigacion-fase17.md). El original completo, con la
> conversación y los prototipos, está en la rama `traspaso/fase9-fase10`.

Fecha: 14-15 de noviembre de 2026. Punto de partida: `main` en `6706b20` (v1.0.0, final de la
fase 8). **No cambia el código de la librería**: todo son prototipos fuera de ella,
comparados con la librería sin modificar.

> **Estado:** las propuestas 1 y 2 están implementadas en la rama `traspaso/fase9-fase10`;
> resultados en [fase9.md](fase16.md).

## Método y condiciones

- **Máquina:** Intel Core i5-1145G7 (Tiger Lake, 4 núcleos / 8 hilos), Windows 11. No es el
  Zen 3 de las fases anteriores: los tiempos absolutos no son comparables, los cocientes sí.
- **Compilador:** g++ 16.2.0 (MSYS2 ucrt64), GMP 6.3.0, `-std=c++23 -O3` portable,
  `-static -lgmpxx -lgmp -Wa,-mbig-obj`. Las fases anteriores usaron g++ 15.2.
- **Línea base:** `bench_suite` completo: **los 128 checksums coinciden** con
  `bench/results/fase8/suite-fase8.json`. Suma de medianas 0,82 s (0,51 s en el Zen 3).
- **Medidas:** cada prototipo comprueba que su resultado es idéntico al de la librería y
  mide el mínimo de 5-9 repeticiones. Las cifras de este documento son de una pasada final
  **en serie**, sin otros procesos midiendo o compilando.
- **Medido** = prototipo ejecutado frente a la librería con salida idéntica. **Estimado** =
  extrapolación de piezas medidas; se indica en cada caso.

### Dónde está el tiempo de la suite (medido aquí)

| Grupo | Tiempo | % | Backend |
|---|---:|---:|---|
| `fp.p256` | 478 ms | 58,3 % | `Fp` (GMP) |
| `fq.m61e2` | 123 ms | 15,0 % | `Fq64` genérico (`std::vector` por elemento) |
| `fp.m127` | 103 ms | 12,5 % | `FpN2` |
| `fp.m61` | 49 ms | 6,0 % | `Fp64` sin NTT |
| `fp.ntt` | 27 ms | 3,3 % | `Fp64` con NTT |
| resto (7 grupos) | 40 ms | 4,9 % | |

## Resumen

| # | Propuesta | Tipo | Medido | Esfuerzo |
|---|---|---|---|---|
| 1 | **NTT AVX2 en las rutas de transformada fija** (`medio::`: `Reducer`, `Composer`, Newton, half-GCD), que hoy usan la NTT escalar | Implementación | Reducción 3,3-9x; **producto modular 2,2-5,2x**; `pow_mod` 2,2-5,2x (p < 2^30 con NTT, n ≥ 64) | Bajo-medio |
| 2 | **Umbral de hilos de la NTT en palabras** (y grupo de hilos persistente en lugar de `std::async`) | Implementación | `std::async` cuesta 79 µs por tarea; con 1 hilo, `fp.ntt.mul_auto.d2048` va **2,9x** más rápido y `mul_fft.d4096` 1,9x | Muy bajo |
| 3 | **`FpN<3>` y `FpN<4>`**: F_p de 129-256 bits sin GMP | Nuevo backend | Grupo `fp.p256`: **2,32x** de media geométrica, 378 → 207 ms, 16 checksums iguales | Medio (prototipo hecho) |
| 4 | **Envoltura cíclica** cuando L = 2^k + e con e pequeño | Algoritmo | 1,6-1,95x en el producto (hasta 4,3x sumado al punto 2) | Bajo |
| 5 | **`is_irreducible` de Rabin** con duplicación de Frobenius por composición | Algoritmo | 2,0-4,5x con irreducibles de grado 400-1024; 0,76-1,23x con entradas aleatorias (heurística sin afinar) | Medio |
| 6 | **EDF por la norma** (von zur Gathen–Shoup) en lugar de elevar a (q^r − 1)/2 | Algoritmo | 2,6-12,3x con factores de grado ≥ 16-50; pierde con grado ≤ 8 y q pequeño (hace falta umbral) | Medio |
| 7 | **`x^q mod f` de izquierda a derecha** con desplazamientos | Implementación | 1,16-2,0x; inmediato si q < n | Muy bajo |
| 8 | **F_2[x] empaquetado en bits con PCLMULQDQ**, y F_(2^k)[x] por Kronecker sobre él | Nuevo backend | F_2[x]: producto 10-33x contando conversiones desde grado 512 (58-300x el núcleo), MCD 24-31x; F_256[x]: 27-43x | Alto |
| 9 | **Elementos de F_(p^n) en línea** (sin `std::vector` por elemento) | Implementación | 1,6-2,9x por operación con n ≤ 6; nada con n = 8 | Medio |

Recomendación: 1 y 2 primero (baratas, medidas, y arrastran a `pow_mod`, `factor`,
`is_irreducible`, `divmod` y `gcd` en los cuerpos con NTT). Después 3, que ataca el 58 % del
tiempo de la suite. 4 y 7 son pequeñas y seguras. 5 y 6 cambian el algoritmo y necesitan
umbrales. 8 es la mayor ganancia posible, pero solo para característica 2.

## Detalle

### 1. La NTT AVX2 no llega a la reducción modular

`fft::detail::convolve_word` usa la NTT AVX2 de 32 bits de la fase 7
(`fft.hpp`, `word::avx2::dif/dit/punto`). Pero todo el código de transformadas fijas de la
fase 6 pasa por dos funciones, `medio::directa` y `medio::inversa`
(`polynomial.hpp:320-321`), que llaman a `fft::word::transform`: la NTT **escalar** radix 2
con permutación. De ahí cuelgan `Reducer::reduce_ntt`, `Composer`, `inverse_series_medio`,
`divmod_with_inverse_medio` y los productos de matrices del half-GCD (19 llamadas en
`polynomial.hpp`).

Consecuencia medida: en F_998244353 **reducir cuesta entre 4 y 9 veces más que multiplicar**.
Por debajo del umbral de Newton (112) la reducción es además la escolar.

Prototipo `rabin/redavx.cpp`: el mismo `reduce_ntt` (mismo algoritmo, mismas tablas de
`fft::tablas_sin_rng`) con `avx2::dif/punto/dit` sobre `uint32_t`. 3.136 comparaciones con
`Reducer::reduce`, 0 diferencias.

| Cuerpo, grado n | Producto | `reduce` actual | `reduce` AVX2 | Producto modular | `pow_mod(a, q)` |
|---|---:|---:|---:|---:|---:|
| F_998244353, 32 | 1,08 µs | 1,66 µs | 0,44 µs (3,8x) | 2,74 → 1,52 µs (1,8x) | 1,7x |
| F_998244353, 64 | 0,64 µs | 5,31 µs | 0,73 µs (7,2x) | 5,95 → 1,38 µs (4,3x) | 4,3x |
| F_998244353, 100 | 1,26 µs | 11,72 µs | 1,31 µs (8,9x) | 12,98 → 2,57 µs (5,0x) | 5,1x |
| F_998244353, 400 | 4,87 µs | 26,43 µs | 5,34 µs (5,0x) | 31,31 → 10,22 µs (3,1x) | 3,0x |
| F_998244353, 2000 | 23,6 µs | 124,8 µs | 25,7 µs (4,9x) | 148,4 → 49,3 µs (3,0x) | 3,0x |
| F_65537, 128 | 1,23 µs | 5,68 µs | 1,38 µs (4,1x) | 6,90 → 2,61 µs (2,6x) | 2,7x |
| F_469762049, 100 | 1,16 µs | 11,62 µs | 1,29 µs (9,0x) | 12,78 → 2,45 µs (5,2x) | 5,2x |

- El cambio está centralizado: `medio::Fija` pasaría a guardar la transformada en orden DIF
  (32 bits) y `directa`/`inversa` a despachar como `convolve_word`. Todos los usos siguen el
  patrón «transformar, producto punto a punto, invertir», así que el orden no importa.
- Con esto Newton gana ya desde n = 16-32: hay que recalibrar `prefer_newton` y `medio::kMin`.
- **Generador:** no cambia; las tablas se piden en el mismo punto.
- **No medido:** el `Composer` y el half-GCD con AVX2 (usan las mismas dos funciones, pero no
  se han prototipado). Para 2^30 ≤ p < 2^62 lo análogo es `dif_r4/dit_r4` (escalar radix 4).
- **Estimado:** con p < 2^15 sin NTT (F_7, F_101) se puede multiplicar y reducir con un primo
  NTT auxiliar, como ya hace `FqSwar`, mientras n·(p−1)² < p'. Interesa por encima de
  n = 384, donde ya no hay tabla del `Reducer`: en grado 400 el producto de F_101 (Kronecker)
  tarda casi el doble que el de F_998244353 (9,1 frente a 4,9 µs, medido).

### 2. Lanzar un hilo cuesta más que el producto

`kParWordMin = 2^13` (`fft.hpp:1073`) se calibró en la fase 3 con la NTT escalar. Con AVX2
una transformada de 8192 puntos tarda unos 12 µs, y `std::async(std::launch::async)` crea
un hilo nuevo cada vez: **79 µs por tarea** en esta máquina (medido con una tarea vacía).

Suite sin modificar, con hilos frente a `ALCP_THREADS=1` (mínimo de 2 pasadas × 7 repeticiones):

| Escenario | Con hilos | 1 hilo | 1 hilo es |
|---|---:|---:|---:|
| `fp.ntt.mul_auto.d2048` | 123,2 µs | 41,9 µs | **2,94x más rápido** |
| `fp.ntt.mul_fft.d4096` | 186,5 µs | 100,3 µs | 1,86x más rápido |
| `fast.ntt.toeplitz_lower_vec.n4096` | 140,8 µs | 51,4 µs | 2,74x más rápido |
| `fast.ntt.toeplitz_lower_inverse.n8192` | 794,7 µs | 440,1 µs | 1,81x más rápido |
| `fq.m61e2.mul_fft.d1024` | 17,3 ms | 13,0 ms | 1,33x más rápido |
| `fp.ntt.mul_fft.d32768` | 938,8 µs | 1002,1 µs | 1,07x más lento |
| `fp.ntt.mul_karatsuba.d4096` | 1,79 ms | 4,58 ms | 2,6x más lento |
| `fq.m61e2.mul_fft.d4096` | 47,6 ms | 70,3 ms | 1,5x más lento |

- Los resultados publicados del Zen 3 apuntan a lo mismo: `fp.ntt.mul_auto.d2048` tarda
  140 µs en la suite, cuando el producto de grado 1000 de la comparativa con FLINT tarda 9,3 µs.
- Arreglo mínimo: subir `kParWordMin` del camino AVX2 hasta 2^17 o más (aquí, con 131 072
  puntos, los hilos solo ganan un 7 %). Arreglo de fondo: un grupo de hilos persistente (la propuesta
  10 de la fase 5), que también abarata el Karatsuba paralelo.
- **Generador y resultados:** no cambian.

### 3. `FpN<4>`: F_p de 129-256 bits sin GMP

`fpn.hpp` solo implementa N = 2 («N = 3, 4 quedan pendientes»). El grupo `fp.p256` va por
GMP y es el 58 % del tiempo de la suite.

Prototipo `fpn4/fpn4.hpp` (`FpN3` y `FpN4`, mismo diseño que `FpN2`: representante canónico,
doble REDC, acumulador de 2N+1 palabras). Verificación:

- 21.970.378 comprobaciones de elementos frente a `Fp` (17 primos para N = 4 y 9 para N = 3),
  0 fallos; misma secuencia del generador en `random()` y `fft_base_root()`.
- `Poly<FpN4>` frente a `Poly<Fp>`: 2.870 casos por configuración, 0 fallos de valor.
- Los 16 checksums de `fp.p256` iguales a los de GMP; los 14 de `fp.m127` no cambian.

| Escenario | GMP | FpN4 | Ganancia |
|---|---:|---:|---:|
| `elem_muladd.n200000` | 37,39 ms | 10,02 ms | 3,73x |
| `elem_inv.n50000` | 70,78 ms | 65,90 ms | 1,07x |
| `elem_pow.n2000` | 26,92 ms | 20,70 ms | 1,30x |
| `mul_school.d64` / `.d512` | 3,09 / 8,30 ms | 0,93 / 2,56 ms | 3,33x / 3,25x |
| `mul_karatsuba.d512` / `.d2048` | 2,86 / 24,96 ms | 0,80 / 6,42 ms | 3,57x / 3,89x |
| `mul_fft.d4096` / `.d8192` | 18,19 / 45,82 ms | 18,56 / 25,57 ms | 0,98x / 1,79x |
| `mul_auto.d2048` | 3,60 ms | 3,53 ms | 1,02x |
| `divmod.d1000_500` | 3,80 ms | 2,44 ms | 1,55x |
| `gcd.d300` / `gcd_ext.d200` | 11,77 / 13,12 ms | 3,19 / 3,65 ms | 3,69x / 3,59x |
| `pow_mod.d64_k1` | 82,07 ms | 34,48 ms | 2,38x |
| `is_irreducible.d12` / `factor.d12` | 7,94 / 17,25 ms | 2,42 / 5,35 ms | 3,28x / 3,22x |
| **Media geométrica / suma** | 377,9 ms | 206,5 ms | **2,32x** / 1,83x |

- **Hace falta tocar las cabeceras.** Con `polynomial.hpp` y `kronecker.hpp` sin cambios la
  media es 1,49x: `mul_auto`, `gcd_ext` y `pow_mod` caen en ramas pensadas para elementos de
  F_q y salen 4-8x **más lentos** que GMP, y 181 casos consumen el generador en otro momento.
  El parche (`fpn4/patch_headers.py`) extiende a N = 3, 4 las ramas de `FpN2` y elimina las
  dos cosas (0 diferencias de generador).
- **Lo que queda en ese grupo:** `elem_inv` es el mismo `mpz_invert` (1,4 µs); `mul_fft` no
  tiene NTT propia. Medido aparte: el producto en forma de Montgomery cuesta 22-25 ns frente
  a 43-45 ns del doble REDC, y la mariposa 27 frente a 46 ns (1,7x).
- **No hecho:** `FpN3` está verificado pero no medido; los umbrales se calibraron con un solo
  primo en esta máquina; el binding y los tests del repo no se han pasado con el parche.
- **Rareza sin explicar:** `fp.p256.elem_muladd` con GMP tarda 77 ms si es el primer
  escenario del proceso y 37 ms si no. La tabla usa el orden robusto.

### 4. Envoltura cíclica cuando la longitud pasa poco de 2^k

`fft::convolve` usa n = 2^ceil(log2 L) (`fft.hpp:1185`). Dos polinomios de grado 2^j dan
L = 2^(j+1) + 1 y pagan una transformada del doble. La envoltura (ya usada en el half-GCD)
calcula la convolución cíclica de tamaño 2^k y corrige los e = L − 2^k coeficientes que se
solapan con e(e+1)/2 productos directos.

Prototipo `rabin/varios.cpp` (parte B), F_998244353, resultado idéntico:

| Grados | L | Actual | Envoltura | Ganancia |
|---|---|---:|---:|---:|
| 512 × 512 | 2^10 + 1 | 9,63 µs | 5,88 µs | 1,64x |
| 2048 × 2048 | 2^12 + 1 | 118,7 µs | 27,7 µs | 4,28x (incluye el punto 2) |
| 4096 × 4096 | 2^13 + 1 | 179,1 µs | 58,8 µs | 3,05x (incluye el punto 2) |
| 32768 × 32768 | 2^16 + 1 | 1451 µs | 745 µs | 1,95x |
| 2048 × 2248 | 2^12 + 201 | 118,9 µs | 43,1 µs | 2,76x (incluye el punto 2) |
| 4096 × 4696 | 2^13 + 601 | 230,1 µs | 168,4 µs | 1,37x |

- Los escenarios `mul_auto.d2048`, `mul_fft.d4096` y `mul_fft.d32768` de la suite son
  justo este caso. Con e grande conviene la FFT truncada (propuesta 6 de la fase 5).
- **Generador:** `tables(K, k)` debe seguir llamándose en el mismo punto y con el mismo k.

### 5. `is_irreducible`: Rabin con duplicación de Frobenius

Hoy es Ben-Or (`polynomial.hpp:2123`): n/2 pasos de Frobenius y n/2 MCD. Con φ_k = x^(q^k)
mod f se cumple φ_(a+b) = φ_a(φ_b), así que φ_n y los φ_(n/r) del test de Rabin salen con
unas log2(n) duplicaciones por composición modular.

Prototipo `rabin/rabin.hpp`: prefijo de Ben-Or elegido con un modelo de coste y después
Rabin; solo usa la API pública (`Reducer`, `Composer`, `pow_mod`, `gcd`). 13.420
comprobaciones frente a `is_irreducible()` en 11 cuerpos (aleatorios, irreducibles,
cuadrados, productos de factores de igual grado), 0 fallos.

| Entrada irreducible | Actual | Rabin | Ganancia |
|---|---:|---:|---:|
| F_998244353, n = 100 / 200 / 400 / 800 | 4,0 / 13,9 / 70,6 / 441,8 ms | 4,0 / 9,5 / 31,1 / 106,8 ms | 1,00x / 1,46x / 2,27x / 4,14x |
| F_101, n = 100 / 200 / 400 / 800 | 0,88 / 4,26 / 40,3 / 369,6 ms | 0,64 / 2,57 / 20,6 / 89,8 ms | 1,37x / 1,65x / 1,96x / 4,11x |
| F_7, n = 64 / 200 / 512 | 0,23 / 3,29 / 50,8 ms | 0,16 / 1,92 / 15,9 ms | 1,49x / 1,72x / 3,20x |
| F_2, n = 128 / 509 / 1024 | 0,59 / 19,6 / 227,4 ms | 0,39 / 11,4 / 50,7 ms | 1,53x / 1,71x / 4,48x |
| F_(2^61−1), n = 100 / 256 | 7,44 / 98,5 ms | 6,77 / 42,8 ms | 1,10x / 2,30x |
| F_(2^127−1), n = 16 / 64 | 1,07 / 16,1 ms | 1,00 / 12,2 ms | 1,07x / 1,32x |

- **Entradas aleatorias (casi todas reducibles): 0,76x-1,23x.** El prototipo pierde un
  5-24 % porque su prefijo usa `pow_mod` en cada paso, mientras que `Frobenius` pasa pronto a
  componer. La versión integrada debe usar `Frobenius` en el prefijo y afinar su longitud.
- **Perfil de la versión actual** (F_998244353, n = 400, `rabin/perfil.cpp`): 26 % en
  precalcular las n potencias del `Composer`, 31 % en las combinaciones lineales (0,72 ns
  por término: es el acumulador de 128 bits escalar), 22 % en los MCD y un 13 % en `pow_mod`.
- **Estimado:** con el punto 1, las composiciones de Rabin (2·√n productos modulares cada
  una) bajarían unas 3 veces: de 31 a unos 12-14 ms en grado 400, 5x sobre el actual.
- **Estimado:** vectorizar `Composer::combina` con p < 2^32 (hoy solo con p ≤ 2^16) ataca ese
  31 % en la versión actual.
- **Generador: no verificado.** La fase de Rabin solo usa productos sin generador; habría
  que pedir la raíz de la FFT en el mismo punto en que hoy la pide el `pow_mod` sustituido.

### 6. EDF: la norma por composición

`equal_degree_split` (`polynomial.hpp:3263`) calcula a^((q^r − 1)/2) con `pow_mod`:
r·log2(q) cuadrados. Es el mismo elemento que N(a)^((q−1)/2), con N(a) = ∏ a(φ_i), i < r, que
se obtiene duplicando: S_2k = S_k · S_k(φ_k), S_(k+1) = a · S_k(φ_1).

Prototipo `rabin/edf.cpp`: misma `a`, mismo `b` (14 casos, 0 diferencias), así que la
división y los factores no cambian.

| Entrada | `pow_mod` directo | Por la norma | Ganancia (contando x^q) |
|---|---:|---:|---:|
| F_998244353, 2 factores de grado 200 | 287,6 ms | 23,4 ms | 12,3x (11,9x) |
| F_998244353, 4 factores de grado 100 | 140,6 ms | 20,8 ms | 6,8x (6,5x) |
| F_998244353, 2 factores de grado 50 | 29,0 ms | 3,1 ms | 9,3x (8,3x) |
| F_998244353, 4 factores de grado 16 | 3,97 ms | 0,80 ms | 4,9x (4,1x) |
| F_998244353, 20 factores de grado 3 | 0,98 ms | 0,61 ms | 1,6x (1,1x) |
| F_(2^61−1), 2 factores de grado 30 | 26,6 ms | 2,4 ms | 11,2x (7,1x) |
| F_(2^127−1), 2 factores de grado 8 | 5,41 ms | 0,99 ms | 5,4x (2,8x) |
| F_101, 2 factores de grado 200 / 100 / 50 | 59,3 / 8,8 / 1,16 ms | 13,6 / 3,4 / 0,44 ms | 4,4x / 2,6x / 2,6x |
| F_101, 8 factores de grado 25 | 1,44 ms | 1,27 ms | 1,13x |
| F_101, 12 de grado 8 / 30 de grado 2 | 0,18 / 0,03 ms | 0,22 / 0,04 ms | 0,81x / 0,76x |

- En `factor()`, x^q mod g ya está calculado por la DDF: vale la cifra sin paréntesis.
- Solo importa cuando hay varios factores del mismo grado y ese grado no es pequeño
  (x^n − 1, polinomios ciclotómicos, códigos BCH). Con entradas aleatorias la EDF es
  despreciable y la suite no lo notará. Hace falta un umbral en r·log2(q).
- No se ha prototipado la traza de característica 2, que admite el mismo tratamiento.
- **Generador: no verificado** (misma reserva que en el punto 5).

### 7. `x^q mod f` de izquierda a derecha

El primer paso de Frobenius usa el `pow_mod` genérico (de derecha a izquierda): la base
x^(2^i) se vuelve densa y cada bit a 1 de q cuesta un producto completo. De izquierda a
derecha, los bits altos de q dan un monomio gratis mientras el exponente sea menor que n, y
multiplicar por x es un desplazamiento.

| Cuerpo, n | `pow_mod(x, q)` | Izquierda a derecha | Ganancia |
|---|---:|---:|---:|
| F_101, 48 / 100 / 400 | 3,8 / 4,2 / 3,4 µs | 2,5 / 2,1 / 0,1 µs | 1,5x / 2,0x / 34x (q < n) |
| F_998244353, 32 / 100 / 400 | 89 / 362 / 802 µs | 75 / 305 / 692 µs | 1,19x / 1,19x / 1,16x |
| F_(2^61−1), 24 / 100 | 269 / 2720 µs | 170 / 1445 µs | 1,58x / 1,88x |
| F_(2^127−1), 16 / 64 | 0,98 / 9,18 ms | 0,62 / 5,01 ms | 1,58x / 1,83x |
| F_r de 255 bits, 12 / 64 | 8,31 / 83,0 ms | 6,43 / 57,8 ms | 1,29x / 1,44x |

- La ganancia depende del número de bits a 1 de q (998244353 tiene 7; un primo de Mersenne,
  todos). Con q grande y n pequeño, x^q es casi todo el coste de `is_irreducible` y de la DDF.
- **Generador:** si q < n ya no hay ningún producto; habría que pedir la raíz donde hoy.

### 8. F_2[x] empaquetado en bits con PCLMULQDQ

Hoy F_2[x] es `Poly<Fp64>` con p = 2: una palabra de 64 bits por coeficiente, y los productos
van por Kronecker sobre Z con GMP. F_256[x] usa Karatsuba sobre elementos de tabla.

Prototipos `gf2/gf2x.hpp` (producto escolar desenrollado hasta 14 limbs y Karatsuba,
cuadrado lineal, división y MCD por desplazamiento y XOR) y `gf2/gf256x.hpp` (Kronecker con
huecos de 16 bits sobre el anterior). Solo PCLMULQDQ de 128 bits. 488.033 casos frente a la
librería (`Poly<Fp64>` y `Poly<FqTab>`), 0 fallos.

| Operación | Librería | Núcleo empaquetado | Con conversiones desde/hasta `Poly` |
|---|---:|---:|---:|
| F_2[x] producto, grado 512 | 7,52 µs | 0,025 µs (300x) | 0,75 µs (10,0x) |
| F_2[x] producto, grado 4096 | 135,3 µs | 0,73 µs (186x) | 5,64 µs (24,0x) |
| F_2[x] producto, grado 16384 | 872,8 µs | 6,75 µs (129x) | 26,2 µs (33,4x) |
| F_2[x] producto, grado 100000 | 8226 µs | 142 µs (58x) | 535 µs (15,4x) |
| F_2[x] cuadrado, grado 4096 | 108,3 µs | 0,026 µs | 3,66 µs (29,6x) |
| F_2[x] MCD, grado 1000 / 4096 | 349 / 2837 µs | 10,5 / 118,9 µs | 11,4 / 120,1 µs (31x / 24x) |
| F_256[x] producto, grado 100 | 8,61 µs | 0,32 µs | 0,32 µs (26,6x) |
| F_256[x] producto, grado 1000 | 334,3 µs | 7,67 µs | 7,79 µs (42,9x) |
| F_256[x] producto, grado 10000 | 8104 µs (con hilos) | 252 µs | 259 µs (31,3x) |

- Las conversiones dominan: la ganancia completa exige un tipo de polinomio empaquetado
  propio, no solo un núcleo detrás de `Poly<Fp64>`. Aun así, con conversiones son 10-33x
  desde grado 512 (3,4x en grado 64).
- **No hecho:** Toom-3 o FFT para tamaños grandes; half-GCD (el MCD del prototipo es
  cuadrático); `gf256x.hpp` está fijado al módulo de AES; sin alternativa para CPU sin
  PCLMULQDQ; una sola máquina y un solo compilador.

### 9. Elementos de F_(p^n) en línea

`FqT<Base>::Elem` es `std::vector<BaseElem>` (`fq.hpp:53`): cada suma o producto reserva
memoria. `FqTab` y `FqSwar` lo evitan con q pequeño; el resto (F_((2^61−1)^2), torres de
criptografía) no.

Prototipo `rabin/fqinline.cpp`: las mismas operaciones que `FqT::mul` con `std::array` de
capacidad 8, resultado idéntico tras 50.000-100.000 pasos encadenados x ← x·a + b.

| Cuerpo | `FqT` | En línea | Ganancia |
|---|---:|---:|---:|
| F_((2^61−1)^2) | 96,4 ns | 34,8 ns | 2,77x |
| F_((2^61−1)^3) | 122,9 ns | 53,9 ns | 2,28x |
| F_((2^61−1)^6) | 208,1 ns | 134,2 ns | 1,55x |
| F_(998244353^2) | 98,7 ns | 33,7 ns | 2,93x |
| F_(998244353^4) | 159,8 ns | 89,0 ns | 1,80x |
| F_(65537^8) | 308,9 ns | 285,5 ns | 1,08x |

- Solo se han medido operaciones de elementos. El efecto en los productos de polinomios de
  `fq.m61e2` (los dos escenarios de FFT genérica son tres cuartos del tiempo del grupo) no
  está medido.

## Mirado y no recomendado

- **NTT multimodular para p sin NTT o p grande** (como `fft_small` de FLINT). Estimado: con
  2^61 − 1 harían falta 15 transformadas AVX2 de 30 bits más la reconstrucción; quizá 1,5-2x
  sobre Kronecker con GMP, con mucho código. No prototipado.
- **Inverso de elementos de 256 bits.** `mpz_invert` ya está cerca de lo que da un MCD
  binario optimizado. La ganancia real sería una API de inversión por lotes.

## Restricciones

- Todos los prototipos dan resultados idénticos a los de la librería.
- **Consumo del generador:** verificado en el punto 3 (con el parche). No afecta a 1, 2 y 9.
  En 4, 5, 6 y 7 hay que conservar el momento en que se pide la raíz de la FFT; **no se ha
  comprobado** en los prototipos.

## Limitaciones

- Una sola máquina (portátil Tiger Lake de 4 núcleos, distinta del Zen 3 de referencia) y un
  compilador más nuevo que el de las fases anteriores.
- Prototipos fuera de la librería: integrados puede haber costes de conversión, y casi todos
  obligan a recalibrar umbrales (Newton, half-GCD, Kronecker frente a NTT, hilos).
- No se ha ejecutado `build.py all`, ni el binding de Python, ni la comparativa con FLINT.
- La ganancia global de la suite no está medida para ninguna propuesta salvo el grupo
  `fp.p256` de la 3.

## Prototipos

Los prototipos (`rabin.hpp`, `redavx.cpp`, `varios.cpp`, `edf.cpp`, `fqinline.cpp`,
`perfil.cpp`, `fpn4.hpp` con su parche de cabeceras, `gf2x.hpp` y `gf256x.hpp`) y sus salidas
se hicieron fuera del repositorio y **no están versionados**. Los de las propuestas 1 y 2
quedan sustituidos por el código y los tests de la fase 9.
