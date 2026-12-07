# Fase 9: potencias modulares, Euclides sin inversión y EDF por Frobenius

Fecha: 10-11 de noviembre de 2026. Rama `feature/pow-x-mod`, sobre `develop` (`76a769c`,
v1.0.0). La fase ataca lo que más pesa en `is_irreducible` y `factor` tras la fase 8: la
potencia x^q mod f del primer paso de Frobenius, las inversiones del Euclides clásico y la
factorización de igual grado (EDF), que era hasta el 77 % de `factor` en cuerpos grandes.
Incluye una refactorización de la política del generador aleatorio.

Los algoritmos nuevos son estándar (von zur Gathen y Gerhard, *Modern Computer Algebra*;
NTL los usa en `PowerXMod` y en su EDF). **Las cifras son mediciones en la máquina del
proyecto (Zen 3, con otros procesos a veces) y deben revisarse antes de citarlas.**

## Resumen

| # | Cambio | Dónde | Medido |
|---|---|---|---|
| R | **Política del generador en un solo sitio.** `productos_sin_rng(K, Lmax)` reúne la condición «ningún producto de la regla Auto de hasta Lmax coeficientes puede pedir la raíz de la FFT», que estaba escrita tres veces (`gcd_ext`, `distinct_degree`, `Frobenius::rng_intacto`) y que usan los cambios 1, 3 y 4 | `polynomial.hpp` | Sin cambio de comportamiento |
| 1 | **`pow_mod` con base x de izquierda a derecha.** Un cuadrado por bit y, si el bit es 1, un producto por x (un desplazamiento y la resta de un múltiplo de m) en lugar de un producto completo; el prefijo del exponente menor que deg m es un monomio y no se calcula | `pow_x_mod`, `pow_x_plan`, `por_x_mod` | `pow_mod` 1,26-1,93x; `is_irreducible` 1,03-1,54x; `factor` hasta 1,20x |
| 2 | **Paso de Euclides sin inversión.** Con cociente de grado 1, el resto se sustituye por l²·(a mod b), l = lc(b): tres productos por coeficiente en una pasada y ninguna inversión modular. Solo en el mcd simple de Fp64 y solo mientras el divisor tiene grado moderado | `euclides::resto_sin_inv`, `fila3`, `sin_inv_max` | mcd de grado 16-48: 2,0-2,2x con p de 30 bits, 1,7-1,85x con p de 61 bits, 1,15x en F_101 |
| 3 | **`pow_mod` con ventana deslizante** para base general: potencias impares precalculadas y un producto por ventana en lugar de uno por bit a 1, cuando ahorra al menos dos productos | `pow_mod_ventana`, `plan_ventana` | Con q = 2^61 − 1: 59 + 8 + 12 productos en lugar de 59 + 59 |
| 4 | **EDF con norma por Frobenius** (q impar, factores de grado r ≥ 2): a^((q^r−1)/2) = N^((q−1)/2) con N = a·a^q·…·a^(q^(r−1)), y elevar a q es componer con x^q mod g | `equal_degree_split`, `edf_con_frobenius` | Fase EDF de `factor`: 1,7x en F_(2^61−1) y F_(2^127−1) junto con el cambio 3 |
| 5 | **Divisores mónicos sin inversión.** La división escolar y `monic()` no invierten un coeficiente principal 1, y `Reducer` guarda el inverso del coeficiente principal del módulo | `divmod_school`, `divmod_school_inv`, `Reducer`, `monic` | Fase EDF en F_(2^127−1): 1,22 → 1,02 ms |
| 6 | **Cuadrado escolar por simetría.** a·a suma c_i² y 2·c_i·c_j (j > i): la mitad de productos de elementos. Karatsuba lo hereda en su caso base | `cuadrado_escolar` | Ver la suite |
| 7 | **Característica 2.** El cuadrado es lineal, (Σ a_i x^i)² = Σ a_i² x^(2i), y la traza de la EDF reduce con un `Reducer` | `cuadrado_car2`, `equal_degree_split` | Ver la suite |
| 8 | **Umbrales del half-GCD.** Tras el Euclides con AVX2 (fase 8) y sin inversión (cambio 2), un nivel de half-GCD ya no compensa hasta grados mucho mayores | `umbral_hgcd`, `umbral_sigue_gcd` | Ver «Umbrales del half-GCD» |

## Suite C++

128 escenarios, `develop` (`76a769c`) frente a la rama, intercalados por escenario, 5 rondas
con 5 repeticiones y 0,25 s como mínimo por ronda (13 minutos, en serie y sin otros procesos
pesados): **1,064x** de media geométrica y **los 128 checksums iguales**. Resultados en
`bench/results/fase9/` (`develop-vs-fase9.md` es la tabla completa). Con esos parámetros cada
JSON de muestras ocupaba 14 MB; los versionados guardan como mucho 257 estadísticos de orden
por escenario, con la mediana, el mínimo y el máximo exactos (los 128 speedups recalculados
con ellos son idénticos; el rango intercuartílico queda aproximado).

| Operación | Speedup | | Grupo | Speedup |
|---|---|---|---|---|
| `pow_mod` | **1,52x** | | `fp.m127` | 1,18x |
| `factor` | **1,40x** | | `fp.m61` | 1,11x |
| `is_irreducible` | **1,29x** | | `fq.q2e8`, `fp.p256`, `fp.ntt` | 1,06-1,07x |
| resto (producto, división, mcd, elementos, FFT) | 0,99-1,05x | | `fq.q3e30`, `fq.m61e2`, `fp.p101` | 1,04-1,05x |
| | | | `fq.q7e4`, `fp.p7`, `fast` | 1,01-1,02x |

| Escenario | develop | fase 9 | |
|---|---|---|---|
| `fp.m127.factor.d19` | 5,09 ms | 2,03 ms | 2,51x |
| `fp.m127.pow_mod.d64_k1` | 6,78 ms | 2,97 ms | 2,29x |
| `fp.m127.is_irreducible.d16` | 830 µs | 467 µs | 1,78x |
| `fp.m61.is_irreducible.d24` | 277 µs | 167 µs | 1,66x |
| `fq.m61e2.factor.d7` | 2,65 ms | 1,67 ms | 1,59x |
| `fp.m61.factor.d26` | 875 µs | 556 µs | 1,57x |
| `fp.m61.pow_mod.d64_k2` | 1,52 ms | 0,99 ms | 1,53x |
| `fp.ntt.factor.d40` | 677 µs | 447 µs | 1,52x |
| `fp.p256.pow_mod.d64_k1` | 65,2 ms | 43,4 ms | 1,50x |
| `fp.p101.pow_mod.d128_k20` | 430 µs | 294 µs | 1,46x |
| `fp.p256.is_irreducible.d12` / `factor.d12` | 6,76 / 13,96 ms | 4,83 / 10,08 ms | 1,40x / 1,38x |
| `fq.q3e30.factor.d5` | 1,09 ms | 0,79 ms | 1,37x |
| `fp.p7.pow_mod.d128_k48` | 370 µs | 285 µs | 1,30x |
| `fq.q2e8.factor.d28` / `fq.q7e4.factor.d20` | 126 / 129 µs | 101 / 107 µs | 1,25x / 1,21x |
| `fp.ntt.pow_mod.d128_k5` / `is_irreducible.d32` | 1,38 ms / 176 µs | 1,10 ms / 146 µs | 1,25x / 1,20x |
| `fp.p101.factor.d100` / `is_irreducible.d48` | 418 / 122 µs | 383 / 113 µs | 1,09x / 1,07x |
| `fp.p7.factor.d62` / `is_irreducible.d64` | 100 / 164 µs | 101 / 165 µs | 0,99x / 1,00x |

Con q diminuto (F_7) nada de esto se aplica: el exponente tiene tres bits, la inversión cuesta
4 ns y la norma no compensa. Los escenarios de `gcd` de la suite son de grado 150-500 y no
recogen el cambio 8, que actúa desde grado 768.

Tres escenarios de código que no se ha tocado quedan por debajo de 0,965x:
`fp.ntt.mul_fft.d32768` (0,945x), `fast.p7.toeplitz_divmod.d2000_1000` (0,952x) y
`fp.p101.elem_pow.n100000` (0,959x). El segundo salió igual (0,949x) en una pasada anterior
de 5 rondas, así que probablemente no es ruido de medida sino de la disposición del código en
el binario; **no se ha investigado**.

## Perfil de `factor`

Tiempo por fase, en ms, media de 20 entradas con la forma de la suite (`develop` → fase 9, dos
pasadas de cada uno):

| Cuerpo y grado | DDF | EDF | `factor` |
|---|---|---|---|
| F_(2^127−1) (FpN2), 19 | 1,00 → 0,53 | 2,14 → 1,00 | 3,19 → 1,56 |
| F_(2^61−1), 26 | 0,32 → 0,21 | 0,65 → 0,33 | 0,91 → 0,53 |
| primo de 255 bits (Fp), 12 | 5,89 → 4,00 | 5,99 → 3,97 | 13,1 → 8,8 |
| F_998244353, 40 | 0,305 → 0,284 | 0,193 → 0,137 | 0,517 → 0,430 |
| F_(7^4), 20 | 0,105 → 0,085 | 0,130 → 0,089 | 0,254 → 0,186 |
| F_256, 28 | 0,042 → 0,035 | 0,085 → 0,065 | 0,156 → 0,130 |
| F_101, 100 | 0,253 → 0,270 | 0,125 → 0,100 | 0,437 → 0,419 |
| F_7, 62 | 0,070 → 0,069 | 0,060 → 0,060 | 0,150 → 0,151 |

La DDF de F_101 sale un 7 % peor en este perfil (0,253 → 0,270, con 0,02 de diferencia entre
las dos pasadas de la rama) y el total mejora; en la suite, `fp.p101.factor.d100` da 1,09x. No
se ha aislado la causa.

## Comparativa con FLINT

`compare_libs.py --libs alcp_native,flint` (python-flint 0.9.0), una pasada, checksums iguales.
Tiempo de FLINT / tiempo de alcp (mayor que 1: alcp es más rápido); la columna de la fase 8 es
la de `bench/results/fase8/comparativa_flint.json`, medida en otra sesión.

| Escenario | alcp, fase 8 | alcp, fase 9 | FLINT / alcp, fase 8 | fase 9 |
|---|---|---|---|---|
| `fp127.factor.d20` | 1372 µs | 774 µs | 1,87x | **3,35x** |
| `f3e30.factor.d5` | 1084 µs | 815 µs | 1,92x | **2,57x** |
| `f2e8.factor.d30` | 182 µs | 156 µs | 46x | **54x** |
| `fp101.factor.d40` | 73,2 µs | 71,8 µs | 0,95x | **1,00x** |
| `fp101.factor.d100` | 331 µs | 320 µs | 1,35x | 1,42x |
| `fp30.gcd.d1000` | 264 µs | 250 µs | 2,19x | 2,33x |
| `fp30.irred.d400` | 62,6 ms | 60,7 ms | 3,49x | 3,63x |
| `fp30.factor.d300` | 21,6 ms | 21,5 ms | 1,09x | 1,11x |
| `f3e30.mul.d200` | 271 µs | 284 µs | 2,38x | 1,84x |
| resto (producto, división, F_(2^127−1), F_256) | sin cambios (±3 %) | | 1,3-7,8x | 1,3-7,4x |

`fp101.factor.d40`, el único escenario en que alcp perdía, queda en paridad. En
`f3e30.mul.d200` el cociente baja porque FLINT midió 643 µs en la sesión de la fase 8 y 523 µs
ahora (repetido tres veces: 519-523 µs); alcp está en 271 → 281-294 µs, y los productos de
F_(3^30) de la suite C++ dan 1,00-1,01x.

## Los cambios, uno a uno

### 1. x^k mod m de izquierda a derecha

`pow_mod` recorría los bits del exponente de menor a mayor: bitlen(k) cuadrados y popcount(k)
productos, todos de tamaño completo. Con base x conviene el orden contrario: r ← r² y, si el
bit es 1, r ← r·x, que es subir un grado los coeficientes y restar (r_{n−1}/lc(m))·m. Además,
mientras el prefijo de bits ya leído vale e < deg m, x^e es un monomio. Quedan
bitlen(k) − log2(deg m) cuadrados y ningún producto general. El primer paso de Frobenius de
`is_irreducible`, `distinct_degree` y `factor` es exactamente x^q mod f.

**Generador aleatorio.** Los cuadrados usan la regla Auto, como antes, pero son otros
productos. `pow_x_plan` solo toma el camino rápido cuando se sabe qué habría hecho el original:

- **Sí:** `productos_sin_rng` (caché FFT llena, cuerpo sin FFT de 64 o deg m ≤ 32).
- **Sí, pidiendo antes la raíz:** Fp64 en frío con FFT de 128 y deg m ≥ 33. Ahí el original
  consume el generador si y solo si k ≥ 63 (con k ≥ 64 eleva al cuadrado x^32, 65
  coeficientes; con k = 63 multiplica x^31·x^32, 64 coeficientes; con k < 63 ningún producto
  llega a 64). La demostración está en el comentario de `pow_x_mod`.
- **No:** el resto de casos en frío (Fp con GMP, FpN2, extensiones, o Fp64 con FFT de 64 pero
  no de 128), donde lo que pide el original depende de los datos.

### 2. Paso de Euclides sin inversión

Cada paso del Euclides clásico invertía el coeficiente principal del divisor: 38 ns con p de
30 bits y 90 ns con p de 61, entre el 35 % y el 50 % de un mcd de grado 16-100. El mcd mónico
no necesita los restos exactos, solo un múltiplo escalar. Con cociente de grado 1,

    l²·a − (l·a_n·x + (l·a_{n−1} − a_n·b_{m−1}))·b,    l = lc(b), a_n = lc(a),

es l² veces el resto y se calcula en una pasada, a[j] ← l²·a[j] + c1·b[j−1] + c0·b[j], con tres
productos por coeficiente (AVX2 con p < 2^31; Shoup de 64 bits con p mayor). La sucesión de
grados es la misma y el `.monic()` final elimina el escalar. `gcd_ext` y half-GCD necesitan los
cocientes exactos y no cambian.

El producto extra crece con el grado del divisor y la inversión ahorrada no, así que se decide
en cada paso: `sin_inv_max(p)` vale 13·bits − 44 con p < 2^31 (0 con p < 16) y 3,5·bits con p
mayor. Calibración (`bench/calibra_sininv.cpp`, mcd completo, exacto / sin inversión):

| p | grado 16 | 48 | 100 | 256 | 512 | se igualan en |
|---|---|---|---|---|---|---|
| 101 (7 bits) | 1,19x | 1,08x | 1,00x | 0,94x | 0,88x | ≈ 100 |
| 65521 (16 bits) | 1,66x | 1,50x | 1,29x | 1,09x | 0,95x | ≈ 450 |
| 998244353 (30 bits) | 2,16x | 2,02x | 1,74x | 1,32x | 1,08x | ≈ 700 |
| 4294967311 (33 bits) | 1,41x | 1,27x | 1,13x | 0,99x | 0,93x | ≈ 230 |
| 2^61 − 1 | 1,85x | 1,59x | 1,33x | 1,08x | 0,98x | ≈ 430 |

(La tabla es con todos los pasos sin inversión; el código deja de usarlo a la mitad del grado en
que se igualan.) Con F_2, F_3 y F_7 no compensa nunca (0,9x) y no se usa.

### 3 y 4. La factorización de igual grado

Perfil de `factor()` antes de estos dos cambios (20 entradas con la forma de la suite; con los
cambios 1 y 2 ya aplicados): la EDF era el 77 % en F_(2^61−1), el 76 % en F_(2^127−1), el 50 %
con el primo de 255 bits, el 54 % en F_(7^4) y el 40 % en F_998244353.

- **Ventana deslizante (3).** El exponente (q^r − 1)/2 es denso. Se usa solo si ahorra al menos
  dos productos (con q = 998244353, de exponente disperso, no) y si `productos_sin_rng`.
- **Norma por Frobenius (4).** (q^r − 1)/2 = (1 + q + … + q^(r−1))·(q − 1)/2. Con las potencias
  de x^q mod g guardadas (`Composer` con k = deg g, cada composición es una combinación
  lineal), N cuesta r − 1 composiciones y r − 1 productos, y solo queda una potencia de log2(q)
  bits. x^q módulo el polinomio completo se calcula una vez por `equal_degree` (con el cambio
  1) y se reduce módulo cada trozo. Se usa si deg g ≤ (r − 1)·(1,5·log2(q) − 2), es decir, si
  un solo intento ya paga el precálculo.

El polinomio b = a^((q^r−1)/2) − 1 mod g es el mismo, y `a` se sigue sacando del generador
exactamente igual, así que los factores, **su orden** y el consumo del generador no cambian.

| Fase EDF de `factor` (ms) | antes | con 3 y 4 |
|---|---|---|
| F_(2^61−1), grado 26 | 0,61 | 0,35 |
| F_(2^127−1), grado 19 | 2,09 | 1,22 |
| primo de 255 bits, grado 12 | 5,81 | 4,10 |
| F_(7^4), grado 20 | 0,128 | 0,093 |
| F_998244353, grado 40 | 0,193 | 0,143 |
| F_101, grado 100 | 0,123 | 0,096 |

### 5, 6 y 7. Divisores mónicos y cuadrados

- **Divisores mónicos (5).** Cada reducción escolar hacía `K.inv(lc(m))` aunque m fuera
  mónico: un `mpz_invert` en FpN2 y Fp, un Euclides extendido de polinomios en F_q.
- **Simetría (6).** En Fp64 con acumulador de 64 bits cada acumulador recibe exactamente la
  misma suma, agrupada; con acumulación perezosa recibe d·c_j con d = c_i + c_i reducido, que
  es congruente. El bucle de los cuerpos sin acumulación perezosa no se ha tocado: ningún
  cuerpo de la librería lo usa y no había con qué probarlo. El cuadrado va en una función
  aparte (`cuadrado_escolar`): la primera versión, dentro de `mul_school`, hacía que el
  producto general de Fp64 con p pequeño se compilara peor (`mul_school.d64` a 0,91x en F_7 y
  F_101 en la suite completa); con la función aparte vuelve a 1,00x.
- **Característica 2 (7).** Estos cuerpos no tienen raíces de la unidad de orden par, así que la
  regla Auto nunca pide la raíz de la FFT y no hay consumo del generador que conservar.

### 8. Umbrales del half-GCD

Era el pendiente 1 de la fase 8. El Euclides clásico es mucho más rápido que cuando se fijaron
los umbrales (filas AVX2 de la fase 8, paso sin inversión de esta fase) y el half-GCD no ha
cambiado. `bench/calibra_hgcd_nivel.cpp` mide, en un grado dado, un único nivel de half-GCD
seguido del clásico frente al clásico completo (en serie; clásico / un nivel):

| n | 1024 | 2048 | 4096 | 6144 | 8192 | 12288 | 16384 |
|---|---|---|---|---|---|---|---|
| F_998244353 (NTT) | 0,49 | 0,58 | 0,77 | 0,79 | **1,09** | 1,10 | 1,58 |
| F_65537 (NTT) | 0,50 | 0,61 | 0,90 | 0,81 | **1,12** | 1,16 | 1,66 |
| F_(29·2^57+1) (NTT) | **1,12** | 1,47 | 1,89 | 2,05 | 2,45 | 2,55 | 2,82 |
| F_101 | 0,65 | 0,77 | **1,03** | 1,24 | 1,35 | 1,64 | 1,70 |
| F_65521 | 0,53 | 0,59 | 0,75 | 0,90 | **1,00** | 1,20 | 1,34 |
| F_1048573 | 0,49 | 0,53 | 0,67 | 0,79 | 0,88 | **1,05** | 1,17 |
| F_(2^31−1) | 0,38 | 0,39 | 0,50 | 0,56 | 0,69 | 0,74 | 0,90 |
| F_4294967311 | 0,69 | 0,86 | **1,20** | 1,38 | 1,57 | 1,88 | 2,01 |
| F_(2^61−1) | 0,65 | 0,77 | 0,95 | **1,10** | 1,25 | 1,43 | 1,67 |

Con los umbrales anteriores (1792 con NTT, 768 con p < 2^16), `gcd` era **más lento** que el
Euclides clásico en una franja amplia de grados. Umbrales nuevos de `gcd` (los de `gcd_ext` no
cambian), y `gcd` ya no sigue con half-GCD por debajo del umbral de entrada:

| Clase | Antes | Ahora |
|---|---|---|
| NTT, p < 2^31 | 1792 | 8192 |
| NTT, p ≥ 2^31 | 1792 | 1024 |
| Sin NTT, p < 2^31: hasta 8 / 16 / 20 / 31 bits | 768 / 768 / 4096 / 4096 | 4096 / 8192 / 12288 / 24576 (extrapolado) |
| Sin NTT, p ≥ 2^31: hasta 48 bits / más | 4096-8192 / 8192 | 4096 / 6144 |

Efecto, con `bench/calibra_hgcd.cpp` (`gcd`, µs; la medida de «antes» coincidió con otra
compilación y es orientativa):

| | grado 1000 | 2048 | 4096 | 8192 |
|---|---|---|---|---|
| F_998244353: antes → ahora | 292 → 269 | 2761 → 1017 | 8230 → 3827 | 20820 → 12843 |
| F_101: antes → ahora | 580 → 245 | 1446 → 910 | 6006 → 3214 | 9740 → 9464 |
| F_65537: antes → ahora | 320 → 263 | 2682 → 1086 | 7836 → 4559 | 19696 → 12540 |

Sin AVX2 y con p < 2^31 se conservan los umbrales de la fase 7 (no se han vuelto a medir).

## Invariantes

- **Resultados idénticos bit a bit.** Todo lo que cambia es único por definición (x^k mod m,
  a^k mod m, el mcd mónico, el producto) o se demuestra igual (la norma). Los 128 checksums de
  la suite coinciden con los de `develop`.
- **Consumo idéntico del generador.** Las rutas 1, 3 y 4 solo se toman cuando ningún producto,
  ni los de antes ni los de ahora, puede pedir la raíz de la FFT, o cuando se sabe exactamente
  qué habría pedido el original (cambio 1, Fp64). Las rutas 2, 5, 6 y 7 no hacen productos de
  la regla Auto distintos (2 y 5) o no pueden tocar el generador (6 no cambia qué productos se
  piden; 7 es característica 2).

## Verificación

- **Diferencial contra `develop`.** Un programa compilado con las cabeceras de `develop` y con
  las nuevas escribe `factor` (en frío y en caliente), productos de factores repetidos,
  `is_irreducible`, `distinct_degree` y `pow_mod` sobre cuerpos recién creados, con el
  siguiente `rand_below` y el estado de la caché FFT, en Fp64 (12 primos), Fp, FpN2, Fq64,
  FqTab y FqSwar. Las 6974 líneas son idénticas byte a byte tras cada cambio.
- **Tests nuevos** (`tests/test_fase9_*.cpp`), cada uno contra una copia del algoritmo anterior
  y, donde aplica, en frío:

  | Test | Comprobaciones | Mutantes que fallan |
  |---|---|---|
  | `test_fase9_powx` | 50.964 | 3 de 3 (840, 240 y 1474 fallos) |
  | `test_fase9_euclides` | 11.360 | 3 de 3 (5540, 1685 y 3264) |
  | `test_fase9_ventana` | 33.954 | 2 de 2 (42 y 399) |
  | `test_fase9_edf` | 2.080 | 2 de 2 (89 fallos; excepción) y un mutante equivalente que pasa |
  | `test_fase9_cuadrados` | 2.213 | 4 de 4 (255, 855, 88 y 428) |
  | `test_fase9_hgcd` | 37 | — (solo cambia el camino; compara con el clásico a ambos lados de cada umbral) |

  Los mutantes son copias de las cabeceras con un error introducido a propósito (una
  salvaguarda del generador retirada, un signo, un término de menos); sirven para comprobar
  que el test detecta ese error.
- **Batería completa** (`build.py all`) en un checkout limpio de la rama, sobre el último
  commit de código (`0175514`): «TODO CORRECTO», con 27 tests C++, el oráculo y 837 pruebas de
  pytest con cobertura del 100 %. (En el árbol de trabajo principal hay ficheros duplicados
  ajenos al proyecto, con sufijo ` (1)`, que pytest recogería; por eso se usó un checkout
  aparte.)

## Método

Una sola sesión, sin agentes en paralelo (el límite semanal de uso estaba cerca). En lugar de
la revisión adversaria independiente de las fases anteriores, cada cambio lleva el diferencial
contra `develop` y la prueba de mutación. **No sustituyen a una revisión independiente**, que
sigue siendo recomendable antes de publicar una versión.

## Pendiente

- **Revisión independiente** de esta fase (ver «Método»).
- **Rutas en frío.** Con la caché FFT vacía, en cuerpos con FFT y módulos de grado ≥ 33, los
  cambios 3 y 4 no se aplican y el 1 solo en Fp64. En `factor` suele dar igual (la DDF ya ha
  llenado la caché cuando llega la EDF), pero un `pow_mod` suelto en un cuerpo recién creado va
  por el camino antiguo. Quitar la limitación exige renunciar al invariante del generador (por
  ejemplo, con la raíz FFT determinista en todos los cuerpos): sería un cambio de versión mayor
  y una decisión del usuario.
- **Umbrales del half-GCD:** 24576 (p de 21-31 bits sin NTT) es extrapolado; los primos de 9 a
  15 bits sin NTT heredan el de 16 bits sin haberse medido; con NTT y p ≥ 2^31 no se midió por
  debajo de 1024; sin AVX2 siguen los de la fase 7.
- **`sin_inv_max` sin AVX2** (un tercio del valor con AVX2) es una estimación.
- **F_2[x] empaquetado en bits** (64 coeficientes por palabra, producto con PCLMULQDQ): hoy
  cada coeficiente de F_2 ocupa una palabra. Es un backend nuevo, no un ajuste.
- **Euclides en sitio para FpN2 y Fp (GMP):** su `gcd` sigue con polinomios genéricos
  (`fp.m127.gcd.d400` tarda 5 veces más que `fp.m61.gcd.d500`).
- De la fase 8 siguen abiertos: recalibrar `prefer_newton` con 2^16 < p < 2^32 sin NTT y el
  producto escolar vectorizado para p < 2^16 (`fp101.factor.d40`).
- **`is_irreducible`:** agrupar varios mcd en uno (producto de los H_i − x por bloques).
