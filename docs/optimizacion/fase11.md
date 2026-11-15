# Fase 11: cuerpo primo de tres y cuatro palabras (`FpN<3>` y `FpN<4>`)

Fecha: 14 de noviembre de 2026. Rama `feature/fpn-cuatro-palabras`, sobre `develop`
(`2a1aea5`, con la fase 10 integrada). Hasta ahora un cuerpo primo con p de más de 128 bits
iba entero por GMP: cada operación reservaba memoria y reducía con la división general. Es
el tamaño de los primos de uso corriente (2^255 − 19, el r de BLS12-381, secp256k1, P-256,
P-192). `fpn.hpp` tenía anotado como pendiente desde la fase 7 «N = 3, 4».

**Las cifras son mediciones en la máquina del proyecto (Zen 3). La suite se midió con el
portátil en batería (tiempos absolutos unas 2,5 veces mayores de lo habitual) y durante la
sesión hubo rachas de carga ajena que multiplicaban por diez tramos enteros de una medida. Lo
que vale son los cocientes, medidos alternando las dos versiones por escenario o dentro del
mismo proceso; donde las pasadas no coinciden se da el rango. Deben revisarse antes de
citarlas, y conviene repetirlas con la máquina enchufada y en reposo.**

## Resumen

| # | Cambio | Dónde | Medido |
|---|---|---|---|
| 1 | **`FpN<3>` y `FpN<4>`:** cuerpo primo de tamaño fijo para p de 129 a 192 bits y de 193 a 256. Elementos en forma de Montgomery, acumulador perezoso de 2N + 1 palabras con pliegue de los bits altos, potencia con ventana de 4 bits | `fpn.hpp` | Producto 4,7x, suma 6-7x y producto con suma 5,6x frente a `Fp` (GMP) con p de 255 bits; 6,1x, 11,5x y 8x con 192 bits |
| 2 | **`Poly<FpN<N>>`:** misma regla del generador aleatorio que `FpN2`, umbrales propios y orden canónico de los factores a través del cuerpo | `polynomial.hpp` | `gcd` 2,5-3,4x, `gcd_ext` 2,2-4,5x, `is_irreducible` 2,6-3,2x, `factor` 2,7-3,1x (255 bits); con 192 bits, 3,4-5,1x, 3,1-7,8x, 4,6-5,7x y 4,0-4,1x |
| 3 | **FFT genérica:** mariposas sin división ni módulo, bloque por hilo según el coste del elemento y transformadas directas en paralelo | `fft.hpp` | `mul_fft` explícito con `FpN<4>` pasa de 0,45x a 1,6-2,0x frente a `Fp` |
| 4 | **Binding y suite:** `Fp(p)` elige `FpN<3>` (`backend == 'u192'`) o `FpN<4>` (`'u256'`); el grupo `fp.p256` de la suite usa `FpN<4>` | `bindings.cpp`, `bench_suite.cpp` | Grupo `fp.p256`: 2,39x de media geométrica, con los 16 checksums iguales; suite completa, 1,115x |

## Medidas

**Suite C++, grupo `fp.p256`** (el r de 255 bits de BLS12-381; `develop` con `Fp` de GMP
frente a la rama con `FpN<4>`, intercalados por escenario). Tabla completa en
`bench/results/fase11/develop-vs-fase11.md`.

| Escenario | develop (`Fp`, GMP) | fase 11 (`FpN<4>`) | |
|---|---|---|---|
| `fp.p256.elem_muladd.n200000` | 84,2 ms | 14,7 ms | 5,75x |
| `fp.p256.elem_inv.n50000` | 171,5 ms | 169,9 ms | 1,01x |
| `fp.p256.elem_pow.n2000` | 48,9 ms | 37,5 ms | 1,30x |
| `fp.p256.mul_school.d64` | 6,20 ms | 2,00 ms | 3,10x |
| `fp.p256.mul_school.d512` | 16,6 ms | 6,19 ms | 2,68x |
| `fp.p256.mul_karatsuba.d512` | 4,48 ms | 2,64 ms | 1,70x |
| `fp.p256.mul_karatsuba.d2048` | 23,3 ms | 5,93 ms | 3,92x |
| `fp.p256.mul_fft.d4096` | 39,0 ms | 24,2 ms | 1,61x |
| `fp.p256.mul_fft.d8192` | 83,6 ms | 42,4 ms | 1,97x |
| `fp.p256.mul_auto.d2048` | 9,34 ms | 7,98 ms | 1,17x |
| `fp.p256.divmod.d1000_500` | 10,4 ms | 5,59 ms | 1,86x |
| `fp.p256.gcd.d300` | 17,7 ms | 5,80 ms | 3,05x |
| `fp.p256.gcd_ext.d200` | 31,8 ms | 7,55 ms | 4,21x |
| `fp.p256.pow_mod.d64_k1` | 114,9 ms | 40,3 ms | 2,85x |
| `fp.p256.is_irreducible.d12` | 6,70 ms | 2,04 ms | 3,29x |
| `fp.p256.factor.d12` | 13,4 ms | 4,25 ms | 3,15x |

Media geométrica del grupo: **2,39x**. En la suite completa de 128 escenarios (3 rondas), 1,115x,
con los 128 checksums iguales. Los otros once grupos quedan entre 0,989x y 1,006x: no se han
tocado. Un solo escenario salió fuera de ±7 % (`fp.p7.divmod.d2000_1000`, 0,88x, en código
que esta fase no toca); repetido aparte con 7 rondas da 0,98x.

**`Fp` (GMP) frente a `FpN<N>` con el mismo primo**, dentro de un mismo proceso
(`bench/calibra_fpn.cpp`; salidas en `bench/results/fase11/calibra_fpn.txt`):

| Operación | 255 bits (N = 4) | 192 bits (N = 3) |
|---|---|---|
| producto de elementos | 4,7x | 6,1x |
| suma / resta | 6-7x / 9-10x | 11,5x / 12-14x |
| inverso | 0,98x | 0,98-1,00x |
| potencia (exponente p − 2) | 1,3x | 1,7-1,8x |
| acumulador: 64 productos y una reducción | 2,3-2,5x | 3,1-3,3x |
| producto de polinomios, 8 x 8 | 3,9x | 5,8x |
| producto de polinomios, 64 x 64 | 1,3-1,4x | 1,4-1,8x |
| producto de polinomios, 2048 x 2048 | 1,1-1,2x | 1,1-1,3x |
| `divmod` 128 / 64 | 3,1-3,5x | 4,7-5,9x |
| `gcd` de grado 16 a 1000 | 2,5-3,4x | 3,4-5,1x |
| `gcd_ext` de grado 16 a 1000 | 2,2-4,5x | 3,1-7,8x |
| `pow_mod` x^p, grado 12 a 64 | 2,5-3,3x | 4,1-5,5x |
| `is_irreducible`, grado 12 y 32 | 2,6-3,2x | 4,6-5,7x |
| `factor`, grado 12 y 32 | 2,7-3,1x | 4,0-4,1x |

Los rangos recogen tres pasadas del programa (una con el procesador limitado y dos con rachas
de carga); el fichero guarda las dos últimas.

Donde no gana: el **inverso** es el mismo `mpz_invert` (sobre vistas de solo lectura) y los
**productos largos** son el mismo `mpn_mul` de Kronecker; ahí solo se ahorra la reducción de
cada coeficiente.

## 1. `FpN<3>` y `FpN<4>`

**Forma de Montgomery.** `FpN<2>` guarda el representante canónico y reduce con dos REDC y
un producto por R². Con N = 4 eso son 56 multiplicaciones de palabra por reducción. La
primera versión de esta fase hizo lo mismo y medía 45 ns por producto de elementos y otros
tantos por reducción del acumulador, que es lo que domina en el Euclides (2-3 productos por
reducción). Guardando a·R en lugar de a, el producto es una sola REDC y la reducción del
acumulador también:

| | canónico (primera versión) | forma de Montgomery |
|---|---|---|
| producto de elementos | 44,9 ns | 24,0 ns |
| producto escolar 8 x 8 | 1,40 µs | 1,10 µs |
| `gcd` de grado 64 | 184 µs | 138 µs |
| `factor` de grado 12 | 1,36 ms | 1,13 ms |

(Las tres últimas filas de la primera versión son anteriores a la corrección de la suma que
se describe más abajo, así que mezclan los dos efectos; la del producto de elementos, no.)

El precio: convertir al entrar y al salir (`from_int`, `to_bigint`, `random`), y que el orden
de las palabras ya no es el orden numérico. Por eso `PalabrasN` no define `operator<` (un uso
por descuido no compila) y el orden canónico lo da `K.menor(a, b)`.

**Reducción del acumulador.** Una REDC de t da menos de t/R + p, que solo queda cerca de p
si t < p·R. El acumulador (2N + 1 palabras, suma exacta de productos) puede valer mucho más,
así que antes se pliega lo que sobra por arriba sin cambiar t módulo p: la palabra 2N
(w·2^(128N) ≡ w·R²) y los bits desde c = 128N − h − 1, siendo h los bits libres de la palabra
alta de p (hi·2^c ≡ hi·C, con C = 2^c mod p). Lo que queda es menor que R² y su REDC, menor
que 3p. Por eso `FpN<N>` solo admite p de su rango natural (h de 0 a 63).

**Tres hallazgos de la generación de código** (los tres medidos):

- La suma «calcular a + b y a + b − p, y elegir con una máscara» costaba 22 ns en lugar de
  5: el compilador vectorizaba la elección, y la lectura vectorial de palabras recién
  escritas una a una no puede reenviarse desde el búfer de escritura. Se sustituyó por dos
  cadenas de préstamo (la primera decide, la segunda resta p o 0).
- En una unidad de traducción grande el compilador dejaba de inlinear las primitivas (el
  producto pasaba de 24 a 30 ns y la resta de 4,8 a 10): se fuerza con `always_inline`.
- Descartadas: `acc_fma` por columnas (Comba), 2,6 veces más lento con este compilador; y
  el producto aparte más una sola cadena de suma, un 15 % más lento.

## 2. `Poly<FpN<N>>`

Los ocho sitios de `polynomial.hpp` que distinguían `FpN2` por su tipo usan ahora el rasgo
`detail::es_fpn_v`. Lo que toca al generador aleatorio es idéntico para todos los `FpN`:
nunca prefieren la FFT y piden la raíz exactamente cuando la pediría `Poly<Fp>` con el mismo
p (`pide_raiz_como_fp`). Los umbrales de velocidad sí dependen de N:

| Umbral | `FpN2` | `FpN<3>` | `FpN<4>` | Medida (N = 3 / N = 4) |
|---|---|---|---|---|
| Kronecker (coeficientes) | 128 | 128 | 96 | Karatsuba frente a Kronecker: a 96, 0,87x / 1,09x; a 128, 0,96x / 1,24x |
| Newton amortizado / aislado | 384 / 1024 | 288 / 768 | 288 / 640 | amortizado: empate a 256 y 1,19x / 1,33x a 320; aislado: 1,08x a 768 / 1,09x a 640 |
| paso de Euclides sin inversión (grado del divisor) | 160 | 224 | 224 | se iguala con el exacto en n ≈ 450-500 |
| half-GCD de `gcd` / `gcd_ext` | 2048 / 768 | 2048 / 768 | 2048 / 768 | `gcd`: 1,03x / 1,13x a 2048; `gcd_ext`: 1,06x / 1,08x a 1024 |

## 3. FFT genérica

Al pasar `fp.p256` a `FpN<4>`, `mul_fft` (producto con `MulAlgo::FFT` explícito) salió a
0,45x: `Fp` tiene una NTT multi-limb propia y `FpN` usa la transformada genérica. La causa
no era la aritmética sino el reparto entre hilos: el bloque mínimo de 32 mariposas creaba 16
hilos por etapa para unos 9 µs de trabajo cada uno. Tres cambios, ninguno altera el
resultado:

1. `kParChunk` vale 8192 para los elementos baratos (rasgo `fft::elem_barato`, que hoy
   declaran los elementos de `FpN`).
2. El bucle de mariposas hacía una división y un módulo por mariposa para localizar el bloque;
   ahora los calcula una vez por tramo y avanza con incrementos.
3. Desde 4096 puntos, las dos transformadas directas van en hilos distintos, como en la NTT
   multi-limb de `Fp`. Las tablas se piden antes, en el mismo punto en que las pedía la
   primera transformada.

`fp.p256.mul_fft.d4096` queda en 1,58x y `d8192` en 2,03x. Los demás escenarios de FFT de la
suite no cambian (0,97-1,00x).

## Invariantes

- **Resultados idénticos bit a bit.** `FpN<3>` y `FpN<4>` dan lo mismo que `Fp` con el mismo
  primo: lo comprueba `test_fase11_fpn` operación por operación y, de extremo a extremo, los
  16 checksums de `fp.p256`, calculados antes con GMP y ahora con `FpN<4>`. En los demás
  cuerpos nada cambia: el diferencial de 6974 líneas contra `develop` es idéntico.
- **Consumo idéntico del generador.** `random` y `fft_base_root` hacen las mismas llamadas
  que `Fp`; los productos piden la raíz con la misma regla que `FpN2`. Probado en frío
  (cuerpo recién creado, misma semilla, se compara el siguiente aleatorio y el estado de la
  caché) en productos, `divmod`, `gcd`, `gcd_ext`, `pow_mod`, `is_irreducible` y `factor`.

## Verificación

| Comprobación | Resultado |
|---|---|
| `test_fase11_fpn` (C++): `FpN<3>` y `FpN<4>` frente a `Fp` | 4.748 comprobaciones |
| Mutantes contra ese test (`bench/results/fase11/mutantes.txt`) | 15 de 15 detectados |
| Diferencial contra `develop` (los demás cuerpos) | 6974 líneas idénticas |
| Checksums de la suite, `develop` frente a la rama | 128 de 128 iguales |
| `test_fase11_fpn.py` y `test_fase7_fpn.py` (pytest, `backend="gmp"` frente al nuevo) | 75 pruebas |

Los 15 mutantes: los dos pliegues del acumulador, `acc_set`, el orden canónico (en el cuerpo y
en `Poly`), la conversión del inverso y la de `from_int`, la ventana de `pow`, los acarreos
de `acc_fma`, de `redc` y de `corrige`, la constante del pliegue, `reduce_limbs` por GMP, el
avance de las mariposas y la transformada del hilo principal. No hay mutante para la segunda
resta condicional de `acc_reduce`: no se ha encontrado ningún contenido del acumulador que la
necesite (ver el comentario en `fpn.hpp`).

**Batería** en un checkout limpio, sobre el último commit de código (`77e9cbb`):

- `build.py tests`: «TODO CORRECTO», 30 tests C++ (321.404 comprobaciones).
- `build.py oracle`: «TODO CORRECTO».
- `build.py module`: compila e importa.
- pytest: 803 pruebas pasan y 1 se salta. **No se han podido ejecutar `test_polinomios.py` ni
  `test_propiedades.py`**: Smart App Control bloquea desde el 14 de noviembre la DLL nativa de
  `hypothesis` del entorno virtual (`hypothesis._native`), y esos dos ficheros la importan.
  Es ajeno a este cambio (`import hypothesis` falla en cualquier estado del repositorio), pero
  deja sin medir la cobertura del 100 % del paquete Python. Hay que repetir `build.py all`
  cuando `hypothesis` vuelva a cargarse.

No hay comparativa con FLINT: python-flint sigue bloqueado por el mismo motivo desde la fase 10.

Como en las fases 9 y 10, el trabajo se hizo en una sola sesión y sin revisión independiente:
el test contra `Fp`, los checksums de la suite, el diferencial y los mutantes la sustituyen
solo en parte. Conviene revisarlo antes de publicar una versión.

## Pendiente

- **Inverso** (0,98-1,00x): sigue siendo `mpz_invert`. Un inverso propio (safegcd de
  Bernstein-Yang con pasos de 62 bits) daría del orden de 1,5-2x.
- **Potencia de elementos** (1,3-1,8x): un cuadrado específico ahorraría 6 de las 36
  multiplicaciones de cada cuadrado de Montgomery con N = 4.
- **`FpN<2>` en forma de Montgomery:** el mismo cambio de diseño debería dar una ganancia
  parecida en el grupo `fp.m127`. No es inmediato: `FpN<2>` admite hoy p desde 63 bits, fuera
  del rango natural que exige el pliegue.
- **`gcd_ext` en sitio para los cuerpos genéricos:** el clásico va unas 3 veces más lento que
  `gcd` (13,7 frente a 4,5 ms en grado 256 con `FpN<4>`); sigue con polinomios.
- **Extensiones sobre p grande:** `Fq` con p ≥ 2^62 sigue en GMP (no hay `FqT<FpN<N>>`).
- **`acc_fma` con `mulx`/`adcx`:** el bucle interno va a unos 2,3 ciclos por multiplicación
  de palabra; con BMI2 y ADX bajaría, pero hace falta despacho en tiempo de ejecución.
- **Kronecker en `Fp` (GMP) por debajo de 32 coeficientes:** medido de paso, Kronecker ya
  gana al escolar con 8 coeficientes y p de 255 bits (3,3 frente a 4,1 µs). Solo afecta ya a
  p de más de 256 bits.
