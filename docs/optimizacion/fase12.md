# Fase 12: Euclides extendido en sitio en los cuerpos genéricos

Fecha: 15 de noviembre de 2026. Rama `feature/gcd-ext-en-sitio`, sobre
`feature/fpn-cuatro-palabras` (`91d940c`, la fase 11, todavía sin integrar en `develop`). La
fase 10 dejó el mcd de los cuerpos que no son `Fp64` en sitio; el mcd **extendido** (`gcd_ext`,
y con él `inv_mod`) seguía con polinomios: en cada paso un `divmod`, dos productos q·x1 y
q·y1 y dos restas, cada operación con su reserva de memoria y su reducción.

**Las cifras son mediciones en la máquina del proyecto (Zen 3), con el portátil en batería: el
procesador baja de frecuencia a rachas y tramos enteros de una medida salen hasta diez veces
más lentos (también en ciclos de CPU del propio hilo, así que no es que el sistema pare el
proceso). Lo que vale son los cocientes, medidos alternando las dos versiones cada pocas
decenas de milisegundos; coinciden entre pasadas salvo en los puntos que se indican. Deben
revisarse antes de citarlas, y conviene repetirlas con la máquina enchufada.**

## Resumen

| # | Cambio | Dónde | Medido |
|---|---|---|---|
| 1 | **Euclides extendido en sitio** (`ext_en_sitio`): restos y cofactores en vectores que se rotan; con cociente de grado 1, cada coeficiente nuevo es una sola suma perezosa, con paso exacto o sin inversión. Lo usan `gcd_ext_classic` y la cola de `gcd_ext` tras el half-GCD | `polynomial.hpp` | `gcd_ext` clásico 1,2-2,5x hasta grado 128 en todos los cuerpos; 1,4-1,8x con GMP a cualquier grado; 1,0-1,2x en `FpN` con grado 256 o más |
| 2 | **Umbrales del half-GCD de `gcd_ext`**, recalibrados con el clásico nuevo | `umbral_hgcd` | Con GMP, de 128 a 384; F_q con p grande, de 192 a 512; FqTab, de 192 a 4096 (el half-GCD iba hasta 1,9 veces más lento que el clásico) |

**Suite C++, escenarios `gcd_ext`** (fase 11 frente a fase 12, intercalados por escenario, 7
rondas, dos pasadas; tablas en `bench/results/fase12/gcd_ext-pasada-{a,b}.md`):

| Escenario | fase 11 | fase 12 | pasada A / B |
|---|---|---|---|
| `fp.m127.gcd_ext.d300` (`FpN2`) | 2,96 ms | 2,40 ms | 1,23x / 1,24x |
| `fp.p256.gcd_ext.d200` (`FpN<4>`) | 2,83 ms | 2,78 ms | 1,02x / 1,04x |

La suite solo tiene esos dos escenarios de `gcd_ext` fuera de `Fp64`, y ninguno de grado
pequeño ni con GMP, que es donde más se gana (ver la tabla del apartado 1). Los cuatro de
`Fp64` (`fp.p7`, `fp.p101`, `fp.ntt`, `fp.m61`), cuyo código no cambia, salen entre 0,95x y
1,17x: es la oscilación de esos escenarios que ya se anotó en la fase 10. Los 128 checksums
de la suite coinciden con los de la fase 11.

## 1. Euclides extendido en sitio

Para un paso con cociente de grado 1 (q = q1·x + q0, lo normal), los tres vectores se
actualizan con la misma fórmula y los mismos q0 y q1:

    exacto:        r[j] = r0[j] − q0·r1[j] − q1·r1[j−1]
    sin inversión: r[j] = l²·r0[j] − (l²q0)·r1[j] − (l²q1)·r1[j−1]

y lo mismo para x e y. Cada coeficiente es una suma perezosa de dos o tres productos con una
sola reducción; el original hacía por separado la división, el producto y la resta. En el
paso sin inversión (l es el coeficiente principal del divisor) el resto y los dos cofactores
quedan multiplicados por el mismo escalar l², y esa escala se arrastra igual en los tres. Al
final se divide todo por el coeficiente principal del último resto, igual que en el original,
así que salen **el mismo mcd mónico y los mismos x e y**. Con otro cociente, el paso se hace
con polinomios, como antes.

El mismo código hace la **cola del half-GCD**: cuando los grados caen por debajo del umbral
ya no habrá más half-GCD, y el resto de la sucesión se termina en sitio partiendo de la
matriz acumulada, cuyas filas son los cofactores de los dos restos.

Dos detalles que salieron de los mutantes y de la medida:

- **El último paso no calcula cofactores.** Cuando el resto es nulo, sus cofactores no se
  usan (el original los calcula y los descarta). Un mutante que alteraba ese cálculo no se
  detectaba; se quitó el cálculo.
- **El paso sin inversión se decide por el tamaño del paso, no por el grado del divisor.**
  En el mcd el trabajo de un paso baja con el grado del divisor; aquí lo que pierde el resto
  lo ganan los cofactores, y el trabajo de un paso va de n a 2n. El paso sin inversión cuesta
  un producto más por coeficiente y ahorra una inversión, así que gana mientras el paso sea
  corto. El límite T por cuerpo (`sin_inv_ext_max`) sale de comparar «solo paso exacto» con
  «solo paso sin inversión»:

| Cuerpo | grado n en que se igualan | T (≈ 1,5·n) |
|---|---|---|
| `FpN2`, F_(2^127−1) | ≈ 220 | 320 |
| `FpN<3>`, 192 bits | ≈ 150 | 224 |
| `FpN<4>`, 255 bits | ≈ 96 | 144 |
| `Fp` (GMP), 30 / 255 / 521 bits | ≈ 24 / 96 / 80 | bits/2 + 16, entre 24 y 144 |
| `Fq64`, F_((2^61−1)^2) y F_9 | ≈ 48 | 72 |
| `FqSwar`, F_(3^30) | ≈ 8 | 12 |
| `FqTab`, F_256 y F_(7^4) | ≈ 300 | 448 |

En **FqTab** el paso exacto en sitio no gana al de polinomios (ya pasaba en el mcd, fase 10):
el camino en sitio solo se usa si todos los pasos caben en T (los tamaños de a y b suman 448
como mucho); si no, el bucle original.

**`gcd_ext` clásico, original frente a en sitio** (`bench/calibra_ext_sitio.cpp`, polinomios
aleatorios de grados n y n − 1; salida en `bench/results/fase12/calibra_ext_sitio.txt`):

| Cuerpo | n = 4 | 8 | 16 | 32 | 64 | 128 | 256 | 400 |
|---|---|---|---|---|---|---|---|---|
| `FpN2`, F_(2^127−1) | 2,4x | 2,4x | 1,8x | 1,9x | 1,7x | 1,5x | 1,2x | 1,2x |
| `FpN<3>`, 192 bits | 2,5x | 2,3x | 2,0x | 1,6x | 1,3x | 1,2x | 1,1x | 1,06x |
| `FpN<4>`, 255 bits | 2,4x | 2,1x | 1,7x | 1,5x | 1,2x | 1,1x | 1,03x | 1,01x |
| `Fp` (GMP), 255 bits | 2,2x | 2,1x | 1,9x | 1,8x | 1,8x | 1,8x | 1,8x | — |
| `Fp` (GMP), 521 bits | 2,0x | 1,7x | 1,6x | 1,4x | 1,3x | 1,4x | 1,4x | — |
| `Fp` (GMP), 30 bits | 2,4x | 2,4x | 2,4x | 2,5x | 1,7x | 1,6x | — | — |
| `FqTab`, F_256 | 1,5x | 2,0x | 2,4x | 2,4x | 2,0x | 1,5x | 1,0x | 1,0x |
| `FqTab`, F_(7^4) | 1,5x | 2,0x | 2,2x | 2,3x | 1,3x | 1,1x | 1,0x | 1,0x |
| `Fq64`, F_((2^61−1)^2) | 2,4x | 2,2x | 2,0x | 1,9x | 1,9x | 1,9x | — | — |
| `Fq64`, F_9 | 1,9x | 2,2x | 1,8x | 1,6x | 1,7x | 1,6x | 1,6x | 1,6x |
| `FqSwar`, F_(3^30) | 1,6x | 1,4x | 1,3x | 1,4x | 1,4x | 1,2x | — | — |

(La casilla de `FpN2` con n = 64 es la de la pasada con el paso sin inversión forzado; en la
pasada con el criterio de la librería cayó en una racha y dio 4,1x.) En `FpN<3>` y `FpN<4>`
con grados grandes la ganancia es pequeña: ahí domina la aritmética, que es la misma, y solo
se ahorran las reservas y una resta por coeficiente. En FqTab con n ≥ 256 se usa el bucle
original (1,0x por construcción).

## 2. Umbrales del half-GCD de `gcd_ext`

Con el clásico más rápido, el half-GCD gana más tarde. Clásico frente a `gcd_ext` con el
umbral forzado al grado medido (`bench/calibra_hgcd_nivel.cpp -DOTROS_CUERPOS -DEXT_OTROS`;
por encima de 1 gana el half-GCD):

| Cuerpo | 128 | 192 | 256 | 384 | 512 | 768 | 1024 | 2048 | 4096 | Umbral: antes → ahora |
|---|---|---|---|---|---|---|---|---|---|---|
| `Fp` (GMP), 30 bits | 0,87 | 0,88 | 1,00 | 1,00 | 1,19 | 1,32 | 1,36 | | | 128 → 384 |
| `Fp` (GMP), 255 bits | 0,91 | 0,88 | 0,93 | 1,04 | 1,10 | 1,23 | 1,30 | | | 128 → 384 |
| `Fp` (GMP), 521 bits | 0,83 | 0,92 | 0,94 | 1,08 | 1,14 | 1,26 | | | | 128 → 384 |
| `FpN2`, F_(2^127−1) | 0,73 | 0,75 | 0,79 | 0,85 | 0,90 | 0,97 | 1,03 | 1,19 | | 768 (se deja) |
| `FpN<4>`, 255 bits | 0,77 | 0,76 | 0,83 | 0,90 | 0,94 | 1,03 | 1,10 | 1,27 | | 768 (se deja) |
| `Fq64`, F_9 | 0,96 | 1,02 | 1,10 | 1,21 | 1,27 | 1,40 | 1,44 | | | 192 (se deja) |
| `Fq64`, F_((2^61−1)^2) | 0,78 | 0,83 | 0,89 | 0,99 | 1,05 | 1,15 | 1,24 | | | 192 → 512 |
| `FqSwar`, F_(3^30) | 1,01 | 1,07 | 1,14 | 1,26 | 1,32 | | | | | 192 (se deja) |
| `FqTab`, F_256 | 0,53 | 0,58 | 0,75 | 0,74 | 0,76 | 0,76 | 0,79 | 0,86 | 1,15 | 192 → 4096 |
| `FqTab`, F_(7^4) | 0,56 | 0,62 | 0,65 | 0,67 | 0,68 | 0,73 | 0,78 | 0,95 | (ruido) | 192 → 4096 |

El caso de **FqTab** es el que la fase 10 dejó anotado como sospechoso: su umbral de `gcd_ext`
(192) era el heredado de `Fq64` y no se había medido. Entre grado 192 y 2048 `gcd_ext` iba
entre 1,1 y 1,9 veces más lento que el clásico. La medida de F_(7^4) en 4096 cayó en una racha
(0,24x) y no cuenta; el 4096 se apoya solo en F_256.

## Invariantes

- **Resultados idénticos bit a bit.** El mcd mónico y los cofactores normalizados son únicos
  dada la sucesión de cocientes, que es la misma; el factor escalar del paso sin inversión se
  cancela al dividir por el coeficiente principal. `test_fase12_ext` compara g, x e y con el
  bucle original, que sigue en la librería como `gcd_ext_original`.
- **Consumo idéntico del generador.** El original calcula q·x1 y q·y1 con la regla Auto, que
  puede pedir la raíz de la FFT (y con ella el generador) si el cuerpo tiene FFT, la caché
  está vacía y el producto tiene 64 coeficientes o más. El camino en sitio no hace esos
  productos, así que solo se usa cuando ninguno puede pedirla (`productos_sin_rng`); si no,
  se ejecuta el bucle original. Es decir: **con un cuerpo con FFT recién creado y grado ≥ 63
  no hay ganancia** hasta que algún otro producto haya llenado la caché.

## Verificación

| Comprobación | Resultado |
|---|---|
| `test_fase12_ext` (C++): `gcd_ext_classic`, `gcd_ext` e `inv_mod` frente al bucle original | 3.451 comprobaciones |
| Mutantes contra ese test (`bench/results/fase12/mutantes.txt`) | 11 de 12 detectados |
| Checksums de la suite, fase 11 frente a fase 12 | 128 de 128 iguales |
| Diferencial contra `develop` (no ejercita `gcd_ext`; confirma que nada más cambia) | 6974 líneas idénticas |

El test cubre los cuerpos `FpN<2>`, `FpN<3>`, `FpN<4>`, `Fp` (GMP), `Fq` (GMP), `Fq64`,
`FqTab` y `FqSwar`, con grados a los dos lados del límite del paso sin inversión de cada uno
(todo sin inversión, cambio a mitad del cálculo y todo exacto) y del umbral del half-GCD,
cocientes de grado 3, caídas de grado, ceros y constantes, y el generador en frío y con la
caché llena.

Los 11 mutantes detectados: el término de q1 en los cofactores, la escala de x y la de y en
el paso sin inversión, la rotación del último paso, el q0 del paso exacto, las filas de la
matriz en la cola del half-GCD, la condición del generador, el signo del paso general, el
grado del resto, el primer término del cofactor y la condición m ≥ 1 del paso sin inversión.
El no detectado quita el límite de tamaño de FqTab: solo cambia qué camino se usa (el
resultado es el mismo por construcción), así que es equivalente para un test de resultados.

**Batería** en un checkout limpio, sobre el último commit de código (`d2e51b4`):

- `build.py tests`: «TODO CORRECTO», 31 tests C++ (324.855 comprobaciones).
- `build.py oracle`: «TODO CORRECTO».
- `build.py module`: compila e importa.
- pytest: 803 pruebas pasan y 1 se salta. Como en la fase 11, **no se han podido ejecutar
  `test_polinomios.py` ni `test_propiedades.py`**: Smart App Control bloquea la DLL nativa de
  `hypothesis`. Hay que repetir `build.py all` y la cobertura cuando vuelva a cargarse.

Como en las fases 9 a 11, el trabajo se hizo en una sola sesión y sin revisión independiente:
el test contra el bucle original, los mutantes y los checksums la sustituyen solo en parte.

## Pendiente

- **El caso en frío** (cuerpo con FFT, caché vacía, grado ≥ 63): reproducir la petición de
  la raíz en el mismo punto, como hace `gcd_ext_classic_w` en `Fp64`, exige reunir en una
  función la regla con la que `mul` decide pedirla (hoy está repartida por cuerpos).
- **FqTab con grados entre 224 y 4096:** `gcd_ext` va por el bucle original. El paso sin
  inversión en sitio empata con él en 256-400; no se ha buscado algo mejor.
- **Umbral del half-GCD de `gcd_ext` en FqTab:** el 4096 se apoya en una sola medida limpia.
- Siguen abiertos los pendientes de la fase 11 (inverso y potencia de `FpN<N>`, `FpN<2>` en
  forma de Montgomery, extensiones sobre p grande).
