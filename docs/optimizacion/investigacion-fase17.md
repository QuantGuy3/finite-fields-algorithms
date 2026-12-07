# Investigación 2: optimizaciones generales (propuesta de fase 10)

> **Origen.** Lo escribió otra sesión de IA que trabajó en paralelo (14-nov a 3-dic-2026)
> desde `develop` en `76a769c`, sin las fases 9 a 15 de este repositorio. Su «fase 9» es
> aquí la **fase 16** y su «investigación 2 (propuesta de fase 10)» es
> [investigacion-fase17.md](investigacion-fase17.md). El original completo, con la
> conversación y los prototipos, está en la rama `traspaso/fase9-fase10`.

Fecha: 15 de noviembre de 2026. Punto de partida: la fase 9 (rama `traspaso/fase9-fase10`, ver
[fase9.md](fase16.md)). **No cambia el código de la librería.** Complementa a
[investigacion-fase16.md](investigacion-fase16.md), cuyas propuestas 3 a 9 siguen pendientes:
aquí se buscan mejoras **generales**, que afecten a todos los cuerpos o a toda la
infraestructura, en lugar de a un caso concreto.

## Método y condiciones

- **Máquina:** Intel Core i5-1145G7 (4 núcleos / 8 hilos), Windows 11, g++ 16.2.0, GMP 6.3.0,
  enchufado. La misma de la fase 9; no es el Zen 3 de referencia.
- **Prototipos sobre la librería real.** Cada idea es un parche a una copia de `include/`
  (o una opción de compilación), con la que se compila `bench/bench_suite.cpp` tal cual. Así
  cada medida lleva la comprobación de los **128 checksums** de la suite: en todas las
  variantes de este documento coinciden con los de la fase 9.
- **Medida:** `run_bench.py interleave --per-scenario`, 2-4 rondas × 5 repeticiones, frente
  a la fase 9. Los resultados que se citan se midieron además con el orden de las variantes
  invertido, porque en una primera pasada la variante que se ejecuta primero en cada
  escenario salía favorecida o perjudicada hasta un 30 % en escenarios sueltos.
- **Ruido.** Durante estas medidas la máquina tenía carga de fondo (un 40 % de uso sin
  nada lanzado) y entró en suspensión tres veces. Los tiempos absolutos son un 20-30 %
  peores que los de [fase9.md](fase16.md); valen los cocientes. No se da por buena ninguna
  diferencia menor del 10 % que no se repita en los dos órdenes.
- **Medido** = prototipo ejecutado con la suite y checksums iguales. **Estimado** = cuenta a
  partir de piezas medidas; se indica en cada caso.

## Resumen

| # | Propuesta | Tipo | Ganancia | Riesgo |
|---|---|---|---|---|
| 1 | **Asignador de memoria con listas libres por hilo** para GMP (y opcionalmente `operator new`) | Infraestructura | Suite completa **1,05x** solo en GMP y **1,20x** también con `operator new` (128 checksums iguales). `fp.p256` 1,25-1,41x; con `operator new`, `fq.m61e2` 1,64x y `fast` 1,56x | Bajo-medio |
| 2 | **Grupo de hilos persistente** en lugar de un hilo nuevo por tarea (`std::async`) | Infraestructura | Repartir una tarea pasa de 80 µs a 2-6 µs. Productos con hilos 1,2-1,5x; con umbrales de reparto más bajos, hasta 1,9x. **1,11x** de media en los 40 escenarios de producto | Medio (descarga del módulo de Python) |
| 3 | **`pow_mod` con ventana deslizante de izquierda a derecha** | Algoritmo | `pow_mod` 1,24-1,90x; `is_irreducible` y `factor` 1,3-1,5x en F_p con p ≥ 2^61. **1,22x** de media en los 23 escenarios de `pow_mod`, `is_irreducible` y `factor` | Bajo |
| 4 | **Cuadrado escolar simétrico**, y cuadrado lineal en característica 2 | Implementación | Sumado al 3: 1,27x de media en esos 23 escenarios; `pow_mod` hasta 2,19x | Muy bajo |
| 5 | **Capa Python:** el coste de una operación es casi todo llamada y creación de objetos | Binding | Medido solo el reparto del coste: de 500-1400 ns por `a * b`, el cálculo en C++ son unos pocos ns. Ganancia **estimada** 2-6x en código escalar | Medio-alto |
| 6 | **Opciones de compilación** (`-march=x86-64-v3`, `-march=native`) | Compilación | `-march=x86-64-v3` **1,08x** y `-march=native` 1,07x en 90 de los 128 escenarios (una pasada); F_7 y F_101 1,17-1,20x. Checksums iguales. Preliminar | Muy bajo |

Las propuestas 3 y 4 juntas y la 1 son las de mejor relación entre ganancia y esfuerzo. La 2
es la que más abre (permite bajar todos los umbrales de paralelismo), pero toca una decisión
de diseño de la fase 3.

## Detalle

### 1. Asignador de memoria

Cada elemento de `Fp` es un `mpz_class`: GMP pide y libera memoria en cada temporal. Cada
elemento de `Fq`/`Fq64` es un `std::vector`, y muchos algoritmos crean vectores pequeños en
bucles. En Windows, `malloc`/`free` del CRT de MinGW no tienen cachés por hilo.

Prototipo `asignador.hpp` (100 líneas): listas libres por hilo y por clase de tamaño
(múltiplos de 32 bytes hasta 1 KiB; lo mayor va a `malloc`), sin cerrojos. Se inyecta sin
tocar la librería con `-include asignador.hpp`:

- `-DASG_GMP`: lo instala en GMP con `mp_set_memory_functions`;
- `-DASG_NEW`: sustituye además `operator new`/`delete` globales (todos los `std::vector`).

Dos pasadas de la suite (2 rondas × 5 repeticiones). La primera es completa, con los 128
checksums iguales. La segunda, con el orden de las variantes invertido, se cortó en el
escenario 90 de 128 (la máquina se suspendió): de ella solo hay medianas, y faltan los grupos
`fq.m61e2`, `fq.q2e8`, `fq.q7e4`, `fq.build` y `fast`.

| Ámbito | Solo GMP, pasada 1 | Pasada 2 | GMP y `new`, pasada 1 | Pasada 2 |
|---|---:|---:|---:|---:|
| Global, 128 escenarios | 1,046x | — | **1,198x** | — |
| Los 90 escenarios de la pasada 2 | 1,055x | 1,082x | 1,119x | 1,112x |
| `fp.p256` | 1,29x | 1,41x | 1,31x | 1,25x |
| `fq.m61e2` | 1,01x | — | **1,64x** | — |
| `fast` | 1,05x | — | **1,56x** | — |
| `fq.build` | 1,11x | — | 1,76x | — |
| Suma de medianas, 128 escenarios | 834 → 711 ms | — | 834 → 647 ms | — |

- **Escenarios que cambian mucho en las dos pasadas:** `fp.p256.elem_muladd` 2,7-3,7x,
  `fp.p256.gcd.d300` 1,5-1,65x, `fp.p256.mul_karatsuba.d512` 1,5-2,1x; con `operator new`,
  `fp.p7.gcd_ext.d400` 1,6-1,8x y `fp.ntt.factor.d40` 1,2-1,55x.
- **Solo en la pasada 1** (sus grupos no llegaron a medirse en la 2), con `operator new`:
  `fq.m61e2.elem_muladd` 2,5x, `fq.m61e2.factor.d7` 2,4x, `fq.m61e2.gcd.d150` 2,2x,
  `fq.m61e2.mul_fft` 1,9x, `fq.q2e8.factor.d28` 2,3x, `fast.ntt.dft` 2,4-3,2x.
- **Regresiones que no se repiten:** `fp.p256.mul_fft.d4096` (0,60x y 0,82x en la pasada 1;
  0,94x y 1,13x en la 2), `fp.p7.elem_pow.n100000` (0,66x; luego 0,95x) y
  `fp.p101.elem_muladd.n400000` con `new` (0,74x; luego 1,00x). Probablemente ruido, sin
  confirmar.
- **Cómo integrarlo.** Un asignador conocido (mimalloc está en MSYS2 y en las distribuciones
  de Linux) o uno propio pequeño como el del prototipo. El del prototipo no devuelve memoria
  al sistema ni limita las listas.
- **Módulo de Python.** En Windows GMP va enlazada estáticamente en el `.pyd`, así que
  `mp_set_memory_functions` solo afecta al módulo. En Linux GMP es dinámica y la comparten
  otros módulos del proceso (gmpy2, python-flint): ahí habría que no tocar GMP o comprobarlo.
- **Generador y resultados:** no cambian.

### 2. Grupo de hilos persistente

`fft.hpp` reparte trabajo con `std::async(std::launch::async)`, que crea un hilo por tarea.
La fase 9 midió su coste (79 µs) y subió los umbrales para no pagarlo. Aquí se mide la
alternativa: un grupo de hilos que duermen en una variable de condición, y en el que quien
espera un resultado ejecuta mientras tanto tareas de la cola (así el paralelismo anidado de
Karatsuba no se bloquea).

**Coste de repartir una tarea vacía** (`hilos.cpp`, lanzar y esperar, mínimo de 300):

| Forma de repartir | Con el grupo recién usado | Tras 1 ms sin trabajo |
|---|---:|---:|
| `std::async` (hilo nuevo) | 81 µs | 72 µs |
| Grupo, hilos dormidos | 2,2 µs | 5,6 µs |
| Grupo, hilos que giran 200 µs antes de dormirse | 0,2 µs | 8,5 µs |

**Dos transformadas directas AVX2** (el patrón de `fft::convolve`), mediana de 201, dos
pasadas. Cociente serie / en paralelo; mayor que 1 significa que repartir gana:

| Puntos | En serie | `std::async` | Grupo dormido | Grupo girando |
|---|---:|---:|---:|---:|
| 2^11 | 5,6 µs | 0,06x | 0,57x | 1,10-1,24x |
| 2^12 | 12 µs | 0,13x | 0,90x | 0,93-1,41x |
| 2^13 | 25 µs | 0,24x | **1,20x** | 1,54x |
| 2^14 | 56 µs | 0,44x | **1,37-1,40x** | 1,58x |
| 2^15 | 108 µs | 0,64-0,68x | **1,43-1,54x** | 1,52-1,65x |
| 2^16 | 284 µs | 1,02x | 1,21x | 1,45-1,71x |
| 2^17 | 587 µs | 1,20-1,27x | 1,42-1,45x | 1,71x |

Con hilos nuevos el reparto no compensa hasta 2^16-2^17 puntos; con el grupo, desde 2^13.

**En la suite** (parche `pool` de `parchea.py`: el grupo dormido sustituye a los 7 usos de
`std::async`; `pool+umbr` baja además `kParWordMin` a 2^12, `kParWord32Min` a 2^13,
`kParLimbMin` a 2^7 y el mínimo del Karatsuba paralelo a 96 / 256 / 48, **sin calibrar**).
Dos pasadas con el orden invertido, 128 checksums iguales:

| Escenario | Fase 9 | Solo grupo | Grupo y umbrales |
|---|---:|---:|---:|
| `fp.m127.mul_karatsuba.d512` | 682 µs | 0,99x | **1,90x** |
| `fq.q7e4.mul_karatsuba.d512` | 608 µs | **1,54x** | 1,54x |
| `fp.m127.mul_karatsuba.d2048` | 3,50 ms | 1,40x | 1,45x |
| `fp.ntt.mul_auto.d2048` | 79 µs | 0,99x | **1,36x** |
| `fp.ntt.mul_fft.d32768` | 1,87 ms | 1,00x | **1,34x** |
| `fp.m61.mul_karatsuba.d4096` | 3,43 ms | 1,26x | 1,34x |
| `fp.p101.mul_karatsuba.d4096` | 2,18 ms | 1,33x | 1,32x |
| `fq.m61e2.mul_fft.d4096` | 81,9 ms | 1,30x | 1,31x |
| `fp.m61.mul_karatsuba.d512` | 244 µs | 1,01x | **1,30x** |
| `fq.m61e2.mul_fft.d1024` | 21,3 ms | 1,22x | 1,28x |
| `fq.q3e30.mul_karatsuba.d128` | 1,53 ms | 1,35x | 1,15x |
| Media geométrica, 40 escenarios de producto | | 1,06x | **1,11x** |

- Los escenarios con algoritmo `Auto` de cuerpos sin NTT (`fp.m61.mul_auto`, `fp.m127.mul_auto`,
  `fq.m61e2.mul_auto`) no cambian: van por Kronecker con GMP, que no usa hilos.
- Los umbrales de `pool+umbr` son tentativos. Los pares de medidas discrepan en algún
  escenario (`fp.p256.mul_karatsuba.d512`: 0,66x y 1,14x). Hay que calibrarlos con
  `bench/calibra_hilos.cpp` y sus equivalentes para Karatsuba.
- **Lo que hay que decidir.** El comentario de `fft.hpp` explica que no hay grupo persistente
  «para que no queden hilos vivos al descargar el módulo de Python». Un grupo cuyos hilos
  terminen tras un tiempo sin trabajo (unos milisegundos) conserva casi toda la ganancia en
  ráfagas y no deja hilos vivos en reposo. **No está prototipado ni probado desde Python.**
- **Generador y resultados:** no cambian (los resultados no dependen del número de hilos).

### 3. `pow_mod` con ventana deslizante

`Poly::pow_mod` es la exponenciación binaria de derecha a izquierda: un cuadrado por bit y
un producto por cada bit a uno, los dos con operandos completos. De izquierda a derecha con
ventana deslizante (potencias impares a, a^3, …, a^(2^w − 1) precalculadas; w = 2 a 5 según
los bits del exponente) hay los mismos cuadrados y un producto cada w + 1 bits.

Además, cuando la base es x (el caso de Frobenius: `is_irreducible`, DDF y EDF empiezan por
x^q mod f) las potencias de la tabla son monomios x, x^3, …, y esos productos son casi
gratis. Es la propuesta 7 de la primera investigación, que aquí sale sin código especial.

Parche `win` (unas 40 líneas en `pow_mod`). Dos pasadas con el orden invertido, que
coinciden:

| Escenario | Fase 9 | Ventana | Ventana + cuadrado (propuesta 4) |
|---|---:|---:|---:|
| `fp.m127.pow_mod.d64_k1` | 9,17 ms | **1,90x** | **2,19x** |
| `fp.m61.pow_mod.d64_k2` | 2,04 ms | 1,52x | 1,76x |
| `fp.p256.pow_mod.d64_k1` | 89,5 ms | 1,43x | 1,42x |
| `fp.p101.pow_mod.d128_k20` | 656 µs | 1,37x | 1,36x |
| `fp.p7.pow_mod.d128_k48` | 551 µs | 1,27x | 1,29x |
| `fp.ntt.pow_mod.d128_k5` | 704 µs | 1,24x | 1,24x |
| `fp.m127.is_irreducible.d16` | 1,15 ms | 1,48x | 1,58x |
| `fp.p256.is_irreducible.d12` | 8,81 ms | 1,36x | 1,41x |
| `fp.m61.is_irreducible.d24` | 370 µs | 1,35x | 1,41x |
| `fp.m127.factor.d19` | 6,90 ms | 1,43x | 1,45x |
| `fp.p256.factor.d12` | 18,7 ms | 1,30x | 1,34x |
| `fp.m61.factor.d26` | 1,05 ms | 1,30x | 1,29x |
| `fq.m61e2.factor.d7` | 3,18 ms | 1,26x | 1,25x |
| `fq.q3e30.factor.d5` | 1,26 ms | 1,16x | 1,21x |
| `is_irreducible` y `factor` con p pequeño (F_7, F_101, F_256, F_(7^4)) | | 0,97-1,03x | 0,97-1,18x |
| Media geométrica, 23 escenarios | | **1,22x** | **1,27x** |

- Con p pequeño la ganancia es menor porque el exponente q tiene pocos bits y Frobenius va
  por composición modular.
- En la suite completa, solo este parche: **1,039x** de media en los 128 escenarios.
- **Generador:** el resultado es el mismo resto. Los productos tienen los mismos tamaños,
  pero en otro orden: hay que comprobar que la raíz de la FFT se sigue pidiendo en el mismo
  momento. `test_fase6_ddf` (casos en frío), `test_all`, `test_fase4`, `test_fase5`,
  `test_nivel_b`, `test_fase8_fq`, `test_robustez` y `xcheck` pasan con los parches 3 y 4
  juntos; no se ha hecho una prueba específica.

### 4. Cuadrado escolar simétrico y cuadrado lineal en característica 2

`mul_school` hace el doble bucle completo también cuando los dos operandos son el mismo
polinomio, en todos los cuerpos, y es además el caso base de Karatsuba.

- **Simétrico** (parche `sq`): a² = Σ c_i² x^(2i) + Σ_{i<j} (2c_i)·c_j x^(i+j), la mitad de
  productos de elementos. Vale con el acumulador de 64 bits de Fp64, con los ganchos de
  acumulación perezosa (`Fp`, `Fp64`, `FpN2`, `Fq`) y con el camino genérico.
- **Característica 2** (parche `car2`): (Σ c_i x^i)² = Σ c_i² x^(2i), n productos en lugar
  de n². Se intercepta en `mul` después de la lógica del generador, para cualquier grado.

Solos apenas se ven en la suite (1,007x y 1,000x de media): en un producto modular de grado
pequeño la reducción cuesta tanto o más que el cuadrado, así que el techo del simétrico es
1,33x por cuadrado modular. Sumados a la ventana aportan lo que muestra la última columna
de la tabla anterior: de 1,22x a 1,27x de media, con +15 % en `fp.m61.pow_mod` y
`fp.m127.pow_mod`, y 1,08-1,18x en `fq.q2e8` y `fq.q7e4.factor`.

Resultado idéntico (aritmética exacta) y sin relación con el generador.

### 5. Capa Python

Medido con el módulo compilado de la fase 9 (`capa_python.py`, Python 3.13, pybind11 3.1).
Nanosegundos por operación:

| Cuerpo | `a * b` | Solo la llamada nativa | Solo crear el elemento | `(x * y) % p` con `int` |
|---|---:|---:|---:|---:|
| GF(101) | 495 | 234 | 240 | 53 |
| GF(998244353) | 681 | 227 | 231 | 54 |
| GF(2^61 − 1) | 715 | 226 | 232 | 54 |
| GF(p de 255 bits) | 1429 | 870 | 229 | — |
| GF(2^8) | 1389 | 790 | 279 | — |
| GF(3^4) | 1260 | 715 | 228 | — |

En polinomios el coste fijo por operación es de 1-2 µs: en grado 4, `f * h` tarda
1,1-1,9 µs, `f + h` 1,2-2,3 µs, `f(c)` 1,3-1,5 µs y `f[3]` 1,0-1,5 µs; `list(f)` cuesta
unos 400 ns por coeficiente (101 µs en grado 256).

- El cálculo en C++ de un producto en F_p de una palabra son unos pocos nanosegundos. De los
  500-700 ns de `a * b`, unos 230 son la llamada a través de pybind11, unos 240 crear el
  objeto `FieldElement` y el resto el despacho de `__mul__`.
- Para un primo de una palabra, `a * b` con `alcp` es unas **diez veces más lento** que
  `(x * y) % p` con enteros de Python.
- En extensiones la llamada nativa cuesta el triple (715-790 ns) que en F_p.

**Estimado, no prototipado:**

- Un tipo de elemento implementado en C++ (el objeto Python *es* el elemento nativo)
  ahorraría la creación en Python y una conversión: de ~600 a ~250 ns, unas 2x.
- Con la API de C de CPython directamente (`METH_FASTCALL`, sin pybind11) una llamada de
  dos argumentos cuesta 40-60 ns: 4-6x en aritmética escalar.
- Operaciones por lotes (vectores de elementos, coeficientes de un polinomio como lista de
  enteros en una llamada) quitan el coste por elemento: `list(f)` pasaría de 400 ns a
  decenas de ns por coeficiente.

Es la única propuesta que no acelera el núcleo C++, pero es la que más pesa en el uso
normal del paquete desde Python con cuerpos y grados pequeños.

### 6. Opciones de compilación

La suite y el módulo se compilan con `-O3` portable; la NTT AVX2 se elige en tiempo de
ejecución. Con `-march=x86-64-v3` (AVX2, BMI2 y FMA, procesadores desde 2013) el compilador
puede vectorizar además el resto: bucles escolares con acumulador de 64 bits, sumas de
Karatsuba y reducciones.

Medido en una sola pasada, la segunda de la propuesta 1, cortada en 90 de 128 escenarios.
Los checksums se comprobaron aparte con una ejecución completa de cada binario: 0
diferencias en los 128.

| Grupo | `-march=x86-64-v3` | `-march=native` |
|---|---:|---:|
| `fp.p7` | 1,20x | 1,20x |
| `fp.p101` | 1,20x | 1,17x |
| `fq.q3e30` (2 escenarios) | 1,19x | 1,26x |
| `fp.m127` | 1,08x | 0,96x |
| `fp.m61` | 1,04x | 1,03x |
| `fp.ntt` | 1,03x | 1,04x |
| `fp.p256` | 0,98x | 1,02x |
| Los 90 escenarios | **1,084x** | 1,068x |

- **Preliminar:** una sola pasada, y en ella estas dos variantes iban primero en cada
  escenario (el sesgo de orden descrito en «Método»). Hay que repetirlo.
- Un binario con `-march=x86-64-v3` no arranca en procesadores sin AVX2. Para distribuir:
  dos compilaciones del módulo elegidas al importar, o `target_clones` en los bucles
  calientes. `-march=native` no sirve para distribuir.
- Es independiente de las demás propuestas: las ganancias se suman.

## Mirado y no medido

- **NTT multimodular para p sin NTT** (primos auxiliares AVX2 y reconstrucción). Sigue sin
  prototipo. **Estimado** con piezas medidas en la fase 9: para 2^61 − 1 y grado 2048, 5
  transformadas-producto de 2^13 puntos (5 × 51 µs) más reducir entradas y reconstruir
  (unos 60-70 ns por coeficiente), en total 400-650 µs frente a los 879 µs de Kronecker con
  GMP: 1,4-2,2x. No cambia la conclusión de la primera investigación.
- **Primo NTT auxiliar para p muy pequeño** (F_7, F_101, grado ≥ 512, donde ya no hay tabla
  del `Reducer`). **Estimado:** el producto de grado 2048 pasaría de 111 µs (F_101) y 77 µs
  (F_7) a unos 55 µs, y la división de 200 µs a unos 50 µs (lo que tarda hoy F_998244353).
- **Optimización guiada por perfil (PGO):** no medida.

## Restricciones

- Todas las variantes dan los 128 checksums de la fase 9.
- **Generador aleatorio:** 1, 2, 4, 5 y 6 no lo tocan. En la 3 falta una prueba específica
  (ver su apartado).
- La propuesta 2 cambia cuándo se crean y destruyen hilos; hay que probarla al descargar el
  módulo de Python en Windows y en Linux.

## Limitaciones

- Una sola máquina, con carga de fondo y suspensiones durante las medidas.
- Los umbrales de la propuesta 2 no están calibrados.
- El asignador de la propuesta 1 es un prototipo de 100 líneas: no devuelve memoria al
  sistema ni limita el tamaño de las listas.
- La propuesta 5 solo tiene medido el problema, no la solución.
- La segunda pasada de las propuestas 1 y 6 se cortó en el escenario 90 de 128.
- El informe se terminó el 3 de diciembre de 2026, al preparar el traspaso, con las medidas
  del 15 de noviembre; no se volvió a medir nada.

## Prototipos

Copiados en [`docs/traspaso/prototipos/inv2/`](../traspaso/prototipos/inv2/): `parchea.py`
(parches `sq`, `win`, `car2`, `pool` y `umbr` sobre una copia de `include/`),
`asignador.hpp`, `hilos.cpp`, `capa_python.py` y las comparativas de `run_bench.py`
(`res1`, `res3` y `res4`). No forman parte de la librería.
