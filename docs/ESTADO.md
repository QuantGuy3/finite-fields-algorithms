# Estado del trabajo

Documento para retomar el trabajo si se interrumpe. El contrato de diseño está en [diseno.md](diseno.md).

## Encargo

Sin tocar los `.py` originales de `python/`, trabajar sobre el port C++ y pybind11:

1. Mejoras propias.
2. Tests: pytest con cobertura >= 99 % y rápidos, más tests C++ donde corresponda.
3. `ejemplos.py`, didáctico y con salida estética.
4. Conversión de tipos generosa y pretty printers.
5. Optimización de velocidad sin cambiar la lógica de los algoritmos, documentada y cuantificada en un documento estético.
6. Git local y en la nube.

## Hecho (rama `mejoras-cpp-pybind`, en GitHub)

| Fase | Contenido | Verificación |
|---|---|---|
| 1. Núcleo C++ | Validaciones, cuerpo común, `division_by_zero`, `prime_power_factor` con `mpz_root`, `factor()` canónico, `evaluate`/`compose`/`is_squarefree`, concepto `FiniteField` | `test_all` 171.162, `test_robustez` 410, `smoke` 15 + 242, `xcheck` 924: 0 fallos |
| 1. Build | `build.py` (tests, oracle, module, pytest, cov-cpp, bench, all, ci), `build.sh`, CMake/CTest, CI de GitHub (Linux + Windows MSYS2), oráculo corregido | `build.py all`: todo correcto |
| 1. Bench | `bench/bench_suite.cpp` (128 escenarios, checksums), `run_bench.py` (build/run/interleave/compare/module), `bench_python.py` | Compila contra las cabeceras originales y las nuevas |
| 2. Binding | `bindings.cpp` compatible y ampliado, conversión de enteros vía bytes, traducción de excepciones | 160 tests en `test_native.py`; `bindings.cpp` cubierto al 100 % |
| 2. Paquete | `python-bindings/alcp/`: `GF`, `K["x"]`, conversión generosa, analizador, pretty print Unicode/ASCII/LaTeX | 692 tests en unos 11 s; cobertura del 100 % en líneas y ramas |
| 2. Ejemplos | `python-bindings/ejemplos.py`: 10 secciones, color ANSI, unas 14 comprobaciones | Unos 4 s |
| 3. Optimización | GMP en sitio, reducción perezosa, backend `Fp64`/`Fq64`, NTT en palabras y multi-limb, Karatsuba sobre vistas, umbrales, paralelismo, capa Python con cachés. Informe en [optimizacion/README.md](optimizacion/README.md) | Suite C++ **24,4x** frente a `baseline-original` (128 checksums iguales); módulo Python 9,7x; `build.py all` correcto, 709 tests de pytest con cobertura del 100 % |
| 3. Comparativa | `bench/compare_libs.py` frente a python-flint, galois y SymPy (14 escenarios, resultados verificados). Informe en [optimizacion/comparativa.md](optimizacion/comparativa.md) | alcp pasa de 248x a 6,0x el tiempo de FLINT (1 hilo, media geométrica); más rápido que galois y SymPy puro en 13 de 14 y 10 de 10 escenarios |

Cobertura C++ (tests C++ + pytest), tras la fase 3: 94,4 % de líneas, 98,4 % de funciones y `bindings.cpp` al 100 %. Antes de la fase 3 era el 98,3 % de líneas; la diferencia está en instanciaciones de los ayudantes paralelos y multi-limb que los tests no recorren.

| 4. Nivel A | División de Newton (`divmod`, `Reducer` en `pow_mod`/`is_irreducible`/`distinct_degree`) con umbrales calibrados, inverso en F_q por Euclides extendido, Ben-Or sin la comprobación final redundante. Informe en [optimizacion/fase4.md](optimizacion/fase4.md) | Suite 1,19x sobre la fase 3 (27,7x frente al original, 128 checksums iguales); `test_fase4` 610 comprobaciones; distancia a FLINT 7,2x → 5,9x |
| 4. Nivel B | Kronecker sobre Z (`kronecker.hpp`), half-GCD en `gcd`/`gcd_ext`, Frobenius por composición modular; umbrales de Newton recalibrados. Informe en [optimizacion/fase4.md](optimizacion/fase4.md) | Suite 1,25x sobre el nivel A (36,8x frente al original, 128 checksums iguales); `test_nivel_b` 31 bloques; distancia a FLINT 5,9x → 2,7x |
| 5 | NTT perezosa sin saltos, Euclides en sitio en Fp64 (también en el caso base de half-GCD) y DDF de Kaltofen–Shoup; despacho, Newton y half-GCD recalibrados. Informe en [optimizacion/fase5.md](optimizacion/fase5.md) | Suite 1,14x sobre el nivel B (128 checksums iguales); `test_fase5` 26 comprobaciones; distancia a FLINT 2,7x → 1,66x (medido con batería) |
| 5. Corrección | `gcd_ext` en Fp64 por encima del umbral de half-GCD: sigue con `hgcd` y termina con el Euclides extendido en sitio (`cola_ext_w`), en lugar de `paso` sobre `Poly`. Detalle en [optimizacion/fase5.md](optimizacion/fase5.md) | De 0,39-0,74x a 1,4-5,1x frente al clásico (3,5-8,5x sobre la versión anterior) en grados 1024-4096; `test_fase5` 27 comprobaciones |
| 6 | Propuestas 1, 5, 6 y 8 de la investigación: Newton con producto medio y `Reducer`/`Composer` con transformadas precalculadas; Fp64 con p < 2^32 (acumulador de 64 bits, Barrett, Kronecker directo); DDF de la fase 4 sin `pow_mod` repetido; conversión directa en el binding. Informe en [optimizacion/fase6.md](optimizacion/fase6.md) | Suite 1,17x sobre la fase 5 (128 checksums iguales; con batería); binding 4-11x en conversiones; tests `test_fase6_*` (121 comprobaciones) y `test_fase6_conversiones.py` |
| 7 | Propuestas 2, 3, 4 y 7: half-GCD V3e; `FpN<2>` para p de 64-128 bits sin GMP (backend `'u128'`); NTT radix 4 con camino AVX2 para p < 2^30; extensiones pequeñas con `FqTab`/`FqSwar`. Informe en [optimizacion/fase7.md](optimizacion/fase7.md) | Suite 1,72x sobre la fase 6 (128 checksums iguales); F_(2^8) 45x, F_(7^4) 10x, F_(2^127−1) 3,6x; tests `test_fase7_*` |
| 8 | Reducer por tabla vectorizada (p < 2^16), Euclides clásico con AVX2 (p < 2^31), FqSwar con NTT auxiliar y huecos de 16 bits, umbral de Karatsuba de FqTab y cabos sueltos de la revisión de la fase 7. Informe en [optimizacion/fase8.md](optimizacion/fase8.md) | Suite 1,076x sobre la fase 7 (128 checksums iguales); frente a FLINT: gcd 2,22x, factor F_101 1,34x, producto F_(3^30) 2,45x; tests `test_fase8_*` (358 comprobaciones) |
| 9 | `pow_mod` con base x de izquierda a derecha y con ventana deslizante, paso de Euclides sin inversión, EDF con norma por Frobenius, divisores mónicos sin inversión, cuadrados por simetría y lineales en característica 2, umbrales del half-GCD de `gcd` recalibrados y la política del generador reunida en `productos_sin_rng`. Rama `feature/pow-x-mod`, integrada en `develop` el 12-nov-2026 (sin versión publicada todavía). Informe en [optimizacion/fase9.md](optimizacion/fase9.md) | Suite 1,064x sobre la fase 8 (128 checksums iguales): `pow_mod` 1,52x, `factor` 1,40x, `is_irreducible` 1,29x; `factor` en F_(2^127−1) 2,5x; frente a FLINT, `factor` F_(2^127−1) 3,35x y `factor` de grado 40 en F_101 en paridad (1,00x); tests `test_fase9_*` (100.608 comprobaciones) y diferencial de 6974 líneas idéntico a `develop` |
| 10 | Producto modular fusionado (`Reducer::mulmod`: producto y división escolares sobre los mismos acumuladores, para módulos de grado ≤ 32), Euclides en sitio y sin inversión en los cuerpos que no son `Fp64` (FpN2, Fp con GMP, Fq, FqTab, FqSwar) y umbrales del half-GCD de `gcd` de esos cuerpos. Rama `feature/mulmod-fusionado`, integrada en `develop` el 14-nov-2026 (sin versión publicada todavía). Informe en [optimizacion/fase10.md](optimizacion/fase10.md) | `factor` 2,1x con el primo de 255 bits, 1,8-2,0x en F_(2^61−1) y 1,4-1,6x en F_(2^127−1); `is_irreducible` 1,4-1,8x; `gcd` 1,6x con GMP y 1,4-1,6x en F_((2^61−1)^2); en FqTab `gcd` deja de usar un half-GCD que era unas 3 veces más lento desde grado 384. Sin pasada limpia de la suite completa (ruido en la máquina) ni comparativa con FLINT (python-flint bloqueado); los 128 checksums coinciden; tests `test_fase10_*` (38.290 comprobaciones) |
| 11 | Cuerpo primo de tres y cuatro palabras, `FpN<3>` y `FpN<4>` (p de 129 a 256 bits, que iban enteros por GMP): elementos en forma de Montgomery, acumulador perezoso de 2N + 1 palabras con pliegue de los bits altos; `Poly<FpN<N>>` con umbrales propios; FFT genérica sin divisiones y con hilos según el coste del elemento; backends `u192` y `u256` del binding. Rama `feature/fpn-cuatro-palabras`, **pendiente de integrar en `develop`**. Informe en [optimizacion/fase11.md](optimizacion/fase11.md) | Grupo `fp.p256` de la suite 2,39x (suite completa 1,115x, 128 checksums iguales); frente a `Fp` con p de 255 bits, `gcd` 2,5-3,4x, `gcd_ext` 2,2-4,5x, `factor` 2,7-3,1x e `is_irreducible` 2,6-3,2x; con 192 bits, 3,4-5,1x, 3,1-7,8x, 4,0-4,1x y 4,6-5,7x. Medido con el portátil en batería. Tests `test_fase11_fpn` (4.748 comprobaciones, 15 mutantes detectados) y 75 pruebas de pytest |

## Pendiente

- Fase 5 hecha (propuestas 1 a 3 de [optimizacion/investigacion-fase5.md](optimizacion/investigacion-fase5.md)); quedan las propuestas 4 a 10.
- Fase 6: hechas las propuestas 0, 1, 5, 6 y 8. Regresión menor conocida: `fp.m61.divmod.d2000_1000` a 0,95-0,96x.
- Fase 7: hechas las propuestas 2, 3, 4 y 7. También la 3d (tablas NTT con raíz determinista para las rutas sin generador): `divmod` desde Python pasa de 0,58x a 1,73x frente a FLINT. Y el Euclides clásico con el resto de cociente de grado 1 en una pasada (p < 2^31): `gcd` 1,36-1,60x. Newton recalibrado (`fp.ntt.pow_mod` 2,24x). Cobertura C++ de nuevo operativa: 90,7 % de líneas (gcov en texto; el JSON de MinGW truncaba las cuentas a 32 bits). Frente a FLINT (comparativa en [optimizacion/fase7.md](optimizacion/fase7.md)) alcp gana en producto, `divmod` y extensiones pequeñas y pierde en `gcd` con p = 998244353 (0,5x) y en `factor` con p = 101. Sin regresiones: las cuatro aparentes de la suite quedaron en 0,99x al repetirlas.
- Fase 8: hechas las propuestas 1, 2, 5, 6 y parte de la 4 (la 3 se descartó). Quedan: Newton con 2^16 < p < 2^32 sin NTT y repetir tres escenarios a 0,93x. (Los umbrales del half-GCD se recalibraron en la fase 9; `factor` de grado 40 en F_101 queda en paridad con FLINT.)
- Fase 9: hecha en una sola sesión y **sin revisión independiente** (diferencial contra `develop`, tests contra copias del algoritmo anterior y mutantes en su lugar); conviene revisarla antes de publicar una versión. Quedan: las rutas en frío (cuerpos con FFT y módulo de grado ≥ 33 con la caché vacía siguen por el `pow_mod` antiguo), los umbrales del half-GCD extrapolados o sin medir (p de 21-31 bits y de 9-15 bits sin NTT, sin AVX2), `fast.p7.toeplitz_divmod` a 0,95x sin haberse tocado ese código y la DDF de F_101 un 7 % peor en el perfil. Propuestas nuevas: F_2[x] empaquetado en bits, Euclides en sitio para FpN2 y Fp (GMP) (hecho en la fase 10), y agrupar los mcd de `is_irreducible`. Detalle en [optimizacion/fase9.md](optimizacion/fase9.md).
- Fase 10: también en una sola sesión y **sin revisión independiente**. Quedan: repetir la suite completa con la máquina en reposo (la pasada de 128 escenarios salió con ruido de hasta 10x en código no tocado) y la comparativa con FLINT cuando python-flint vuelva a cargarse; el umbral de half-GCD de `gcd_ext` en FqTab (192, heredado y sin medir) y `gcd_ext` en sitio para los cuerpos genéricos; los escenarios de `gcd_ext` oscilan entre 0,86x y 1,31x sin haberse tocado; una versión fusionada del producto modular con la tabla de la fase 8 (F_7, F_101 con grado 8-32). Detalle en [optimizacion/fase10.md](optimizacion/fase10.md).
- Fase 11: también en una sola sesión y **sin revisión independiente**. La batería se pasó sin `test_polinomios.py` ni `test_propiedades.py` (Smart App Control bloquea la DLL de `hypothesis`): hay que repetir `build.py all` y la cobertura cuando vuelva a cargarse, y la suite con la máquina enchufada. Quedan: el inverso de `FpN<N>` (sigue siendo `mpz_invert`, 0,98x), un cuadrado específico para `pow` (1,3x), pasar `FpN<2>` a forma de Montgomery (misma ganancia esperable en `fp.m127`), `gcd_ext` en sitio en los cuerpos genéricos (unas 3 veces más lento que `gcd`) y extensiones sobre p grande (`Fq` con p ≥ 2^62 sigue en GMP). Detalle en [optimizacion/fase11.md](optimizacion/fase11.md).
- Half-GCD: acelerar los productos de matrices; tras la fase 9, un nivel de half-GCD en `gcd` solo gana al clásico desde grado 8192 con NTT y p < 2^31 (desde 4096 en F_101 y desde 1024 con NTT y p de 62 bits).
- Repetir la suite y la comparativa de la fase 5 enchufado (se midieron con batería).
- Investigar el `gcd` de grado 500 en Fp64, a 0,78x en la suite, que no se reproduce aislado.
- Volver a medir la cobertura C++ (`build.py cov-cpp`) tras el nivel B y la fase 5.

- Terminar y probar el asignador rápido de la rama `exp/toolchain-wip` (1,23-1,25x preliminar).
- Recalibrar en otra máquina y en reposo los umbrales de despacho y de paralelismo.
- Revisar `fp.m127.elem_muladd` (~5 % más lento que el original con GMP).
- PGO y AVX2 en la NTT de `Fp64`, sin medir.
- Borrar a mano los restos de `.git/worktrees/med-*` y `wf_627ab9d6-2d7-*` (permisos) y recrear el worktree `scratchpad/baseline`, cuyo árbol está vacío.

## Resueltas en la fase 3

- `fp.ntt.gcd_ext.d400` (el despacho Auto elegía la FFT con un factor de grado 1): 441 → 2,4 ms.
- La FFT a grados pequeños: NTT en palabras de máquina y umbrales de despacho por backend.
