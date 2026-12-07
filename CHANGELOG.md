# Registro de cambios

Formato basado en [Keep a Changelog](https://keepachangelog.com/es-ES/1.1.0/). El proyecto
sigue [versionado semántico](https://semver.org/lang/es/) `vX.Y.Z`:

- `X`: cambios incompatibles de la API.
- `Y`: funcionalidad nueva compatible.
- `Z`: correcciones.

La versión está definida en un único sitio, `include/alcp/version.hpp`. El módulo nativo la
expone como `alcp_native.__version__`, y el paquete `alcp` declara la misma.

## [Sin publicar]

## [1.1.0] - 2026-12-07

Fases 9 a 16, integradas en `main` desde la rama `refactor/limpieza`; el informe de cada una
está en `docs/optimizacion/`. No cambian los resultados: son los mismos bit a bit y el
generador aleatorio se consume igual. Las fases 11 y 14 añaden cuerpos y valores de la
propiedad `backend` (ver «Añadido»). Frente a FLINT (python-flint 0.9.0, Zen 3), alcp es más
rápido en los 16 escenarios de la comparativa: 3,88x de media geométrica (informe de la
fase 16).

### Rendimiento
- **`pow_mod`:** con base x, de izquierda a derecha (un cuadrado por bit y un desplazamiento en
  lugar de un producto); con base general, ventana deslizante. 1,52x en la suite.
- **`factor` e `is_irreducible`:** factorización de igual grado con norma por Frobenius,
  divisores mónicos sin inversión y cuadrados por simetría (lineales en característica 2).
  `factor` 1,40x e `is_irreducible` 1,29x en la suite; `factor` en F_(2^127−1), 2,5x.
- **`gcd` en `Fp64`:** paso de Euclides sin inversión modular (hasta 2,2x en grado 16-48 con p
  de 30 bits) y umbrales del half-GCD recalibrados (antes `gcd` era hasta 2 veces más lento
  que el Euclides clásico entre grado 1800 y 8000 con NTT, y entre 768 y 4096 en F_101).
- **Suite de 128 escenarios:** 1,064x sobre la versión 1.0.0, con los checksums iguales.
- **Fase 10** (integrada en `develop` desde `feature/mulmod-fusionado`; informe en
  `docs/optimizacion/fase10.md`): producto modular fusionado para módulos de grado ≤ 32
  (`Reducer::mulmod`) y Euclides en sitio y sin inversión en FpN2, Fp con GMP, Fq, FqTab y
  FqSwar. `factor` 1,4-2,1x e `is_irreducible` 1,4-1,8x con primos de 61 a 255 bits; `gcd`
  1,6x con GMP.
- **Fase 11** (rama `feature/fpn-cuatro-palabras`; informe en
  `docs/optimizacion/fase11.md`): con p de 129 a 256 bits, `Fp(p)` deja de ir por GMP. Grupo
  `fp.p256` de la suite, 2,39x; `gcd` 2,5-3,4x, `gcd_ext` 2,2-4,5x, `factor` 2,7-3,1x e
  `is_irreducible` 2,6-3,2x con p de 255 bits, y entre 3,1x y 7,8x con p de 192 bits. El
  producto con FFT explícita de esos cuerpos, 1,6-2,0x.
- **Fase 12** (rama `feature/gcd-ext-en-sitio`; informe en
  `docs/optimizacion/fase12.md`): `gcd_ext` e `inv_mod` en sitio en los cuerpos que no son
  `Fp64` (FpN, Fp con GMP, Fq, FqTab, FqSwar): 1,2-2,5x hasta grado 128 y 1,4-1,8x con GMP a
  cualquier grado.
- **Fase 13** (rama `feature/multiplicidad-por-cofactor`; informe en
  `docs/optimizacion/fase13.md`): `factor` saca las multiplicidades del cofactor en lugar de
  dividir el polinomio entero por cada factor; 1,03-1,10x con cuerpos pequeños.
- **Fase 14** (rama `feature/fq-sobre-fpn`; informe en
  `docs/optimizacion/fase14.md`): las extensiones F_(p^n) con p de 63 a 256 bits dejan de ir
  por GMP. Producto de elementos 2,0-3,1x, `gcd` 2,1-3,7x, `factor` 2,2-2,8x.
- **Fase 15** (rama `feature/fq-elementos-en-linea`; informe en
  `docs/optimizacion/fase15.md`): los elementos de `FqT` sobre `Fp64` y `FpN` guardan hasta
  64 bytes de coeficientes dentro del objeto (`VecCorto`). Suma de elementos 3,0-6,6x, `gcd`
  1,15-1,9x, `factor` 1,25-1,56x.
- **Fase 16** (rama `refactor/limpieza`; informe en
  `docs/optimizacion/fase16.md`): las transformadas fijas usan la NTT AVX2 de 32 bits y la NTT
  en palabras solo lanza hilos desde 2^15 puntos (2^17 con AVX2). Umbrales recalibrados en el
  Zen 3. `fp.ntt.divmod.d2000_1000` 4,24x y `fp.ntt.mul_auto.d2048` 2,37x en la suite.

### Añadido
- **`FpN<3>` y `FpN<4>`** (`alcp/fpn.hpp`, fase 11): cuerpo primo de tamaño fijo para p de 129
  a 192 bits y de 193 a 256. Misma interfaz que `Fp` y mismos resultados; por dentro guardan
  los elementos en forma de Montgomery.
- **Backends `'u192'` y `'u256'`** en el módulo Python: los elige `Fp(p)` con
  `backend="auto"` para esos tamaños de p. La propiedad `backend` de un `Fp` con p de 129 a
  256 bits ya no vale `'gmp'` salvo que se pida con `backend="gmp"`.
- **`FqN2`, `FqN3` y `FqN4`** (`alcp/fq.hpp`, fase 14): extensiones sobre `FpN<2>`, `FpN<3>` y
  `FpN<4>`. En el módulo Python, `Fq` las elige con `backend="auto"` cuando p tiene de 63 a 256
  bits, y su propiedad `backend` vale `'u128'`, `'u192'` o `'u256'` (antes `'gmp'`). El `repr`
  de un `Fq` de GMP con p de esos tamaños añade `backend='gmp'`.

### Corregido
- **`gcd` en FqTab** usaba half-GCD desde grado 384, unas 3 veces más lento que el Euclides
  clásico; ya no lo usa. Los umbrales de `gcd` de Fp con GMP (640), FpN2 (2048) y Fq64 con p
  grande (1024) se han recalibrado. Los resultados no cambian, solo el tiempo.
- **`gcd_ext` en FqTab** usaba half-GCD desde grado 192 (umbral heredado, sin medir), hasta
  1,9 veces más lento que el Euclides clásico; ahora desde 4096. Los de Fp con GMP (384) y
  Fq con p de más de 32 bits (512) también se han recalibrado (fase 12).

### Cambiado
- La condición que protege el consumo del generador aleatorio está en un solo sitio,
  `Poly::productos_sin_rng`.

## [1.0.0] - 2026-11-10

Primera versión publicada en `main`. Reúne las fases 1 a 8 desarrolladas en `develop`, cuyos
informes están en `docs/optimizacion/`.

### Añadido
- **Núcleo C++23 de solo cabeceras** (`include/alcp/`): cuerpos `Fp` (GMP), `Fp64`,
  `FpN<2>`, `Fq`, `FqTab` y `FqSwar`, y polinomios con producto escolar, Karatsuba,
  Kronecker y FFT/NTT, división de Newton, half-GCD, irreducibilidad y factorización
  (Cantor–Zassenhaus con DDF de Kaltofen–Shoup).
- **Módulo pybind11 `alcp_native` y paquete Python `alcp`**, con cobertura de tests del
  100 %.
- **Herramientas de trabajo:** batería de tests C++, oráculo contra las prácticas Python
  originales, benchmarks (`bench/`), comparativa con python-flint, galois y SymPy, y CI.
- **Versionado semántico:** `version.hpp`, `alcp_native.__version__` y este registro.

### Rendimiento
- **Frente al código original**, en la suite de 128 escenarios: fases 3 a 7. Por ejemplo,
  1,72x en la fase 7 y 1,076x en la fase 8 sobre la anterior.
- **Frente a FLINT:** alcp es más rápido en todos los escenarios de la comparativa salvo
  `factor` de grado 40 en F_101 (0,86x). Ver `docs/optimizacion/fase8.md`.

## [0.1.0] - 2026-06-30

Subida original del repositorio: las prácticas Python de cuerpos finitos, un primer port
C++, sus tests y benchmarks, el binding pybind11 y el oráculo.

[1.0.0]: https://github.com/QuantGuy3/finite-fields-algorithms/compare/v0.1.0...v1.0.0
[0.1.0]: https://github.com/QuantGuy3/finite-fields-algorithms/releases/tag/v0.1.0
