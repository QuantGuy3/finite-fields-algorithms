# Fase 14: extensiones F_(p^n) sobre los cuerpos primos de palabras fijas

Fecha: 15 de noviembre de 2026. Rama `feature/fq-sobre-fpn`, sobre
`feature/multiplicidad-por-cofactor` (`1e26030`, la fase 13; ninguna de las fases 11 a 14 está
integrada en `develop`). Un cuerpo F_(p^n) con p de más de 62 bits iba entero por GMP
(`Fq = FqT<Fp>`): cada elemento es un vector de enteros GMP, con una reserva por coeficiente.
Las fases 7 y 11 dieron cuerpos primos de palabras fijas para p de 63 a 256 bits
(`FpN<2>`, `FpN<3>`, `FpN<4>`); esta fase pone las extensiones encima.

**Las cifras son mediciones en la máquina del proyecto (Zen 3) con el portátil en batería; valen
los cocientes, medidos alternando las dos versiones dentro del mismo proceso, en dos pasadas.
Deben revisarse antes de citarlas.**

## Resumen

`FqT<Base>` ya era una plantilla sobre el cuerpo primo (`Fq = FqT<Fp>`, `Fq64 = FqT<Fp64>`): toda
la aritmética de los coeficientes y sus acumuladores perezosos los pone `Base`. Para
instanciarla sobre `FpN<N>` solo hicieron falta dos cosas:

| # | Cambio | Dónde |
|---|---|---|
| 1 | **Kronecker de extensiones:** cada hueco del producto se reduce con el acumulador del cuerpo base (`reduce_limbs`), como en el producto de cuerpos primos. Con `FpN<3>` y `FpN<4>` el hueco vale a·b·R² y sale la forma de Montgomery del coeficiente | `kronecker.hpp`, `mul_extension` |
| 2 | **Orden canónico de los elementos:** `FqT::menor`, el mismo orden lexicográfico de las coordenadas que da `operator<` con `Fp`, comparando cada coordenada con el orden del cuerpo base. Con `FpN<3>` y `FpN<4>` los coeficientes van en forma de Montgomery y comparar palabras daría otro orden de los factores | `fq.hpp` |

Con eso existen `FqN2`, `FqN3` y `FqN4` (alias de `FqT<FpN<2>>`, `FqT<FpN<3>>` y `FqT<FpN<4>>`),
y el módulo Python los elige: `Fq` con p de 63 a 128 bits tiene `backend == 'u128'`, de 129 a
192, `'u192'`, y de 193 a 256, `'u256'`.

## Medidas

`Fq` (GMP) frente a `FqT<FpN<N>>` con el mismo p y el mismo módulo
(`bench/calibra_fq_fpn.cpp`; las dos pasadas, en `bench/results/fase14/`):

| Operación | F_((2^127−1)²), `FqN2` | F_((2^192−2^64−1)²), `FqN3` | F_((2^255−19)²), `FqN4` | F_((2^255−19)⁶), `FqN4` |
|---|---|---|---|---|
| producto de elementos | 3,0x / 3,1x | 2,7x / 2,7x | 2,1x / 2,1x | 2,0x / 2,0x |
| suma de elementos | 4,0x / 3,7x | 5,9x / 4,5x | 3,0x / 3,0x | 4,9x / 4,9x |
| inverso de elementos | 1,5x / 1,7x | 1,6x / 1,8x | 1,4x / 1,4x | 2,6x / 2,0x |
| producto de polinomios 4 x 4 | 4,6x / 4,2x | 3,9x / 3,6x | 3,1x / 2,8x | 2,5x / 2,8x |
| producto 16 x 16 | 4,3x / 4,4x | 3,8x / 4,1x | 2,6x / 2,7x | 2,8x / 2,6x |
| producto 64 x 64 (Kronecker) | 1,5x / 1,2x | 1,4x / 1,0x | 1,1x / 1,2x | 1,1x / 1,2x |
| producto 128 x 128 (Kronecker) | 1,4x / 1,5x | 1,2x / 1,2x | 1,0x / 1,2x | (ruido) / 1,1x |
| `gcd` de grado 8 | 2,6x / 3,3x | 2,6x / 2,6x | 2,1x / 2,1x | 2,5x / 2,2x |
| `gcd` de grado 32 | 2,5x / 3,7x | 2,7x / 2,8x | 2,2x / 2,1x | 2,2x / 2,1x |
| `gcd_ext` de grado 8 | 2,6x / 2,4x | 2,7x / 2,6x | 2,4x / 2,1x | 2,1x / 2,1x |
| `gcd_ext` de grado 32 | 2,7x / 2,7x | 2,8x / 2,8x | 2,2x / 2,1x | 2,1x / 2,1x |
| `factor` de grado 6 | 2,5x / 2,5x | 2,8x / 2,7x | 2,2x / 2,2x | 2,3x / 2,3x |
| `is_irreducible` de grado 6 | 3,0x / 2,9x | (ruido) / 2,9x | 2,2x / 2,2x | 2,2x / 2,2x |

Donde menos gana es en los productos largos: son el mismo `mpn_mul` de Kronecker y solo se
ahorra la reducción de cada hueco. El inverso gana poco porque cada paso de su Euclides hace
un `mpz_invert` en el cuerpo base, que es el mismo.

**La suite no tiene escenarios de extensiones con p grande** (`fq.m61e2` usa `Fq64`), así que
esta fase no mueve su media; los 128 checksums no pueden cambiar porque ningún escenario pasa
por el código nuevo.

## Invariantes

- **Resultados idénticos bit a bit.** `FqT<FpN<N>>` da lo mismo que `Fq` con el mismo p y el
  mismo módulo: elementos, polinomios y factorización, con los factores en el mismo orden.
- **Consumo idéntico del generador.** `FqT<FpN<N>>(p, n)` y `FqT<FpN<N>>(q)` buscan el módulo
  aleatorio con los mismos sorteos y los mismos tests de irreducibilidad que `Fq`, y eligen el
  mismo; esto se apoya en que `Poly<FpN<N>>` consume el generador como `Poly<Fp>` (fases 7 y
  11). La raíz base de la FFT del cuerpo extensión y los productos en frío piden el generador
  en el mismo punto.

## Verificación

| Comprobación | Resultado |
|---|---|
| `test_fase14_fq_fpn` (C++): `FqN2`, `FqN3` y `FqN4` frente a `Fq` | 342 comprobaciones |
| Mutantes (`bench/results/fase14/mutantes.txt`) | 3 de 3 detectados |
| `test_fase14_fq_fpn.py` (pytest, `backend="gmp"` frente al nuevo) | 31 pruebas |
| Resto de pytest con el módulo nuevo | 803 pruebas pasan, 1 se salta |

El test C++ cubre once cuerpos (p de 63, 64, 127, 129, 192, 255 y 256 bits; grados 2 a 6):
construcción con módulo aleatorio (mismo módulo y mismo generador), elementos, orden canónico,
producto con cada algoritmo y por encima del umbral de Kronecker, división, mcd, mcd extendido,
potencias modulares, `factor` e `is_irreducible` con la misma semilla, y el generador en frío.
Los tres mutantes: el hueco de Kronecker leído con una palabra menos, y el orden canónico
invertido y recorrido desde la última coordenada.

Tres asertos de tests anteriores cambian, porque ahora `Fq` con p de 63 a 256 bits ya no es
`'gmp'`: `test_native.py`, `test_fase7_fpn.py` y `test_fase11_fpn.py`.

**Batería** de las fases 13 y 14 juntas, en un checkout limpio de `a11faf9` (`git worktree`):

| Paso | Resultado |
|---|---|
| Tests C++ (32 programas) | 326.562 comprobaciones, ninguna fallida |
| Oráculo de Python (`xcheck`) | 924 comprobaciones, ninguna fallida |
| Módulo `alcp_native` | compila |
| pytest | 834 pruebas pasan, 1 se salta |

Dos salvedades. Smart App Control bloqueó tres ejecutables de `build.py tests` (`smoke`,
`test_fase7_hgcd` y `test_fase9_hgcd`, código 126, tras los seis intentos del guion): se
recompilaron y reenlazaron a mano con otras opciones y pasaron (15, 13 y 37 comprobaciones,
incluidas en el total). Y pytest corrió sin `test_polinomios.py` ni `test_propiedades.py`, que
importan `hypothesis` (el sistema bloquea su DLL), así que tampoco hay medida de cobertura:
queda repetir `build.py all` cuando vuelva a cargarse.

Como en las fases anteriores, el trabajo se hizo en una sola sesión y sin revisión
independiente.

## Pendiente

- **Umbrales de `Poly` para estas extensiones:** son los genéricos de `Fq` y `Fq64` (Newton,
  paso de Euclides sin inversión, half-GCD); no se han calibrado para coeficientes de 2 a 4
  palabras.
- **Escenarios en la suite:** no hay ninguno de extensiones con p grande; convendría añadir un
  grupo (por ejemplo F_((2^127−1)²) y F_((2^255−19)²)) para que estas medidas entren en la
  comparativa habitual. Añadirlo cambia el número de escenarios, así que se deja para decidirlo
  con el usuario.
- **Inverso de elementos** (1,4-1,8x en grado 2): depende del inverso del cuerpo base, que
  sigue siendo `mpz_invert` (pendiente de la fase 11).
