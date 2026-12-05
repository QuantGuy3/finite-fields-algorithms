# Fase 15: elementos de F_(p^n) sin reservas de memoria

Fecha: 15 de noviembre a 4 de diciembre de 2026. Rama `feature/fq-elementos-en-linea`, sobre
`feature/fq-sobre-fpn` (`cf91b5b`, la fase 14). La empezó una sesión de Claude Fable 5.2 y la
cerró una de Claude Opus 5.5.

**Las cifras son mediciones en la máquina del proyecto (Zen 3, Ryzen 7 7730U), casi todas con el
portátil en batería. Valen los cocientes medidos alternando las dos versiones dentro del mismo
proceso (`bench/calibra_elem_fq.cpp`), no los tiempos absolutos. Deben revisarse antes de
citarlas.**

## Resumen

Con un cuerpo base de palabras fijas (`Fp64`, `FpN<N>`), el elemento de `FqT` era un
`std::vector` de coeficientes. Cada suma, resta o producto de elementos creaba uno nuevo, y con la
UCRT de Windows una reserva y su liberación cuestan 60-80 ns
(`bench/results/fase15/reservas.txt`). Con extensiones pequeñas eso es más que la aritmética:
sumar dos elementos de F_((2^61-1)^2) costaba 36 ns, de los que 28 eran la reserva.

| # | Cambio | Dónde |
|---|---|---|
| 1 | **`VecCorto<T, C>`:** un contenedor con la interfaz de `std::vector` que usa la librería. Guarda hasta C elementos trivialmente copiables dentro del objeto y pasa al montón por encima | `vec_corto.hpp` (nuevo) |
| 2 | **`FqT::Elem` = `VecCorto`** cuando el coeficiente es trivialmente copiable; con GMP (`Fq`) sigue `std::vector<BigInt>`. Hay 64 bytes en línea (`ALCP_FQ_ELEM_BYTES`): 8 coeficientes de `Fp64`, 4 de `FpN<2>` y 2 de `FpN<3>`/`FpN<4>`. `ALCP_FQ_ELEM_VECTOR` devuelve el tipo anterior, para comparar | `fq.hpp` |
| 3 | `add`, `sub`, `neg` y `acc_reduce` escriben el resultado sin iniciarlo antes (`nuevo`); `inv` usa sus cuatro polinomios de trabajo en la pila (`Trabajo`, de capacidad C + 1) | `fq.hpp` |
| 4 | Rasgo `fft::elem_medio`, que reconoce los elementos de F_q sobre `Fp64` con su tipo nuevo para el bloque paralelo de la FFT (el mismo bloque de 1024 que antes) | `fft_tables.hpp`, `fft.hpp` |
| 5 | `FqTab::to_coeffs` sigue devolviendo `std::vector<uint64_t>` | `fq_tab.hpp` |

## Medidas

Medido de vector a elementos en línea, con `ALCP_THREADS=1`. Los cocientes juntan la pasada
completa del 25-nov (`bench/results/fase15/elem_estado_actual.txt`) y las del 15-nov.

| Cuerpo | Suma de elementos | `gcd` grado 32 | `gcd_ext` grado 32 | `factor` | `divmod` 64/32 |
|---|---|---|---|---|---|
| Fq64 F_((2^61-1)^2) | 4,6-5,0x | 1,9x | 1,7x | 1,56x (grado 12) | 1,3-1,7x |
| Fq64 F_(101^3) | 5,7-6,6x | 1,5-1,85x | 1,6x | 1,41x | 1,2x |
| Fq64 F_(1000003^4) | 5,1-5,6x | 1,45-1,6x | 1,4-1,5x | 1,45x | 1,1x |
| FqSwar F_(7^4) | 5,0x | 1,4x | 1,37x | 1,25x | 1,07x |
| FqN2 F_((2^127-1)^2) | 3,7-4,1x | 1,4-1,5x | 1,4x | 1,4x | 1,15x |
| FqN3 P-192² | 3,05-3,1x | 1,30-1,35x | 1,26-1,33x | 1,36-1,45x | 1,14-1,15x |
| FqN4 (2^255-19)² | 3,0-3,2x | 1,15-1,20x | 1,12-1,15x | 1,26-1,31x | 1,11-1,15x |
| En el montón (n > capacidad) | 1,07-1,3x | 0,96-1,04x | 0,96-1,02x | 0,99-1,09x | 0,96-1,04x |

### Variantes descartadas (no repetir)

Todas se midieron con `calibra_elem_fq`:

- **A:** copiar siempre el búfer entero con `memcpy`, también al mover un vector que está en el
  montón. Los cuerpos del montón (F_(65537^9), F_(3^30), F_((2^127-1)^5)) perdían 0,89-0,95x en
  `gcd` y `gcd_ext` (`elem_variante_A.txt`).
- **B:** copiar palabra a palabra con una barrera para que GCC no lo vectorice. Arregla la suma
  de polinomios con n = 2, pero frena el producto escolar a 0,81-0,89x.
- **B3:** copia escalonada con `switch`. Peor aún: 0,45x en un caso.
- **C:** `always_inline` en `acc_fma` y `base_fma`. No cambia nada.
- **Z:** búfer a cero en todos los constructores. Cuesta un 1-4 %.

**La elegida (B1):** en línea, `memcpy` del búfer entero (tamaño fijo, sin bucle); en el montón,
mover solo el puntero. El búfer se pone a cero solo en los constructores normales, no en los
resultados de las operaciones ni en las copias. La copia de un vector que pasó por el montón y se
acortó escribe en el miembro en línea de la unión, así que GCC no da avisos
`-Wmaybe-uninitialized` y no hace falta silenciarlo.

**Capacidad:** 32 bytes salió algo mejor que 64 con n = 2 y n = 4 (`gcd` de grado 32 en
F_(1000003^4): 1,62x frente a 1,45x), pero con 32 bytes F_(65537^8) pasaría al montón. 128 bytes
salió algo peor. Se queda en 64 bytes. Elegir la capacidad por cuerpo queda pendiente.

## Invariantes

- **Resultados idénticos:** cambia dónde viven los coeficientes, no los valores. La huella de
  resultados de `calibra_elem_fq` sale «iguales» en todos los casos, y
  `tests/test_fase15_elem.cpp` contrasta con `Fq` (GMP), que sigue con `std::vector`.
- **Generador aleatorio:** se consume igual. El test lo comprueba con la misma semilla y en frío
  (cuerpo recién creado: el siguiente `rand_below` y la caché de la FFT vacía).

## Verificación

- `tests/test_fase15_vec_corto.cpp`: 43 comprobaciones de `VecCorto` contra `std::vector` como
  modelo. Cubre las cuatro combinaciones línea/montón al copiar y mover, `push_back` cruzando la
  capacidad, `resize`, `assign`, `swap`, el orden y 6.000 operaciones al azar.
- `tests/test_fase15_elem.cpp`: 643 comprobaciones de paridad con `Fq` en grados a los dos lados
  de la capacidad (Fq64 1-17, FqSwar, FqN2 1-5, FqN3 y FqN4 1-3). Cubre elementos, inverso
  (también frente a `inv_fermat`), acumulador, polinomios, FFT, `factor` con la misma semilla,
  el generador en frío y FqTab.
- Mutantes a mano, los cuatro muertos:
  - no vaciar el origen al mover (12 fallos);
  - copiar n − 1 elementos del montón a la línea (se cae);
  - `nuevo` con n − 1 coeficientes (se cae);
  - `inv` sin recortar (se cae).
- Batería completa (`build.py all -j 4`) en checkout limpio de `c95dd8b`: **TODO CORRECTO**. Son
  35 programas C++, el oráculo (924), el módulo y pytest (916 superadas y 1 saltada), con
  cobertura de Python del 100 %.

## Pendiente

- Repetir las medidas enchufado.
- La suite `run_bench.py` frente a `cf91b5b`.
- Recalibrar los umbrales de `Poly` para `Fq64`, FqSwar y FqN (Newton, paso sin inversión,
  half-GCD): con elementos más baratos los cruces pueden moverse.
- Elegir la capacidad en línea por cuerpo (32 bytes ganaba con n ≤ 4).
