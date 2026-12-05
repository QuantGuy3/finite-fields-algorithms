# Álgebra Computacional sobre Cuerpos Finitos

Implementación de algoritmos de álgebra computacional sobre cuerpos finitos, desarrollada en dos versiones: Python original y port a C++23 con aritmética de precisión arbitraria.

## Contenido

### Python (Prácticas originales)
Tres prácticas que cubren progresivamente la teoría y algoritmia de cuerpos finitos:

- `cuerpos_finitos.py` — Práctica 1: aritmética en F_p, F_p[x] y F_q = F_p[x]/(g); test de irreducibilidad de Rabin; factorización en cuerpos finitos
- `factorizacion.py` — Práctica 2: factorización de Cantor–Zassenhaus (square-free, distinct-degree, equal-degree)
- `algoritmos_rapidos.py` — Práctica 3: multiplicación de Karatsuba, matrices de Toeplitz, FFT/IFFT de Cooley–Tukey

### C++23 (Port con BigInt + templates)
Re-implementación completa del código Python en C++23, con enteros de precisión arbitraria (GMP) y diseño genérico mediante conceptos y plantillas.

- Un único conjunto de algoritmos genéricos que funciona sobre cualquier campo que modele el concepto `Field`
- `Fp` (cuerpo primo) y `Fq` (extensión) comparten exactamente el mismo código de polinomios
- `Poly<Field>` incluye: aritmética, MCD, inverso modular, potencia modular, test de irreducibilidad, factorización completa y FFT
- La multiplicación de polinomios selecciona automáticamente el algoritmo óptimo (schoolbook, Karatsuba o FFT) según el tamaño de los operandos
- Binding Python mediante `pybind11`

## Tecnologías

- Python 3
- C++23 (GMP/mpz_class, pybind11, CMake)

## Mejoras de la rama `mejoras-cpp-pybind`

Trabajo sobre el port C++ y el binding pybind11. Las prácticas originales de `python/` no se han modificado.

| Área | Qué hay | Documento |
|---|---|---|
| Núcleo C++ | Validaciones, errores tipados, `factor()` canónico, `evaluate`/`compose`/`is_squarefree`, concepto `FiniteField` | [docs/diseno.md](docs/diseno.md) |
| Paquete Python `alcp` | `GF(q)`, `K["x"]`, conversión de tipos generosa (enteros, cadenas, listas, dicts, `Fraction`), impresión Unicode/ASCII/LaTeX | [docs/diseno.md](docs/diseno.md) §6 |
| Tests | Tests C++ (más de 170 000 comprobaciones), paridad con las prácticas originales y 709 tests de pytest con cobertura del 100 % | `build.py all` |
| Ejemplos | Recorrido didáctico por la librería | [python-bindings/ejemplos.py](python-bindings/ejemplos.py) |
| Velocidad | Mismos algoritmos, 24,4x más rápido de media en la suite C++ (128 escenarios) y 9,7x en el módulo Python | [docs/optimizacion/README.md](docs/optimizacion/README.md) |
| Comparativa | Frente a python-flint, galois y SymPy | [docs/optimizacion/comparativa.md](docs/optimizacion/comparativa.md) |
| Fase 4 (nivel A) | División de Newton, inverso en F_q por Euclides y test de irreducibilidad sin la comprobación redundante: 27,7x frente al original y distancia media a FLINT de 7,2x a 5,9x | [docs/optimizacion/fase4.md](docs/optimizacion/fase4.md) |
| Fase 4 (nivel B) | Producto de Kronecker sobre Z con GMP, half-GCD y Frobenius por composición modular: 36,8x frente al original y distancia media a FLINT de 5,9x a 2,7x | [docs/optimizacion/fase4.md](docs/optimizacion/fase4.md) |
| Fase 5 | NTT con mariposas perezosas (3,5x por mariposa), Euclides en sitio en Fp64 (2,4-3,6x) y DDF de Kaltofen–Shoup: suite 1,14x sobre el nivel B y distancia media a FLINT de 2,7x a 1,66x | [docs/optimizacion/fase5.md](docs/optimizacion/fase5.md) |
| Fase 6 | Newton con producto medio y transformadas precalculadas, F_p con p pequeño (acumulador de 64 bits, Kronecker sin divisiones), DDF sin `pow_mod` repetido y conversiones directas en el binding: suite 1,17x sobre la fase 5 (con batería); binding 4-11x en conversiones | [docs/optimizacion/fase6.md](docs/optimizacion/fase6.md) |
| Fase 7 | Half-GCD V3e, F_p con p de 64-128 bits sin GMP (`FpN<2>`), NTT radix 4 con AVX2 y extensiones pequeñas con tablas o empaquetadas: suite 1,72x sobre la fase 6; F_(2^8) 45x, F_(2^127−1) 3,6x | [docs/optimizacion/fase7.md](docs/optimizacion/fase7.md) |
| Fase 8 | Reducer por tabla vectorizada, Euclides con AVX2 y FqSwar con NTT: suite 1,076x sobre la fase 7; alcp supera a FLINT en todos los escenarios de la comparativa salvo `factor` de grado 40 en F_101 | [docs/optimizacion/fase8.md](docs/optimizacion/fase8.md) |
| Fase 9 | Potencias modulares (x^k de izquierda a derecha, ventana deslizante), Euclides sin inversión, factorización de igual grado con norma por Frobenius y umbrales del half-GCD: suite 1,064x sobre la fase 8, con `pow_mod` 1,52x, `factor` 1,40x e `is_irreducible` 1,29x; `factor` en F_(2^127−1) 2,5x | [docs/optimizacion/fase9.md](docs/optimizacion/fase9.md) |
| Fase 10 | Producto modular fusionado para módulos pequeños y Euclides en sitio en los cuerpos que no son `Fp64`: `factor` 1,4-2,1x e `is_irreducible` 1,4-1,8x con primos de 61 a 255 bits; `gcd` 1,6x con GMP | [docs/optimizacion/fase10.md](docs/optimizacion/fase10.md) |
| Fase 11 (rama `feature/fpn-cuatro-palabras`) | Cuerpo primo de tres y cuatro palabras (`FpN<3>`, `FpN<4>`) para p de 129 a 256 bits, en forma de Montgomery: grupo `fp.p256` de la suite 2,39x; `gcd` 2,5-3,4x, `factor` 2,7-3,1x e `is_irreducible` 2,6-3,2x frente a GMP con p de 255 bits, y 3,4-5,7x con 192 bits | [docs/optimizacion/fase11.md](docs/optimizacion/fase11.md) |
| Fase 12 (rama `feature/gcd-ext-en-sitio`) | Euclides extendido en sitio en los cuerpos que no son `Fp64`: `gcd_ext` clásico 1,2-2,5x hasta grado 128 y 1,4-1,8x con GMP; umbrales del half-GCD de `gcd_ext` recalibrados (en FqTab era hasta 1,9 veces más lento que el clásico) | [docs/optimizacion/fase12.md](docs/optimizacion/fase12.md) |
| Fase 13 (rama `feature/multiplicidad-por-cofactor`) | Multiplicidades de `factor()` a partir del cofactor: `factor` 1,03-1,10x con cuerpos pequeños | [docs/optimizacion/fase13.md](docs/optimizacion/fase13.md) |
| Fase 14 (rama `feature/fq-sobre-fpn`) | Extensiones F_(p^n) con p de 63 a 256 bits sobre `FpN` en lugar de GMP: producto de elementos 2,0-3,1x, `gcd` 2,1-3,7x, `factor` 2,2-2,8x | [docs/optimizacion/fase14.md](docs/optimizacion/fase14.md) |
| Fase 15 (rama `feature/fq-elementos-en-linea`) | Elementos de F_(p^n) con los coeficientes dentro del objeto, sin reservas de memoria: suma de elementos 3,0-6,6x, `gcd` 1,15-1,9x, `factor` 1,25-1,56x | [docs/optimizacion/fase15.md](docs/optimizacion/fase15.md) |
| Fase 16 (rama `refactor/limpieza`) | NTT AVX2 de 32 bits en las transformadas fijas y umbral de hilos de la NTT: `divmod` 4,24x y producto de grado 2048 2,37x con p = 998244353 | [docs/optimizacion/fase16.md](docs/optimizacion/fase16.md) |

### Uso rápido

Se necesitan g++ con C++23 y GMP (en Windows, MSYS2 ucrt64), Python 3 con `pybind11` y, para los tests, `pytest` y `pytest-cov`.

```bash
python build.py all
```

```bash
python python-bindings/ejemplos.py
```

```python
import alcp
K = alcp.GF(9, modulus="x^2+1")
R = K["x"]
f = R("x^4 + a*x + 2")
print(f.factor())
```
