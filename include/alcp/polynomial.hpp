// alcp/polynomial.hpp — Generic univariate polynomials over a finite field.
//
// A single template Poly<Field> carries a pointer to its field K and a
// little-endian, trimmed coefficient vector (c[i] is the coefficient of x^i;
// the zero polynomial has an empty vector, degree -1).  Because every
// operation goes through the Field interface, this one file provides the whole
// algebra of F_p[x] AND F_q[x] (and any other field implementing the
// interface), fulfilling the "algoritmos generales" requirement:
//
//   * ring arithmetic (+, -, *, divmod, /, %, scalar mul, monic, derivative)
//   * multiplication that AUTO-DISPATCHES schoolbook / Karatsuba / FFT by size
//   * gcd, extended gcd, modular inverse, modular exponentiation
//   * test de irreducibilidad de Ben-Or (gcd(f, x^{q^i} - x) para i <= n/2)
//   * Cantor-Zassenhaus factorization
//        radical (square-free part) -> distinct-degree -> equal-degree,
//        with per-factor multiplicities  (port of factorizacion.py, unified)
//   * evaluación (Horner), composición f(g(x)), test libre de cuadrados
//
// Cuerpo común: todas las operaciones binarias (+, -, *, mul, divmod, /, %,
// gcd, gcd_ext, inv_mod, pow_mod, multiplicity, compose) exigen que ambos
// operandos estén sobre el mismo cuerpo: el mismo objeto (camino rápido, una
// comparación de punteros) o un cuerpo con los mismos parámetros (same_field).
// Si no, lanzan std::invalid_argument("polinomios sobre cuerpos distintos").
// operator== NO lanza: dos polinomios sobre cuerpos distintos son distintos.
//
// Vida del cuerpo: Poly guarda un puntero al cuerpo, que debe sobrevivir al
// polinomio.  Por eso los constructores y factorías que reciben un cuerpo
// temporal (rvalue) están borrados (= delete): Poly<Fp>(Fp(7)) no compila.
//
// Errores: dividir por el polinomio cero lanza alcp::division_by_zero (deriva
// de std::domain_error); los argumentos inválidos, std::invalid_argument.
#pragma once

#include "bigint.hpp"
#include "errors.hpp"
#include "fft.hpp"
#include "field.hpp"
#include "fp64.hpp"  // acumulador de 64 bits de Poly<Fp64> (fase 6)
#include "fpn.hpp"   // umbrales de Poly<FpN2> (fase 7)
#include "kronecker.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <cstdint>
#include <future>
#include <memory>
#include <mutex>  // std::call_once (fase 8)
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

namespace alcp {

// Which multiplication algorithm to use.  Auto picks by operand size; the
// explicit modes exist so tests can cross-check them against each other.
enum class MulAlgo { Auto, Schoolbook, Karatsuba, FFT, Kronecker };

// Cómo calcular la sucesión de Frobenius H_i = x^{q^i} mod f en is_irreducible
// y distinct_degree (fase 4, nivel B): Potencia = H_i = H_{i-1}^q (el original);
// Composicion = H_i = H_{i-1}(H_1) por composición modular de Brent-Kung con
// las potencias de H_1 precalculadas; Auto elige (ver Frobenius).
enum class FrobeniusAlgo { Auto, Potencia, Composicion };

// ---------------------------------------------------------------------------
// Euclides en sitio sobre palabras de máquina (fase 5, solo Fp64)
// ---------------------------------------------------------------------------
// gcd_classic y gcd_ext_classic de Fp64 hacen los MISMOS cocientes, en el
// mismo orden, que el algoritmo original, pero sobre dos vectores u64 que se
// intercambian, sin reservar un vector de acumuladores de 128 bits en cada
// paso.  Cada fila de la división es un axpy con el multiplicador de Shoup del
// factor (precalculado una vez por fila) y sin saltos dependientes de los datos.
// Como la aritmética es exacta módulo p, el resultado es idéntico.  Medido en
// docs/optimizacion/investigacion-fase5.md: 2,4x a 3,6x frente a la versión
// anterior.  Requiere p < 2^62 (garantizado por Fp64).
namespace euclides {

using W = std::uint64_t;
using W128 = unsigned __int128;

// Cociente de Shoup de c: floor(c·2^64 / p), con 0 <= c < p.
inline W shoup(W c, W p) { return static_cast<W>((static_cast<W128>(c) << 64) / p); }

// r[j] = r[j] + c·b[j] mod p para j < len (r[j], b[j], c en [0, p)), sin saltos.
inline void axpy(W* r, const W* b, std::size_t len, W c, W cs, W p) {
    for (std::size_t j = 0; j < len; ++j) {
        const W q = static_cast<W>((static_cast<W128>(cs) * b[j]) >> 64);
        W v = c * b[j] - q * p;                    // c·b[j] mod p, en [0, 2p)
        v -= p & (0 - static_cast<W>(v >= p));     // en [0, p)
        W s = r[j] + v - p;                        // en (-p, p) como entero con signo
        s += p & (0 - (s >> 63));                  // en [0, p)
        r[j] = s;
    }
}

// ---- Filas de la división en AVX2 con p < 2^31 (fase 8) --------------------
// Los coeficientes siguen guardados en u64, pero con p < 2^31 caben en la
// mitad baja de cada carril de 64 bits, que es justo lo que lee
// _mm256_mul_epu32: 4 coeficientes por registro, sin empaquetar ni
// desempaquetar.  c·b mod p se calcula con el cociente de Shoup de 32 bits
// cs = floor(c·2^32 / p), precalculado una vez por fila (como la convolución
// AVX2 de la fase 7): q = floor(cs·b / 2^32) es floor(c·b/p) o uno menos
// (b < 2^32), así que c·b - q·p está en [0, 2p) y una resta condicional lo deja
// en [0, p).  Las sumas se reducen igual, de dos en dos, para que todo quepa en
// 32 bits (2p < 2^32).  Cada coeficiente acaba en su representante canónico de
// [0, p): resultado idéntico bit a bit al escalar.  Mismo despacho que la NTT
// AVX2 (word::avx2_disponible; desactivado a -O0, ver ALCP_NTT_AVX2); sin AVX2
// o con p >= 2^31 se usa el código escalar de siempre.
#if ALCP_NTT_AVX2
namespace avx2 {

using V = __m256i;

#define ALCP_EUC_FN __attribute__((target("avx2")))
#define ALCP_EUC_IN __attribute__((target("avx2"), always_inline)) inline

ALCP_EUC_IN V ld(const W* q) { return _mm256_loadu_si256(reinterpret_cast<const V*>(q)); }
ALCP_EUC_IN void st(W* q, V v) { _mm256_storeu_si256(reinterpret_cast<V*>(q), v); }
ALCP_EUC_IN V set1(W x) { return _mm256_set1_epi64x(static_cast<long long>(x)); }
// x en [0, 2p) -> [0, p): min(x, x - p) sin signo en 32 bits (la mitad alta de
// cada carril es 0 en x y en P y sigue siéndolo).
ALCP_EUC_IN V red(V x, V P) { return _mm256_min_epu32(x, _mm256_sub_epi32(x, P)); }
// c·b mod p en [0, p) con Shoup de 32 bits (b < 2^32 en cada carril).
ALCP_EUC_IN V mul(V C, V CS, V b, V P) {
    const V q = _mm256_srli_epi64(_mm256_mul_epu32(CS, b), 32);
    return red(_mm256_sub_epi64(_mm256_mul_epu32(C, b), _mm256_mul_epu32(q, P)), P);
}
// Cociente de Shoup de 32 bits: floor(c·2^32 / p) (c < p < 2^31).
inline W shoup32(W c, W p) { return (c << 32) / p; }

// r[j] = r[j] + c·b[j] mod p para j < len (como euclides::axpy).
ALCP_EUC_FN inline void axpy(W* r, const W* b, std::size_t len, W c, W p) {
    const V P = set1(p), C = set1(c), CS = set1(shoup32(c, p));
    std::size_t j = 0;
    for (; j + 4 <= len; j += 4) st(r + j, red(_mm256_add_epi64(ld(r + j), mul(C, CS, ld(b + j), P)), P));
    for (; j < len; ++j) r[j] = (r[j] + c * b[j]) % p;  // cola: cabe en 64 bits
}

// r[j] = r[j] + c1·b[j-1] + c0·b[j] mod p para j < n (b[-1] = 0, n >= 1): las
// dos filas fusionadas del cociente de grado 1 (fase 7).  b[j-1] se lee con
// una carga no alineada desplazada un coeficiente.
ALCP_EUC_FN inline void fila2(W* r, const W* b, std::size_t n, W c1, W c0, W p) {
    const V P = set1(p), C1 = set1(c1), CS1 = set1(shoup32(c1, p)), C0 = set1(c0), CS0 = set1(shoup32(c0, p));
    r[0] = (r[0] + c0 * b[0]) % p;
    std::size_t j = 1;
    for (; j + 4 <= n; j += 4) {
        const V t = red(_mm256_add_epi64(ld(r + j), mul(C1, CS1, ld(b + j - 1), P)), P);
        st(r + j, red(_mm256_add_epi64(t, mul(C0, CS0, ld(b + j), P)), P));
    }
    for (; j < n; ++j) r[j] = (r[j] + c1 * b[j - 1] + c0 * b[j]) % p;  // < 2^63
}

// r[j] = l2·r[j] + c1·b[j-1] + c0·b[j] mod p para j < n (b[-1] = 0, n >= 1): la
// fila del paso sin inversión (fase 9, ver resto_sin_inv).  Tres productos de
// Shoup por coeficiente; cada suma parcial está en [0, 2p) y se reduce.
ALCP_EUC_FN inline void fila3(W* r, const W* b, std::size_t n, W l2, W c1, W c0, W p) {
    const V P = set1(p), L2 = set1(l2), LS = set1(shoup32(l2, p)), C1 = set1(c1), CS1 = set1(shoup32(c1, p)),
            C0 = set1(c0), CS0 = set1(shoup32(c0, p));
    r[0] = (l2 * r[0] + c0 * b[0]) % p;  // < 2^63
    std::size_t j = 1;
    for (; j + 4 <= n; j += 4) {
        const V t = red(_mm256_add_epi64(mul(L2, LS, ld(r + j), P), mul(C1, CS1, ld(b + j - 1), P)), P);
        st(r + j, red(_mm256_add_epi64(t, mul(C0, CS0, ld(b + j), P)), P));
    }
    for (; j < n; ++j) r[j] = (l2 * r[j] + c1 * b[j - 1] + c0 * b[j]) % p;  // < 3·2^62 < 2^64
}

#undef ALCP_EUC_FN
#undef ALCP_EUC_IN

}  // namespace avx2
#endif  // ALCP_NTT_AVX2

// Longitud mínima de fila para el camino AVX2 (por debajo, el escalar).
inline constexpr std::size_t kAvx2Min = 8;

// ¿Filas AVX2 para este p? (p < 2^31 y CPU con AVX2; nunca a -O0.)
inline bool usa_avx2(W p) {
#if ALCP_NTT_AVX2
    return p < (W(1) << 31) && fft::word::avx2_disponible();
#else
    (void)p;
    return false;
#endif
}

// ¿Filas AVX2 de longitud n para este p?
inline bool filas_avx2(std::size_t n, W p) { return n >= kAvx2Min && usa_avx2(p); }

// -x mod p para x en [0, p).
inline W negado(W x, W p) { return x == 0 ? 0 : p - x; }

// Grado de un vector (el índice del último no nulo hasta `hasta`), -1 si es cero.
inline int grado(const std::vector<W>& a, int hasta) {
    while (hasta >= 0 && a[static_cast<std::size_t>(hasta)] == 0) --hasta;
    return hasta;
}

// r[j] = r[j] + c1·b[j-1] + c0·b[j] mod p para j < n (b[-1] = 0), con una sola
// reducción de Barrett por coeficiente (p < 2^31).
[[gnu::always_inline]] inline void fila2_barrett(W* r, const W* B, std::size_t n, W c1, W c0, W p) {
    const W mu = ~W(0) / p;
    W prev = 0;  // b[j - 1], 0 para j = 0
    for (std::size_t j = 0; j < n; ++j) {
        const W s = r[j] + c1 * prev + c0 * B[j];
        prev = B[j];
        const W qq = static_cast<W>((static_cast<W128>(s) * mu) >> 64);
        // mu = floor((2^64-1)/p) cumple 2^64 - p·mu <= p, así que qq es
        // floor(s/p) o uno menos: v en [0, 2p) (revisión de la fase 7).
        W v = s - qq * p;
        v -= p & (0 - static_cast<W>(v >= p));
        r[j] = v;
    }
}

// Bucle general de resto: para cada grado dr, a += (-factor)·x^(dr-db)·b con
// fila(a + dr - db, factor) (factor != 0).
template <class Fila>
[[gnu::always_inline]] inline int resto_filas(std::vector<W>& a, int da, int db, W inv_lead, W p, std::vector<W>* q,
                                             const Fila& fila) {
    for (int dr = da; dr >= db; --dr) {
        const W lr = a[static_cast<std::size_t>(dr)];
        if (lr == 0) continue;
        const W factor = static_cast<W>(static_cast<W128>(lr) * inv_lead % p);
        if (q) (*q)[static_cast<std::size_t>(dr - db)] = factor;
        fila(a.data() + (dr - db), factor);
        a[static_cast<std::size_t>(dr)] = 0;
    }
    return grado(a, db - 1);
}

// Fase 7: cociente de grado 1, el caso típico del Euclides, con p < 2^31 (ver
// resto; da = db + 1, db >= 1).  Las dos filas de la división escolar (factor
// f1 en grado da, f0 en grado db) se aplican en UNA pasada: a[j] += c1·b[j-1] +
// c0·b[j], c = -f.  f0 depende de a[db] DESPUÉS de la primera fila, que se
// calcula aparte.  Mismos factores (y por tanto mismo cociente) y mismo resto
// módulo p: resultado idéntico.  La suma a[j] + c1·b + c0·b cabe en 64 bits
// (< 2^31 + 2^63) y se reduce una sola vez (Barrett, como fma2).  Con p >= 2^31
// no compensa (medido: F_(2^61-1) 0,94x por la reducción de 128 bits extra de
// a[db]) y se usa el bucle general.
// Con p < 2^31 los productos caben en 64 bits (también c1·b + a[db] < 2^62 +
// 2^31): % de 64 bits, no de 128.
[[gnu::always_inline]] inline int resto_grado1(std::vector<W>& a, int da, const std::vector<W>& b, int db, W inv_lead,
                                              W p, std::vector<W>* q) {
    const std::size_t ldb = static_cast<std::size_t>(db);
    const W f1 = a[static_cast<std::size_t>(da)] * inv_lead % p;
    const W c1 = negado(f1, p);
    W adb = a[ldb];
    if (c1 != 0) adb = (c1 * b[ldb - 1] + adb) % p;
    const W f0 = adb * inv_lead % p;
    const W c0 = negado(f0, p);
    if (q) {
        (*q)[0] = f0;
        (*q)[1] = f1;
    }
#if ALCP_NTT_AVX2
    if (filas_avx2(ldb, p))  // fase 8: la misma pasada en AVX2
        avx2::fila2(a.data(), b.data(), ldb, c1, c0, p);
    else
#endif
        fila2_barrett(a.data(), b.data(), ldb, c1, c0, p);
    a[static_cast<std::size_t>(da)] = 0;
    a[ldb] = 0;
    return grado(a, db - 1);
}

// ¿Cociente de grado 1 con divisor no constante (el caso típico del Euclides)?
inline bool cociente_grado1(int da, int db) { return da == db + 1 && db >= 1; }

// a <- a mod b en sitio (b[db] != 0, inv_lead = b[db]^{-1}); devuelve el nuevo
// grado de a.  Si q no es nulo, guarda en él el cociente (da - db + 1
// coeficientes).  Es la división escolar original: para cada grado dr de
// arriba abajo, factor = a[dr]·inv_lead y a -= factor·x^(dr-db)·b; los
// coeficientes nulos que aparecen se saltan.
inline int resto(std::vector<W>& a, int da, const std::vector<W>& b, int db, W inv_lead, W p,
                 std::vector<W>* q) {
    if (q) q->assign(da >= db ? static_cast<std::size_t>(da - db + 1) : 0, 0);
    if (da < db) return da;
    if (cociente_grado1(da, db) && p < (W(1) << 31)) return resto_grado1(a, da, b, db, inv_lead, p, q);
    const std::size_t ldb = static_cast<std::size_t>(db);
#if ALCP_NTT_AVX2
    // Fase 8: el mismo bucle con las filas en AVX2.  La decisión se toma fuera
    // del bucle para no tocar el código escalar (con la rama dentro,
    // gcd_ext_classic con p >= 2^31 perdía un 10-15 %).
    if (filas_avx2(ldb, p))
        return resto_filas(a, da, db, inv_lead, p, q, [&](W* r, W f) { avx2::axpy(r, b.data(), ldb, p - f, p); });
#endif
    return resto_filas(a, da, db, inv_lead, p, q, [&](W* r, W f) {
        const W c = p - f;  // -factor
        axpy(r, b.data(), ldb, c, shoup(c, p), p);
    });
}

// ---- Paso de Euclides sin inversión (fase 9) --------------------------------
// Cada paso de `resto` invierte el coeficiente principal del divisor (K.inv,
// un Euclides extendido sobre enteros): medido en Zen 3, 36 ns con p de 30
// bits y 92 ns con p de 61, entre el 35 % y el 50 % de un mcd de grado 16-100
// (bench/calibra_sininv.cpp).  El mcd mónico no necesita los restos exactos:
// vale cualquier múltiplo escalar no nulo.  Con cociente de grado 1 (da = db
// + 1, el caso típico), l = lc(b), a_n = lc(a):
//     l²·a - (l·a_n·x + (l·a_{n-1} - a_n·b_{m-1}))·b
// es l² veces el resto de a entre b, y no hace falta dividir.  En una pasada:
//     a[j] <- l2·a[j] + c1·b[j-1] + c0·b[j],   j < db,
// con l2 = l², c1 = -l·a_n y c0 = a_n·b_{m-1} - l·a_{n-1}: tres productos por
// coeficiente en lugar de dos, a cambio de la inversión.  Como l != 0, cada
// resto tiene el mismo grado y los mismos ceros que el exacto, la sucesión de
// grados es la misma y el último resto no nulo es un múltiplo escalar del mcd:
// tras .monic(), el resultado es idéntico bit a bit.  SOLO sirve para el mcd
// simple (gcd_classic_w): gcd_ext y half-GCD necesitan los cocientes exactos.
// Los pasos con otro cociente (raros) siguen por `resto`; mezclarlos es
// correcto por la misma razón.
//
// Hasta qué grado del divisor compensa: el producto extra cuesta en proporción
// a db y la inversión ahorrada no depende de db, así que se decide en cada
// paso.  Calibrado con bench/calibra_sininv.cpp (Zen 3, mcd de grados n y
// n - 1, exacto / sin inversión; el paso deja de compensar hacia la mitad del
// grado n en que se igualan los dos mcd completos):
//   p de 30-31 bits (K.inv 38 ns): n = 16-48 2,0-2,2x; 100 1,75x; 256 1,33x;
//     512 1,08x; se igualan en n ≈ 700.
//   p de 16-20 bits (16-20 ns): 16-48 1,5-1,8x; 100 1,3-1,4x; igual en ≈ 480.
//   p de 12-13 bits (12-13 ns): 16-48 1,3-1,5x; igual en ≈ 320.
//   F_101 (7 ns): 8-24 1,15-1,19x; igual en ≈ 100.   F_31 (5,5 ns): 8-16
//     1,13x; igual en ≈ 55.   F_2, F_3 y F_7 (2-4 ns): 0,9x, nunca compensa.
//   p >= 2^31 (filas escalares con Shoup de 64 bits): p de 33 bits (40 ns)
//     16-48 1,3-1,4x, igual en ≈ 230; p de 61-62 bits (90 ns) 16-32 1,7-1,85x,
//     100 1,33x, igual en ≈ 430.
// De ahí 13·bits - 44 con p < 2^31 (0 con p < 16) y 3,5·bits con p mayor.  Sin
// AVX2 las filas de p < 2^31 son escalares y el producto extra pesa más: un
// tercio (estimado, no medido).
#ifdef ALCP_EUC_SININV_MAX
inline std::size_t sin_inv_max(W) { return ALCP_EUC_SININV_MAX; }  // solo para calibrar
#else
inline std::size_t sin_inv_max(W p) {
    std::size_t bits = 0;
    for (W t = p; t != 0; t >>= 1) ++bits;
    if (p >= (W(1) << 31)) return 7 * bits / 2;
    if (bits < 5) return 0;
    const std::size_t t = 13 * bits - 44;
    return usa_avx2(p) ? t : t / 3;
}
#endif

// a <- múltiplo escalar no nulo de (a mod b), con da = db + 1 y db >= 1 (ver
// arriba); devuelve el nuevo grado de a.
// r[j] = l2·r[j] + c1·b[j-1] + c0·b[j] mod p para j < n (b[-1] = 0), con una
// sola reducción de Barrett por coeficiente (p < 2^31: la suma es < 3·2^62).
[[gnu::always_inline]] inline void fila3_barrett(W* r, const W* B, std::size_t n, W l2, W c1, W c0, W p) {
    const W mu = ~W(0) / p;
    W prev = 0;  // b[j - 1], 0 para j = 0
    for (std::size_t j = 0; j < n; ++j) {
        const W s = l2 * r[j] + c1 * prev + c0 * B[j];  // < 3·2^62 < 2^64
        prev = B[j];
        const W qq = static_cast<W>((static_cast<W128>(s) * mu) >> 64);
        W v = s - qq * p;  // en [0, 2p), como en `resto`
        v -= p & (0 - static_cast<W>(v >= p));
        r[j] = v;
    }
}

// La fila de resto_sin_inv con p < 2^31: los productos caben en 64 bits (como
// en `resto`).
[[gnu::always_inline]] inline void fila3_pequeno(W* r, const W* B, std::size_t ldb, W l, W an, W an1, W p) {
    const W l2 = l * l % p;
    const W c1 = (p - l * an % p) % p;
    const W c0 = (an * B[ldb - 1] + (p - l * an1 % p)) % p;  // < 2^62 + 2^31
#if ALCP_NTT_AVX2
    if (filas_avx2(ldb, p))
        avx2::fila3(r, B, ldb, l2, c1, c0, p);
    else
#endif
        fila3_barrett(r, B, ldb, l2, c1, c0, p);
}

// La fila de resto_sin_inv con p < 2^62: tres productos de Shoup de 64 bits,
// cada uno en [0, 2p) sin la resta final; las sumas parciales son < 4p < 2^64
// y se bajan a [0, 2p) antes de sumar el siguiente.
[[gnu::always_inline]] inline void fila3_shoup(W* r, const W* B, std::size_t ldb, W l, W an, W an1, W p) {
    const auto mulmod = [p](W x, W y) { return static_cast<W>(static_cast<W128>(x) * y % p); };
    const W l2 = mulmod(l, l);
    const W c1 = negado(mulmod(l, an), p);
    W c0 = mulmod(an, B[ldb - 1]) + negado(mulmod(l, an1), p);
    c0 -= p & (0 - static_cast<W>(c0 >= p));
    const W s2 = shoup(l2, p), s1 = shoup(c1, p), s0 = shoup(c0, p);
    const W p2 = 2 * p;
    W prev = 0;
    for (std::size_t j = 0; j < ldb; ++j) {
        const W x = r[j], y = B[j];
        W v = l2 * x - static_cast<W>((static_cast<W128>(s2) * x) >> 64) * p;
        v += c1 * prev - static_cast<W>((static_cast<W128>(s1) * prev) >> 64) * p;
        v -= p2 & (0 - static_cast<W>(v >= p2));
        v += c0 * y - static_cast<W>((static_cast<W128>(s0) * y) >> 64) * p;
        v -= p2 & (0 - static_cast<W>(v >= p2));
        v -= p & (0 - static_cast<W>(v >= p));
        prev = y;
        r[j] = v;
    }
}

// a <- múltiplo escalar no nulo de (a mod b), con da = db + 1 y db >= 1 (ver
// arriba); devuelve el nuevo grado de a.
inline int resto_sin_inv(std::vector<W>& a, int da, const std::vector<W>& b, int db, W p) {
    const std::size_t ldb = static_cast<std::size_t>(db);
    W* r = a.data();
    const W* B = b.data();
    const W l = B[ldb], an = r[static_cast<std::size_t>(da)], an1 = r[ldb];
    if (p < (W(1) << 31))
        fila3_pequeno(r, B, ldb, l, an, an1, p);
    else
        fila3_shoup(r, B, ldb, l, an, an1, p);
    a[static_cast<std::size_t>(da)] = 0;
    a[ldb] = 0;
    return grado(a, db - 1);
}

// r += (-q_i)·x^i·x1 para cada q_i no nulo, con fila(r + i, q_i).
template <class Fila>
[[gnu::always_inline]] inline void resta_filas(std::vector<W>& r, const std::vector<W>& q, const Fila& fila) {
    for (std::size_t i = 0; i < q.size(); ++i)
        if (q[i] != 0) fila(r.data() + i, q[i]);
}

// x0 - q·x1 (vectores sin ceros por arriba; vacío = 0), recortado.
inline std::vector<W> menos_producto(const std::vector<W>& x0, const std::vector<W>& q,
                                     const std::vector<W>& x1, W p) {
    std::size_t n = x0.size();
    if (!x1.empty() && !q.empty()) n = std::max(n, q.size() + x1.size() - 1);
    std::vector<W> r(n, 0);
    std::copy(x0.begin(), x0.end(), r.begin());
    const W* X1 = x1.data();
    const std::size_t n1 = x1.size();
#if ALCP_NTT_AVX2
    if (filas_avx2(n1, p))  // fase 8: filas en AVX2 (ver resto)
        resta_filas(r, q, [&](W* d, W f) { avx2::axpy(d, X1, n1, p - f, p); });
    else
#endif
    if (n1 != 0)
        resta_filas(r, q, [&](W* d, W f) {
            const W c = p - f;
            axpy(d, X1, n1, c, shoup(c, p), p);
        });
    while (!r.empty() && r.back() == 0) r.pop_back();
    return r;
}

}  // namespace euclides

// ---------------------------------------------------------------------------
// Producto medio y transformadas fijas en Fp64 (fase 6)
// ---------------------------------------------------------------------------
// Piezas en palabras de máquina para la división de Newton, el Reducer y el
// Composer (ver docs/optimizacion/investigacion-fase6.md, tema «newton», y el
// prototipo bench/experimentos/fase6/newton/newton_proto.cpp).  Son la misma
// NTT de fft.hpp (mismas tablas, mismas mariposas): lo que cambia es CUÁNTAS
// transformadas se hacen y de qué tamaño, aprovechando que solo hacen falta
// unos coeficientes concretos del producto (producto medio, resto módulo
// x^N - 1) o que un operando se repite (transformada fija, el «FFTRep» de NTL).
// La aritmética es exacta módulo p, así que los resultados son idénticos.
//
// Generador aleatorio: las tablas se piden con fft::tablas_sin_rng, que nunca
// lo consume (fase 7: tablas de la caché si ya existen; si no, con la raíz
// determinista).
namespace medio {

using W = std::uint64_t;
using Tab = FFTTables<W>;

// Tamaño mínimo (coeficientes) para usar estas rutas: por debajo la NTT no
// gana al escolar con acumulación perezosa (prefer_fft de Fp64 exige 64).
inline constexpr std::size_t kMin = 64;

using W32 = std::uint32_t;

// Fase 16: ¿tienen las tablas t el camino AVX2 de 32 bits (p < 2^30, tamaño
// >= 16 y CPU con AVX2; fft.hpp, «Convolución AVX2»)?  Es la misma condición
// con la que fft::detail::convolve_word lo elige.
inline bool carriles32(const Tab& t) {
#if ALCP_NTT_AVX2
    return t.word.w32.p != 0;
#else
    (void)t;
    return false;
#endif
}

// ¿Tendrán las tablas de F_p (de tamaño >= 16) el camino de 32 bits?  La
// condición de fft::build_tables salvo el tamaño.
inline bool carriles32(W p) { return p < (W(1) << 30) && (p & 1) != 0 && fft::word::avx2_disponible(); }

// Fase 16: tamaño mínimo de la división (inverse_series, divmod_with_inverse y
// Reducer) con el camino de 32 bits, cuyas transformadas son varias veces más
// baratas.  Es solo el suelo: quien decide es prefer_newton, que no elige
// Newton por debajo de 20 coeficientes (ver allí la calibración).  El Composer
// y el half-GCD siguen con kMin: no se han vuelto a calibrar.
#ifdef ALCP_MEDIO_MIN32
inline constexpr std::size_t kMin32 = ALCP_MEDIO_MIN32;  // solo para calibrar (bench/calibra_newton32.cpp)
#else
inline constexpr std::size_t kMin32 = 16;
#endif
inline std::size_t minimo(W p) { return carriles32(p) ? kMin32 : kMin; }

// Fase 16: desde qué tamaño (small = min(grado del divisor, grado del cociente
// + 1)) prefiere Poly::prefer_newton la división de Newton cuando las
// transformadas fijas van por el camino de 32 bits.  «Barata»: la escolar
// acumula en 64 bits (Fp64::acc64_cabe).  Calibración en el Zen 3 de
// referencia en Poly::prefer_newton; tests/test_fase16_ntt32.cpp prueba los
// dos lados de cada valor.
struct UmbralesNewton32 {
    static constexpr std::size_t aislada_barata = 192;    // divmod
    static constexpr std::size_t aislada_cara = 88;       // divmod
    static constexpr std::size_t tabla = 224;             // Reducer, con la tabla de la fase 8 (p <= 2^16)
    static constexpr std::size_t amortizada_barata = 48;  // Reducer
    static constexpr std::size_t amortizada_cara = 20;    // Reducer
};

// Espectro: la transformada directa de un vector de coeficientes, en la
// representación del camino de NTT que corresponda a sus tablas (fase 16).
//   * w: palabras de 64 bits en orden natural y valores en [0, p)
//     (fft::word::transform, como hasta la fase 8);
//   * v: carriles de 32 bits en orden de bits invertido y valores perezosos
//     (fft::word::avx2::dif), si carriles32(tablas).  Solo uno de los dos
//     vectores tiene datos.
// Hasta la fase 8 estas rutas usaban siempre la NTT escalar aunque el producto
// (convolve_word) ya fuera por AVX2: reducir módulo m costaba de 4 a 9 veces
// más que multiplicar (docs/optimizacion/investigacion-fase16.md, punto 1).
// Las tablas, los twiddles y la aritmética módulo p son los mismos.
//
// Invariante del camino de 32 bits: el n^{-1} de la transformada inversa va
// dentro del producto punto a punto (avx2::punto) y no en la inversa
// (avx2::dit), así que todo espectro que llegue a `inversa` debe ser un
// producto de DOS transformadas directas (producto, aplica) o una suma de
// tales productos (hgcdw::fma2).  Todos los usos lo cumplen.
struct Esp {
    std::vector<W> w;
    std::vector<W32> v;
    std::size_t size() const { return v.empty() ? w.size() : v.size(); }
    bool vacio() const { return w.empty() && v.empty(); }
};

// Espectro del vector nulo de tamaño n (el tamaño de t).
inline Esp ceros(const Tab& t, std::size_t n) {
    Esp E;
    if (carriles32(t)) E.v.assign(n, 0);
    else E.w.assign(n, 0);
    return E;
}

// Transformada directa de a: coeficientes en [0, p), ya rellenados con ceros
// hasta el tamaño de t.
inline Esp directa(const Tab& t, std::vector<W> a) {
    Esp E;
#if ALCP_NTT_AVX2
    if (carriles32(t)) {
        E.v.resize(a.size());
        for (std::size_t i = 0; i < a.size(); ++i) E.v[i] = static_cast<W32>(a[i]);
        fft::word::avx2::dif(t.word.w32, E.v.data(), E.v.size());
        return E;
    }
#endif
    fft::word::transform(t, a.data(), a.size(), false);
    E.w = std::move(a);
    return E;
}

// Transformada inversa de a (ver el invariante de Esp): coeficientes en
// [0, p) y en orden natural.
inline std::vector<W> inversa(const Tab& t, Esp&& a, W p) {
#if ALCP_NTT_AVX2
    if (!a.v.empty()) {
        fft::word::avx2::dit(t.word.w32, a.v.data(), a.v.size());
        std::vector<W> r(a.v.size());
        // [0, 4p) -> [0, p), como al final de convolve_word.
        for (std::size_t i = 0; i < r.size(); ++i) r[i] = fft::word::red(fft::word::red(a.v[i], 2 * p), p);
        return r;
    }
#endif
    (void)p;
    fft::word::transform(t, a.w.data(), a.w.size(), true);
    return std::move(a.w);
}

// a[i] <- a[i]·b[i] mod p (producto punto a punto, como convolve_word); a y b
// transformados con las mismas tablas t.
inline void producto(const Tab& t, Esp& a, const Esp& b, W p) {
#if ALCP_NTT_AVX2
    if (!a.v.empty()) {
        fft::word::avx2::punto(t.word.w32, a.v.data(), b.v.data(), a.v.size());
        return;
    }
#endif
    (void)t;
    for (std::size_t i = 0; i < a.w.size(); ++i) a.w[i] = fft::word::mul_mod(a.w[i], b.w[i], p);
}

// Transformada de un operando que se reutiliza.  En el camino de 64 bits
// lleva los cocientes de Shoup de cada valor: el producto punto a punto por
// ella no divide.
// Fase 7: guarda las tablas con las que se transformó; el otro operando hay
// que transformarlo con ESAS tablas (*tab), no con las que haya en la caché
// en ese momento (ver fft::tablas_sin_rng: la raíz puede ser otra).
struct Fija {
    Esp e;
    std::vector<W> ws;    // cocientes de Shoup de e.w (vacío en el camino de 32 bits)
    std::size_t len = 0;  // coeficientes del operando antes de transformar
    std::shared_ptr<const Tab> tab;
    bool vacia() const { return e.vacio(); }
    std::size_t size() const { return e.size(); }  // tamaño de la transformada
};

// Transforma a (ya rellenado con ceros hasta el tamaño de *t) y prepara Shoup.
inline Fija fija(std::shared_ptr<const Tab> t, std::vector<W> a, std::size_t len, W p) {
    Fija F;
    F.e = directa(*t, std::move(a));
    F.ws.resize(F.e.w.size());
    for (std::size_t i = 0; i < F.e.w.size(); ++i) F.ws[i] = fft::word::shoup(F.e.w[i], p);
    F.tab = std::move(t);
    F.len = len;
    return F;
}

// a[i] <- a[i]·F[i] mod p; a transformado con las tablas de F (*F.tab).
inline void aplica(const Fija& F, Esp& a, W p) {
#if ALCP_NTT_AVX2
    if (!a.v.empty()) {
        fft::word::avx2::punto(F.tab->word.w32, a.v.data(), F.e.v.data(), a.v.size());
        return;
    }
#endif
    for (std::size_t i = 0; i < a.w.size(); ++i) a.w[i] = fft::word::mul_shoup(F.e.w[i], F.ws[i], a.w[i], p);
}

// v[0..len) plegado módulo x^N - 1: r[i mod N] += v[i].  Con len <= N es la
// copia rellenada con ceros.
inline std::vector<W> pliega(const W* v, std::size_t len, std::size_t N, W p) {
    std::vector<W> r(N, 0);
    for (std::size_t i = 0; i < len; ++i) {
        if (i < N) { r[i] = v[i]; continue; }
        W s = r[i % N] + v[i];
        s -= p & (0 - static_cast<W>(s >= p));
        r[i % N] = s;
    }
    return r;
}

}  // namespace medio

// ---------------------------------------------------------------------------
// Reducción por tabla de x^(n+i) mod m (fase 8, Fp64 con p < 2^16 y AVX2)
// ---------------------------------------------------------------------------
// Sin NTT para el tamaño (F_101, F_7, ...), el Reducer dividía con Newton y
// dos productos de Kronecker o con la escolar; en factor() con p = 101 y grado
// 100 la reducción costaba 2,4 veces el producto (docs/optimizacion/fase7.md,
// «Perfil de factor»).  Con m fijo de grado n se precalculan las filas
//     T_i = x^(n+i) mod m,   i = 0..n-1,
// y para a de grado <= 2n-1
//     a mod m = (a_0..a_{n-1}) + Σ_i a_{n+i}·T_i,
// un producto matriz-vector: los mismos ~n² productos que la escolar, pero sin
// la dependencia entre pasos de ésta (cada paso necesita el coeficiente
// principal ya reducido), así que se vectoriza entero.  Con p < 2^16 cada
// entrada cabe en 32 bits y cada producto es < 2^32: 8 carriles de 32 bits
// (vpmulld) si la suma de una columna cabe en 32 bits, y 4 de 64 (vpmuludq)
// si no.  Las sumas son exactas y solo se reduce al final: el resto es único,
// así que el resultado es idéntico.  No usa raíces ni el generador.  El
// Composer sin NTT usa la misma suma para combinar sus potencias h^i mod f
// (combina; compose de grado 100 en F_101: 27 → 22 µs).
//
// Medido en Zen 3 con carga (bench del prototipo, F_101): n = 100: 7,1 → 1,4
// µs; n = 32: 1,7 → 0,4; n = 256: 24 → 9; n = 384: 38 → 24; construir la
// tabla cuesta como 1-3 reducciones antiguas (n = 100: 6,5 µs).  Más allá de
// n = 384 la tabla (n² palabras de 32 bits) sale de la caché L2 y la ventaja
// desaparece (n = 1024: 237 frente a 173 µs).  Las rutinas llevan
// target("avx2") y solo se usan si la CPU lo tiene (fft::word::avx2_disponible);
// sin AVX2 (o a -O0, ver ALCP_NTT_AVX2) el Reducer sigue como antes: la
// versión escalar no ganaba (n = 100: 6,9 frente a 7,1 µs).
namespace tabla {

using u32 = std::uint32_t;
using u64 = std::uint64_t;

inline constexpr std::size_t kMin = 8;    // grados de m admitidos
inline constexpr std::size_t kMax = 384;  // (tabla de <= 384·392·4 bytes = 588 KiB)

struct Tabla {
    std::size_t n = 0;    // grado de m = número de filas (Composer: ancho de las filas)
    std::size_t ld = 0;   // separación entre filas: n + 1 redondeado a múltiplo de 8
    bool v32 = false;     // ¿caben las sumas en 32 bits?
    std::vector<u32> buf; // 8 ceros delante y después las filas
    bool vacia() const { return buf.empty(); }
    const u32* fila(std::size_t i) const { return buf.data() + 8 + i * ld; }
};

// ¿Puede usarse la tabla con este cuerpo y este grado?
inline bool aplicable(const Fp64& K, std::size_t n) {
    if (n < kMin || n > kMax || K.modulus64() > 65536) return false;
    return fft::word::avx2_disponible();
}

#if ALCP_NTT_AVX2
#define ALCP_TAB_FN __attribute__((target("avx2")))

// Construye las filas: T_0 = -(m_0..m_{n-1})/lc(m) y T_{i+1} = x·T_i mod m,
// es decir T_{i+1}[j] = T_i[j-1] + c·T_0[j] con c = T_i[n-1].  Con p <= 2^16,
// x = T_i[j-1] + c·T_0[j] <= (p-1) + (p-1)² < 2^32 y se reduce con Barrett de
// 32 bits: mu = floor(2^32/p), q = floor(x·mu/2^32) cumple x/p - 2 < q <= x/p,
// luego r = x - q·p está en [0, 2p) y basta una resta (min_epu32, como vred
// en fft.hpp).  T_i[-1] lo leen las cargas desplazadas: es el cero final de la
// fila anterior (ld > n) o, para T_0, uno de los 8 ceros iniciales.
ALCP_TAB_FN inline void construir(Tabla& t, const std::vector<u32>& r0, u64 p) {
    const std::size_t n = t.n, ld = t.ld;
    u32* T = t.buf.data() + 8;
    std::copy(r0.begin(), r0.end(), T);  // r0 tiene ld entradas (ceros desde n)
    const __m256i P = _mm256_set1_epi32(static_cast<int>(p));
    const __m256i MU = _mm256_set1_epi32(static_cast<int>(static_cast<u32>((u64(1) << 32) / p)));
    const __m256i ALTO = _mm256_set1_epi64x(static_cast<long long>(0xFFFFFFFF00000000ull));
    for (std::size_t i = 1; i < n; ++i) {
        const u32* a = T + (i - 1) * ld;
        u32* b = T + i * ld;
        const __m256i c = _mm256_set1_epi32(static_cast<int>(a[n - 1]));
        for (std::size_t j = 0; j < ld; j += 8) {
            const __m256i x = _mm256_add_epi32(
                _mm256_loadu_si256(reinterpret_cast<const __m256i*>(a + j - 1)),
                _mm256_mullo_epi32(c, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(r0.data() + j))));
            const __m256i qp = _mm256_srli_epi64(_mm256_mul_epu32(x, MU), 32);  // carriles pares
            const __m256i qi = _mm256_and_si256(_mm256_mul_epu32(_mm256_srli_epi64(x, 32), MU), ALTO);
            const __m256i q = _mm256_blend_epi32(qp, qi, 0xAA);
            __m256i r = _mm256_sub_epi32(x, _mm256_mullo_epi32(q, P));
            r = _mm256_min_epu32(r, _mm256_sub_epi32(r, P));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(b + j), r);
        }
        // Las columnas n+1..ld-1 salen nulas (T_i[j-1] = 0 y T_0[j] = 0), pero
        // la n recibe T_i[n-1] y se anula: así las filas siguen con ceros al
        // final.  (Un bucle aquí lo convierte GCC en memset, y la llamada
        // obliga a guardar registros ymm en la pila; ver ALCP_NTT_AVX2.)
        b[n] = 0;
    }
}

// acc[j] += Σ_{i<filas} a[i]·T_i[j], j < ld, con sumas de 32 bits (t.v32).
// Bloques de 32 columnas en 4 registros que recorren todas las filas.
ALCP_TAB_FN inline void acumula32(const Tabla& t, const u64* a, std::size_t filas, u32* acc) {
    const std::size_t ld = t.ld;
    std::size_t j0 = 0;
    for (; j0 + 32 <= ld; j0 += 32) {
        __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0));
        __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0 + 8));
        __m256i s2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0 + 16));
        __m256i s3 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0 + 24));
        const u32* f = t.fila(0) + j0;
        for (std::size_t i = 0; i < filas; ++i, f += ld) {
            const __m256i c = _mm256_set1_epi32(static_cast<int>(a[i]));
            s0 = _mm256_add_epi32(s0, _mm256_mullo_epi32(c, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(f))));
            s1 = _mm256_add_epi32(s1, _mm256_mullo_epi32(c, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(f + 8))));
            s2 = _mm256_add_epi32(s2, _mm256_mullo_epi32(c, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(f + 16))));
            s3 = _mm256_add_epi32(s3, _mm256_mullo_epi32(c, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(f + 24))));
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0), s0);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0 + 8), s1);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0 + 16), s2);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0 + 24), s3);
    }
    for (; j0 < ld; j0 += 8) {
        __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0));
        const u32* f = t.fila(0) + j0;
        for (std::size_t i = 0; i < filas; ++i, f += ld)
            s0 = _mm256_add_epi32(s0, _mm256_mullo_epi32(_mm256_set1_epi32(static_cast<int>(a[i])),
                                                         _mm256_loadu_si256(reinterpret_cast<const __m256i*>(f))));
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0), s0);
    }
}

// 4 entradas de 32 bits ampliadas a 64.
__attribute__((target("avx2"), always_inline)) inline __m256i carga(const u32* q) {
    return _mm256_cvtepu32_epi64(_mm_loadu_si128(reinterpret_cast<const __m128i*>(q)));
}

// Lo mismo con sumas de 64 bits: cada entrada (< 2^16) se amplía a 64 bits y
// se multiplica con vpmuludq (32x32 -> 64).  Bloques de 16 columnas.
ALCP_TAB_FN inline void acumula64(const Tabla& t, const u64* a, std::size_t filas, u64* acc) {
    const std::size_t ld = t.ld;
    std::size_t j0 = 0;
    for (; j0 + 16 <= ld; j0 += 16) {
        __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0));
        __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0 + 4));
        __m256i s2 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0 + 8));
        __m256i s3 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0 + 12));
        const u32* f = t.fila(0) + j0;
        for (std::size_t i = 0; i < filas; ++i, f += ld) {
            const __m256i c = _mm256_set1_epi64x(static_cast<long long>(a[i]));
            s0 = _mm256_add_epi64(s0, _mm256_mul_epu32(c, carga(f)));
            s1 = _mm256_add_epi64(s1, _mm256_mul_epu32(c, carga(f + 4)));
            s2 = _mm256_add_epi64(s2, _mm256_mul_epu32(c, carga(f + 8)));
            s3 = _mm256_add_epi64(s3, _mm256_mul_epu32(c, carga(f + 12)));
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0), s0);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0 + 4), s1);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0 + 8), s2);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0 + 12), s3);
    }
    for (; j0 < ld; j0 += 8) {  // ld es múltiplo de 8
        __m256i s0 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0));
        __m256i s1 = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(acc + j0 + 4));
        const u32* f = t.fila(0) + j0;
        for (std::size_t i = 0; i < filas; ++i, f += ld) {
            const __m256i c = _mm256_set1_epi64x(static_cast<long long>(a[i]));
            s0 = _mm256_add_epi64(s0, _mm256_mul_epu32(c, carga(f)));
            s1 = _mm256_add_epi64(s1, _mm256_mul_epu32(c, carga(f + 4)));
        }
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0), s0);
        _mm256_storeu_si256(reinterpret_cast<__m256i*>(acc + j0 + 4), s1);
    }
}
#undef ALCP_TAB_FN
#endif  // ALCP_NTT_AVX2

// Versiones escalares de construir y de la suma (fase 8, revisión): mismos
// valores exactos que las AVX2.  No se usan para ganar tiempo (no ganaban a la
// reducción antigua) sino para que crea y combina den SIEMPRE el resultado
// correcto aunque no haya AVX2 en la CPU o en esta unidad de compilación
// (ALCP_NTT_AVX2 = 0, p. ej. -O0): si por ODR se mezclan unidades -O0 y -O2,
// o si alguien las llama sin pasar por aplicable(), no devuelven ceros.  Las
// prueba tests/test_fase8_reducer.cpp frente a las vectoriales.
inline void construir_escalar(Tabla& t, const std::vector<u32>& r0, const Fp64& K) {
    const std::size_t n = t.n, ld = t.ld;
    u32* T = t.buf.data() + 8;
    std::copy(r0.begin(), r0.end(), T);
    for (std::size_t i = 1; i < n; ++i) {
        const u32* a = T + (i - 1) * ld;
        u32* b = T + i * ld;
        const u64 c = a[n - 1];
        // T_i[j-1] + c·T_0[j] <= (p-1) + (p-1)² < 2^32 con p <= 2^16.
        for (std::size_t j = 0; j < n; ++j) b[j] = static_cast<u32>(K.reduce64((j ? a[j - 1] : 0) + c * r0[j]));
    }
}

inline std::vector<u64> combina_escalar(const Fp64& K, const Tabla& t, const u64* a0, const u64* c,
                                        std::size_t filas) {
    // filas <= kMax y p <= 2^16: filas·(p-1)² + (p-1) < 2^64.
    const std::size_t n = t.n;
    std::vector<u64> acc(n, 0);
    if (a0) std::copy(a0, a0 + n, acc.begin());
    for (std::size_t i = 0; i < filas; ++i) {
        const u32* f = t.fila(i);
        for (std::size_t j = 0; j < n; ++j) acc[j] += c[i] * f[j];
    }
    for (auto& x : acc) x = K.reduce64(x);
    return acc;
}

// Cabecera de la tabla de m: tamaños, cota de 32 bits y T_0.
inline Tabla prepara(const Fp64& K, const std::vector<u64>& m, std::vector<u32>& r0) {
    Tabla t;
    const u64 p = K.modulus64();
    t.n = m.size() - 1;
    t.ld = (t.n + 8) & ~std::size_t(7);  // >= n + 1
    // Cota de una columna: n filas más el coeficiente de partida, cada uno
    // <= (p-1)²: n·(p-1)² + (p-1) < 2^32 (p = 101: hasta n ≈ 429.000).
    t.v32 = static_cast<u64>(t.n) * (p - 1) * (p - 1) + (p - 1) < (u64(1) << 32);
    t.buf.assign(8 + t.n * t.ld, 0);
    const u64 il = K.inv(m.back());
    r0.assign(t.ld, 0);
    for (std::size_t j = 0; j < t.n; ++j) r0[j] = static_cast<u32>(K.neg(K.mul(m[j], il)));
    return t;
}

// Tabla de m (p <= 2^16, deg m >= 1; aplicable(K, deg m) decide si compensa).
inline Tabla crea_escalar(const Fp64& K, const std::vector<u64>& m) {
    std::vector<u32> r0;
    Tabla t = prepara(K, m, r0);
    construir_escalar(t, r0, K);
    return t;
}
inline Tabla crea(const Fp64& K, const std::vector<u64>& m) {
    std::vector<u32> r0;
    Tabla t = prepara(K, m, r0);
#if ALCP_NTT_AVX2
    if (fft::word::avx2_disponible()) {
        construir(t, r0, K.modulus64());
        return t;
    }
#endif
    construir_escalar(t, r0, K);
    return t;
}

// Σ_{i<filas} c[i]·T_i[j] + a0[j] (a0 puede ser nulo), reducido módulo p, para
// j < t.n.  Las sumas de t.v32 caben en 32 bits; si no, en 64 (n <= kMax
// filas, o k <= n <= kMax potencias en el Composer, con p <= 2^16: < 2^64).
inline std::vector<u64> combina(const Fp64& K, const Tabla& t, const u64* a0, const u64* c, std::size_t filas) {
#if ALCP_NTT_AVX2
    if (fft::word::avx2_disponible()) {
        const std::size_t n = t.n;
        std::vector<u64> r(n);
        if (t.v32) {
            std::vector<u32> acc(t.ld, 0);
            if (a0) for (std::size_t j = 0; j < n; ++j) acc[j] = static_cast<u32>(a0[j]);
            acumula32(t, c, filas, acc.data());
            for (std::size_t j = 0; j < n; ++j) r[j] = K.reduce64(acc[j]);
        } else {
            std::vector<u64> acc(t.ld, 0);
            if (a0) std::copy(a0, a0 + n, acc.begin());
            acumula64(t, c, filas, acc.data());
            for (std::size_t j = 0; j < n; ++j) r[j] = K.reduce64(acc[j]);
        }
        return r;
    }
#endif
    return combina_escalar(K, t, a0, c, filas);
}

// a mod m para a de grado n..2n-1 (a.size() - n <= n filas).  Devuelve los n
// coeficientes del resto (sin recortar).
inline std::vector<u64> reduce(const Fp64& K, const Tabla& t, const std::vector<u64>& a) {
    return combina(K, t, a.data(), a.data() + t.n, a.size() - t.n);
}

// Tabla con filas dadas (las potencias h^i mod f del Composer): k filas de
// ancho n (cada fila con <= n coeficientes < p <= 2^16, k <= n <= kMax).  No
// tiene código vectorial: la suma la hace combina, correcta con o sin AVX2.
inline Tabla de_filas(const Fp64& K, std::size_t n, const std::vector<const std::vector<u64>*>& filas) {
    Tabla t;
    const u64 p = K.modulus64();
    t.n = n;
    t.ld = (n + 8) & ~std::size_t(7);
    t.v32 = static_cast<u64>(filas.size()) * (p - 1) * (p - 1) < (u64(1) << 32);
    t.buf.assign(8 + filas.size() * t.ld, 0);
    for (std::size_t i = 0; i < filas.size(); ++i)
        for (std::size_t j = 0; j < filas[i]->size(); ++j) t.buf[8 + i * t.ld + j] = static_cast<u32>((*filas[i])[j]);
    return t;
}

}  // namespace tabla

// ---------------------------------------------------------------------------
// Matrices 2x2 del half-GCD con la NTT en palabras (fase 7, solo Fp64)
// ---------------------------------------------------------------------------
// Piezas del half-GCD «V3e» (docs/optimizacion/investigacion-fase6.md, tema
// «hgcd»; prototipo bench/experimentos/fase6/hgcd/hgcd_proto.cpp).  Un producto
// de matrices 2x2 (o una matriz por un vector) con la NTT transforma cada
// entrada UNA vez y suma en el dominio transformado: mul_mat pasa de 24
// transformadas a 12 (8 directas + 4 inversas) y aplicar de 12 a 8.  Además,
// si la longitud L del producto se pasa poco de una potencia de 2 (L <= 2^(k-1)
// + 2^(k-1)/16), se usa una convolución CÍCLICA de tamaño 2^(k-1) en lugar de
// 2^k: los pocos coeficientes j >= 2^(k-1) se calculan directamente y se restan
// de los que se envolvieron sobre j - 2^(k-1) («envoltura»).  La aritmética es
// exacta módulo p: el resultado es idéntico al de los productos de siempre.
// Las tablas se piden con fft::tablas_sin_rng (no consume el generador).
namespace hgcdw {

using W = std::uint64_t;
using W128 = unsigned __int128;
using Tab = FFTTables<W>;

// Exponente k de la transformada para productos de longitud <= L (L >= 2),
// con la envoltura: si L - 2^(k-1) <= 2^(k-1)/16, se usa 2^(k-1).  El umbral
// 1/16 es el del prototipo: con él los coeficientes calculados directamente
// cuestan como mucho (2^(k-1)/16)^2/2 productos, poco frente a la NTT ahorrada.
inline unsigned long elige_k(std::size_t L) {
    unsigned long k = fft::ceil_log2(L);
    if (k >= 6) {
        const std::size_t mitad = std::size_t(1) << (k - 1);
        if (L - mitad <= mitad / 16) --k;
    }
    return k;
}

// Transformada directa de c plegado módulo x^n - 1 (t de tamaño n).
inline medio::Esp directa(const Tab& t, const std::vector<W>& c, std::size_t n, W p) {
    if (c.empty()) return medio::ceros(t, n);
    return medio::directa(t, medio::pliega(c.data(), c.size(), n, p));
}

// out = x1·y1 + x2·y2 punto a punto (espectros de las mismas tablas t).
inline void fma2(const Tab& t, medio::Esp& out, const medio::Esp& x1, const medio::Esp& y1, const medio::Esp& x2,
                 const medio::Esp& y2, W p) {
#if ALCP_NTT_AVX2
    if (!x1.v.empty()) {
        // Fase 16 (camino de 32 bits): dos productos de Montgomery con n^{-1}
        // (avx2::punto, cada uno en [0, 2p)) y su suma, en [0, 4p): cabe en
        // 32 bits (p < 2^30) y es el rango que admite avx2::dit.
        const std::size_t n = x1.v.size();
        out.w.clear();
        out.v = x1.v;
        fft::word::avx2::punto(t.word.w32, out.v.data(), y1.v.data(), n);
        std::vector<medio::W32> s = x2.v;
        fft::word::avx2::punto(t.word.w32, s.data(), y2.v.data(), n);
        for (std::size_t i = 0; i < n; ++i) out.v[i] += s[i];
        return;
    }
#endif
    (void)t;
    const std::size_t n = x1.w.size();
    out.v.clear();
    out.w.resize(n);
    if (p < (W(1) << 31)) {
        // La suma cabe en 64 bits (< 2^63): una reducción de Barrett con
        // mu = floor((2^64 - 1)/p) deja el resto en [0, 3p).
        const W mu = ~W(0) / p;
        for (std::size_t i = 0; i < n; ++i) {
            const W s = x1.w[i] * y1.w[i] + x2.w[i] * y2.w[i];
            const W q = static_cast<W>((static_cast<W128>(s) * mu) >> 64);
            W r = s - q * p;
            r -= p & (0 - static_cast<W>(r >= p));
            r -= p & (0 - static_cast<W>(r >= p));
            out.w[i] = r;
        }
    } else {
        // Con p < 2^62 la suma de los dos productos es < 2^125: una sola división.
        for (std::size_t i = 0; i < n; ++i)
            out.w[i] =
                static_cast<W>((static_cast<W128>(x1.w[i]) * y1.w[i] + static_cast<W128>(x2.w[i]) * y2.w[i]) % p);
    }
}

// Coeficiente j de x·y módulo p, calculado directamente.  Reserva del revisor
// de la fase 6: con p cerca de 2^62 cada producto llega a 2^124 y basta sumar
// 16 para desbordar un acumulador de 128 bits (el prototipo no lo tenía en
// cuenta).  Aquí se cuentan los acarreos: el valor exacto de la suma es
// acarreos·2^128 + s, y r128 = 2^128 mod p.  Con p < 2^32 nunca hay acarreos.
inline W coef(const std::vector<W>& x, const std::vector<W>& y, std::size_t j, W p, W r128) {
    if (x.empty() || y.empty() || j > x.size() + y.size() - 2) return 0;
    const std::size_t i0 = j >= y.size() ? j - (y.size() - 1) : 0;
    const std::size_t i1 = std::min(j, x.size() - 1);
    W128 s = 0;
    W acarreos = 0;
    for (std::size_t i = i0; i <= i1; ++i) {
        const W128 t = static_cast<W128>(x[i]) * y[j - i];
        s += t;
        acarreos += static_cast<W>(s < t);
    }
    return static_cast<W>((static_cast<W128>(acarreos % p) * r128 + s % p) % p);
}

// Longitud de x·y (0 si alguno es nulo).
inline std::size_t lprod(const std::vector<W>& x, const std::vector<W>& y) {
    return (x.empty() || y.empty()) ? 0 : x.size() + y.size() - 1;
}

// e es la transformada (tamaño n) de x1·y1 + x2·y2 (fma2).  Devuelve sus
// coeficientes: la transformada inversa y, si el producto tiene más de n
// coeficientes (envoltura; nunca más de 2n), los j >= n se calculan
// directamente y se restan de v[j - n], donde se habían sumado al envolver.
inline std::vector<W> final_(const Tab& t, medio::Esp& e, const std::vector<W>& x1, const std::vector<W>& y1,
                             const std::vector<W>& x2, const std::vector<W>& y2, W p) {
    const std::size_t n = e.size();
    std::vector<W> v = medio::inversa(t, std::move(e), p);
    const std::size_t L = std::max(lprod(x1, y1), lprod(x2, y2));
    if (L <= n) {
        v.resize(L);
        return v;
    }
    const W r64 = static_cast<W>((static_cast<W128>(1) << 64) % p);
    const W r128 = static_cast<W>(static_cast<W128>(r64) * r64 % p);
    v.resize(L, 0);
    for (std::size_t j = n; j < L; ++j) {
        W c = coef(x1, y1, j, p, r128) + coef(x2, y2, j, p, r128);
        c -= p & (0 - static_cast<W>(c >= p));
        v[j] = c;
        W d = v[j - n] + p - c;
        d -= p & (0 - static_cast<W>(d >= p));
        v[j - n] = d;
    }
    return v;
}

}  // namespace hgcdw

namespace detail {

// Tipo del acumulador perezoso de un cuerpo (Field::Acc), o un tipo de relleno
// si el cuerpo no tiene esos ganchos (fase 10: búfer de Reducer::mulmod_fusion).
template <class F>
struct acc_de {
    using type = char;
};
template <LazyAccumulation F>
struct acc_de<F> {
    using type = typename F::Acc;
};

}  // namespace detail

template <class Field>
class Poly {
public:
    using Elem = typename Field::Elem;

    // Below this many coefficients in the smaller operand, schoolbook wins.
    static constexpr std::size_t kKaratsubaCutoff = 32;
    // Karatsuba reparte sus tres subproductos entre hilos solo si ambos
    // operandos tienen al menos tantos coeficientes (coste de crear hilos):
    // 256 si el elemento es un entero GMP (F_p), 1024 si es una palabra de
    // máquina (Fp64: el producto cuesta unos nanosegundos y con 64-512
    // coeficientes crear los hilos cuesta más que el propio producto) y 64 si
    // es un vector (F_q: cada producto de elementos ya cuesta O(n^2)).  Fase 7:
    // FpN2 (dos palabras, producto de ~10 ns) se trata como una palabra.
    static constexpr std::size_t kParKaratsubaMin =
        std::is_same_v<Elem, BigInt> ? 256
                                     : ((std::is_arithmetic_v<Elem> || detail::es_fpn_v<Field>) ? 1024 : 64);
    // Fase 8 (revisión de la fase 7): FqTab (elemento de una palabra con tablas
    // de logaritmos) heredaba el 1024 de Fp64.  Con p impar la suma es un
    // logaritmo de Zech (varias lecturas de tabla) y cada producto de Karatsuba
    // cuesta ~6 veces más que con p = 2 (suma XOR), así que los hilos compensan
    // antes: 512.  Con p = 2 se queda en 1024.  Medido con carga (Zen 3, 4
    // tandas intercaladas, mejor tanda, ms; umbral actual / 512):
    //   F_(3^7): d = 512 0,78 / 0,45 (1,74x); 1024 0,97 / 0,90 (1,08x);
    //            1500 1,63 / 1,21 (1,35x); 2048 y 4096 iguales (±5 %).
    //   F_(7^4): 512 0,81 / 0,50 (1,61x); 1024 1,10x; 1500 1,38x; 2048 y 4096
    //            iguales.
    //   F_256 y F_(2^12), en cambio: 512 0,135 / 0,24 (0,56x); 1024 0,55x.
    // (128 y 256 son peores que 512 en todos; 2048 empeora F_(3^7) y F_(7^4)
    // a 0,45x en 1024-1500 y solo mejora F_256 en 2048, 1,23x, pero lo
    // empeora en 1024, 0,86x.)  Ver bench/calibra_fqtab.cpp.
    static std::size_t par_karatsuba_min(const Field& K) {
        if constexpr (kRepresentaFq64) return K.characteristic() == 2 ? kParKaratsubaMin : 512;
        else {
            (void)K;
            return kParKaratsubaMin;
        }
    }

    // Número máximo de intentos aleatorios de equal_degree_split antes de
    // concluir que la entrada no cumple la precondición (ver equal_degree).
    // Con una entrada válida cada intento separa factores con probabilidad del
    // orden de 1/2 (análisis estándar de Cantor-Zassenhaus), de modo que fallar
    // 256 veces seguidas es prácticamente imposible; con una entrada inválida
    // (p. ej. un irreducible de grado mayor que r) evita un bucle infinito.
    // Mientras no se agota, la secuencia de intentos es idéntica a la original.
    static constexpr int kMaxSplitAttempts = 256;

    // ---- construction ------------------------------------------------------
    explicit Poly(const Field& field) : K_(&field) {}  // zero polynomial
    Poly(const Field& field, std::vector<Elem> coeffs) : K_(&field), c_(std::move(coeffs)) { trim(); }

    // Un cuerpo temporal dejaría el puntero K_ colgando: prohibido.
    explicit Poly(const Field&&) = delete;
    Poly(const Field&&, std::vector<Elem>) = delete;

    static Poly zero(const Field& F) { return Poly(F); }
    static Poly one(const Field& F) { return Poly(F, {F.one()}); }
    static Poly constant(const Field& F, const Elem& v) { return Poly(F, {v}); }
    static Poly variable(const Field& F) { return Poly(F, {F.zero(), F.one()}); }  // x

    // c * x^deg
    static Poly monomial(const Field& F, std::size_t deg, const Elem& coef) {
        std::vector<Elem> v(deg + 1, F.zero());
        v[deg] = coef;
        return Poly(F, std::move(v));
    }
    // Build from a list of integers (handy for F_p[x]); each is coerced.
    static Poly from_ints(const Field& F, const std::vector<BigInt>& ints) {
        std::vector<Elem> v;
        v.reserve(ints.size());
        for (const auto& a : ints) v.push_back(F.from_int(a));
        return Poly(F, std::move(v));
    }
    // Uniformly random polynomial of exact degree d (leading coeff nonzero).
    static Poly random(const Field& F, int d) {
        if (d < 0) return zero(F);
        std::vector<Elem> v(d + 1);
        for (int i = 0; i < d; ++i) v[i] = F.random();
        do { v[d] = F.random(); } while (F.is_zero(v[d]));
        return Poly(F, std::move(v));
    }

    // Las mismas factorías con un cuerpo temporal: prohibidas (puntero colgante).
    static Poly zero(const Field&&) = delete;
    static Poly one(const Field&&) = delete;
    static Poly constant(const Field&&, const Elem&) = delete;
    static Poly variable(const Field&&) = delete;
    static Poly monomial(const Field&&, std::size_t, const Elem&) = delete;
    static Poly from_ints(const Field&&, const std::vector<BigInt>&) = delete;
    static Poly random(const Field&&, int) = delete;

    // ---- basics ------------------------------------------------------------
    const Field& field() const { return *K_; }
    const std::vector<Elem>& coeffs() const { return c_; }
    int degree() const { return static_cast<int>(c_.size()) - 1; }
    bool is_zero() const { return c_.empty(); }
    bool is_one() const { return c_.size() == 1 && K_->is_one(c_[0]); }
    // Coeficiente principal.  El polinomio cero no tiene: lanza
    // std::domain_error (antes era comportamiento indefinido).
    const Elem& lead() const {
        if (c_.empty()) throw std::domain_error("lead: el polinomio cero no tiene coeficiente principal");
        return c_.back();
    }

    // Coeficiente de x^i (el cero del cuerpo si i > grado).
    Elem coeff(std::size_t i) const { return i < c_.size() ? c_[i] : K_->zero(); }

    // Igualdad de polinomios.  Si los cuerpos son distintos (ni el mismo objeto
    // ni same_field) devuelve false en lugar de lanzar: son elementos de anillos
    // distintos y, por tanto, distintos.
    bool operator==(const Poly& o) const {
        if (K_ != o.K_ && !detail::fields_match(*K_, *o.K_)) return false;
        if (c_.size() != o.c_.size()) return false;
        for (std::size_t i = 0; i < c_.size(); ++i)
            if (!K_->eq(c_[i], o.c_[i])) return false;
        return true;
    }
    bool operator!=(const Poly& o) const { return !(*this == o); }

    // ---- additive structure ------------------------------------------------
    // Suma y resta: el resultado se construye una sola vez, coeficiente a
    // coeficiente (sin rellenar primero con ceros y copiar), con las mismas
    // operaciones del cuerpo: add/sub en la parte común; en la parte que solo
    // tiene un operando, su copia (o -o_i = 0 - o_i en la resta).
    Poly operator+(const Poly& o) const {
        require_same_field(o);
        const std::size_t m = std::min(c_.size(), o.c_.size());
        const std::vector<Elem>& larga = c_.size() >= o.c_.size() ? c_ : o.c_;
        std::vector<Elem> r;
        r.reserve(larga.size());
        for (std::size_t i = 0; i < m; ++i) r.push_back(K_->add(c_[i], o.c_[i]));
        r.insert(r.end(), larga.begin() + static_cast<std::ptrdiff_t>(m), larga.end());
        return Poly(*K_, std::move(r));
    }
    Poly operator-() const {
        std::vector<Elem> r(c_.size());
        for (std::size_t i = 0; i < c_.size(); ++i) r[i] = K_->neg(c_[i]);
        return Poly(*K_, std::move(r));
    }
    Poly operator-(const Poly& o) const {
        require_same_field(o);
        const std::size_t m = std::min(c_.size(), o.c_.size());
        std::vector<Elem> r;
        r.reserve(std::max(c_.size(), o.c_.size()));
        for (std::size_t i = 0; i < m; ++i) r.push_back(K_->sub(c_[i], o.c_[i]));
        for (std::size_t i = m; i < c_.size(); ++i) r.push_back(c_[i]);
        for (std::size_t i = m; i < o.c_.size(); ++i) r.push_back(K_->neg(o.c_[i]));
        return Poly(*K_, std::move(r));
    }

    // ---- multiplication ----------------------------------------------------
    Poly operator*(const Poly& o) const { return mul(o, MulAlgo::Auto); }

    Poly mul(const Poly& o, MulAlgo algo) const {
        require_same_field(o);
        if (is_zero() || o.is_zero()) return zero(*K_);
        if (algo == MulAlgo::Auto) {
            if (this == &o && car2(*K_)) return cuadrado_car2();  // fase 9: cuadrado lineal
            const std::optional<MulAlgo> elegido = regla_auto(o);
            if (!elegido) return mul_kronecker_auto(o);
            algo = *elegido;
        }
        return mul_con(algo, o);
    }

    // this·o con el algoritmo algo (no Auto).
    Poly mul_con(MulAlgo algo, const Poly& o) const {
        switch (algo) {
            case MulAlgo::FFT: return mul_fft(o);
            case MulAlgo::Karatsuba: return mul_karatsuba(o);
            case MulAlgo::Kronecker: return mul_kronecker(o);
            case MulAlgo::Schoolbook:
            default: return mul_school(o);
        }
    }

    // Algoritmo de la regla Auto para this·o (ambos no nulos); nullopt es el
    // producto que la regla llama «Kronecker» (mul_kronecker_auto).  Pide las
    // tablas FFT cuando las pediría la regla original (ver fft_como_original).
    std::optional<MulAlgo> regla_auto(const Poly& o) const {
        const std::size_t na = c_.size(), nb = o.c_.size();
        const std::size_t small = std::min(na, nb);
        const bool can_fft = fft::fft_exponent(*K_, na + nb - 1) >= 0;
        const bool use_fft = fft_como_original(na, nb, can_fft);
        // Fase 4 (nivel B): Kronecker sobre Z cuando es más rápido.  Va después
        // de pedir las tablas, así que el consumo del generador no cambia.
        if (prefer_kronecker(*K_, small, can_fft)) return std::nullopt;
        if (use_fft) return MulAlgo::FFT;
        return small >= kKaratsubaCutoff ? MulAlgo::Karatsuba : MulAlgo::Schoolbook;
    }

    // ¿Usa la regla Auto la FFT?  La primera transformada de un cuerpo calcula
    // su raíz base con el RNG.  Para que la secuencia aleatoria (y por tanto
    // factor(), Fq(p, n), etc.) sea idéntica a la original, la raíz se calcula
    // exactamente cuando la regla original (FFT si cabe y L >= 64) habría
    // usado la FFT: no se adelanta (FFT nueva solo si la caché ya tiene
    // tablas, es decir, si la raíz ya existe) ni se omite (se piden las
    // tablas aunque no se usen; así la caché deja de estar vacía y los
    // productos siguientes pueden usar la FFT).
    bool fft_como_original(std::size_t na, std::size_t nb, bool can_fft) const {
        const std::size_t L = na + nb - 1;
        const bool old_fft = can_fft && L >= 64;
        bool use_fft = can_fft && prefer_fft(*K_, std::min(na, nb), std::max(na, nb), L);
        if (use_fft && !old_fft && K_->fft_cache_.empty()) use_fft = false;
        if constexpr (detail::es_fpn_v<Field>) {
            pide_raiz_fpn(na, nb, can_fft, old_fft);
            return false;
        } else if (old_fft && !use_fft) {
            (void)fft::tables(*K_, fft::ceil_log2(L));
        }
        return use_fft;
    }

    // Fase 7: FpN2 nunca prefiere la FFT, pero debe pedir la raíz EXACTAMENTE
    // cuando la pediría Poly<Fp> con el mismo p (mismo generador que Fp): ver
    // pide_raiz_como_fp.
    void pide_raiz_fpn(std::size_t na, std::size_t nb, bool can_fft, bool old_fft) const {
        const std::size_t L = na + nb - 1;
        if (K_->fft_cache_.empty() && pide_raiz_como_fp(*K_, std::min(na, nb), std::max(na, nb), L, can_fft, old_fft))
            (void)fft::tables(*K_, fft::ceil_log2(L));
    }

    // Producto por FFT (MulAlgo::FFT); Karatsuba si el cuerpo no admite el tamaño.
    Poly mul_fft(const Poly& o) const {
        const std::size_t L = c_.size() + o.c_.size() - 1;
        if (fft::fft_exponent(*K_, L) < 0) return mul_karatsuba(o);
        // Fase 7 (revisión de FpN2): convolve de Fp y Fp64 pide siempre las
        // tablas (y la raíz, con el generador), también con longitud 1; el
        // camino genérico de FpN2 no lo hacía con n <= 1.
        if constexpr (detail::es_fpn_v<Field>) (void)fft::tables(*K_, fft::ceil_log2(L));
        return Poly(*K_, fft::convolve(*K_, c_, o.c_));
    }

    // Fase 7: ¿es Field un cuerpo con representación propia de un Fq64 de
    // referencia (FqTab, fq_tab.hpp)?
    static constexpr bool kRepresentaFq64 = requires(const Field& K, const Elem& x) {
        K.reference();
        K.encode(K.decode(x));
    };
    // El producto que la regla Auto llama «Kronecker»: con FqTab, Karatsuba
    // sobre elementos de una palabra (más rápido que pasar por Fq64); en el
    // resto, Kronecker.  Ninguno usa el generador ni la FFT.
    Poly mul_kronecker_auto(const Poly& o) const {
        if constexpr (kRepresentaFq64) return mul_karatsuba(o);
        else return mul_kronecker(o);
    }

    // Producto por sustitución de Kronecker sobre Z con GMP (kronecker.hpp,
    // fase 4, nivel B): los coeficientes se empaquetan en un entero, se
    // multiplica con mpn_mul y se desempaqueta reduciendo módulo p (y módulo g
    // en F_q).  No usa raíces de la unidad ni el generador aleatorio.
    Poly mul_kronecker(const Poly& o) const {
        require_same_field(o);
        if (is_zero() || o.is_zero()) return zero(*K_);
        if constexpr (ks::Extension<Field>)
            return Poly(*K_, ks::mul_extension(*K_, c_.data(), c_.size(), o.c_.data(), o.c_.size()));
        else if constexpr (kRepresentaFq64) {
            // Fase 7: cuerpo con representación propia de un Fq64 de referencia
            // (FqTab, fq_tab.hpp).  Solo con MulAlgo::Kronecker explícito (Auto
            // usa mul_kronecker_auto): se pasa por el Kronecker de Fq64.
            auto aref = [&](const std::vector<Elem>& v) {
                std::vector<typename std::decay_t<decltype(K_->reference())>::Elem> r;
                r.reserve(v.size());
                for (const auto& x : v) r.push_back(K_->decode(x));
                return r;
            };
            const auto A = aref(c_), B = aref(o.c_);
            const auto C = ks::mul_extension(K_->reference(), A.data(), A.size(), B.data(), B.size());
            std::vector<Elem> r;
            r.reserve(C.size());
            for (const auto& x : C) r.push_back(K_->encode(x));
            return Poly(*K_, std::move(r));
        } else
            return Poly(*K_, ks::mul_primo(*K_, c_.data(), c_.size(), o.c_.data(), o.c_.size()));
    }

    // Fase 9: en característica 2 el cuadrado es lineal,
    //     (Σ a_i x^i)² = Σ a_i² x^(2i),
    // porque los términos cruzados aparecen dos veces: n productos de
    // elementos en lugar de un producto de polinomios.  La regla Auto lo usa
    // para a·a (el mismo objeto): las cadenas de cuadrados de pow_mod, de la
    // traza de la EDF y del primer paso de Frobenius.  Estos cuerpos no tienen
    // raíces de la unidad de orden par (q - 1 es impar), así que la regla Auto
    // nunca pide la raíz de la FFT y no hay consumo del generador que conservar.
    static bool car2(const Field& K) { return mpz_cmp_ui(K.characteristic().get_mpz_t(), 2) == 0; }
    Poly cuadrado_car2() const {
        if (is_zero()) return *this;
        std::vector<Elem> r(2 * c_.size() - 1, K_->zero());
        for (std::size_t i = 0; i < c_.size(); ++i) r[2 * i] = K_->mul(c_[i], c_[i]);
        return Poly(*K_, std::move(r));
    }

    // Fase 9: a² (a no nulo) con el doble bucle escolar, por simetría: c_i·c_j y
    // c_j·c_i son el mismo producto, así que se suma una vez c_i² y, para
    // j > i, el doble de c_i·c_j.  La mitad de productos de elementos.
    //   * Fp64 con acumulador de 64 bits: cada acumulador recibe exactamente el
    //     mismo entero que en el bucle general (la misma suma, agrupada), así
    //     que la cota de acc64_cabe sigue valiendo; 2·c_i·c_j < 2^64 porque con
    //     dos o más términos 2·(p-1)² cabe.
    //   * Acumulación perezosa: con d = c_i + c_i (reducido), el acumulador
    //     recibe d·c_j, congruente con c_i·c_j + c_j·c_i, y acc_reduce da el
    //     mismo elemento canónico.
    // En característica 2 los términos cruzados se anulan y no se recorren.
    Poly cuadrado_escolar() const
        requires LazyAccumulation<Field>
    {
        const std::size_t na = c_.size();
        if constexpr (std::is_same_v<Field, Fp64>) {
            if (K_->acc64_cabe(na)) return cuadrado_escolar64();
        }
        std::vector<typename Field::Acc> acc(2 * na - 1);
        for (auto& s : acc) K_->acc_clear(s);
        detail::con_acc_fma(*K_, [&](auto fma) { detail::cuadrado_acc(*K_, fma, acc.data(), c_.data(), na); });
        return Poly(*K_, detail::reduce_acc(*K_, acc.data(), acc.size()));
    }

    // cuadrado_escolar de Fp64 con acumuladores de 64 bits (acc64_cabe(na)).
    [[gnu::always_inline]] Poly cuadrado_escolar64() const {
        const std::size_t na = c_.size();
        std::vector<std::uint64_t> acc(2 * na - 1, 0);
        const bool dos = K_->modulus64() == 2;
        for (std::size_t i = 0; i < na; ++i) {
            const std::uint64_t ci = c_[i];
            if (ci == 0) continue;
            acc[2 * i] += ci * ci;
            if (dos) continue;
            const std::uint64_t d = 2 * ci;
            std::uint64_t* fila = acc.data() + i;
            for (std::size_t j = i + 1; j < na; ++j) fila[j] += d * c_[j];
        }
        return reduce64(acc);
    }

    // Los acumuladores de 64 bits de Fp64, reducidos.
    [[gnu::always_inline]] Poly reduce64(const std::vector<std::uint64_t>& acc) const {
        std::vector<Elem> r(acc.size());
        for (std::size_t k = 0; k < acc.size(); ++k) r[k] = K_->reduce64(acc[k]);
        return Poly(*K_, std::move(r));
    }

    Poly mul_school(const Poly& o) const {
        require_same_field(o);
        if (is_zero() || o.is_zero()) return zero(*K_);
        if constexpr (LazyAccumulation<Field>) {
            // Fase 9: a² por simetría, en una función aparte para que el bucle
            // general de abajo se compile exactamente como antes (con el
            // cuadrado dentro, mul_school.d64 en F_7 y F_101 medía 0,91x).
            if (this == &o) return cuadrado_escolar();
        }
        if constexpr (std::is_same_v<Field, Fp64>) {
            // Fase 6 (p pequeño, p. ej. F_101): el mismo doble bucle con un
            // acumulador de 64 bits.  Cada coeficiente del producto recibe a lo
            // sumo min(na, nb) productos <= (p-1)^2; Fp64::acc64_cabe comprueba
            // que esa suma cabe en una palabra.  Mismo valor exacto que con el
            // acumulador de 128 bits, luego el mismo resultado.
            if (K_->acc64_cabe(std::min(c_.size(), o.c_.size()))) return mul_school64(o);
        }
        if constexpr (LazyAccumulation<Field>)
            return mul_school_perezoso(o);
        else
            return mul_school_generico(o);
    }

    // mul_school de Fp64 con acumuladores de 64 bits.
    [[gnu::always_inline]] Poly mul_school64(const Poly& o) const {
        const std::size_t na = c_.size(), nb = o.c_.size();
        std::vector<std::uint64_t> acc(na + nb - 1, 0);
        for (std::size_t i = 0; i < na; ++i) {
            const std::uint64_t ci = c_[i];
            if (ci == 0) continue;
            std::uint64_t* fila = acc.data() + i;
            for (std::size_t j = 0; j < nb; ++j) fila[j] += ci * o.c_[j];
        }
        return reduce64(acc);
    }

    // Mismo doble bucle, con reducción perezosa: cada coeficiente del producto
    // acumula sus productos c_i·o_j sin reducir y se reduce una sola vez al
    // final (ganchos opcionales del cuerpo, field.hpp).
    [[gnu::always_inline]] Poly mul_school_perezoso(const Poly& o) const
        requires LazyAccumulation<Field>
    {
        const std::size_t L = c_.size() + o.c_.size() - 1;
        std::vector<typename Field::Acc> acc(L);
        for (auto& s : acc) K_->acc_clear(s);
        detail::con_acc_fma(*K_, [&](auto fma) {
            detail::producto_acc(*K_, fma, acc.data(), c_.data(), c_.size(), o.c_.data(), o.c_.size());
        });
        return Poly(*K_, detail::reduce_acc(*K_, acc.data(), L));
    }

    // Cuerpos sin acumulación perezosa: ninguno de la librería.  Aquí no se
    // aprovecha la simetría del cuadrado: no hay cuerpo con que probarlo.
    [[gnu::always_inline]] Poly mul_school_generico(const Poly& o) const {
        std::vector<Elem> r(c_.size() + o.c_.size() - 1, K_->zero());
        for (std::size_t i = 0; i < c_.size(); ++i) {
            if (K_->is_zero(c_[i])) continue;
            for (std::size_t j = 0; j < o.c_.size(); ++j)
                r[i + j] = K_->add(r[i + j], K_->mul(c_[i], o.c_[j]));
        }
        return Poly(*K_, std::move(r));
    }

    // Recursive Karatsuba (port of fp_x_mult_karatsuba / fq_x_mult_karatsuba).
    // Implementación sobre vistas (puntero + longitud) en karatsuba_rec: la
    // recursión y los subproductos son exactamente los del original
    // (aL·bL, aH·bH, (aL+aH)·(bL+bH), con las mismas mitades recortadas), pero
    // sin copiar las mitades a polinomios nuevos (slice) ni desplazar copiando
    // (shift): z1 se corrige en sitio y la recombinación acumula en el vector
    // resultado.
    Poly mul_karatsuba(const Poly& o) const {
        require_same_field(o);
        if (is_zero() || o.is_zero()) return zero(*K_);
        if (c_.size() <= kKaratsubaCutoff || o.c_.size() <= kKaratsubaCutoff)
            return mul_school(o);
        // Profundidad paralela: 2 niveles (hasta 9 ramas) si hay >= 9 hilos,
        // 1 nivel (3 ramas) si hay >= 3, ninguno en otro caso.
        const unsigned T = par::max_threads();
        const int depth = (T >= 9) ? 2 : (T >= 3 ? 1 : 0);
        return Poly(*K_, karatsuba_rec(*K_, c_.data(), c_.size(), o.c_.data(), o.c_.size(), depth));
    }

    // ---- Euclidean division ------------------------------------------------
    // Returns (q, r) with *this = q*o + r and (r == 0 or deg r < deg o).
    // Dividir por el polinomio cero lanza alcp::division_by_zero.
    // Despacho (fase 4): con divisor y cociente grandes (prefer_newton) se usa
    // la división por inversión de Newton (divmod_newton); si no, la división
    // escolar de siempre (divmod_school).  El cociente y el resto son únicos,
    // así que el resultado es idéntico por los dos caminos.
    std::pair<Poly, Poly> divmod(const Poly& o) const {
        require_same_field(o);
        if (o.is_zero()) throw division_by_zero("division by zero polynomial");
        if (degree() < o.degree()) return {zero(*K_), *this};
        if (prefer_newton(*K_, static_cast<std::size_t>(o.degree()),
                          static_cast<std::size_t>(degree() - o.degree()) + 1))
            return divmod_newton(o);
        return divmod_school(o);
    }

    // División escolar (el algoritmo original, port de divmod de cuerpos_finitos.py).
    // Fase 9: si el divisor es mónico no se invierte su coeficiente principal
    // (inv(1) = 1, pero K.inv no es gratis: en FpN2 y Fp es un mpz_invert, en
    // F_q un Euclides extendido de polinomios, y pow_mod, la EDF y la DDF
    // reducen miles de veces módulo polinomios mónicos de grado pequeño).
    std::pair<Poly, Poly> divmod_school(const Poly& o) const {
        require_same_field(o);
        if (o.is_zero()) throw division_by_zero("division by zero polynomial");
        if (degree() < o.degree()) return {zero(*K_), *this};
        return divmod_school_inv(o, K_->is_one(o.lead()) ? K_->one() : K_->inv(o.lead()));
    }

    // La misma división con inv_lead = lc(o)^{-1} ya calculado (Reducer lo
    // guarda para no repetirlo en cada reducción).  Precondiciones: o no nulo,
    // deg(*this) >= deg(o) y mismo cuerpo.
    std::pair<Poly, Poly> divmod_school_inv(const Poly& o, const Elem& inv_lead) const {
        if constexpr (std::is_same_v<Field, Fp64>) {
            // Fase 6 (p pequeño): la misma división con acumuladores de 64 bits.
            // Cada acumulador parte de un coeficiente < p y recibe a lo sumo
            // un producto <= (p-1)^2 por paso, y hay nr - db pasos: en total
            // <= (nr - db + 1)·(p-1)^2 (Fp64::acc64_cabe).  Mismos valores
            // exactos, luego el mismo cociente y el mismo resto.
            if (K_->acc64_cabe(c_.size() - static_cast<std::size_t>(o.degree()) + 1))
                return divmod_school64(o, inv_lead);
        }
        if constexpr (LazyAccumulation<Field>)
            return divmod_school_perezoso(o, inv_lead);
        else
            return divmod_school_generico(o, inv_lead);
    }

    // divmod_school_inv de Fp64 con acumuladores de 64 bits.
    [[gnu::always_inline]] std::pair<Poly, Poly> divmod_school64(const Poly& o, const Elem& inv_lead) const {
        const int db = o.degree();
        const std::size_t nr = c_.size();
        std::vector<std::uint64_t> acc(c_.begin(), c_.end());
        std::vector<Elem> q(degree() - db + 1, 0);
        for (int dr = static_cast<int>(nr) - 1; dr >= db; --dr) {
            const Elem lr = K_->reduce64(acc[dr]);
            if (lr == 0) continue;  // cero que ha aparecido: se salta
            const int pos = dr - db;
            const Elem factor = K_->mul(lr, inv_lead);
            const std::uint64_t nfactor = K_->neg(factor);
            q[pos] = factor;
            std::uint64_t* fila = acc.data() + pos;
            for (int j = 0; j < db; ++j) fila[j] += nfactor * o.c_[j];
        }
        std::vector<Elem> rem(static_cast<std::size_t>(db));
        for (int k = 0; k < db; ++k) rem[k] = K_->reduce64(acc[k]);
        return {Poly(*K_, std::move(q)), Poly(*K_, std::move(rem))};
    }

    // Misma división escolar con reducción perezosa: el resto de trabajo se
    // guarda en acumuladores sin reducir; cada paso resta factor·o (sumando
    // (-factor)·o_j, que es lo mismo módulo p) y solo se reduce el coeficiente
    // principal cuando hace falta leerlo.  El término j = db no se acumula: el
    // algoritmo lo anula exactamente y ese coeficiente ya no se vuelve a leer.
    [[gnu::always_inline]] std::pair<Poly, Poly> divmod_school_perezoso(const Poly& o, const Elem& inv_lead) const
        requires LazyAccumulation<Field>
    {
        const int db = o.degree();
        const std::size_t nr = c_.size();
        std::vector<typename Field::Acc> acc(nr);
        for (std::size_t k = 0; k < nr; ++k) K_->acc_set(acc[k], c_[k]);
        std::vector<Elem> q(degree() - db + 1, K_->zero());
        // (Fase 6: aquí no se usa detail::con_acc_fma.  Con p pequeño ya actúa
        // el acumulador de 64 bits, y la versión con lambda hacía este bucle un
        // 15 % más lento con p = 2^61 - 1.)
        for (int dr = static_cast<int>(nr) - 1; dr >= db; --dr) {
            Elem lr = K_->acc_reduce(acc[dr]);
            if (K_->is_zero(lr)) continue;  // cero que ha aparecido: se salta
            const int pos = dr - db;
            Elem factor = K_->mul(lr, inv_lead);
            const Elem nfactor = K_->neg(factor);
            q[pos] = std::move(factor);
            for (int j = 0; j < db; ++j) K_->acc_fma(acc[pos + j], nfactor, o.c_[j]);
        }
        return {Poly(*K_, std::move(q)), Poly(*K_, detail::reduce_acc(*K_, acc.data(), static_cast<std::size_t>(db)))};
    }

    // Cuerpos sin acumulación perezosa: la división escolar original.
    [[gnu::always_inline]] std::pair<Poly, Poly> divmod_school_generico(const Poly& o, const Elem& inv_lead) const {
        const int db = o.degree();
        std::vector<Elem> r = c_;  // working remainder
        std::vector<Elem> q(degree() - db + 1, K_->zero());
        for (int dr = static_cast<int>(r.size()) - 1; dr >= db; ) {
            // strip any leading zeros that appeared
            while (dr >= db && K_->is_zero(r[dr])) --dr;
            if (dr < db) break;
            int pos = dr - db;
            Elem factor = K_->mul(r[dr], inv_lead);
            q[pos] = factor;
            for (int j = 0; j <= db; ++j)
                r[pos + j] = K_->sub(r[pos + j], K_->mul(factor, o.c_[j]));
            --dr;
        }
        return {Poly(*K_, std::move(q)), Poly(*K_, std::move(r))};
    }

    // División por inversión de Newton (fase 4), con las piezas de la
    // Práctica 3 (algoritmos_rapidos.py): con m = deg f, n = deg g y
    // d = m - n, los coeficientes invertidos cumplen
    //     rev(q) = rev(f) · rev(g)^{-1}   (mod x^{d+1}),
    // donde rev(g)^{-1} es el inverso de una serie de potencias, que se calcula
    // con la iteración de Newton de fp_toep_inf_inv (inverse_series).  Después,
    // r = f - g·q.  Coste O(M(d) + M(n, d)) en lugar de O(n·d).
    std::pair<Poly, Poly> divmod_newton(const Poly& o) const {
        require_same_field(o);
        if (o.is_zero()) throw division_by_zero("division by zero polynomial");
        if (degree() < o.degree()) return {zero(*K_), *this};
        const std::size_t d1 = static_cast<std::size_t>(degree() - o.degree()) + 1;
        return divmod_with_inverse(o, inverse_series(*K_, reversed_head(o, d1), d1));
    }

    // Inverso de la serie de potencias a módulo x^n (a[0] != 0): la iteración
    // de Newton de fp_toep_inf_inv / fq_toep_inf_inv (Práctica 3) con la misma
    // recursión, k = ceil(n/2) y x_n = x_k·(2 - a·x_k) mod x^n.  Solo se usan
    // los n primeros coeficientes de a (los demás no influyen módulo x^n).
    // Los productos internos no adelantan el cálculo de la raíz de la FFT
    // (mul_no_rng), para conservar la secuencia del generador aleatorio.
    static std::vector<Elem> inverse_series(const Field& K, const std::vector<Elem>& a, std::size_t n) {
        if (n == 0) return {};
        if (a.empty() || K.is_zero(a[0]))
            throw division_by_zero("inverse_series: a[0] es cero (serie no invertible)");
        if (n == 1) return {K.inv(a[0])};
        if constexpr (fft::NativeWordField<Field>) {
            // Fase 6: producto medio si la NTT ya está disponible (ver inverse_series_medio).
            if (n >= medio::minimo(K.modulus64()) && ntt_sin_rng(K, n)) return inverse_series_medio(K, a, n);
        }
        const std::size_t k = (n + 1) / 2;
        std::vector<Elem> xk = inverse_series(K, a, k);
        Poly X(K, xk);
        Poly A(K, std::vector<Elem>(a.begin(), a.begin() + static_cast<std::ptrdiff_t>(std::min(n, a.size()))));
        Poly T(K, head(K, A.mul_no_rng(X), n));
        Poly R = constant(K, K.add(K.one(), K.one())) - T;   // 2 - T
        return head(K, R.mul_no_rng(X), n);
    }

    // ¿Puede usarse la NTT en palabras para una convolución de longitud len sin
    // tocar el generador aleatorio?  Fase 7 (Fp64): siempre que el cuerpo
    // admita ese tamaño, con fft::tablas_sin_rng (raíz determinista si la caché
    // está vacía).  En los demás cuerpos, solo si la caché ya tiene tablas (la
    // raíz base ya se sacó del generador).  Es la misma condición que mul_no_rng.
    static bool ntt_sin_rng(const Field& K, std::size_t len) {
        if constexpr (fft::NativeWordField<Field>) return fft::fft_exponent(K, len) >= 0;
        else return !K.fft_cache_.empty() && fft::fft_exponent(K, len) >= 0;
    }

    // Política del generador aleatorio (fase 9): ¿es seguro sustituir productos
    // de la regla Auto (operator*) de hasta Lmax coeficientes por otro cálculo
    // (mul_no_rng, composición, half-GCD...) sin alterar el consumo del
    // generador?  Un producto Auto solo pide la raíz de la FFT (y con ella el
    // generador) si la caché del cuerpo está vacía, el cuerpo admite una FFT de
    // 64 y el producto tiene L >= 64 coeficientes (regla original de mul).
    // Basta con que falle una de las tres para que ni el cálculo original ni su
    // sustituto toquen el generador.  La condición es conservadora (puede dar
    // false en casos en que el original tampoco lo habría tocado) y era la que
    // repetían gcd_ext, distinct_degree y Frobenius::rng_intacto; se reúne aquí
    // para que las rutas nuevas la usen sin volver a deducirla.  Sin cota de
    // longitud (kSinCota) solo cuentan las dos primeras condiciones.
    static constexpr std::size_t kSinCota = static_cast<std::size_t>(-1);
    static bool productos_sin_rng(const Field& K, std::size_t Lmax = kSinCota) {
        return !K.fft_cache_.empty() || fft::fft_exponent(K, 64) < 0 || Lmax < 64;
    }

    // Fase 6 (Fp64 con tablas FFT): el mismo paso de Newton, k = ceil(n/2) y
    // x_n = x_k - x^k·(x_k·e) mod x^n, con e = coeficientes k..n-1 de a·x_k
    // (a·x_k ≡ 1 mod x^k).  (a mod x^n)·x_k tiene n + k - 1 coeficientes; con una
    // convolución CÍCLICA de tamaño N = 2^ceil(log2 n) >= n lo que se solapa cae
    // en los índices < k - 1 y los k..n-1 salen limpios (producto medio).  El
    // segundo producto, x_k·e, tiene n - 1 <= N coeficientes y reutiliza la
    // transformada de x_k.  En total 5 transformadas de tamaño N frente a 6 de
    // 2^ceil(log2(n + k - 1)) (hasta el doble).  El inverso módulo x^n es único:
    // el resultado es idéntico.  Medido en 4000/2000: la inversión, 2,6x.
    static std::vector<Elem> inverse_series_medio(const Field& K, const std::vector<Elem>& a, std::size_t n) {
        using medio::W;
        const std::size_t k = (n + 1) / 2;
        std::vector<Elem> x = inverse_series(K, a, k);  // k coeficientes exactos
        const unsigned long l = fft::ceil_log2(n);
        const std::size_t N = std::size_t(1) << l;
        const auto tp = fft::tablas_sin_rng(K, l);  // no consume el generador
        const auto& t = *tp;
        const W p = K.modulus64();
        std::vector<W> fa(N, 0), fx(N, 0);
        std::copy(a.begin(), a.begin() + static_cast<std::ptrdiff_t>(std::min(n, a.size())), fa.begin());
        std::copy(x.begin(), x.end(), fx.begin());
        medio::Esp FA = medio::directa(t, std::move(fa));
        const medio::Esp FX = medio::directa(t, std::move(fx));
        medio::producto(t, FA, FX, p);
        fa = medio::inversa(t, std::move(FA), p);
        std::vector<W> e(N, 0);
        for (std::size_t i = k; i < n; ++i) e[i - k] = fa[i];
        medio::Esp E = medio::directa(t, std::move(e));
        medio::producto(t, E, FX, p);
        e = medio::inversa(t, std::move(E), p);
        x.resize(n);
        for (std::size_t i = 0; i < n - k; ++i) x[k + i] = K.neg(e[i]);
        return x;
    }

    // Fase 6 (Fp64 con tablas FFT): divmod_with_inverse en palabras.
    //   * Cociente: rev(q) = rev(f)[0..d1)·ginv mod x^d1, producto corto con una
    //     transformada de tamaño 2^ceil(log2(2·d1 - 1)) (igual que antes).
    //   * Resto: r = f - g·q tiene grado < n = deg g, así que basta calcularlo
    //     módulo x^N2 - 1 con N2 = 2^ceil(log2 n) >= n: f, g y q se pliegan a N2
    //     y el producto es una convolución cíclica de la mitad de tamaño que
    //     g·q completo.
    // Cociente y resto son únicos: el resultado es idéntico.
    std::pair<Poly, Poly> divmod_with_inverse_medio(const Poly& o, const std::vector<Elem>& ginv) const {
        using medio::W;
        const Field& K = *K_;
        const W p = K.modulus64();
        const std::size_t m1 = c_.size(), d1 = ginv.size(), n = o.c_.size() - 1;
        const unsigned long l1 = fft::ceil_log2(2 * d1 - 1);
        const std::size_t N1 = std::size_t(1) << l1;
        const auto tp1 = fft::tablas_sin_rng(K, l1);  // no consume el generador
        const auto& t1 = *tp1;
        std::vector<W> b(N1, 0), gb(N1, 0);
        for (std::size_t i = 0; i < d1; ++i) b[i] = c_[m1 - 1 - i];
        std::copy(ginv.begin(), ginv.end(), gb.begin());
        medio::Esp B = medio::directa(t1, std::move(b));
        medio::producto(t1, B, medio::directa(t1, std::move(gb)), p);
        b = medio::inversa(t1, std::move(B), p);
        std::vector<Elem> q(d1);
        for (std::size_t i = 0; i < d1; ++i) q[i] = b[d1 - 1 - i];

        const unsigned long l2 = fft::ceil_log2(n);
        const std::size_t N2 = std::size_t(1) << l2;
        const auto tp2 = fft::tablas_sin_rng(K, l2);
        const auto& t2 = *tp2;
        medio::Esp X = medio::directa(t2, medio::pliega(o.c_.data(), o.c_.size(), N2, p));
        medio::producto(t2, X, medio::directa(t2, medio::pliega(q.data(), q.size(), N2, p)), p);
        const std::vector<W> x = medio::inversa(t2, std::move(X), p);
        std::vector<W> r = medio::pliega(c_.data(), m1, N2, p);
        r.resize(n);
        for (std::size_t i = 0; i < n; ++i) r[i] = K.sub(r[i], x[i]);
        return {Poly(K, std::move(q)), Poly(K, std::move(r))};
    }

    // División de *this entre o dado ginv = rev(o)^{-1} mod x^{d1}, con
    // d1 = deg(*this) - deg(o) + 1 (deg(*this) >= deg(o)): sirve para dividir
    // muchas veces entre el mismo o calculando el inverso una sola vez (lo
    // que hace Reducer).  Precondición: ginv.size() == d1 exactamente.
    std::pair<Poly, Poly> divmod_with_inverse(const Poly& o, const std::vector<Elem>& ginv) const {
        const Field& K = *K_;
        const std::size_t m1 = c_.size(), d1 = ginv.size();
        if constexpr (fft::NativeWordField<Field>) {
            // Fase 6: resto módulo x^N - 1 si la NTT ya está disponible (sin generador).
            const std::size_t n = o.c_.size() - 1;
            const std::size_t mn = medio::minimo(K.modulus64());
            if (d1 >= mn && n >= mn && ntt_sin_rng(K, 2 * d1 - 1) && ntt_sin_rng(K, n))
                return divmod_with_inverse_medio(o, ginv);
        }
        std::vector<Elem> frev;
        frev.reserve(d1);
        for (std::size_t i = 0; i < d1; ++i) frev.push_back(c_[m1 - 1 - i]);
        const Poly F(K, std::move(frev)), G(K, ginv);
        const Poly FG = F.mul_no_rng(G);
        std::vector<Elem> qrev = head(K, FG, d1);
        std::reverse(qrev.begin(), qrev.end());
        Poly q(K, std::move(qrev));
        Poly r = *this - o.mul_no_rng(q);
        return {std::move(q), std::move(r)};
    }
    Poly operator/(const Poly& o) const { return divmod(o).first; }
    Poly operator%(const Poly& o) const { return divmod(o).second; }

    // ---- scalar / shape ----------------------------------------------------
    Poly scalar_mul(const Elem& e) const {
        std::vector<Elem> r(c_.size());
        for (std::size_t i = 0; i < c_.size(); ++i) r[i] = K_->mul(c_[i], e);
        return Poly(*K_, std::move(r));
    }
    Poly monic() const {
        if (is_zero()) return *this;
        if (K_->is_one(c_.back())) return *this;  // fase 9: ya es mónico (sin inversión ni productos por 1)
        return scalar_mul(K_->inv(lead()));
    }
    Poly derivative() const {
        if (c_.size() <= 1) return zero(*K_);
        std::vector<Elem> r(c_.size() - 1);
        for (std::size_t i = 1; i < c_.size(); ++i)
            r[i - 1] = K_->mul(c_[i], K_->from_int(BigInt(static_cast<unsigned long>(i))));
        return Poly(*K_, std::move(r));
    }

    // Plain (non-modular) power.
    Poly pow(const BigInt& k) const {
        if (k < 0) throw std::domain_error("negative power of polynomial");
        Poly result = one(*K_), base = *this;
        BigInt e = k;
        while (e > 0) {
            if (mpz_odd_p(e.get_mpz_t())) result = result * base;
            e >>= 1;
            if (e > 0) base = base * base;
        }
        return result;
    }

    // ---- evaluación y composición ------------------------------------------
    // f(x0) por la regla de Horner.  El polinomio cero vale 0 en todo punto.
    // Precondición (como en el resto de la librería): x0 es un elemento
    // normalizado de este mismo cuerpo.
    Elem evaluate(const Elem& x0) const {
        Elem acc = K_->zero();
        for (std::size_t i = c_.size(); i-- > 0; )
            acc = K_->add(K_->mul(acc, x0), c_[i]);
        return acc;
    }

    // Composición f(g(x)) por Horner con polinomios:
    //   f(g) = (...((c_n·g + c_{n-1})·g + c_{n-2})...)·g + c_0.
    // g debe estar sobre el mismo cuerpo (si no, std::invalid_argument).
    Poly compose(const Poly& g) const {
        require_same_field(g);
        Poly acc = zero(*K_);
        for (std::size_t i = c_.size(); i-- > 0; )
            acc = acc * g + constant(*K_, c_[i]);
        return acc;
    }

    // ¿Es f libre de cuadrados (sin factores irreducibles repetidos)?
    //   * el polinomio cero NO lo es (lo divide el cuadrado de cualquier cosa);
    //   * una constante no nula SÍ (es una unidad);
    //   * si deg f >= 1, f es libre de cuadrados  <=>  gcd(f, f') = 1.  En
    //     particular, si f' = 0 (f = g(x^p) = h^p en un cuerpo finito), f no es
    //     libre de cuadrados: gcd(f, 0) = f mónico tiene grado >= 1.
    bool is_squarefree() const {
        if (is_zero()) return false;
        if (degree() == 0) return true;
        Poly df = derivative();
        if (df.is_zero()) return false;
        return gcd(*this, df).degree() == 0;
    }

    // ---- gcd family --------------------------------------------------------
    // Fase 4 (nivel B): con grados grandes, gcd y gcd_ext usan el algoritmo
    // half-GCD (Thull-Yap), que obtiene la misma sucesión de cocientes que el
    // algoritmo de Euclides clásico en O(M(n) log n) en lugar de O(n^2).  Como
    // los cocientes son los mismos, el mcd y los coeficientes de Bézout son
    // idénticos a los de gcd_classic / gcd_ext_classic (los originales).
    static Poly gcd(Poly a, Poly b) {
        a.require_same_field(b);
        const int umbral = static_cast<int>(umbral_hgcd(a.field(), false));
        if constexpr (fft::NativeWordField<Field>)
            return gcd_hgcd_w(std::move(a), std::move(b), umbral);
        else
            return gcd_hgcd(std::move(a), std::move(b), umbral);
    }

    // Fase 7 (Fp64): half-GCD «V3e» (hgcd_rem_w devuelve los restos, sin el
    // `aplicar` completo de después) si el grado de entrada es >= umbral,
    // mientras sea >= `sigue`, y el Euclides clásico en sitio por debajo.
    // Mismos cocientes.
    static Poly gcd_hgcd_w(Poly a, Poly b, int umbral) {
        if (std::max(a.degree(), b.degree()) < umbral) return gcd_classic(std::move(a), std::move(b));
        const int sigue = static_cast<int>(umbral_sigue_gcd(a.field()));
        while (!b.is_zero()) {
            if (a.degree() < sigue) return gcd_classic(std::move(a), std::move(b));
            if (a.degree() > b.degree()) {
                HgcdRes r = hgcd_rem_w(a, b, false);
                a = std::move(r.A);
                b = std::move(r.B);
                if (b.is_zero()) break;
                if (a.degree() < sigue) return gcd_classic(std::move(a), std::move(b));
            }
            paso_resto(a, b);
        }
        return monico_o_cero(std::move(a));
    }

    // gcd con half-GCD en los demás cuerpos.
    static Poly gcd_hgcd(Poly a, Poly b, int umbral) {
        while (!b.is_zero()) {
            if constexpr (LazyAccumulation<Field>) {
                // Fase 10: por debajo del umbral ya no habrá más half-GCD (los
                // grados solo bajan): el resto, con el Euclides en sitio.
                if (std::max(a.degree(), b.degree()) < umbral) return gcd_classic(std::move(a), std::move(b));
            }
            if (a.degree() > b.degree() && a.degree() >= umbral) {
                const Mat2 R = hgcd(a, b);
                aplicar(R, a, b);
                if (b.is_zero()) break;
            }
            paso_resto(a, b);
        }
        return monico_o_cero(std::move(a));
    }

    // Un paso de Euclides con a % b: (a, b) <- (b, a mod b).
    static void paso_resto(Poly& a, Poly& b) {
        Poly r = a % b;
        a = std::move(b);
        b = std::move(r);
    }

    // a mónico (el cero, tal cual).
    static Poly monico_o_cero(Poly a) { return a.is_zero() ? a : a.monic(); }

    // Algoritmo de Euclides clásico (el original).  En Fp64, desde la fase 5,
    // en sitio sobre palabras (mismos cocientes; ver namespace euclides).
    static Poly gcd_classic(Poly a, Poly b) {
        a.require_same_field(b);
        if constexpr (fft::NativeWordField<Field>) {
            return gcd_classic_w(std::move(a), std::move(b));
        } else if constexpr (LazyAccumulation<Field>) {
            // Fase 10: en sitio y, con divisor pequeño, sin inversión.
            return gcd_classic_perezoso(std::move(a), std::move(b));
        } else {
            while (!b.is_zero()) paso_resto(a, b);
            return monico_o_cero(std::move(a));
        }
    }

    // ---- Euclides en sitio para cuerpos con acumulación perezosa (fase 10) ----
    // El mcd de los cuerpos que no son Fp64 (FpN2, Fp con GMP, F_q, FqTab,
    // FqSwar) hacía cada paso con polinomios: a % b reserva acumuladores,
    // cociente y resto e invierte el coeficiente principal de b (un mpz_invert
    // en FpN2 y Fp, un Euclides extendido de polinomios en F_q).  Aquí los dos
    // restos viven en dos vectores que se intercambian y, con cociente de grado
    // 1 (da = db + 1, el caso típico), cada paso es una pasada con un solo
    // acumulador:
    //   * sin inversión, si db <= sin_inv_max: l²·(a mod b) con l = lc(b),
    //         a[j] <- l²·a[j] + c1·b[j-1] + c0·b[j],
    //     c1 = -l·a_n, c0 = a_n·b_{m-1} - l·a_{n-1} (como euclides::resto_sin_inv
    //     en Fp64): tres productos y una reducción por coeficiente;
    //   * exacto, si no: con inv = lc(b)^{-1}, c1 = -a_n·inv y
    //     c0 = -(a_{n-1} + c1·b_{m-1})·inv, a[j] <- a[j] + c1·b[j-1] + c0·b[j].
    // Los demás cocientes (raros) se hacen con a % b.  Un resto multiplicado
    // por un escalar no nulo tiene el mismo grado, la sucesión de grados es la
    // misma y el .monic() final quita el escalar: el mcd mónico es idéntico.
    // No usa productos de polinomios ni el generador aleatorio.
    //
    // Medido (bench/calibra_mcd_sitio.cpp, Zen 3; mcd de grados n y n - 1,
    // antes / paso exacto en sitio / paso sin inversión):
    //   F_(2^127-1) (FpN2): n = 8 1,14x / 2,6x; 32 1,2x / 2,5x; 128 1,25x /
    //     1,6x; 256 1,2x / 1,26x; 400 1,10x / 1,06x.
    //   255 bits (Fp GMP):  8 1,3x / 1,9x; 32 1,5x / 1,9x; 128 1,55x / 1,6x;
    //     300 1,57x / 1,52x.   F_998244353 (Fp GMP): 16 2,0x / 2,05x; 64 2,5x
    //     / 2,4x; 150 2,3x / 2,15x.
    //   F_((2^61-1)^2):     8 1,3x / 1,7x; 32 1,4x / 1,6x; 150 1,44x / 1,43x.
    //   F_256 (FqTab):      8 2,0x / 2,2x; 32 1,9x / 2,1x; 128 1,1x / 1,2x;
    //     256 0,90x / 0,97x (ahí el bucle de antes es mejor).
    //   F_(3^30) (FqSwar):  8 1,08x / 1,28x; 16 1,07x / 1,12x; 32 1,08x / 1,03x.
    // De ahí los parámetros: hasta qué grado del divisor conviene el paso sin
    // inversión (la mitad del grado en que los dos mcd completos se igualan) y
    // si el paso exacto en sitio gana al bucle de antes (en FqTab no: con el
    // divisor por encima del límite se sigue con a % b).
    struct ParamEuclides {
        std::size_t sin_inv_max;  // grado máximo del divisor para el paso sin inversión
        bool exacto_en_sitio;     // ¿paso exacto en sitio por encima de ese grado?
    };
    static ParamEuclides param_euclides(const Field& K) {
#ifdef ALCP_MCD_SININV_MAX
        (void)K;
        return {ALCP_MCD_SININV_MAX, true};  // solo para calibrar
#else
        if constexpr (detail::es_fpn_v<Field>) {
            (void)K;
            // Fase 11, FpN<3> y FpN<4> (calibra_mcd_sitio.cpp -DSOLO_FPN): con
            // la reducción única de la forma de Montgomery el paso sin
            // inversión aguanta más; se iguala con el exacto en n ≈ 450-500.
            return {detail::palabras_fpn_v<Field> >= 3 ? std::size_t(224) : std::size_t(160), true};
        } else if constexpr (std::is_same_v<Elem, BigInt>) {
            // La inversión (mpz_invert) crece con el tamaño de p más deprisa
            // que el producto extra: 30 bits, se igualan en n ≈ 50; 255, en ≈ 250.
            return {std::max<std::size_t>(8, mpz_sizeinbase(K.characteristic().get_mpz_t(), 2) / 2), true};
        } else if constexpr (requires(std::size_t m) { K.kronecker16(m); }) {
            (void)K;
            return {16, true};  // FqSwar
        } else if constexpr (kRepresentaFq64) {
            (void)K;
            return {64, false};  // FqTab
        } else {
            (void)K;
            return {64, true};  // Fq y Fq64
        }
#endif
    }

    static Poly gcd_classic_perezoso(Poly a, Poly b)
        requires LazyAccumulation<Field>
    {
        const Field& K = a.field();
        const ParamEuclides par = param_euclides(K);
        if (!par.exacto_en_sitio) {
            // Mientras el divisor sea mayor que el límite, el bucle de siempre.
            while (!b.is_zero() && static_cast<std::size_t>(b.degree()) > par.sin_inv_max) paso_resto(a, b);
        }
        if (b.is_zero()) return monico_o_cero(std::move(a));
        std::vector<Elem> A = std::move(a.c_), B = std::move(b.c_);
        int da = static_cast<int>(A.size()) - 1, db = static_cast<int>(B.size()) - 1;
        typename Field::Acc s;
        while (db >= 0) {
            if (da == db + 1 && db >= 1) {
                const std::size_t m = static_cast<std::size_t>(db);
                // Los mismos pasos en sitio que ext_en_sitio (sin cofactores).
                if (m <= par.sin_inv_max)
                    paso_sin_inv(K, A, B, m, s);
                else
                    paso_con_inv(K, A, B, m, s);
                // Nuevo grado del resto (los coeficientes de grado >= db de A ya
                // no se leen: el grado se lleva aparte).
                const int d = grado_desde(K, A, db - 1);
                std::swap(A, B);
                da = db;
                db = d;
            } else {
                paso_resto_vectores(K, A, da, B, db);
            }
        }
        A.resize(static_cast<std::size_t>(da) + 1);
        return Poly(K, std::move(A)).monic();
    }

    // Grado de A mirando desde el índice d hacia abajo (-1 si todo es nulo).
    static int grado_desde(const Field& K, const std::vector<Elem>& A, int d) {
        while (d >= 0 && K.is_zero(A[static_cast<std::size_t>(d)])) --d;
        return d;
    }

    // Otro cociente (o da < db): el paso de siempre, a % b, sobre los vectores
    // A y B de grados da y db (A <- B, B <- A mod B).
    static void paso_resto_vectores(const Field& K, std::vector<Elem>& A, int& da, std::vector<Elem>& B, int& db) {
        const Poly PA(K, std::vector<Elem>(A.begin(), A.begin() + (da + 1)));
        const Poly PB(K, std::vector<Elem>(B.begin(), B.begin() + (db + 1)));
        Poly r = PA % PB;
        A = std::move(B);
        da = db;
        B = std::move(r.c_);
        db = static_cast<int>(B.size()) - 1;
    }

    struct ExtGcd { Poly g, x, y; };  // g = x*a + y*b, g monic
    static ExtGcd gcd_ext(const Poly& a, const Poly& b) {
        a.require_same_field(b);
        const Field& K = a.field();
        const int umbral = static_cast<int>(umbral_hgcd(K, true));
        if (std::max(a.degree(), b.degree()) < umbral) return gcd_ext_classic(a, b);
        // El gcd_ext original multiplica q·x1 y q·y1 con la regla Auto, que puede
        // calcular la raíz de la FFT (consumiendo el generador) a mitad del
        // algoritmo.  Para que la secuencia aleatoria no cambie, el camino rápido
        // solo se usa si esa raíz ya existe o si el cuerpo no admite una FFT de
        // tamaño 64 (entonces el original nunca la pediría).
        if (!productos_sin_rng(K)) return gcd_ext_classic(a, b);
        if constexpr (fft::NativeWordField<Field>)
            return gcd_ext_hgcd_w(a, b);
        else
            return gcd_ext_hgcd(a, b, umbral);
    }

    // Fase 6: en Fp64, el umbral solo decide la entrada.  Después se sigue con
    // hgcd mientras r0 tenga grado >= `cola` y el resto de la sucesión se hace
    // con el Euclides extendido en sitio (antes seguía con `paso` sobre Poly,
    // 2,6x más lento que el clásico en grado 2048).
    // Fase 7: hgcd_rem_w devuelve ya los restos (sin el `aplicar` completo) y M
    // se multiplica con las transformadas reutilizadas; la primera matriz no se
    // multiplica por la identidad.
    // M acumula la matriz de cocientes: (r0, r1) = M·(a, b) en todo momento.
    static ExtGcd gcd_ext_hgcd_w(const Poly& a, const Poly& b) {
        const Field& K = a.field();
        Poly r0 = a, r1 = b;
        Mat2 M = identidad(K);
        const int cola = static_cast<int>(umbral_cola_ext(K));
        bool es_identidad = true;
        while (!r1.is_zero()) {
            if (r0.degree() > r1.degree() && r0.degree() >= cola) {
                HgcdRes R = hgcd_rem_w(r0, r1, true);
                r0 = std::move(R.A);
                r1 = std::move(R.B);
                M = es_identidad ? std::move(R.M) : mul_mat_w(R.M, M);
                es_identidad = false;
                if (r1.is_zero()) break;
            }
            if (r0.degree() < cola) return cola_ext_w(r0, r1, M);
            paso(r0, r1, M);
            es_identidad = false;
        }
        return ext_final(r0, M.m00, M.m01);
    }

    // gcd_ext con half-GCD en los demás cuerpos (M como en gcd_ext_hgcd_w).
    static ExtGcd gcd_ext_hgcd(const Poly& a, const Poly& b, int umbral) {
        const Field& K = a.field();
        Poly r0 = a, r1 = b;
        Mat2 M = identidad(K);
        while (!r1.is_zero()) {
            if (r0.degree() > r1.degree() && r0.degree() >= umbral) {
                const Mat2 R = hgcd(r0, r1);
                aplicar(R, r0, r1);
                M = mul_mat(R, M);
                if (r1.is_zero()) break;
            }
#ifndef ALCP_EXT_ORIGINAL
            // Fase 12: por debajo del umbral ya no habrá más half-GCD; el resto
            // de la sucesión se hace en sitio a partir de M, cuyas filas son los
            // cofactores de r0 y r1.  (productos_sin_rng ya se comprobó en
            // gcd_ext.)
            if constexpr (LazyAccumulation<Field>) {
                const int g0 = r0.degree(), g1 = r1.degree();  // antes de mover los vectores
                if (std::max(g0, g1) < umbral && param_euclides(K).exacto_en_sitio)
                    return ext_en_sitio(K, std::move(r0.c_), g0, std::move(r1.c_), g1, std::move(M.m00.c_),
                                        std::move(M.m10.c_), std::move(M.m01.c_), std::move(M.m11.c_));
            }
#endif
            paso(r0, r1, M);
        }
        return ext_final(r0, M.m00, M.m01);
    }

    // (mcd mónico, x, y) a partir del último resto r0 y de la primera fila
    // (x, y) de la matriz de cocientes.
    static ExtGcd ext_final(const Poly& r0, const Poly& x, const Poly& y) {
        const Field& K = r0.field();
        if (r0.is_zero()) return {zero(K), zero(K), zero(K)};
        Elem inv = K.inv(r0.lead());
        return {r0.scalar_mul(inv), x.scalar_mul(inv), y.scalar_mul(inv)};
    }

    // ---- Euclides extendido en sitio, cuerpos perezosos (fase 12) -----------
    // El Euclides extendido de los cuerpos que no son Fp64 seguía con
    // polinomios: en cada paso un divmod, dos productos q·x1 y q·y1 y dos
    // restas, cada uno con su reserva y su reducción por coeficiente (unas 3
    // veces más lento que el mcd en sitio de la fase 10).  Aquí los restos y los
    // cofactores viven en vectores que se van rotando y, con cociente de grado
    // 1 (lo normal), cada coeficiente nuevo es UNA suma perezosa:
    //     exacto:        r[j] = r0[j] - q0·r1[j] - q1·r1[j-1]
    //     sin inversión: r[j] = l²·r0[j] - (l²q0)·r1[j] - (l²q1)·r1[j-1]
    // y lo mismo para x e y con los mismos q0 y q1.  En el paso sin inversión
    // (l = coeficiente principal del divisor) resto y cofactores quedan
    // multiplicados por el mismo escalar l², y esa escala se arrastra igual en
    // los tres: al dividir al final por el coeficiente principal del último
    // resto salen el mismo mcd mónico y los mismos x e y que con el algoritmo
    // original.  Con otro cociente (o si el paso es largo y el cuerpo no gana
    // con el paso exacto en sitio, ParamEuclides) el paso se hace con
    // polinomios, como antes.
    //
    // Parte de (R0, R1) con cofactores (X0, Y0) y (X1, Y1): la identidad para el
    // Euclides clásico, o la matriz acumulada por el half-GCD para su cola.
    // Precondición: productos_sin_rng para todos los productos del original
    // (este código no hace los productos q·x1 de la regla Auto).
    // Tamaño del paso (grado del divisor más coeficientes de los dos
    // cofactores que se actualizan) hasta el que conviene el paso sin
    // inversión.  A diferencia del mcd, aquí el trabajo de un paso no baja con
    // el grado del divisor: lo que pierde el resto lo ganan los cofactores, y el
    // total va de n a 2n.  El paso sin inversión cuesta un producto más por
    // coeficiente y ahorra una inversión, así que gana mientras el paso sea
    // corto.  Medido con bench/calibra_ext_sitio.cpp (solo paso exacto frente a
    // solo paso sin inversión, grado n en que se igualan; el límite es ~1,5·n):
    //   FpN2 n ≈ 220; FpN<3> ≈ 150; FpN<4> ≈ 96; Fp (GMP) de 30 bits ≈ 24, de
    //   255 ≈ 96, de 521 ≈ 80; Fq64 ≈ 48; FqSwar ≈ 8; FqTab ≈ 300 (en FqTab el
    //   paso exacto en sitio no gana al de polinomios: ParamEuclides).
    static std::size_t sin_inv_ext_max(const Field& K) {
#ifdef ALCP_EXT_SININV_MAX
        (void)K;
        return ALCP_EXT_SININV_MAX;  // solo para calibrar
#else
        if constexpr (detail::es_fpn_v<Field>) {
            (void)K;
            return detail::palabras_fpn_v<Field> == 2 ? 320 : (detail::palabras_fpn_v<Field> == 3 ? 224 : 144);
        } else if constexpr (std::is_same_v<Elem, BigInt>) {
            const std::size_t bits = mpz_sizeinbase(K.characteristic().get_mpz_t(), 2);
            return std::clamp<std::size_t>(bits / 2 + 16, 24, 144);
        } else if constexpr (requires(std::size_t m) { K.kronecker16(m); }) {
            (void)K;
            return 12;  // FqSwar
        } else if constexpr (kRepresentaFq64) {
            (void)K;
            return 448;  // FqTab
        } else {
            (void)K;
            return 72;  // Fq y Fq64
        }
#endif
    }
    // ¿Usa gcd_ext_classic el camino en sitio para estos tamaños?  Siempre que
    // el cuerpo gane con el paso exacto en sitio; si no (FqTab), solo cuando
    // todos los pasos caben en el límite del paso sin inversión (el tamaño del
    // paso no pasa de la suma de los tamaños de a y b).
    static bool ext_en_sitio_conviene(const Field& K, std::size_t na, std::size_t nb) {
        return param_euclides(K).exacto_en_sitio || na + nb <= sin_inv_ext_max(K);
    }
    // Coeficientes de un paso exacto en sitio: R0 <- e·R0 + (c0 + c1·x)·R1, con
    // e = l2 en el paso sin inversión (sin) y e = 1 en el paso con ella.
    struct PasoEnSitio {
        Elem l2{}, c0{}, c1{};
        bool sin = false;
    };

    static ExtGcd ext_en_sitio(const Field& K, std::vector<Elem> R0, int d0, std::vector<Elem> R1, int d1,
                               std::vector<Elem> X0, std::vector<Elem> X1, std::vector<Elem> Y0, std::vector<Elem> Y1)
        requires LazyAccumulation<Field>
    {
        const ParamEuclides par = param_euclides(K);
        const std::size_t sin_inv = sin_inv_ext_max(K);
        typename Field::Acc s;
        std::vector<Elem> T;  // vector de trabajo: su memoria rota con la de los cofactores
        while (d1 >= 0) {
            const std::size_t m = static_cast<std::size_t>(d1);
            const bool sin = m >= 1 && m + X1.size() + Y1.size() <= sin_inv;
            if (d0 == d1 + 1 && (par.exacto_en_sitio || sin)) {
                const PasoEnSitio P = sin ? paso_sin_inv(K, R0, R1, m, s) : paso_con_inv(K, R0, R1, m, s);
                // Nuevo grado del resto (los coeficientes de grado >= d1 de R0
                // ya no se leen: el grado se lleva aparte).
                const int d = grado_desde(K, R0, d1 - 1);
                if (d >= 0) {
                    cofactor_en_sitio(K, X0, X1, T, s, P);
                    cofactor_en_sitio(K, Y0, Y1, T, s, P);
                } else {
                    // Último paso: los cofactores del resto nulo no se usan (el
                    // original los calcula y los descarta); basta con rotar.
                    X0.swap(X1);
                    Y0.swap(Y1);
                }
                std::swap(R0, R1);
                d0 = d1;
                d1 = d;
            } else {
                paso_polinomios(K, R0, d0, R1, d1, X0, X1, Y0, Y1);
            }
        }
        return ext_final_vec(K, std::move(R0), d0, std::move(X0), std::move(Y0));
    }

    // Paso sin inversión (m >= 1): R0 <- l2·R0 + (c0 + c1·x)·R1 en los grados < m.
    static PasoEnSitio paso_sin_inv(const Field& K, std::vector<Elem>& R0, const std::vector<Elem>& R1,
                                    std::size_t m, typename Field::Acc& s)
        requires LazyAccumulation<Field>
    {
        PasoEnSitio P;
        P.sin = true;
        P.l2 = K.mul(R1[m], R1[m]);
        P.c1 = K.neg(K.mul(R1[m], R0[m + 1]));
        P.c0 = K.sub(K.mul(R0[m + 1], R1[m - 1]), K.mul(R1[m], R0[m]));
        detail::con_acc_fma(K, [&](auto fma) {
            for (std::size_t j = m; j-- > 0;) {
                K.acc_clear(s);
                fma(s, P.l2, R0[j]);
                if (j > 0) fma(s, P.c1, R1[j - 1]);
                fma(s, P.c0, R1[j]);
                R0[j] = K.acc_reduce(s);
            }
        });
        return P;
    }

    // Paso exacto con inversión: R0 <- R0 + (c0 + c1·x)·R1 en los grados < m.
    // Con m = 0 el divisor es una constante y el resto es nulo: nada que hacer.
    static PasoEnSitio paso_con_inv(const Field& K, std::vector<Elem>& R0, const std::vector<Elem>& R1,
                                    std::size_t m, typename Field::Acc& s)
        requires LazyAccumulation<Field>
    {
        PasoEnSitio P;
        if (m == 0) return P;
        const Elem inv = K.inv(R1[m]);
        P.c1 = K.neg(K.mul(R0[m + 1], inv));
        P.c0 = K.neg(K.mul(K.add(R0[m], K.mul(P.c1, R1[m - 1])), inv));
        detail::con_acc_fma(K, [&](auto fma) {
            for (std::size_t j = m; j-- > 0;) {
                K.acc_set(s, R0[j]);
                if (j > 0) fma(s, P.c1, R1[j - 1]);
                fma(s, P.c0, R1[j]);
                R0[j] = K.acc_reduce(s);
            }
        });
        return P;
    }

    // (x0, x1) <- (x1, e·x0 + c0·x1 + c1·x·x1), con e = l2 en el paso sin
    // inversión y e = 1 en el otro.  T es el vector de trabajo: se queda con la
    // memoria del x0 antiguo.
    static void cofactor_en_sitio(const Field& K, std::vector<Elem>& x0, std::vector<Elem>& x1,
                                  std::vector<Elem>& T, typename Field::Acc& s, const PasoEnSitio& P)
        requires LazyAccumulation<Field>
    {
        const std::size_t n0 = x0.size(), n1 = x1.size();
        const std::size_t n = std::max(n0, n1 == 0 ? std::size_t(0) : n1 + 1);
        T.resize(n);
        detail::con_acc_fma(K, [&](auto fma) {
            for (std::size_t j = 0; j < n; ++j) T[j] = termino_cofactor(K, fma, s, P, x0, x1, j);
        });
        while (!T.empty() && K.is_zero(T.back())) T.pop_back();
        x0.swap(x1);
        x1.swap(T);
    }

    // Coeficiente j de e·x0 + c0·x1 + c1·x·x1 (ver cofactor_en_sitio).
    template <class Fma>
    [[gnu::always_inline]] static Elem termino_cofactor(const Field& K, const Fma& fma, typename Field::Acc& s,
                                                        const PasoEnSitio& P, const std::vector<Elem>& x0,
                                                        const std::vector<Elem>& x1, std::size_t j) {
        const std::size_t n0 = x0.size(), n1 = x1.size();
        if (!P.sin && j < n0) {
            K.acc_set(s, x0[j]);
        } else {
            K.acc_clear(s);
            if (j < n0) fma(s, P.l2, x0[j]);
        }
        if (j < n1) fma(s, P.c0, x1[j]);
        if (j >= 1 && j - 1 < n1) fma(s, P.c1, x1[j - 1]);
        return K.acc_reduce(s);
    }

    // Otro cociente (o d0 < d1, o un cuerpo sin paso exacto en sitio): el paso
    // de siempre, con polinomios.
    static void paso_polinomios(const Field& K, std::vector<Elem>& R0, int& d0, std::vector<Elem>& R1, int& d1,
                                std::vector<Elem>& X0, std::vector<Elem>& X1, std::vector<Elem>& Y0,
                                std::vector<Elem>& Y1) {
        const Poly PA(K, std::vector<Elem>(R0.begin(), R0.begin() + (d0 + 1)));
        const Poly PB(K, std::vector<Elem>(R1.begin(), R1.begin() + (d1 + 1)));
        auto [q, r] = PA.divmod(PB);
        R0 = std::move(R1);
        d0 = d1;
        R1 = std::move(r.c_);
        d1 = static_cast<int>(R1.size()) - 1;
        for (auto [x0, x1] : {std::pair{&X0, &X1}, std::pair{&Y0, &Y1}}) {
            Poly t = Poly(K, std::move(*x0)) - q * Poly(K, *x1);
            *x0 = std::move(*x1);
            *x1 = std::move(t.c_);
        }
    }

    // Algoritmo de Euclides extendido clásico (el original).  En Fp64, desde
    // la fase 5, en sitio sobre palabras (mismos cocientes y cofactores).
    // Fase 12: en los demás cuerpos con acumulación perezosa, en sitio
    // (ext_en_sitio) siempre que ningún producto q·x1 del original pueda pedir
    // la raíz de la FFT; si no (cuerpo con FFT, caché vacía y grado >= 63), el
    // bucle original de abajo, para no alterar el consumo del generador.
    static ExtGcd gcd_ext_classic(const Poly& a, const Poly& b) {
        a.require_same_field(b);
        if constexpr (fft::NativeWordField<Field>) return gcd_ext_classic_w(a, b);
        const Field& K = a.field();
#ifndef ALCP_EXT_ORIGINAL  // -DALCP_EXT_ORIGINAL: solo el bucle original (calibración y tests)
        if constexpr (LazyAccumulation<Field>) {
            if (ext_en_sitio_conviene(K, a.c_.size(), b.c_.size()) &&
                productos_sin_rng(K, std::max(a.c_.size(), b.c_.size()) + 1))
                return ext_en_sitio(K, a.c_, a.degree(), b.c_, b.degree(), {K.one()}, {}, {}, {K.one()});
        }
#endif
        return gcd_ext_original(a, b);
    }
    // El bucle original, con polinomios.  Público como referencia para los tests.
    static ExtGcd gcd_ext_original(const Poly& a, const Poly& b) {
        a.require_same_field(b);
        const Field& K = a.field();
        Poly x0 = one(K), x1 = zero(K), y0 = zero(K), y1 = one(K), r0 = a, r1 = b;
        while (!r1.is_zero()) {
            auto [q, r] = r0.divmod(r1);
            r0 = std::move(r1); r1 = std::move(r);
            Poly tx = x0 - q * x1; x0 = std::move(x1); x1 = std::move(tx);
            Poly ty = y0 - q * y1; y0 = std::move(y1); y1 = std::move(ty);
        }
        if (r0.is_zero()) return {zero(K), zero(K), zero(K)};
        Elem inv = K.inv(r0.lead());
        return {r0.scalar_mul(inv), x0.scalar_mul(inv), y0.scalar_mul(inv)};
    }

    // ---- Euclides en sitio en Fp64 (fase 5) ---------------------------------
    // Un paso a <- a mod b.  Con cociente y divisor grandes (prefer_newton, el
    // mismo criterio que divmod) se usa la división de Newton de siempre; si
    // no, la escolar en sitio.  Cociente y resto son únicos: mismo resultado.
    static int paso_w(const Field& K, std::vector<euclides::W>& A, int da, const std::vector<euclides::W>& B,
                      int db, std::vector<euclides::W>* q) {
        const euclides::W p = K.modulus64();
        if (da >= db && prefer_newton(K, static_cast<std::size_t>(db), static_cast<std::size_t>(da - db) + 1)) {
            const Poly PA(K, std::vector<Elem>(A.begin(), A.begin() + da + 1));
            const Poly PB(K, std::vector<Elem>(B.begin(), B.begin() + db + 1));
            auto [pq, pr] = PA.divmod_newton(PB);
            std::fill(A.begin(), A.begin() + da + 1, 0);
            std::copy(pr.c_.begin(), pr.c_.end(), A.begin());
            if (q) {
                q->assign(static_cast<std::size_t>(da - db + 1), 0);
                std::copy(pq.c_.begin(), pq.c_.end(), q->begin());
            }
            return pr.degree();
        }
        return euclides::resto(A, da, B, db, K.inv(B[static_cast<std::size_t>(db)]), p, q);
    }

    static Poly gcd_classic_w(Poly a, Poly b) {
        const Field& K = a.field();
        if (b.is_zero()) return a.is_zero() ? a : a.monic();
        std::vector<euclides::W> A(a.c_.begin(), a.c_.end()), B(b.c_.begin(), b.c_.end());
        int da = a.degree(), db = b.degree();
        // Fase 9: con cociente de grado 1 y divisor de grado moderado, el paso
        // sin inversión (euclides::resto_sin_inv): el resto sale multiplicado
        // por un escalar, que el .monic() final elimina.
        const euclides::W p = K.modulus64();
        const int sin_inv = static_cast<int>(std::min<std::size_t>(euclides::sin_inv_max(p), 1u << 30));
        while (db >= 0) {
            const int dr = (da == db + 1 && db >= 1 && db <= sin_inv) ? euclides::resto_sin_inv(A, da, B, db, p)
                                                                       : paso_w(K, A, da, B, db, nullptr);
            std::swap(A, B);
            da = db;
            db = dr;
        }
        A.resize(static_cast<std::size_t>(da) + 1);
        return Poly(K, std::move(A)).monic();
    }

    static ExtGcd gcd_ext_classic_w(const Poly& a, const Poly& b) {
        using euclides::W;
        const Field& K = a.field();
        const W p = K.modulus64();
        std::vector<W> R0(a.c_.begin(), a.c_.end()), R1(b.c_.begin(), b.c_.end());
        int d0 = a.degree(), d1 = b.degree();
        std::vector<W> X0{1}, X1, Y0, Y1{1}, Q;
        while (d1 >= 0) {
            const int dr = paso_w(K, R0, d0, R1, d1, &Q);
            std::swap(R0, R1);
            d0 = d1;
            d1 = dr;
            while (!Q.empty() && Q.back() == 0) Q.pop_back();  // (el principal nunca es 0)
            pide_tablas_como_original(K, Q, X1);
            pide_tablas_como_original(K, Q, Y1);
            cofactor_w(K, Q, X0, X1, p);
            cofactor_w(K, Q, Y0, Y1, p);
        }
        return ext_final_vec(K, std::move(R0), d0, std::move(X0), std::move(Y0));
    }

    // El original calcula q·x1 y q·y1 con la regla Auto, que pide las tablas
    // FFT (y, la primera vez, la raíz con el generador aleatorio) si el
    // producto cabe en la FFT y tiene >= 64 coeficientes.  Se reproduce esa
    // llamada para que el consumo del generador sea idéntico.
    static void pide_tablas_como_original(const Field& K, const std::vector<euclides::W>& Q,
                                          const std::vector<euclides::W>& x1) {
        if (Q.empty() || x1.empty() || !K.fft_cache_.empty()) return;
        const std::size_t L = Q.size() + x1.size() - 1;
        if (L >= 64 && fft::fft_exponent(K, L) >= 0) (void)fft::tables(K, fft::ceil_log2(L));
    }

    // (x0, x1) <- (x1, x0 - q·x1) en palabras.
    static void cofactor_w(const Field& K, const std::vector<euclides::W>& Q, std::vector<euclides::W>& x0,
                           std::vector<euclides::W>& x1, euclides::W p) {
        using euclides::W;
        std::vector<W> t;
        if (Q.size() <= 64 || x1.empty()) {
            t = euclides::menos_producto(x0, Q, x1, p);
        } else {  // cociente grande (raro): producto rápido sin generador
            const Poly PQ(K, std::vector<Elem>(Q.begin(), Q.end()));
            const Poly PX(K, std::vector<Elem>(x1.begin(), x1.end()));
            const Poly PT = Poly(K, std::vector<Elem>(x0.begin(), x0.end())) - PQ.mul_no_rng(PX);
            t.assign(PT.c_.begin(), PT.c_.end());
        }
        x0 = std::move(x1);
        x1 = std::move(t);
    }

    // (mcd mónico, x, y) a partir del último resto R0 (de grado d0; -1 si es
    // nulo) y de sus cofactores X0 e Y0, como vectores.  (En Fp64, W es Elem.)
    static ExtGcd ext_final_vec(const Field& K, std::vector<Elem> R0, int d0, std::vector<Elem> X0,
                                std::vector<Elem> Y0) {
        if (d0 < 0) return {zero(K), zero(K), zero(K)};
        R0.resize(static_cast<std::size_t>(d0) + 1);
        const Elem inv = K.inv(R0.back());
        return {Poly(K, std::move(R0)).scalar_mul(inv), Poly(K, std::move(X0)).scalar_mul(inv),
                Poly(K, std::move(Y0)).scalar_mul(inv)};
    }

    // a^{-1} mod m  (requires gcd(a, m) = 1).
    static Poly inv_mod(const Poly& a, const Poly& m) {
        auto e = gcd_ext(a, m);  // comprueba el cuerpo común
        if (e.g.degree() != 0 || !a.field().is_one(e.g.c_[0]))
            throw std::domain_error("polynomial not invertible modulo m");
        return e.x % m;
    }

    // a^k mod m.
    // Fase 4: las reducciones módulo m de los productos (grado <= 2·deg m - 2)
    // usan un Reducer, que precalcula UNA vez el inverso de rev(m) si conviene
    // la división de Newton; si no, es el % de siempre.  Los productos y la
    // cadena de cuadrados no cambian.
    static Poly pow_mod(Poly a, BigInt k, const Poly& m) {
        a.require_same_field(m);
        if (m.is_zero()) throw division_by_zero("division by zero polynomial");
        return pow_mod(std::move(a), std::move(k), Reducer(m));
    }

    // Reducción repetida módulo un m fijo (ver pow_mod).  La primera vez que
    // prefer_newton lo aconseja (con el inverso amortizado), calcula y guarda
    // rev(m)^{-1} mod x^{deg m}; desde entonces reduce(a) divide con ese
    // inverso (a de grado <= 2·deg m - 1, el caso de los productos de
    // pow_mod).  El cálculo es perezoso: solo se hace si alguna reducción lo
    // necesita.  (Hasta la fase 6 la decisión dependía de que el cuerpo ya tuviera
    // tablas FFT; desde la fase 7, Fp64 usa la NTT también en frío con
    // fft::tablas_sin_rng.)
    class Reducer {
    public:
        explicit Reducer(const Poly& m) : m_(m) {
            // Fase 9: el inverso del coeficiente principal se calcula una vez
            // (y ninguna si m es mónico), no en cada reducción escolar.
            if (!m_.is_zero()) {
                const Field& K = m_.field();
                inv_lead_ = K.is_one(m_.lead()) ? K.one() : K.inv(m_.lead());
            }
            if constexpr (std::is_same_v<Field, Fp64>) {
                // Fase 8: el estado de la tabla se crea ya (vacío) para que las
                // copias del Reducer (Composer, Frobenius) compartan la cuenta
                // de llamadas y la tabla.
                if (m_.degree() > 0 && tabla::aplicable(m_.field(), static_cast<std::size_t>(m_.degree())))
                    tab_ = std::make_shared<EstadoTabla>();
            }
            // Fase 10: ¿producto modular fusionado para este módulo? (ver mulmod).
            // No si el módulo tiene tabla de reducción vectorizada (fase 8).
            if (m_.degree() >= 1) {
                const Field& K = m_.field();
                monico_ = K.is_one(m_.lead());
                car2_ = car2(K);
                fusion_ = !tab_ && mulmod_fusionable(K, static_cast<std::size_t>(m_.degree()));
            }
        }
        const Poly& modulus() const { return m_; }

        // a·b mod m (fase 10).  Con módulos pequeños, casi todo el coste de
        // reduce(a * b) no es aritmética: el producto reserva sus acumuladores
        // y su resultado, lo reduce coeficiente a coeficiente, y la división
        // vuelve a reservar acumuladores, cociente y resto (cinco o seis
        // reservas y dos reducciones por coeficiente).  mulmod_fusion hace el
        // producto escolar y la división escolar sobre los MISMOS acumuladores
        // perezosos, en un búfer que el Reducer reutiliza, y reduce cada
        // coeficiente una sola vez.  Medido (bench/calibra_mulmod.cpp, Zen 3):
        // con deg m <= 8, 1,9-4,5x (1,3-1,8x en FqSwar); con deg m = 16,
        // 1,2-2,1x; con deg m = 32, 1,1-2,2x donde se usa (la regla por cuerpo
        // está en Poly::mulmod_fusionable).
        // El resto de a·b entre m es único: resultado idéntico.
        //
        // Generador aleatorio: solo se fusiona con deg m <= 32, es decir, con
        // productos de menos de 64 coeficientes, que la regla Auto nunca
        // resuelve pidiendo la raíz de la FFT (regla original de mul): ni el
        // producto de antes ni este tocan el generador, con la caché FFT llena
        // o vacía.  Si no se fusiona, se hace exactamente lo de antes: mulmod
        // reduce a * b (regla Auto) y mulmod_no_rng reduce a.mul_no_rng(b).
        // Precondición para fusionar (si no, el camino de antes): a y b ya
        // reducidos (grado < deg m) y sobre el mismo objeto cuerpo que m.
        Poly mulmod(const Poly& a, const Poly& b) const {
            if constexpr (LazyAccumulation<Field>) {
                if (fusiona(a, b)) return mulmod_fusion(a, b);
            }
            return reduce(a * b);
        }
        Poly mulmod_no_rng(const Poly& a, const Poly& b) const {
            if constexpr (LazyAccumulation<Field>) {
                if (fusiona(a, b)) return mulmod_fusion(a, b);
            }
            return reduce(a.mul_no_rng(b));
        }
        Poly reduce(const Poly& a) const {
            const int n = m_.degree();
            if (a.degree() < n) return a;
            const std::size_t nn = static_cast<std::size_t>(n);
            const std::size_t d1 = static_cast<std::size_t>(a.degree() - n) + 1;
            const bool newton = d1 <= nn && prefer_newton(m_.field(), nn, d1, true);
            if constexpr (fft::NativeWordField<Field>) {
                // Fase 6: con la NTT ya disponible, transformadas precalculadas.
                if (newton && reduce_ntt_aplicable(nn, d1)) {
                    inverso_guardado(nn);
                    return reduce_ntt(a, d1);
                }
            }
            if constexpr (std::is_same_v<Field, Fp64>) {
                // Fase 8: sin NTT para este tamaño, la tabla de x^(n+i) mod m
                // (namespace tabla) si ya está construida o si ya compensa.
                if (reduce_tabla_aplicable(nn, d1)) return Poly(m_.field(), tabla::reduce(m_.field(), tab_->t, a.c_));
            }
            if (newton) return reduce_newton(a, nn, d1);
            return reduce_escolar(a);
        }

    private:
        // ¿Transformadas precalculadas (reduce_ntt) para d1 coeficientes de
        // cociente?  Sin consumir el generador (ntt_sin_rng).
        bool reduce_ntt_aplicable(std::size_t nn, std::size_t d1) const
            requires fft::NativeWordField<Field>
        {
            return d1 >= medio::minimo(m_.field().modulus64()) && ntt_sin_rng(m_.field(), 2 * d1 - 1) &&
                   ntt_sin_rng(m_.field(), nn);
        }

        // ¿Tabla de reducción (Fp64) para d1 coeficientes de cociente?  Si ya
        // está construida o si ya compensa construirla (usa_tabla).
        bool reduce_tabla_aplicable(std::size_t nn, std::size_t d1) const
            requires std::is_same_v<Field, Fp64>
        {
            return tab_ && d1 <= nn && usa_tabla();
        }

        // Calcula (una vez) el inverso de rev(m) módulo x^nn.
        void inverso_guardado(std::size_t nn) const {
            if (inv_.empty()) inv_ = inverse_series(m_.field(), reversed_head(m_, nn), nn);
        }

        // a mod m por inversión de Newton, con el inverso guardado.
        Poly reduce_newton(const Poly& a, std::size_t nn, std::size_t d1) const {
            inverso_guardado(nn);
            return a.divmod_with_inverse(m_,
                                         std::vector<Elem>(inv_.begin(), inv_.begin() + static_cast<std::ptrdiff_t>(d1)))
                .second;
        }

        // Fase 9: con el inverso del coeficiente principal guardado.  Con m = 0
        // (lanza) o con un cuerpo igual pero que es otro objeto, la división de
        // siempre.
        Poly reduce_escolar(const Poly& a) const {
            if (m_.is_zero() || a.K_ != m_.K_) return a.divmod_school(m_).second;
            return a.divmod_school_inv(m_, inv_lead_).second;
        }

    public:

    private:
        // Fase 8: tabla de reducción (solo Fp64 con p <= 2^16 y AVX2) y número
        // de reducciones hechas sin ella.  Construirla cuesta como 1-3
        // reducciones antiguas (n²/2 frente a ~n^1,6), así que se construye
        // cuando ya se han hecho 1 + n/128 reducciones con el mismo módulo
        // (el criterio del «alquiler de esquíes»: no gasta más del doble de lo
        // óptimo aunque no lleguen más llamadas).  Un pow_mod hace unas
        // 2·log2(k) reducciones; ddf_ks, cientos.
        //
        // Hilos (revisión de la fase 8): el estado se comparte entre las copias
        // desde la construcción, así que dos copias usadas en hilos distintos
        // lo tocan a la vez.  El contador es atómico (relaxed: solo decide
        // cuándo construir, y contar de más o de menos no cambia el resultado)
        // y la tabla se construye UNA vez con std::call_once; `lista` se
        // publica con release después de escribir `t`, y quien la lee con
        // acquire ve la tabla completa.  `t` no se reasigna nunca después: no
        // hay forma de liberar una tabla en uso (vive lo que viva el estado).
        // Coste fuera de la construcción: una carga acquire (un mov en x86).
        struct EstadoTabla {
            tabla::Tabla t;
            std::atomic<std::size_t> llamadas{0};
            std::atomic<bool> lista{false};
            std::once_flag una;
        };
        bool usa_tabla() const {
            if constexpr (std::is_same_v<Field, Fp64>) {
                EstadoTabla& E = *tab_;
                if (E.lista.load(std::memory_order_acquire)) return true;
                const std::size_t nn = static_cast<std::size_t>(m_.degree());
                if (E.llamadas.fetch_add(1, std::memory_order_relaxed) < 1 + nn / 128) return false;
                std::call_once(E.una, [&] {
                    E.t = tabla::crea(m_.field(), m_.c_);
                    E.lista.store(true, std::memory_order_release);
                });
                return true;  // call_once sincroniza: t ya está escrita
            } else {
                return false;
            }
        }

        // Transformadas precalculadas del módulo (fase 6, solo Fp64; el
        // «FFTRep» de NTL): se calculan la primera vez que hacen falta y se
        // comparten entre las copias del Reducer (Composer y Frobenius lo
        // copian), porque dependen solo de m.
        struct RepNTT {
            medio::Fija m;               // m plegado módulo x^N2 - 1, N2 = 2^ceil(log2 deg m)
            unsigned long l2 = 0;
            std::vector<medio::Fija> g;  // por l1: rev(m)^{-1} truncado, tamaño 2^l1
        };

        // a mod m (d1 = deg a - deg m + 1, 64 <= d1 <= deg m) con 2 transformadas
        // de tamaño N1 = 2^ceil(log2(2·d1 - 1)) y 2 de tamaño N2 = 2^ceil(log2 deg m)
        // frente a las 6 de divmod_with_inverse (unas 2n cada una):
        //   rev(q) = rev(a)[0..d1)·ginv mod x^d1   (ginv ya transformado)
        //   r = a - m·q mod (x^N2 - 1)             (m ya transformado; deg r < N2)
        // ginv se trunca a t = min(deg m, N1/2) coeficientes: t >= d1 (los d1
        // primeros coeficientes del producto no dependen del resto de ginv) y
        // d1 + t - 1 < N1, así que la convolución cíclica no se solapa.  Truncar
        // evita doblar N1 cuando deg m = 2^j + 1 (reserva del revisor de la
        // fase 6): con ginv completo, d1 + deg m - 1 superaría 2^ceil(log2(2·d1 - 1)).
        // Mismo cociente y mismo resto: resultado idéntico.
        Poly reduce_ntt(const Poly& a, std::size_t d1) const {
            using medio::W;
            const Field& K = m_.field();
            const W p = K.modulus64();
            const std::size_t n = m_.c_.size() - 1;
            if (!rep_) rep_ = std::make_shared<RepNTT>();
            RepNTT& R = *rep_;
            const unsigned long l1 = fft::ceil_log2(2 * d1 - 1);
            const std::size_t N1 = std::size_t(1) << l1;
            // Fase 7: cada transformada guardada se combina con las tablas con
            // las que se hizo (Fija::tab), no con las que haya ahora en la caché:
            // entre dos llamadas la caché puede haberse llenado con otra raíz.
            if (R.g.size() <= l1) R.g.resize(l1 + 1);
            if (R.g[l1].vacia()) {
                const std::size_t t = std::min(n, N1 / 2);
                std::vector<W> g(N1, 0);
                std::copy(inv_.begin(), inv_.begin() + static_cast<std::ptrdiff_t>(t), g.begin());
                R.g[l1] = medio::fija(fft::tablas_sin_rng(K, l1), std::move(g), t, p);
            }
            if (R.m.vacia()) {
                R.l2 = fft::ceil_log2(n);
                R.m = medio::fija(fft::tablas_sin_rng(K, R.l2),
                                  medio::pliega(m_.c_.data(), m_.c_.size(), std::size_t(1) << R.l2, p),
                                  m_.c_.size(), p);
            }
            const auto& t1 = *R.g[l1].tab;
            const auto& t2 = *R.m.tab;
            const std::size_t N2 = std::size_t(1) << R.l2;
            const std::size_t da = a.c_.size() - 1;
            std::vector<W> b(N1, 0);
            for (std::size_t i = 0; i < d1; ++i) b[i] = a.c_[da - i];
            medio::Esp B = medio::directa(t1, std::move(b));
            medio::aplica(R.g[l1], B, p);
            b = medio::inversa(t1, std::move(B), p);
            std::vector<W> y(N2, 0);  // q, d1 <= n <= N2 coeficientes
            for (std::size_t i = 0; i < d1; ++i) y[i] = b[d1 - 1 - i];
            medio::Esp Y = medio::directa(t2, std::move(y));
            medio::aplica(R.m, Y, p);
            y = medio::inversa(t2, std::move(Y), p);
            std::vector<W> r = medio::pliega(a.c_.data(), a.c_.size(), N2, p);
            r.resize(n);
            for (std::size_t i = 0; i < n; ++i) r[i] = K.sub(r[i], y[i]);
            return Poly(K, std::move(r));
        }

        Poly m_;
        mutable std::vector<Elem> inv_;  // rev(m)^{-1} mod x^{deg m}, o vacío si aún no hace falta
        mutable std::shared_ptr<RepNTT> rep_;  // fase 6: transformadas (solo Fp64), o nulo
        std::shared_ptr<EstadoTabla> tab_;     // fase 8: tabla de reducción (solo Fp64), o nulo
        Elem inv_lead_{};                      // fase 9: lc(m)^{-1} (sin definir si m = 0)
        // Fase 10 (mulmod): ¿se fusiona con este módulo?, ¿m es mónico?,
        // ¿característica 2? y el búfer de acumuladores, que se reutiliza de
        // una llamada a otra (cada copia del Reducer tiene el suyo; como inv_
        // y rep_, un mismo objeto no debe usarse desde dos hilos a la vez).
        // No es thread_local: con MinGW-w64 y enlace estático, un thread_local
        // con destructor no trivial corrompe el montón (ver fq.hpp).
        bool fusion_ = false, monico_ = false, car2_ = false;
        mutable std::vector<typename detail::acc_de<Field>::type> buf_;

        // ¿Se puede (y conviene) fusionar a·b mod m?
        bool fusiona(const Poly& a, const Poly& b) const {
            if (!fusion_) return false;
            const std::size_t n = m_.c_.size() - 1;
            if (a.K_ != m_.K_ || b.K_ != m_.K_ || a.c_.size() > n || b.c_.size() > n) return false;
            // En característica 2 el cuadrado ya es lineal (cuadrado_car2) y la
            // fusión solo gana con módulos diminutos (F_256: 1,5x con deg m =
            // 2, 1,03x con 6, 0,86x con 16).
            if (&a == &b && car2_ && n > kFusionMaxCuadradoCar2) return false;
            return true;
        }

        // a·b mod m con producto y división escolares sobre los mismos
        // acumuladores (ver mulmod).  a y b, de grado < deg m.
        Poly mulmod_fusion(const Poly& a, const Poly& b) const
            requires LazyAccumulation<Field>
        {
            const Field& K = m_.field();
            const std::size_t n = m_.c_.size() - 1, na = a.c_.size(), nb = b.c_.size();
            if (na == 0 || nb == 0) return zero(K);
            const std::size_t L = na + nb - 1;
            auto& acc = buf_;
            if (acc.size() < L) acc.resize(L);
            for (std::size_t i = 0; i < L; ++i) K.acc_clear(acc[i]);
            const Elem* A = a.c_.data();
            const Elem* B = b.c_.data();
            const Elem* M = m_.c_.data();
            detail::con_acc_fma(K, [&](auto fma) {
                if (&a == &b)
                    detail::cuadrado_acc(K, fma, acc.data(), A, na);
                else
                    detail::producto_acc(K, fma, acc.data(), A, na, B, nb);
                divide_en_acc(K, fma, acc.data(), L, M, n);
            });
            return Poly(K, detail::reduce_acc(K, acc.data(), std::min(L, n)));
        }

        // División escolar sobre los acumuladores acc[0..L) por m (M, de grado
        // n): de mayor a menor grado, se reduce el coeficiente principal y se
        // resta factor·x^(dr-n)·m (sumando (-factor)·m_j).  El término j = n no
        // se acumula: se anula exactamente y ese acumulador no se vuelve a leer.
        template <class Fma>
        [[gnu::always_inline]] void divide_en_acc(const Field& K, const Fma& fma, typename Field::Acc* acc,
                                                  std::size_t L, const Elem* M, std::size_t n) const {
            for (std::size_t dr = L; dr-- > n;) {
                const Elem lr = K.acc_reduce(acc[dr]);
                if (K.is_zero(lr)) continue;
                const Elem nf = K.neg(monico_ ? lr : K.mul(lr, inv_lead_));
                auto* fila = acc + (dr - n);
                for (std::size_t j = 0; j < n; ++j) fma(fila[j], nf, M[j]);
            }
        }
    };

    // Composición modular de Brent-Kung con h fijo: precalcula h^0..h^{k-1}
    // mod f (pasos pequeños) y G = h^k mod f (paso gigante).  Para g de grado
    // < deg f, g(h) mod f = Σ_j B_j·G^j con B_j = Σ_{i<k} g_{jk+i}·h^i, que se
    // evalúa por Horner en G.  Cada B_j es una combinación lineal de las
    // potencias precalculadas (acumulación perezosa, ~k·n operaciones de
    // cuerpo); los pasos gigantes cuestan ceil(deg g / k) productos modulares.
    class Composer {
    public:
        Composer(const Poly& h, const Reducer& red, std::size_t k) : red_(red) {
            const Field& K = h.field();
            const std::size_t n = static_cast<std::size_t>(red_.modulus().degree());
            k_ = std::max<std::size_t>(1, std::min(k, n));
            Poly hr = red_.reduce(h.degree() >= 2 * static_cast<int>(n) - 1 ? h % red_.modulus() : h);
            pot_.reserve(k_);
            pot_.push_back(red_.reduce(one(K)));
            if constexpr (fft::NativeWordField<Field>) {
                if (usa_ntt()) {
                    // Fase 6: h se transforma una vez y cada potencia cuesta 2
                    // transformadas (más la reducción con transformadas fijas).
                    const medio::Fija H = transformada(hr);
                    for (std::size_t i = 1; i < k_; ++i) pot_.push_back(mulmod_fija(pot_.back(), H));
                    gigante_ = mulmod_fija(pot_.back(), H);
                    return;
                }
            }
            for (std::size_t i = 1; i < k_; ++i) pot_.push_back(red_.mulmod_no_rng(pot_.back(), hr));
            gigante_ = red_.mulmod_no_rng(pot_.back(), hr);
            if constexpr (std::is_same_v<Field, Fp64>) {
                // Fase 8: sin NTT, las potencias también como tabla de 32 bits
                // para combina (la misma suma de productos que el Reducer por
                // tabla; namespace tabla).  Sumas exactas: mismo resultado.
                // Mismo rango que el Reducer (tabla::aplicable: kMin <= n <= kMax,
                // p <= 2^16 y AVX2): la tabla de potencias es pequeña (k <= n
                // filas), pero la cota de 64 bits de combina supone k <= kMax.
                if (tabla::aplicable(K, n)) {
                    std::vector<const std::vector<Elem>*> filas;
                    for (const auto& q : pot_) filas.push_back(&q.c_);
                    pot_tab_ = tabla::de_filas(K, n, filas);
                }
            }
        }
        std::size_t k() const { return k_; }
        // g(h) mod f
        Poly compose(const Poly& g) const {
            const Field& K = red_.modulus().field();
            if (g.is_zero()) return zero(K);
            const std::size_t L = g.c_.size();
            const std::size_t bloques = (L + k_ - 1) / k_;
            Poly acc = zero(K);
            for (std::size_t j = bloques; j-- > 0;) {
                Poly B = combina(g, j * k_, std::min(k_, L - j * k_));
                acc = (j + 1 == bloques) ? std::move(B) : por_gigante(acc) + B;
            }
            return acc;
        }

    private:
        Reducer red_;
        std::size_t k_ = 1;
        std::vector<Poly> pot_;  // h^0..h^{k-1} mod f
        Poly gigante_{red_.modulus().field()};  // h^k mod f
        mutable medio::Fija gig_ntt_;  // fase 6: transformada del paso gigante (Fp64), o vacía
        tabla::Tabla pot_tab_;         // fase 8: pot_ en 32 bits (Fp64 sin NTT, p <= 2^16, AVX2), o vacía

        // Fase 6 (Fp64): ¿productos con transformada fija?  Solo con la NTT ya
        // disponible para productos de 2n - 1 coeficientes (sin generador) y
        // n >= 64.  Los factores tienen grado < n = deg f.
        bool usa_ntt() const {
            if constexpr (fft::NativeWordField<Field>) {
                const std::size_t n = static_cast<std::size_t>(std::max(0, red_.modulus().degree()));
                return n >= medio::kMin && ntt_sin_rng(red_.modulus().field(), 2 * n - 1);
            } else {
                return false;
            }
        }
        unsigned long l_ntt() const {
            return fft::ceil_log2(2 * static_cast<std::size_t>(red_.modulus().degree()) - 1);
        }
        // Transformada de x (grado < n) de tamaño 2^ceil(log2(2n - 1)).
        medio::Fija transformada(const Poly& x) const {
            const Field& K = red_.modulus().field();
            const unsigned long l = l_ntt();
            std::vector<medio::W> v(std::size_t(1) << l, 0);
            std::copy(x.c_.begin(), x.c_.end(), v.begin());
            return medio::fija(fft::tablas_sin_rng(K, l), std::move(v), x.c_.size(), K.modulus64());
        }
        // x·F mod f con F ya transformado: 1 directa + 1 inversa en lugar de las
        // 3 transformadas de mul_no_rng.  x·F tiene <= 2n - 1 coeficientes: la
        // convolución cíclica no se solapa.  Mismo producto: resultado idéntico.
        Poly mulmod_fija(const Poly& x, const medio::Fija& F) const {
            const Field& K = red_.modulus().field();
            if (x.is_zero() || F.len == 0) return zero(K);
            const auto& t = *F.tab;  // las tablas con las que se transformó F (fase 7)
            std::vector<medio::W> v(F.size(), 0);
            std::copy(x.c_.begin(), x.c_.end(), v.begin());
            medio::Esp V = medio::directa(t, std::move(v));
            medio::aplica(F, V, K.modulus64());
            v = medio::inversa(t, std::move(V), K.modulus64());
            v.resize(x.c_.size() + F.len - 1);
            return red_.reduce(Poly(K, std::move(v)));
        }
        // acc·G mod f (G = gigante_).
        Poly por_gigante(const Poly& acc) const {
            if constexpr (fft::NativeWordField<Field>) {
                if (usa_ntt()) {
                    if (gig_ntt_.vacia()) gig_ntt_ = transformada(gigante_);
                    return mulmod_fija(acc, gig_ntt_);
                }
            }
            return red_.mulmod_no_rng(acc, gigante_);
        }

        // Σ_{i<cnt} g_{ini+i}·h^i
        Poly combina(const Poly& g, std::size_t ini, std::size_t cnt) const {
            const Field& K = red_.modulus().field();
            std::size_t n = 0;
            for (std::size_t i = 0; i < cnt; ++i) n = std::max(n, pot_[i].c_.size());
            const Elem* c = g.c_.data() + ini;
            if constexpr (std::is_same_v<Field, Fp64>) {
                // Fase 8: con la tabla de potencias, vectorizado (ver el constructor).
                if (!pot_tab_.vacia()) return Poly(K, tabla::combina(K, pot_tab_, nullptr, c, cnt));
                // Fase 6 (p pequeño): acumulador de 64 bits; cada s[t] recibe a
                // lo sumo cnt productos <= (p-1)^2 (Fp64::acc64_cabe).
                if (K.acc64_cabe(cnt)) return combina64(K, c, cnt, n);
            }
            if constexpr (LazyAccumulation<Field>)
                return combina_perezosa(K, c, cnt, n);
            else
                return combina_generica(K, c, cnt, n);
        }

        // combina de Fp64 con acumuladores de 64 bits (n: longitud del resultado).
        [[gnu::always_inline]] Poly combina64(const Field& K, const Elem* c, std::size_t cnt, std::size_t n) const {
            std::vector<std::uint64_t> s(n, 0);
            for (std::size_t i = 0; i < cnt; ++i) {
                const std::uint64_t ci = c[i];
                if (ci == 0) continue;
                const auto& P = pot_[i].c_;
                for (std::size_t t = 0; t < P.size(); ++t) s[t] += ci * P[t];
            }
            std::vector<Elem> r(n);
            for (std::size_t t = 0; t < n; ++t) r[t] = K.reduce64(s[t]);
            return Poly(K, std::move(r));
        }

        // combina con acumulación perezosa.
        [[gnu::always_inline]] Poly combina_perezosa(const Field& K, const Elem* c, std::size_t cnt, std::size_t n) const
            requires LazyAccumulation<Field>
        {
            std::vector<typename Field::Acc> s(n);
            for (auto& a : s) K.acc_clear(a);
            detail::con_acc_fma(K, [&](auto fma) {
                for (std::size_t i = 0; i < cnt; ++i) {
                    const Elem& ci = c[i];
                    if (K.is_zero(ci)) continue;
                    const auto& P = pot_[i].c_;
                    for (std::size_t t = 0; t < P.size(); ++t) fma(s[t], ci, P[t]);
                }
            });
            return Poly(K, detail::reduce_acc(K, s.data(), n));
        }

        // combina en cuerpos sin acumulación perezosa.
        [[gnu::always_inline]] Poly combina_generica(const Field& K, const Elem* c, std::size_t cnt, std::size_t n) const {
            std::vector<Elem> r(n, K.zero());
            for (std::size_t i = 0; i < cnt; ++i) {
                const Elem& ci = c[i];
                if (K.is_zero(ci)) continue;
                const auto& P = pot_[i].c_;
                for (std::size_t t = 0; t < P.size(); ++t) r[t] = K.add(r[t], K.mul(ci, P[t]));
            }
            return Poly(K, std::move(r));
        }
    };

    // Sucesión de Frobenius H_i = x^{q^i} mod f, paso a paso (is_irreducible,
    // distinct_degree).  Empieza con H_i = H_{i-1}^q (pow_mod, el original) y
    // pasa a la composición modular (Composer con h = H_1) cuando lo gastado en
    // potencias iguala el coste estimado de precalcular las potencias de H_1
    // (regla de alquilar o comprar: nunca más del doble de lo óptimo, y nada si
    // el bucle termina pronto, como con casi todos los reducibles).  Las
    // potencias guardadas se limitan a kFrobPresupuesto coeficientes; con menos
    // potencias hacen falta pasos gigantes, y no se compone si serían más que
    // los productos de un pow_mod.
    // Fase 6: al cambiar de módulo (distinct_degree) lo gastado en potencias
    // ya no se olvida.  Antes cambiar_modulo ponía la cuenta a cero y cada
    // factor encontrado costaba al menos un pow_mod más antes de volver a
    // componer (con q grande, cerca de la mitad de la DDF por debajo de
    // Kaltofen-Shoup).  Ahora la regla de alquilar o comprar se aplica con el
    // gasto acumulado (gastado_): si ya compensaba comprar y q no es diminuto
    // (compone_ya), se compone desde el primer paso con el nuevo módulo
    // (DDF 1,7-2,3x más rápida en F_(2^127-1), 1,4-1,5x en F_998244353,
    // 1,2-1,3x en F_101, hasta 1,1x en F_9; F_2 y F_3 no cambian).  Esos
    // pasos, que antes eran pow_mod (productos con operator*, que la primera
    // vez pueden pedir la raíz de la FFT al generador), pasan a ser
    // composiciones (mul_no_rng); por eso solo se adelanta la composición
    // cuando ese pow_mod no habría tocado el generador (rng_intacto, que es
    // imprescindible: hay DDF reales en que sin ella cambia el consumo del
    // generador).  Los H_i son los mismos.
    class Frobenius {
    public:
        Frobenius(const Poly& f, FrobeniusAlgo algo = FrobeniusAlgo::Auto)
            : red_(f), q_(f.field().cardinality()), algo_(algo) {
            productos_q_ = mpz_sizeinbase(q_.get_mpz_t(), 2) + mpz_popcount(q_.get_mpz_t()) - 1;
            const std::size_t n = static_cast<std::size_t>(std::max(1, f.degree()));
            k_ = std::max<std::size_t>(1, std::min(n, kFrobPresupuesto / n));
        }
        const Reducer& reducer() const { return red_; }
        bool compone_tras_cambio() const { return h1_ && pasos_ < gastado_ && compone_ya() && rng_intacto(); }
        // Siguiente término: de H = H_{i-1} a H_i.
        Poly siguiente(const Poly& H) {
            // Fase 6: tras un cambio de módulo (pasos_ < gastado_), componer ya
            // si lo gastado en potencias con todos los módulos paga el
            // precálculo con el nuevo (compone_ya) y el pow_mod sustituido no
            // tocaría el generador.
            if (!comp_ && compone_tras_cambio()) comp_.emplace(*h1_, red_, k_);
            if (comp_) return comp_->compose(H);
            Poly r = pow_mod(H, q_, red_);
            ++pasos_;
            ++gastado_;
            if (!h1_) h1_ = r;  // el primer término es H_1 = x^q mod f (se empieza en H_0 = x)
            if (h1_ && quiere_componer(pasos_)) comp_.emplace(*h1_, red_, k_);
            return r;
        }
        // f cambia por un divisor g (distinct_degree): H_1 mod g sigue siendo x^q mod g.
        void cambiar_modulo(const Poly& g) {
            red_ = Reducer(g);
            const std::size_t n = static_cast<std::size_t>(std::max(1, g.degree()));
            k_ = std::max<std::size_t>(1, std::min(n, kFrobPresupuesto / n));
            if (h1_) h1_ = *h1_ % g;
            comp_.reset();
            pasos_ = 0;  // pow_mod con este módulo (la regla original); gastado_ se conserva
        }

    private:
        Reducer red_;
        BigInt q_;
        FrobeniusAlgo algo_;
        // pasos_: pow_mod desde el último cambio de módulo (regla original);
        // gastado_: pow_mod desde el principio (fase 6).
        std::size_t productos_q_ = 1, k_ = 1, pasos_ = 0, gastado_ = 0;
        std::optional<Poly> h1_;
        std::optional<Composer> comp_;

        bool quiere_componer(std::size_t pasos) const {
            if (algo_ == FrobeniusAlgo::Potencia) return false;
            if (algo_ == FrobeniusAlgo::Composicion) return true;
            if (productos_q_ < kFrobMinProductos) return false;
            // Coste de precalcular: k productos modulares (+ el paso gigante).
            const std::size_t n = static_cast<std::size_t>(std::max(1, red_.modulus().degree()));
            const std::size_t gigantes = (n + k_ - 1) / k_;
            if (gigantes > productos_q_) return false;  // cada paso no ahorraría productos
            return pasos * productos_q_ >= k_ + 1;
        }

        // Regla de alquilar o comprar con el gasto acumulado (fase 6): se
        // compra (precálculo de k productos más el paso gigante) cuando lo ya
        // gastado en potencias con todos los módulos lo paga.  Un paso
        // compuesto no es gratis (pasos gigantes más la combinación lineal,
        // del orden de un producto), y con q diminuto un pow_mod cuesta casi
        // lo mismo: medido con la regla sola, F_3 (3 productos por pow_mod)
        // era un 8 % más lento con grado 20 y F_2 no cambiaba.  Por eso solo
        // se adelanta cuando un pow_mod cuesta más del doble que un paso
        // compuesto (F_9, F_101 y q mayores; no F_2, F_3, F_4 ni F_5).
        bool compone_ya() const {
            if (algo_ != FrobeniusAlgo::Auto) return algo_ == FrobeniusAlgo::Composicion;
            const std::size_t n = static_cast<std::size_t>(std::max(1, red_.modulus().degree()));
            const std::size_t paso = (n + k_ - 1) / k_ + 1;
            return productos_q_ > 2 * paso && quiere_componer(gastado_);
        }

        // ¿El pow_mod que la composición adelantada sustituye habría dejado el
        // generador aleatorio como estaba?  Sus productos (operator*) tienen
        // L <= 2·deg - 1 coeficientes y solo piden la raíz de la FFT si la
        // caché del cuerpo está vacía, el cuerpo admite una FFT de 64 y
        // L >= 64 (regla original de mul).  Basta con que falle una de las
        // tres para que la secuencia aleatoria sea la de antes.  La condición
        // es conservadora (puede bloquear casos en que el pow_mod no habría
        // tocado el generador), pero es IMPRESCINDIBLE: en la DDF real la
        // caché sigue vacía con módulos de grado >= 33 al menos en dos casos,
        // y sin esta comprobación cambiaba el consumo del generador:
        //   - cuerpos con FFT de 64 pero no de 128 (v2(q-1) = 6: q = 193,
        //     449, 577, F_961): los productos de L = 65..127 no usan la NTT ni
        //     construyen tablas, solo los de L = 64 exactos lo harían;
        //   - Fp GMP: mul elige Kronecker cuando prefer_fft es cierto y
        //     entonces no llama a fft::tables (comportamiento previo), así que
        //     la caché puede seguir vacía tras pow_mod de grado 42 en
        //     F_(2^64-2^32+1) y un pow_mod posterior con entradas dispersas sí
        //     la pediría.
        // tests/test_fase6_ddf.cpp (sección 4) tiene casos en frío que fallan
        // si se retira (F_577 de grado 80, F_961 y F_(2^64-2^32+1) dispersos).
        bool rng_intacto() const {
            // (Fase 9: la condición vive en productos_sin_rng.)
            const int L = 2 * red_.modulus().degree() - 1;
            return productos_sin_rng(red_.modulus().field(), L < 0 ? 0 : static_cast<std::size_t>(L));
        }
    };

    // pow_mod con un Reducer ya construido (is_irreducible y distinct_degree
    // reducen muchas veces módulo el mismo polinomio).
    static Poly pow_mod(Poly a, BigInt k, const Reducer& red) {
        const Poly& m = red.modulus();
        a.require_same_field(m);
        const Field& K = a.field();
        if (k < 0) { a = inv_mod(a, m); k = -k; }
        if (a.K_ == m.K_)
            if (std::optional<Poly> r = pow_mod_atajo(K, a, k, red)) return std::move(*r);
        return pow_mod_binario(std::move(a), std::move(k), red);
    }

    // Los caminos rápidos de pow_mod (k >= 0, a y el módulo sobre el mismo
    // cuerpo); nullopt si ninguno aplica.
    static std::optional<Poly> pow_mod_atajo(const Field& K, const Poly& a, const BigInt& k, const Reducer& red) {
        const Poly& m = red.modulus();
        // Fase 9: con base x (el primer paso de Frobenius de is_irreducible,
        // distinct_degree y factor), de izquierda a derecha (ver pow_x_mod).
        if (es_x(a)) {
            const PowX plan = pow_x_plan(K, k, m.degree());
            if (plan != PowX::No) {
                if (plan == PowX::ConRaiz) (void)fft::tables(K, 6);  // la raíz que habría pedido el original
                return pow_x_mod(K, k, red);
            }
        }
        // Fase 9: base general con ventana deslizante, si ahorra productos
        // y ningún producto puede tocar el generador (ver pow_mod_ventana).
        if (m.degree() < 1 || k <= 0) return std::nullopt;
        const PlanVentana plan = plan_ventana(k);
        if (plan.w != 0 && productos_sin_rng(K, 2 * static_cast<std::size_t>(m.degree()) - 1))
            return pow_mod_ventana(a % m, k, red, plan);
        return std::nullopt;
    }

    // a^k mod m (k >= 0) por cuadrados sucesivos, de derecha a izquierda.
    static Poly pow_mod_binario(Poly a, BigInt k, const Reducer& red) {
        const Poly& m = red.modulus();
        Poly result = red.reduce(one(a.field()));
        a = a % m;
        while (k > 0) {
            if (mpz_odd_p(k.get_mpz_t())) result = red.mulmod(result, a);
            k >>= 1;
            if (k > 0) a = red.mulmod(a, a);
        }
        return result;
    }

    // ---- Test de irreducibilidad de Ben-Or -----------------------------------
    // f de grado n es irreducible sobre F_q  <=>  no tiene ningún factor
    // irreducible de grado i <= n/2  <=>  gcd(f, x^{q^i} - x) = 1 para todo
    // i = 1..floor(n/2) (x^{q^i} - x es el producto de todos los irreducibles
    // mónicos de grado divisor de i).  (No es el test de Rabin, que usa los
    // divisores primos de n.)
    // Fase 4: el original (y la práctica de Python) comprobaba además, tras el
    // bucle, que x^{q^n} == x (mod f) calculando esa potencia desde cero.  Con
    // el bucle completo esa condición es redundante (lo anterior ya prueba la
    // irreducibilidad) y costaba unos dos tercios del tiempo con entradas
    // irreducibles: se suprime.  Las reducciones usan un Reducer (pow_mod).
    // Fase 4 (nivel B): la sucesión H_i se calcula con Frobenius (pow_mod o
    // composición modular, según convenga); los H_i son los mismos.
    bool is_irreducible(FrobeniusAlgo algo = FrobeniusAlgo::Auto) const {
        const int n = degree();
        if (n <= 0) return false;
        Poly f = *this;
        Poly x = variable(*K_);
        Frobenius frob(f, algo);
        Poly H = x % f;                       // H = x^{q^0}
        for (int i = 1; i <= n / 2; ++i) {
            H = frob.siguiente(H);            // H = x^{q^i} (mod f)
            if (gcd(f, H - x).degree() != 0) return false;
        }
        return true;
    }

    // ---- factorization (Cantor-Zassenhaus) ---------------------------------
    struct Factorization {
        std::vector<std::pair<Poly, int>> factors;  // (monic irreducible, multiplicity)
        Elem leading;                                // unit: leading coeff of original f
    };

    // Square-free part: the product of the distinct monic irreducible factors
    // of *this (a.k.a. radical).  Port of sqfree_fact_*.
    // Casos triviales: rad(0) = 0 y, para una constante no nula, rad(c) = 1
    // (antes, con una constante, la rama f' = 0 se llamaba a sí misma sin fin).
    Poly radical() const {
        const Field& K = *K_;
        if (is_zero()) return zero(K);
        if (degree() == 0) return one(K);

        const BigInt p = K.characteristic();
        const unsigned long pu = fits_ulong(p) ? to_ulong(p) : 0;  // step for x^p case

        Poly df = derivative();
        // f(x) = g(x^p); recover g via the p-th root of every p-th coeff.
        if (df.is_zero()) return raiz_p(pu).radical();

        Poly c = gcd(*this, df);
        Poly g = (*this / c).monic();

        // Strip every factor of g out of f; what remains is a perfect p-th power.
        Poly residue = sin_factores_de(g);
        if (residue.degree() > 0) {
            Poly g2 = residue.raiz_p(pu).radical();
            return (g * g2) / gcd(g, g2);  // lcm(g, g2)
        }
        return g;
    }

private:
    // g con g(x^p) = *this: raíz p-ésima de cada p-ésimo coeficiente (pu = p).
    Poly raiz_p(unsigned long pu) const {
        require_pth_step(pu);
        std::vector<Elem> g;
        for (std::size_t i = 0; i < c_.size(); i += pu) g.push_back(K_->pth_root(c_[i]));
        return Poly(*K_, std::move(g));
    }

    // *this sin ninguno de los factores irreducibles de g.
    Poly sin_factores_de(const Poly& g) const {
        Poly residue = *this;
        while (true) {
            Poly y = gcd(residue, g);
            if (y.degree() <= 0) return residue;
            residue = residue / y;
        }
    }

public:

    // Distinct-degree factorization of a square-free monic g.  Returns pairs
    // (d, product-of-all-degree-d-irreducible-factors), only for d that occur.
    // Precondiciones: *this no nulo, de grado >= 1 (se comprueban: si no,
    // std::invalid_argument) y libre de cuadrados (NO se comprueba por coste;
    // con factores repetidos el resultado no es una factorización válida, pero
    // el bucle termina igualmente porque d está acotado por el grado).
    //
    // Fase 5: con grado suficiente (usar_ddf_ks) se usa la variante de paso pequeño y paso
    // gigante de Kaltofen-Shoup (ddf_ks), que hace unas 2·sqrt(n/2)
    // composiciones y sqrt(n/2) MCD en lugar de n/2 de cada.  La salida
    // (grado, producto mónico de los irreducibles de ese grado), por grados
    // crecientes, es única, así que es idéntica.  La DDF no usa el generador
    // aleatorio salvo, a través de la regla Auto de los productos, la primera
    // vez que se piden las tablas FFT del cuerpo: el primer paso de Frobenius
    // es común a los dos caminos y, si después de él la raíz de la FFT aún no
    // existe y el cuerpo admite una FFT de 64 o más, se sigue por el camino
    // original (que podría pedirla en otro momento).
    std::vector<std::pair<int, Poly>> distinct_degree() const {
        return distinct_degree_impl(true);
    }

    // La DDF de la fase 4 (paso a paso, un MCD por grado), para comparar.
    std::vector<std::pair<int, Poly>> distinct_degree_classic() const {
        return distinct_degree_impl(false);
    }

private:
    void valida_ddf() const {
        if (is_zero())
            throw std::invalid_argument("distinct_degree: el polinomio cero no se puede factorizar");
        if (degree() < 1)
            throw std::invalid_argument("distinct_degree: se requiere un polinomio de grado >= 1");
    }

    // Un paso de la DDF con H = x^{q^d} mod g: separa de g el producto de sus
    // factores de grado d.
    static void separa_grado(int d, Poly& H, const Poly& x, Poly& g, Frobenius& frob,
                             std::vector<std::pair<int, Poly>>& out) {
        Poly hd = gcd(H - x, g);
        if (hd.degree() <= 0) return;
        out.emplace_back(d, hd.monic());
        g = g / hd;
        H = H % g;
        frob.cambiar_modulo(g);
    }

    std::vector<std::pair<int, Poly>> distinct_degree_impl(bool permitir_ks) const {
        valida_ddf();
        const Field& K = *K_;
        std::vector<std::pair<int, Poly>> out;
        Poly g = monic();
        Poly x = variable(K);
        Poly H = x % g;  // x^{q^0}
        Frobenius frob(g);  // fase 4: pow_mod o composición modular (ver Frobenius)
        int d = 1;
        if (permitir_ks && usar_ddf_ks(K, g.degree())) {
            H = frob.siguiente(H);  // H_1: el mismo primer paso en los dos caminos
            if (productos_sin_rng(K)) return ddf_ks(g, H, frob);
            // Camino original, con H_1 ya calculado.
            separa_grado(d, H, x, g, frob, out);
            ++d;
        }
        while (g.degree() >= 2 * d) {
            H = frob.siguiente(H);           // H = x^{q^d} (mod g)
            separa_grado(d, H, x, g, frob, out);
            ++d;
        }
        if (g.degree() > 0) out.emplace_back(g.degree(), g.monic());
        return out;
    }

    // DDF de Kaltofen-Shoup (fase 5).  g mónico libre de cuadrados de grado n,
    // H1 = x^q mod g y frob la sucesión de Frobenius de g ya en H_1.  Con
    // l = ceil(sqrt(n/2)):
    //   * pasos pequeños h_i = x^{q^i} mod g, i = 0..l (frob);
    //   * pasos gigantes G_j = x^{q^{lj}} = G_{j-1}(h_l) mod g (composición
    //     modular de Brent-Kung con h_l fijo; a(x)^{q^l} = a(x^{q^l}));
    //   * un irreducible u de grado d divide x^{q^a} - x^{q^b} (a > b) si y solo
    //     si d | a - b, así que gcd(prod_{i<l} (G_j - h_i), g) es el producto
    //     de los factores de g con grado en (l(j-1), lj] (los menores ya se han
    //     quitado de g);
    //   * ese producto se separa por grados crecientes d con
    //     gcd(G_j - h_{lj-d}, r).
    // Cuando el resto sin separar g baja a la mitad del módulo de trabajo, se
    // reduce todo módulo g.  Se para cuando deg g < 2·(l(j-1)+1): entonces g
    // es 1 o irreducible.
    //
    // Cada paso (a -> a^{q^s} mod M, con s = 1 en los pequeños y s = l en los
    // gigantes) se hace elevando s veces a q con pow_mod o componiendo con
    // h_s, según cuál cueste menos productos modulares (modelo de coste: una
    // potencia, bitlen(q) + popcount(q) - 1 productos; una composición de
    // Brent-Kung con k potencias guardadas, ceil(m/k) + 1 productos más k de
    // precálculo).  Con q pequeño (F_2) elevar gana; con q grande, componer.
    static std::vector<std::pair<int, Poly>> ddf_ks(Poly g, const Poly& H1, Frobenius& frob) {
        (void)frob;  // H1 ya viene calculado por el primer paso común
        const Field& K = g.field();
        const BigInt q = K.cardinality();
        const std::size_t prod_q = mpz_sizeinbase(q.get_mpz_t(), 2) + mpz_popcount(q.get_mpz_t()) - 1;
        std::vector<std::pair<int, Poly>> out;
        const int n = g.degree();
        const int l = raiz_techo(static_cast<std::size_t>((n + 1) / 2));  // l = ceil(sqrt(n/2))
        const std::size_t L = static_cast<std::size_t>(l);
        const std::size_t gigantes = static_cast<std::size_t>((n / 2 + l - 1) / l);  // como mucho

        Poly M = g;  // módulo de trabajo (g divide a M)
        std::optional<Reducer> red;
        red.emplace(M);
        std::vector<Poly> h = pasos_pequenos_ks(g, H1, L, *red, q, prod_q);

        std::optional<Composer> comp;  // composición con h_l (pasos gigantes), si conviene
        auto preparar = [&](std::size_t usos) { prepara_composer_ks(comp, h[L], *red, usos, L, prod_q); };
        preparar(gigantes);
        Poly G = h[L];
        for (int j = 1;; ++j) {
            const int lo = l * (j - 1) + 1, hi = l * j;
            if (g.degree() < 2 * lo) break;
            if (j > 1) G = comp ? comp->compose(G) : elevar_q(std::move(G), L, q, *red);
            Poly r = gcd(producto_intervalo_ks(G, h, L, *red), g);
            if (r.degree() <= 0) continue;
            g = g / r;
            separa_por_grados_ks(std::move(r), lo, hi, G, h, out);
            if (g.degree() > 0 && 2 * g.degree() <= M.degree()) {
                M = g;
                reduce_todo_ks(M, h, G, red);
                // Pasos gigantes que quedan, como mucho: hasta grado deg g / 2.
                const int quedan = (g.degree() / 2 - hi + l - 1) / l;
                preparar(static_cast<std::size_t>(std::max(0, quedan)));
            }
        }
        if (g.degree() > 0) out.emplace_back(g.degree(), g.monic());
        return out;
    }

    // ceil(sqrt(m)) (1 si m <= 1).
    static int raiz_techo(std::size_t m) {
        std::size_t k = 1;
        while (k * k < m) ++k;
        return static_cast<int>(k);
    }

    // Potencias guardadas de Brent-Kung para módulo de grado m (ddf_ks).
    static std::size_t ks_potencias(std::size_t m) {
        const std::size_t k = static_cast<std::size_t>(raiz_techo(m));
        return std::max<std::size_t>(1, std::min(k, kFrobPresupuesto / std::max<std::size_t>(1, m)));
    }

    // comp <- composición con h_l si conviene para `usos` pasos gigantes de L
    // potencias q (si no, vacío: se elevará).
    static void prepara_composer_ks(std::optional<Composer>& comp, const Poly& hL, const Reducer& red,
                                    std::size_t usos, std::size_t L, std::size_t prod_q) {
        const std::size_t m = static_cast<std::size_t>(red.modulus().degree());
        comp.reset();
        if (ks_componer(m, usos, L, prod_q)) comp.emplace(hL, red, ks_potencias(m));
    }

    // I = prod_{i<L} (G - h_i) mod el módulo de red.
    static Poly producto_intervalo_ks(const Poly& G, const std::vector<Poly>& h, std::size_t L, const Reducer& red) {
        Poly I = G - h[0];
        for (std::size_t i = 1; i < L; ++i) I = red.mulmod(I, G - h[i]);
        return I;
    }

    // Cambio al módulo M (divisor del anterior): reduce h y G y rehace red.
    static void reduce_todo_ks(const Poly& M, std::vector<Poly>& h, Poly& G, std::optional<Reducer>& red) {
        for (auto& hh : h) hh = hh % M;
        G = G % M;
        red.emplace(M);
    }

    // ¿Componer (true) o elevar (false) para `usos` pasos de s potencias q, con
    // prod_q productos modulares por potencia?  (Modelo de coste de ddf_ks.)
    static bool ks_componer(std::size_t m, std::size_t usos, std::size_t s, std::size_t prod_q) {
        const std::size_t k = ks_potencias(m);
        const std::size_t c_comp = k + usos * ((m + k - 1) / k + 1);
        const std::size_t c_pot = usos * s * prod_q;
        return c_comp < c_pot;
    }

    // a^{q^s} mod el módulo de red, elevando s veces a q.
    static Poly elevar_q(Poly a, std::size_t s, const BigInt& q, const Reducer& red) {
        for (std::size_t t = 0; t < s; ++t) a = pow_mod(std::move(a), q, red);
        return a;
    }

    // Pasos pequeños h_0..h_L de ddf_ks: h_i = x^{q^i} mod g (h_1 = H1).
    static std::vector<Poly> pasos_pequenos_ks(const Poly& g, const Poly& H1, std::size_t L, const Reducer& red,
                                               const BigInt& q, std::size_t prod_q) {
        std::vector<Poly> h;
        h.reserve(L + 1);
        h.push_back(variable(g.field()) % g);
        h.push_back(H1);
        const std::size_t m = static_cast<std::size_t>(g.degree());
        if (L >= 2 && ks_componer(m, L - 1, 1, prod_q)) {
            const Composer cb(H1, red, ks_potencias(m));
            for (std::size_t i = 2; i <= L; ++i) h.push_back(cb.compose(h.back()));
        } else {
            for (std::size_t i = 2; i <= L; ++i) h.push_back(elevar_q(h.back(), 1, q, red));
        }
        return h;
    }

    // Separa r (producto de los factores de grado en [lo, hi]) por grados
    // crecientes d con gcd(G - h_{hi-d}, r), y añade los factores a out.
    static void separa_por_grados_ks(Poly r, int lo, int hi, const Poly& G, const std::vector<Poly>& h,
                                     std::vector<std::pair<int, Poly>>& out) {
        for (int d = lo; d <= hi && r.degree() > 0; ++d) {
            if (r.degree() < 2 * d) {  // un solo factor, de grado deg r
                out.emplace_back(r.degree(), r.monic());
                return;
            }
            Poly u = gcd((G - h[static_cast<std::size_t>(hi - d)]) % r, r);
            if (u.degree() > 0) {
                out.emplace_back(d, u.monic());
                r = r / u;
            }
        }
        // Con una entrada válida r ya es 1; si no (factores repetidos, fuera
        // de la precondición), se devuelve tal cual.
        if (r.degree() > 0) out.emplace_back(r.degree(), r.monic());
    }

public:

    // Equal-degree factorization: h is a product of distinct monic irreducible
    // factors all of degree r; returns that list of irreducibles.  Works for
    // odd q (the (q^r-1)/2 split) and for q even (the trace split).
    // Precondiciones:
    //   * se comprueban (std::invalid_argument): r >= 1, *this no nulo, de grado
    //     >= 1 y múltiplo de r; también que cada trozo intermedio tenga grado
    //     múltiplo de r (en una ejecución válida siempre lo tiene);
    //   * no se comprueban por coste: que *this sea libre de cuadrados y que
    //     todos sus factores irreducibles tengan grado exactamente r.  Si eso
    //     falla, la división aleatoria puede no encontrar nunca un factor
    //     propio; para que no haya un bucle infinito, tras kMaxSplitAttempts
    //     intentos fallidos se lanza std::invalid_argument.
    std::vector<Poly> equal_degree(int r) const {
        valida_equal_degree(r);
        std::vector<Poly> factors;
        std::vector<Poly> stack;
        stack.push_back(monic());
        std::optional<Poly> Hq;  // fase 9: x^q mod *this (ver edf_con_frobenius), si hace falta
        while (!stack.empty()) {
            Poly g = std::move(stack.back());
            stack.pop_back();
            if (g.degree() <= 0) continue;
            if (g.degree() == r) { factors.push_back(g.monic()); continue; }
            if (g.degree() % r != 0)
                throw std::invalid_argument(
                    "equal_degree: la entrada no es producto de irreducibles distintos de grado r");
            const Poly* hq = nullptr;
            if (edf_con_frobenius(g, r, degree())) {
                // g divide a *this: (x^q mod *this) mod g = x^q mod g.
                if (!Hq) Hq = pow_mod(variable(*K_), K_->cardinality(), *this);
                hq = &*Hq;
            }
            Poly d = equal_degree_split(g, r, hq);
            stack.push_back(d);
            stack.push_back(g / d);
        }
        return factors;
    }

    // Largest e with u^e | *this.  Port of multiplicidad_*.
    // Precondiciones (std::invalid_argument si no se cumplen): u de grado >= 1
    // (con u constante no nula u^e divide siempre: el bucle no terminaba; u = 0
    // no divide) y *this no nulo (u^e divide a 0 para todo e: multiplicidad
    // infinita).
    int multiplicity(const Poly& u) const {
        require_same_field(u);
        if (u.degree() < 1)
            throw std::invalid_argument("multiplicity: el divisor debe tener grado >= 1");
        if (is_zero())
            throw std::invalid_argument("multiplicity: la multiplicidad en el polinomio cero es infinita");
        int e = 0;
        Poly f = *this;
        while (!f.is_zero()) {
            auto [q, r] = f.divmod(u);
            if (!r.is_zero()) break;
            ++e;
            f = std::move(q);
        }
        return e;
    }

    // Full Cantor-Zassenhaus factorization into monic irreducibles with
    // multiplicities, plus the leading coefficient (the field unit).
    // Los factores se devuelven en ORDEN CANÓNICO (ver canonical_less): por
    // grado ascendente y, a igual grado, por coeficientes de mayor a menor
    // grado.  El algoritmo no cambia; solo se ordena el resultado al final.
    Factorization factor() const {
        if (is_zero()) throw std::domain_error("cannot factor the zero polynomial");
        Factorization F;
        F.leading = lead();
        if (degree() == 0) return F;

        Poly g = radical();
        std::vector<Poly> irreducibles;
        for (auto& [d, prod] : g.distinct_degree()) {
            auto part = prod.equal_degree(d);
            irreducibles.insert(irreducibles.end(), part.begin(), part.end());
        }
        // Fase 13: multiplicidades a partir del cofactor.  g es el producto de
        // los factores irreducibles distintos, cada uno una vez, así que
        // w = f / g = c·∏ u^(e-1) y la multiplicidad de u en f es 1 más su
        // multiplicidad en w.  Antes se dividía f entero por cada factor (al
        // menos dos divisiones de grado completo por factor); w suele ser una
        // constante (f libre de cuadrados: no se divide nada) o de grado
        // pequeño.  Las multiplicidades son las mismas.
        if (g.degree() == degree()) {
            for (auto& u : irreducibles) F.factors.emplace_back(u, 1);
        } else {
#ifdef ALCP_MULTIPLICIDAD_ORIGINAL  // solo para medir: la división de f por cada factor
            for (auto& u : irreducibles) F.factors.emplace_back(u, multiplicity(u));
#else
            const Poly w = *this / g;
            for (auto& u : irreducibles)
                F.factors.emplace_back(u, u.degree() <= w.degree() ? 1 + w.multiplicity(u) : 1);
#endif
        }
        std::sort(F.factors.begin(), F.factors.end(),
                  [](const std::pair<Poly, int>& a, const std::pair<Poly, int>& b) {
                      return canonical_less(a.first, b.first);
                  });
        return F;
    }

    // Orden canónico entre polinomios: primero el grado (ascendente); a igual
    // grado, se comparan los coeficientes desde el de mayor grado hasta el
    // término independiente con operator< de Elem (BigInt en F_p; en F_q,
    // std::vector<BigInt>, comparación lexicográfica de sus coordenadas).
    // Es un orden estricto débil; no comprueba el cuerpo.
    // Fase 11: un cuerpo cuyo Elem no guarda el representante canónico
    // (FpN<3> y FpN<4>, en forma de Montgomery) da el orden con K.menor(a, b),
    // que compara los representantes; el resultado es el mismo orden.
    static bool canonical_less(const Poly& a, const Poly& b) {
        if (a.degree() != b.degree()) return a.degree() < b.degree();
        for (std::size_t i = a.c_.size(); i-- > 0; ) {
            if constexpr (requires(const Field& K, const Elem& x) { { K.menor(x, x) } -> std::convertible_to<bool>; }) {
                if (a.K_->menor(a.c_[i], b.c_[i])) return true;
                if (a.K_->menor(b.c_[i], a.c_[i])) return false;
            } else {
                if (a.c_[i] < b.c_[i]) return true;
                if (b.c_[i] < a.c_[i]) return false;
            }
        }
        return false;
    }

    // ---- formatting --------------------------------------------------------
    std::string to_string(const std::string& var = "x") const {
        if (is_zero()) return "0";
        std::string s;
        bool first = true;
        for (std::size_t i = 0; i < c_.size(); ++i) {
            if (K_->is_zero(c_[i])) continue;
            if (!first) s += " + ";
            first = false;
            std::string cs = "(" + K_->to_string(c_[i]) + ")";
            if (i == 0) s += cs;
            else if (i == 1) s += cs + "*" + var;
            else s += cs + "*" + var + "^" + std::to_string(i);
        }
        return s;
    }

private:
    // Precondiciones comprobables de equal_degree (lanza std::invalid_argument).
    void valida_equal_degree(int r) const {
        if (r < 1)
            throw std::invalid_argument("equal_degree: r debe ser >= 1");
        if (is_zero())
            throw std::invalid_argument("equal_degree: el polinomio cero no se puede factorizar");
        if (degree() < 1)
            throw std::invalid_argument("equal_degree: se requiere un polinomio de grado >= 1");
        if (degree() % r != 0)
            throw std::invalid_argument("equal_degree: el grado debe ser múltiplo de r");
    }

    const Field* K_;
    std::vector<Elem> c_;

    void trim() {
        while (!c_.empty() && K_->is_zero(c_.back())) c_.pop_back();
    }

    // Comprobación de cuerpo común.  Camino rápido: el mismo objeto (una
    // comparación de punteros); si no, mismos parámetros (same_field).
    void require_same_field(const Poly& o) const {
        if (K_ != o.K_ && !detail::fields_match(*K_, *o.K_)) [[unlikely]]
            throw std::invalid_argument("polinomios sobre cuerpos distintos");
    }

    // En radical(), el paso de x^p a x exige recorrer los coeficientes de p en
    // p.  Si p no cabe en unsigned long (32 bits en Windows) esa rama solo se
    // alcanzaría con grado >= p, imposible en memoria; se protege igualmente
    // para no entrar nunca en un bucle con paso 0.
    static void require_pth_step(unsigned long pu) {
        if (pu == 0)
            throw std::length_error("radical: característica demasiado grande para la rama f(x) = g(x^p)");
    }

    // coefficients [lo, hi) as a polynomial (drops the x^lo..x^{hi-1} window down to x^0).
    // ---- Umbrales de despacho Auto ------------------------------------------
    // ¿Conviene la FFT (supuesto que cabe) para un producto de operandos con
    // `small` y `large` coeficientes (L = small + large - 1)?  Depende de la
    // implementación de la NTT del cuerpo y, sobre todo, del operando MENOR:
    // con uno diminuto (p. ej. q·x1 en gcd_ext, con q de grado 1) el escolar
    // cuesta O(large) y la FFT O(L log L).  Calibrado con medidas en Zen 3
    // (g++ 15.2 -O3, GMP 6.3) de escolar/Karatsuba/FFT en una rejilla de
    // tamaños sobre F_998244353, el r de 255 bits de BLS12-381 y
    // F_((2^61-1)^2):
    //   * Word (F_p, p < 2^62): la FFT gana desde L = 2-4 en todos los casos.
    //   * Limb (F_p, p >= 2^62): FFT si small >= 16, o small >= 8 y L <= 128.
    //   * Generic (F_q y resto): FFT si small >= 64, o small >= 32 y
    //     large <= 2·small; con small <= 16 la FFT era hasta 10-20x más lenta.
    //   * Fp64 (elementos en palabras de máquina, NTT en palabras): el escolar
    //     con acumulación perezosa de 128 bits es tan barato que la FFT solo
    //     gana con small >= 128, o con small >= 64 y large <= 4·small.
    //     Fase 5: recalibrado tras las mariposas perezosas
    //     (bench/calibra_ntt_kronecker.cpp, entradas variadas): con 48
    //     coeficientes el escolar aún gana (5,4 frente a 6,8 µs); con 64 gana
    //     la NTT (7,1 frente a 9,6 µs).
    //   * FpN2 (fase 7, p de 2 palabras): no tiene NTT especializada y la
    //     genérica (mariposas con K.mul) pierde con el escolar o Karatsuba por
    //     debajo de 128 coeficientes (64: 40 frente a 19 µs) y con Kronecker
    //     desde 128 (que prefer_kronecker elige antes): nunca se prefiere.  La
    //     regla «original» de mul sigue construyendo las tablas cuando toca,
    //     así que el generador se consume igual.
    static bool prefer_fft(const Field& K, std::size_t small, std::size_t large, std::size_t L) {
        if constexpr (detail::es_fpn_v<Field>) {
            (void)K; (void)small; (void)large; (void)L;
            return false;
        } else if constexpr (fft::NativeWordField<Field>) {
            (void)K; (void)L;
            return small >= 128 || (small >= 64 && large <= 4 * small);
        }
        return prefer_fft_backend(K, small, large, L);
    }

    // Fp y F_q: según el motor de transformadas del cuerpo.
    static bool prefer_fft_backend(const Field& K, std::size_t small, std::size_t large, std::size_t L) {
        switch (fft::backend(K)) {
            case fft::Backend::Word: return L >= 4;
            case fft::Backend::Limb: return small >= 16 || (small >= 8 && L <= 128);
            case fft::Backend::Generic:
            default: return small >= 64 || (small >= 32 && large <= 2 * small);
        }
    }

    // Fase 7: ¿construiría Poly<Fp>::mul (regla Auto) las tablas FFT de un
    // cuerpo F_p con la caché vacía para este producto?  Poly<FpN2> reproduce
    // esa decisión para consumir el generador igual que Fp.  En Fp:
    //   * use_fft = can_fft && prefer_fft con el backend de Fp (Word si
    //     p < 2^62, Limb si no), anulado con la caché vacía si !old_fft;
    //   * si old_fft && !use_fft, se piden las tablas sin usarlas;
    //   * si use_fft, la FFT se usa (y pide las tablas) salvo que gane
    //     Kronecker, que en Fp (elementos BigInt) es siempre con small >= 32.
    // (Medido: sin esto, un producto 40x40 en frío en F_998244353 pedía la
    // raíz con FpN2 y no con Fp.)
    static bool pide_raiz_como_fp(const Field& K, std::size_t small, std::size_t large, std::size_t L, bool can_fft,
                                  bool old_fft) {
        (void)large;
        const bool use = can_fft && old_fft && fft_como_fp(K, small, L);  // con la caché vacía, no
        if (old_fft && !use) return true;
        return use && small < 32;
    }

    // prefer_fft de Poly<Fp> con su backend: Word si p < 2^62, Limb (p impar) si no.
    static bool fft_como_fp(const Field& K, std::size_t small, std::size_t L) {
        if (mpz_sizeinbase(K.characteristic().get_mpz_t(), 2) <= fft::word::kMaxBits) return L >= 4;
        return small >= 16 || (small >= 8 && L <= 128);
    }

    // ---- Frobenius (fase 4, nivel B) ----------------------------------------
    // Productos modulares por paso de pow_mod a partir de los cuales Auto
    // considera la composición modular, y número máximo de coeficientes
    // guardados en las potencias de H_1 (k·n); calibrado con
    // bench/calibra_frobenius.cpp.
    // La composición ganó en todos los cuerpos medidos con entradas irreducibles
    // (de 1,2x con q = 2 a 19x con q = 2^61 - 1), así que el mínimo es 2.
    static constexpr std::size_t kFrobMinProductos = 2;
    // Fase 8: FqTab (Elem = uint32_t) usa el de Fp64, 2^22, comprobado con
    // bench/calibra_fqtab.cpp (is_irreducible de un irreducible, 2 tandas
    // intercaladas, con carga): 2^18 da lo mismo (F_256 grado 800: 0,92x;
    // F_(2^12): 1,04x; F_(3^7) y F_(7^4) grado 600: 1,00x) y 2^16 es peor
    // (0,62-0,80x).  Sin diferencia clara: no se cambia.
    static constexpr std::size_t kFrobPresupuesto = std::is_arithmetic_v<Elem> ? (std::size_t{1} << 22)
                                                                             : (std::size_t{1} << 18);

    // ---- DDF de Kaltofen-Shoup (fase 5) ---------------------------------------
    // ¿ddf_ks para grado n?  Calibrado con bench/calibra_ddf.cpp (Zen 3, un
    // hilo, partes libres de cuadrados de polinomios aleatorios): gana desde
    // grado 40 (1,6x a 5,9x) en F_101, F_998244353, F_(2^61-1), F_9 y
    // F_(2^127-1).  Con q diminuto (F_2, F_3, F_4) cada paso de Frobenius del
    // original es casi un solo cuadrado y KS solo gana desde grado ~300
    // (F_2: 0,6x en 48-96, 1,13x en 300, 2,65x en 600).  El mínimo debe ser
    // >= 33 (ver distinct_degree sobre el generador aleatorio).
#ifdef ALCP_DDF_KS_MIN
    static constexpr int kDdfKsMin = ALCP_DDF_KS_MIN < 33 ? 33 : ALCP_DDF_KS_MIN;  // solo para calibrar
    static constexpr int kDdfKsMinQPequeno = kDdfKsMin;
#else
    static constexpr int kDdfKsMin = 40;
    static constexpr int kDdfKsMinQPequeno = 256;
#endif
    static bool usar_ddf_ks(const Field& K, int n) {
        if (n < kDdfKsMin) return false;
        const BigInt q = K.cardinality();
        const std::size_t prod_q = mpz_sizeinbase(q.get_mpz_t(), 2) + mpz_popcount(q.get_mpz_t()) - 1;
        return prod_q >= 4 || n >= kDdfKsMinQPequeno;
    }

    // ---- Half-GCD (fase 4, nivel B) ------------------------------------------
    // Por debajo de este grado, la recursión de hgcd usa los pasos clásicos.
    // Fp64 (fase 5): 256, con el caso base en sitio (calibra_hgcd.cpp con
    // -DALCP_HGCD_MIN=128/256/512: 256 da el mejor compromiso).
#ifdef ALCP_HGCD_MIN
    static constexpr std::size_t kHgcdMin = ALCP_HGCD_MIN;  // solo para calibrar
#else
    static constexpr std::size_t kHgcdMin = fft::NativeWordField<Field> ? 256 : 128;
#endif
    // Fase 7 (Fp64): ¿hay NTT para el half-GCD sin tocar el generador?  Si el
    // cuerpo admite transformadas de 2048 (las de F_7681 o F_193 se quedan
    // cortas y casi todo iría por Karatsuba).  Con la propuesta 3d ya no hace
    // falta que la caché FFT tenga tablas (fft::tablas_sin_rng).
    static bool hgcd_con_ntt(const Field& K) { return ntt_sin_rng(K, 2048); }
    // Fase 6: en Fp64, una vez que gcd_ext ha entrado en half-GCD, sigue con
    // hgcd mientras el grado sea >= este valor y termina con el Euclides
    // extendido en sitio (cola_ext_w).
    // Fase 7: recalibrado con V3e (bench/calibra_hgcd.cpp -DSOLO_FP64
    // -DALCP_HGCD_UMBRAL=U -DALCP_HGCD_COLA=U, U = 128/256/512/1024; ver
    // umbral_hgcd): 256 con NTT o p < 2^16 y 512 en el resto.
    static std::size_t umbral_cola_ext(const Field& K) {
#ifdef ALCP_HGCD_COLA
        (void)K;
        return ALCP_HGCD_COLA;  // solo para calibrar (bench/calibra_hgcd.cpp)
#else
        if constexpr (fft::NativeWordField<Field>) {
            if (hgcd_con_ntt(K) || mpz_sizeinbase(K.characteristic().get_mpz_t(), 2) <= 16) return 256;
            return 512;
        } else {
            return std::max(kHgcdMin, umbral_hgcd(K, true) / 4);
        }
#endif
    }
    // Fase 7 (Fp64): gcd sigue con hgcd mientras el grado sea >= este valor y
    // termina con el Euclides clásico en sitio: la mitad del umbral de entrada
    // (con NTT, 480; el barrido daba 1,07-1,12x a grado 1000 con 256 y 512).
    // Con ALCP_HGCD_UMBRAL, el mismo valor (así se calibró).
    // Fase 9: con los umbrales recalibrados (ver umbral_hgcd), el propio
    // umbral de entrada.  Ese umbral es ya el menor grado en que UN nivel de
    // half-GCD gana al clásico (bench/calibra_hgcd_nivel.cpp), así que por
    // debajo de él otro nivel pierde.  Sin AVX2 y con p < 2^31, donde siguen
    // los umbrales de la fase 7, la mitad, como entonces.
    static std::size_t umbral_sigue_gcd(const Field& K) {
#ifdef ALCP_HGCD_UMBRAL
        (void)K;
        return ALCP_HGCD_UMBRAL;
#else
        if constexpr (fft::NativeWordField<Field>) {
            const euclides::W p = K.modulus64();
            if (p >= (euclides::W(1) << 31) || euclides::usa_avx2(p)) return umbral_hgcd(K, false);
        }
        return std::max(kHgcdMin, umbral_hgcd(K, false) / 2);
#endif
    }
    // Grado a partir del cual gcd (ext = false) o gcd_ext (ext = true) usan
    // half-GCD.  Medido con bench/calibra_hgcd.cpp (Zen 3, entradas variadas):
    // gcd_ext gana antes porque el clásico también arrastra los cofactores.
    //   * Fp64, fase 7 (half-GCD V3e: restos, NTT reutilizada y envoltura).
    //     Barrido con -DSOLO_FP64 -DALCP_HGCD_UMBRAL=U -DALCP_HGCD_COLA=U,
    //     U = 128/256/512/1024, grados 128-8192, CON CARGA (otros procesos
    //     midiendo a la vez; cifras orientativas):
    //     - con NTT (caché llena; F_998244353, F_(29·2^57+1), F_65537):
    //       gcd 960 / ext 256.  gcd: con U = 512, 0,91-0,95x a 768 y
    //       1,05-1,12x a 1000, 1,5-1,66x a 2048, 2,35-2,6x a 4096 y 4,2-4,6x
    //       a 8192.  ext: con U = 256, 1,3-1,4x ya a 256, 2,4-3,1x a 1000 y
    //       ~10x a 8192 (el clásico arrastra los dos cofactores).
    //     - sin NTT y p < 2^16 (F_101; productos de Karatsuba): 768 / 256
    //       (gcd 1,15-1,19x a 768; ext 1,6x a 256).
    //     - sin NTT y p >= 2^16 (F_(2^61-1)): gcd sigue sin ganar hasta 8192
    //       (1,3x; 0,85-0,89x a 4096) y ext gana desde 1024 (1,2x; 2,8x a
    //       8192): 8192 / 1024.  Para 2^16 <= p < 2^32 sin NTT no se midió:
    //       se dejan 4096 / 1024, entre ambos.
    //     Desde la propuesta 3d, los valores «con NTT» se usan aunque la caché
    //     esté vacía (gcd_ext en frío sigue yendo al clásico; ver gcd_ext).
    //     Fase 5: 2048 / 1024, 4096 / 2048 y 8192 / 4096 según p.
    //     Fase 7, tras el resto fusionado de euclides::resto (el clásico es
    //     1,4-1,6x más rápido con p < 2^31): con NTT, gcd pierde a 1280 y 1536
    //     (0,81-0,90x) y gana desde 2048 (1,13-1,17x): 1792
    //     (bench/results/fase7/calibra_hgcd.txt).  Con p < 2^16 sin NTT (F_101)
    //     sigue ganando desde 768 (1,06x; 1,10x a 1000): no cambia.
    //   * Fp con GMP: 384 / 128.   * F_q: 384 / 192.   * FpN2 (fase 7): 4096 / 768.
    //     (Fase 10: los de gcd de estos cuerpos se recalibraron con el Euclides
    //     en sitio; ver cada rama más abajo.)
    static constexpr std::size_t kHgcdNunca = std::size_t(1) << 30;  // umbral que ningún grado alcanza
    static std::size_t umbral_hgcd(const Field& K, bool ext) {
#ifdef ALCP_HGCD_UMBRAL
        (void)K; (void)ext;
        return ALCP_HGCD_UMBRAL;  // solo para calibrar (bench/calibra_hgcd.cpp)
#endif
        if constexpr (fft::NativeWordField<Field>) {
            return umbral_hgcd_palabra(K, ext);
        } else if constexpr (std::is_same_v<Elem, BigInt>) {
            // Fase 10 (gcd): con el Euclides en sitio, un nivel de half-GCD
            // gana desde 640 (bench/calibra_hgcd_nivel.cpp -DOTROS_CUERPOS,
            // clásico / un nivel; p de 30, 127 y 255 bits): 384 0,76x; 512
            // 0,82x; 640 1,01-1,07x; 768 1,08-1,14x; 1024 1,2x; 2048 1,7-1,8x.
            // Fase 12 (gcd_ext, con el clásico en sitio; -DEXT_OTROS, p de 30,
            // 255 y 521 bits): 128 0,83-0,91x; 256 0,93-1,00x; 384 1,00-1,08x;
            // 512 1,10-1,19x; 768 1,23-1,32x.  Antes, 128.
            (void)K;
            return ext ? 384 : 640;
        } else if constexpr (detail::es_fpn_v<Field>) {
            // Fase 7 (F_(2^127-1), con carga, half-GCD forzado frente al
            // clásico): gcd no gana hasta 2048 (44,9 frente a 48,8 ms);
            // gcd_ext gana desde 768 (19,8 frente a 15,9 ms; 2048: 2,0x).
            // Fase 10 (gcd, F_(2^127-1), en serie): 1024 0,74x; 2048 1,01x;
            // 3072 1,28x; 4096 1,43x; 8192 1,97x; 16384 2,5x.
            // Fase 11, FpN<3> y FpN<4> (calibra_hgcd_nivel.cpp -DOTROS_CUERPOS
            // -DSOLO_FPN, p de 192 y 255 bits): los mismos umbrales valen.
            // gcd: 1024 0,74-0,80x; 2048 1,03-1,13x; 4096 1,47-1,57x.
            // gcd_ext: 512 0,95-0,96x; 1024 1,06-1,08x; 2048 1,24-1,25x.
            // Fase 12 (gcd_ext con el clásico en sitio): F_(2^127-1), 768
            // 0,97x y 1024 1,03x; FpN<4>, 768 1,03x y 1024 1,10x.  Se deja.
            (void)K;
            return ext ? 768 : 2048;
        } else {
            return umbral_hgcd_extension(K, ext);
        }
    }

    static std::size_t umbral_hgcd_palabra(const Field& K, bool ext) {
        const std::size_t bits = mpz_sizeinbase(K.characteristic().get_mpz_t(), 2);
        if (ext) return hgcd_con_ntt(K) || bits <= 16 ? 256 : 1024;  // gcd_ext: sin cambios desde la fase 7
        return umbral_gcd_palabra(K, bits);
    }

        // gcd, fase 9.  El Euclides clásico es mucho más rápido que cuando
        // se fijaron los umbrales (filas AVX2 de la fase 8 con p < 2^31 y
        // paso sin inversión de la fase 9) y el half-GCD no ha cambiado.
        // bench/calibra_hgcd_nivel.cpp (Zen 3, en serie; clásico / un nivel
        // de half-GCD seguido del clásico, grados n y n - 1):
        //      n          1024 1536 2048 3072 4096 6144 8192 12288 16384
        //   con NTT:
        //   F_998244353   0,49 0,45 0,58 0,57 0,77 0,79 1,09 1,10 1,58
        //   F_65537       0,50 0,48 0,61 0,55 0,90 0,81 1,12 1,16 1,66
        //   F_(29·2^57+1) 1,12 1,25 1,47 1,55 1,89 2,05 2,45 2,55 2,82
        //   sin NTT:
        //   F_101         0,65 0,83 0,77 0,95 1,03 1,24 1,35 1,64 1,70
        //   F_65521       0,53 0,63 0,59 0,69 0,75 0,90 1,00 1,20 1,34
        //   F_1048573     0,49 0,56 0,53 0,60 0,67 0,79 0,88 1,05 1,17
        //   F_(2^31-1)    0,38 0,41 0,39 0,42 0,50 0,56 0,69 0,74 0,90
        //   F_4294967311  0,69 0,75 0,86 0,98 1,20 1,38 1,57 1,88 2,01
        //   F_(2^61-1)    0,65 0,70 0,77 0,83 0,95 1,10 1,25 1,43 1,67
        // Es decir, con los umbrales anteriores (1792 con NTT, 768 con p <
        // 2^16) gcd era hasta 2 veces MÁS LENTO que el clásico entre esos
        // grados y los nuevos.  Umbral: el primer grado en que gana.  Con
        // p < 2^31 sin NTT crece con los bits de p (los huecos de
        // Kronecker): 4096 hasta 8 bits, 8192 hasta 16, 12288 hasta 20 y
        // 24576 (extrapolado) hasta 31.  Con p >= 2^31 el clásico usa las
        // filas escalares: 1024 con NTT (no se midió por debajo); sin NTT,
        // 4096 hasta 48 bits y 6144 por encima.
    static std::size_t umbral_gcd_palabra(const Field& K, std::size_t bits) {
        const euclides::W p = K.modulus64();
        const bool ntt = hgcd_con_ntt(K);
        if (p >= (euclides::W(1) << 31)) return ntt ? 1024 : (bits <= 48 ? 4096 : 6144);
        // Sin AVX2 el clásico es el de la fase 7: sus umbrales (no se han
        // vuelto a medir con el paso sin inversión).
        if (!euclides::usa_avx2(p)) return ntt ? 1792 : (bits <= 16 ? 768 : 4096);
        return umbral_gcd_avx2(ntt, bits);
    }

    // p < 2^31 con las filas AVX2 del Euclides clásico.
    static constexpr std::size_t umbral_gcd_avx2(bool ntt, std::size_t bits) {
        if (ntt) return 8192;
        if (bits <= 8) return 4096;
        if (bits <= 16) return 8192;
        return bits <= 20 ? 12288 : 24576;
    }

    // F_q (Fq64, FqTab, FqSwar, Fq y FqN).
    static std::size_t umbral_hgcd_extension(const Field& K, bool ext) {
        if (ext) {
            // Fase 12 (gcd_ext con el clásico en sitio; -DEXT_OTROS).  Antes
            // 192 en todos estos cuerpos (heredado, sin medir en FqTab).
            //   FqTab (F_256 y F_(7^4)): 192 0,58-0,62x; 512 0,68-0,76x;
            //     1024 0,78-0,79x; 2048 0,86-0,95x; 4096 1,15x (F_256).
            //   FqSwar (F_(3^30)): 128 1,01x; 192 1,07x; 256 1,14x.
            //   Fq64 con p pequeño (F_9): 128 0,96x; 192 1,02x; 256 1,10x.
            //   Fq64 con p grande (F_((2^61-1)^2)): 256 0,89x; 384 0,99x;
            //     512 1,05x; 768 1,15x.
            if constexpr (kRepresentaFq64) {
                (void)K;
                return 4096;
            } else if constexpr (requires(std::size_t m) { K.kronecker16(m); }) {
                (void)K;
                return 192;
            } else {
                return mpz_sizeinbase(K.characteristic().get_mpz_t(), 2) <= 32 ? 192 : 512;
            }
        }
        // Fase 10 (gcd), mismo barrido:
        //   FqTab: el half-GCD no gana en ningún grado medido (F_256 y
        //     F_(7^4), de 256 a 16384: 0,22-0,67x, salvo F_256 en 8192,
        //     0,99x).  Con el umbral anterior, 384, gcd era unas 3 veces
        //     más lento que el clásico desde ese grado.  No se usa.
        //   Fq64 con p pequeño (F_9): 384 1,05x; 512 1,16x; 1024 1,7x.
        //   Fq64 con p grande (F_((2^61-1)^2)): 768 0,96x; 1024 1,07x;
        //     2048 1,5x.   FqSwar (F_(3^30)): 256 0,93x; 384 1,17x.
        if constexpr (kRepresentaFq64) {
            (void)K;
            return kHgcdNunca;
        } else if constexpr (requires(std::size_t m) { K.kronecker16(m); }) {
            (void)K;
            return 384;
        } else {
            return mpz_sizeinbase(K.characteristic().get_mpz_t(), 2) <= 32 ? 384 : 1024;
        }
    }

    // Matriz 2x2 de polinomios [[m00, m01], [m10, m11]].
    struct Mat2 { Poly m00, m01, m10, m11; };
    static Mat2 identidad(const Field& K) { return {one(K), zero(K), zero(K), one(K)}; }
    // A·B.  Los productos no calculan la raíz de la FFT (mul_no_rng): el gcd
    // original no multiplicaba y no debe consumir el generador aleatorio.
    static Mat2 mul_mat(const Mat2& A, const Mat2& B) {
        return {A.m00.mul_no_rng(B.m00) + A.m01.mul_no_rng(B.m10), A.m00.mul_no_rng(B.m01) + A.m01.mul_no_rng(B.m11),
                A.m10.mul_no_rng(B.m00) + A.m11.mul_no_rng(B.m10), A.m10.mul_no_rng(B.m01) + A.m11.mul_no_rng(B.m11)};
    }
    // (a, b) <- M·(a, b)
    static void aplicar(const Mat2& M, Poly& a, Poly& b) {
        Poly na = M.m00.mul_no_rng(a) + M.m01.mul_no_rng(b);
        Poly nb = M.m10.mul_no_rng(a) + M.m11.mul_no_rng(b);
        a = std::move(na);
        b = std::move(nb);
    }
    // Paso de Euclides (a, b) <- (b, a mod b) acumulado en M: M <- [[0, 1], [1, -q]]·M,
    // es decir, M' = [[M10, M11], [M00 - q·M10, M01 - q·M11]] (2 productos por q,
    // que suele ser de grado 1, en lugar de un producto de matrices completo).
    static void paso(Poly& a, Poly& b, Mat2& M) {
        auto [q, r] = a.divmod(b);
        a = std::move(b);
        b = std::move(r);
        Poly n10 = M.m00 - q.mul_no_rng(M.m10);
        Poly n11 = M.m01 - q.mul_no_rng(M.m11);
        M.m00 = std::move(M.m10);
        M.m01 = std::move(M.m11);
        M.m10 = std::move(n10);
        M.m11 = std::move(n11);
    }
    // Cola de gcd_ext en Fp64 (fase 6).  Con (r0, r1) = M·(a, b), el Euclides
    // extendido en sitio da g = x'·r0 + y'·r1 (ya normalizados por el inverso
    // del coeficiente principal), luego g = (x'·m00 + y'·m10)·a +
    // (x'·m01 + y'·m11)·b.  La sucesión de cocientes es la misma que la del
    // clásico, así que g, x e y son idénticos a los de gcd_ext_classic.
    // Solo se llega aquí con la caché FFT llena o sin FFT posible (gcd_ext va
    // al clásico en frío), y ni la cola ni mul_no_rng consumen el generador.
    static ExtGcd cola_ext_w(const Poly& r0, const Poly& r1, const Mat2& M) {
        ExtGcd t = gcd_ext_classic_w(r0, r1);
        if (t.g.is_zero()) return t;
        return {std::move(t.g), t.x.mul_no_rng(M.m00) + t.y.mul_no_rng(M.m10),
                t.x.mul_no_rng(M.m01) + t.y.mul_no_rng(M.m11)};
    }
    // Resultado de hgcd_rem_w: la matriz M y los restos (A, B) = M·(a, b).
    struct HgcdRes { Mat2 M; Poly A, B; };
    // Caso base de hgcd en Fp64 (fase 5): los pasos clásicos de `paso`, con el
    // resto y la matriz acumulada en vectores de palabras (ver euclides::).
    // Fase 7: devuelve también los restos, que ya están calculados.
    static HgcdRes hgcd_base_w(const Poly& a, const Poly& b, int m) {
        using euclides::W;
        const Field& K = a.field();
        const W p = K.modulus64();
        std::vector<W> A(a.c_.begin(), a.c_.end()), B(b.c_.begin(), b.c_.end()), Q;
        int da = a.degree(), db = b.degree();
        std::vector<W> m00{1}, m01, m10, m11{1};
        while (db >= m) {
            const int dr = paso_w(K, A, da, B, db, &Q);
            std::swap(A, B);
            da = db;
            db = dr;
            while (!Q.empty() && Q.back() == 0) Q.pop_back();
            std::vector<W> n10 = euclides::menos_producto(m00, Q, m10, p);
            std::vector<W> n11 = euclides::menos_producto(m01, Q, m11, p);
            m00 = std::move(m10);
            m01 = std::move(m11);
            m10 = std::move(n10);
            m11 = std::move(n11);
        }
        A.resize(static_cast<std::size_t>(da + 1));  // (da, db = -1 dejan vacío = 0)
        B.resize(static_cast<std::size_t>(db + 1));
        auto P = [&](std::vector<W>& v) { return Poly(K, std::vector<Elem>(std::move(v))); };
        return {{P(m00), P(m01), P(m10), P(m11)}, P(A), P(B)};
    }

    // ---- Half-GCD «V3e» en Fp64 (fase 7) ------------------------------------
    // Productos de matrices con la NTT en palabras (ver namespace hgcdw), con
    // las tablas de fft::tablas_sin_rng (no consume el generador).  Si no hay
    // NTT del tamaño necesario, los productos de siempre (mul_no_rng).
    static std::size_t max_ent(const Mat2& M) {
        return std::max({M.m00.c_.size(), M.m01.c_.size(), M.m10.c_.size(), M.m11.c_.size()});
    }
    // (a, b) <- M·(a, b): 6 transformadas directas y 2 inversas (antes 12).
    static void aplicar_w(const Mat2& M, Poly& a, Poly& b) {
        using hgcdw::lprod;
        const Field& K = a.field();
        const std::size_t L =
            std::max({lprod(M.m00.c_, a.c_), lprod(M.m01.c_, b.c_), lprod(M.m10.c_, a.c_), lprod(M.m11.c_, b.c_)});
        if (L == 0 || max_ent(M) < medio::kMin || !ntt_sin_rng(K, L)) {
            aplicar(M, a, b);
            return;
        }
        const unsigned long k = hgcdw::elige_k(L);
        const std::size_t n = std::size_t(1) << k;
        const auto tp = fft::tablas_sin_rng(K, k);  // no consume el generador
        const auto& t = *tp;
        const euclides::W p = K.modulus64();
        const auto fa = hgcdw::directa(t, a.c_, n, p), fb = hgcdw::directa(t, b.c_, n, p);
        const auto f00 = hgcdw::directa(t, M.m00.c_, n, p), f01 = hgcdw::directa(t, M.m01.c_, n, p);
        const auto f10 = hgcdw::directa(t, M.m10.c_, n, p), f11 = hgcdw::directa(t, M.m11.c_, n, p);
        medio::Esp na, nb;
        hgcdw::fma2(t, na, f00, fa, f01, fb, p);
        hgcdw::fma2(t, nb, f10, fa, f11, fb, p);
        Poly ra(K, hgcdw::final_(t, na, M.m00.c_, a.c_, M.m01.c_, b.c_, p));
        Poly rb(K, hgcdw::final_(t, nb, M.m10.c_, a.c_, M.m11.c_, b.c_, p));
        a = std::move(ra);
        b = std::move(rb);
    }
    // A·B con las transformadas reutilizadas: 8 directas y 4 inversas (antes 24).
    // Strassen-Winograd (7 productos) se midió 1,2x MÁS lento y se descartó.
    static Mat2 mul_mat_w(const Mat2& A, const Mat2& B) {
        using hgcdw::lprod;
        const Field& K = A.m00.field();
        if (std::max(max_ent(A), max_ent(B)) < medio::kMin || !ntt_sin_rng(K, max_ent(A) + max_ent(B)))
            return mul_mat(A, B);
        const std::size_t L = std::max({lprod(A.m00.c_, B.m00.c_), lprod(A.m01.c_, B.m10.c_), lprod(A.m00.c_, B.m01.c_),
                                        lprod(A.m01.c_, B.m11.c_), lprod(A.m10.c_, B.m00.c_), lprod(A.m11.c_, B.m10.c_),
                                        lprod(A.m10.c_, B.m01.c_), lprod(A.m11.c_, B.m11.c_)});
        if (L < 2) return mul_mat(A, B);
        const unsigned long k = hgcdw::elige_k(L);
        const std::size_t n = std::size_t(1) << k;
        const auto tp = fft::tablas_sin_rng(K, k);  // no consume el generador
        const auto& t = *tp;
        const euclides::W p = K.modulus64();
        const auto a00 = hgcdw::directa(t, A.m00.c_, n, p), a01 = hgcdw::directa(t, A.m01.c_, n, p);
        const auto a10 = hgcdw::directa(t, A.m10.c_, n, p), a11 = hgcdw::directa(t, A.m11.c_, n, p);
        const auto b00 = hgcdw::directa(t, B.m00.c_, n, p), b01 = hgcdw::directa(t, B.m01.c_, n, p);
        const auto b10 = hgcdw::directa(t, B.m10.c_, n, p), b11 = hgcdw::directa(t, B.m11.c_, n, p);
        medio::Esp c00, c01, c10, c11;
        hgcdw::fma2(t, c00, a00, b00, a01, b10, p);
        hgcdw::fma2(t, c01, a00, b01, a01, b11, p);
        hgcdw::fma2(t, c10, a10, b00, a11, b10, p);
        hgcdw::fma2(t, c11, a10, b01, a11, b11, p);
        return {Poly(K, hgcdw::final_(t, c00, A.m00.c_, B.m00.c_, A.m01.c_, B.m10.c_, p)),
                Poly(K, hgcdw::final_(t, c01, A.m00.c_, B.m01.c_, A.m01.c_, B.m11.c_, p)),
                Poly(K, hgcdw::final_(t, c10, A.m10.c_, B.m00.c_, A.m11.c_, B.m10.c_, p)),
                Poly(K, hgcdw::final_(t, c11, A.m10.c_, B.m01.c_, A.m11.c_, B.m11.c_, p))};
    }
    // Segunda mitad de hgcd: (a, b) <- S·(a, b) y devuelve S·Q, compartiendo las
    // transformadas de S entre los dos productos (14 transformadas en vez de 20)
    // cuando ambos usan el mismo tamaño; si no, aplicar_w y mul_mat_w.
    static Mat2 segunda_w(const Mat2& S, Poly& a, Poly& b, const Mat2& Q) {
        using hgcdw::lprod;
        const Field& K = a.field();
        const std::size_t L1 =
            std::max({lprod(S.m00.c_, a.c_), lprod(S.m01.c_, b.c_), lprod(S.m10.c_, a.c_), lprod(S.m11.c_, b.c_)});
        const std::size_t L2 = max_ent(S) + max_ent(Q);  // cota de la longitud de S·Q
        const std::size_t L = std::max(L1, L2);
        if (L1 < 2 || max_ent(S) < medio::kMin || !ntt_sin_rng(K, L) ||
            hgcdw::elige_k(L1) != hgcdw::elige_k(L2)) {
            aplicar_w(S, a, b);
            return mul_mat_w(S, Q);
        }
        const unsigned long k = hgcdw::elige_k(L);
        const std::size_t n = std::size_t(1) << k;
        const auto tp = fft::tablas_sin_rng(K, k);  // no consume el generador
        const auto& t = *tp;
        const euclides::W p = K.modulus64();
        const auto s00 = hgcdw::directa(t, S.m00.c_, n, p), s01 = hgcdw::directa(t, S.m01.c_, n, p);
        const auto s10 = hgcdw::directa(t, S.m10.c_, n, p), s11 = hgcdw::directa(t, S.m11.c_, n, p);
        const auto fa = hgcdw::directa(t, a.c_, n, p), fb = hgcdw::directa(t, b.c_, n, p);
        const auto q00 = hgcdw::directa(t, Q.m00.c_, n, p), q01 = hgcdw::directa(t, Q.m01.c_, n, p);
        const auto q10 = hgcdw::directa(t, Q.m10.c_, n, p), q11 = hgcdw::directa(t, Q.m11.c_, n, p);
        medio::Esp na, nb, c00, c01, c10, c11;
        hgcdw::fma2(t, na, s00, fa, s01, fb, p);
        hgcdw::fma2(t, nb, s10, fa, s11, fb, p);
        hgcdw::fma2(t, c00, s00, q00, s01, q10, p);
        hgcdw::fma2(t, c01, s00, q01, s01, q11, p);
        hgcdw::fma2(t, c10, s10, q00, s11, q10, p);
        hgcdw::fma2(t, c11, s10, q01, s11, q11, p);
        Poly ra(K, hgcdw::final_(t, na, S.m00.c_, a.c_, S.m01.c_, b.c_, p));
        Poly rb(K, hgcdw::final_(t, nb, S.m10.c_, a.c_, S.m11.c_, b.c_, p));
        a = std::move(ra);
        b = std::move(rb);
        return {Poly(K, hgcdw::final_(t, c00, S.m00.c_, Q.m00.c_, S.m01.c_, Q.m10.c_, p)),
                Poly(K, hgcdw::final_(t, c01, S.m00.c_, Q.m01.c_, S.m01.c_, Q.m11.c_, p)),
                Poly(K, hgcdw::final_(t, c10, S.m10.c_, Q.m00.c_, S.m11.c_, Q.m10.c_, p)),
                Poly(K, hgcdw::final_(t, c11, S.m10.c_, Q.m01.c_, S.m11.c_, Q.m11.c_, p))};
    }
    // p mod x^k.
    static Poly mod_xk(const Poly& p, std::size_t k) {
        const auto fin = p.c_.begin() + static_cast<std::ptrdiff_t>(std::min(k, p.c_.size()));
        return Poly(p.field(), std::vector<Elem>(p.c_.begin(), fin));
    }
    // hi·x^k + lo.
    static Poly sube_suma(const Poly& hi, std::size_t k, const Poly& lo) {
        if (hi.is_zero()) return lo;
        const Field& K = hi.field();
        std::vector<Elem> r(std::max(hi.c_.size() + k, lo.c_.size()), K.zero());
        std::copy(lo.c_.begin(), lo.c_.end(), r.begin());
        for (std::size_t i = 0; i < hi.c_.size(); ++i) r[i + k] = K.add(r[i + k], hi.c_[i]);
        return Poly(K, std::move(r));
    }
    // hgcd con restos (fase 7, Fp64): la misma matriz M que hgcd(a, b) y además
    // (A, B) = M·(a, b), sin el `aplicar` completo que hacían gcd y gcd_ext
    // fuera.  Como los cocientes de la primera mitad solo dependen de a div x^m
    // y b div x^m, (A, B) = (A1, B1)·x^m + R·(a mod x^m, b mod x^m): la matriz
    // se aplica solo a la parte baja (lo mismo en la segunda mitad con x^k).
    // Con con_matriz = false (nivel superior de gcd) no se calcula S·QR ni el
    // paso intermedio sobre la matriz: M sale indefinida y solo valen A y B.
    // Mismos cocientes que hgcd, luego mismos restos y misma matriz.
    static HgcdRes hgcd_rem_w(const Poly& a, const Poly& b, bool con_matriz) {
        const Field& K = a.field();
        const int n = a.degree();
        const int m = (n + 1) / 2;
        if (bajo_grado(b, m)) return {identidad(K), a, b};
        if (n < static_cast<int>(kHgcdMin)) return hgcd_base_w(a, b, m);
        const std::size_t um = static_cast<std::size_t>(m);
        HgcdRes r1 = hgcd_rem_w(div_xk(a, um), div_xk(b, um), true);
        Poly al = mod_xk(a, um), bl = mod_xk(b, um);
        aplicar_w(r1.M, al, bl);
        Poly A = sube_suma(r1.A, um, al), B = sube_suma(r1.B, um, bl);
        if (bajo_grado(B, m)) return {std::move(r1.M), std::move(A), std::move(B)};
        Mat2 QR = std::move(r1.M);
        if (con_matriz)
            paso(A, B, QR);
        else
            paso_resto(A, B);
        if (bajo_grado(B, m)) return {std::move(QR), std::move(A), std::move(B)};
        const int k = 2 * m - A.degree();
        if (k < 0) {
            // No debería ocurrir (Thull-Yap); por seguridad, pasos clásicos.
            pasos_clasicos(A, B, QR, m);
            return {std::move(QR), std::move(A), std::move(B)};
        }
        const std::size_t uk = static_cast<std::size_t>(k);
        HgcdRes r2 = hgcd_rem_w(div_xk(A, uk), div_xk(B, uk), true);
        Poly cl = mod_xk(A, uk), dl = mod_xk(B, uk);
        Mat2 SQ = identidad(K);
        if (con_matriz) {
            SQ = segunda_w(r2.M, cl, dl, QR);
        } else {
            aplicar_w(r2.M, cl, dl);
        }
        return {std::move(SQ), sube_suma(r2.A, uk, cl), sube_suma(r2.B, uk, dl)};
    }
    // p div x^k (los coeficientes de grado >= k, desplazados).
    static Poly div_xk(const Poly& p, std::size_t k) {
        if (p.c_.size() <= k) return zero(p.field());
        return Poly(p.field(), std::vector<Elem>(p.c_.begin() + static_cast<std::ptrdiff_t>(k), p.c_.end()));
    }

    // HGCD (Thull-Yap): con deg a = n > deg b, devuelve la matriz M de los
    // cocientes de Euclides tales que (r_j, r_{j+1}) = M·(a, b) cumple
    // deg r_j >= m > deg r_{j+1}, con m = ceil(n/2).  Los cocientes de esa
    // parte de la sucesión dependen solo de los coeficientes altos, por eso se
    // obtienen recursivamente de a div x^m y b div x^m.
    static Mat2 hgcd(const Poly& a, const Poly& b) {
        const Field& K = a.field();
        const int n = a.degree();
        const int m = (n + 1) / 2;
        if (bajo_grado(b, m)) return identidad(K);
        if (n < static_cast<int>(kHgcdMin)) return hgcd_base(a, b, m);
        const Mat2 R = hgcd(div_xk(a, static_cast<std::size_t>(m)), div_xk(b, static_cast<std::size_t>(m)));
        Poly A = a, B = b;
        aplicar(R, A, B);
        if (bajo_grado(B, m)) return R;
        Mat2 QR = R;
        paso(A, B, QR);
        if (bajo_grado(B, m)) return QR;
        const int k = 2 * m - A.degree();
        if (k < 0) {
            // No debería ocurrir (Thull-Yap); por seguridad, pasos clásicos.
            pasos_clasicos(A, B, QR, m);
            return QR;
        }
        const Mat2 S = hgcd(div_xk(A, static_cast<std::size_t>(k)), div_xk(B, static_cast<std::size_t>(k)));
        return mul_mat(S, QR);
    }

    // ¿B es nulo o de grado < m?
    static bool bajo_grado(const Poly& B, int m) { return B.is_zero() || B.degree() < m; }

    // Pasos clásicos de Euclides sobre (A, B) y M hasta que B baje de grado m.
    static void pasos_clasicos(Poly& A, Poly& B, Mat2& M, int m) {
        while (!bajo_grado(B, m)) paso(A, B, M);
    }

    // Caso base de hgcd: pasos clásicos hasta bajar de grado m (en Fp64, en
    // sitio sobre palabras desde la fase 5; mismos cocientes).
    static Mat2 hgcd_base(const Poly& a, const Poly& b, int m) {
        if constexpr (fft::NativeWordField<Field>) {
            return hgcd_base_w(a, b, m).M;
        } else {
            Mat2 M = identidad(a.field());
            Poly A = a, B = b;
            pasos_clasicos(A, B, M, m);
            return M;
        }
    }

    // ---- Kronecker (fase 4, nivel B) ----------------------------------------
    // ¿Conviene el producto de Kronecker sobre Z (kronecker.hpp) para un
    // operando menor de `small` coeficientes?  Calibrado con
    // bench/calibra_kronecker.cpp (entradas variadas, con y sin hilos, Zen 3):
    //   * F_q (FqT) y F_p con GMP: gana desde 16-32 coeficientes (1,5x a 25x;
    //     a Karatsuba sobre elementos caros y a la NTT multi-limb).
    //   * Fp64 sin NTT: desde 32 si p < 2^32 (hasta 20x con p = 101); con p
    //     mayor los huecos son de ~2·62 bits y gana desde 256.
    //   * Fp64 con NTT: nunca desde la fase 5.  Con las mariposas perezosas la
    //     NTT en palabras gana a Kronecker en todos los tamaños desde 64
    //     coeficientes (1024: 154 frente a 292 µs; 2048: 336 frente a 976 µs;
    //     bench/calibra_ntt_kronecker.cpp).  Antes ganaba entre 128 y 1024
    //     porque cada mariposa costaba 14 ns por fallos de predicción.
    //   * FpN2 (fase 7): desde 128 coeficientes, con o sin NTT (huecos de
    //     ~2·128 bits; F_(2^127-1), con carga: 128: 63 frente a 79 µs de
    //     Karatsuba; 512: 387 frente a 719; 1024: 880 frente a 2230).
    //   * FqSwar (fase 8): desde 8 coeficientes.  Con los huecos de 16 bits
    //     alineados (kronecker.hpp, mul_extension16) Kronecker ya gana a la
    //     escolar con acumulador SWAR desde 3-8 coeficientes (con carga,
    //     escolar / Kronecker: F_(3^30) 8x8 1,6x, 8x200 1,2x, 16x16 2,4x,
    //     4x200 0,84x; F_(5^10) 8x8 1,8x, 4x200 1,2x; F_(2^17) 8x8 1,2x, 4x200
    //     0,90x).  Por debajo de 32 la regla Auto de estos cuerpos no elige la
    //     FFT (prefer_fft, backend genérico), así que el consumo del generador
    //     no cambia.
    static bool prefer_kronecker(const Field& K, std::size_t small, bool can_fft) {
        if constexpr (requires(std::size_t m) { K.kronecker16(m); }) {
            (void)K; (void)can_fft;
            return small >= 8;
        }
        if (small < 32) return false;
        if constexpr (detail::es_fpn_v<Field>) {
            (void)K; (void)can_fft;
#ifdef ALCP_FPN_KRON
            return small >= ALCP_FPN_KRON;  // solo para calibrar
#else
            // FpN2 (fase 7): 128.  Fase 11 (bench/calibra_fpn.cpp, Karatsuba
            // frente a Kronecker): FpN<3>, 64 0,79x; 96 0,87x; 128 0,96x; se
            // deja en 128.  FpN<4>: 64 0,93x; 96 1,09x; 128 1,24x: desde 96.
            return small >= (detail::palabras_fpn_v<Field> == 4 ? 96 : 128);
#endif
        } else if constexpr (ks::Extension<Field> || kRepresentaFq64 || std::is_same_v<Elem, BigInt>) {
            // Fase 7: FqTab elige «Kronecker» en los mismos casos que Fq64, y
            // por tanto tampoco la FFT: si no, en un cuerpo con FFT (p. ej.
            // F_(193^2)) haría transformadas donde Fq64 no las hace y
            // construiría las tablas (y la raíz, con el generador) antes.
            // mul_kronecker_auto lo resuelve con Karatsuba sobre sus palabras.
            // Fp (elementos BigInt) también lo elige siempre.
            (void)K; (void)can_fft;
            return true;
        } else if constexpr (fft::NativeWordField<Field>) {
            return kronecker_palabra(K, small, can_fft);
        } else {
            (void)K; (void)can_fft;
            return false;
        }
    }

    // Fp64: sin NTT para el tamaño, Kronecker con p de 32 bits o desde 256.
    static bool kronecker_palabra(const Field& K, std::size_t small, bool can_fft) {
        if (can_fft) return false;
        return mpz_sizeinbase(K.characteristic().get_mpz_t(), 2) <= 32 || small >= 256;
    }

    // ---- División de Newton (fase 4) ----------------------------------------
    // ¿Conviene la división de Newton para un divisor de grado n y un cociente
    // de d1 coeficientes?  La escolar (con acumulación perezosa) cuesta ~n·d1
    // productos de elementos; Newton, unos pocos productos de polinomios de
    // tamaño max(n, d1): 2 con el inverso ya calculado (`amortizado`, Reducer)
    // y unos 6 si cada división lo calcula (divmod).  Solo compensa con
    // productos subcuadráticos rápidos, y el punto de corte depende de si hay
    // FFT y de lo que cueste cada producto de elementos.  Umbrales medidos con
    // bench/calibra_newton.cpp en Zen 3 CON ENTRADAS VARIADAS (con una entrada
    // repetida el predictor de saltos acelera la NTT hasta 3 veces y Newton
    // parece mejor de lo que es; ver docs/optimizacion/fase4.md).
    // Nivel B: los productos usan Kronecker (prefer_kronecker), mucho más rápido
    // con p pequeño, y los umbrales bajan (bench/results/fase4/calibra_newton.txt;
    // la medida del nivel A, sin Kronecker, está en calibra_newton_nivel_a.txt):
    //   * Fp64: p < 2^16: 64 amortizado / 192 aislada; p < 2^32: 192 / 768;
    //     p mayor (huecos de Kronecker de ~2·62 bits): 768 / 1536.
    //     Fase 5: con p < 2^32 y NTT para el tamaño (mariposas perezosas),
    //     128 / 512 (F_998244353: 1,22x amortizado a 128, 1,34x aislada a 512;
    //     bench/results/fase5/calibra_newton.txt).
    //     Fase 7 (escolar con acumulador de 64 bits de la fase 6, NTT radix 4 y
    //     tablas sin generador; bench/results/fase7/calibra_newton_fino.txt,
    //     primer tamaño en que Newton gana): p < 2^16: 80 / 384 (aislada 0,95x
    //     a 320, 1,07x a 384); p < 2^32 con NTT: 112 / 224 (1,32x amortizado a
    //     112, 1,07x aislada a 224); p mayor: 512 / 1792 (1,10x a 512; aislada
    //     0,94x a 1536, 1,05x a 1792).  p < 2^32 sin NTT no se volvió a medir.
    //   * Fp (GMP): 96 / 256.   * FpN2 (fase 7): 384 / 1024.
    //   * F_q de grado e: con p < 2^32, max(32, 192/e) / max(64, 1024/e)
    //     (F_9: 96 / 512; F_256: 32 / 128; F_(3^30): 32 / 64); con p mayor
    //     (F_((2^61-1)^2)): 384 / 1024.
    static constexpr std::size_t kNunca = static_cast<std::size_t>(-1);
    // Fase 16.  Fp64 con p < 2^30, NTT para los dos tamaños y AVX2 (las
    //     transformadas fijas van por el camino de 32 bits, medio::carriles32).
    //     bench/calibra_newton32.cpp compilado dos veces (NTT forzada y NTT
    //     desactivada), i5-1145G7, divisor de grado n y dividendo de grado
    //     2n - 2; cociente de tiempos sin NTT / con NTT:
    //       - amortizada (Reducer::reduce).  Lo que cuesta la alternativa
    //         depende de si la escolar acumula en 64 bits (Fp64::acc64_cabe):
    //         F_998244353 (solo hasta 18 términos): 0,70x a n = 16, 1,24x a 20,
    //         1,61x a 24, 2,5x a 32, 4,8x a 64 y 9,7x a 128.  F_469762049 (hasta
    //         83 términos) y F_65537 (siempre): 1,02x a 32, 1,03-1,11x a 40,
    //         1,5-1,6x a 48 y 2,2-2,4x a 64.  Con p <= 2^16 y n <= 384 la
    //         alternativa es la tabla del Reducer (fase 8), que gana hasta
    //         n = 192 (F_12289 y F_7681: 0,79-0,85x a 128, 0,90-1,00x a 192,
    //         1,17-1,24x a 224 y 1,4-1,6x a 256).  Umbrales sobre small (que
    //         en esa medida vale n - 1): 200 con tabla, 40 si la escolar
    //         acumula en 64 bits y 20 si no.
    //       - aislada (divmod).  F_998244353: 0,88x a 56, 1,08x a 64, 1,10x a
    //         80, 1,52x a 96 y 2,4x a 128.  F_469762049: 0,51x a 80 y 1,47x a
    //         96 (desde 84 términos ya no acumula en 64 bits).  F_65537, F_12289
    //         y F_7681: 0,87-0,93x a 112, 1,06-1,14x a 128 y 1,4-1,5x a 192.
    //         Umbrales sobre small: 124 si la escolar acumula en 64 bits y 72
    //         si no.
    //     Recalibrado en el Zen 3 de referencia (Ryzen 7 7730U, en batería,
    //     mínimo de tres pasadas alternadas; bench/results/fase16/
    //     calibra_newton32_zen3.txt), mismo cociente:
    //       - amortizada: F_998244353 1,06x a n = 20 y 1,30x a 24;
    //         F_469762049 y F_65537 1,00x a 32, 0,93x a 40 y 1,15x a 48;
    //         F_12289 y F_7681 0,84x a 192, 1,05x a 224 y 1,32x a 256;
    //       - aislada: F_998244353 0,92x a 64, 0,97x a 80 y 1,33x a 96;
    //         F_65537, F_12289 y F_7681 0,75x a 160, 1,01x a 192 y 1,32x a 224
    //         (en el i5 ganaban ya a 128).
    //     Los cruces del Zen 3 son los que quedan (medio::UmbralesNewton32):
    //     amortizada 20 / 48 / 224 con tabla, aislada 88 / 192.  En el i5 eso
    //     pierde como mucho un 10 % entre los valores de cada máquina.
    //     Hasta la fase 8 estos cuerpos usaban 112 / 224 (80 / 384 con
    //     p < 2^16) y el suelo general de 32.
#ifdef ALCP_NEWTON32
    static constexpr std::size_t kNewton32Amort = ALCP_NEWTON32_AMORT;  // solo para calibrar
    static constexpr std::size_t kNewton32 = ALCP_NEWTON32;
#endif
    static bool prefer_newton(const Field& K, std::size_t n, std::size_t d1, bool amortizado = false) {
        const std::size_t small = std::min(n, d1);
        if constexpr (std::is_same_v<Field, Fp64>) {
            if (newton32_aplicable(K, n, small)) return newton32_conviene(K, n, small, amortizado);
        }
        if (small < 32) return false;  // por debajo, la escolar gana en todos los cuerpos medidos
        return small >= umbral_newton(K, small, amortizado);
    }

    // Fp64 con la NTT de 32 bits.  (La NTT debe existir para el cociente,
    // 2·small, y para el resto, n: si no, Reducer y divmod no usarían las
    // transformadas fijas.)
    static bool newton32_aplicable(const Field& K, std::size_t n, std::size_t small) {
        return medio::carriles32(K.modulus64()) && fft::fft_exponent(K, 2 * small) >= 0 &&
               fft::fft_exponent(K, n) >= 0;
    }

    static bool newton32_conviene(const Field& K, std::size_t n, std::size_t small, bool amortizado) {
#ifdef ALCP_NEWTON32
        (void)K; (void)n;
        return small >= (amortizado ? kNewton32Amort : kNewton32);
#else
        using U = medio::UmbralesNewton32;
        const bool barata = K.acc64_cabe(small + 1);  // la escolar acumula en 64 bits
        if (!amortizado) return small >= (barata ? U::aislada_barata : U::aislada_cara);
        if (tabla::aplicable(K, n)) return small >= U::tabla;
        return small >= (barata ? U::amortizada_barata : U::amortizada_cara);
#endif
    }

    // Menor small (>= 32) con el que Newton gana a la escolar, por tipo de cuerpo.
    static std::size_t umbral_newton(const Field& K, std::size_t small, bool amortizado) {
        if constexpr (fft::NativeWordField<Field>) {
            return umbral_newton_palabra(K, small, amortizado);
        } else if constexpr (std::is_same_v<Elem, BigInt>) {
            return amortizado ? 96 : 256;
        } else if constexpr (detail::es_fpn_v<Field>) {
            return umbral_newton_fpn(amortizado);
        } else if constexpr (requires { K.extension_degree(); }) {
            return umbral_newton_extension(K, amortizado);
        }
        return kNunca;
    }

    // Fase 7: recalibrado (ver el comentario de arriba).
    static std::size_t umbral_newton_palabra(const Field& K, std::size_t small, bool amortizado) {
        const std::size_t bits = mpz_sizeinbase(K.characteristic().get_mpz_t(), 2);
        if (bits <= 16) return amortizado ? 80 : 384;
        if (bits > 32) return amortizado ? 512 : 1792;
        if (fft::fft_exponent(K, 2 * small) >= 0) return amortizado ? 112 : 224;
        return amortizado ? 192 : 768;
    }

    // Fase 7 (F_(2^127-1), con carga, productos de Kronecker): amortizada gana
    // desde ~384 (512: 0,57 frente a 0,81 ms de la escolar); aislada desde 1024
    // (2,7 frente a 3,2 ms).  Fase 11, FpN<3> y FpN<4>
    // (bench/calibra_newton.cpp -DSOLO_FPN, p de 192 y 255 bits, escolar /
    // Newton): amortizada, empate a 256 y 1,19-1,33x a 320, así que desde 288;
    // aislada, FpN<4> 0,91x a 512 y 1,09x a 640, y FpN<3> 0,90x a 640 y 1,08x a 768.
    static constexpr std::size_t umbral_newton_fpn(bool amortizado) {
        constexpr std::size_t palabras = detail::palabras_fpn_v<Field>;
        if (amortizado) return palabras >= 3 ? 288 : 384;
        if (palabras == 4) return 640;
        return palabras == 3 ? 768 : 1024;
    }

    static std::size_t umbral_newton_extension(const Field& K, bool amortizado) {
        const std::size_t bits = mpz_sizeinbase(K.characteristic().get_mpz_t(), 2);
        if (bits > 32) return amortizado ? 384 : 1024;
        const std::size_t e = std::max<std::size_t>(1, K.extension_degree());
        return amortizado ? std::max<std::size_t>(32, 192 / e) : std::max<std::size_t>(64, 1024 / e);
    }

    // Los d1 primeros coeficientes de rev(g) (de mayor a menor grado de g),
    // rellenando con ceros si d1 > deg g + 1.
    static std::vector<Elem> reversed_head(const Poly& g, std::size_t d1) {
        const Field& K = g.field();
        std::vector<Elem> r;
        r.reserve(d1);
        const std::size_t n1 = g.c_.size();
        for (std::size_t j = 0; j < d1; ++j) r.push_back(j < n1 ? g.c_[n1 - 1 - j] : K.zero());
        return r;
    }

    // Los n primeros coeficientes de P (rellenando con ceros).
    static std::vector<Elem> head(const Field& K, const Poly& P, std::size_t n) {
        std::vector<Elem> r(P.c_.begin(), P.c_.begin() + static_cast<std::ptrdiff_t>(std::min(n, P.c_.size())));
        r.resize(n, K.zero());
        return r;
    }

    // Producto con la regla Auto pero SIN adelantar el cálculo de la raíz de la
    // FFT: solo usa la FFT si las tablas del cuerpo ya existen.  Los productos
    // de la división de Newton no estaban en el original y no deben consumir el
    // generador aleatorio en otro momento (ver mul).
    Poly mul_no_rng(const Poly& o) const {
        if (is_zero() || o.is_zero()) return zero(*K_);
        const std::size_t na = c_.size(), nb = o.c_.size();
        const std::size_t L = na + nb - 1, small = std::min(na, nb);
        // Fase 7 (Fp64, propuesta 3d): la NTT está disponible aunque la caché
        // esté vacía, con las tablas de fft::tablas_sin_rng (raíz determinista;
        // el producto no depende de la raíz).  En los demás cuerpos, sin
        // tablas en la caché la FFT no se puede usar aquí: para elegir entre
        // Kronecker y Karatsuba se razona como si el cuerpo no tuviera FFT
        // (fase 5: con la NTT disponible prefer_kronecker ya no elige Kronecker).
        constexpr bool kSinRng = fft::NativeWordField<Field>;
        const bool can_fft = (kSinRng || !K_->fft_cache_.empty()) && fft::fft_exponent(*K_, L) >= 0;
        if (prefer_kronecker(*K_, small, can_fft)) return mul_kronecker_auto(o);
        if (can_fft && prefer_fft(*K_, small, std::max(na, nb), L)) return mul_fft_sin_rng(o);
        if (small >= kKaratsubaCutoff) return mul_karatsuba(o);
        return mul_school(o);
    }

    // Producto por FFT sin consumir el generador: en Fp64 con las tablas de
    // raíz determinista; en el resto, con las de la caché (que ya existen).
    Poly mul_fft_sin_rng(const Poly& o) const {
        if constexpr (fft::NativeWordField<Field>) {
            const std::size_t L = c_.size() + o.c_.size() - 1;
            const unsigned long k = fft::ceil_log2(L);
            const auto tp = fft::tablas_sin_rng(*K_, k);
            return Poly(*K_, fft::detail::convolve_word(*tp, c_, o.c_, std::size_t(1) << k, L));
        } else {
            return Poly(*K_, fft::convolve(*K_, c_, o.c_));
        }
    }

    // ---- Producto modular fusionado (fase 10) --------------------------------
    // ¿Usa Reducer::mulmod la rutina fusionada con un módulo de grado n?
    //   * Nunca con n > 32: con 2n - 1 >= 64 coeficientes un producto de la
    //     regla Auto puede pedir la raíz de la FFT, y el fusionado no lo haría.
    //   * Hasta qué grado gana depende de lo que haga el camino de antes en
    //     cada cuerpo.  bench/calibra_mulmod.cpp con -DALCP_MULMOD_FUSION_MAX=32
    //     (Zen 3; reduce(a·b) / mulmod, producto y cuadrado):
    //       F_(2^61-1):        n = 2 4,5x; 8 2,6-2,8x; 16 1,9-2,1x; 32 1,4-1,5x
    //       F_998244353:       2 3,8x; 8 1,9-2,1x; 16 1,3-1,4x; 24 2,3-2,5x;
    //                          32 2,1-2,2x (desde 19 coeficientes el producto
    //                          de antes ya no cabe en acumuladores de 64 bits)
    //       F_65537, F_1048573 (todo en 64 bits hasta 32): 2 3,7x; 8 1,9-2,1x;
    //                          16 1,2-1,4x; 24 0,95-1,15x; 32 0,82-1,08x
    //       F_7, F_101:        2 3,7x; 7 2,1-2,4x; desde 8 el módulo tiene la
    //                          tabla de la fase 8 y no se fusiona
    //       F_(2^127-1) FpN2:  2 2,0x; 8 2,1-2,2x; 16 1,7-1,9x; 32 1,6-1,7x
    //       255 bits (Fp GMP): 2 2,8x; 8 2,0-2,1x; 16 1,7x; 32 1,1-1,25x
    //       F_256 (FqTab):     producto 2 3,3x; 8 2,7x; 16 2,0x; 32 1,7x
    //                          (cuadrados: ver kFusionMaxCuadradoCar2)
    //       F_(7^4) (FqTab):   2 3,9x; 8 2,0x; 16 1,4x; 32 1,05-1,14x
    //       F_((2^61-1)^2):    2 3,2x; 8 2,7x; 16 2,0x; 32 1,8x
    //       F_(3^30) (FqSwar): 2 1,8x; 7 1,3x; 8 1,07-1,12x; 12 0,93-1,04x;
    //                          32 0,70-0,86x (desde 8 coeficientes su producto
    //                          es Kronecker)
    static constexpr std::size_t kFusionMaxCuadradoCar2 = 6;
    static bool mulmod_fusionable(const Field& K, std::size_t n) {
        if (n > 32) return false;
#ifdef ALCP_MULMOD_FUSION_MAX
        (void)K;
        return n <= ALCP_MULMOD_FUSION_MAX;
#else
        if constexpr (!LazyAccumulation<Field>) {
            (void)K;
            return false;
        } else if constexpr (std::is_same_v<Field, Fp64>) {
            const std::uint64_t p = K.modulus64();
            // p <= 2^16: hasta 7; desde 8 (con AVX2) el módulo tiene tabla y
            // el Reducer no llega aquí.  Sin AVX2 no se ha medido por encima.
            if (p <= 65536) return n <= 7;
            // p < 2^32: hasta 16, o si el producto escolar de antes ya no cabe
            // en acumuladores de 64 bits (con ellos, de 17 a 32 empata).
            if (p < (std::uint64_t(1) << 32)) return n <= 16 || !K.acc64_cabe(n);
            return true;
        } else if constexpr (requires(std::size_t m) { K.kronecker16(m); }) {
            (void)K;
            return n <= 7;  // FqSwar
        } else {
            // FpN2, Fp (GMP), FqTab, Fq y Fq64: gana hasta 32.
            (void)K;
            return true;
        }
#endif
    }

    // ---- x^k mod m de izquierda a derecha (fase 9) ---------------------------
    // pow_mod recorre los bits de k de menor a mayor: bitlen(k) cuadrados y
    // popcount(k) productos, todos de tamaño completo.  Con base x conviene el
    // orden contrario (el «PowerXMod» de NTL): r <- r² y, si el bit es 1,
    // r <- r·x, que no es un producto sino un desplazamiento y la resta de un
    // múltiplo de m (O(n) operaciones de cuerpo).  Además, mientras el prefijo
    // de bits leído vale e < n = deg m, x^e es un monomio y no hay nada que
    // calcular: se ahorran también los ~log2(n) primeros cuadrados.  En total
    // bitlen(k) - log2(n) cuadrados y ningún producto general: con k = q =
    // 2^61 - 1 o 2^127 - 1 (todos los bits a 1), la mitad del trabajo.
    // x^k mod m es único y los coeficientes son canónicos: resultado idéntico.
    //
    // Generador aleatorio.  Los cuadrados usan la regla Auto (operator*), como
    // el pow_mod original, pero son OTROS productos, así que el camino rápido
    // solo se toma cuando se sabe qué habría hecho el original con el
    // generador (pow_x_plan):
    //   * Si: ningún producto de hasta 2n - 1 coeficientes puede pedir la raíz
    //     de la FFT (productos_sin_rng); ni el original ni este la piden.
    //   * Fp64 con la caché vacía, n >= 33 y FFT de 128 (capacidad >= 7): en
    //     Fp64 un producto Auto con FFT posible para su longitud L pide la
    //     raíz si y solo si L >= 64 (prefer_kronecker es falso con FFT).  En
    //     el original los operandos son monomios exactos mientras el exponente
    //     es < n: los cuadrados de x^(2^i) tienen L = 2^(i+1) + 1 y los
    //     productos x^(k mod 2^i)·x^(2^i), L <= 2^(i+1).  Con k >= 64 se eleva
    //     al cuadrado x^32 (32 < n), L = 65 <= 128: pide la raíz.  Con k = 63
    //     el último producto es x^31·x^32, L = 64: la pide.  Con k < 63 ningún
    //     producto llega a 64.  Luego el original consume el generador si y
    //     solo si k >= 63 (ConRaiz: se pide aquí antes de empezar, y los
    //     productos siguientes ya no pueden consumirlo); con k < 63 este
    //     camino hace como mucho un cuadrado, de x^(k/2), con L <= 63 (Si).
    //   * No: en cualquier otro caso en frío (Fp GMP, FpN2 y extensiones, o
    //     Fp64 con FFT de 64 pero no de 128) lo que pide el original depende
    //     de los datos; se deja el pow_mod de siempre.
    // tests/test_fase9_powx.cpp comprueba en frío las tres ramas.
    enum class PowX { No, Si, ConRaiz };
    static PowX pow_x_plan(const Field& K, const BigInt& k, int n) {
        if (n < 2 || k <= 0) return PowX::No;  // con n < 2, x mod m ya no es x
        const std::size_t Lmax = 2 * static_cast<std::size_t>(n) - 1;
        if (productos_sin_rng(K, Lmax)) return PowX::Si;
        if constexpr (fft::NativeWordField<Field>) {
            if (fft::fft_exponent(K, 65) < 0) return PowX::No;  // (aquí n >= 33: 65 <= 2n - 1)
            return k >= 63 ? PowX::ConRaiz : PowX::Si;
        } else {
            return PowX::No;
        }
    }

    // ¿Es a exactamente el polinomio x?
    static bool es_x(const Poly& a) {
        return a.c_.size() == 2 && a.K_->is_zero(a.c_[0]) && a.K_->is_one(a.c_[1]);
    }

    // r·x mod m, con deg r < n = deg m (n >= 1) e inv_lead = lc(m)^{-1}: los
    // coeficientes suben un grado y, si aparece el de grado n, se resta
    // (r_{n-1}/lc(m))·m.
    static Poly por_x_mod(const Poly& r, const Poly& m, const Elem& inv_lead) {
        if (r.is_zero()) return r;
        const Field& K = *r.K_;
        const std::size_t n = m.c_.size() - 1;
        std::vector<Elem> v;
        v.reserve(r.c_.size() + 1);
        v.push_back(K.zero());
        v.insert(v.end(), r.c_.begin(), r.c_.end());
        if (v.size() == n + 1) {
            const Elem factor = K.mul(v[n], inv_lead);
            v.pop_back();
            for (std::size_t j = 0; j < n; ++j) v[j] = K.sub(v[j], K.mul(factor, m.c_[j]));
        }
        return Poly(K, std::move(v));
    }

    // x^k mod m (m = red.modulus() de grado n >= 2, k >= 1); ver arriba.
    static Poly pow_x_mod(const Field& K, const BigInt& k, const Reducer& red) {
        const Poly& m = red.modulus();
        const std::size_t n = static_cast<std::size_t>(m.degree());
        const mpz_srcptr kz = k.get_mpz_t();
        std::size_t i = mpz_sizeinbase(kz, 2);  // bits pendientes: i-1, ..., 0
        std::size_t e = 0;                      // valor del prefijo ya leído, < n
        while (i > 0) {
            const std::size_t e2 = 2 * e + static_cast<std::size_t>(mpz_tstbit(kz, static_cast<mp_bitcnt_t>(i - 1)));
            if (e2 >= n) break;
            e = e2;
            --i;
        }
        Poly r = monomial(K, e, K.one());
        if (i == 0) return r;
        const Elem inv_lead = K.inv(m.lead());
        while (i-- > 0) {
            r = red.mulmod(r, r);
            if (mpz_tstbit(kz, static_cast<mp_bitcnt_t>(i))) r = por_x_mod(r, m, inv_lead);
        }
        return r;
    }

    // ---- EDF con norma por Frobenius (fase 9) --------------------------------
    // ¿Usa equal_degree_split la norma por Frobenius para separar g (producto
    // de irreducibles de grado r) dentro de un equal_degree de grado n_top?
    //   * Solo con q impar y r >= 2 (con r = 1 la norma es a).
    //   * Generador: el camino nuevo añade x^q mod *this (productos de hasta
    //     2·n_top - 1 coeficientes) y cambia los productos de cada intento;
    //     solo se toma si ninguno puede pedir la raíz de la FFT
    //     (productos_sin_rng).  La condición se mira en cada trozo: si el
    //     camino original llena la caché a mitad de la EDF, los trozos
    //     siguientes ya pueden usar el nuevo.
    //   * Coste: preparar g cuesta deg g productos (las potencias de x^q mod
    //     g) y cada intento ahorra (r - 1) potencias de q, unos (r - 1)·
    //     (1,5·log2(q) - 2) productos.  Se usa si un solo intento ya lo paga.
    //     Con q diminuto (F_3, F_7) no se cumple nunca.
    static bool edf_con_frobenius(const Poly& g, int r, int n_top) {
        const Field& K = g.field();
        if (r < 2 || n_top < 1 || K.characteristic() == 2) return false;
        if (!productos_sin_rng(K, 2 * static_cast<std::size_t>(n_top) - 1)) return false;
        const std::size_t B = mpz_sizeinbase(K.cardinality().get_mpz_t(), 2);
        return static_cast<std::size_t>(g.degree()) <= (static_cast<std::size_t>(r) - 1) * (3 * B / 2 - 2);
    }

    // ---- a^k mod m con ventana deslizante (fase 9) ---------------------------
    // Con base general, pow_mod hace bitlen(k) - 1 cuadrados y popcount(k) - 1
    // productos.  La ventana deslizante de ancho w precalcula las potencias
    // impares a, a^3, ..., a^(2^w - 1) (un cuadrado y 2^(w-1) - 1 productos) y
    // recorre k de mayor a menor: los cuadrados son los mismos, pero solo hay
    // un producto por ventana (un grupo de hasta w bits que empieza y acaba en
    // 1).  Con k = (q - 1)/2 y q = 2^61 - 1 (todos los bits a 1) son 59 + 8 +
    // 12 productos en lugar de 59 + 59; con exponentes dispersos (q =
    // 998244353) no gana y no se usa.  a^k mod m es único: resultado idéntico.
    //
    // Los productos son OTROS que los del pow_mod original (aunque con la
    // misma regla Auto), así que solo se usa cuando ninguno, ni los de antes
    // ni los de ahora, puede pedir la raíz de la FFT (productos_sin_rng con
    // 2·deg m - 1 coeficientes).  En frío con un cuerpo con FFT y deg m >= 33
    // se deja el pow_mod de siempre: con base general no se puede saber qué
    // producto del original la habría pedido.
    //
    // plan_ventana elige el ancho (2..6) que menos productos necesita, contando
    // solo las potencias impares que de verdad se usan, y devuelve w = 0 si
    // ninguno ahorra al menos dos productos frente al método binario.
    struct PlanVentana {
        unsigned w = 0;     // ancho de la ventana; 0 = método binario
        unsigned maxv = 1;  // mayor valor (impar) de una ventana
    };
    // Recorre las ventanas de ancho w de k (de mayor a menor) y llama a
    // fn(posición alta, posición baja, valor) por cada una.
    template <class Fn>
    static void recorre_ventanas(mpz_srcptr kz, unsigned w, Fn&& fn) {
        long i = static_cast<long>(mpz_sizeinbase(kz, 2)) - 1;
        while (i >= 0) {
            if (!mpz_tstbit(kz, static_cast<mp_bitcnt_t>(i))) {
                --i;
                continue;
            }
            long j = std::max<long>(i - static_cast<long>(w) + 1, 0);
            while (!mpz_tstbit(kz, static_cast<mp_bitcnt_t>(j))) ++j;
            unsigned v = 0;
            for (long t = i; t >= j; --t) v = 2 * v + static_cast<unsigned>(mpz_tstbit(kz, static_cast<mp_bitcnt_t>(t)));
            fn(i, j, v);
            i = j - 1;
        }
    }
    static PlanVentana plan_ventana(const BigInt& k) {
        const mpz_srcptr kz = k.get_mpz_t();
        const std::size_t bits = mpz_sizeinbase(kz, 2);
        PlanVentana mejor;
        if (bits < 8) return mejor;  // (como mucho 6 productos: nada que ganar)
        // Productos que no son cuadrados de la cadena principal.
        std::size_t coste = mpz_popcount(kz) - 1;  // método binario
        for (unsigned w = 2; w <= 6; ++w) {
            std::size_t ventanas = 0;
            unsigned maxv = 1;
            recorre_ventanas(kz, w, [&](long, long, unsigned v) {
                ++ventanas;
                maxv = std::max(maxv, v);
            });
            // Tabla: a² y (maxv - 1)/2 productos; después, uno por ventana
            // salvo la primera.  (La primera ventana ahorra además sus
            // cuadrados, que aquí no se cuentan: margen a favor.)
            const std::size_t c = (maxv > 1 ? 1 + (maxv - 1) / 2 : 0) + (ventanas - 1);
            if (c + 2 <= coste) {
                coste = c;
                mejor.w = w;
                mejor.maxv = maxv;
            }
        }
        return mejor;
    }
    // a^k mod m con el plan dado (plan.w >= 2, k >= 1, a ya reducido módulo m).
    static Poly pow_mod_ventana(const Poly& a, const BigInt& k, const Reducer& red, const PlanVentana& plan) {
        std::vector<Poly> impares;  // a^1, a^3, ..., a^maxv
        impares.reserve((plan.maxv + 1) / 2);
        impares.push_back(a);
        if (plan.maxv > 1) {
            const Poly a2 = red.mulmod(a, a);
            for (unsigned v = 3; v <= plan.maxv; v += 2) impares.push_back(red.mulmod(impares.back(), a2));
        }
        Poly r(a.field());
        bool vacio = true;
        long previo = static_cast<long>(mpz_sizeinbase(k.get_mpz_t(), 2));  // bit siguiente al último tratado
        recorre_ventanas(k.get_mpz_t(), plan.w, [&](long i, long j, unsigned v) {
            if (vacio) {
                r = impares[v >> 1];
                vacio = false;
            } else {
                for (long t = previo - 1; t >= j; --t) r = red.mulmod(r, r);  // ceros intermedios y la ventana
                r = red.mulmod(r, impares[v >> 1]);
            }
            (void)i;
            previo = j;
        });
        for (long t = previo - 1; t >= 0; --t) r = red.mulmod(r, r);  // ceros finales
        return r;
    }

    // ---- Karatsuba sobre vistas -------------------------------------------
    // Longitud de la vista a[0..n) sin ceros finales (lo que haría trim()).
    static std::size_t trimmed_len(const Field& K, const Elem* a, std::size_t n) {
        while (n > 0 && K.is_zero(a[n - 1])) --n;
        return n;
    }

    // x[0..nx) + y[0..ny), recortado (como operator+ sobre las mitades).
    static std::vector<Elem> add_views(const Field& K, const Elem* x, std::size_t nx,
                                       const Elem* y, std::size_t ny) {
        std::vector<Elem> r;
        r.reserve(std::max(nx, ny));
        const std::size_t nmin = std::min(nx, ny);
        for (std::size_t i = 0; i < nmin; ++i) r.push_back(K.add(x[i], y[i]));
        for (std::size_t i = nmin; i < nx; ++i) r.push_back(x[i]);
        for (std::size_t i = nmin; i < ny; ++i) r.push_back(y[i]);
        r.resize(trimmed_len(K, r.data(), r.size()));
        return r;
    }

    // Producto Karatsuba de las vistas a[0..na) y b[0..nb), ambas no vacías y
    // recortadas (último coeficiente no nulo).  Reproduce la recursión de la
    // versión con Poly: m = max(na, nb)/2; aL = a[0..m) y aH = a[m..na)
    // recortadas (vacías si m >= na), ídem para b; z0 = aL·bL, z2 = aH·bH,
    // z1 = (aL+aH)·(bL+bH) - z0 - z2; resultado z0 + z1·x^m + z2·x^{2m}.  El
    // resultado tiene longitud exacta na + nb - 1 (coeficiente principal
    // lead(a)·lead(b) != 0).
    // Si a y b son la misma vista (cuadrado), aL+aH y bL+bH coinciden: la suma
    // se calcula una vez (trabajo redundante idéntico).
    // Paralelismo: con par_depth > 0 y ambos operandos de al menos
    // kParKaratsubaMin coeficientes, z0 y z2 se calculan en otros dos hilos
    // mientras este calcula z1 (los tres subproductos son independientes y las
    // operaciones de cuerpo son puras); los hijos reciben par_depth - 1.
    static std::vector<Elem> karatsuba_rec(const Field& K, const Elem* a, std::size_t na,
                                           const Elem* b, std::size_t nb, int par_depth = 0) {
        const bool same = (a == b && na == nb);
        if (na <= kKaratsubaCutoff || nb <= kKaratsubaCutoff) return karatsuba_base(K, a, na, b, nb, same);

        const std::size_t m = std::max(na, nb) / 2;
        const std::size_t naL = trimmed_len(K, a, std::min(m, na));
        const std::size_t naH = mitad_alta(na, m);  // ya recortada (a lo está)
        const std::size_t nbL = same ? naL : trimmed_len(K, b, std::min(m, nb));
        const std::size_t nbH = mitad_alta(nb, m);

        const bool par = par_depth > 0 && std::min(na, nb) >= par_karatsuba_min(K);
        const int child = par ? par_depth - 1 : 0;
        auto calc_z0 = [&] { return producto_vistas(K, a, naL, b, nbL, child); };
        auto calc_z2 = [&] { return producto_vistas(K, a + m, naH, b + m, nbH, child); };
        auto calc_z1 = [&] {
            const std::vector<Elem> sa = suma_mitades(K, a, naL, naH, m);
            if (same) return producto_vistas(K, sa.data(), sa.size(), sa.data(), sa.size(), child);
            const std::vector<Elem> sb = suma_mitades(K, b, nbL, nbH, m);
            return producto_vistas(K, sa.data(), sa.size(), sb.data(), sb.size(), child);
        };

        std::vector<Elem> z0, z2, z1;
        if (par) {
            auto f0 = std::async(std::launch::async, calc_z0);
            auto f2 = std::async(std::launch::async, calc_z2);
            z1 = calc_z1();
            z0 = f0.get();
            z2 = f2.get();
        } else {
            z0 = calc_z0();
            z2 = calc_z2();
            z1 = calc_z1();
        }
        return recombina(K, std::move(z0), std::move(z1), z2, m, na + nb - 1);
    }

    // Caso base de karatsuba_rec: exactamente mul_school (se reutiliza para
    // heredar cualquier mejora de su bucle).  La copia de las vistas cuesta
    // O(na + nb), despreciable frente a los na·nb productos.
    static std::vector<Elem> karatsuba_base(const Field& K, const Elem* a, std::size_t na, const Elem* b,
                                            std::size_t nb, bool same) {
        Poly pa(K, std::vector<Elem>(a, a + na));
        if (same) return std::move(pa.mul_school(pa).c_);
        Poly pb(K, std::vector<Elem>(b, b + nb));
        return std::move(pa.mul_school(pb).c_);
    }

    // Longitud de la mitad alta x[m..n) (0 si m >= n).
    static std::size_t mitad_alta(std::size_t n, std::size_t m) { return m < n ? n - m : 0; }

    // Producto de dos vistas recortadas; vacío si alguna lo está.
    static std::vector<Elem> producto_vistas(const Field& K, const Elem* x, std::size_t nx, const Elem* y,
                                             std::size_t ny, int par_depth) {
        if (nx == 0 || ny == 0) return {};
        return karatsuba_rec(K, x, nx, y, ny, par_depth);
    }

    // xL + xH, con xL = x[0..nL) y xH = x[m..m+nH), recortado.
    [[gnu::always_inline]] static std::vector<Elem> suma_mitades(const Field& K, const Elem* x, std::size_t nL, std::size_t nH,
                                          std::size_t m) {
        if (nH > 0) return add_views(K, x, nL, x + m, nH);
        return std::vector<Elem>(x, x + nL);
    }

    // z0 + (z1 - z0 - z2)·x^m + z2·x^{2m}, de longitud L.  z1 se corrige en
    // sitio y se recorta; el resultado reutiliza el vector de z0.
    [[gnu::always_inline]] static std::vector<Elem> recombina(const Field& K, std::vector<Elem> z0, std::vector<Elem> z1,
                                       const std::vector<Elem>& z2, std::size_t m, std::size_t L) {
        const std::size_t n1 = std::max({z1.size(), z0.size(), z2.size()});
        z1.resize(n1, K.zero());
        for (std::size_t i = 0; i < z0.size(); ++i) z1[i] = K.sub(z1[i], z0[i]);
        for (std::size_t i = 0; i < z2.size(); ++i) z1[i] = K.sub(z1[i], z2[i]);
        z1.resize(trimmed_len(K, z1.data(), z1.size()));

        std::vector<Elem> r = std::move(z0);
        r.resize(L, K.zero());
        for (std::size_t i = 0; i < z1.size(); ++i) r[m + i] = K.add(r[m + i], z1[i]);
        for (std::size_t i = 0; i < z2.size(); ++i) r[2 * m + i] = K.add(r[2 * m + i], z2[i]);
        return r;
    }

    // One Cantor-Zassenhaus splitting step: given g (product of distinct
    // degree-r irreducibles, deg g > r), return a nontrivial factor.
    // Si tras kMaxSplitAttempts intentos no hay división, la entrada no cumple
    // la precondición (ver equal_degree) y se lanza std::invalid_argument.
    //
    // Fase 9 (q impar, r >= 2): norma por Frobenius.  El original eleva a
    // (q^r - 1)/2, un exponente de r·log2(q) bits.  Como
    //     (q^r - 1)/2 = (1 + q + ... + q^(r-1)) · (q - 1)/2,
    // a^((q^r-1)/2) = N^((q-1)/2) con N = a · a^q · ... · a^(q^(r-1)), y
    // elevar a q es componer con x^q: t(x)^q = t(x^q) mod g.  Con las
    // potencias de H = x^q mod g precalculadas (Composer con k = deg g: cada
    // composición es una combinación lineal, sin productos de polinomios), N
    // cuesta r - 1 composiciones y r - 1 productos, y solo queda una potencia
    // de log2(q) bits: con q = 2^61 - 1 y r = 6, de 366 cuadrados y ~180
    // productos a 60 cuadrados y ~20 productos por intento.  El valor de b es
    // el mismo polinomio (el resto módulo g es único), así que el mcd, el
    // factor devuelto y la secuencia de intentos son idénticos; `a` se sigue
    // sacando del generador exactamente igual.  Hq = x^q módulo un múltiplo de
    // g (nulo = camino original).
    static Poly equal_degree_split(const Poly& g, int r, const Poly* Hq = nullptr) {
        const Field& K = g.field();
        const BigInt q = K.cardinality();
        const bool even_char = (K.characteristic() == 2);

        std::optional<Reducer> red;     // fase 9: solo con la norma por Frobenius
        std::optional<Composer> frob;   // t -> t^q mod g
        BigInt e_norma;                 // (q - 1)/2
        if (Hq && !even_char) {
            red.emplace(g);
            frob.emplace(*Hq % g, *red, static_cast<std::size_t>(g.degree()));
            e_norma = (q - 1) / 2;
        }

        for (int attempt = 0; attempt < kMaxSplitAttempts; ++attempt) {
            Poly a = Poly::random(K, g.degree() - 1) % g;
            if (a.degree() <= 0) continue;
            Poly b(K);
            if (frob) {
                b = norma_menos_uno(std::move(a), r, *frob, *red, e_norma);
            } else if (!even_char) {
                BigInt e = (ipow(q, static_cast<unsigned long>(r)) - 1) / 2;
                b = pow_mod(a, e, g) - one(K);
            } else {
                // Fase 9: las reducciones usan un Reducer (inverso de Newton o
                // tabla amortizados entre los s·r cuadrados) en lugar de una
                // división completa cada vez.  (En característica 2 no hay FFT
                // ni consumo del generador.)  La traza de F_{q^r} sobre F_2
                // son s·r cuadrados, con s = log2(q).
                if (!red) red.emplace(g);
                const unsigned long s = bit_length(q) - 1;
                b = traza(std::move(a), s * static_cast<unsigned long>(r), *red);
            }
            Poly d = gcd(b, g);
            if (es_factor_propio(d, g)) return d;
        }
        throw std::invalid_argument(
            "equal_degree: no se encuentra un factor propio; la entrada no es producto de "
            "irreducibles distintos de grado r");
    }

    // ¿Es d un divisor propio (ni constante ni asociado) de g?
    static bool es_factor_propio(const Poly& d, const Poly& g) { return d.degree() > 0 && d.degree() < g.degree(); }

    // N^e - 1 con N = a · a^q · ... · a^(q^(r-1)) mod g (norma por Frobenius;
    // frob eleva a q componiendo, red reduce módulo g).
    static Poly norma_menos_uno(Poly a, int r, const Composer& frob, const Reducer& red, const BigInt& e) {
        Poly N = a, t = std::move(a);
        for (int j = 1; j < r; ++j) {
            t = frob.compose(t);            // a^(q^j) mod g
            N = red.mulmod_no_rng(N, t);    // a^(1 + q + ... + q^j) mod g
        }
        return pow_mod(std::move(N), e, red) - one(red.modulus().field());
    }

    // a + a^2 + a^4 + ... (pasos términos) mod g.  La suma no se reduce: los
    // sumandos ya tienen grado < deg g.  Mismos restos: mismo resultado.
    static Poly traza(Poly a, unsigned long pasos, const Reducer& red) {
        Poly trace = zero(a.field());
        for (unsigned long i = 0; i < pasos; ++i) {
            trace = trace + a;
            a = red.mulmod(a, a);
        }
        return trace;
    }
};

}  // namespace alcp
