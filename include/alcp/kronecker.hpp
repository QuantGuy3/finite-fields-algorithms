// alcp/kronecker.hpp — Producto de polinomios por sustitución de Kronecker sobre Z (fase 4, nivel B).
//
// Idea: un polinomio a(x) = Σ a_i x^i con coeficientes enteros pequeños es el
// entero A = a(2^b) si cada coeficiente cabe en b bits.  Si b es lo bastante
// grande para que ningún coeficiente del producto se desborde, el producto de
// polinomios se lee en el producto de enteros A·B, que GMP calcula con sus
// algoritmos rápidos (Toom-Cook y FFT de Schönhage-Strassen).  Después cada
// trozo de b bits se reduce módulo p.
//
//   * F_p (Fp con GMP o Fp64): cada coeficiente ocupa un hueco.  El coeficiente
//     k del producto es Σ a_i b_{k-i} < m·(p-1)^2, con m = min(na, nb).
//   * F_q = F_p[t]/(g) de grado e: cada elemento es un polinomio en t de grado
//     < e; se coloca en un bloque de 2e-1 huecos (Kronecker en dos niveles), de
//     modo que el producto de dos elementos (grado <= 2e-2 en t) cae entero en
//     su bloque.  Cada hueco suma como mucho m·e productos.  Al desempaquetar,
//     cada bloque de 2e-1 coeficientes de F_p se reduce módulo g (los ganchos de
//     acumulación de FqT).
//
// No usa raíces de la unidad ni números aleatorios: no altera la secuencia del
// generador global.  El resultado es exactamente el producto (mismos valores
// que cualquier otro algoritmo de multiplicación).
#pragma once

#include "bigint.hpp"
#include "field.hpp"
#include "fft.hpp"
#include "fp64.hpp"
#include "fpn.hpp"

#include <algorithm>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <mutex>
#include <type_traits>
#include <vector>

#include <gmp.h>

namespace alcp::ks {

using limb = mp_limb_t;
static_assert(sizeof(limb) == 8, "kronecker.hpp supone limbs de 64 bits");

// ¿Es Field una extensión FqT (tiene cuerpo base y grado de extensión)?
template <class Field>
concept Extension = requires(const Field& K) {
    K.base_field();
    K.extension_degree();
};

namespace detail {

// dst[bit .. bit + 64·nv) |= v[0..nv) (dst con ceros en esa zona).
inline void escribir(limb* dst, std::size_t bit, const limb* v, std::size_t nv) {
    const std::size_t w = bit >> 6, s = bit & 63;
    if (s == 0) {
        for (std::size_t i = 0; i < nv; ++i) dst[w + i] |= v[i];
        return;
    }
    for (std::size_t i = 0; i < nv; ++i) {
        dst[w + i] |= v[i] << s;
        dst[w + i + 1] |= v[i] >> (64 - s);
    }
}

// out[0..nout) = bits [bit, bit + b) de src[0..nsrc) (lo que no existe, a cero).
inline void leer(const limb* src, std::size_t nsrc, std::size_t bit, std::size_t b, limb* out,
                 std::size_t nout) {
    const std::size_t w = bit >> 6, s = bit & 63;
    auto at = [&](std::size_t i) -> limb { return i < nsrc ? src[i] : 0; };
    for (std::size_t i = 0; i < nout; ++i) {
        limb x = at(w + i) >> s;
        if (s) x |= at(w + i + 1) << (64 - s);
        out[i] = x;
    }
    // Quita los bits por encima de b.
    const std::size_t sobra = nout * 64 - b;
    if (sobra > 0 && sobra < 64) out[nout - 1] &= (~limb(0)) >> sobra;
}

// dst[bit .. bit + 64) |= v en dos palabras (dst con ceros en esa zona y con
// la palabra siguiente disponible).  Es escribir() con nv = 1 (fase 6).
inline void poner(limb* dst, std::size_t bit, limb v) {
    const std::size_t w = bit >> 6, s = bit & 63;
    dst[w] |= v << s;
    if (s) dst[w + 1] |= v >> (64 - s);
}

// Bits [bit, bit + b) de src con b <= 64, en una palabra (fase 6).  Lee
// src[bit/64] y, si el hueco cruza la frontera, src[bit/64 + 1]: el llamador
// garantiza que existen.  mask = 2^b - 1 (o ~0 con b = 64).
inline limb tomar(const limb* src, std::size_t bit, limb mask) {
    const std::size_t w = bit >> 6, s = bit & 63;
    limb x = src[w] >> s;
    if (s) x |= src[w + 1] << (64 - s);
    return x & mask;
}
inline limb mascara(std::size_t b) { return b >= 64 ? ~limb(0) : (limb(1) << b) - 1; }

// Primera palabra de x (x < 2^64).  No se usa mpz_get_ui: devuelve unsigned
// long, que en Windows tiene 32 bits y truncaría p.
inline std::uint64_t palabra(const BigInt& x) { return static_cast<std::uint64_t>(mpz_getlimbn(x.get_mpz_t(), 0)); }

inline std::size_t bitlen(const BigInt& x) { return sgn(x) == 0 ? 0 : mpz_sizeinbase(x.get_mpz_t(), 2); }

// Bits de cada hueco para un producto en que cada coeficiente suma a lo sumo m
// productos de elementos < p: 2·bitlen(p-1) + bitlen(m) + 1 (m·(p-1)^2 < 2^bits).
// Fase 6: con Fp64 se calcula con palabras, sin los dos mpz temporales (p - 1 y
// m) que costaban dos reservas de memoria por producto; mismo valor.
template <class Base>
std::size_t bits_hueco(const Base& K, std::size_t m) {
    if constexpr (std::is_same_v<typename Base::Elem, std::uint64_t>) {
        const std::uint64_t pm1 = static_cast<std::uint64_t>(mpz_getlimbn(K.characteristic().get_mpz_t(), 0)) - 1;
        return 2 * static_cast<std::size_t>(std::bit_width(pm1)) + static_cast<std::size_t>(std::bit_width(m)) + 1;
    } else {
        const BigInt& p = K.characteristic();
        return 2 * bitlen(p - 1) + bitlen(BigInt(static_cast<unsigned long>(m))) + 1;
    }
}

// Valor de un elemento de cuerpo primo como limbs (vista sin copia si se puede).
struct Limbs {
    const limb* p;
    std::size_t n;
    limb uno;  // almacenamiento para el caso de una palabra
};
inline Limbs como_limbs(const BigInt& x) {
    return {mpz_limbs_read(x.get_mpz_t()), static_cast<std::size_t>(mpz_size(x.get_mpz_t())), 0};
}
inline Limbs como_limbs(std::uint64_t x) { return {nullptr, x ? 1u : 0u, x}; }
// Fase 7: elemento de FpN2 (dos palabras contiguas, la baja primero).
inline Limbs como_limbs(const alcp::detail::Palabras2& x) {
    return {reinterpret_cast<const limb*>(x.w), x.w[1] ? 2u : (x.w[0] ? 1u : 0u), 0};
}
// Fase 11: elemento de FpN<N> con N >= 3 (N palabras contiguas).
template <std::size_t N>
inline Limbs como_limbs(const alcp::detail::PalabrasN<N>& x) {
    std::size_t n = N;
    while (n > 0 && x.w[n - 1] == 0) --n;
    return {reinterpret_cast<const limb*>(x.w), n, 0};
}

// Longitud de X[0..n) sin limbs nulos al final (al menos 1): mpn_mul exige el
// último limb no nulo.
inline std::size_t largo_real(const limb* X, std::size_t n) {
    while (n > 1 && X[n - 1] == 0) --n;
    return n;
}

// C = A·B, o A^2 si B es nulo, con C de max(na + nb, minimo) + extra limbs.
// Los limbs nulos de más permiten a tomar leer la palabra siguiente del
// último hueco sin comprobar el límite (fase 6: el hueco k empieza en el bit
// k·bits y L·bits puede pasar de 64·(na + nb) cuando los coeficientes altos
// del producto son pequeños).
inline std::vector<limb> producto_enteros(const std::vector<limb>& A, const std::vector<limb>* B, std::size_t minimo,
                                          std::size_t extra) {
    const std::size_t na = largo_real(A.data(), A.size());
    const std::size_t nb = B ? largo_real(B->data(), B->size()) : na;
    std::vector<limb> C(std::max(na + nb, minimo) + extra, 0);
    if (!B)
        mpn_sqr(C.data(), A.data(), static_cast<mp_size_t>(na));
    else if (na >= nb)
        mpn_mul(C.data(), A.data(), static_cast<mp_size_t>(na), B->data(), static_cast<mp_size_t>(nb));
    else
        mpn_mul(C.data(), B->data(), static_cast<mp_size_t>(nb), A.data(), static_cast<mp_size_t>(na));
    return C;
}

// Coeficientes x[0..nx) de un cuerpo primo en huecos de bits bits.  Fase 6:
// en Fp64 cada coeficiente es una palabra y se escribe directamente (poner);
// en Fp y FpN, sus limbs.
template <class Elem>
std::vector<limb> empaquetar_primo(const Elem* x, std::size_t nx, std::size_t bits) {
    std::vector<limb> X((nx * bits + 63) / 64 + 1, 0);
    for (std::size_t i = 0; i < nx; ++i) {
        if constexpr (std::is_same_v<Elem, std::uint64_t>) {
            poner(X.data(), i * bits, x[i]);
        } else {
            auto v = como_limbs(x[i]);
            escribir(X.data(), i * bits, v.p ? v.p : &v.uno, v.n);
        }
    }
    return X;
}

// Fase 6 (F_101 y p pequeños en general): los L huecos de C reducidos módulo
// la palabra p, sin «u128 % p».
//   * bits <= 64 (cada hueco cabe en una palabra; con p = 101 hasta m < 2^49
//     coeficientes, con p < 2^30 hasta m < 2^3): se lee el hueco
//     directamente (tomar) y se reduce con Barrett de 64 bits.
//   * 64 < bits <= 128: hueco de dos palabras, reducido por trozos (hi mod p
//     con Barrett y después divq; Barrett64::dos_palabras).
// El valor de cada hueco es el coeficiente exacto (< 2^bits, sin acarreos
// entre huecos), así que el resto es el mismo.
inline std::vector<std::uint64_t> desempaquetar_palabra(const std::vector<limb>& C, std::size_t L, std::size_t bits,
                                                         std::uint64_t pw) {
    std::vector<std::uint64_t> r(L);
    const alcp::detail::Barrett64 red(pw);
    if (bits <= 64) {
        const limb mask = mascara(bits);
        for (std::size_t k = 0; k < L; ++k) r[k] = red(tomar(C.data(), k * bits, mask));
        return r;
    }
    const std::size_t nw = (bits + 63) / 64;
    std::vector<limb> t(nw);
    for (std::size_t k = 0; k < L; ++k) {
        leer(C.data(), C.size(), k * bits, bits, t.data(), nw);
        if (nw == 2) {
            r[k] = red.dos_palabras(t[1], t[0]);
        } else {
            r[k] = static_cast<std::uint64_t>(mpn_mod_1(t.data(), static_cast<mp_size_t>(largo_real(t.data(), nw)), pw));
        }
    }
    return r;
}

// Los L huecos de C reducidos en el cuerpo primo K (elementos que no son una palabra).
template <class Field>
std::vector<typename Field::Elem> desempaquetar_primo(const Field& K, const std::vector<limb>& C, std::size_t L,
                                                      std::size_t bits) {
    std::vector<typename Field::Elem> r(L);
    const std::size_t nw = (bits + 63) / 64;
    std::vector<limb> t(nw);
    BigInt v;
    for (std::size_t k = 0; k < L; ++k) {
        leer(C.data(), C.size(), k * bits, bits, t.data(), nw);
        if constexpr (requires { K.reduce_limbs(t.data(), nw); }) {
            // Fase 7 (FpN2): cada hueco se reduce con el acumulador de 5
            // palabras del cuerpo (doble REDC), sin pasar por un mpz.
            r[k] = K.reduce_limbs(t.data(), nw);
        } else {
            mpz_import(v.get_mpz_t(), nw, -1, sizeof(limb), 0, 0, t.data());
            mpz_tdiv_r(v.get_mpz_t(), v.get_mpz_t(), K.characteristic().get_mpz_t());
            r[k] = v;
        }
    }
    return r;
}

}  // namespace detail

// Producto de a[0..na) y b[0..nb) (na, nb >= 1) en el cuerpo PRIMO K, cuyos
// elementos son BigInt (Fp), palabras canónicas (Fp64) o pares de palabras
// (FpN2, fase 7).
template <class Field>
std::vector<typename Field::Elem> mul_primo(const Field& K, const typename Field::Elem* a, std::size_t na,
                                            const typename Field::Elem* b, std::size_t nb) {
    const std::size_t m = std::min(na, nb);
    // Cota de cada coeficiente del producto: m·(p-1)^2 < 2^bits.
    const std::size_t bits = detail::bits_hueco(K, m);
    const std::size_t L = na + nb - 1;
    const bool cuadrado = (a == b && na == nb);
    const std::vector<limb> A = detail::empaquetar_primo(a, na, bits);
    const std::vector<limb> B = cuadrado ? std::vector<limb>{} : detail::empaquetar_primo(b, nb, bits);
    const std::vector<limb> C = detail::producto_enteros(A, cuadrado ? nullptr : &B, (L * bits + 63) / 64, 2);
    if constexpr (std::is_same_v<typename Field::Elem, std::uint64_t>)
        return detail::desempaquetar_palabra(C, L, bits, detail::palabra(K.characteristic()));
    else
        return detail::desempaquetar_primo(K, C, L, bits);
}

// Fase 8 (FqSwar, F_(3^30) en grado 200): Kronecker con huecos de 16 bits y
// cada bloque de 2e-1 huecos redondeado a un número entero de palabras
// (W = ceil((2e-1)/4)).  Requiere K.kronecker16(m): todo hueco del producto
// (<= m·(p-1)^2) más lo que le suma la reducción módulo g ((e-1)·(p-1)^2)
// cabe en 16 bits.  Así el bloque k del producto de enteros, las palabras
// C[kW, kW + W), YA ES el acumulador de huecos de 16 bits de FqSwar
// (fq_swar.hpp) y se reduce con reducir_bloque16: no hay que leer cada hueco
// con una máscara ni reducirlo antes módulo p, y la reducción módulo g suma
// cuatro huecos por producto de palabra.  Empaquetar también es más barato
// (cada coeficiente va a un hueco alineado).  A cambio, el entero es algo más
// largo que con el ancho justo (16 frente a 15 bits en F_(3^30), grado 200),
// pero desempaquetar pasa de ~1/3 del tiempo a ~1/10.  Mismos elementos.
template <class Field>
std::vector<typename Field::Elem> mul_extension16(const Field& K, const typename Field::Elem* a, std::size_t na,
                                                  const typename Field::Elem* b, std::size_t nb) {
    using Elem = typename Field::Elem;
    const std::size_t e = K.extension_degree();
    const std::size_t W = K.palabras_bloque16();  // ceil((2e-1)/4)
    const std::size_t L = na + nb - 1;
    auto empaquetar = [&](const Elem* x, std::size_t nx) {
        std::vector<limb> X(nx * W + 1, 0);
        for (std::size_t i = 0; i < nx; ++i) {
            limb* D = X.data() + i * W;
            for (std::size_t j = 0; j < e; ++j) D[j >> 2] |= static_cast<limb>(x[i][j]) << (16 * (j & 3));
        }
        return X;
    };
    const bool cuadrado = (a == b && na == nb);
    const std::vector<limb> A = empaquetar(a, na);
    const std::vector<limb> B = cuadrado ? std::vector<limb>{} : empaquetar(b, nb);
    const std::vector<limb> C = detail::producto_enteros(A, cuadrado ? nullptr : &B, L * W, 1);
    std::vector<Elem> r;
    r.reserve(L);
    // reducir_bloque16 solo lee los huecos 0..2e-2 del bloque (sin escribir):
    // se le pasa el bloque dentro de C, sin copiarlo.
    for (std::size_t k = 0; k < L; ++k) r.push_back(K.reducir_bloque16(C.data() + k * W));
    return r;
}

// Fase 8: cuerpo primo auxiliar para la convolución por NTT de
// mul_extension_ntt (998244353 = 119·2^23 + 1, capacidad 2^23).  No es un
// cuerpo del usuario: sus tablas se piden SOLO con fft::tablas_sin_rng (raíz
// determinista; su fft_cache_ nunca se llena) y nada usa el generador global.
// La construcción comprueba la primalidad con mpz_probab_prime_p, que no usa
// el generador de bigint.hpp.  Las tablas se piden con un cerrojo (la caché
// determinista es mutable); una vez construidas son inmutables (shared_ptr a
// const) y se pueden usar sin él.
struct CampoNTT {
    static constexpr std::uint64_t kP = 998244353;
    static constexpr unsigned long kCapacidad = 23;
    // Cuándo gana la NTT a mpn_mul (mul_extension16): desde 3072 huecos en el
    // producto (L·(2e-1)) y m = min(na, nb)·e >= 768.  La NTT cuesta lo mismo
    // con operandos desequilibrados y mpn_mul no: con un operando pequeño gana
    // mpn_mul.  Medido con carga (Zen 3, µs, mpn16 / NTT): F_(3^30) 32x32
    // 99 / 84, 101x101 434 / 331, 201x201 1046 / 705, 501x501 2992 / 1518,
    // 21x21 58 / 68, 16x200 400 / 328 (m = 480), 8x200 306 / 457;
    // F_(5^10) 101x101 109 / 89, 51x51 57 / 54, 64x1000 756 / 797 (m = 640),
    // 32x200 123 / 162; F_(2^17) 64x1000 1678 / 1230, 32x1000 1265 / 1297.
    static constexpr std::size_t kMinHuecos = 3072;
    static constexpr std::size_t kMinM = 768;
    static const Fp64& campo() {
        static const Fp64 F{BigInt(static_cast<unsigned long>(kP))};
        return F;
    }
    static std::shared_ptr<const FFTTables<std::uint64_t>> tablas(unsigned long k) {
        static std::mutex m;
        std::lock_guard<std::mutex> lk(m);
        return fft::tablas_sin_rng(campo(), k);
    }
};

#if ALCP_NTT_AVX2
namespace detail {
template <class Field>
std::vector<typename Field::Elem> ntt_swar_avx2(const Field& K, const FFTTables<std::uint64_t>& tabla,
                                                const typename Field::Elem* a, std::size_t na,
                                                const typename Field::Elem* b, std::size_t nb, std::size_t n) {
    using Elem = typename Field::Elem;
    const std::size_t e = K.extension_degree();
    const std::size_t S = 2 * e - 1;
    const std::size_t L = na + nb - 1;
    const bool cuadrado = (a == b && na == nb);
    const auto* tp = &tabla;
    std::vector<Elem> r;
    r.reserve(L);
    // La convolución de fft::detail::convolve_word (camino AVX2 de 32
    // bits), pero siempre en este hilo: con estos tamaños (2^12..2^16)
    // lanzar el hilo de std::async para la segunda transformada costaba
    // más que la transformada (medido con carga: F_(3^30), grado 50, 155
    // frente a 478 µs).  Mismas transformadas, mismo resultado.
    using u32 = std::uint32_t;
    const auto& T = tp->word.w32;
    const std::uint64_t P = tp->word.p;
    auto empaquetar32 = [&](const Elem* x, std::size_t nx, std::vector<u32>& X) {
        X.assign(n, 0);
        for (std::size_t i = 0; i < nx; ++i)
            for (std::size_t j = 0; j < e; ++j) X[i * S + j] = static_cast<u32>(x[i][j]);
    };
    std::vector<u32> wa, wb;
    empaquetar32(a, na, wa);
    fft::word::avx2::dif(T, wa.data(), n);
    if (cuadrado) {
        fft::word::avx2::punto(T, wa.data(), wa.data(), n);
    } else {
        empaquetar32(b, nb, wb);
        fft::word::avx2::dif(T, wb.data(), n);
        fft::word::avx2::punto(T, wa.data(), wb.data(), n);
    }
    fft::word::avx2::dit(T, wa.data(), n);
    // [0, 4P) -> [0, P), como convolve_word: el coeficiente exacto.
    std::vector<std::uint64_t> s(S);
    for (std::size_t i = 0; i < L; ++i) {
        for (std::size_t j = 0; j < S; ++j)
            s[j] = fft::word::red(fft::word::red(wa[i * S + j], 2 * P), P);
        r.push_back(K.reducir_carriles(s.data()));
    }
    return r;
}
}  // namespace detail
#endif

// Fase 8 (FqSwar): la misma sustitución en dos niveles (bloques de S = 2e-1
// huecos), pero el producto de los dos vectores de huecos se hace con la NTT
// en palabras de Fp64 (AVX2 de 32 bits si se puede) módulo 998244353 en lugar
// de con mpn_mul: cada hueco del producto es <= m·(p-1)^2 < 998244353, así que
// la convolución módulo P es la exacta.  Con la GMP de MinGW (mpn_mul de ~3000
// limbs: ~1 ms) la NTT es bastante más rápida.  Cada bloque se reduce después
// con reducir_carriles (módulo p, empaquetado en huecos de 16 bits y
// reducción módulo g).  El llamador (mul_extension) elige este camino y
// comprueba que m·(p-1)^2 < 2^29 y L·S <= 2^23.  Mismos
// elementos que cualquier otro producto.
template <class Field>
std::vector<typename Field::Elem> mul_extension_ntt(const Field& K, const typename Field::Elem* a, std::size_t na,
                                                    const typename Field::Elem* b, std::size_t nb) {
    using Elem = typename Field::Elem;
    const std::size_t e = K.extension_degree();
    const std::size_t S = 2 * e - 1;
    const std::size_t L = na + nb - 1;
    const std::size_t Lout = L * S;  // = ((na-1)·S + e) + ((nb-1)·S + e) - 1
    const unsigned long k = fft::ceil_log2(Lout);
    const auto tp = CampoNTT::tablas(k);
    const bool cuadrado = (a == b && na == nb);
    const std::size_t n = std::size_t(1) << k;
    std::vector<Elem> r;
    r.reserve(L);
#if ALCP_NTT_AVX2
    if (tp->word.w32.p != 0) return detail::ntt_swar_avx2(K, *tp, a, na, b, nb, n);
#endif
    // Sin AVX2 (o sin optimización): la convolución de la librería.
    auto empaquetar = [&](const Elem* x, std::size_t nx) {
        std::vector<std::uint64_t> X((nx - 1) * S + e);
        for (std::size_t i = 0; i < nx; ++i)
            for (std::size_t j = 0; j < e; ++j) X[i * S + j] = x[i][j];
        return X;
    };
    const std::vector<std::uint64_t> A = empaquetar(a, na);
    std::vector<std::uint64_t> C;
    if (cuadrado)
        C = fft::detail::convolve_word(*tp, A, A, n, Lout);
    else
        C = fft::detail::convolve_word(*tp, A, empaquetar(b, nb), n, Lout);
    for (std::size_t i = 0; i < L; ++i) r.push_back(K.reducir_carriles(C.data() + i * S));
    return r;
}

// ¿Usa mul_extension la NTT (mul_extension_ntt) en FqSwar?  Producto grande y
// no muy desequilibrado (CampoNTT::kMinHuecos y kMinM), huecos de 29 bits como
// mucho y transformada dentro de la capacidad de 998244353.
template <class Field>
bool conviene_ntt_swar(const Field& K, std::size_t na, std::size_t nb, std::size_t m) {
    const std::size_t huecos = (na + nb - 1) * (2 * K.extension_degree() - 1);
    return huecos >= CampoNTT::kMinHuecos && m >= CampoNTT::kMinM && K.bits_justos(m) <= 29 &&
           fft::ceil_log2(huecos) <= CampoNTT::kCapacidad;
}

namespace detail {

// Coeficientes x[0..nx) de una extensión de grado e: bloques de 2e-1 huecos
// de bits bits, con los e coeficientes de cada elemento al principio.
template <class Elem>
std::vector<limb> empaquetar_extension(const Elem* x, std::size_t nx, std::size_t e, std::size_t bits) {
    const std::size_t bloque = 2 * e - 1;
    std::vector<limb> X((nx * bloque * bits + 63) / 64 + 1, 0);
    for (std::size_t i = 0; i < nx; ++i)
        for (std::size_t j = 0; j < e; ++j) {
            auto v = como_limbs(x[i][j]);
            if (v.n) escribir(X.data(), (i * bloque + j) * bits, v.p ? v.p : &v.uno, v.n);
        }
    return X;
}

// FqSwar: cada hueco (<= 62 bits) se lee con una máscara, sin reducirlo: la
// reducción del cuerpo (reducir_carriles) reduce módulo p y módulo g.
template <class Field>
std::vector<typename Field::Elem> desempaquetar_carriles(const Field& K, const std::vector<limb>& C, std::size_t L,
                                                         std::size_t bloque, std::size_t bits) {
    std::vector<typename Field::Elem> r;
    r.reserve(L);
    const limb mask = mascara(bits);
    std::vector<std::uint64_t> s(bloque);
    for (std::size_t k = 0; k < L; ++k) {
        const std::size_t b0 = k * bloque * bits;
        for (std::size_t j = 0; j < bloque; ++j) s[j] = tomar(C.data(), b0 + j * bits, mask);
        r.push_back(K.reducir_carriles(s.data()));
    }
    return r;
}

// Fase 6, Fq64 con huecos de <= 64 bits (F_(3^30): 18 bits en grado
// 200; F_256: 16-24 bits): cada hueco se lee directamente en su
// acumulador de Fp64 (u128) SIN reducirlo módulo p.  El acumulador es
// una suma sin reducir por definición y acc_reduce de FqT reduce módulo
// p (Fp64::acc_reduce acepta cualquier valor de 128 bits) y módulo g,
// así que el elemento resultante es el mismo; se ahorran la lectura
// genérica (leer) y el mpn_mod_1 de cada hueco.
template <class Field>
std::vector<typename Field::Elem> desempaquetar_extension_palabra(const Field& K, const std::vector<limb>& C,
                                                                  std::size_t L, std::size_t bloque, std::size_t bits) {
    std::vector<typename Field::Elem> r;
    r.reserve(L);
    typename Field::Acc acc;
    const limb mask = mascara(bits);
    for (std::size_t k = 0; k < L; ++k) {
        K.acc_clear(acc);
        const std::size_t b0 = k * bloque * bits;
        for (std::size_t j = 0; j < bloque; ++j) acc[j] = tomar(C.data(), b0 + j * bits, mask);
        r.push_back(K.acc_reduce(acc));
    }
    return r;
}

// Un hueco t[0..nw) reducido en el cuerpo base.
template <class Base>
typename Base::Elem reducir_hueco(const Base& base, std::vector<limb>& t, std::size_t nw, BigInt& v) {
    const BigInt& p = base.characteristic();
    if constexpr (std::is_same_v<typename Base::Elem, std::uint64_t>) {
        return static_cast<std::uint64_t>(
            mpn_mod_1(t.data(), static_cast<mp_size_t>(largo_real(t.data(), nw)), static_cast<limb>(palabra(p))));
    } else if constexpr (requires { base.reduce_limbs(t.data(), nw); }) {
        // Fase 14 (extensiones sobre FpN): el hueco se reduce con el
        // acumulador del cuerpo base, como en mul_primo.  Con FpN<3> y
        // FpN<4> el hueco vale a·b·R^2 y sale la forma de Montgomery
        // del coeficiente, que es lo que espera acc_set.
        return base.reduce_limbs(t.data(), nw);
    } else {
        mpz_import(v.get_mpz_t(), nw, -1, sizeof(limb), 0, 0, t.data());
        mpz_tdiv_r(v.get_mpz_t(), v.get_mpz_t(), p.get_mpz_t());
        return v;
    }
}

// Los L bloques de C reducidos en la extensión K (sin gancho de carriles).
template <class Field>
std::vector<typename Field::Elem> desempaquetar_extension(const Field& K, const std::vector<limb>& C, std::size_t L,
                                                          std::size_t bloque, std::size_t bits) {
    if constexpr (std::is_same_v<std::decay_t<decltype(K.base_field())>, alcp::Fp64>) {
        if (bits <= 64) return desempaquetar_extension_palabra(K, C, L, bloque, bits);
    }
    const auto& base = K.base_field();
    std::vector<typename Field::Elem> r;
    r.reserve(L);
    typename Field::Acc acc;
    const std::size_t nw = (bits + 63) / 64;
    std::vector<limb> t(nw);
    BigInt v;
    for (std::size_t k = 0; k < L; ++k) {
        K.acc_clear(acc);
        for (std::size_t j = 0; j < bloque; ++j) {
            leer(C.data(), C.size(), (k * bloque + j) * bits, bits, t.data(), nw);
            base.acc_set(acc[j], reducir_hueco(base, t, nw, v));
        }
        r.push_back(K.acc_reduce(acc));
    }
    return r;
}

}  // namespace detail

// Producto de a[0..na) y b[0..nb) en la EXTENSIÓN K = F_p[t]/(g) de grado e
// (FqT): Kronecker en dos niveles, bloques de 2e-1 huecos por coeficiente.
template <class Field>
    requires Extension<Field>
std::vector<typename Field::Elem> mul_extension(const Field& K, const typename Field::Elem* a, std::size_t na,
                                                const typename Field::Elem* b, std::size_t nb) {
    const std::size_t e = K.extension_degree();
    const std::size_t m = std::min(na, nb) * e;
    std::size_t bits = detail::bits_hueco(K.base_field(), m);
    // Fase 7: un cuerpo con el gancho de reducción de bloques (FqSwar,
    // fq_swar.hpp) reduce cada bloque de 2e-1 huecos de 64 bits él mismo
    // (fase 8: reducir_carriles; antes reducir_huecos, en cascada).  Con
    // huecos de más de 62 bits (imposible en la práctica con p < 2^16) se usa
    // el camino de Fq64, que da los mismos elementos.
    constexpr bool kGanchoHuecos = requires(const std::uint64_t* s) {
        K.reducir_carriles(s);
        K.como_fq64();
    };
    // Fase 8, con FqSwar y por orden: la NTT (mul_extension_ntt) si el
    // producto es grande y no muy desequilibrado (CampoNTT::kMinHuecos y
    // kMinM); huecos de 16 bits alineados (mul_extension16) si todos caben en
    // 16 bits también tras la reducción módulo g; si no, mpn_mul con huecos
    // del ancho justo m·(p-1)^2 < 2^bits en lugar de la cota
    // 2·bitlen(p-1) + bitlen(m) + 1.  Cada hueco sigue siendo el coeficiente
    // exacto, sin acarreos.
    if constexpr (kGanchoHuecos) {
        if (conviene_ntt_swar(K, na, nb, m)) return mul_extension_ntt(K, a, na, b, nb);
        if (K.kronecker16(m)) return mul_extension16(K, a, na, b, nb);
        bits = K.bits_justos(m);
        if (bits > 62) return mul_extension(K.como_fq64(), a, na, b, nb);
    }
    const std::size_t bloque = 2 * e - 1;
    const std::size_t L = na + nb - 1;
    const bool cuadrado = (a == b && na == nb);
    const std::vector<limb> A = detail::empaquetar_extension(a, na, e, bits);
    const std::vector<limb> B = cuadrado ? std::vector<limb>{} : detail::empaquetar_extension(b, nb, e, bits);
    // Dos limbs nulos de más para detail::tomar (ver producto_enteros; fase 6).
    const std::vector<limb> C =
        detail::producto_enteros(A, cuadrado ? nullptr : &B, (L * bloque * bits + 63) / 64, 2);
    if constexpr (kGanchoHuecos)
        return detail::desempaquetar_carriles(K, C, L, bloque, bits);
    else
        return detail::desempaquetar_extension(K, C, L, bloque, bits);
}

}  // namespace alcp::ks
