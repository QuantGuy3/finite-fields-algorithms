// alcp/fpn.hpp — F_p de tamaño fijo en N palabras de máquina (fase 7, propuesta 3).
//
// Tres cuerpos:
//   * FpN<2> (fase 7): p de 63 a 128 bits.  Representante canónico.
//   * FpN<3> y FpN<4> (fase 11): p de 129 a 192 y de 193 a 256 bits.  Forma de
//     Montgomery por dentro; ver el comentario de la plantilla general.
// Lo que sigue describe FpN<2>, la especialización escrita a mano.
//
// FpN<2> (= FpN2) es el cuerpo primo para p de DOS palabras: cubre el hueco entre
// Fp64 (p < 2^62, fp64.hpp) y Fp (GMP, cualquier p).  El binding lo elige para
// 2^62 <= p < 2^128 (fits()); el constructor admite además cualquier primo impar
// p < 2^128, lo que permite probarlo con primos pequeños con NTT (193, 257, 577,
// 998244353...) y comparar su consumo del generador con el de Fp.  p = 2 se
// rechaza (Montgomery exige p impar; Fp64 ya cubre p = 2).
//
// Igual que Fp64, modela el MISMO concepto FiniteField que Fp (field.hpp) con
// su misma interfaz pública (from_int(BigInt), to_bigint, cardinality() como
// BigInt, pow con exponente BigInt, fft_capacity/fft_base_root...), así que
// Poly<FpN2>, la FFT genérica y fast.hpp funcionan sin cambios.  Solo cambia la
// representación: un elemento son dos palabras (lo, hi) en lugar de un mpz, y
// ninguna operación reserva memoria (en Fp, cerca del 40 % del tiempo de
// factor() en F_(2^127-1) era malloc; docs/optimizacion/investigacion-fase6.md,
// tema 1).
//
// Comportamiento observable idéntico al de Fp:
//   * el elemento es el representante CANÓNICO en [0, p) (no la forma de
//     Montgomery), así que operator< (orden canónico de factor()), eq, is_one y
//     to_bigint son los mismos que con BigInt;
//   * las mismas excepciones y mensajes (p no primo, invertir 0, 0^k con k < 0);
//   * random() y fft_base_root() hacen EXACTAMENTE las mismas llamadas a
//     rand_below que Fp (una por elemento; rand_below(p - 1) por candidato a
//     raíz), de modo que factor(), equal_degree y la primera tabla FFT siguen
//     el mismo camino.  Los productos de polinomios deciden cuándo piden la
//     raíz con la regla «original» de Poly::mul (L >= 64), independiente del
//     backend de la NTT, así que el generador se consume en el mismo momento.
//
// Reducción: Montgomery con R = 2^128 aplicada DOS veces sobre el
// representante canónico (prototipo de la fase 6, bench/experimentos/fase6/fpn):
//     x mod p = REDC( REDC(x) · (R^2 mod p) )
// La primera REDC da x·R^-1 (mod p); la segunda multiplica por R^2·R^-1 = R.
// Cada REDC son dos pasos de una palabra.  Así se evita la división de 256 bits
// entre 128 y no hace falta convertir los elementos a la forma de Montgomery
// (que haría no triviales el orden, la igualdad y las conversiones).
// pow() sí trabaja en forma de Montgomery dentro de la cadena de cuadrados (una
// sola REDC por producto), como Fp64::pow: mismo resultado, otra representación
// solo dentro del bucle.
//
// Acumulación perezosa (ganchos de field.hpp): Acc = 5 palabras, suma exacta de
// productos < p^2 < 2^256 (caben 2^64 términos sin desbordar la quinta).
// acc_reduce pliega la quinta palabra con 2^256 ≡ R^2 (mod p) y reduce las
// cuatro restantes con la doble REDC, que acepta cualquier valor < 2^256.
//
// FFT: no hay NTT especializada.  fft::tables, fast::dft/idft y
// mul(MulAlgo::FFT) funcionan con la FFT genérica de fft.hpp (mariposas con
// K.mul) y dan lo mismo que Fp, pero la regla Auto de Poly::mul nunca la elige
// para FpN2: pierde con el escolar/Karatsuba y, desde 128 coeficientes, con
// Kronecker (polynomial.hpp, prefer_fft y prefer_kronecker).  Lo que sí se
// reproduce es CUÁNDO Poly<Fp> pediría la raíz (pide_raiz_como_fp), para
// consumir el generador igual.  F_(2^127-1) y la mayoría de primos de 128 bits
// tienen capacidad FFT 1; los de la forma k·2^m + 1 (81·2^121 + 1,
// 2^64 - 2^32 + 1, 43·2^94 + 1) sí la admiten y se prueban en
// tests/test_fase7_fpn.cpp.
//
// Requiere un compilador con unsigned __int128 (GCC/Clang de 64 bits) y una GMP
// con limbs de 64 bits.
#pragma once

#include "bigint.hpp"
#include "errors.hpp"
#include "fft_tables.hpp"
#include "field.hpp"

#include <compare>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <string>
#include <type_traits>

// Mayor N con FpN<N> implementado.  Permite a un programa que se compila
// también contra versiones anteriores de la librería (bench/bench_suite.cpp)
// saber si FpN<3> y FpN<4> existen.
#define ALCP_FPN_PALABRAS_MAX 4

namespace alcp {

static_assert(GMP_NUMB_BITS == 64, "FpN requiere una GMP con limbs de 64 bits");

namespace detail {

// Elemento de FpN<2>: representante canónico en [0, p) en dos palabras,
// w[0] la baja y w[1] la alta (en este orden y sin relleno, como dos limbs de
// GMP: kronecker.hpp lo lee como un número de dos limbs).  operator< compara
// primero la palabra alta: es el orden numérico, el mismo que el de BigInt.
struct Palabras2 {
    std::uint64_t w[2] = {0, 0};
    friend bool operator==(const Palabras2& a, const Palabras2& b) { return a.w[0] == b.w[0] && a.w[1] == b.w[1]; }
    friend bool operator<(const Palabras2& a, const Palabras2& b) {
        return a.w[1] != b.w[1] ? a.w[1] < b.w[1] : a.w[0] < b.w[0];
    }
};

// Fase 11: elemento de FpN<N> con N >= 3, en N palabras contiguas y sin
// relleno (kronecker.hpp las lee como N limbs), w[0] la baja.  A diferencia de
// Palabras2, lo que se guarda es la FORMA DE MONTGOMERY del elemento,
// a·2^(64·N) mod p: es única en [0, p), así que operator== sigue siendo la
// igualdad del cuerpo, pero el orden de las palabras NO es el orden numérico.
// Por eso el tipo no define operator<: el orden canónico lo da FpN::menor.
template <std::size_t N>
struct PalabrasN {
    std::uint64_t w[N] = {};
    friend bool operator==(const PalabrasN& a, const PalabrasN& b) {
        std::uint64_t d = 0;
        for (std::size_t i = 0; i < N; ++i) d |= a.w[i] ^ b.w[i];
        return d == 0;
    }
};

}  // namespace detail

// Las primitivas de FpN<N> son cortas y se llaman desde los bucles internos
// de Poly.  En una unidad de traducción grande el compilador dejaba de
// inlinearlas (medido: el producto pasaba de 24 a 30 ns y la resta de 4,8 a
// 10 ns), así que se fuerza.
#if defined(__GNUC__) || defined(__clang__)
#define ALCP_FPN_IN [[gnu::always_inline]] inline
#else
#define ALCP_FPN_IN inline
#endif

// F_p con p de N palabras.  N = 2 es la especialización de más abajo (fase 7,
// escrita a mano sobre unsigned __int128, con el representante canónico).
// Esta plantilla general es la de la fase 11 y cubre N = 3 (p de 129 a 192
// bits) y N = 4 (p de 193 a 256 bits).
//
// Misma interfaz y mismo comportamiento observable que Fp (mismas excepciones
// y mensajes, mismo consumo del generador aleatorio), pero otro diseño por
// dentro que FpN<2>: los elementos se guardan en forma de Montgomery con
// R = 2^(64·N).  Con el representante canónico cada producto y cada reducción
// del acumulador perezoso necesitaban DOS reducciones de Montgomery y un
// producto por R^2 (56 multiplicaciones de palabra con N = 4); en forma de
// Montgomery basta una (20), y medido la reducción pasa de 45 a ~20 ns.  El
// precio es convertir al entrar y al salir (from_int, to_bigint, random) y
// que el orden canónico ya no es el de las palabras (menor()).
//
// Solo admite p del rango natural de N (64·(N-1) < bits(p) <= 64·N): la
// reducción del acumulador pliega los bits altos por encima de R·2^(bits-1), y
// eso exige que sobren menos de 64 bits en la palabra alta de p.
//
// Lo que NO cambia frente a Fp: inv es el mismo mpz_invert (sobre vistas de
// solo lectura), y los productos largos de polinomios siguen siendo un mpn_mul
// de Kronecker; ahí solo se ahorra la reducción de cada coeficiente.
template <std::size_t N>
class FpN {
    static_assert(N == 3 || N == 4, "FpN: solo están implementados N = 2, 3 y 4");
    using u64 = std::uint64_t;
    using u128 = unsigned __int128;

public:
    using Elem = detail::PalabrasN<N>;
    // Acumulador perezoso: suma exacta en 2N + 1 palabras (w[2N] la más alta)
    // de productos de formas de Montgomery, es decir, de valores a·b·R^2.
    struct Acc {
        u64 w[2 * N + 1] = {};
    };

    static constexpr unsigned kMinBits = 64 * (N - 1) + 1;
    static constexpr unsigned kMaxBits = 64 * N;

    // ¿Es p del rango de FpN<N>?  Solo el tamaño; la primalidad la comprueba
    // el constructor.
    static bool fits(const BigInt& p) {
        if (sgn(p) <= 0) return false;
        const std::size_t b = bit_length(p);
        return b >= kMinBits && b <= kMaxBits;
    }

    explicit FpN(BigInt p) : pbig_(std::move(p)) {
        // Mismo mensaje y misma excepción que Fp para un p no primo.
        if (!is_prime(pbig_))
            throw std::invalid_argument(pbig_.get_str() + " is not prime; cannot build F_p");
        if (!fits(pbig_))
            throw std::invalid_argument("FpN<" + std::to_string(N) + ">: p = " + pbig_.get_str() + " debe ser un primo de " +
                                        std::to_string(kMinBits) + " a " + std::to_string(kMaxBits) + " bits (use Fp)");
        p_ = from_mpz(pbig_.get_mpz_t());
        // -p^(-1) mod 2^64 por iteración de Newton (3 bits correctos -> 96).
        u64 x = p_.w[0];
        for (int i = 0; i < 5; ++i) x *= 2 - p_.w[0] * x;
        pinv_ = ~x + 1;
        const BigInt R = BigInt(1) << static_cast<mp_bitcnt_t>(64 * N);
        R1_ = from_mpz(BigInt(R % pbig_).get_mpz_t());
        R2_ = from_mpz(BigInt(R * R % pbig_).get_mpz_t());
        R3_ = from_mpz(BigInt(R * R % pbig_ * R % pbig_).get_mpz_t());
        // Pliegue del acumulador: h = bits que sobran en la palabra alta de p
        // (0..63) y C = 2^c mod p, con c = 128·N - h - 1 (ver acc_reduce).
        h_ = static_cast<unsigned>(kMaxBits - bit_length(pbig_));
        const BigInt c = (BigInt(1) << static_cast<mp_bitcnt_t>(128 * N - h_ - 1)) % pbig_;
        C_ = from_mpz(c.get_mpz_t());
    }

    // --- field data ---------------------------------------------------------
    const BigInt& characteristic() const { return pbig_; }
    BigInt cardinality() const { return pbig_; }

    // Igualdad de cuerpos: el mismo p.
    bool operator==(const FpN& o) const { return p_ == o.p_; }

    // --- constants & coercion ----------------------------------------------
    Elem zero() const { return {}; }
    Elem one() const { return R1_; }

    // (a mod p), también para a negativo o enorme (como mpz_fdiv_r).
    Elem from_int(const BigInt& a) const {
        mpz_srcptr z = a.get_mpz_t();
        const std::size_t n = mpz_size(z);
        if (mpz_sgn(z) >= 0 && n <= 2 * N + 1) {
            if (n <= N) {
                const Elem v = from_mpz(z);
                if (menor_palabras(v, p_)) return a_montgomery(v);
            }
            // Hasta 2N + 1 palabras: la reducción del acumulador da x·R^(-1)
            // (como residuo), y el producto de Montgomery por R^3, x·R.
            return mont_mul(reduce_limbs(mpz_limbs_read(z), n), R3_);
        }
        BigInt r;
        mpz_fdiv_r(r.get_mpz_t(), z, pbig_.get_mpz_t());  // en [0, p)
        return a_montgomery(from_mpz(r.get_mpz_t()));
    }

    // (v mod p) para un entero de máquina con signo, sin pasar por un mpz.
    // Mismo valor que from_int(BigInt(v)).  |v| < 2^64 < p siempre.
    Elem from_i64(long long v) const {
        Elem r;
        r.w[0] = v >= 0 ? static_cast<u64>(v) : 0ULL - static_cast<u64>(v);
        r = a_montgomery(r);
        return v >= 0 ? r : neg(r);
    }

    // Misma llamada al generador que Fp::random (misma secuencia).
    Elem random() const { return a_montgomery(from_mpz(rand_below(pbig_).get_mpz_t())); }

    // --- arithmetic ---------------------------------------------------------
    // Suma, resta y opuesto no dependen de la forma (son lineales).  Sin
    // saltos dependientes de los datos (ver corrige).
    ALCP_FPN_IN Elem add(const Elem& a, const Elem& b) const {
        u64 s[N];
        u64 c = 0;
        for (std::size_t i = 0; i < N; ++i) {
            const u128 t = static_cast<u128>(a.w[i]) + b.w[i] + c;
            s[i] = static_cast<u64>(t);
            c = static_cast<u64>(t >> 64);
        }
        return corrige(s, c);  // a + b < 2p
    }
    ALCP_FPN_IN Elem sub(const Elem& a, const Elem& b) const {
        Elem d;
        u64 br = 0;
        for (std::size_t i = 0; i < N; ++i) {
            const u128 t = static_cast<u128>(a.w[i]) - b.w[i] - br;
            d.w[i] = static_cast<u64>(t);
            br = static_cast<u64>(t >> 64) & 1U;
        }
        const u64 m = 0ULL - br;  // con préstamo (a < b) se suma p
        u64 c = 0;
        for (std::size_t i = 0; i < N; ++i) {
            const u128 t = static_cast<u128>(d.w[i]) + (p_.w[i] & m) + c;
            d.w[i] = static_cast<u64>(t);
            c = static_cast<u64>(t >> 64);
        }
        return d;
    }
    ALCP_FPN_IN Elem neg(const Elem& a) const { return sub(Elem{}, a); }  // 0 - 0 = 0; si no, p - a
    // (a·R)(b·R)·R^(-1) = (a·b)·R: un producto y una sola reducción.
    ALCP_FPN_IN Elem mul(const Elem& a, const Elem& b) const { return mont_mul(a, b); }

    // Inverso con mpz_invert sobre vistas de solo lectura de las palabras de a
    // y de p.  Las palabras de a valen a·R, y su inverso, a^(-1)·R^(-1): el
    // producto de Montgomery por R^3 lo deja en a^(-1)·R.  Sin estado
    // compartido: vale en las regiones paralelas.
    Elem inv(const Elem& a) const {
        if (is_zero(a)) throw division_by_zero("0 is not invertible in F_p");
        mpz_t za, zp;
        mpz_roinit_n(za, reinterpret_cast<const mp_limb_t*>(a.w), static_cast<mp_size_t>(palabras(a)));
        mpz_roinit_n(zp, reinterpret_cast<const mp_limb_t*>(p_.w), static_cast<mp_size_t>(N));
        BigInt r;
        mpz_invert(r.get_mpz_t(), za, zp);  // en [0, p)
        return mont_mul(from_mpz(r.get_mpz_t()), R3_);
    }
    Elem div(const Elem& a, const Elem& b) const { return mul(a, inv(b)); }

    // a^k para cualquier entero k (negativo -> inverso primero; 0^k con k < 0
    // lanza alcp::division_by_zero).
    Elem pow(const Elem& a, const BigInt& k) const {
        if (sgn(k) < 0) {
            if (is_zero(a)) throw division_by_zero("0 is not invertible in F_p");
            const BigInt mk_ = -k;
            return pow_nonneg(inv(a), mk_.get_mpz_t());
        }
        return pow_nonneg(a, k.get_mpz_t());
    }

    // --- acumulación perezosa (ganchos opcionales, ver field.hpp) -----------
    // El acumulador vale R^2 veces la suma «de verdad»: cada producto de dos
    // formas de Montgomery aporta a·b·R^2, y acc_set guarda a·R desplazado N
    // palabras (a·R·R).  acc_reduce divide una vez por R y devuelve la forma
    // de Montgomery del resultado.
    ALCP_FPN_IN void acc_clear(Acc& s) const { s = Acc{}; }
    ALCP_FPN_IN void acc_set(Acc& s, const Elem& a) const {
        s = Acc{};
        for (std::size_t i = 0; i < N; ++i) s.w[N + i] = a.w[i];
    }
    // s += a·b, exacto en las 2N + 1 palabras.  Fila i: suma a[i]·b sobre
    // s[i..i+N) con su cadena de acarreo, y el acarreo de la fila entra en
    // s[i+N] junto con el bit `sube` que dejó la fila anterior en esa misma
    // posición (a[i]·b[j] + s[i+j] + c <= 2^128 - 1: no desborda).  La palabra
    // 2N solo recibe ese bit: harían falta 2^64 términos para desbordarla.
    // (Medidas descartadas: por columnas, 2,6 veces más lento con este
    // compilador; el producto aparte y una sola cadena de suma, un 15 %.)
    ALCP_FPN_IN void acc_fma(Acc& s, const Elem& a, const Elem& b) const {
        u64 sube = 0;
        for (std::size_t i = 0; i < N; ++i) {
            u64 c = 0;
            for (std::size_t j = 0; j < N; ++j) {
                const u128 x = static_cast<u128>(a.w[i]) * b.w[j] + s.w[i + j] + c;
                s.w[i + j] = static_cast<u64>(x);
                c = static_cast<u64>(x >> 64);
            }
            const u128 y = static_cast<u128>(s.w[i + N]) + c + sube;
            s.w[i + N] = static_cast<u64>(y);
            sube = static_cast<u64>(y >> 64);
        }
        s.w[2 * N] += sube;
    }
    // t·R^(-1) mod p para CUALQUIER contenido t de las 2N + 1 palabras.
    //
    // Una REDC da (t + m·p) / R < t/R + p, que solo queda cerca de p si
    // t < p·R.  Para llegar ahí se pliega lo que sobra por arriba, sin
    // cambiar t módulo p:
    //   * la palabra 2N:  w·2^(128·N) ≡ w·R2;
    //   * los bits desde c = 128·N - h - 1 (h = bits libres en la palabra alta
    //     de p), que son a lo sumo h + 1 <= 64:  hi·2^c ≡ hi·C.
    // Queda lo + hi·C + w·R2 con lo < 2^c <= R·p, hi·C < 2^(h+1)·p <= 2R y
    // w·R2 < 2^64·p: menos que R^2 (cabe en 2N palabras), y su REDC es menor
    // que 2p + 2 + 2^64 < 3p.  Dos restas condicionales lo dejan en [0, p).
    // (La cota es holgada: la segunda resta solo actuaría si la REDC diera 2p
    // o más, y eso exige a la vez un p pegado a una potencia de dos y un R2
    // grande, que no se dan juntos; no se ha encontrado ningún contenido que
    // la necesite.  Se deja porque cuesta ~2 ns y hace que el resultado sea
    // correcto por la cota demostrada, sin depender de ese argumento.)
    ALCP_FPN_IN Elem acc_reduce(Acc& s) const { return reduce_acc(s.w); }

    // Valor de t[0..n) (n limbs, sin signo) por R^(-1), módulo p.  Lo usa el
    // desempaquetado de Kronecker (kronecker.hpp, mul_primo): cada hueco es un
    // coeficiente exacto del producto de las formas de Montgomery (a·b·R^2),
    // de hasta 2·64·N + bitlen(m) + 1 bits, que cabe en el acumulador.
    Elem reduce_limbs(const mp_limb_t* t, std::size_t n) const {
        u64 s[2 * N + 1] = {};
        if (n <= 2 * N + 1) {
            for (std::size_t i = 0; i < n; ++i) s[i] = static_cast<u64>(t[i]);
            return reduce_acc(s);
        }
        // Más palabras (no ocurre con Kronecker): resto con GMP y después una
        // sola división por R.
        mpz_t z;
        while (n > 0 && t[n - 1] == 0) --n;
        mpz_roinit_n(z, t, static_cast<mp_size_t>(n));
        BigInt r;
        mpz_tdiv_r(r.get_mpz_t(), z, pbig_.get_mpz_t());
        const Elem v = from_mpz(r.get_mpz_t());
        for (std::size_t i = 0; i < N; ++i) s[i] = v.w[i];
        return reduce_acc(s);
    }

    // --- predicates ---------------------------------------------------------
    bool eq(const Elem& a, const Elem& b) const { return a == b; }
    bool is_zero(const Elem& a) const {
        u64 d = 0;
        for (std::size_t i = 0; i < N; ++i) d |= a.w[i];
        return d == 0;
    }
    bool is_one(const Elem& a) const { return a == R1_; }
    // Orden canónico (el de los representantes en [0, p), el mismo que el de
    // BigInt en Fp).  Poly lo usa para ordenar los factores de factor().
    bool menor(const Elem& a, const Elem& b) const { return menor_palabras(canonico(a), canonico(b)); }

    // --- conversion ---------------------------------------------------------
    // Representante canónico en [0, p), como N palabras (w[0] la baja).
    Elem canonico(const Elem& a) const {
        Elem uno;
        uno.w[0] = 1;
        return mont_mul(a, uno);  // (a·R)·1·R^(-1)
    }
    BigInt to_bigint(const Elem& a) const {
        BigInt r;
        const Elem v = canonico(a);
        const std::size_t n = palabras(v);
        if (n == 0) return r;
        mp_limb_t* d = mpz_limbs_write(r.get_mpz_t(), static_cast<mp_size_t>(N));
        for (std::size_t i = 0; i < N; ++i) d[i] = v.w[i];
        mpz_limbs_finish(r.get_mpz_t(), static_cast<mp_size_t>(n));
        return r;
    }
    std::string to_string(const Elem& a) const { return to_bigint(a).get_str(); }

    // En F_p la raíz p-ésima de a es a (ver Fp::pth_root).
    Elem pth_root(const Elem& a) const { return a; }

    // --- FFT support --------------------------------------------------------
    // Mayor k con 2^k | (p - 1).  p es impar: p - 1 solo cambia la palabra baja.
    unsigned long fft_capacity() const {
        u64 lo = p_.w[0] - 1;
        unsigned long k = 0;
        for (std::size_t i = 0; lo == 0; k += 64) lo = p_.w[++i];  // p > 2^64: alguna palabra no es nula
        return k + static_cast<unsigned long>(__builtin_ctzll(lo));
    }

    // Mismo procedimiento y MISMO consumo del generador que Fp::fft_base_root.
    const Elem& fft_base_root() const {
        if (!base_root_ready_) {
            const unsigned long cap = fft_capacity();
            const BigInt cofactor = (pbig_ - 1) >> cap;
            const BigInt half = (cap == 0) ? BigInt(0) : (BigInt(1) << (cap - 1));
            const BigInt pm1 = pbig_ - 1;
            while (true) {
                const BigInt xb = rand_below(pm1) + 1;  // x en [1, p-1]
                const Elem cand = pow(a_montgomery(from_mpz(xb.get_mpz_t())), cofactor);
                if (cap == 0 || !is_one(pow(cand, half))) {
                    base_root_ = cand;
                    break;
                }
            }
            base_root_ready_ = true;
        }
        return base_root_;
    }

    mutable FFTCache<Elem> fft_cache_;

private:
    BigInt pbig_;
    Elem p_{};       // palabras de p (valor, no forma de Montgomery)
    u64 pinv_ = 0;   // -p^(-1) mod 2^64
    Elem R1_{};      // R mod p: el 1 en forma de Montgomery
    Elem R2_{};      // R^2 mod p
    Elem R3_{};      // R^3 mod p
    Elem C_{};       // 2^(128·N - h - 1) mod p
    unsigned h_ = 0; // bits libres en la palabra alta de p (0..63)
    mutable bool base_root_ready_ = false;
    mutable Elem base_root_{};

    // Número de palabras significativas (0 para el cero).
    static std::size_t palabras(const Elem& a) {
        std::size_t n = N;
        while (n > 0 && a.w[n - 1] == 0) --n;
        return n;
    }
    // Orden numérico de dos valores de N palabras.
    static bool menor_palabras(const Elem& a, const Elem& b) {
        for (std::size_t i = N; i-- > 0;)
            if (a.w[i] != b.w[i]) return a.w[i] < b.w[i];
        return false;
    }
    // mpz con 0 <= v < 2^(64·N) (precondición) -> sus N palabras.
    static Elem from_mpz(mpz_srcptr z) {
        Elem r;
        const std::size_t n = mpz_size(z);
        for (std::size_t i = 0; i < n && i < N; ++i) r.w[i] = static_cast<u64>(mpz_getlimbn(z, static_cast<mp_size_t>(i)));
        return r;
    }
    // Valor v en [0, p) -> su forma de Montgomery v·R mod p.
    Elem a_montgomery(const Elem& v) const { return mont_mul(v, R2_); }

    // t[0..2N) = a·b (N palabras cada uno), producto completo.
    ALCP_FPN_IN static void mul_nn(const u64* a, const u64* b, u64* t) {
        u64 c = 0;
        for (std::size_t j = 0; j < N; ++j) {
            const u128 x = static_cast<u128>(a[0]) * b[j] + c;
            t[j] = static_cast<u64>(x);
            c = static_cast<u64>(x >> 64);
        }
        t[N] = c;
        for (std::size_t i = 1; i < N; ++i) {
            c = 0;
            for (std::size_t j = 0; j < N; ++j) {
                const u128 x = static_cast<u128>(a[i]) * b[j] + t[i + j] + c;
                t[i + j] = static_cast<u64>(x);
                c = static_cast<u64>(x >> 64);
            }
            t[i + N] = c;
        }
    }

    // t[0..2N) += k·v (v de N palabras).  El llamante garantiza que el
    // resultado cabe en 2N palabras.
    ALCP_FPN_IN static void suma_fila(u64* t, u64 k, const u64* v) {
        u64 c = 0;
        for (std::size_t j = 0; j < N; ++j) {
            const u128 x = static_cast<u128>(k) * v[j] + t[j] + c;
            t[j] = static_cast<u64>(x);
            c = static_cast<u64>(x >> 64);
        }
        for (std::size_t j = N; j < 2 * N; ++j) {
            const u128 x = static_cast<u128>(t[j]) + c;
            t[j] = static_cast<u64>(x);
            c = static_cast<u64>(x >> 64);
        }
    }

    // REDC de t (2N palabras, cualquier t < R^2); t se destruye.  Deja en u
    // las N palabras bajas de (t + m·p) / R, con m = -t·p^(-1) mod R, y
    // devuelve la palabra N (0 o 1): el resultado es ≡ t·R^(-1) (mod p) y
    // menor que t/R + p.
    ALCP_FPN_IN u64 redc(u64* t, u64* u) const {
        u64 sube = 0;
        for (std::size_t i = 0; i < N; ++i) {
            const u64 m = t[i] * pinv_;
            u64 c = static_cast<u64>((static_cast<u128>(m) * p_.w[0] + t[i]) >> 64);  // palabra baja = 0
            for (std::size_t j = 1; j < N; ++j) {
                const u128 x = static_cast<u128>(m) * p_.w[j] + t[i + j] + c;
                t[i + j] = static_cast<u64>(x);
                c = static_cast<u64>(x >> 64);
            }
            const u128 y = static_cast<u128>(t[i + N]) + c + sube;
            t[i + N] = static_cast<u64>(y);
            sube = static_cast<u64>(y >> 64);
        }
        for (std::size_t i = 0; i < N; ++i) u[i] = t[i + N];
        return sube;
    }

    // (alta·2^(64·N) + u) menos p si es >= p; con una entrada < 2p da el valor
    // en [0, p).  Dos cadenas de préstamo (la primera solo decide; la segunda
    // resta p o 0) en lugar de calcular u - p y elegir palabra a palabra con
    // una máscara: el compilador vectorizaba esa elección, y la lectura
    // vectorial de palabras recién escritas una a una no puede reenviarse
    // desde el búfer de escritura (la suma costaba 22 ns en lugar de 5).
    ALCP_FPN_IN Elem corrige(const u64* u, u64 alta) const {
        u64 br = 0;
        for (std::size_t i = 0; i < N; ++i)
            br = static_cast<u64>((static_cast<u128>(u[i]) - p_.w[i] - br) >> 64) & 1U;
        // Se resta p si el valor pasa de 2^(64·N) o si no hubo préstamo (u >= p).
        const u64 m = 0ULL - (alta | (br ^ 1U));
        Elem r;
        br = 0;
        for (std::size_t i = 0; i < N; ++i) {
            const u128 t = static_cast<u128>(u[i]) - (p_.w[i] & m) - br;
            r.w[i] = static_cast<u64>(t);
            br = static_cast<u64>(t >> 64) & 1U;
        }
        return r;
    }

    // Producto de Montgomery: a·b·R^(-1) mod p para a, b < p (a·b < p·R, así
    // que la REDC da menos de 2p).
    ALCP_FPN_IN Elem mont_mul(const Elem& a, const Elem& b) const {
        u64 t[2 * N], u[N];
        mul_nn(a.w, b.w, t);
        const u64 alta = redc(t, u);
        return corrige(u, alta);
    }

    // s[0..2N] (2N + 1 palabras, cualquier contenido) por R^(-1), módulo p.
    // Ver acc_reduce.  No modifica s.
    ALCP_FPN_IN Elem reduce_acc(const u64* s) const {
        u64 t[2 * N], u[N];
        for (std::size_t i = 0; i < 2 * N; ++i) t[i] = s[i];
        const u64 hi = t[2 * N - 1] >> (63 - h_);
        t[2 * N - 1] &= (1ULL << (63 - h_)) - 1;
        suma_fila(t, hi, C_.w);
        suma_fila(t, s[2 * N], R2_.w);
        const u64 alta = redc(t, u);
        const Elem r = corrige(u, alta);  // menor que 2p (y que R)
        return corrige(r.w, 0);
    }

    // a^e (e >= 0) de izquierda a derecha; a y el resultado ya están en forma
    // de Montgomery.  Exponente de una palabra: binario.  Más largo: ventana
    // fija de 4 bits (14 productos de tabla y uno por dígito no nulo, en lugar
    // de uno por bit a 1).  El valor es el mismo con cualquier cadena.
    Elem pow_nonneg(const Elem& a, mpz_srcptr e) const {
        if (mpz_sgn(e) == 0) return R1_;
        Elem r = R1_;
        if (mpz_size(e) == 1) {
            const u64 x = static_cast<u64>(mpz_getlimbn(e, 0));
            for (int i = 63 - __builtin_clzll(x); i >= 0; --i) {
                r = mont_mul(r, r);
                if ((x >> i) & 1U) r = mont_mul(r, a);
            }
            return r;
        }
        Elem tab[16];
        tab[0] = R1_;
        tab[1] = a;
        for (int i = 2; i < 16; ++i) tab[i] = mont_mul(tab[i - 1], a);
        const mp_limb_t* le = mpz_limbs_read(e);
        bool primero = true;
        for (std::size_t d = (mpz_sizeinbase(e, 2) + 3) / 4; d-- > 0;) {
            const unsigned dig = static_cast<unsigned>(le[d / 16] >> (4 * (d % 16))) & 15U;
            if (primero) {
                r = tab[dig];  // el dígito más alto no es nulo
                primero = false;
                continue;
            }
            for (int k = 0; k < 4; ++k) r = mont_mul(r, r);
            if (dig) r = mont_mul(r, tab[dig]);
        }
        return r;
    }
};

#undef ALCP_FPN_IN

template <>
class FpN<2> {
    using u64 = std::uint64_t;
    using u128 = unsigned __int128;

public:
    using Elem = detail::Palabras2;
    // Acumulador perezoso: suma exacta en 5 palabras (w[4] la más alta).
    struct Acc {
        u64 w[5] = {0, 0, 0, 0, 0};
    };

    // Rango que elige el binding (2^62 <= p < 2^128): por debajo, Fp64.
    static constexpr unsigned kMinBits = 63;
    static constexpr unsigned kMaxBits = 128;

    // ¿Es p del rango de FpN2 (63 a 128 bits)?  Solo el tamaño; la primalidad
    // la comprueba el constructor.
    static bool fits(const BigInt& p) {
        if (sgn(p) <= 0) return false;
        const std::size_t b = bit_length(p);
        return b >= kMinBits && b <= kMaxBits;
    }

    explicit FpN(BigInt p) : pbig_(std::move(p)) {
        // Mismo mensaje y misma excepción que Fp para un p no primo.
        if (!is_prime(pbig_))
            throw std::invalid_argument(pbig_.get_str() + " is not prime; cannot build F_p");
        if (bit_length(pbig_) > kMaxBits || !mpz_odd_p(pbig_.get_mpz_t()))
            throw std::invalid_argument("FpN2: p = " + pbig_.get_str() +
                                        " debe ser un primo impar de a lo sumo 128 bits (use Fp)");
        const Elem pe = from_mpz(pbig_.get_mpz_t());
        p0_ = pe.w[0];
        p1_ = pe.w[1];
        P_ = val(pe);
        // -p^(-1) mod 2^64 por iteración de Newton (p·p ≡ 1 mod 8: 3 bits
        // correctos; cada paso los duplica: 3 -> 96).
        u64 x = p0_;
        for (int i = 0; i < 5; ++i) x *= 2 - p0_ * x;
        pinv_ = ~x + 1;
        const BigInt r2 = (BigInt(1) << 256) % pbig_;  // R^2 mod p
        R2_ = from_mpz(r2.get_mpz_t());
        const BigInt r1 = (BigInt(1) << 128) % pbig_;  // R mod p (el 1 de Montgomery)
        R1_ = from_mpz(r1.get_mpz_t());
    }

    // --- field data ---------------------------------------------------------
    const BigInt& characteristic() const { return pbig_; }
    BigInt cardinality() const { return pbig_; }

    // Igualdad de cuerpos: el mismo p.
    bool operator==(const FpN& o) const { return P_ == o.P_; }

    // --- constants & coercion ----------------------------------------------
    Elem zero() const { return {}; }
    Elem one() const { return mk(1); }

    // (a mod p) en [0, p), también para a negativo o enorme (como mpz_fdiv_r).
    Elem from_int(const BigInt& a) const {
        mpz_srcptr z = a.get_mpz_t();
        const std::size_t n = mpz_size(z);
        if (mpz_sgn(z) >= 0 && n <= 4) {
            // Valor no negativo de hasta 4 palabras: la doble REDC acepta
            // cualquier x < 2^256 (y con x < p basta copiarlo).
            u64 t[4] = {0, 0, 0, 0};
            for (std::size_t i = 0; i < n; ++i) t[i] = static_cast<u64>(mpz_getlimbn(z, static_cast<mp_size_t>(i)));
            if (n <= 2) {
                const u128 v = (static_cast<u128>(t[1]) << 64) | t[0];
                if (v < P_) return mk(v);
            }
            return reduce4(t);
        }
        BigInt r;
        mpz_fdiv_r(r.get_mpz_t(), z, pbig_.get_mpz_t());  // en [0, p)
        return from_mpz(r.get_mpz_t());
    }

    // (v mod p) en [0, p) para un entero de máquina con signo, sin pasar por
    // un mpz (conversión directa del binding, fase 7).  Mismo valor que
    // from_int(BigInt(v)).
    Elem from_i64(long long v) const {
        // |v| en u64 (también para LLONG_MIN, cuyo opuesto no cabe en long long).
        const u64 mag = v >= 0 ? static_cast<u64>(v) : 0ULL - static_cast<u64>(v);
        Elem r = mk(mag);
        if (static_cast<u128>(mag) >= P_) {  // solo con p < 2^63
            const u64 t[4] = {mag, 0, 0, 0};
            r = reduce4(t);
        }
        return v >= 0 ? r : neg(r);
    }

    // Misma llamada al generador que Fp::random (misma secuencia).
    Elem random() const { return from_mpz(rand_below(pbig_).get_mpz_t()); }

    // --- arithmetic ---------------------------------------------------------
    // Sin saltos dependientes de los datos (el compilador usa cmov).
    Elem add(const Elem& a, const Elem& b) const {
        const u128 x = val(a), s = x + val(b);
        const bool ge = (s < x) | (s >= P_);  // acarreo de 2^128 o s >= p
        return mk(s - (ge ? P_ : 0));
    }
    Elem sub(const Elem& a, const Elem& b) const {
        const u128 x = val(a), y = val(b);
        return mk(x - y + (x < y ? P_ : 0));
    }
    Elem neg(const Elem& a) const {
        const u128 x = val(a);
        return mk(x == 0 ? 0 : P_ - x);
    }
    Elem mul(const Elem& a, const Elem& b) const {
        u64 t[4];
        mul22(a.w[0], a.w[1], b.w[0], b.w[1], t);
        return reduce4(t);
    }

    // Inverso con mpz_invert sobre vistas de solo lectura de a y de p (las
    // longitudes se normalizan aquí: con p de 63-64 bits la palabra alta es 0
    // y GMP exige que el limb más alto de una vista no sea nulo).  El
    // resultado va a un mpz local (una reserva por inversión, despreciable
    // frente a los ~600 ns del propio mpz_invert); no hay estado compartido,
    // así que es seguro en las regiones paralelas de Karatsuba.
    Elem inv(const Elem& a) const {
        if (is_zero(a)) throw division_by_zero("0 is not invertible in F_p");
        const mp_limb_t la[2] = {a.w[0], a.w[1]}, lp[2] = {p0_, p1_};
        mpz_t za, zp;
        mpz_roinit_n(za, la, a.w[1] ? 2 : 1);
        mpz_roinit_n(zp, lp, p1_ ? 2 : 1);
        BigInt r;
        mpz_invert(r.get_mpz_t(), za, zp);  // en [0, p): el mismo valor que invmod en Fp
        return from_mpz(r.get_mpz_t());
    }
    Elem div(const Elem& a, const Elem& b) const { return mul(a, inv(b)); }

    // a^k para cualquier entero k (negativo -> inverso primero; 0^k con k < 0
    // lanza alcp::division_by_zero), por cuadrados y productos sucesivos.
    Elem pow(const Elem& a, const BigInt& k) const {
        if (sgn(k) < 0) {
            if (is_zero(a)) throw division_by_zero("0 is not invertible in F_p");
            const BigInt mk_ = -k;
            return pow_nonneg(inv(a), mk_.get_mpz_t());
        }
        return pow_nonneg(a, k.get_mpz_t());
    }

    // --- acumulación perezosa (ganchos opcionales, ver field.hpp) -----------
    void acc_clear(Acc& s) const { s = Acc{}; }
    void acc_set(Acc& s, const Elem& a) const { s = Acc{{a.w[0], a.w[1], 0, 0, 0}}; }
    // s += a·b con acarreo exacto en las 5 palabras.  La quinta solo crece en
    // los acarreos de 2^256: harían falta más de 2^64 términos para
    // desbordarla, y cada acumulador recibe a lo sumo uno por coeficiente.
    void acc_fma(Acc& s, const Elem& a, const Elem& b) const {
        const u128 p00 = static_cast<u128>(a.w[0]) * b.w[0], p01 = static_cast<u128>(a.w[0]) * b.w[1];
        const u128 p10 = static_cast<u128>(a.w[1]) * b.w[0], p11 = static_cast<u128>(a.w[1]) * b.w[1];
        u128 c = static_cast<u128>(s.w[0]) + static_cast<u64>(p00);
        s.w[0] = static_cast<u64>(c);
        c = (c >> 64) + (p00 >> 64) + static_cast<u64>(p01) + static_cast<u64>(p10) + s.w[1];
        s.w[1] = static_cast<u64>(c);
        c = (c >> 64) + (p01 >> 64) + (p10 >> 64) + static_cast<u64>(p11) + s.w[2];
        s.w[2] = static_cast<u64>(c);
        c = (c >> 64) + (p11 >> 64) + s.w[3];
        s.w[3] = static_cast<u64>(c);
        s.w[4] += static_cast<u64>(c >> 64);
    }
    // Valor de s módulo p, para CUALQUIER contenido de las 5 palabras.
    // Pliegue: t + w4·2^256 ≡ t + w4·R2 (mod p).  w4·R2 < 2^192, así que la
    // suma desborda 2^256 a lo sumo una vez; en ese caso el resto es < 2^192 y
    // la segunda vuelta (w4 = 1) ya no puede desbordar: a lo sumo dos vueltas.
    Elem acc_reduce(Acc& s) const {
        u64 t[4] = {s.w[0], s.w[1], s.w[2], s.w[3]};
        u64 w4 = s.w[4];
        while (w4) {
            const u128 a = static_cast<u128>(w4) * R2_.w[0], b = static_cast<u128>(w4) * R2_.w[1];
            u128 c = static_cast<u128>(t[0]) + static_cast<u64>(a);
            t[0] = static_cast<u64>(c);
            c = (c >> 64) + (a >> 64) + static_cast<u64>(b) + t[1];
            t[1] = static_cast<u64>(c);
            c = (c >> 64) + (b >> 64) + t[2];
            t[2] = static_cast<u64>(c);
            c = (c >> 64) + t[3];
            t[3] = static_cast<u64>(c);
            w4 = static_cast<u64>(c >> 64);
        }
        return reduce4(t);
    }

    // Valor de t[0..n) (n limbs, sin signo) módulo p.  Lo usa el
    // desempaquetado de Kronecker (kronecker.hpp, mul_primo): cada hueco es un
    // coeficiente exacto del producto, de hasta 2·128 + bitlen(m) + 1 bits, que
    // cabe en las 5 palabras del acumulador; si no (imposible en la práctica),
    // se reduce con GMP.
    Elem reduce_limbs(const mp_limb_t* t, std::size_t n) const {
        if (n <= 5) {
            Acc s;
            for (std::size_t i = 0; i < n; ++i) s.w[i] = static_cast<u64>(t[i]);
            return acc_reduce(s);
        }
        mpz_t z;
        while (n > 0 && t[n - 1] == 0) --n;
        mpz_roinit_n(z, t, static_cast<mp_size_t>(n));
        BigInt r;
        mpz_tdiv_r(r.get_mpz_t(), z, pbig_.get_mpz_t());
        return from_mpz(r.get_mpz_t());
    }

    // --- predicates ---------------------------------------------------------
    bool eq(const Elem& a, const Elem& b) const { return a == b; }
    bool is_zero(const Elem& a) const { return (a.w[0] | a.w[1]) == 0; }
    bool is_one(const Elem& a) const { return a.w[0] == 1 && a.w[1] == 0; }

    // --- conversion ---------------------------------------------------------
    BigInt to_bigint(const Elem& a) const {
        BigInt r;
        if (is_zero(a)) return r;
        mp_limb_t* d = mpz_limbs_write(r.get_mpz_t(), 2);
        d[0] = a.w[0];
        d[1] = a.w[1];
        mpz_limbs_finish(r.get_mpz_t(), a.w[1] ? 2 : 1);
        return r;
    }
    std::string to_string(const Elem& a) const { return to_bigint(a).get_str(); }

    // En F_p la raíz p-ésima de a es a (ver Fp::pth_root).
    Elem pth_root(const Elem& a) const { return a; }

    // --- FFT support --------------------------------------------------------
    // Mayor k con 2^k | (p - 1).  p es impar, así que p - 1 = (p1, p0 - 1) sin
    // préstamo.
    unsigned long fft_capacity() const {
        const u64 lo = p0_ - 1;
        if (lo != 0) return static_cast<unsigned long>(__builtin_ctzll(lo));
        return 64UL + static_cast<unsigned long>(__builtin_ctzll(p1_));  // p = p1·2^64 + 1, p1 != 0
    }

    // Mismo procedimiento y MISMO consumo del generador que Fp::fft_base_root:
    // x = rand_below(p - 1) + 1 y candidato x^((p-1)/2^cap) hasta que sea
    // primitivo (cand^(2^(cap-1)) != 1).
    const Elem& fft_base_root() const {
        if (!base_root_ready_) {
            const unsigned long cap = fft_capacity();
            const BigInt cofactor = (pbig_ - 1) >> cap;
            const BigInt half = (cap == 0) ? BigInt(0) : (BigInt(1) << (cap - 1));
            const BigInt pm1 = pbig_ - 1;
            while (true) {
                const BigInt xb = rand_below(pm1) + 1;  // x en [1, p-1]
                const Elem cand = pow(from_mpz(xb.get_mpz_t()), cofactor);
                if (cap == 0 || !is_one(pow(cand, half))) {
                    base_root_ = cand;
                    break;
                }
            }
            base_root_ready_ = true;
        }
        return base_root_;
    }

    mutable FFTCache<Elem> fft_cache_;

private:
    BigInt pbig_;
    u64 p0_ = 0, p1_ = 0;  // palabras de p
    u64 pinv_ = 0;         // -p^(-1) mod 2^64
    u128 P_ = 0;           // p como entero de 128 bits
    Elem R2_{};            // R^2 mod p = 2^256 mod p
    Elem R1_{};            // R mod p = 2^128 mod p (1 en forma de Montgomery)
    mutable bool base_root_ready_ = false;
    mutable Elem base_root_{};

    static u128 val(const Elem& a) { return (static_cast<u128>(a.w[1]) << 64) | a.w[0]; }
    static Elem mk(u128 v) { return Elem{{static_cast<u64>(v), static_cast<u64>(v >> 64)}}; }
    // mpz con 0 <= v < 2^128 (precondición) -> Elem.
    static Elem from_mpz(mpz_srcptr z) {
        const std::size_t n = mpz_size(z);
        return Elem{{n > 0 ? static_cast<u64>(mpz_getlimbn(z, 0)) : 0, n > 1 ? static_cast<u64>(mpz_getlimbn(z, 1)) : 0}};
    }

    // t[0..3] = (a1:a0)·(b1:b0), producto completo de 256 bits.
    static void mul22(u64 a0, u64 a1, u64 b0, u64 b1, u64 t[4]) {
        const u128 p00 = static_cast<u128>(a0) * b0, p01 = static_cast<u128>(a0) * b1;
        const u128 p10 = static_cast<u128>(a1) * b0, p11 = static_cast<u128>(a1) * b1;
        t[0] = static_cast<u64>(p00);
        u128 c = (p00 >> 64) + static_cast<u64>(p01) + static_cast<u64>(p10);
        t[1] = static_cast<u64>(c);
        c = (c >> 64) + (p01 >> 64) + (p10 >> 64) + static_cast<u64>(p11);
        t[2] = static_cast<u64>(c);
        t[3] = static_cast<u64>((c >> 64) + (p11 >> 64));
    }

    // REDC de t (4 palabras, cualquier t < 2^256): u = (t + m·p) / R con
    // m = -t·p^(-1) mod R, de modo que u ≡ t·R^(-1) (mod p) y
    // u < (2^256 + R·p) / R = R + p.  Devuelve u en (u2:u1:u0), u2 en {0, 1}.
    // Si t < p·R, u < 2p.
    void redc(const u64 t[4], u64& u0, u64& u1, u64& u2) const {
        u64 t1 = t[1], t2 = t[2], t3 = t[3], t4 = 0;
        u64 m = t[0] * pinv_;
        u128 c = static_cast<u128>(m) * p0_ + t[0];  // palabra baja = 0
        c = (c >> 64) + static_cast<u128>(m) * p1_ + t1;
        t1 = static_cast<u64>(c);
        c = (c >> 64) + t2;
        t2 = static_cast<u64>(c);
        c = (c >> 64) + t3;
        t3 = static_cast<u64>(c);
        t4 = static_cast<u64>(c >> 64);
        m = t1 * pinv_;
        c = static_cast<u128>(m) * p0_ + t1;  // palabra baja = 0
        c = (c >> 64) + static_cast<u128>(m) * p1_ + t2;
        t2 = static_cast<u64>(c);
        c = (c >> 64) + t3;
        t3 = static_cast<u64>(c);
        t4 += static_cast<u64>(c >> 64);
        u0 = t2;
        u1 = t3;
        u2 = t4;
    }

    // u2·2^128 + (u1:u0) menos p si es >= p (entrada < 2p): valor en [0, p).
    Elem corrige(u64 u0, u64 u1, u64 u2) const {
        const u128 r = (static_cast<u128>(u1) << 64) | u0;
        const bool ge = (u2 != 0) | (r >= P_);
        return mk(r - (ge ? P_ : 0));
    }

    // x mod p para cualquier x = t[0..3] < 2^256 (doble REDC).
    Elem reduce4(const u64 t[4]) const {
        u64 u0, u1, u2;
        redc(t, u0, u1, u2);  // u ≡ x·R^-1 (mod p), u < R + p
        u128 u = (static_cast<u128>(u1) << 64) | u0;
        if (u2) u -= P_;  // u >= R > p: u - p < R (resta módulo 2^128 exacta)
        // Ahora u < R, así que u·R2 < R·p y la segunda REDC da un valor < 2p.
        u64 v[4];
        mul22(static_cast<u64>(u), static_cast<u64>(u >> 64), R2_.w[0], R2_.w[1], v);
        redc(v, u0, u1, u2);
        return corrige(u0, u1, u2);
    }

    // Producto de Montgomery: a·b·R^(-1) mod p para a, b < p (a·b < p·R).
    Elem mont_mul(const Elem& a, const Elem& b) const {
        u64 t[4];
        mul22(a.w[0], a.w[1], b.w[0], b.w[1], t);
        u64 u0, u1, u2;
        redc(t, u0, u1, u2);
        return corrige(u0, u1, u2);
    }

    // a^e (e >= 0) por cuadrados y productos de izquierda a derecha, con r y a
    // en forma de Montgomery dentro del bucle (la misma cadena que Fp64).
    Elem pow_nonneg(const Elem& a, mpz_srcptr e) const {
        if (mpz_sgn(e) == 0) return one();
        const Elem am = mont_mul(a, R2_);  // a·R mod p
        Elem r = R1_;                      // 1·R mod p
        if (mpz_size(e) == 1) {
            // Exponente de una palabra: los bits se leen de un registro.
            const u64 x = static_cast<u64>(mpz_getlimbn(e, 0));
            for (int i = 63 - __builtin_clzll(x); i >= 0; --i) {
                r = mont_mul(r, r);
                if ((x >> i) & 1U) r = mont_mul(r, am);
            }
        } else {
            for (std::size_t i = mpz_sizeinbase(e, 2); i-- > 0;) {
                r = mont_mul(r, r);
                if (mpz_tstbit(e, i)) r = mont_mul(r, am);
            }
        }
        return mont_mul(r, mk(1));  // r·R^(-1) mod p
    }
};

using FpN2 = FpN<2>;
using FpN3 = FpN<3>;  // fase 11
using FpN4 = FpN<4>;  // fase 11

// ¿Son a y b el mismo cuerpo?  El mismo objeto o el mismo p.
template <std::size_t N>
inline bool same_field(const FpN<N>& a, const FpN<N>& b) { return &a == &b || a == b; }

namespace detail {

// Fase 11: ¿es F un FpN<N>?  Poly<Field> trata igual a todos los FpN en lo que
// toca al generador aleatorio (nunca prefieren la FFT y piden la raíz cuando
// la pediría Poly<Fp>); los umbrales de velocidad sí dependen de N.
template <class F>
struct es_fpn : std::false_type {};
template <std::size_t N>
struct es_fpn<FpN<N>> : std::true_type {};
template <class F>
inline constexpr bool es_fpn_v = es_fpn<F>::value;

// Palabras de un FpN<N> (0 para cualquier otro cuerpo).
template <class F>
struct palabras_fpn : std::integral_constant<std::size_t, 0> {};
template <std::size_t N>
struct palabras_fpn<FpN<N>> : std::integral_constant<std::size_t, N> {};
template <class F>
inline constexpr std::size_t palabras_fpn_v = palabras_fpn<F>::value;

}  // namespace detail

// Fase 11: los elementos de FpN no reservan memoria y sus operaciones cuestan
// decenas de nanosegundos (ver fft::elem_barato en fft_tables.hpp).
namespace fft {
template <>
inline constexpr bool elem_barato<alcp::detail::Palabras2> = true;
template <std::size_t N>
inline constexpr bool elem_barato<alcp::detail::PalabrasN<N>> = true;
}  // namespace fft

static_assert(FiniteField<FpN2>);
static_assert(LazyAccumulation<FpN2>);
static_assert(FiniteField<FpN3>);
static_assert(LazyAccumulation<FpN3>);
static_assert(FiniteField<FpN4>);
static_assert(LazyAccumulation<FpN4>);

}  // namespace alcp
