// alcp/vec_corto.hpp — Vector con los primeros elementos dentro del objeto.
//
// VecCorto<T, C> se usa como un std::vector<T> (size, operator[], data,
// begin/end, push_back, reserve, resize, ==, <), pero guarda hasta C elementos
// dentro del propio objeto, sin reservar memoria; con más de C pasa al montón
// como un vector corriente.  Solo admite tipos T trivialmente copiables
// (palabras de máquina y estructuras de palabras): copiar es copiar bytes.
//
// Para qué (fase 15): un elemento de F_(p^n) sobre un cuerpo primo de palabras
// fijas (FqT<Fp64>, FqT<FpN<N>>, FqSwar) era un std::vector de n coeficientes,
// y cada suma, producto o reducción reservaba uno.  En la máquina del proyecto
// (malloc de UCRT) una reserva con su liberación cuesta 60-80 ns, más que la
// propia suma de dos elementos de F_(p^2): bench/calibra_reservas.cpp.  Con los
// coeficientes dentro del objeto, un polinomio de F_q[x] es un único bloque
// contiguo y sus operaciones no reservan nada por coeficiente.
//
// No cambia ningún valor: es solo dónde viven los n coeficientes.
#pragma once

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <initializer_list>
#include <iterator>
#include <memory>
#include <type_traits>
#include <utility>
#include <vector>

namespace alcp {

namespace detail {
// Etiqueta para construir un VecCorto de n elementos sin darles valor (el
// llamador los escribe todos antes de leerlos).
struct SinIniciar {
    explicit SinIniciar() = default;
};
inline constexpr SinIniciar sin_iniciar{};
}  // namespace detail

template <class T, std::size_t C>
class VecCorto {
    static_assert(std::is_trivially_copyable_v<T> && std::is_trivially_destructible_v<T>,
                  "VecCorto solo admite tipos trivialmente copiables");
    static_assert(C >= 1 && C < 0x7FFFFFFFu, "capacidad en línea fuera de rango");

public:
    using value_type = T;
    using size_type = std::size_t;
    using difference_type = std::ptrdiff_t;
    using reference = T&;
    using const_reference = const T&;
    using pointer = T*;
    using const_pointer = const T*;
    using iterator = T*;
    using const_iterator = const T*;

    // Elementos que caben dentro del objeto.
    static constexpr size_type kEnLinea = C;

    // --- construcción -------------------------------------------------------
    VecCorto() noexcept : n_(0), cap_(C) {}
    // n elementos con valor inicial T{} (ceros), como std::vector.
    explicit VecCorto(size_type n) : VecCorto() {
        T* p = abrir(n);
        for (size_type i = 0; i < n; ++i) p[i] = T{};
    }
    VecCorto(size_type n, const T& v) : VecCorto() {
        T* p = abrir(n);
        for (size_type i = 0; i < n; ++i) p[i] = v;
    }
    // n elementos sin valor: hay que escribirlos todos antes de leerlos.  Es
    // el constructor de los resultados de las operaciones de FqT: no pone a
    // cero el búfer en línea (hacerlo costaba un 1-4 % en factor y en la suma
    // de polinomios de F_(p^2)).
    VecCorto(size_type n, detail::SinIniciar s) : u_(s), n_(0), cap_(C) { abrir(n); }
    template <std::forward_iterator It>
    VecCorto(It primero, It ultimo) : VecCorto() {
        T* p = abrir(static_cast<size_type>(std::distance(primero, ultimo)));
        for (; primero != ultimo; ++primero) *p++ = *primero;
    }
    VecCorto(std::initializer_list<T> l) : VecCorto(l.begin(), l.end()) {}
    // Conversión implícita desde el tipo de antes (std::vector<T>), para que
    // el código que construía elementos como vectores siga compilando.
    VecCorto(const std::vector<T>& v) : VecCorto(v.begin(), v.end()) {}

    VecCorto(const VecCorto& o) : u_(detail::sin_iniciar), n_(0), cap_(C) { copiar_de(o); }
    VecCorto(VecCorto&& o) noexcept : u_(detail::sin_iniciar) { tomar(o); }
    VecCorto& operator=(const VecCorto& o) {
        if (this != &o) {
            n_ = 0;
            copiar_de(o);
        }
        return *this;
    }
    VecCorto& operator=(VecCorto&& o) noexcept {
        if (this != &o) {
            soltar();
            tomar(o);
        }
        return *this;
    }
    ~VecCorto() { soltar(); }

    // --- acceso -------------------------------------------------------------
    size_type size() const noexcept { return n_; }
    bool empty() const noexcept { return n_ == 0; }
    size_type capacity() const noexcept { return cap_; }
    // ¿Están los elementos dentro del objeto (sin memoria reservada)?
    bool en_linea() const noexcept { return cap_ == C; }
    T* data() noexcept { return cap_ == C ? u_.linea : u_.monton; }
    const T* data() const noexcept { return cap_ == C ? u_.linea : u_.monton; }
    T& operator[](size_type i) noexcept { return data()[i]; }
    const T& operator[](size_type i) const noexcept { return data()[i]; }
    T& front() noexcept { return data()[0]; }
    const T& front() const noexcept { return data()[0]; }
    T& back() noexcept { return data()[n_ - 1]; }
    const T& back() const noexcept { return data()[n_ - 1]; }
    iterator begin() noexcept { return data(); }
    const_iterator begin() const noexcept { return data(); }
    const_iterator cbegin() const noexcept { return data(); }
    iterator end() noexcept { return data() + n_; }
    const_iterator end() const noexcept { return data() + n_; }
    const_iterator cend() const noexcept { return data() + n_; }

    // --- modificación -------------------------------------------------------
    void clear() noexcept { n_ = 0; }
    void reserve(size_type n) {
        if (n > cap_) crecer(n);
    }
    void push_back(const T& v) {
        if (n_ == cap_) {
            const T copia = v;  // v puede ser un elemento de este mismo vector
            crecer(std::max<size_type>(2 * static_cast<size_type>(cap_), static_cast<size_type>(n_) + 1));
            data()[n_++] = copia;
            return;
        }
        data()[n_++] = v;
    }
    void pop_back() noexcept { --n_; }
    void resize(size_type n) { resize(n, T{}); }
    void resize(size_type n, const T& v) {
        if (n > cap_) {
            const T copia = v;
            crecer(n);
            T* p = data();
            for (size_type i = n_; i < n; ++i) p[i] = copia;
        } else {
            T* p = data();
            for (size_type i = n_; i < n; ++i) p[i] = v;
        }
        n_ = static_cast<std::uint32_t>(n);
    }
    void assign(size_type n, const T& v) {
        const T copia = v;
        n_ = 0;
        if (n > cap_) crecer(n);
        T* p = data();
        for (size_type i = 0; i < n; ++i) p[i] = copia;
        n_ = static_cast<std::uint32_t>(n);
    }
    void swap(VecCorto& o) noexcept {
        VecCorto t(std::move(o));
        o = std::move(*this);
        *this = std::move(t);
    }
    friend void swap(VecCorto& a, VecCorto& b) noexcept { a.swap(b); }

    // Copia en un std::vector (el tipo de antes).
    std::vector<T> vector() const { return std::vector<T>(begin(), end()); }
    explicit operator std::vector<T>() const { return vector(); }

    // --- comparación (como std::vector: igualdad y orden lexicográfico) ------
    friend bool operator==(const VecCorto& a, const VecCorto& b) {
        if (a.n_ != b.n_) return false;
        const T* p = a.data();
        const T* q = b.data();
        for (size_type i = 0; i < a.n_; ++i)
            if (!(p[i] == q[i])) return false;
        return true;
    }
    friend bool operator<(const VecCorto& a, const VecCorto& b)
        requires requires(const T& x) { { x < x } -> std::convertible_to<bool>; }
    {
        return std::lexicographical_compare(a.begin(), a.end(), b.begin(), b.end());
    }

private:
    // Los elementos, dentro del objeto (cap_ == C) o en un bloque del montón
    // de cap_ > C elementos.  Un vector nuevo nace con el búfer en línea a
    // cero; los que se van a escribir enteros acto seguido (resultados de
    // operaciones, copias y movimientos) lo dejan sin valor.
    union Almacen {
        T linea[C];
        T* monton;
        Almacen() noexcept : linea{} {}
        explicit Almacen(detail::SinIniciar) noexcept {}
    } u_;
    std::uint32_t n_;    // elementos en uso
    std::uint32_t cap_;  // C (en línea) o la capacidad del bloque del montón

    // Copia el búfer en línea entero (tamaño fijo: sin bucle ni llamada).  Los
    // elementos que sobran no tienen valor, pero copiarlos como bytes es inocuo.
    // Medido en bench/calibra_elem_fq.cpp frente a copiar solo las palabras en
    // uso, una a una: esa variante acelera la suma de polinomios con n = 2
    // (los elementos recién escritos palabra a palabra se leen aquí con cargas
    // anchas, que no pueden tomarlos del búfer de escrituras), pero pierde con
    // n = 8 y, forzada con una barrera para que el compilador no la vuelva a
    // convertir en una copia ancha, frenaba un 20 % el producto escolar.
    void copiar_bufer(const VecCorto& o) noexcept {
        std::memcpy(static_cast<void*>(&u_), static_cast<const void*>(&o.u_), sizeof(u_));
    }
    // *this (sin memoria propia que liberar) se queda con lo de o, que queda
    // vacío.  En el montón solo cambia de dueño el puntero: copiar además el
    // resto del búfer, que ahí no se usa, costaba un 10 % en el mcd de
    // F_(65537^9).
    void tomar(VecCorto& o) noexcept {
        n_ = o.n_;
        cap_ = o.cap_;
        if (o.cap_ == C) copiar_bufer(o);
        else u_.monton = o.u_.monton;
        o.n_ = 0;
        o.cap_ = C;
    }

    static T* reservar(size_type n) { return std::allocator<T>().allocate(n); }
    void soltar() noexcept {
        if (cap_ != C) std::allocator<T>().deallocate(u_.monton, cap_);
    }
    // Deja sitio para n elementos partiendo de un vector vacío y en línea, y
    // pone el tamaño; devuelve el puntero a los elementos (sin valor).
    T* abrir(size_type n) {
        if (n > C) {
            u_.monton = reservar(n);
            cap_ = static_cast<std::uint32_t>(n);
        }
        n_ = static_cast<std::uint32_t>(n);
        return data();
    }
    // Pasa a un bloque del montón de n > cap_ elementos conservando los n_ actuales.
    void crecer(size_type n) {
        T* nuevo = reservar(n);
        if (n_ != 0) std::memcpy(static_cast<void*>(nuevo), static_cast<const void*>(data()), n_ * sizeof(T));
        soltar();
        u_.monton = nuevo;
        cap_ = static_cast<std::uint32_t>(n);
    }
    // *this (con n_ == 0 y su almacén actual) pasa a valer lo que o.
    void copiar_de(const VecCorto& o) {
        const size_type n = o.n_;
        if (cap_ == C && o.cap_ == C) {
            // Los dos en línea (lo habitual).
            copiar_bufer(o);
        } else if (cap_ == C && n <= C) {
            // Origen en el montón que cabe en línea (un vector que creció y se
            // acortó).  Se escribe en u_.linea directamente, no a través de
            // data(): así el compilador ve qué miembro de la unión queda escrito.
            std::memcpy(static_cast<void*>(u_.linea), static_cast<const void*>(o.u_.monton), n * sizeof(T));
        } else {
            if (n > cap_) {
                // No cabe: bloque nuevo del tamaño justo (los elementos viejos no hacen falta).
                T* nuevo = reservar(n);
                soltar();
                u_.monton = nuevo;
                cap_ = static_cast<std::uint32_t>(n);
            }
            if (n != 0) std::memcpy(static_cast<void*>(data()), static_cast<const void*>(o.data()), n * sizeof(T));
        }
        n_ = static_cast<std::uint32_t>(n);
    }
};

}  // namespace alcp
