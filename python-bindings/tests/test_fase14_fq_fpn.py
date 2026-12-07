"""Fase 14: extensiones F_(p^n) sobre los cuerpos primos de palabras fijas.

``Fq`` usa FqT<FpN<2>>, FqT<FpN<3>> o FqT<FpN<4>> cuando p tiene de 63 a 128
bits (``backend == 'u128'``), de 129 a 192 (``'u192'``) o de 193 a 256
(``'u256'``); antes iba siempre por GMP con p >= 2^62.  Desde Python deben ser
indistinguibles del backend GMP (``backend="gmp"``) salvo en la propiedad
``backend``: mismo módulo aleatorio, mismos valores, mismo repr y el mismo
consumo del generador aleatorio con la misma semilla.
"""
import copy

import pytest

from alcp import alcp_native as al
from test_native import _bateria

pytestmark = pytest.mark.nativo

P63 = 2**62 + 135              # el menor primo de 63 bits
GOLD = 2**64 - 2**32 + 1       # 64 bits
M127 = 2**127 - 1
P129 = 2**128 + 51
P192 = 2**192 - 2**64 - 1
P25519 = 2**255 - 19
SECP256K1 = 2**256 - 2**32 - 977
BLS_R = 0x73EDA753299D7D483339D80809A1D80553BDA402FFFE5BFEFFFFFFFF00000001
P257 = 2**256 + 297            # por encima del rango: GMP

# (p, grado de extensión, backend esperado)
CASOS = [(P63, 2, "u128"), (GOLD, 3, "u128"), (M127, 2, "u128"), (P129, 2, "u192"), (P192, 3, "u192"),
         (P25519, 2, "u256"), (SECP256K1, 2, "u256"), (BLS_R, 4, "u256")]


def _par(p, n, semilla=17):
    """El mismo cuerpo con los dos backends, con módulo aleatorio y la misma semilla."""
    al.set_seed(semilla)
    rapido = al.Fq(p**n)
    tras_rapido = al.Fp(7).random()
    al.set_seed(semilla)
    gmp = al.Fq(p**n, backend="gmp")
    tras_gmp = al.Fp(7).random()
    return rapido, gmp, tras_rapido == tras_gmp


@pytest.mark.parametrize("p, n, backend", CASOS)
def test_backend_y_modulo_aleatorio(p, n, backend):
    rapido, gmp, mismo_generador = _par(p, n)
    assert rapido.backend == backend and gmp.backend == "gmp"
    assert rapido.modulus == gmp.modulus and mismo_generador
    assert rapido.p == p and rapido.n == n and rapido.q == p**n
    # Con el módulo dado.
    A, B = al.Fq(p, rapido.modulus), al.Fq(p, rapido.modulus, backend="gmp")
    assert A.backend == backend and B.backend == "gmp" and A == rapido and B == gmp


def test_limites_de_los_rangos():
    assert al.Fq(2**62 - 57, [1, 1]).backend == "u64" and al.Fq(P63, [1, 1]).backend == "u128"
    assert al.Fq(2**128 - 159, [1, 1]).backend == "u128" and al.Fq(P129, [1, 1]).backend == "u192"
    assert al.Fq(2**192 - 237, [1, 1]).backend == "u192" and al.Fq(2**256 - 189, [1, 1]).backend == "u256"
    assert al.is_prime(P257) and al.Fq(P257, [1, 1]).backend == "gmp"


@pytest.mark.parametrize("p, n, backend", CASOS)
def test_misma_bateria_que_gmp(p, n, backend):
    rapido, gmp, _ = _par(p, n)
    assert _bateria(rapido, 9) == _bateria(gmp, 9)


@pytest.mark.parametrize("p, n, backend", [(M127, 2, "u128"), (P192, 2, "u192"), (P25519, 2, "u256")])
def test_elementos(p, n, backend):
    A, B, _ = _par(p, n)
    q = p**n
    valores = [0, 1, -1, 2, p - 1, p, p + 1, q - 1, q, q + 5, -q, 2**300 + 7, -(2**600) + 3, p * 3 + 2]
    for x in valores:
        assert A.from_index(x) == B.from_index(x) and A.from_int(x) == B.from_int(x)
        for y in (3, p - 2, q - 5, p + 1):
            assert A.add(x, y) == B.add(x, y) and A.sub(x, y) == B.sub(x, y)
            assert A.mul(x, y) == B.mul(x, y) and A.div(x, y) == B.div(x, y)
        assert A.neg(x) == B.neg(x) and A.pow(x, 7) == B.pow(x, 7) and A.to_coeffs(x) == B.to_coeffs(x)
        if B.from_index(x) != 0:
            assert A.inv(x) == B.inv(x) and A.pow(x, -2) == B.pow(x, -2)
    assert A.from_coeffs([p + 1, -1, 5]) == B.from_coeffs([p + 1, -1, 5])
    for K in (A, B):
        with pytest.raises(ZeroDivisionError):
            K.inv(0)
    # El 1 sale como el entero 1 (no como su forma interna).
    assert A.from_int(1) == 1 and A.mul(1, 1) == 1 and A.pow(5, 0) == 1


@pytest.mark.parametrize("p, n, backend", [(M127, 2, "u128"), (P129, 2, "u192"), (P25519, 2, "u256")])
def test_igualdad_hash_repr_y_mezclas(p, n, backend):
    a, b, _ = _par(p, n)
    assert a != b and a == al.Fq(p, a.modulus) and b == al.Fq(p, a.modulus, backend="gmp") and hash(a) == hash(b)
    assert repr(a) == f"Fq({p}, {a.modulus})" and repr(b) == f"Fq({p}, {a.modulus}, backend='gmp')"
    assert eval(repr(a), {"Fq": al.Fq}) == a and eval(repr(b), {"Fq": al.Fq}) == b
    assert copy.copy(a) is a and copy.deepcopy(a) is a
    f, g = a.poly([1, 2]), b.poly([1, 2])
    assert f != g and hash(f) == hash(g) and f == a.poly([1, 2]) and f.field == a
    for x, y in ((f, g), (g, f), (f, al.Fq(49).poly([1, 2]))):
        with pytest.raises(ValueError, match="cuerpos distintos"):
            x + y
    assert repr(f) == repr(g) and str(f) == str(g)
    # Por encima del rango, GMP sin sufijo.
    assert repr(al.Fq(P257, [1, 1])) == f"Fq({P257}, [1, 1])"


def test_no_primo_mismo_mensaje():
    for n in (2**100 + 1, 2**150 + 1, 2**250 + 1):
        for backend in ("auto", "gmp"):
            with pytest.raises(ValueError, match=f"^{n} is not prime; cannot build F_p$"):
                al.Fq(n, [1, 1], backend=backend)


@pytest.mark.parametrize("p, n, backend", [(M127, 2, "u128"), (GOLD, 2, "u128"), (P192, 2, "u192"), (P25519, 2, "u256"),
                                           (BLS_R, 2, "u256")])
def test_factor_y_generador(p, n, backend):
    """factor (con su orden canónico), distinct_degree, equal_degree y random_poly con la misma semilla."""
    def correr(K):
        al.set_seed(77)
        h = K.random_poly(9)
        r = [h.coeffs(), K.random()]
        fac, lc = h.factor()
        r += [[(u.coeffs(), e) for u, e in fac], lc, h.is_irreducible()]
        # Varias raíces en el cuerpo: factores lineales, que salen en orden canónico.
        raices = [K.random() for _ in range(6)]
        u = K.poly([1])
        for z in raices:
            u = u * K.poly([K.neg(z), 1])
        fac2, _ = u.factor()
        r += [[(v.coeffs(), e) for v, e in fac2]]
        rad = h.radical().monic()
        dd = rad.distinct_degree()
        r += [[(d, v.coeffs()) for d, v in dd], [[w.coeffs() for w in v.equal_degree(d)] for d, v in dd]]
        grande = K.random_poly(80) * K.random_poly(50)   # Kronecker
        r += [grande.coeffs(), (grande % K.random_poly(40)).coeffs(), K.fft_base_root()]
        r.append(al.Fp(5).random())  # estado del generador al final
        return r
    A, B, _ = _par(p, n)
    assert correr(A) == correr(B)


@pytest.mark.parametrize("p, n", [(M127, 2), (P25519, 2)])
def test_generador_en_frio(p, n):
    """Un cuerpo recién creado pide la raíz FFT en el mismo producto que GMP."""
    _, B0, _ = _par(p, n)

    def tras(backend, na, nb):
        al.set_seed(5)
        K = al.Fq(p, B0.modulus, backend=backend)
        x = K.poly(list(range(1, na + 1))) * K.poly(list(range(2, nb + 2)))
        return x.coeffs(), al.Fp(7).random(), al.Fp(7).random()
    for na, nb in ((20, 20), (40, 40), (5, 70), (33, 33)):
        assert tras("auto", na, nb) == tras("gmp", na, nb)
