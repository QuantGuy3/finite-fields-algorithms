"""Fase 11: backends de tres y cuatro palabras (FpN<3> y FpN<4>).

``Fp(p)`` usa FpN<3> con ``2^128 <= p < 2^192`` (``backend == 'u192'``) y
FpN<4> con ``2^192 <= p < 2^256`` (``backend == 'u256'``); por encima sigue
GMP.  Desde Python deben ser indistinguibles del backend GMP
(``backend="gmp"``) salvo en la propiedad ``backend``: mismos valores,
mensajes, repr, igualdad entre cuerpos y mezclas, y el mismo consumo del
generador aleatorio con la misma semilla.

Por dentro estos dos backends guardan los elementos en forma de Montgomery,
así que aquí se comprueba sobre todo que nada de eso se ve desde fuera: las
conversiones de entrada y salida, el orden canónico de los factores y los
productos en frío.
"""
import pytest

from alcp import alcp_native as al
from paridad_gmp import (Indice, elementos_y_conversiones, factor_y_generador, generador_en_frio_con_fft,
                         igualdad_hash_repr_y_mezclas, misma_bateria, no_primo_mismo_mensaje)

pytestmark = pytest.mark.nativo


def _siguiente_primo(n):
    n += 1 + (n % 2)  # el primer impar mayor que n
    while not al.is_prime(n):
        n += 2
    return n


def _primo_fft(m):
    """El menor primo de la forma k·2^m + 1 (capacidad FFT >= m)."""
    k = 1
    while not al.is_prime(k * 2**m + 1):
        k += 2
    return k * 2**m + 1


# Tres palabras (129 a 192 bits).
P129 = 2**128 + 51                 # el menor primo de 129 bits
P1305 = 2**130 - 5                 # el de Poly1305
P_NTT192 = _primo_fft(150)         # capacidad FFT >= 150
P192 = 2**192 - 2**64 - 1          # P-192
P192_MAX = 2**192 - 237            # el mayor primo de 192 bits
# Cuatro palabras (193 a 256 bits).
P193 = _siguiente_primo(2**192)    # el menor primo de 193 bits
P_NTT256 = _primo_fft(220)         # capacidad FFT >= 220
P25519 = 2**255 - 19
BLS_R = 0x73EDA753299D7D483339D80809A1D80553BDA402FFFE5BFEFFFFFFFF00000001  # capacidad FFT 32
SECP256K1 = 2**256 - 2**32 - 977
P256_MAX = 2**256 - 189            # el mayor primo de 256 bits
# Por encima del rango: GMP.
P257 = _siguiente_primo(2**256)

TRES = [P129, P1305, P_NTT192, P192, P192_MAX]
CUATRO = [P193, P_NTT256, P25519, BLS_R, SECP256K1, P256_MAX]
PRIMOS = TRES + CUATRO


@pytest.mark.parametrize("p", PRIMOS)
def test_rango_y_backend(p):
    assert al.is_prime(p)
    esperado = "u192" if p < 2**192 else "u256"
    assert al.Fp(p).backend == esperado and al.Fp(p, backend="gmp").backend == "gmp"
    assert al.Fq(p, [1, 1]).backend == esperado  # fase 14: Fq usa los mismos cuerpos base


def test_limites_de_los_rangos():
    assert al.Fp(2**128 - 159).backend == "u128" and al.Fp(P129).backend == "u192"
    assert al.Fp(P192_MAX).backend == "u192" and al.Fp(P193).backend == "u256"
    assert al.Fp(P256_MAX).backend == "u256" and al.Fp(P257).backend == "gmp"
    assert P193 > 2**192 and P257 > 2**256


@pytest.mark.parametrize("p", PRIMOS)
def test_misma_bateria_que_gmp(p):
    misma_bateria(p)


@pytest.mark.parametrize("p", PRIMOS)
def test_elementos_y_conversiones(p):
    valores = [0, 1, -1, 2, -2, p - 1, p, p + 1, -p, -p - 1, 2**62, 2**63 - 1, -2**63, 2**63, 2**64 - 1, 2**64,
               -2**64, 2**127, 2**128, 2**191, 2**192 - 1, 2**192, 2**255, 2**256 - 1, 2**256, -(2**256),
               2**384 + 5, 2**512 - 1, 2**512, 2**576 + 9, -(2**600) + 3, 3**500, p * p - 1, p * p,
               True, Indice(-7), Indice(2**300)]
    elementos_y_conversiones(p, valores, (3, p - 2, -5, 2**100 + 1, 2**200 + 7),
                             [5, -3, 2**64 + 7, p - 1, -(2**90), 0, 2**300 + 11, 1])
    A = al.Fp(p)
    # El 1 y el 0 salen como enteros corrientes (no como su forma interna).
    assert A.from_int(1) == 1 and A.from_int(0) == 0 and A.mul(1, 1) == 1 and A.pow(7, 0) == 1


def test_no_primo_mismo_mensaje():
    for n in (2**150 + 1, 2**250 + 1):  # divisibles por 2^50 + 1
        no_primo_mismo_mensaje(n)


@pytest.mark.parametrize("p, otro", [(P192, P192_MAX), (P25519, P256_MAX)])
def test_igualdad_hash_repr_y_mezclas(p, otro):
    igualdad_hash_repr_y_mezclas(p, otro, P257)  # P257: por encima del rango, GMP sin sufijo


def test_tres_y_cuatro_palabras_no_se_mezclan():
    f, g = al.Fp(P192).poly([1, 2]), al.Fp(P193).poly([1, 2])
    with pytest.raises(ValueError, match="cuerpos distintos"):
        f * g


@pytest.mark.parametrize("p", [P129, P_NTT192, P192, P_NTT256, BLS_R, P256_MAX])
def test_factor_y_generador(p):
    """factor, distinct_degree, equal_degree y random_poly con la misma semilla."""
    factor_y_generador(p)


def test_orden_canonico_de_los_factores():
    """Muchos factores lineales: el orden es el de los representantes en [0, p)."""
    for p in (P192, BLS_R):
        A, B = al.Fp(p), al.Fp(p, backend="gmp")
        raices = [1, 2, p - 1, p - 2, 2**64, 2**128 + 3, p // 2, p // 3, 12345]
        fa, fb = A.poly([1]), B.poly([1])
        for r in raices:
            fa, fb = fa * A.poly([-r, 1]), fb * B.poly([-r, 1])
        al.set_seed(3)
        ra = [(u.coeffs(), e) for u, e in fa.factor()[0]]
        al.set_seed(3)
        rb = [(u.coeffs(), e) for u, e in fb.factor()[0]]
        assert ra == rb and len(ra) == len(raices)
        assert [u[0] for u, _ in ra] == sorted(u[0] for u, _ in ra)


@pytest.mark.parametrize("p", [P_NTT192, P_NTT256, BLS_R])
def test_generador_en_frio_con_fft(p):
    generador_en_frio_con_fft(p, ((20, 20), (40, 40), (5, 200), (20, 200), (100, 100), (8, 57), (16, 49)))
