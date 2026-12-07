"""Comprobaciones comunes de los backends de palabras fijas frente a GMP.

``Fp(p)`` con p de 63 a 256 bits usa FpN2, FpN<3> o FpN<4> (alcp/fpn.hpp).
Desde Python debe ser indistinguible de ``backend="gmp"`` salvo en la
propiedad ``backend``.  Cada función compara los dos backends para un primo;
los tests de cada rango (test_fase7_fpn.py y test_fase11_fpn.py) eligen los
primos y los valores.
"""
import copy

import pytest

from alcp import alcp_native as al
from test_native import _bateria


class Indice:
    """Objeto con ``__index__`` (no es un int): se acepta como entero."""

    def __init__(self, v):
        self.v = v

    def __index__(self):
        return self.v


def misma_bateria(p):
    """La batería de test_native da lo mismo con los dos backends y la misma semilla."""
    al.set_seed(23)
    rapido = al.Fp(p)
    al.set_seed(23)
    gmp = al.Fp(p, backend="gmp")
    assert _bateria(rapido, 9) == _bateria(gmp, 9)


def elementos_y_conversiones(p, valores, segundos, coeficientes):
    """Aritmética de elementos, errores y polinomios: los dos backends coinciden.

    ``valores`` son los primeros operandos, ``segundos`` los segundos y
    ``coeficientes`` una lista de coeficientes de polinomio.
    """
    A, B = al.Fp(p), al.Fp(p, backend="gmp")
    for x in valores:
        assert A.from_int(x) == B.from_int(x)
        for y in segundos:
            assert A.add(x, y) == B.add(x, y) and A.sub(x, y) == B.sub(x, y)
            assert A.mul(x, y) == B.mul(x, y) and A.div(x, y) == B.div(x, y)
        assert A.neg(x) == B.neg(x) and A.pow(x, 5) == B.pow(x, 5) and A.pow(x, p + 3) == B.pow(x, p + 3)
        if B.from_int(x) != 0:
            assert A.inv(x) == B.inv(x) and A.pow(x, -3) == B.pow(x, -3)
    for K in (A, B):
        with pytest.raises(ZeroDivisionError, match="0 is not invertible"):
            K.inv(p)
        with pytest.raises(ZeroDivisionError):
            K.pow(0, -1)
        with pytest.raises(TypeError):
            K.add(1.5, 1)
    cs = coeficientes
    assert A.poly(cs).coeffs() == B.poly(cs).coeffs() and al.PolyFp(A, cs).coeffs() == B.poly(cs).coeffs()
    assert A.poly([1, 2, 3]).coeffs() == [1, 2, 3]
    assert A.poly(cs).coeff(2) == B.poly(cs).coeff(2) and A.poly(cs).leading() == B.poly(cs).leading()


def no_primo_mismo_mensaje(n):
    """Un n compuesto da el mismo ValueError con los dos backends."""
    for backend in ("auto", "gmp"):
        with pytest.raises(ValueError, match=f"^{n} is not prime; cannot build F_p$"):
            al.Fp(n, backend=backend)


def igualdad_hash_repr_y_mezclas(p, otro, fuera):
    """Igualdad, hash, repr y mezclas de cuerpos.

    ``otro`` es un primo del mismo rango y ``fuera`` uno por encima de él, cuyo
    repr no lleva el sufijo del backend.
    """
    a, b = al.Fp(p), al.Fp(p, backend="gmp")
    assert a != b and a == al.Fp(p) and b == al.Fp(p, backend="gmp") and hash(a) == hash(b)
    assert repr(a) == f"Fp({p})" and repr(b) == f"Fp({p}, backend='gmp')"
    assert eval(repr(a), {"Fp": al.Fp}) == a and eval(repr(b), {"Fp": al.Fp}) == b
    assert repr(al.Fp(fuera)) == f"Fp({fuera})"
    assert a != al.Fp(otro) and a != al.Fp(7) and copy.copy(a) is a and copy.deepcopy(a) is a
    f, g = a.poly([1, 2]), b.poly([1, 2])
    assert f != g and hash(f) == hash(g) and f == a.poly([1, 2]) and f.field == a
    for x, y in ((f, g), (g, f), (f, al.Fp(otro).poly([1, 2])), (f, al.Fp(7).poly([1, 2]))):
        with pytest.raises(ValueError, match="cuerpos distintos"):
            x + y
        with pytest.raises(ValueError, match="cuerpos distintos"):
            x.gcd(y)
    assert repr(f) == repr(g) and str(f) == str(g)


def _huella_factor(K):
    """factor, distinct_degree, equal_degree y random_poly con la semilla 77."""
    al.set_seed(77)
    h = K.random_poly(25)
    r = [h.coeffs(), K.random()]
    fac, lc = h.factor()
    r += [[(u.coeffs(), e) for u, e in fac], lc, h.is_irreducible()]
    rad = h.radical().monic()
    dd = rad.distinct_degree()
    r += [[(d, u.coeffs()) for d, u in dd]]
    r += [[[v.coeffs() for v in u.equal_degree(d)] for d, u in dd]]
    grande = K.random_poly(300) * K.random_poly(200)
    r += [grande.coeffs(), (grande % K.random_poly(150)).coeffs(), K.fft_base_root()]
    r.append(al.Fp(5).random())  # estado del generador al final
    return r


def factor_y_generador(p):
    """Factorización y consumo del generador iguales con la misma semilla."""
    assert _huella_factor(al.Fp(p)) == _huella_factor(al.Fp(p, backend="gmp"))


def _producto_en_frio(p, backend, na, nb):
    al.set_seed(5)
    K = al.Fp(p, backend=backend)
    x = K.poly(list(range(1, na + 1))) * K.poly(list(range(2, nb + 2)))
    return x.coeffs(), al.Fp(7).random(), al.Fp(7).random()


def generador_en_frio_con_fft(p, tamanos):
    """Un cuerpo recién creado pide la raíz FFT en el mismo producto que GMP."""
    for na, nb in tamanos:
        assert _producto_en_frio(p, "auto", na, nb) == _producto_en_frio(p, "gmp", na, nb)
