# Comparativa de benchmarks alcp

Base: **suite-base**. Speedup = mediana(base) / mediana(variante); > 1 significa más rápido.
IQR = rango intercuartílico de las muestras. Las medias geométricas excluyen escenarios con error.

- **suite-base**: modo interleave, 2026-11-15T09:26:34+01:00  
  CPU 11th Gen Intel(R) Core(TM) i5-1145G7 @ 2.60GHz (4 núcleos / 8 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 16.2.0, GMP 6.3.0, flags `-O3`  
  include `~/AppData/Roaming/Claude/scratch-workspaces/d0decc00-67fa-4c07-83eb-e964fecdfdc2/5ff6bbd8-88a2-4dfa-ab8a-b922246efa5e/scratch-2026-11-14-08dac2/work/base_v100/include` @ ?, sha256 df35d9d7d787  
  energía: GUID de plan de energía: 381b4222-f694-41f0-9685-ff5bb260df2e  (Equilibrado); corriente: sí
- **suite-fase9**: modo interleave, 2026-11-15T09:26:34+01:00  
  CPU 11th Gen Intel(R) Core(TM) i5-1145G7 @ 2.60GHz (4 núcleos / 8 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 16.2.0, GMP 6.3.0, flags `-O3`  
  include `~/AppData/Roaming/Claude/scratch-workspaces/d0decc00-67fa-4c07-83eb-e964fecdfdc2/5ff6bbd8-88a2-4dfa-ab8a-b922246efa5e/scratch-2026-11-14-08dac2/repo/finite-fields-algorithms/include` @ v0.1.0-135-g76a769c (con cambios sin commit), sha256 108e6098c2c9  
  energía: GUID de plan de energía: 381b4222-f694-41f0-9685-ff5bb260df2e  (Equilibrado); corriente: sí

Checksums: todos los escenarios coinciden con la base.

## Media geométrica del speedup

| ámbito | suite-fase9 |
|---|---|
| **global** | 1.002x (n=10) |
| grupo `fast` | 1.010x (n=1) |
| grupo `fp.m127` | 1.012x (n=1) |
| grupo `fp.m61` | 1.010x (n=1) |
| grupo `fp.ntt` | 0.969x (n=2) |
| grupo `fp.p101` | 1.011x (n=1) |
| grupo `fp.p256` | 0.963x (n=1) |
| grupo `fq.m61e2` | 1.002x (n=1) |
| grupo `fq.q2e8` | 1.037x (n=2) |
| operación `elem_muladd` | 1.002x (n=1) |
| operación `factor` | 1.065x (n=1) |
| operación `gcd` | 0.952x (n=1) |
| operación `gcd_ext` | 0.963x (n=1) |
| operación `is_irreducible` | 1.011x (n=2) |
| operación `mul_karatsuba` | 1.010x (n=1) |
| operación `mul_school` | 0.999x (n=2) |
| operación `toeplitz_lower_inverse` | 1.010x (n=1) |

## Detalle por escenario

| escenario | base mediana | base IQR | suite-fase9 mediana | suite-fase9 mín | suite-fase9 IQR | speedup | checksum |
|---|---:|---:|---:|---:|---:|---:|---|
| `fp.p101.mul_school.d512` | 115.8 us | 2.9 us | 114.5 us | 112.7 us | 1.6 us | 1.011x | ok `8289633c899317a1` |
| `fp.ntt.mul_school.d512` | 185.3 us | 8.3 us | 187.7 us | 183.1 us | 8.3 us | 0.987x | ok `e296393a6a637046` |
| `fp.ntt.gcd.d500` | 114.7 us | 5.2 us | 120.5 us | 117.2 us | 5.3 us | 0.952x | ok `678962135e7a2447` |
| `fp.m61.mul_karatsuba.d512` | 191.8 us | 7.0 us | 189.8 us | 179.9 us | 9.2 us | 1.010x | ok `a2dcbeaa6574fcb8` |
| `fp.m127.is_irreducible.d16` | 1.111 ms | 29.1 us | 1.098 ms | 1.085 ms | 28.8 us | 1.012x | ok `2cfb69ee2746aa9d` |
| `fp.p256.gcd_ext.d200` | 13.694 ms | 660.1 us | 14.227 ms | 13.506 ms | 546.0 us | 0.963x | ok `1a9df499c28b9f49` |
| `fq.q2e8.is_irreducible.d16` | 42.5 us | 2.8 us | 42.1 us | 41.0 us | 2.6 us | 1.010x | ok `9478d590a29a9cbf` |
| `fq.q2e8.factor.d28` | 148.2 us | 6.8 us | 139.1 us | 135.7 us | 6.3 us | 1.065x | ok `d2fc95c10ececedd` |
| `fq.m61e2.elem_muladd.n100000` | 10.392 ms | 565.9 us | 10.374 ms | 10.071 ms | 305.5 us | 1.002x | ok `1814347c960518d8` |
| `fast.p7.toeplitz_lower_inverse.n1024` | 101.1 us | 8.6 us | 100.1 us | 87.0 us | 8.2 us | 1.010x | ok `5df08c92a814155a` |
