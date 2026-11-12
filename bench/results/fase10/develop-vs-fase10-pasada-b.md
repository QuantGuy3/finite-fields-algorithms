# Comparativa de benchmarks alcp

Base: **f9-final**. Speedup = mediana(base) / mediana(variante); > 1 significa más rápido.
IQR = rango intercuartílico de las muestras. Las medias geométricas excluyen escenarios con error.

- **f9-final**: modo interleave, 2026-11-13T00:03:50+01:00  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3 -fno-ident`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-153-g35eb012 (con cambios sin commit), sha256 58711be750f7  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí
- **f10**: modo interleave, 2026-11-13T00:03:51+01:00  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3 -fno-ident`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-170-gd4ed662 (con cambios sin commit), sha256 2064baf2af80  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí

Checksums: todos los escenarios coinciden con la base.

## Media geométrica del speedup

| ámbito | f10 |
|---|---|
| **global** | 1.182x (n=37) |
| grupo `fp.m127` | 1.143x (n=5) |
| grupo `fp.m61` | 1.198x (n=5) |
| grupo `fp.ntt` | 1.083x (n=5) |
| grupo `fp.p101` | 1.023x (n=5) |
| grupo `fp.p256` | 1.452x (n=5) |
| grupo `fp.p7` | 0.883x (n=5) |
| grupo `fq.m61e2` | 1.866x (n=2) |
| grupo `fq.q2e8` | 1.360x (n=2) |
| grupo `fq.q3e30` | 1.388x (n=1) |
| grupo `fq.q7e4` | 1.391x (n=2) |
| operación `factor` | 1.466x (n=10) |
| operación `gcd` | 1.133x (n=8) |
| operación `gcd_ext` | 1.018x (n=6) |
| operación `is_irreducible` | 1.231x (n=7) |
| operación `pow_mod` | 0.965x (n=6) |

## Detalle por escenario

| escenario | base mediana | base IQR | f10 mediana | f10 mín | f10 IQR | speedup | checksum |
|---|---:|---:|---:|---:|---:|---:|---|
| `fp.p7.gcd.d500` | 59.1 us | 2.7 us | 59.0 us | 55.5 us | 7.4 us | 1.002x | ok `cdf18334cf9b13d7` |
| `fp.p7.gcd_ext.d400` | 184.0 us | 75.5 us | 197.0 us | 125.2 us | 59.7 us | 0.934x | ok `984ac156886a3f82` |
| `fp.p7.pow_mod.d128_k48` | 283.8 us | 21.1 us | 283.7 us | 265.1 us | 16.1 us | 1.000x | ok `e3cedb8421cd962f` |
| `fp.p7.is_irreducible.d64` | 194.8 us | 84.2 us | 350.0 us | 155.1 us | 1.971 ms | 0.556x | ok `9cb1bec87bc433d0` |
| `fp.p7.factor.d62` | 109.1 us | 27.2 us | 105.8 us | 93.6 us | 46.0 us | 1.031x | ok `3425aecb393956ba` |
| `fp.p101.gcd.d500` | 65.2 us | 2.6 us | 65.0 us | 60.5 us | 2.0 us | 1.003x | ok `5cad0c7c5f168edb` |
| `fp.p101.gcd_ext.d400` | 248.2 us | 157.7 us | 189.1 us | 143.9 us | 135.8 us | 1.313x | ok `4fe0534b04a103a1` |
| `fp.p101.pow_mod.d128_k20` | 321.1 us | 307.4 us | 403.2 us | 292.2 us | 523.2 us | 0.796x | ok `bc5334d07b025488` |
| `fp.p101.is_irreducible.d48` | 127.7 us | 24.5 us | 125.0 us | 116.2 us | 23.1 us | 1.022x | ok `5146dc1467eee05b` |
| `fp.p101.factor.d100` | 390.0 us | 44.2 us | 373.0 us | 322.2 us | 47.3 us | 1.046x | ok `48a7604aa4ae63ee` |
| `fp.ntt.gcd.d500` | 74.5 us | 3.0 us | 75.6 us | 70.3 us | 2.7 us | 0.985x | ok `678962135e7a2447` |
| `fp.ntt.gcd_ext.d400` | 253.7 us | 78.0 us | 263.0 us | 198.8 us | 70.4 us | 0.965x | ok `f9dc4e400a7954ee` |
| `fp.ntt.pow_mod.d128_k5` | 1.085 ms | 28.5 us | 1.089 ms | 1.067 ms | 39.7 us | 0.997x | ok `0eb2514aceb37261` |
| `fp.ntt.is_irreducible.d32` | 144.5 us | 12.8 us | 106.3 us | 98.7 us | 242.6 us | 1.359x | ok `1f2827a0d8aeb65e` |
| `fp.ntt.factor.d40` | 454.8 us | 24.4 us | 393.7 us | 371.4 us | 17.2 us | 1.155x | ok `297c76c423fe55aa` |
| `fp.m61.gcd.d500` | 347.8 us | 17.6 us | 348.3 us | 336.6 us | 19.8 us | 0.999x | ok `fda394dde025c1a2` |
| `fp.m61.gcd_ext.d400` | 749.2 us | 78.3 us | 767.1 us | 685.5 us | 106.5 us | 0.977x | ok `be3d81e8acc44b48` |
| `fp.m61.pow_mod.d64_k2` | 1.018 ms | 72.7 us | 1.004 ms | 950.8 us | 69.7 us | 1.014x | ok `394fb320787700fe` |
| `fp.m61.is_irreducible.d24` | 167.8 us | 6.9 us | 121.1 us | 118.5 us | 3.3 us | 1.386x | ok `9047cf1d3fc29abf` |
| `fp.m61.factor.d26` | 554.0 us | 22.0 us | 307.2 us | 297.1 us | 11.1 us | 1.803x | ok `931b8d0b8b91b0b4` |
| `fp.m127.gcd.d400` | 1.638 ms | 41.4 us | 1.631 ms | 1.599 ms | 44.6 us | 1.004x | ok `1b15fac38c54accc` |
| `fp.m127.gcd_ext.d300` | 2.902 ms | 2.545 ms | 2.992 ms | 2.824 ms | 265.6 us | 0.970x | ok `45a1b9001453c6ef` |
| `fp.m127.pow_mod.d64_k1` | 3.181 ms | 1.996 ms | 3.212 ms | 2.890 ms | 1.176 ms | 0.991x | ok `9e9e535b3c4e4e7d` |
| `fp.m127.is_irreducible.d16` | 467.8 us | 24.2 us | 324.9 us | 319.4 us | 13.6 us | 1.440x | ok `2cfb69ee2746aa9d` |
| `fp.m127.factor.d19` | 2.111 ms | 1.203 ms | 1.505 ms | 1.267 ms | 573.4 us | 1.403x | ok `7b0defab2417737c` |
| `fp.p256.gcd.d300` | 10.619 ms | 451.2 us | 6.513 ms | 6.413 ms | 177.6 us | 1.630x | ok `f69e4050cb1a5861` |
| `fp.p256.gcd_ext.d200` | 12.165 ms | 396.6 us | 12.265 ms | 11.499 ms | 647.0 us | 0.992x | ok `1a9df499c28b9f49` |
| `fp.p256.pow_mod.d64_k1` | 43.036 ms | 1.524 ms | 42.402 ms | 41.465 ms | 1.354 ms | 1.015x | ok `dbe2b595567fbb9c` |
| `fp.p256.is_irreducible.d12` | 4.595 ms | 285.5 us | 2.611 ms | 2.533 ms | 104.4 us | 1.760x | ok `7b839a40c98b0ef0` |
| `fp.p256.factor.d12` | 12.231 ms | 18.787 ms | 5.475 ms | 4.839 ms | 3.248 ms | 2.234x | ok `c33e3512ed388a7e` |
| `fq.q3e30.factor.d5` | 791.2 us | 38.6 us | 570.2 us | 559.6 us | 16.7 us | 1.388x | ok `417a5b753c7a2a07` |
| `fq.q2e8.is_irreducible.d16` | 37.7 us | 1.4 us | 23.9 us | 20.0 us | 8.8 us | 1.577x | ok `9478d590a29a9cbf` |
| `fq.q2e8.factor.d28` | 105.6 us | 4.3 us | 90.1 us | 87.1 us | 6.8 us | 1.172x | ok `d2fc95c10ececedd` |
| `fq.q7e4.gcd.d200` | 248.6 us | 24.9 us | 233.8 us | 226.5 us | 11.5 us | 1.063x | ok `8cf19ac90e512feb` |
| `fq.q7e4.factor.d20` | 133.6 us | 114.0 us | 73.4 us | 63.9 us | 70.4 us | 1.820x | ok `ce23318b1b5fd48e` |
| `fq.m61e2.gcd.d150` | 1.389 ms | 57.6 us | 879.4 us | 858.9 us | 35.3 us | 1.580x | ok `bd8c3c98cc56df84` |
| `fq.m61e2.factor.d7` | 1.727 ms | 3.801 ms | 782.9 us | 759.9 us | 711.6 us | 2.205x | ok `d61430d11ee187c3` |
