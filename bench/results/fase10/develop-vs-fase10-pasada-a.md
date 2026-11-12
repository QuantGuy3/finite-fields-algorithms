# Comparativa de benchmarks alcp

Base: **f9-final**. Speedup = mediana(base) / mediana(variante); > 1 significa más rápido.
IQR = rango intercuartílico de las muestras. Las medias geométricas excluyen escenarios con error.

- **f9-final**: modo interleave, 2026-11-12T23:58:12+01:00  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3 -fno-ident`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-153-g35eb012 (con cambios sin commit), sha256 58711be750f7  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí
- **f10**: modo interleave, 2026-11-12T23:58:13+01:00  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3 -fno-ident`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-170-gd4ed662 (con cambios sin commit), sha256 2064baf2af80  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí

Checksums: todos los escenarios coinciden con la base.

## Media geométrica del speedup

| ámbito | f10 |
|---|---|
| **global** | 1.288x (n=37) |
| grupo `fp.m127` | 1.145x (n=5) |
| grupo `fp.m61` | 1.220x (n=5) |
| grupo `fp.ntt` | 1.403x (n=5) |
| grupo `fp.p101` | 1.015x (n=5) |
| grupo `fp.p256` | 1.434x (n=5) |
| grupo `fp.p7` | 1.015x (n=5) |
| grupo `fq.m61e2` | 4.800x (n=2) |
| grupo `fq.q2e8` | 0.966x (n=2) |
| grupo `fq.q3e30` | 1.394x (n=1) |
| grupo `fq.q7e4` | 1.376x (n=2) |
| operación `factor` | 1.847x (n=10) |
| operación `gcd` | 1.143x (n=8) |
| operación `gcd_ext` | 0.967x (n=6) |
| operación `is_irreducible` | 1.406x (n=7) |
| operación `pow_mod` | 0.995x (n=6) |

## Detalle por escenario

| escenario | base mediana | base IQR | f10 mediana | f10 mín | f10 IQR | speedup | checksum |
|---|---:|---:|---:|---:|---:|---:|---|
| `fp.p7.gcd.d500` | 59.6 us | 2.4 us | 58.5 us | 54.4 us | 1.6 us | 1.019x | ok `cdf18334cf9b13d7` |
| `fp.p7.gcd_ext.d400` | 165.2 us | 47.6 us | 177.9 us | 124.9 us | 44.5 us | 0.929x | ok `984ac156886a3f82` |
| `fp.p7.pow_mod.d128_k48` | 294.5 us | 78.9 us | 295.1 us | 268.4 us | 3.115 ms | 0.998x | ok `e3cedb8421cd962f` |
| `fp.p7.is_irreducible.d64` | 174.9 us | 27.4 us | 167.6 us | 152.4 us | 21.2 us | 1.044x | ok `9cb1bec87bc433d0` |
| `fp.p7.factor.d62` | 126.0 us | 141.7 us | 115.0 us | 93.2 us | 199.0 us | 1.096x | ok `3425aecb393956ba` |
| `fp.p101.gcd.d500` | 65.9 us | 10.9 us | 66.2 us | 60.5 us | 17.7 us | 0.995x | ok `5cad0c7c5f168edb` |
| `fp.p101.gcd_ext.d400` | 205.8 us | 111.4 us | 182.0 us | 144.8 us | 35.1 us | 1.131x | ok `4fe0534b04a103a1` |
| `fp.p101.pow_mod.d128_k20` | 304.3 us | 36.2 us | 319.3 us | 290.6 us | 63.1 us | 0.953x | ok `bc5334d07b025488` |
| `fp.p101.is_irreducible.d48` | 130.8 us | 37.0 us | 136.1 us | 116.3 us | 30.6 us | 0.961x | ok `5146dc1467eee05b` |
| `fp.p101.factor.d100` | 393.7 us | 85.0 us | 375.9 us | 321.4 us | 60.6 us | 1.047x | ok `48a7604aa4ae63ee` |
| `fp.ntt.gcd.d500` | 76.4 us | 17.2 us | 77.2 us | 71.0 us | 5.6 us | 0.990x | ok `678962135e7a2447` |
| `fp.ntt.gcd_ext.d400` | 244.5 us | 61.0 us | 267.0 us | 201.9 us | 92.1 us | 0.916x | ok `f9dc4e400a7954ee` |
| `fp.ntt.pow_mod.d128_k5` | 1.085 ms | 27.6 us | 1.082 ms | 1.063 ms | 27.7 us | 1.003x | ok `0eb2514aceb37261` |
| `fp.ntt.is_irreducible.d32` | 212.1 us | 230.8 us | 116.8 us | 99.4 us | 353.6 us | 1.815x | ok `1f2827a0d8aeb65e` |
| `fp.ntt.factor.d40` | 1.469 ms | 5.533 ms | 446.3 us | 376.2 us | 4.453 ms | 3.292x | ok `297c76c423fe55aa` |
| `fp.m61.gcd.d500` | 350.4 us | 56.6 us | 346.0 us | 336.2 us | 140.4 us | 1.013x | ok `fda394dde025c1a2` |
| `fp.m61.gcd_ext.d400` | 712.5 us | 34.5 us | 728.1 us | 679.2 us | 56.2 us | 0.979x | ok `be3d81e8acc44b48` |
| `fp.m61.pow_mod.d64_k2` | 971.5 us | 201.9 us | 970.0 us | 948.4 us | 65.2 us | 1.002x | ok `394fb320787700fe` |
| `fp.m61.is_irreducible.d24` | 167.3 us | 15.1 us | 121.3 us | 118.4 us | 6.9 us | 1.379x | ok `9047cf1d3fc29abf` |
| `fp.m61.factor.d26` | 687.5 us | 452.0 us | 348.1 us | 297.4 us | 127.3 us | 1.975x | ok `931b8d0b8b91b0b4` |
| `fp.m127.gcd.d400` | 1.648 ms | 288.6 us | 1.624 ms | 1.599 ms | 51.7 us | 1.015x | ok `1b15fac38c54accc` |
| `fp.m127.gcd_ext.d300` | 3.391 ms | 2.945 ms | 3.965 ms | 2.835 ms | 5.429 ms | 0.855x | ok `45a1b9001453c6ef` |
| `fp.m127.pow_mod.d64_k1` | 2.926 ms | 99.3 us | 2.941 ms | 2.890 ms | 120.9 us | 0.995x | ok `9e9e535b3c4e4e7d` |
| `fp.m127.is_irreducible.d16` | 466.3 us | 23.9 us | 324.7 us | 319.2 us | 8.7 us | 1.436x | ok `2cfb69ee2746aa9d` |
| `fp.m127.factor.d19` | 2.034 ms | 73.3 us | 1.282 ms | 1.265 ms | 32.3 us | 1.587x | ok `7b0defab2417737c` |
| `fp.p256.gcd.d300` | 10.943 ms | 1.639 ms | 6.897 ms | 6.432 ms | 1.410 ms | 1.587x | ok `f69e4050cb1a5861` |
| `fp.p256.gcd_ext.d200` | 12.161 ms | 353.4 us | 11.965 ms | 11.477 ms | 335.5 us | 1.016x | ok `1a9df499c28b9f49` |
| `fp.p256.pow_mod.d64_k1` | 43.329 ms | 1.092 ms | 42.523 ms | 41.324 ms | 1.379 ms | 1.019x | ok `dbe2b595567fbb9c` |
| `fp.p256.is_irreducible.d12` | 4.621 ms | 409.0 us | 2.584 ms | 2.538 ms | 95.8 us | 1.788x | ok `7b839a40c98b0ef0` |
| `fp.p256.factor.d12` | 11.865 ms | 150.461 ms | 5.745 ms | 4.834 ms | 10.071 ms | 2.065x | ok `c33e3512ed388a7e` |
| `fq.q3e30.factor.d5` | 791.6 us | 42.9 us | 567.7 us | 559.1 us | 20.8 us | 1.394x | ok `417a5b753c7a2a07` |
| `fq.q2e8.is_irreducible.d16` | 37.8 us | 2.4 us | 22.4 us | 20.1 us | 3.8 us | 1.688x | ok `9478d590a29a9cbf` |
| `fq.q2e8.factor.d28` | 119.8 us | 80.4 us | 216.6 us | 87.5 us | 1.067 ms | 0.553x | ok `d2fc95c10ececedd` |
| `fq.q7e4.gcd.d200` | 298.1 us | 2.937 ms | 239.5 us | 226.9 us | 598.9 us | 1.245x | ok `8cf19ac90e512feb` |
| `fq.q7e4.factor.d20` | 105.8 us | 25.7 us | 69.6 us | 64.3 us | 1.007 ms | 1.520x | ok `ce23318b1b5fd48e` |
| `fq.m61e2.gcd.d150` | 1.627 ms | 1.377 ms | 1.140 ms | 863.6 us | 1.501 ms | 1.427x | ok `bd8c3c98cc56df84` |
| `fq.m61e2.factor.d7` | 28.115 ms | 9.572 ms | 1.742 ms | 759.3 us | 11.006 ms | 16.138x | ok `d61430d11ee187c3` |
