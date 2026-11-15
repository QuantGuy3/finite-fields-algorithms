# Comparativa de benchmarks alcp

Base: **f11-fpn**. Speedup = mediana(base) / mediana(variante); > 1 significa más rápido.
IQR = rango intercuartílico de las muestras. Las medias geométricas excluyen escenarios con error.

- **f11-fpn**: modo interleave, 2026-11-15T02:56:36+01:00  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-175-g2a1aea5 (con cambios sin commit), sha256 63cabacf04fe  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: no (batería)
- **f12**: modo interleave, 2026-11-15T02:56:37+01:00  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-185-g91d940c (con cambios sin commit), sha256 (fase 12, si  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí

Checksums: todos los escenarios coinciden con la base.

## Media geométrica del speedup

| ámbito | f12 |
|---|---|
| **global** | 1.096x (n=6) |
| grupo `fp.m127` | 1.232x (n=1) |
| grupo `fp.m61` | 1.147x (n=1) |
| grupo `fp.ntt` | 0.949x (n=1) |
| grupo `fp.p101` | 1.084x (n=1) |
| grupo `fp.p256` | 1.017x (n=1) |
| grupo `fp.p7` | 1.173x (n=1) |
| operación `gcd_ext` | 1.096x (n=6) |

## Detalle por escenario

| escenario | base mediana | base IQR | f12 mediana | f12 mín | f12 IQR | speedup | checksum |
|---|---:|---:|---:|---:|---:|---:|---|
| `fp.p7.gcd_ext.d400` | 201.6 us | 84.2 us | 171.8 us | 125.0 us | 57.3 us | 1.173x | ok `984ac156886a3f82` |
| `fp.p101.gcd_ext.d400` | 206.7 us | 47.1 us | 190.7 us | 147.5 us | 73.8 us | 1.084x | ok `4fe0534b04a103a1` |
| `fp.ntt.gcd_ext.d400` | 250.6 us | 59.7 us | 264.1 us | 201.9 us | 81.0 us | 0.949x | ok `f9dc4e400a7954ee` |
| `fp.m61.gcd_ext.d400` | 1.388 ms | 1.264 ms | 1.209 ms | 831.4 us | 7.795 ms | 1.147x | ok `be3d81e8acc44b48` |
| `fp.m127.gcd_ext.d300` | 2.959 ms | 329.3 us | 2.402 ms | 2.360 ms | 264.8 us | 1.232x | ok `45a1b9001453c6ef` |
| `fp.p256.gcd_ext.d200` | 2.828 ms | 181.0 us | 2.779 ms | 2.689 ms | 400.8 us | 1.017x | ok `1a9df499c28b9f49` |
