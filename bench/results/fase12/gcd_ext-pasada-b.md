# Comparativa de benchmarks alcp

Base: **f11-fpn**. Speedup = mediana(base) / mediana(variante); > 1 significa más rápido.
IQR = rango intercuartílico de las muestras. Las medias geométricas excluyen escenarios con error.

- **f11-fpn**: modo interleave, 2026-11-15T02:57:39+01:00  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-175-g2a1aea5 (con cambios sin commit), sha256 63cabacf04fe  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí
- **f12**: modo interleave, 2026-11-15T02:57:40+01:00  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-185-g91d940c (con cambios sin commit), sha256 (fase 12, si  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí

Checksums: todos los escenarios coinciden con la base.

## Media geométrica del speedup

| ámbito | f12 |
|---|---|
| **global** | 1.065x (n=6) |
| grupo `fp.m127` | 1.243x (n=1) |
| grupo `fp.m61` | 1.014x (n=1) |
| grupo `fp.ntt` | 0.957x (n=1) |
| grupo `fp.p101` | 1.087x (n=1) |
| grupo `fp.p256` | 1.040x (n=1) |
| grupo `fp.p7` | 1.069x (n=1) |
| operación `gcd_ext` | 1.065x (n=6) |

## Detalle por escenario

| escenario | base mediana | base IQR | f12 mediana | f12 mín | f12 IQR | speedup | checksum |
|---|---:|---:|---:|---:|---:|---:|---|
| `fp.p7.gcd_ext.d400` | 178.0 us | 55.9 us | 166.6 us | 125.3 us | 54.2 us | 1.069x | ok `984ac156886a3f82` |
| `fp.p101.gcd_ext.d400` | 213.3 us | 57.2 us | 196.3 us | 146.9 us | 78.7 us | 1.087x | ok `4fe0534b04a103a1` |
| `fp.ntt.gcd_ext.d400` | 246.2 us | 56.5 us | 257.4 us | 203.8 us | 60.4 us | 0.957x | ok `f9dc4e400a7954ee` |
| `fp.m61.gcd_ext.d400` | 755.8 us | 98.8 us | 745.6 us | 677.5 us | 189.2 us | 1.014x | ok `be3d81e8acc44b48` |
| `fp.m127.gcd_ext.d300` | 3.003 ms | 626.0 us | 2.415 ms | 2.359 ms | 303.1 us | 1.243x | ok `45a1b9001453c6ef` |
| `fp.p256.gcd_ext.d200` | 2.852 ms | 345.4 us | 2.742 ms | 2.673 ms | 327.2 us | 1.040x | ok `1a9df499c28b9f49` |
