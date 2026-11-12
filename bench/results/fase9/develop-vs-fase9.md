# Comparativa de benchmarks alcp

Base: **f9-base**. Speedup = mediana(base) / mediana(variante); > 1 significa más rápido.
IQR = rango intercuartílico de las muestras. Las medias geométricas excluyen escenarios con error.

- **f9-base**: modo interleave, 2026-11-11T18:06:04+01:00 (nota: fase 9: develop (76a769c) frente a feature/pow-x-mod (0175514), 5 rondas intercaladas por escenario, 5 repeticiones y 0,25 s como minimo por ronda)  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3 -fno-ident`  
  include `~\AppData\Local\Temp\claude\aaa04f0f271f5069\44930302-82d7-47a1-a388-fe0080ffbc10\scratchpad\base\include` @ ?, sha256 df35d9d7d787  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí
- **f9-final**: modo interleave, 2026-11-11T18:06:05+01:00 (nota: fase 9: develop (76a769c) frente a feature/pow-x-mod (0175514), 5 rondas intercaladas por escenario, 5 repeticiones y 0,25 s como minimo por ronda)  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3 -fno-ident`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-153-g35eb012 (con cambios sin commit), sha256 58711be750f7  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí

Checksums: todos los escenarios coinciden con la base.

## Media geométrica del speedup

| ámbito | f9-final |
|---|---|
| **global** | 1.064x (n=128) |
| grupo `fast` | 1.010x (n=10) |
| grupo `fp.m127` | 1.180x (n=14) |
| grupo `fp.m61` | 1.108x (n=14) |
| grupo `fp.ntt` | 1.061x (n=16) |
| grupo `fp.p101` | 1.035x (n=14) |
| grupo `fp.p256` | 1.065x (n=16) |
| grupo `fp.p7` | 1.014x (n=14) |
| grupo `fq.build` | 1.042x (n=2) |
| grupo `fq.m61e2` | 1.049x (n=10) |
| grupo `fq.q2e8` | 1.067x (n=6) |
| grupo `fq.q3e30` | 1.054x (n=6) |
| grupo `fq.q7e4` | 1.024x (n=6) |
| operación `build` | 1.042x (n=2) |
| operación `dft` | 0.996x (n=3) |
| operación `divmod` | 1.001x (n=8) |
| operación `elem_inv` | 1.007x (n=10) |
| operación `elem_muladd` | 0.996x (n=10) |
| operación `elem_pow` | 0.988x (n=6) |
| operación `factor` | 1.402x (n=10) |
| operación `gcd` | 1.005x (n=8) |
| operación `gcd_ext` | 1.012x (n=6) |
| operación `idft` | 0.995x (n=1) |
| operación `is_irreducible` | 1.291x (n=7) |
| operación `mul_auto` | 1.006x (n=7) |
| operación `mul_fft` | 0.995x (n=6) |
| operación `mul_karatsuba` | 0.996x (n=16) |
| operación `mul_school` | 1.001x (n=16) |
| operación `pow_mod` | 1.522x (n=6) |
| operación `toeplitz_divmod` | 0.987x (n=2) |
| operación `toeplitz_lower_inverse` | 1.050x (n=3) |
| operación `toeplitz_lower_vec` | 1.002x (n=1) |

## Detalle por escenario

| escenario | base mediana | base IQR | f9-final mediana | f9-final mín | f9-final IQR | speedup | checksum |
|---|---:|---:|---:|---:|---:|---:|---|
| `fp.p7.elem_muladd.n400000` | 1.686 ms | 26.8 us | 1.695 ms | 1.674 ms | 27.7 us | 0.995x | ok `cf4797a827e7f9ec` |
| `fp.p7.elem_inv.n100000` | 341.7 us | 7.9 us | 341.4 us | 333.8 us | 10.0 us | 1.001x | ok `7beb5a3238b919cb` |
| `fp.p7.elem_pow.n100000` | 947.7 us | 22.1 us | 951.5 us | 923.8 us | 21.9 us | 0.996x | ok `a7f8c429d0d81b73` |
| `fp.p7.mul_school.d64` | 21.8 us | 0.6 us | 22.2 us | 21.4 us | 0.6 us | 0.982x | ok `559357b5bc3c57c2` |
| `fp.p7.mul_school.d512` | 52.9 us | 1.3 us | 52.9 us | 52.2 us | 1.3 us | 1.000x | ok `5936b7480b151eb3` |
| `fp.p7.mul_karatsuba.d512` | 73.9 us | 3.1 us | 74.4 us | 70.4 us | 3.6 us | 0.993x | ok `d72c59b658ac0379` |
| `fp.p7.mul_karatsuba.d4096` | 1.053 ms | 194.7 us | 1.045 ms | 759.1 us | 177.0 us | 1.008x | ok `00f3dde93cbd25a4` |
| `fp.p7.mul_auto.d2048` | 51.9 us | 3.9 us | 51.7 us | 49.9 us | 1.9 us | 1.004x | ok `2b256c747e0070c7` |
| `fp.p7.divmod.d2000_1000` | 86.3 us | 4.8 us | 86.3 us | 82.5 us | 4.4 us | 1.000x | ok `958d383cda71b699` |
| `fp.p7.gcd.d500` | 57.3 us | 1.8 us | 59.1 us | 56.6 us | 1.8 us | 0.970x | ok `cdf18334cf9b13d7` |
| `fp.p7.gcd_ext.d400` | 158.1 us | 29.9 us | 157.6 us | 126.0 us | 30.0 us | 1.003x | ok `984ac156886a3f82` |
| `fp.p7.pow_mod.d128_k48` | 370.4 us | 20.8 us | 285.4 us | 251.0 us | 19.1 us | 1.298x | ok `e3cedb8421cd962f` |
| `fp.p7.is_irreducible.d64` | 164.4 us | 20.6 us | 165.0 us | 153.6 us | 20.9 us | 0.996x | ok `9cb1bec87bc433d0` |
| `fp.p7.factor.d62` | 99.9 us | 6.1 us | 100.7 us | 93.9 us | 6.3 us | 0.992x | ok `3425aecb393956ba` |
| `fp.p101.elem_muladd.n400000` | 1.701 ms | 38.5 us | 1.708 ms | 1.674 ms | 39.0 us | 0.996x | ok `e51aa870ce6269eb` |
| `fp.p101.elem_inv.n100000` | 672.3 us | 14.6 us | 669.2 us | 662.5 us | 14.4 us | 1.005x | ok `69d137d626075364` |
| `fp.p101.elem_pow.n100000` | 1.975 ms | 45.4 us | 2.059 ms | 2.001 ms | 44.1 us | 0.959x | ok `09fec44561c97afa` |
| `fp.p101.mul_school.d64` | 23.7 us | 0.6 us | 23.7 us | 23.3 us | 0.7 us | 1.000x | ok `5a0fa852855ea8b0` |
| `fp.p101.mul_school.d512` | 61.8 us | 1.5 us | 61.8 us | 60.9 us | 1.6 us | 1.000x | ok `8289633c899317a1` |
| `fp.p101.mul_karatsuba.d512` | 74.7 us | 2.5 us | 74.3 us | 71.4 us | 2.3 us | 1.005x | ok `fea453dad54c0188` |
| `fp.p101.mul_karatsuba.d4096` | 1.012 ms | 171.8 us | 1.033 ms | 753.7 us | 188.8 us | 0.980x | ok `82f83f0b7fe7713b` |
| `fp.p101.mul_auto.d2048` | 77.0 us | 13.2 us | 77.0 us | 74.0 us | 13.9 us | 1.000x | ok `3631fff5520b84d9` |
| `fp.p101.divmod.d2000_1000` | 125.8 us | 8.9 us | 125.6 us | 120.0 us | 8.3 us | 1.002x | ok `ce32beed1dda91cd` |
| `fp.p101.gcd.d500` | 65.7 us | 2.1 us | 65.6 us | 62.3 us | 2.4 us | 1.002x | ok `5cad0c7c5f168edb` |
| `fp.p101.gcd_ext.d400` | 183.8 us | 34.9 us | 183.6 us | 147.8 us | 49.6 us | 1.001x | ok `4fe0534b04a103a1` |
| `fp.p101.pow_mod.d128_k20` | 429.5 us | 21.2 us | 294.2 us | 283.4 us | 16.1 us | 1.460x | ok `bc5334d07b025488` |
| `fp.p101.is_irreducible.d48` | 121.5 us | 4.8 us | 113.2 us | 109.1 us | 3.5 us | 1.073x | ok `5146dc1467eee05b` |
| `fp.p101.factor.d100` | 418.4 us | 19.7 us | 383.2 us | 337.8 us | 23.7 us | 1.092x | ok `48a7604aa4ae63ee` |
| `fp.ntt.elem_muladd.n400000` | 2.510 ms | 55.9 us | 2.500 ms | 2.453 ms | 57.5 us | 1.004x | ok `682b833fe4edd17b` |
| `fp.ntt.elem_inv.n100000` | 2.967 ms | 43.6 us | 2.974 ms | 2.917 ms | 53.6 us | 0.998x | ok `d275b741e6b3050e` |
| `fp.ntt.elem_pow.n50000` | 6.768 ms | 77.1 us | 6.799 ms | 6.705 ms | 77.7 us | 0.996x | ok `c27b88ab2935c700` |
| `fp.ntt.mul_school.d64` | 53.6 us | 1.5 us | 52.9 us | 51.8 us | 1.4 us | 1.013x | ok `67c7e1645a9cc6ae` |
| `fp.ntt.mul_school.d512` | 146.9 us | 4.1 us | 146.9 us | 142.7 us | 4.1 us | 1.000x | ok `e296393a6a637046` |
| `fp.ntt.mul_karatsuba.d512` | 104.2 us | 3.0 us | 104.7 us | 100.4 us | 2.9 us | 0.995x | ok `964e15063fb16df4` |
| `fp.ntt.mul_karatsuba.d4096` | 1.344 ms | 173.2 us | 1.345 ms | 992.0 us | 177.3 us | 0.999x | ok `d656b678f0c2ca16` |
| `fp.ntt.mul_fft.d4096` | 225.5 us | 33.7 us | 221.8 us | 149.8 us | 32.8 us | 1.017x | ok `f4c81b85220fb683` |
| `fp.ntt.mul_fft.d32768` | 1.315 ms | 176.7 us | 1.391 ms | 1.133 ms | 163.7 us | 0.945x | ok `8228e76950faded3` |
| `fp.ntt.mul_auto.d2048` | 157.7 us | 26.6 us | 154.4 us | 115.5 us | 28.8 us | 1.021x | ok `02e67c888996018d` |
| `fp.ntt.divmod.d2000_1000` | 187.6 us | 9.9 us | 187.9 us | 180.3 us | 11.2 us | 0.998x | ok `7adfbb2614325099` |
| `fp.ntt.gcd.d500` | 81.8 us | 2.5 us | 76.2 us | 73.0 us | 2.7 us | 1.073x | ok `678962135e7a2447` |
| `fp.ntt.gcd_ext.d400` | 260.2 us | 39.0 us | 243.1 us | 196.5 us | 38.1 us | 1.070x | ok `f9dc4e400a7954ee` |
| `fp.ntt.pow_mod.d128_k5` | 1.377 ms | 32.8 us | 1.104 ms | 1.077 ms | 26.7 us | 1.247x | ok `0eb2514aceb37261` |
| `fp.ntt.is_irreducible.d32` | 175.6 us | 10.4 us | 146.2 us | 141.7 us | 4.3 us | 1.201x | ok `1f2827a0d8aeb65e` |
| `fp.ntt.factor.d40` | 677.2 us | 26.8 us | 446.9 us | 420.7 us | 25.2 us | 1.515x | ok `297c76c423fe55aa` |
| `fp.m61.elem_muladd.n400000` | 2.206 ms | 50.4 us | 2.198 ms | 2.155 ms | 49.8 us | 1.004x | ok `b8e325f73ad90582` |
| `fp.m61.elem_inv.n100000` | 8.356 ms | 85.5 us | 8.362 ms | 8.220 ms | 97.0 us | 0.999x | ok `41e7fe38de6fdcc1` |
| `fp.m61.elem_pow.n20000` | 6.053 ms | 89.5 us | 6.051 ms | 5.994 ms | 70.3 us | 1.000x | ok `a3680ece7fc07932` |
| `fp.m61.mul_school.d64` | 78.5 us | 2.2 us | 78.2 us | 77.3 us | 2.3 us | 1.004x | ok `bed6e9e86907de79` |
| `fp.m61.mul_school.d512` | 205.6 us | 5.7 us | 204.8 us | 199.1 us | 5.7 us | 1.004x | ok `43c3884710f7d468` |
| `fp.m61.mul_karatsuba.d512` | 133.9 us | 4.9 us | 134.2 us | 129.8 us | 4.6 us | 0.998x | ok `a2dcbeaa6574fcb8` |
| `fp.m61.mul_karatsuba.d4096` | 1.476 ms | 221.6 us | 1.470 ms | 1.145 ms | 215.0 us | 1.004x | ok `37d5deaa1cfeb600` |
| `fp.m61.mul_auto.d2048` | 709.2 us | 37.4 us | 708.6 us | 548.5 us | 40.0 us | 1.001x | ok `73174ffa4e90d6fa` |
| `fp.m61.divmod.d2000_1000` | 847.0 us | 19.3 us | 850.2 us | 824.9 us | 17.2 us | 0.996x | ok `a8710fc5aaa24d09` |
| `fp.m61.gcd.d500` | 356.0 us | 9.9 us | 347.1 us | 335.8 us | 9.5 us | 1.026x | ok `fda394dde025c1a2` |
| `fp.m61.gcd_ext.d400` | 728.0 us | 33.1 us | 720.8 us | 676.3 us | 28.6 us | 1.010x | ok `be3d81e8acc44b48` |
| `fp.m61.pow_mod.d64_k2` | 1.516 ms | 28.6 us | 989.6 us | 957.5 us | 34.9 us | 1.532x | ok `394fb320787700fe` |
| `fp.m61.is_irreducible.d24` | 276.9 us | 10.7 us | 167.1 us | 163.2 us | 5.2 us | 1.657x | ok `9047cf1d3fc29abf` |
| `fp.m61.factor.d26` | 874.6 us | 26.5 us | 555.8 us | 535.2 us | 19.3 us | 1.574x | ok `931b8d0b8b91b0b4` |
| `fp.m127.elem_muladd.n200000` | 3.050 ms | 70.8 us | 3.047 ms | 2.971 ms | 69.0 us | 1.001x | ok `16fab7b139aa9aab` |
| `fp.m127.elem_inv.n50000` | 26.281 ms | 618.1 us | 26.422 ms | 25.572 ms | 1.163 ms | 0.995x | ok `c7d67d6018036bf1` |
| `fp.m127.elem_pow.n10000` | 18.216 ms | 242.7 us | 18.546 ms | 18.032 ms | 206.0 us | 0.982x | ok `308896e55b40c815` |
| `fp.m127.mul_school.d64` | 283.2 us | 7.6 us | 283.2 us | 273.8 us | 7.9 us | 1.000x | ok `a9664408b0fb88e7` |
| `fp.m127.mul_school.d512` | 797.7 us | 20.6 us | 797.7 us | 773.2 us | 20.6 us | 1.000x | ok `98eca357802203c0` |
| `fp.m127.mul_karatsuba.d512` | 388.6 us | 16.7 us | 387.9 us | 376.9 us | 14.7 us | 1.002x | ok `f773c153fde34172` |
| `fp.m127.mul_karatsuba.d2048` | 1.365 ms | 231.2 us | 1.350 ms | 1.022 ms | 184.5 us | 1.011x | ok `695e0d0f13c14e87` |
| `fp.m127.mul_auto.d2048` | 1.498 ms | 83.4 us | 1.499 ms | 1.393 ms | 92.5 us | 1.000x | ok `1bc667b834b9e559` |
| `fp.m127.divmod.d2000_1000` | 3.060 ms | 95.7 us | 3.052 ms | 2.984 ms | 92.9 us | 1.003x | ok `a8babdcd119eb404` |
| `fp.m127.gcd.d400` | 1.680 ms | 51.2 us | 1.662 ms | 1.627 ms | 52.3 us | 1.011x | ok `1b15fac38c54accc` |
| `fp.m127.gcd_ext.d300` | 2.801 ms | 115.4 us | 2.814 ms | 2.657 ms | 97.1 us | 0.995x | ok `45a1b9001453c6ef` |
| `fp.m127.pow_mod.d64_k1` | 6.775 ms | 253.1 us | 2.965 ms | 2.897 ms | 66.0 us | 2.285x | ok `9e9e535b3c4e4e7d` |
| `fp.m127.is_irreducible.d16` | 830.2 us | 18.3 us | 467.4 us | 449.3 us | 14.1 us | 1.776x | ok `2cfb69ee2746aa9d` |
| `fp.m127.factor.d19` | 5.088 ms | 181.8 us | 2.031 ms | 1.984 ms | 67.0 us | 2.505x | ok `7b0defab2417737c` |
| `fp.p256.elem_muladd.n200000` | 31.629 ms | 22.673 ms | 31.588 ms | 30.945 ms | 23.278 ms | 1.001x | ok `cc3cab838e9b19f1` |
| `fp.p256.elem_inv.n50000` | 63.987 ms | 1.299 ms | 64.898 ms | 62.568 ms | 1.634 ms | 0.986x | ok `89f920a8eba0c743` |
| `fp.p256.elem_pow.n2000` | 19.219 ms | 278.3 us | 19.266 ms | 18.698 ms | 320.9 us | 0.998x | ok `40472b256a3c877d` |
| `fp.p256.mul_school.d64` | 2.469 ms | 59.2 us | 2.450 ms | 2.397 ms | 59.2 us | 1.008x | ok `f5d3d87e3ed0977e` |
| `fp.p256.mul_school.d512` | 6.275 ms | 201.9 us | 6.273 ms | 6.086 ms | 139.2 us | 1.000x | ok `6fd19bd7b3ceab69` |
| `fp.p256.mul_karatsuba.d512` | 1.815 ms | 285.7 us | 1.869 ms | 1.501 ms | 277.8 us | 0.971x | ok `4b2f43bf0f878408` |
| `fp.p256.mul_karatsuba.d2048` | 11.346 ms | 1.312 ms | 11.563 ms | 10.389 ms | 1.441 ms | 0.981x | ok `b4b89a80c2a3aaa9` |
| `fp.p256.mul_fft.d4096` | 15.448 ms | 629.1 us | 15.364 ms | 14.724 ms | 625.0 us | 1.005x | ok `60ed510564513dfb` |
| `fp.p256.mul_fft.d8192` | 31.817 ms | 609.6 us | 31.886 ms | 31.091 ms | 614.9 us | 0.998x | ok `47812935df4de5fe` |
| `fp.p256.mul_auto.d2048` | 3.542 ms | 175.6 us | 3.539 ms | 3.361 ms | 201.7 us | 1.001x | ok `3d89402081500506` |
| `fp.p256.divmod.d1000_500` | 3.870 ms | 210.1 us | 3.852 ms | 3.490 ms | 180.6 us | 1.005x | ok `0bebce51d98eb3f4` |
| `fp.p256.gcd.d300` | 10.534 ms | 230.2 us | 10.594 ms | 10.255 ms | 228.6 us | 0.994x | ok `f69e4050cb1a5861` |
| `fp.p256.gcd_ext.d200` | 12.064 ms | 265.0 us | 12.156 ms | 11.741 ms | 351.3 us | 0.992x | ok `1a9df499c28b9f49` |
| `fp.p256.pow_mod.d64_k1` | 65.241 ms | 827.7 us | 43.437 ms | 42.828 ms | 624.9 us | 1.502x | ok `dbe2b595567fbb9c` |
| `fp.p256.is_irreducible.d12` | 6.758 ms | 291.3 us | 4.827 ms | 4.427 ms | 135.1 us | 1.400x | ok `7b839a40c98b0ef0` |
| `fp.p256.factor.d12` | 13.957 ms | 214.7 us | 10.083 ms | 9.854 ms | 271.7 us | 1.384x | ok `c33e3512ed388a7e` |
| `fq.q3e30.elem_muladd.n4000` | 1.781 ms | 46.2 us | 1.780 ms | 1.733 ms | 50.9 us | 1.000x | ok `16edfcc06a08028a` |
| `fq.q3e30.elem_inv.n100` | 148.8 us | 4.1 us | 146.8 us | 144.0 us | 3.6 us | 1.014x | ok `a8167c01d1cfc5dd` |
| `fq.q3e30.mul_school.d32` | 149.0 us | 3.9 us | 150.0 us | 145.7 us | 4.1 us | 0.993x | ok `ed0ca8eb7d325de3` |
| `fq.q3e30.mul_karatsuba.d128` | 808.2 us | 111.7 us | 812.9 us | 617.8 us | 118.7 us | 0.994x | ok `2464b901bd242c7d` |
| `fq.q3e30.divmod.d64_32` | 163.8 us | 4.7 us | 163.4 us | 159.1 us | 4.8 us | 1.002x | ok `a2b35f414a139741` |
| `fq.q3e30.factor.d5` | 1.088 ms | 31.5 us | 794.3 us | 771.3 us | 23.3 us | 1.369x | ok `417a5b753c7a2a07` |
| `fq.q2e8.elem_muladd.n50000` | 145.5 us | 3.7 us | 148.1 us | 143.3 us | 4.4 us | 0.982x | ok `c0ffe16ee54f128c` |
| `fq.q2e8.elem_inv.n5000` | 5.7 us | 0.1 us | 5.3 us | 5.1 us | 0.2 us | 1.075x | ok `81d71b5687e3e735` |
| `fq.q2e8.mul_school.d128` | 12.6 us | 0.4 us | 12.7 us | 12.3 us | 0.3 us | 0.992x | ok `c056d9d992271db9` |
| `fq.q2e8.mul_karatsuba.d512` | 98.6 us | 8.8 us | 98.8 us | 93.9 us | 8.2 us | 0.998x | ok `de1089fdce26d02c` |
| `fq.q2e8.is_irreducible.d16` | 38.6 us | 1.2 us | 34.1 us | 33.3 us | 1.0 us | 1.132x | ok `9478d590a29a9cbf` |
| `fq.q2e8.factor.d28` | 126.3 us | 3.9 us | 101.1 us | 98.7 us | 3.1 us | 1.249x | ok `d2fc95c10ececedd` |
| `fq.q7e4.elem_muladd.n50000` | 313.1 us | 7.1 us | 314.6 us | 308.8 us | 7.4 us | 0.995x | ok `a6cf18a43d40c5c0` |
| `fq.q7e4.elem_inv.n5000` | 21.8 us | 0.6 us | 21.7 us | 21.3 us | 0.6 us | 1.005x | ok `8664ac6d09409f94` |
| `fq.q7e4.mul_school.d128` | 75.8 us | 2.3 us | 75.9 us | 63.0 us | 2.4 us | 0.999x | ok `71d186560b1d8153` |
| `fq.q7e4.mul_karatsuba.d512` | 356.1 us | 52.5 us | 358.4 us | 291.2 us | 52.1 us | 0.994x | ok `6a2e9b751ab48e99` |
| `fq.q7e4.gcd.d200` | 236.0 us | 11.1 us | 244.3 us | 234.6 us | 11.0 us | 0.966x | ok `8cf19ac90e512feb` |
| `fq.q7e4.factor.d20` | 129.0 us | 4.8 us | 107.0 us | 102.1 us | 4.0 us | 1.206x | ok `ce23318b1b5fd48e` |
| `fq.m61e2.elem_muladd.n100000` | 8.898 ms | 208.1 us | 9.050 ms | 8.881 ms | 176.9 us | 0.983x | ok `1814347c960518d8` |
| `fq.m61e2.elem_inv.n1000` | 392.2 us | 9.8 us | 393.2 us | 382.2 us | 10.4 us | 0.997x | ok `45326d8095032432` |
| `fq.m61e2.mul_school.d128` | 123.2 us | 5.5 us | 121.4 us | 116.8 us | 5.8 us | 1.015x | ok `2cb38bd639886e3c` |
| `fq.m61e2.mul_karatsuba.d512` | 1.270 ms | 219.1 us | 1.269 ms | 923.5 us | 187.0 us | 1.001x | ok `f138ad86c0a7a838` |
| `fq.m61e2.mul_fft.d1024` | 13.114 ms | 481.5 us | 13.189 ms | 12.253 ms | 667.8 us | 0.994x | ok `a45642d67f5a9912` |
| `fq.m61e2.mul_fft.d4096` | 36.353 ms | 1.713 ms | 35.953 ms | 34.965 ms | 974.1 us | 1.011x | ok `51844e8f95a9c0ab` |
| `fq.m61e2.mul_auto.d2048` | 2.773 ms | 157.5 us | 2.733 ms | 2.556 ms | 182.1 us | 1.015x | ok `76e66ad22fb3fa2e` |
| `fq.m61e2.divmod.d500_250` | 484.8 us | 10.1 us | 485.8 us | 449.7 us | 15.1 us | 0.998x | ok `53509a111940ee2a` |
| `fq.m61e2.gcd.d150` | 1.429 ms | 41.8 us | 1.422 ms | 1.353 ms | 55.2 us | 1.005x | ok `bd8c3c98cc56df84` |
| `fq.m61e2.factor.d7` | 2.652 ms | 85.9 us | 1.671 ms | 1.612 ms | 40.5 us | 1.587x | ok `d61430d11ee187c3` |
| `fq.build.q3e30` | 74.5 us | 2.5 us | 73.9 us | 71.3 us | 2.5 us | 1.008x | ok `4973a3e567e2fc74` |
| `fq.build.q7e20` | 85.1 us | 3.1 us | 79.0 us | 75.9 us | 2.8 us | 1.077x | ok `9c377cd554aa108e` |
| `fast.ntt.dft.k10` | 1.291 ms | 33.3 us | 1.297 ms | 1.254 ms | 39.7 us | 0.996x | ok `b61f454e63ae6d8d` |
| `fast.ntt.dft.k11` | 1.309 ms | 49.1 us | 1.310 ms | 1.266 ms | 32.6 us | 0.999x | ok `311d4fed0f42034c` |
| `fast.ntt.dft.k12` | 1.370 ms | 55.8 us | 1.380 ms | 1.287 ms | 62.6 us | 0.993x | ok `70691e178cfc0c9d` |
| `fast.ntt.idft.k12` | 1.373 ms | 53.3 us | 1.380 ms | 1.298 ms | 55.9 us | 0.995x | ok `e0677b59c4e33615` |
| `fast.ntt.toeplitz_lower_inverse.n1024` | 47.2 us | 3.7 us | 45.6 us | 42.2 us | 3.4 us | 1.035x | ok `7749eb8ff8cac3d0` |
| `fast.ntt.toeplitz_lower_inverse.n8192` | 1.015 ms | 235.1 us | 987.9 us | 704.5 us | 254.3 us | 1.028x | ok `0d31554b19d8b996` |
| `fast.ntt.toeplitz_lower_vec.n4096` | 196.8 us | 54.5 us | 196.4 us | 127.0 us | 55.3 us | 1.002x | ok `86e36ad2a1eacb05` |
| `fast.ntt.toeplitz_divmod.d2000_1000` | 2.676 ms | 56.7 us | 2.615 ms | 2.559 ms | 58.7 us | 1.023x | ok `b138cdcceebcc32e` |
| `fast.p7.toeplitz_lower_inverse.n1024` | 66.7 us | 17.2 us | 61.3 us | 55.8 us | 11.3 us | 1.088x | ok `5df08c92a814155a` |
| `fast.p7.toeplitz_divmod.d2000_1000` | 1.200 ms | 26.8 us | 1.261 ms | 1.236 ms | 29.5 us | 0.952x | ok `433d13716b2f95e8` |
