# Comparativa de benchmarks alcp

Base: **f11-base**. Speedup = mediana(base) / mediana(variante); > 1 significa más rápido.
IQR = rango intercuartílico de las muestras. Las medias geométricas excluyen escenarios con error.

- **f11-base**: modo interleave, 2026-11-14T22:25:58+01:00 (nota:  [Muestras reducidas para el repositorio: en 71 escenarios con más de 257 muestras, samples_s contiene estadísticos de orden equiespaciados y simétricos (mediana, mínimo y máximo exactos; samples_total da el número original; el orden cronológico se pierde).])  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3`  
  include `~\AppData\Local\Temp\claude\204af1c0d38157dc\44930302-82d7-47a1-a388-fe0080ffbc10\scratchpad\base11\include` @ ?, sha256 afec59ee07c4  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: no (batería)
- **f11-fpn**: modo interleave, 2026-11-14T22:25:58+01:00 (nota:  [Muestras reducidas para el repositorio: en 73 escenarios con más de 257 muestras, samples_s contiene estadísticos de orden equiespaciados y simétricos (mediana, mínimo y máximo exactos; samples_total da el número original; el orden cronológico se pierde).])  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-175-g2a1aea5 (con cambios sin commit), sha256 63cabacf04fe  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: no (batería)

Checksums: todos los escenarios coinciden con la base.

## Media geométrica del speedup

| ámbito | f11-fpn |
|---|---|
| **global** | 1.115x (n=128) |
| grupo `fast` | 1.003x (n=10) |
| grupo `fp.m127` | 1.006x (n=14) |
| grupo `fp.m61` | 0.999x (n=14) |
| grupo `fp.ntt` | 1.006x (n=16) |
| grupo `fp.p101` | 1.006x (n=14) |
| grupo `fp.p256` | 2.385x (n=16) |
| grupo `fp.p7` | 0.989x (n=14) |
| grupo `fq.build` | 1.005x (n=2) |
| grupo `fq.m61e2` | 0.995x (n=10) |
| grupo `fq.q2e8` | 0.996x (n=6) |
| grupo `fq.q3e30` | 1.005x (n=6) |
| grupo `fq.q7e4` | 0.993x (n=6) |
| operación `build` | 1.005x (n=2) |
| operación `dft` | 1.024x (n=3) |
| operación `divmod` | 1.063x (n=8) |
| operación `elem_inv` | 1.006x (n=10) |
| operación `elem_muladd` | 1.196x (n=10) |
| operación `elem_pow` | 1.055x (n=6) |
| operación `factor` | 1.113x (n=10) |
| operación `gcd` | 1.150x (n=8) |
| operación `gcd_ext` | 1.268x (n=6) |
| operación `idft` | 1.002x (n=1) |
| operación `is_irreducible` | 1.189x (n=7) |
| operación `mul_auto` | 1.023x (n=7) |
| operación `mul_fft` | 1.208x (n=6) |
| operación `mul_karatsuba` | 1.130x (n=16) |
| operación `mul_school` | 1.143x (n=16) |
| operación `pow_mod` | 1.188x (n=6) |
| operación `toeplitz_divmod` | 1.006x (n=2) |
| operación `toeplitz_lower_inverse` | 0.985x (n=3) |
| operación `toeplitz_lower_vec` | 0.989x (n=1) |

## Detalle por escenario

| escenario | base mediana | base IQR | f11-fpn mediana | f11-fpn mín | f11-fpn IQR | speedup | checksum |
|---|---:|---:|---:|---:|---:|---:|---|
| `fp.p7.elem_muladd.n400000` | 4.108 ms | 303.1 us | 4.112 ms | 4.062 ms | 365.4 us | 0.999x | ok `cf4797a827e7f9ec` |
| `fp.p7.elem_inv.n100000` | 815.6 us | 38.8 us | 814.2 us | 806.7 us | 65.7 us | 1.002x | ok `7beb5a3238b919cb` |
| `fp.p7.elem_pow.n100000` | 2.275 ms | 248.1 us | 2.266 ms | 2.239 ms | 370.7 us | 1.004x | ok `a7f8c429d0d81b73` |
| `fp.p7.mul_school.d64` | 52.6 us | 2.1 us | 53.0 us | 52.2 us | 2.1 us | 0.992x | ok `559357b5bc3c57c2` |
| `fp.p7.mul_school.d512` | 126.7 us | 2.1 us | 126.6 us | 126.1 us | 1.5 us | 1.001x | ok `5936b7480b151eb3` |
| `fp.p7.mul_karatsuba.d512` | 194.8 us | 64.5 us | 195.9 us | 174.6 us | 63.8 us | 0.994x | ok `d72c59b658ac0379` |
| `fp.p7.mul_karatsuba.d4096` | 2.539 ms | 305.1 us | 2.648 ms | 2.063 ms | 393.9 us | 0.959x | ok `00f3dde93cbd25a4` |
| `fp.p7.mul_auto.d2048` | 145.5 us | 29.4 us | 145.8 us | 120.9 us | 30.2 us | 0.998x | ok `2b256c747e0070c7` |
| `fp.p7.divmod.d2000_1000` | 221.4 us | 58.6 us | 250.5 us | 204.8 us | 129.9 us | 0.884x | ok `958d383cda71b699` |
| `fp.p7.gcd.d500` | 141.2 us | 11.0 us | 138.9 us | 134.9 us | 8.1 us | 1.017x | ok `cdf18334cf9b13d7` |
| `fp.p7.gcd_ext.d400` | 437.0 us | 107.0 us | 448.5 us | 327.8 us | 89.6 us | 0.974x | ok `984ac156886a3f82` |
| `fp.p7.pow_mod.d128_k48` | 723.9 us | 87.8 us | 711.3 us | 624.9 us | 89.8 us | 1.018x | ok `e3cedb8421cd962f` |
| `fp.p7.is_irreducible.d64` | 470.4 us | 78.5 us | 464.3 us | 380.9 us | 67.3 us | 1.013x | ok `9cb1bec87bc433d0` |
| `fp.p7.factor.d62` | 249.1 us | 49.4 us | 249.9 us | 228.1 us | 46.7 us | 0.997x | ok `3425aecb393956ba` |
| `fp.p101.elem_muladd.n400000` | 4.096 ms | 432.0 us | 4.147 ms | 4.062 ms | 576.6 us | 0.988x | ok `e51aa870ce6269eb` |
| `fp.p101.elem_inv.n100000` | 1.619 ms | 120.2 us | 1.612 ms | 1.602 ms | 86.2 us | 1.004x | ok `69d137d626075364` |
| `fp.p101.elem_pow.n100000` | 5.169 ms | 900.5 us | 4.911 ms | 4.686 ms | 1.129 ms | 1.053x | ok `09fec44561c97afa` |
| `fp.p101.mul_school.d64` | 56.7 us | 0.4 us | 57.0 us | 56.6 us | 0.5 us | 0.995x | ok `5a0fa852855ea8b0` |
| `fp.p101.mul_school.d512` | 147.9 us | 5.9 us | 147.9 us | 147.4 us | 2.7 us | 1.000x | ok `8289633c899317a1` |
| `fp.p101.mul_karatsuba.d512` | 193.5 us | 47.3 us | 186.7 us | 174.3 us | 43.3 us | 1.036x | ok `fea453dad54c0188` |
| `fp.p101.mul_karatsuba.d4096` | 2.616 ms | 453.6 us | 2.550 ms | 2.168 ms | 296.9 us | 1.026x | ok `82f83f0b7fe7713b` |
| `fp.p101.mul_auto.d2048` | 209.2 us | 13.9 us | 208.7 us | 179.0 us | 16.9 us | 1.002x | ok `3631fff5520b84d9` |
| `fp.p101.divmod.d2000_1000` | 336.9 us | 79.6 us | 336.4 us | 294.7 us | 81.5 us | 1.001x | ok `ce32beed1dda91cd` |
| `fp.p101.gcd.d500` | 155.6 us | 8.7 us | 156.8 us | 151.6 us | 9.3 us | 0.992x | ok `5cad0c7c5f168edb` |
| `fp.p101.gcd_ext.d400` | 509.4 us | 114.0 us | 515.3 us | 413.1 us | 86.9 us | 0.989x | ok `4fe0534b04a103a1` |
| `fp.p101.pow_mod.d128_k20` | 789.1 us | 151.5 us | 775.7 us | 695.3 us | 129.9 us | 1.017x | ok `bc5334d07b025488` |
| `fp.p101.is_irreducible.d48` | 268.5 us | 21.6 us | 271.0 us | 264.2 us | 26.1 us | 0.991x | ok `5146dc1467eee05b` |
| `fp.p101.factor.d100` | 925.4 us | 125.2 us | 926.2 us | 826.3 us | 119.4 us | 0.999x | ok `48a7604aa4ae63ee` |
| `fp.ntt.elem_muladd.n400000` | 6.172 ms | 691.1 us | 6.051 ms | 5.886 ms | 518.8 us | 1.020x | ok `682b833fe4edd17b` |
| `fp.ntt.elem_inv.n100000` | 7.760 ms | 891.2 us | 7.525 ms | 7.156 ms | 525.3 us | 1.031x | ok `d275b741e6b3050e` |
| `fp.ntt.elem_pow.n50000` | 17.226 ms | 678.1 us | 17.151 ms | 16.531 ms | 355.5 us | 1.004x | ok `c27b88ab2935c700` |
| `fp.ntt.mul_school.d64` | 126.3 us | 3.9 us | 126.1 us | 125.3 us | 4.0 us | 1.002x | ok `67c7e1645a9cc6ae` |
| `fp.ntt.mul_school.d512` | 344.6 us | 11.0 us | 344.6 us | 343.4 us | 11.3 us | 1.000x | ok `e296393a6a637046` |
| `fp.ntt.mul_karatsuba.d512` | 256.5 us | 46.1 us | 254.1 us | 241.1 us | 36.7 us | 1.009x | ok `964e15063fb16df4` |
| `fp.ntt.mul_karatsuba.d4096` | 2.921 ms | 319.5 us | 2.888 ms | 2.531 ms | 236.2 us | 1.011x | ok `d656b678f0c2ca16` |
| `fp.ntt.mul_fft.d4096` | 606.9 us | 83.8 us | 616.6 us | 466.0 us | 86.4 us | 0.984x | ok `f4c81b85220fb683` |
| `fp.ntt.mul_fft.d32768` | 3.009 ms | 322.0 us | 3.024 ms | 2.625 ms | 402.2 us | 0.995x | ok `8228e76950faded3` |
| `fp.ntt.mul_auto.d2048` | 509.8 us | 80.8 us | 508.1 us | 348.1 us | 82.3 us | 1.003x | ok `02e67c888996018d` |
| `fp.ntt.divmod.d2000_1000` | 475.0 us | 40.9 us | 473.3 us | 435.6 us | 50.2 us | 1.004x | ok `7adfbb2614325099` |
| `fp.ntt.gcd.d500` | 185.2 us | 7.6 us | 184.7 us | 180.0 us | 6.9 us | 1.003x | ok `678962135e7a2447` |
| `fp.ntt.gcd_ext.d400` | 656.9 us | 129.2 us | 636.5 us | 496.6 us | 115.8 us | 1.032x | ok `f9dc4e400a7954ee` |
| `fp.ntt.pow_mod.d128_k5` | 2.682 ms | 339.3 us | 2.699 ms | 2.596 ms | 507.7 us | 0.994x | ok `0eb2514aceb37261` |
| `fp.ntt.is_irreducible.d32` | 244.1 us | 12.1 us | 240.9 us | 236.7 us | 11.5 us | 1.013x | ok `1f2827a0d8aeb65e` |
| `fp.ntt.factor.d40` | 896.8 us | 165.1 us | 901.4 us | 839.2 us | 115.1 us | 0.995x | ok `297c76c423fe55aa` |
| `fp.m61.elem_muladd.n400000` | 5.367 ms | 481.0 us | 5.282 ms | 5.189 ms | 480.1 us | 1.016x | ok `b8e325f73ad90582` |
| `fp.m61.elem_inv.n100000` | 21.313 ms | 1.038 ms | 21.551 ms | 20.608 ms | 464.7 us | 0.989x | ok `41e7fe38de6fdcc1` |
| `fp.m61.elem_pow.n20000` | 15.525 ms | 533.0 us | 15.620 ms | 14.796 ms | 590.3 us | 0.994x | ok `a3680ece7fc07932` |
| `fp.m61.mul_school.d64` | 186.4 us | 8.2 us | 188.6 us | 185.5 us | 7.4 us | 0.988x | ok `bed6e9e86907de79` |
| `fp.m61.mul_school.d512` | 484.5 us | 12.4 us | 486.2 us | 481.7 us | 20.0 us | 0.997x | ok `43c3884710f7d468` |
| `fp.m61.mul_karatsuba.d512` | 327.6 us | 48.6 us | 336.8 us | 311.8 us | 67.7 us | 0.973x | ok `a2dcbeaa6574fcb8` |
| `fp.m61.mul_karatsuba.d4096` | 3.326 ms | 769.7 us | 3.298 ms | 2.910 ms | 247.0 us | 1.008x | ok `37d5deaa1cfeb600` |
| `fp.m61.mul_auto.d2048` | 1.687 ms | 296.4 us | 1.667 ms | 1.578 ms | 208.7 us | 1.012x | ok `73174ffa4e90d6fa` |
| `fp.m61.divmod.d2000_1000` | 2.000 ms | 252.3 us | 1.999 ms | 1.983 ms | 251.5 us | 1.001x | ok `a8710fc5aaa24d09` |
| `fp.m61.gcd.d500` | 829.3 us | 52.8 us | 827.7 us | 813.3 us | 23.9 us | 1.002x | ok `fda394dde025c1a2` |
| `fp.m61.gcd_ext.d400` | 1.754 ms | 186.0 us | 1.778 ms | 1.684 ms | 186.0 us | 0.987x | ok `be3d81e8acc44b48` |
| `fp.m61.pow_mod.d64_k2` | 2.408 ms | 467.8 us | 2.415 ms | 2.324 ms | 397.1 us | 0.997x | ok `394fb320787700fe` |
| `fp.m61.is_irreducible.d24` | 293.5 us | 18.8 us | 292.1 us | 285.9 us | 18.3 us | 1.005x | ok `9047cf1d3fc29abf` |
| `fp.m61.factor.d26` | 767.4 us | 108.7 us | 755.3 us | 708.7 us | 88.2 us | 1.016x | ok `931b8d0b8b91b0b4` |
| `fp.m127.elem_muladd.n200000` | 7.643 ms | 835.1 us | 7.637 ms | 7.225 ms | 807.6 us | 1.001x | ok `16fab7b139aa9aab` |
| `fp.m127.elem_inv.n50000` | 78.125 ms | 2.688 ms | 76.879 ms | 71.543 ms | 3.021 ms | 1.016x | ok `c7d67d6018036bf1` |
| `fp.m127.elem_pow.n10000` | 46.418 ms | 1.394 ms | 46.345 ms | 44.165 ms | 674.3 us | 1.002x | ok `308896e55b40c815` |
| `fp.m127.mul_school.d64` | 682.6 us | 28.1 us | 681.5 us | 672.9 us | 41.7 us | 1.002x | ok `a9664408b0fb88e7` |
| `fp.m127.mul_school.d512` | 1.934 ms | 315.8 us | 1.918 ms | 1.865 ms | 207.1 us | 1.008x | ok `98eca357802203c0` |
| `fp.m127.mul_karatsuba.d512` | 1.035 ms | 120.2 us | 1.036 ms | 938.2 us | 163.1 us | 1.000x | ok `f773c153fde34172` |
| `fp.m127.mul_karatsuba.d2048` | 3.262 ms | 468.3 us | 3.165 ms | 2.859 ms | 227.7 us | 1.031x | ok `695e0d0f13c14e87` |
| `fp.m127.mul_auto.d2048` | 3.440 ms | 496.3 us | 3.510 ms | 3.293 ms | 927.2 us | 0.980x | ok `1bc667b834b9e559` |
| `fp.m127.divmod.d2000_1000` | 8.293 ms | 1.384 ms | 7.999 ms | 7.185 ms | 1.294 ms | 1.037x | ok `a8babdcd119eb404` |
| `fp.m127.gcd.d400` | 4.035 ms | 784.3 us | 3.980 ms | 3.853 ms | 794.2 us | 1.014x | ok `1b15fac38c54accc` |
| `fp.m127.gcd_ext.d300` | 7.983 ms | 1.258 ms | 7.922 ms | 6.844 ms | 1.387 ms | 1.008x | ok `45a1b9001453c6ef` |
| `fp.m127.pow_mod.d64_k1` | 7.918 ms | 1.326 ms | 8.244 ms | 7.088 ms | 1.285 ms | 0.960x | ok `9e9e535b3c4e4e7d` |
| `fp.m127.is_irreducible.d16` | 804.2 us | 66.7 us | 795.5 us | 770.1 us | 58.0 us | 1.011x | ok `2cfb69ee2746aa9d` |
| `fp.m127.factor.d19` | 3.229 ms | 529.2 us | 3.184 ms | 3.060 ms | 495.1 us | 1.014x | ok `7b0defab2417737c` |
| `fp.p256.elem_muladd.n200000` | 84.191 ms | 3.488 ms | 14.656 ms | 13.562 ms | 754.2 us | 5.745x | ok `cc3cab838e9b19f1` |
| `fp.p256.elem_inv.n50000` | 171.530 ms | 9.968 ms | 169.938 ms | 163.549 ms | 4.159 ms | 1.009x | ok `89f920a8eba0c743` |
| `fp.p256.elem_pow.n2000` | 48.869 ms | 3.055 ms | 37.490 ms | 36.150 ms | 861.9 us | 1.304x | ok `40472b256a3c877d` |
| `fp.p256.mul_school.d64` | 6.202 ms | 966.4 us | 2.003 ms | 1.969 ms | 227.5 us | 3.096x | ok `f5d3d87e3ed0977e` |
| `fp.p256.mul_school.d512` | 16.583 ms | 758.2 us | 6.190 ms | 5.794 ms | 787.6 us | 2.679x | ok `6fd19bd7b3ceab69` |
| `fp.p256.mul_karatsuba.d512` | 4.476 ms | 890.0 us | 2.640 ms | 2.433 ms | 221.5 us | 1.695x | ok `4b2f43bf0f878408` |
| `fp.p256.mul_karatsuba.d2048` | 23.261 ms | 1.607 ms | 5.930 ms | 5.319 ms | 338.7 us | 3.923x | ok `b4b89a80c2a3aaa9` |
| `fp.p256.mul_fft.d4096` | 39.006 ms | 2.607 ms | 24.168 ms | 22.690 ms | 1.226 ms | 1.614x | ok `60ed510564513dfb` |
| `fp.p256.mul_fft.d8192` | 83.632 ms | 2.769 ms | 42.399 ms | 39.767 ms | 2.856 ms | 1.973x | ok `47812935df4de5fe` |
| `fp.p256.mul_auto.d2048` | 9.336 ms | 1.400 ms | 7.976 ms | 7.186 ms | 1.468 ms | 1.171x | ok `3d89402081500506` |
| `fp.p256.divmod.d1000_500` | 10.375 ms | 1.446 ms | 5.588 ms | 5.330 ms | 1.209 ms | 1.857x | ok `0bebce51d98eb3f4` |
| `fp.p256.gcd.d300` | 17.681 ms | 1.030 ms | 5.797 ms | 5.417 ms | 1.069 ms | 3.050x | ok `f69e4050cb1a5861` |
| `fp.p256.gcd_ext.d200` | 31.814 ms | 830.7 us | 7.550 ms | 6.783 ms | 1.149 ms | 4.214x | ok `1a9df499c28b9f49` |
| `fp.p256.pow_mod.d64_k1` | 114.924 ms | 3.005 ms | 40.312 ms | 38.792 ms | 1.174 ms | 2.851x | ok `dbe2b595567fbb9c` |
| `fp.p256.is_irreducible.d12` | 6.703 ms | 1.452 ms | 2.040 ms | 2.008 ms | 340.0 us | 3.286x | ok `7b839a40c98b0ef0` |
| `fp.p256.factor.d12` | 13.358 ms | 884.1 us | 4.246 ms | 4.013 ms | 915.1 us | 3.146x | ok `c33e3512ed388a7e` |
| `fq.q3e30.elem_muladd.n4000` | 4.132 ms | 815.4 us | 4.119 ms | 3.949 ms | 940.8 us | 1.003x | ok `16edfcc06a08028a` |
| `fq.q3e30.elem_inv.n100` | 365.0 us | 34.4 us | 359.7 us | 348.9 us | 31.8 us | 1.015x | ok `a8167c01d1cfc5dd` |
| `fq.q3e30.mul_school.d32` | 355.6 us | 21.6 us | 355.1 us | 352.2 us | 13.4 us | 1.001x | ok `ed0ca8eb7d325de3` |
| `fq.q3e30.mul_karatsuba.d128` | 2.236 ms | 319.8 us | 2.229 ms | 1.884 ms | 205.0 us | 1.003x | ok `2464b901bd242c7d` |
| `fq.q3e30.divmod.d64_32` | 390.5 us | 20.9 us | 389.6 us | 383.8 us | 17.4 us | 1.002x | ok `a2b35f414a139741` |
| `fq.q3e30.factor.d5` | 1.393 ms | 139.1 us | 1.389 ms | 1.356 ms | 118.9 us | 1.003x | ok `417a5b753c7a2a07` |
| `fq.q2e8.elem_muladd.n50000` | 353.6 us | 10.1 us | 351.9 us | 346.6 us | 8.8 us | 1.005x | ok `c0ffe16ee54f128c` |
| `fq.q2e8.elem_inv.n5000` | 12.8 us | 1.0 us | 12.7 us | 12.5 us | 1.0 us | 1.008x | ok `81d71b5687e3e735` |
| `fq.q2e8.mul_school.d128` | 30.4 us | 1.0 us | 30.3 us | 29.6 us | 0.8 us | 1.003x | ok `c056d9d992271db9` |
| `fq.q2e8.mul_karatsuba.d512` | 232.6 us | 18.7 us | 234.3 us | 227.8 us | 22.6 us | 0.993x | ok `de1089fdce26d02c` |
| `fq.q2e8.is_irreducible.d16` | 47.9 us | 4.0 us | 48.4 us | 47.0 us | 4.3 us | 0.990x | ok `9478d590a29a9cbf` |
| `fq.q2e8.factor.d28` | 208.5 us | 22.0 us | 213.7 us | 204.7 us | 22.0 us | 0.976x | ok `d2fc95c10ececedd` |
| `fq.q7e4.elem_muladd.n50000` | 756.5 us | 31.2 us | 757.8 us | 746.9 us | 28.5 us | 0.998x | ok `a6cf18a43d40c5c0` |
| `fq.q7e4.elem_inv.n5000` | 51.9 us | 0.8 us | 51.9 us | 51.5 us | 1.4 us | 1.000x | ok `8664ac6d09409f94` |
| `fq.q7e4.mul_school.d128` | 191.7 us | 24.8 us | 190.0 us | 151.3 us | 22.4 us | 1.009x | ok `71d186560b1d8153` |
| `fq.q7e4.mul_karatsuba.d512` | 1.024 ms | 138.3 us | 1.015 ms | 768.4 us | 124.2 us | 1.009x | ok `6a2e9b751ab48e99` |
| `fq.q7e4.gcd.d200` | 588.5 us | 43.2 us | 586.9 us | 552.2 us | 43.3 us | 1.003x | ok `8cf19ac90e512feb` |
| `fq.q7e4.factor.d20` | 188.5 us | 74.0 us | 200.4 us | 166.1 us | 70.4 us | 0.941x | ok `ce23318b1b5fd48e` |
| `fq.m61e2.elem_muladd.n100000` | 23.652 ms | 1.384 ms | 23.389 ms | 22.224 ms | 980.2 us | 1.011x | ok `1814347c960518d8` |
| `fq.m61e2.elem_inv.n1000` | 934.9 us | 60.5 us | 943.6 us | 922.2 us | 55.4 us | 0.991x | ok `45326d8095032432` |
| `fq.m61e2.mul_school.d128` | 296.3 us | 15.6 us | 288.0 us | 281.2 us | 14.9 us | 1.029x | ok `2cb38bd639886e3c` |
| `fq.m61e2.mul_karatsuba.d512` | 3.100 ms | 365.2 us | 3.054 ms | 2.649 ms | 288.9 us | 1.015x | ok `f138ad86c0a7a838` |
| `fq.m61e2.mul_fft.d1024` | 37.995 ms | 1.228 ms | 38.360 ms | 36.742 ms | 1.375 ms | 0.990x | ok `a45642d67f5a9912` |
| `fq.m61e2.mul_fft.d4096` | 85.416 ms | 2.430 ms | 84.811 ms | 81.137 ms | 2.750 ms | 1.007x | ok `51844e8f95a9c0ab` |
| `fq.m61e2.mul_auto.d2048` | 6.762 ms | 1.194 ms | 6.733 ms | 6.123 ms | 1.422 ms | 1.004x | ok `76e66ad22fb3fa2e` |
| `fq.m61e2.divmod.d500_250` | 1.121 ms | 108.8 us | 1.180 ms | 1.146 ms | 133.3 us | 0.950x | ok `53509a111940ee2a` |
| `fq.m61e2.gcd.d150` | 2.202 ms | 337.7 us | 2.265 ms | 2.219 ms | 369.1 us | 0.972x | ok `bd8c3c98cc56df84` |
| `fq.m61e2.factor.d7` | 1.919 ms | 321.7 us | 1.950 ms | 1.861 ms | 343.3 us | 0.984x | ok `d61430d11ee187c3` |
| `fq.build.q3e30` | 187.4 us | 39.6 us | 185.3 us | 175.7 us | 36.0 us | 1.011x | ok `4973a3e567e2fc74` |
| `fq.build.q7e20` | 193.9 us | 30.3 us | 194.3 us | 184.0 us | 31.9 us | 0.998x | ok `9c377cd554aa108e` |
| `fast.ntt.dft.k10` | 3.345 ms | 651.9 us | 3.333 ms | 3.046 ms | 687.1 us | 1.003x | ok `b61f454e63ae6d8d` |
| `fast.ntt.dft.k11` | 3.302 ms | 914.7 us | 3.234 ms | 3.036 ms | 697.1 us | 1.021x | ok `311d4fed0f42034c` |
| `fast.ntt.dft.k12` | 3.627 ms | 755.3 us | 3.460 ms | 3.201 ms | 750.4 us | 1.048x | ok `70691e178cfc0c9d` |
| `fast.ntt.idft.k12` | 3.577 ms | 1.084 ms | 3.568 ms | 3.225 ms | 1.093 ms | 1.002x | ok `e0677b59c4e33615` |
| `fast.ntt.toeplitz_lower_inverse.n1024` | 115.1 us | 35.9 us | 115.4 us | 103.0 us | 36.1 us | 0.997x | ok `7749eb8ff8cac3d0` |
| `fast.ntt.toeplitz_lower_inverse.n8192` | 3.272 ms | 374.8 us | 3.273 ms | 2.645 ms | 312.0 us | 1.000x | ok `0d31554b19d8b996` |
| `fast.ntt.toeplitz_lower_vec.n4096` | 657.4 us | 94.7 us | 664.6 us | 432.0 us | 104.2 us | 0.989x | ok `86e36ad2a1eacb05` |
| `fast.ntt.toeplitz_divmod.d2000_1000` | 6.415 ms | 621.6 us | 6.474 ms | 6.094 ms | 688.6 us | 0.991x | ok `b138cdcceebcc32e` |
| `fast.p7.toeplitz_lower_inverse.n1024` | 180.2 us | 64.4 us | 188.1 us | 136.2 us | 77.6 us | 0.958x | ok `5df08c92a814155a` |
| `fast.p7.toeplitz_divmod.d2000_1000` | 2.926 ms | 456.9 us | 2.867 ms | 2.750 ms | 475.6 us | 1.021x | ok `433d13716b2f95e8` |
