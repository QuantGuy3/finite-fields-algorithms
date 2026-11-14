# Comparativa de benchmarks alcp

Base: **f9-final**. Speedup = mediana(base) / mediana(variante); > 1 significa más rápido.
IQR = rango intercuartílico de las muestras. Las medias geométricas excluyen escenarios con error.

- **f9-final**: modo interleave, 2026-11-12T23:37:07+01:00 (nota: fase 10: develop (3f26c63, codigo de 0175514) frente a feature/mulmod-fusionado (d4ed662), 5 rondas intercaladas por escenario, 5 repeticiones y 0,25 s como minimo por ronda)  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3 -fno-ident`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-153-g35eb012 (con cambios sin commit), sha256 58711be750f7  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí
- **f10**: modo interleave, 2026-11-12T23:37:07+01:00 (nota: fase 10: develop (3f26c63, codigo de 0175514) frente a feature/mulmod-fusionado (d4ed662), 5 rondas intercaladas por escenario, 5 repeticiones y 0,25 s como minimo por ronda)  
  CPU AMD Ryzen 7 7730U with Radeon Graphics (8 núcleos / 16 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 15.2.0, GMP 6.3.0, flags `-O3 -fno-ident`  
  include `~\Documents\Archivos\Proyectos\finite-fields-algorithms\include` @ v0.1.0-170-gd4ed662 (con cambios sin commit), sha256 2064baf2af80  
  energía: Power Scheme GUID: 381b4222-f694-41f0-9685-ff5bb260df2e  (Balanced); corriente: sí

Checksums: todos los escenarios coinciden con la base.

## Media geométrica del speedup

| ámbito | f10 |
|---|---|
| **global** | 1.017x (n=128) |
| grupo `fast` | 0.906x (n=10) |
| grupo `fp.m127` | 0.879x (n=14) |
| grupo `fp.m61` | 1.017x (n=14) |
| grupo `fp.ntt` | 0.931x (n=16) |
| grupo `fp.p101` | 0.962x (n=14) |
| grupo `fp.p256` | 1.003x (n=16) |
| grupo `fp.p7` | 1.217x (n=14) |
| grupo `fq.build` | 1.013x (n=2) |
| grupo `fq.m61e2` | 1.532x (n=10) |
| grupo `fq.q2e8` | 0.750x (n=6) |
| grupo `fq.q3e30` | 1.082x (n=6) |
| grupo `fq.q7e4` | 1.090x (n=6) |
| operación `build` | 1.013x (n=2) |
| operación `dft` | 0.982x (n=3) |
| operación `divmod` | 1.386x (n=8) |
| operación `elem_inv` | 0.998x (n=10) |
| operación `elem_muladd` | 1.163x (n=10) |
| operación `elem_pow` | 1.004x (n=6) |
| operación `factor` | 1.300x (n=10) |
| operación `gcd` | 0.889x (n=8) |
| operación `gcd_ext` | 1.007x (n=6) |
| operación `idft` | 0.273x (n=1) |
| operación `is_irreducible` | 1.429x (n=7) |
| operación `mul_auto` | 1.001x (n=7) |
| operación `mul_fft` | 1.171x (n=6) |
| operación `mul_karatsuba` | 0.804x (n=16) |
| operación `mul_school` | 0.834x (n=16) |
| operación `pow_mod` | 1.030x (n=6) |
| operación `toeplitz_divmod` | 1.102x (n=2) |
| operación `toeplitz_lower_inverse` | 1.057x (n=3) |
| operación `toeplitz_lower_vec` | 1.002x (n=1) |

## Detalle por escenario

| escenario | base mediana | base IQR | f10 mediana | f10 mín | f10 IQR | speedup | checksum |
|---|---:|---:|---:|---:|---:|---:|---|
| `fp.p7.elem_muladd.n400000` | 1.683 ms | 21.0 us | 1.690 ms | 1.673 ms | 33.8 us | 0.996x | ok `cf4797a827e7f9ec` |
| `fp.p7.elem_inv.n100000` | 337.7 us | 759.0 us | 337.9 us | 333.7 us | 39.6 us | 0.999x | ok `7beb5a3238b919cb` |
| `fp.p7.elem_pow.n100000` | 944.2 us | 356.8 us | 948.5 us | 925.1 us | 10.592 ms | 0.995x | ok `a7f8c429d0d81b73` |
| `fp.p7.mul_school.d64` | 21.8 us | 1.7 us | 25.0 us | 21.4 us | 27.1 us | 0.872x | ok `559357b5bc3c57c2` |
| `fp.p7.mul_school.d512` | 53.0 us | 4.5 us | 53.2 us | 52.1 us | 4.9 us | 0.996x | ok `5936b7480b151eb3` |
| `fp.p7.mul_karatsuba.d512` | 79.6 us | 22.4 us | 83.7 us | 72.6 us | 13.5 us | 0.951x | ok `d72c59b658ac0379` |
| `fp.p7.mul_karatsuba.d4096` | 2.814 ms | 14.332 ms | 2.113 ms | 1.491 ms | 14.207 ms | 1.332x | ok `00f3dde93cbd25a4` |
| `fp.p7.mul_auto.d2048` | 51.2 us | 13.5 us | 50.9 us | 49.7 us | 8.9 us | 1.006x | ok `2b256c747e0070c7` |
| `fp.p7.divmod.d2000_1000` | 1.198 ms | 1.748 ms | 86.4 us | 82.1 us | 117.6 us | 13.865x | ok `958d383cda71b699` |
| `fp.p7.gcd.d500` | 57.2 us | 9.1 us | 59.3 us | 56.1 us | 8.3 us | 0.965x | ok `cdf18334cf9b13d7` |
| `fp.p7.gcd_ext.d400` | 165.4 us | 62.2 us | 172.5 us | 124.5 us | 64.6 us | 0.959x | ok `984ac156886a3f82` |
| `fp.p7.pow_mod.d128_k48` | 291.2 us | 61.6 us | 273.9 us | 245.3 us | 35.2 us | 1.063x | ok `e3cedb8421cd962f` |
| `fp.p7.is_irreducible.d64` | 162.5 us | 28.1 us | 164.8 us | 153.5 us | 24.6 us | 0.986x | ok `9cb1bec87bc433d0` |
| `fp.p7.factor.d62` | 103.5 us | 10.1 us | 97.5 us | 92.0 us | 5.7 us | 1.062x | ok `3425aecb393956ba` |
| `fp.p101.elem_muladd.n400000` | 1.692 ms | 710.6 us | 1.710 ms | 1.673 ms | 294.0 us | 0.989x | ok `e51aa870ce6269eb` |
| `fp.p101.elem_inv.n100000` | 666.2 us | 7.2 us | 667.4 us | 663.6 us | 7.4 us | 0.998x | ok `69d137d626075364` |
| `fp.p101.elem_pow.n100000` | 2.028 ms | 28.0 us | 2.029 ms | 2.015 ms | 33.0 us | 1.000x | ok `09fec44561c97afa` |
| `fp.p101.mul_school.d64` | 23.4 us | 0.5 us | 23.5 us | 23.1 us | 0.6 us | 0.996x | ok `5a0fa852855ea8b0` |
| `fp.p101.mul_school.d512` | 62.2 us | 41.8 us | 62.0 us | 60.9 us | 6.7 us | 1.003x | ok `8289633c899317a1` |
| `fp.p101.mul_karatsuba.d512` | 82.2 us | 16.1 us | 78.7 us | 75.3 us | 12.7 us | 1.044x | ok `fea453dad54c0188` |
| `fp.p101.mul_karatsuba.d4096` | 1.159 ms | 12.760 ms | 2.841 ms | 1.856 ms | 13.891 ms | 0.408x | ok `82f83f0b7fe7713b` |
| `fp.p101.mul_auto.d2048` | 85.1 us | 17.3 us | 85.5 us | 73.4 us | 16.7 us | 0.995x | ok `3631fff5520b84d9` |
| `fp.p101.divmod.d2000_1000` | 127.0 us | 17.8 us | 125.1 us | 118.6 us | 12.9 us | 1.015x | ok `ce32beed1dda91cd` |
| `fp.p101.gcd.d500` | 63.7 us | 2.8 us | 65.8 us | 62.6 us | 4.2 us | 0.968x | ok `5cad0c7c5f168edb` |
| `fp.p101.gcd_ext.d400` | 199.6 us | 64.6 us | 189.7 us | 144.3 us | 64.1 us | 1.052x | ok `4fe0534b04a103a1` |
| `fp.p101.pow_mod.d128_k20` | 454.4 us | 616.7 us | 306.8 us | 279.7 us | 49.4 us | 1.481x | ok `bc5334d07b025488` |
| `fp.p101.is_irreducible.d48` | 206.0 us | 206.6 us | 142.4 us | 119.2 us | 67.1 us | 1.447x | ok `5146dc1467eee05b` |
| `fp.p101.factor.d100` | 473.6 us | 469.3 us | 753.3 us | 438.5 us | 5.580 ms | 0.629x | ok `48a7604aa4ae63ee` |
| `fp.ntt.elem_muladd.n400000` | 2.478 ms | 81.8 us | 2.484 ms | 2.451 ms | 92.4 us | 0.998x | ok `682b833fe4edd17b` |
| `fp.ntt.elem_inv.n100000` | 2.960 ms | 64.0 us | 2.942 ms | 2.905 ms | 44.6 us | 1.006x | ok `d275b741e6b3050e` |
| `fp.ntt.elem_pow.n50000` | 6.752 ms | 309.7 us | 6.716 ms | 6.668 ms | 264.0 us | 1.005x | ok `c27b88ab2935c700` |
| `fp.ntt.mul_school.d64` | 52.7 us | 2.1 us | 52.4 us | 51.7 us | 2.6 us | 1.006x | ok `67c7e1645a9cc6ae` |
| `fp.ntt.mul_school.d512` | 142.4 us | 3.5 us | 144.5 us | 141.9 us | 12.0 us | 0.985x | ok `e296393a6a637046` |
| `fp.ntt.mul_karatsuba.d512` | 107.2 us | 30.0 us | 131.5 us | 103.0 us | 1.512 ms | 0.815x | ok `964e15063fb16df4` |
| `fp.ntt.mul_karatsuba.d4096` | 1.434 ms | 12.871 ms | 3.020 ms | 1.028 ms | 12.453 ms | 0.475x | ok `d656b678f0c2ca16` |
| `fp.ntt.mul_fft.d4096` | 228.9 us | 155.9 us | 215.3 us | 150.6 us | 52.1 us | 1.063x | ok `f4c81b85220fb683` |
| `fp.ntt.mul_fft.d32768` | 1.609 ms | 1.063 ms | 1.510 ms | 1.042 ms | 613.6 us | 1.066x | ok `8228e76950faded3` |
| `fp.ntt.mul_auto.d2048` | 153.3 us | 45.9 us | 152.9 us | 118.6 us | 62.9 us | 1.003x | ok `02e67c888996018d` |
| `fp.ntt.divmod.d2000_1000` | 184.6 us | 315.2 us | 186.0 us | 179.4 us | 2.081 ms | 0.992x | ok `7adfbb2614325099` |
| `fp.ntt.gcd.d500` | 75.8 us | 43.3 us | 75.9 us | 72.4 us | 5.4 us | 0.999x | ok `678962135e7a2447` |
| `fp.ntt.gcd_ext.d400` | 258.4 us | 29.9 us | 235.2 us | 196.2 us | 50.9 us | 1.099x | ok `f9dc4e400a7954ee` |
| `fp.ntt.pow_mod.d128_k5` | 1.091 ms | 33.5 us | 1.091 ms | 1.063 ms | 42.1 us | 1.000x | ok `0eb2514aceb37261` |
| `fp.ntt.is_irreducible.d32` | 146.8 us | 15.0 us | 102.0 us | 98.4 us | 35.1 us | 1.439x | ok `1f2827a0d8aeb65e` |
| `fp.ntt.factor.d40` | 513.4 us | 192.2 us | 1.103 ms | 386.9 us | 5.285 ms | 0.465x | ok `297c76c423fe55aa` |
| `fp.m61.elem_muladd.n400000` | 2.826 ms | 1.286 ms | 2.581 ms | 2.160 ms | 843.5 us | 1.095x | ok `b8e325f73ad90582` |
| `fp.m61.elem_inv.n100000` | 8.599 ms | 537.9 us | 8.532 ms | 8.212 ms | 378.6 us | 1.008x | ok `41e7fe38de6fdcc1` |
| `fp.m61.elem_pow.n20000` | 6.063 ms | 289.2 us | 6.177 ms | 5.989 ms | 362.0 us | 0.981x | ok `a3680ece7fc07932` |
| `fp.m61.mul_school.d64` | 79.7 us | 22.8 us | 139.9 us | 88.4 us | 112.0 us | 0.570x | ok `bed6e9e86907de79` |
| `fp.m61.mul_school.d512` | 202.5 us | 10.3 us | 202.3 us | 199.0 us | 5.5 us | 1.001x | ok `43c3884710f7d468` |
| `fp.m61.mul_karatsuba.d512` | 135.8 us | 7.9 us | 141.0 us | 130.7 us | 30.2 us | 0.963x | ok `a2dcbeaa6574fcb8` |
| `fp.m61.mul_karatsuba.d4096` | 15.252 ms | 12.443 ms | 16.490 ms | 1.294 ms | 3.015 ms | 0.925x | ok `37d5deaa1cfeb600` |
| `fp.m61.mul_auto.d2048` | 769.3 us | 409.9 us | 758.3 us | 659.6 us | 609.9 us | 1.015x | ok `73174ffa4e90d6fa` |
| `fp.m61.divmod.d2000_1000` | 841.1 us | 27.5 us | 837.5 us | 816.7 us | 26.8 us | 1.004x | ok `a8710fc5aaa24d09` |
| `fp.m61.gcd.d500` | 344.7 us | 14.5 us | 345.1 us | 336.1 us | 25.8 us | 0.999x | ok `fda394dde025c1a2` |
| `fp.m61.gcd_ext.d400` | 795.4 us | 8.871 ms | 805.9 us | 695.5 us | 915.0 us | 0.987x | ok `be3d81e8acc44b48` |
| `fp.m61.pow_mod.d64_k2` | 965.8 us | 30.5 us | 957.7 us | 949.1 us | 30.3 us | 1.008x | ok `394fb320787700fe` |
| `fp.m61.is_irreducible.d24` | 165.7 us | 5.3 us | 121.6 us | 118.6 us | 7.1 us | 1.363x | ok `9047cf1d3fc29abf` |
| `fp.m61.factor.d26` | 596.1 us | 634.9 us | 355.6 us | 299.6 us | 155.3 us | 1.676x | ok `931b8d0b8b91b0b4` |
| `fp.m127.elem_muladd.n200000` | 3.023 ms | 212.8 us | 3.014 ms | 2.961 ms | 229.2 us | 1.003x | ok `16fab7b139aa9aab` |
| `fp.m127.elem_inv.n50000` | 28.179 ms | 1.507 ms | 28.730 ms | 26.999 ms | 1.615 ms | 0.981x | ok `c7d67d6018036bf1` |
| `fp.m127.elem_pow.n10000` | 18.817 ms | 1.176 ms | 18.451 ms | 17.895 ms | 1.696 ms | 1.020x | ok `308896e55b40c815` |
| `fp.m127.mul_school.d64` | 280.3 us | 17.3 us | 282.0 us | 277.9 us | 8.8 us | 0.994x | ok `a9664408b0fb88e7` |
| `fp.m127.mul_school.d512` | 789.2 us | 116.4 us | 7.324 ms | 770.8 us | 11.233 ms | 0.108x | ok `98eca357802203c0` |
| `fp.m127.mul_karatsuba.d512` | 399.2 us | 44.2 us | 399.4 us | 381.2 us | 65.0 us | 0.999x | ok `f773c153fde34172` |
| `fp.m127.mul_karatsuba.d2048` | 1.728 ms | 2.533 ms | 1.908 ms | 1.131 ms | 13.273 ms | 0.905x | ok `695e0d0f13c14e87` |
| `fp.m127.mul_auto.d2048` | 1.505 ms | 426.5 us | 1.469 ms | 1.380 ms | 129.9 us | 1.025x | ok `1bc667b834b9e559` |
| `fp.m127.divmod.d2000_1000` | 3.264 ms | 39.107 ms | 3.173 ms | 2.965 ms | 7.540 ms | 1.029x | ok `a8babdcd119eb404` |
| `fp.m127.gcd.d400` | 1.626 ms | 82.4 us | 1.633 ms | 1.600 ms | 145.2 us | 0.996x | ok `1b15fac38c54accc` |
| `fp.m127.gcd_ext.d300` | 2.849 ms | 368.8 us | 3.013 ms | 2.855 ms | 419.5 us | 0.945x | ok `45a1b9001453c6ef` |
| `fp.m127.pow_mod.d64_k1` | 2.951 ms | 536.5 us | 4.059 ms | 2.893 ms | 38.395 ms | 0.727x | ok `9e9e535b3c4e4e7d` |
| `fp.m127.is_irreducible.d16` | 470.9 us | 27.2 us | 327.6 us | 319.3 us | 17.8 us | 1.437x | ok `2cfb69ee2746aa9d` |
| `fp.m127.factor.d19` | 2.113 ms | 594.6 us | 1.298 ms | 1.267 ms | 132.5 us | 1.627x | ok `7b0defab2417737c` |
| `fp.p256.elem_muladd.n200000` | 31.360 ms | 641.6 us | 33.093 ms | 32.539 ms | 854.1 us | 0.948x | ok `cc3cab838e9b19f1` |
| `fp.p256.elem_inv.n50000` | 64.991 ms | 404.146 ms | 65.990 ms | 65.242 ms | 212.471 ms | 0.985x | ok `89f920a8eba0c743` |
| `fp.p256.elem_pow.n2000` | 19.166 ms | 287.4 us | 18.776 ms | 18.403 ms | 276.4 us | 1.021x | ok `40472b256a3c877d` |
| `fp.p256.mul_school.d64` | 2.411 ms | 73.4 us | 2.398 ms | 2.371 ms | 79.6 us | 1.005x | ok `f5d3d87e3ed0977e` |
| `fp.p256.mul_school.d512` | 6.462 ms | 699.4 us | 6.444 ms | 6.013 ms | 966.6 us | 1.003x | ok `6fd19bd7b3ceab69` |
| `fp.p256.mul_karatsuba.d512` | 23.092 ms | 20.410 ms | 24.477 ms | 1.739 ms | 4.163 ms | 0.943x | ok `4b2f43bf0f878408` |
| `fp.p256.mul_karatsuba.d2048` | 133.197 ms | 75.487 ms | 134.113 ms | 32.075 ms | 33.457 ms | 0.993x | ok `b4b89a80c2a3aaa9` |
| `fp.p256.mul_fft.d4096` | 16.006 ms | 32.629 ms | 15.518 ms | 14.518 ms | 977.2 us | 1.031x | ok `60ed510564513dfb` |
| `fp.p256.mul_fft.d8192` | 32.072 ms | 647.2 us | 32.200 ms | 31.326 ms | 7.864 ms | 0.996x | ok `47812935df4de5fe` |
| `fp.p256.mul_auto.d2048` | 3.782 ms | 8.376 ms | 3.882 ms | 3.322 ms | 1.070 ms | 0.974x | ok `3d89402081500506` |
| `fp.p256.divmod.d1000_500` | 4.112 ms | 1.716 ms | 3.856 ms | 3.624 ms | 909.1 us | 1.067x | ok `0bebce51d98eb3f4` |
| `fp.p256.gcd.d300` | 20.136 ms | 168.341 ms | 75.530 ms | 6.468 ms | 107.988 ms | 0.267x | ok `f69e4050cb1a5861` |
| `fp.p256.gcd_ext.d200` | 12.186 ms | 329.1 us | 12.092 ms | 11.581 ms | 496.4 us | 1.008x | ok `1a9df499c28b9f49` |
| `fp.p256.pow_mod.d64_k1` | 44.434 ms | 1.484 ms | 42.911 ms | 41.910 ms | 977.4 us | 1.035x | ok `dbe2b595567fbb9c` |
| `fp.p256.is_irreducible.d12` | 5.437 ms | 2.107 ms | 2.986 ms | 2.535 ms | 1.448 ms | 1.821x | ok `7b839a40c98b0ef0` |
| `fp.p256.factor.d12` | 10.560 ms | 501.8 us | 4.921 ms | 4.834 ms | 329.8 us | 2.146x | ok `c33e3512ed388a7e` |
| `fq.q3e30.elem_muladd.n4000` | 23.472 ms | 24.311 ms | 5.359 ms | 1.636 ms | 21.636 ms | 4.380x | ok `16edfcc06a08028a` |
| `fq.q3e30.elem_inv.n100` | 145.4 us | 3.2 us | 145.7 us | 144.0 us | 2.8 us | 0.998x | ok `a8167c01d1cfc5dd` |
| `fq.q3e30.mul_school.d32` | 153.3 us | 53.7 us | 147.9 us | 145.5 us | 49.2 us | 1.037x | ok `ed0ca8eb7d325de3` |
| `fq.q3e30.mul_karatsuba.d128` | 2.516 ms | 11.753 ms | 13.168 ms | 10.147 ms | 2.051 ms | 0.191x | ok `2464b901bd242c7d` |
| `fq.q3e30.divmod.d64_32` | 159.8 us | 5.6 us | 162.7 us | 158.2 us | 29.4 us | 0.982x | ok `a2b35f414a139741` |
| `fq.q3e30.factor.d5` | 1.200 ms | 1.583 ms | 634.6 us | 563.2 us | 531.2 us | 1.891x | ok `417a5b753c7a2a07` |
| `fq.q2e8.elem_muladd.n50000` | 146.1 us | 2.7 us | 145.6 us | 143.2 us | 2.6 us | 1.003x | ok `c0ffe16ee54f128c` |
| `fq.q2e8.elem_inv.n5000` | 5.3 us | 0.8 us | 5.3 us | 5.1 us | 2.4 us | 1.000x | ok `81d71b5687e3e735` |
| `fq.q2e8.mul_school.d128` | 12.6 us | 0.7 us | 12.6 us | 12.2 us | 1.5 us | 1.000x | ok `c056d9d992271db9` |
| `fq.q2e8.mul_karatsuba.d512` | 124.3 us | 1.112 ms | 1.388 ms | 98.7 us | 924.5 us | 0.090x | ok `de1089fdce26d02c` |
| `fq.q2e8.is_irreducible.d16` | 38.9 us | 13.4 us | 23.4 us | 20.1 us | 6.8 us | 1.662x | ok `9478d590a29a9cbf` |
| `fq.q2e8.factor.d28` | 108.4 us | 10.9 us | 91.0 us | 86.9 us | 8.3 us | 1.191x | ok `d2fc95c10ececedd` |
| `fq.q7e4.elem_muladd.n50000` | 312.4 us | 18.1 us | 312.9 us | 308.5 us | 17.1 us | 0.998x | ok `a6cf18a43d40c5c0` |
| `fq.q7e4.elem_inv.n5000` | 21.5 us | 0.5 us | 21.5 us | 21.2 us | 0.4 us | 1.000x | ok `8664ac6d09409f94` |
| `fq.q7e4.mul_school.d128` | 75.1 us | 4.1 us | 75.4 us | 59.9 us | 6.5 us | 0.996x | ok `71d186560b1d8153` |
| `fq.q7e4.mul_karatsuba.d512` | 370.1 us | 75.8 us | 363.6 us | 283.0 us | 74.0 us | 1.018x | ok `6a2e9b751ab48e99` |
| `fq.q7e4.gcd.d200` | 241.5 us | 15.0 us | 236.4 us | 226.7 us | 15.4 us | 1.022x | ok `8cf19ac90e512feb` |
| `fq.q7e4.factor.d20` | 107.2 us | 38.2 us | 66.2 us | 63.6 us | 6.0 us | 1.619x | ok `ce23318b1b5fd48e` |
| `fq.m61e2.elem_muladd.n100000` | 9.163 ms | 447.6 us | 9.065 ms | 8.706 ms | 476.7 us | 1.011x | ok `1814347c960518d8` |
| `fq.m61e2.elem_inv.n1000` | 386.2 us | 7.7 us | 385.3 us | 378.7 us | 8.6 us | 1.002x | ok `45326d8095032432` |
| `fq.m61e2.mul_school.d128` | 119.0 us | 7.8 us | 119.5 us | 116.1 us | 4.5 us | 0.996x | ok `2cb38bd639886e3c` |
| `fq.m61e2.mul_karatsuba.d512` | 17.143 ms | 15.038 ms | 1.543 ms | 1.086 ms | 14.842 ms | 11.111x | ok `f138ad86c0a7a838` |
| `fq.m61e2.mul_fft.d1024` | 17.804 ms | 26.932 ms | 13.787 ms | 12.049 ms | 11.892 ms | 1.291x | ok `a45642d67f5a9912` |
| `fq.m61e2.mul_fft.d4096` | 437.555 ms | 112.209 ms | 255.276 ms | 36.362 ms | 358.707 ms | 1.714x | ok `51844e8f95a9c0ab` |
| `fq.m61e2.mul_auto.d2048` | 2.630 ms | 186.6 us | 2.651 ms | 2.524 ms | 191.1 us | 0.992x | ok `76e66ad22fb3fa2e` |
| `fq.m61e2.divmod.d500_250` | 452.7 us | 22.6 us | 503.9 us | 455.4 us | 33.0 us | 0.898x | ok `53509a111940ee2a` |
| `fq.m61e2.gcd.d150` | 1.377 ms | 88.6 us | 889.3 us | 861.7 us | 46.7 us | 1.549x | ok `bd8c3c98cc56df84` |
| `fq.m61e2.factor.d7` | 1.931 ms | 1.205 ms | 928.0 us | 760.8 us | 804.9 us | 2.080x | ok `d61430d11ee187c3` |
| `fq.build.q3e30` | 81.9 us | 7.7 us | 80.5 us | 77.9 us | 4.3 us | 1.017x | ok `4973a3e567e2fc74` |
| `fq.build.q7e20` | 77.8 us | 11.8 us | 77.1 us | 73.9 us | 4.5 us | 1.009x | ok `9c377cd554aa108e` |
| `fast.ntt.dft.k10` | 1.243 ms | 76.8 us | 1.209 ms | 1.172 ms | 58.7 us | 1.028x | ok `b61f454e63ae6d8d` |
| `fast.ntt.dft.k11` | 1.457 ms | 1.210 ms | 1.561 ms | 1.202 ms | 895.9 us | 0.933x | ok `311d4fed0f42034c` |
| `fast.ntt.dft.k12` | 1.321 ms | 480.7 us | 1.337 ms | 1.220 ms | 153.6 us | 0.988x | ok `70691e178cfc0c9d` |
| `fast.ntt.idft.k12` | 1.382 ms | 3.485 ms | 5.069 ms | 3.502 ms | 21.119 ms | 0.273x | ok `e0677b59c4e33615` |
| `fast.ntt.toeplitz_lower_inverse.n1024` | 45.4 us | 7.9 us | 45.3 us | 41.7 us | 5.5 us | 1.002x | ok `7749eb8ff8cac3d0` |
| `fast.ntt.toeplitz_lower_inverse.n8192` | 1.162 ms | 956.7 us | 1.150 ms | 715.3 us | 607.5 us | 1.011x | ok `0d31554b19d8b996` |
| `fast.ntt.toeplitz_lower_vec.n4096` | 196.5 us | 54.7 us | 196.2 us | 121.3 us | 50.6 us | 1.002x | ok `86e36ad2a1eacb05` |
| `fast.ntt.toeplitz_divmod.d2000_1000` | 3.291 ms | 1.437 ms | 2.922 ms | 2.507 ms | 2.251 ms | 1.126x | ok `b138cdcceebcc32e` |
| `fast.p7.toeplitz_lower_inverse.n1024` | 69.9 us | 154.3 us | 60.0 us | 54.5 us | 18.5 us | 1.165x | ok `5df08c92a814155a` |
| `fast.p7.toeplitz_divmod.d2000_1000` | 1.250 ms | 34.4 us | 1.160 ms | 1.130 ms | 108.8 us | 1.078x | ok `433d13716b2f95e8` |
