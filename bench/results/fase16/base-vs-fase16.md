# Comparativa de benchmarks alcp

Base: **suite-base**. Speedup = mediana(base) / mediana(variante); > 1 significa más rápido.
IQR = rango intercuartílico de las muestras. Las medias geométricas excluyen escenarios con error.

- **suite-base**: modo interleave, 2026-11-15T09:23:03+01:00  
  CPU 11th Gen Intel(R) Core(TM) i5-1145G7 @ 2.60GHz (4 núcleos / 8 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 16.2.0, GMP 6.3.0, flags `-O3`  
  include `~/AppData/Roaming/Claude/scratch-workspaces/d0decc00-67fa-4c07-83eb-e964fecdfdc2/5ff6bbd8-88a2-4dfa-ab8a-b922246efa5e/scratch-2026-11-14-08dac2/work/base_v100/include` @ ?, sha256 df35d9d7d787  
  energía: GUID de plan de energía: 381b4222-f694-41f0-9685-ff5bb260df2e  (Equilibrado); corriente: sí
- **suite-fase9**: modo interleave, 2026-11-15T09:23:03+01:00  
  CPU 11th Gen Intel(R) Core(TM) i5-1145G7 @ 2.60GHz (4 núcleos / 8 hilos), Windows-11-10.0.26300-SP0  
  compilador g++ 16.2.0, GMP 6.3.0, flags `-O3`  
  include `~/AppData/Roaming/Claude/scratch-workspaces/d0decc00-67fa-4c07-83eb-e964fecdfdc2/5ff6bbd8-88a2-4dfa-ab8a-b922246efa5e/scratch-2026-11-14-08dac2/repo/finite-fields-algorithms/include` @ v0.1.0-135-g76a769c (con cambios sin commit), sha256 108e6098c2c9  
  energía: GUID de plan de energía: 381b4222-f694-41f0-9685-ff5bb260df2e  (Equilibrado); corriente: sí

Checksums: todos los escenarios coinciden con la base.

## Media geométrica del speedup

| ámbito | suite-fase9 |
|---|---|
| **global** | 1.041x (n=128) |
| grupo `fast` | 1.140x (n=10) |
| grupo `fp.m127` | 0.994x (n=14) |
| grupo `fp.m61` | 1.000x (n=14) |
| grupo `fp.ntt` | 1.280x (n=16) |
| grupo `fp.p101` | 1.003x (n=14) |
| grupo `fp.p256` | 0.989x (n=16) |
| grupo `fp.p7` | 0.999x (n=14) |
| grupo `fq.build` | 1.038x (n=2) |
| grupo `fq.m61e2` | 0.985x (n=10) |
| grupo `fq.q2e8` | 1.002x (n=6) |
| grupo `fq.q3e30` | 1.004x (n=6) |
| grupo `fq.q7e4` | 1.026x (n=6) |
| operación `build` | 1.038x (n=2) |
| operación `dft` | 1.006x (n=3) |
| operación `divmod` | 1.219x (n=8) |
| operación `elem_inv` | 1.011x (n=10) |
| operación `elem_muladd` | 0.991x (n=10) |
| operación `elem_pow` | 1.002x (n=6) |
| operación `factor` | 1.006x (n=10) |
| operación `gcd` | 0.996x (n=8) |
| operación `gcd_ext` | 0.997x (n=6) |
| operación `idft` | 0.991x (n=1) |
| operación `is_irreducible` | 1.010x (n=7) |
| operación `mul_auto` | 1.140x (n=7) |
| operación `mul_fft` | 1.096x (n=6) |
| operación `mul_karatsuba` | 0.999x (n=16) |
| operación `mul_school` | 0.995x (n=16) |
| operación `pow_mod` | 1.124x (n=6) |
| operación `toeplitz_divmod` | 1.026x (n=2) |
| operación `toeplitz_lower_inverse` | 1.213x (n=3) |
| operación `toeplitz_lower_vec` | 1.945x (n=1) |

## Detalle por escenario

| escenario | base mediana | base IQR | suite-fase9 mediana | suite-fase9 mín | suite-fase9 IQR | speedup | checksum |
|---|---:|---:|---:|---:|---:|---:|---|
| `fp.p7.elem_muladd.n400000` | 2.328 ms | 55.1 us | 2.325 ms | 2.303 ms | 48.1 us | 1.001x | ok `cf4797a827e7f9ec` |
| `fp.p7.elem_inv.n100000` | 495.8 us | 2.6 us | 495.4 us | 494.9 us | 2.1 us | 1.001x | ok `7beb5a3238b919cb` |
| `fp.p7.elem_pow.n100000` | 1.446 ms | 2.5 us | 1.446 ms | 1.442 ms | 2.6 us | 1.000x | ok `a7f8c429d0d81b73` |
| `fp.p7.mul_school.d64` | 45.7 us | 2.6 us | 45.9 us | 42.2 us | 3.2 us | 0.996x | ok `559357b5bc3c57c2` |
| `fp.p7.mul_school.d512` | 101.3 us | 2.4 us | 101.1 us | 96.3 us | 4.7 us | 1.002x | ok `5936b7480b151eb3` |
| `fp.p7.mul_karatsuba.d512` | 125.0 us | 7.0 us | 123.0 us | 113.4 us | 9.9 us | 1.016x | ok `d72c59b658ac0379` |
| `fp.p7.mul_karatsuba.d4096` | 1.700 ms | 214.1 us | 1.721 ms | 1.515 ms | 152.1 us | 0.988x | ok `00f3dde93cbd25a4` |
| `fp.p7.mul_auto.d2048` | 78.8 us | 6.0 us | 77.0 us | 63.5 us | 4.6 us | 1.024x | ok `2b256c747e0070c7` |
| `fp.p7.divmod.d2000_1000` | 131.2 us | 46.4 us | 134.2 us | 107.6 us | 43.7 us | 0.978x | ok `958d383cda71b699` |
| `fp.p7.gcd.d500` | 77.3 us | 5.5 us | 76.0 us | 73.1 us | 1.3 us | 1.017x | ok `cdf18334cf9b13d7` |
| `fp.p7.gcd_ext.d400` | 230.1 us | 30.9 us | 225.1 us | 169.9 us | 28.1 us | 1.022x | ok `984ac156886a3f82` |
| `fp.p7.pow_mod.d128_k48` | 542.0 us | 82.6 us | 549.6 us | 485.2 us | 66.5 us | 0.986x | ok `e3cedb8421cd962f` |
| `fp.p7.is_irreducible.d64` | 267.9 us | 25.8 us | 270.0 us | 233.6 us | 28.2 us | 0.992x | ok `9cb1bec87bc433d0` |
| `fp.p7.factor.d62` | 131.6 us | 9.1 us | 136.1 us | 127.8 us | 8.8 us | 0.967x | ok `3425aecb393956ba` |
| `fp.p101.elem_muladd.n400000` | 2.340 ms | 55.9 us | 2.317 ms | 2.303 ms | 35.2 us | 1.010x | ok `e51aa870ce6269eb` |
| `fp.p101.elem_inv.n100000` | 1.015 ms | 2.9 us | 1.015 ms | 1.013 ms | 3.1 us | 1.000x | ok `69d137d626075364` |
| `fp.p101.elem_pow.n100000` | 3.290 ms | 3.6 us | 3.289 ms | 3.284 ms | 12.0 us | 1.000x | ok `09fec44561c97afa` |
| `fp.p101.mul_school.d64` | 50.2 us | 3.5 us | 51.8 us | 46.9 us | 5.6 us | 0.969x | ok `5a0fa852855ea8b0` |
| `fp.p101.mul_school.d512` | 114.6 us | 5.5 us | 121.2 us | 112.7 us | 8.6 us | 0.946x | ok `8289633c899317a1` |
| `fp.p101.mul_karatsuba.d512` | 116.4 us | 9.5 us | 112.4 us | 108.0 us | 4.5 us | 1.036x | ok `fea453dad54c0188` |
| `fp.p101.mul_karatsuba.d4096` | 1.599 ms | 137.9 us | 1.575 ms | 1.408 ms | 157.6 us | 1.015x | ok `82f83f0b7fe7713b` |
| `fp.p101.mul_auto.d2048` | 115.1 us | 10.7 us | 111.1 us | 105.7 us | 9.4 us | 1.036x | ok `3631fff5520b84d9` |
| `fp.p101.divmod.d2000_1000` | 210.5 us | 34.6 us | 200.4 us | 154.2 us | 42.2 us | 1.050x | ok `ce32beed1dda91cd` |
| `fp.p101.gcd.d500` | 95.9 us | 10.7 us | 91.8 us | 85.8 us | 8.8 us | 1.045x | ok `5cad0c7c5f168edb` |
| `fp.p101.gcd_ext.d400` | 251.6 us | 27.1 us | 259.8 us | 221.6 us | 26.0 us | 0.968x | ok `4fe0534b04a103a1` |
| `fp.p101.pow_mod.d128_k20` | 614.0 us | 51.4 us | 591.7 us | 572.5 us | 56.0 us | 1.038x | ok `bc5334d07b025488` |
| `fp.p101.is_irreducible.d48` | 187.1 us | 8.6 us | 194.5 us | 180.8 us | 4.6 us | 0.962x | ok `5146dc1467eee05b` |
| `fp.p101.factor.d100` | 557.0 us | 27.1 us | 567.5 us | 528.0 us | 23.5 us | 0.981x | ok `48a7604aa4ae63ee` |
| `fp.ntt.elem_muladd.n400000` | 3.224 ms | 26.0 us | 3.219 ms | 3.204 ms | 20.5 us | 1.001x | ok `682b833fe4edd17b` |
| `fp.ntt.elem_inv.n100000` | 6.056 ms | 124.0 us | 6.077 ms | 5.938 ms | 196.9 us | 0.997x | ok `d275b741e6b3050e` |
| `fp.ntt.elem_pow.n50000` | 9.611 ms | 43.2 us | 9.623 ms | 9.602 ms | 33.6 us | 0.999x | ok `c27b88ab2935c700` |
| `fp.ntt.mul_school.d64` | 75.7 us | 5.7 us | 70.9 us | 67.5 us | 2.4 us | 1.068x | ok `67c7e1645a9cc6ae` |
| `fp.ntt.mul_school.d512` | 184.6 us | 8.5 us | 198.5 us | 183.1 us | 18.4 us | 0.930x | ok `e296393a6a637046` |
| `fp.ntt.mul_karatsuba.d512` | 149.9 us | 11.5 us | 155.4 us | 140.5 us | 14.6 us | 0.965x | ok `964e15063fb16df4` |
| `fp.ntt.mul_karatsuba.d4096` | 1.971 ms | 112.5 us | 2.029 ms | 1.902 ms | 110.6 us | 0.972x | ok `d656b678f0c2ca16` |
| `fp.ntt.mul_fft.d4096` | 244.5 us | 52.1 us | 134.0 us | 93.9 us | 35.0 us | 1.825x | ok `f4c81b85220fb683` |
| `fp.ntt.mul_fft.d32768` | 1.500 ms | 72.8 us | 1.473 ms | 1.277 ms | 81.7 us | 1.018x | ok `8228e76950faded3` |
| `fp.ntt.mul_auto.d2048` | 158.1 us | 23.7 us | 66.7 us | 44.0 us | 20.7 us | 2.370x | ok `02e67c888996018d` |
| `fp.ntt.divmod.d2000_1000` | 201.8 us | 16.0 us | 47.6 us | 42.7 us | 5.3 us | 4.238x | ok `7adfbb2614325099` |
| `fp.ntt.gcd.d500` | 114.1 us | 1.0 us | 123.1 us | 117.5 us | 7.6 us | 0.927x | ok `678962135e7a2447` |
| `fp.ntt.gcd_ext.d400` | 293.6 us | 28.7 us | 262.9 us | 211.2 us | 34.9 us | 1.117x | ok `f9dc4e400a7954ee` |
| `fp.ntt.pow_mod.d128_k5` | 1.439 ms | 83.3 us | 679.5 us | 618.7 us | 29.6 us | 2.118x | ok `0eb2514aceb37261` |
| `fp.ntt.is_irreducible.d32` | 268.6 us | 15.1 us | 208.4 us | 192.9 us | 15.2 us | 1.289x | ok `1f2827a0d8aeb65e` |
| `fp.ntt.factor.d40` | 919.8 us | 82.6 us | 864.4 us | 771.3 us | 74.1 us | 1.064x | ok `297c76c423fe55aa` |
| `fp.m61.elem_muladd.n400000` | 2.925 ms | 12.7 us | 2.924 ms | 2.898 ms | 14.3 us | 1.000x | ok `b8e325f73ad90582` |
| `fp.m61.elem_inv.n100000` | 16.851 ms | 42.3 us | 16.838 ms | 16.784 ms | 68.6 us | 1.001x | ok `41e7fe38de6fdcc1` |
| `fp.m61.elem_pow.n20000` | 8.400 ms | 123.3 us | 8.376 ms | 8.357 ms | 36.7 us | 1.003x | ok `a3680ece7fc07932` |
| `fp.m61.mul_school.d64` | 106.7 us | 11.3 us | 102.2 us | 97.3 us | 10.8 us | 1.044x | ok `bed6e9e86907de79` |
| `fp.m61.mul_school.d512` | 282.7 us | 19.2 us | 282.6 us | 266.6 us | 20.9 us | 1.000x | ok `43c3884710f7d468` |
| `fp.m61.mul_karatsuba.d512` | 196.5 us | 19.2 us | 207.5 us | 179.4 us | 25.1 us | 0.947x | ok `a2dcbeaa6574fcb8` |
| `fp.m61.mul_karatsuba.d4096` | 2.321 ms | 181.3 us | 2.312 ms | 2.205 ms | 135.0 us | 1.004x | ok `37d5deaa1cfeb600` |
| `fp.m61.mul_auto.d2048` | 915.0 us | 93.4 us | 878.8 us | 823.3 us | 44.7 us | 1.041x | ok `73174ffa4e90d6fa` |
| `fp.m61.divmod.d2000_1000` | 1.131 ms | 67.2 us | 1.077 ms | 1.065 ms | 75.3 us | 1.050x | ok `a8710fc5aaa24d09` |
| `fp.m61.gcd.d500` | 426.2 us | 16.4 us | 426.7 us | 404.3 us | 18.5 us | 0.999x | ok `fda394dde025c1a2` |
| `fp.m61.gcd_ext.d400` | 766.5 us | 28.8 us | 772.8 us | 745.3 us | 34.0 us | 0.992x | ok `be3d81e8acc44b48` |
| `fp.m61.pow_mod.d64_k2` | 1.963 ms | 85.4 us | 2.012 ms | 1.907 ms | 109.1 us | 0.976x | ok `394fb320787700fe` |
| `fp.m61.is_irreducible.d24` | 389.9 us | 36.9 us | 400.6 us | 368.3 us | 22.0 us | 0.973x | ok `9047cf1d3fc29abf` |
| `fp.m61.factor.d26` | 1.054 ms | 121.5 us | 1.082 ms | 1.026 ms | 105.9 us | 0.974x | ok `931b8d0b8b91b0b4` |
| `fp.m127.elem_muladd.n200000` | 3.810 ms | 48.4 us | 3.812 ms | 3.753 ms | 89.4 us | 1.000x | ok `16fab7b139aa9aab` |
| `fp.m127.elem_inv.n50000` | 34.557 ms | 1.980 ms | 34.591 ms | 33.285 ms | 1.387 ms | 0.999x | ok `c7d67d6018036bf1` |
| `fp.m127.elem_pow.n10000` | 24.631 ms | 377.2 us | 24.575 ms | 24.470 ms | 173.1 us | 1.002x | ok `308896e55b40c815` |
| `fp.m127.mul_school.d64` | 365.2 us | 16.9 us | 381.8 us | 360.2 us | 31.8 us | 0.957x | ok `a9664408b0fb88e7` |
| `fp.m127.mul_school.d512` | 1.047 ms | 66.0 us | 1.037 ms | 1.009 ms | 50.0 us | 1.010x | ok `98eca357802203c0` |
| `fp.m127.mul_karatsuba.d512` | 541.1 us | 19.1 us | 548.7 us | 523.0 us | 25.2 us | 0.986x | ok `f773c153fde34172` |
| `fp.m127.mul_karatsuba.d2048` | 2.214 ms | 77.5 us | 2.195 ms | 2.034 ms | 104.8 us | 1.009x | ok `695e0d0f13c14e87` |
| `fp.m127.mul_auto.d2048` | 1.884 ms | 134.9 us | 1.911 ms | 1.781 ms | 168.2 us | 0.986x | ok `1bc667b834b9e559` |
| `fp.m127.divmod.d2000_1000` | 4.139 ms | 296.3 us | 4.053 ms | 3.880 ms | 273.1 us | 1.021x | ok `a8babdcd119eb404` |
| `fp.m127.gcd.d400` | 2.214 ms | 88.3 us | 2.181 ms | 2.155 ms | 47.6 us | 1.015x | ok `1b15fac38c54accc` |
| `fp.m127.gcd_ext.d300` | 3.566 ms | 72.8 us | 3.572 ms | 3.459 ms | 99.6 us | 0.998x | ok `45a1b9001453c6ef` |
| `fp.m127.pow_mod.d64_k1` | 9.113 ms | 247.4 us | 9.195 ms | 8.764 ms | 303.1 us | 0.991x | ok `9e9e535b3c4e4e7d` |
| `fp.m127.is_irreducible.d16` | 1.097 ms | 16.2 us | 1.158 ms | 1.088 ms | 76.0 us | 0.947x | ok `2cfb69ee2746aa9d` |
| `fp.m127.factor.d19` | 7.092 ms | 190.6 us | 7.078 ms | 6.479 ms | 430.8 us | 1.002x | ok `7b0defab2417737c` |
| `fp.p256.elem_muladd.n200000` | 80.452 ms | 4.396 ms | 83.827 ms | 79.927 ms | 1.035 ms | 0.960x | ok `cc3cab838e9b19f1` |
| `fp.p256.elem_inv.n50000` | 70.288 ms | 3.243 ms | 73.116 ms | 68.493 ms | 4.709 ms | 0.961x | ok `89f920a8eba0c743` |
| `fp.p256.elem_pow.n2000` | 30.306 ms | 3.934 ms | 30.118 ms | 27.267 ms | 4.168 ms | 1.006x | ok `40472b256a3c877d` |
| `fp.p256.mul_school.d64` | 3.403 ms | 212.3 us | 3.491 ms | 3.140 ms | 203.4 us | 0.975x | ok `f5d3d87e3ed0977e` |
| `fp.p256.mul_school.d512` | 8.527 ms | 374.1 us | 8.415 ms | 8.365 ms | 52.6 us | 1.013x | ok `6fd19bd7b3ceab69` |
| `fp.p256.mul_karatsuba.d512` | 2.641 ms | 108.5 us | 2.661 ms | 2.519 ms | 127.9 us | 0.992x | ok `4b2f43bf0f878408` |
| `fp.p256.mul_karatsuba.d2048` | 21.676 ms | 1.340 ms | 21.679 ms | 19.929 ms | 735.7 us | 1.000x | ok `b4b89a80c2a3aaa9` |
| `fp.p256.mul_fft.d4096` | 18.903 ms | 960.3 us | 19.283 ms | 17.823 ms | 1.342 ms | 0.980x | ok `60ed510564513dfb` |
| `fp.p256.mul_fft.d8192` | 40.487 ms | 5.402 ms | 40.089 ms | 37.351 ms | 2.229 ms | 1.010x | ok `47812935df4de5fe` |
| `fp.p256.mul_auto.d2048` | 4.497 ms | 499.8 us | 4.459 ms | 4.097 ms | 393.0 us | 1.009x | ok `3d89402081500506` |
| `fp.p256.divmod.d1000_500` | 4.600 ms | 104.0 us | 4.758 ms | 4.481 ms | 369.6 us | 0.967x | ok `0bebce51d98eb3f4` |
| `fp.p256.gcd.d300` | 13.791 ms | 325.7 us | 13.632 ms | 12.642 ms | 483.1 us | 1.012x | ok `f69e4050cb1a5861` |
| `fp.p256.gcd_ext.d200` | 13.657 ms | 1.141 ms | 15.245 ms | 13.747 ms | 845.8 us | 0.896x | ok `1a9df499c28b9f49` |
| `fp.p256.pow_mod.d64_k1` | 92.797 ms | 6.735 ms | 96.325 ms | 82.236 ms | 7.187 ms | 0.963x | ok `dbe2b595567fbb9c` |
| `fp.p256.is_irreducible.d12` | 8.981 ms | 1.270 ms | 8.930 ms | 8.065 ms | 1.178 ms | 1.006x | ok `7b839a40c98b0ef0` |
| `fp.p256.factor.d12` | 19.078 ms | 812.9 us | 17.598 ms | 17.000 ms | 1.970 ms | 1.084x | ok `c33e3512ed388a7e` |
| `fq.q3e30.elem_muladd.n4000` | 1.937 ms | 68.0 us | 1.952 ms | 1.842 ms | 97.2 us | 0.992x | ok `16edfcc06a08028a` |
| `fq.q3e30.elem_inv.n100` | 175.7 us | 18.0 us | 174.8 us | 168.5 us | 14.4 us | 1.005x | ok `a8167c01d1cfc5dd` |
| `fq.q3e30.mul_school.d32` | 182.2 us | 14.2 us | 184.8 us | 175.1 us | 14.2 us | 0.986x | ok `ed0ca8eb7d325de3` |
| `fq.q3e30.mul_karatsuba.d128` | 1.087 ms | 62.8 us | 1.074 ms | 990.7 us | 74.6 us | 1.012x | ok `2464b901bd242c7d` |
| `fq.q3e30.divmod.d64_32` | 223.6 us | 23.4 us | 214.9 us | 192.2 us | 21.2 us | 1.040x | ok `a2b35f414a139741` |
| `fq.q3e30.factor.d5` | 1.265 ms | 57.3 us | 1.281 ms | 1.203 ms | 82.2 us | 0.988x | ok `417a5b753c7a2a07` |
| `fq.q2e8.elem_muladd.n50000` | 171.2 us | 4.1 us | 167.2 us | 159.5 us | 8.0 us | 1.024x | ok `c0ffe16ee54f128c` |
| `fq.q2e8.elem_inv.n5000` | 6.2 us | 0.7 us | 6.0 us | 5.4 us | 0.8 us | 1.033x | ok `81d71b5687e3e735` |
| `fq.q2e8.mul_school.d128` | 15.9 us | 2.0 us | 15.6 us | 14.0 us | 1.9 us | 1.019x | ok `c056d9d992271db9` |
| `fq.q2e8.mul_karatsuba.d512` | 125.2 us | 10.2 us | 116.1 us | 111.8 us | 8.2 us | 1.078x | ok `de1089fdce26d02c` |
| `fq.q2e8.is_irreducible.d16` | 43.9 us | 6.2 us | 46.8 us | 41.2 us | 5.2 us | 0.938x | ok `9478d590a29a9cbf` |
| `fq.q2e8.factor.d28` | 144.0 us | 18.2 us | 155.0 us | 139.7 us | 15.8 us | 0.929x | ok `d2fc95c10ececedd` |
| `fq.q7e4.elem_muladd.n50000` | 343.3 us | 3.0 us | 342.1 us | 341.9 us | 7.9 us | 1.004x | ok `a6cf18a43d40c5c0` |
| `fq.q7e4.elem_inv.n5000` | 27.1 us | 3.3 us | 24.0 us | 23.3 us | 3.6 us | 1.129x | ok `8664ac6d09409f94` |
| `fq.q7e4.mul_school.d128` | 89.7 us | 8.9 us | 85.8 us | 76.7 us | 8.6 us | 1.045x | ok `71d186560b1d8153` |
| `fq.q7e4.mul_karatsuba.d512` | 511.6 us | 78.5 us | 525.1 us | 424.2 us | 59.5 us | 0.974x | ok `6a2e9b751ab48e99` |
| `fq.q7e4.gcd.d200` | 291.9 us | 27.7 us | 297.2 us | 273.2 us | 19.2 us | 0.982x | ok `8cf19ac90e512feb` |
| `fq.q7e4.factor.d20` | 169.8 us | 15.7 us | 165.2 us | 156.3 us | 17.5 us | 1.028x | ok `ce23318b1b5fd48e` |
| `fq.m61e2.elem_muladd.n100000` | 10.262 ms | 141.7 us | 11.117 ms | 10.520 ms | 360.6 us | 0.923x | ok `1814347c960518d8` |
| `fq.m61e2.elem_inv.n1000` | 590.0 us | 19.2 us | 593.7 us | 580.9 us | 35.5 us | 0.994x | ok `45326d8095032432` |
| `fq.m61e2.mul_school.d128` | 149.4 us | 8.2 us | 153.9 us | 132.5 us | 7.0 us | 0.971x | ok `2cb38bd639886e3c` |
| `fq.m61e2.mul_karatsuba.d512` | 1.523 ms | 90.0 us | 1.519 ms | 1.412 ms | 92.2 us | 1.003x | ok `f138ad86c0a7a838` |
| `fq.m61e2.mul_fft.d1024` | 16.545 ms | 1.296 ms | 17.343 ms | 16.060 ms | 1.727 ms | 0.954x | ok `a45642d67f5a9912` |
| `fq.m61e2.mul_fft.d4096` | 50.132 ms | 1.372 ms | 50.700 ms | 47.667 ms | 1.644 ms | 0.989x | ok `51844e8f95a9c0ab` |
| `fq.m61e2.mul_auto.d2048` | 3.389 ms | 318.1 us | 3.525 ms | 3.174 ms | 360.8 us | 0.961x | ok `76e66ad22fb3fa2e` |
| `fq.m61e2.divmod.d500_250` | 562.6 us | 71.4 us | 541.6 us | 522.9 us | 72.1 us | 1.039x | ok `53509a111940ee2a` |
| `fq.m61e2.gcd.d150` | 1.675 ms | 130.8 us | 1.721 ms | 1.594 ms | 149.5 us | 0.973x | ok `bd8c3c98cc56df84` |
| `fq.m61e2.factor.d7` | 3.159 ms | 233.7 us | 3.006 ms | 2.939 ms | 243.5 us | 1.051x | ok `d61430d11ee187c3` |
| `fq.build.q3e30` | 107.5 us | 9.6 us | 104.4 us | 98.6 us | 5.9 us | 1.030x | ok `4973a3e567e2fc74` |
| `fq.build.q7e20` | 134.1 us | 8.1 us | 128.1 us | 116.1 us | 14.9 us | 1.047x | ok `9c377cd554aa108e` |
| `fast.ntt.dft.k10` | 1.618 ms | 85.1 us | 1.584 ms | 1.405 ms | 140.4 us | 1.022x | ok `b61f454e63ae6d8d` |
| `fast.ntt.dft.k11` | 1.585 ms | 149.4 us | 1.567 ms | 1.477 ms | 169.1 us | 1.011x | ok `311d4fed0f42034c` |
| `fast.ntt.dft.k12` | 1.766 ms | 137.9 us | 1.790 ms | 1.632 ms | 96.0 us | 0.987x | ok `70691e178cfc0c9d` |
| `fast.ntt.idft.k12` | 1.803 ms | 145.9 us | 1.820 ms | 1.586 ms | 133.6 us | 0.991x | ok `e0677b59c4e33615` |
| `fast.ntt.toeplitz_lower_inverse.n1024` | 64.2 us | 2.8 us | 56.0 us | 50.9 us | 10.1 us | 1.146x | ok `7749eb8ff8cac3d0` |
| `fast.ntt.toeplitz_lower_inverse.n8192` | 1.318 ms | 141.6 us | 769.7 us | 679.4 us | 74.1 us | 1.713x | ok `0d31554b19d8b996` |
| `fast.ntt.toeplitz_lower_vec.n4096` | 191.4 us | 32.8 us | 98.4 us | 60.1 us | 12.6 us | 1.945x | ok `86e36ad2a1eacb05` |
| `fast.ntt.toeplitz_divmod.d2000_1000` | 3.085 ms | 149.8 us | 3.066 ms | 3.029 ms | 57.1 us | 1.006x | ok `b138cdcceebcc32e` |
| `fast.p7.toeplitz_lower_inverse.n1024` | 99.3 us | 5.7 us | 109.2 us | 88.6 us | 12.9 us | 0.909x | ok `5df08c92a814155a` |
| `fast.p7.toeplitz_divmod.d2000_1000` | 1.623 ms | 77.6 us | 1.551 ms | 1.534 ms | 114.1 us | 1.046x | ok `433d13716b2f95e8` |
