# Neon: raw outputs of the Wick-ratio runs (🔵)

Relayed by the user on 2026-12-17. Neon's script was **not shared**, so these numbers cannot be reproduced from this repo yet.

Definitions, from `01-report.md`:
- `J2_exact` = $\frac{\beta^2}{L^2}\langle (J^{12}_{\rm tot})^2\rangle$, the paramagnetic current variance for rotations in the (1,2)-plane.
- `Wick` = its Gaussian contraction, built from the measured two-point function $\hat G(k)$.
- `U4 = J2 − Wick` is the connected four-point part, and `R = J2/Wick`.

Caveats:
- Error bars are quoted only for `J2_exact`. There are none for `Wick` or `R`.
- From `01-report.md`: at small L and large β, pure Wolff updates froze the relative modes and gave biased R. The second table's β ≥ 4 rows may come from the older sampler, so treat them with suspicion.

## Run A

```
Model  beta L   Diamag   J2_exact        Wick      U4=J2-Wick  Ratio J2/Wick
O(2)   1.5  4   1.2521   0.0137+/-0.0010 0.0547    -0.0411     0.2500
O(2)   1.5  8   1.2216   0.0314+/-0.0025 0.1059    -0.0745     0.2969
O(2)   1.5  16  1.2182   0.0281+/-0.0014 0.1699    -0.1418     0.1654
O(2)   2.5  4   2.2442   0.0073+/-0.0007 0.0612    -0.0539     0.1194
O(2)   2.5  8   2.2408   0.0112+/-0.0006 0.0980    -0.0867     0.1147
O(2)   2.5  16  2.2319   0.0125+/-0.0006 0.1627    -0.1502     0.0765
O(3)   1.5  4   0.6608   0.0816+/-0.0053 0.0946    -0.0130     0.8622
O(3)   1.5  8   0.6362   0.2301+/-0.0190 0.2177    +0.0124     1.0569
O(3)   1.5  16  0.6085   0.3238+/-0.0173 0.3068    +0.0169     1.0552
O(3)   2.5  4   1.3458   0.0756+/-0.0055 0.0963    -0.0208     0.7846
O(3)   2.5  8   1.3108   0.1523+/-0.0094 0.1814    -0.0291     0.8394
O(3)   2.5  16  1.3005   0.2882+/-0.0189 0.2881    +0.0001     1.0002
O(4)   1.5  4   0.3751   0.1361+/-0.0085 0.1252    +0.0109     1.0874
O(4)   1.5  8   0.3396   0.2401+/-0.0111 0.2384    +0.0017     1.0070
O(4)   1.5  16  0.3381   0.3419+/-0.0152 0.2904    +0.0515     1.1772
O(4)   2.5  4   0.8851   0.1106+/-0.0068 0.1204    -0.0099     0.9180
O(4)   2.5  8   0.8737   0.2215+/-0.0110 0.2293    -0.0079     0.9657
O(4)   2.5  16  0.8484   0.3153+/-0.0148 0.3351    -0.0199     0.9407
```

## Run B

```
Model       beta  L   J2_exact        Wick      R=J2/Wick
2D O(3)     0.3   4   0.0204+/-0.0005 0.0202    1.0093
2D O(3)     0.3   8   0.0191+/-0.0005 0.0216    0.8814
2D O(3)     1.0   4   0.1223+/-0.0043 0.1205    1.0148
2D O(3)     1.0   8   0.2307+/-0.0060 0.2250    1.0254
2D O(3)     2.0   4   0.0904+/-0.0035 0.1047    0.8635
2D O(3)     2.0   8   0.1759+/-0.0063 0.1985    0.8860
2D O(3)     4.0   4   0.0797+/-0.0041 0.0903    0.8828
2D O(3)     4.0   8   0.1259+/-0.0050 0.1737    0.7249
2D O(3)     8.0   4   0.0646+/-0.0027 0.0935    0.6914
2D O(3)     8.0   8   0.1535+/-0.0064 0.1965    0.7813
--- Countermodels ---
2D O(3)EP   2.0   8   0.0421+/-0.0020 0.1335    0.3156
2D O(3)EP   4.0   8   0.0197+/-0.0010 0.1110    0.1772
3D O(3)     0.5   6   0.0708+/-0.0020 0.0621    1.1402
3D O(3)     1.5   6   0.0550+/-0.0027 0.0570    0.9644
3D O(3)     3.0   6   0.0427+/-0.0019 0.0495    0.8619
```
