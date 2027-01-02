# Sixteen more boards: references, and v0.4.0 and lift b against them

All boards are synthetic, 40.30 x 30.23 mm (200 x 150 pitches of 201.5 um), copper 18 um and dielectric er 4, tand 0.02
unless stated, ports and vias on lattice nodes (land radius 40 um), 61 logarithmic points from 100 kHz to 3 GHz.
Errors are median / P90 in percent. "open" is | |Zii| / |Zii exact| - 1 | over all ports. "closed" is the complex error
of the impedance of port 1 with port 2 on 1 mohm. Where ports 1 and 2 are on different nets nothing is closed, and
"matrix" is |dZij| / sqrt(|Zii Zjj|) over all entries. R and L belong to the sample next to 1 MHz (933 kHz): of the
closed loop, or of every port where nothing is closed (R + jwL + A / (jw) through 100 kHz and 933 kHz). Exact values in
brackets. "Exact" means exact within the 2.5D plane-pair model. The program meshes adaptively.
"variant" is lift b with `variants.patch` and the named switches; README.md says what they do and why.

Cross-check: two independent codes at 12 frequencies from 100 kHz to 3 GHz, exact2.py on its square lattice and
mlplane.py on triangles of 0.3 mm with 40 um discs of 16 -> 32 -> infinitely many nodes, the last one as
(4 z32 - z16) / 3. "scaled" is the largest |dZij| / sqrt(|Zii Zjj|), "loop" the closed loop, "transfer" |dZij| / |Zij|
between different ports where |Zij| is above 1e-6 of sqrt(|Zii Zjj|). The indented lines take the differences above 1 %
that are left with 32 nodes: how much of them one shift of the frequency explains.

## nearg

G1 (G, 18 um) / 0.1 mm / P (P, 18 um) / 1.1 mm / G2 (G, 18 um). Ports (mm): 1 P-G1 at (8.06, 9.07); 2 P-G1 at (29.02, 20.96). Vias: 12 G1-G2.

Cross-check exact2 / mlplane: scaled median 0.035 -> 0.009 -> 0.003 %, max 1.34 -> 0.44 -> 0.28 % (32 nodes: at 600 MHz); transfer median 0.000 -> 0.000 -> 0.000 %, max 0.52 -> 0.25 -> 0.22 % (32 nodes: at 3000 MHz); loop median 0.176 -> 0.049 -> 0.010 %, max 3.47 -> 1.07 -> 0.30 % (32 nodes: at 1000 MHz).

    nearg     1000 MHz | matrix  0.097 % = shift +0.032 % of the frequency, rest 0.016 % | transfer  0.007 % = shift +0.058 % of the frequency, rest 0.003 % | loop  1.067 % = shift +0.032 % of the frequency, rest 0.013 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.00 / 0.0 | 0.08 / 0.5 | 10.73 / 101.6 | 32.42 / 48.6 | 23.68 / 25.9 | 26.99 / 27.8 | 36.35 / 159.9 | 45.49 / 107.7 | 6.664 (5.419) | 410.2 (326.3) |
| liftb | 0.00 / 0.0 | 0.00 / 0.0 | 0.03 / 0.3 | 0.26 / 1.8 | 0.35 / 1.0 | 0.90 / 1.0 | 0.33 / 0.8 | 0.64 / 1.7 | 5.426 (5.419) | 323.1 (326.3) |

Read by the program as: 3 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2, 12 vias; P: P 1218.1 mm2, 0 vias. Warnings other than the four usual ones: none.

## nearg2

G1 (G, 18 um) / 0.1 mm / P (P, 18 um) / 1.1 mm / G2 (G, 18 um). Ports (mm): 1 P-G2 at (8.06, 9.07); 2 P-G2 at (29.02, 20.96). Vias: 12 G1-G2.

Cross-check exact2 / mlplane: scaled median 0.205 -> 0.053 -> 0.006 %, max 6.73 -> 1.49 -> 0.28 % (32 nodes: at 3000 MHz); transfer median 0.016 -> 0.004 -> 0.000 %, max 3.67 -> 0.88 -> 0.06 % (32 nodes: at 3000 MHz); loop median 0.220 -> 0.065 -> 0.013 %, max 15.61 -> 3.73 -> 0.41 % (32 nodes: at 3000 MHz).

    nearg2    3000 MHz | matrix  1.494 % = shift +0.049 % of the frequency, rest 0.263 % | transfer  0.876 % = shift +0.053 % of the frequency, rest 0.083 % | loop  3.725 % = shift +0.049 % of the frequency, rest 0.246 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.00 / 0.0 | 0.97 / 7.3 | 45.04 / 87.1 | 39.77 / 41.4 | 38.36 / 39.3 | 39.76 / 41.8 | 55.70 / 231.1 | 39.85 / 91.0 | 7.612 (6.109) | 1632.9 (2703.2) |
| liftb | 0.00 / 0.0 | 0.03 / 0.2 | 0.52 / 2.5 | 0.39 / 9.0 | 1.41 / 1.6 | 1.45 / 1.5 | 1.13 / 5.0 | 0.55 / 17.0 | 6.113 (6.109) | 2744.1 (2703.2) |

Read by the program as: 3 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2, 12 vias; P: P 1218.1 mm2, 0 vias. Warnings other than the four usual ones: none.

## rail2

G1 (G, 18 um) / 0.1 mm / PA (P, 18 um) / 0.1 mm / G2 (G, 18 um) / 0.1 mm / PB (P, 18 um) / 0.1 mm / G3 (G, 18 um). Ports (mm): 1 PA-G1 at (8.06, 9.07); 2 PB-G3 at (29.02, 20.96). Vias: 12 G1-G2, 12 G2-G3, 4 PA-PB.

Cross-check exact2 / mlplane: scaled median 0.172 -> 0.039 -> 0.006 %, max 8.05 -> 0.87 -> 1.53 % (32 nodes: at 1000 MHz); transfer median 0.029 -> 0.004 -> 0.005 %, max 6.33 -> 1.45 -> 1.18 % (32 nodes: at 3000 MHz); loop median 0.268 -> 0.061 -> 0.009 %, max 2.51 -> 0.56 -> 0.50 % (32 nodes: at 300 MHz).

    rail2     3000 MHz | matrix  0.294 % = shift +0.021 % of the frequency, rest 0.271 % | transfer  1.454 % = shift +0.038 % of the frequency, rest 1.302 % | loop  0.236 % = shift +0.009 % of the frequency, rest 0.209 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.01 / 0.0 | 0.04 / 0.2 | 2.63 / 7.5 | 6.46 / 15.3 | 16.24 / 17.5 | 3.80 / 4.9 | 4.26 / 22.8 | 13.69 / 16.2 | 6.725 (5.736) | 347.9 (365.5) |
| liftb | 0.01 / 0.0 | 0.32 / 2.8 | 22.24 / 109.6 | 73.14 / 145.9 | 8.52 / 19.8 | 21.93 / 26.4 | 55.66 / 200.9 | 15.41 / 20.9 | 5.806 (5.736) | 453.6 (365.5) |
| variant (sheet,gnd3,jump,bare) | 0.00 / 0.0 | 0.02 / 0.1 | 4.52 / 13.8 | 4.72 / 458.9 | 1.20 / 2.7 | 2.89 / 2.9 | 3.16 / 8.2 | 5.21 / 62.5 | 5.787 (5.736) | 356.5 (365.5) |

Read by the program as: 5 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2 + G3 1218.1 mm2, 24 vias; P: PA 1218.1 mm2 + PB 1218.1 mm2, 4 vias. Warnings other than the four usual ones: none.

## rail2x

G1 (G, 18 um) / 0.05 mm / PA (P, 18 um) / 0.2 mm / G2 (G, 18 um) / 0.1 mm / PB (P, 18 um) / 0.3 mm / G3 (G, 18 um). Ports (mm): 1 PA-G1 at (8.06, 9.07); 2 PB-G3 at (29.02, 20.96). Vias: 12 G1-G2, 12 G2-G3, 12 PA-PB.

Cross-check exact2 / mlplane: scaled median 0.236 -> 0.060 -> 0.006 %, max 3.73 -> 0.81 -> 0.17 % (32 nodes: at 3000 MHz); transfer median 0.015 -> 0.003 -> 0.001 %, max 2.61 -> 0.70 -> 0.17 % (32 nodes: at 3000 MHz); loop median 0.334 -> 0.083 -> 0.011 %, max 0.56 -> 0.18 -> 0.12 % (32 nodes: at 3000 MHz).


| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.02 / 0.0 | 0.23 / 2.4 | 25.10 / 68.3 | 25.10 / 63.2 | 18.94 / 20.7 | 15.93 / 18.8 | 30.03 / 76.3 | 28.72 / 37.4 | 6.420 (5.359) | 437.4 (520.7) |
| liftb | 0.02 / 0.0 | 0.16 / 1.7 | 13.97 / 29.8 | 10.03 / 41.5 | 4.92 / 9.6 | 9.92 / 12.4 | 17.12 / 49.6 | 23.96 / 52.4 | 5.349 (5.359) | 572.5 (520.7) |
| variant (sheet,gnd3,jump,bare) | 0.00 / 0.0 | 0.02 / 0.1 | 0.60 / 4.2 | 6.13 / 16.3 | 0.38 / 0.5 | 0.31 / 0.6 | 1.95 / 6.6 | 9.04 / 39.3 | 5.387 (5.359) | 521.5 (520.7) |

Read by the program as: 5 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2 + G3 1218.1 mm2, 24 vias; P: PA 1218.1 mm2 + PB 1218.1 mm2, 12 vias. Warnings other than the four usual ones: none.

## stack

G1 (G, 18 um) / 0.1 mm / PA (P, 18 um) / 0.1 mm / PB (P, 18 um) / 0.2 mm / G2 (G, 18 um). Ports (mm): 1 PA-G1 at (8.06, 9.07); 2 PB-G2 at (29.02, 20.96). Vias: 12 G1-G2, 12 PA-PB.

Cross-check exact2 / mlplane: scaled median 0.176 -> 0.048 -> 0.005 %, max 5.31 -> 1.16 -> 0.23 % (32 nodes: at 2000 MHz); transfer median 0.003 -> 0.000 -> 0.000 %, max 1.54 -> 0.33 -> 0.25 % (32 nodes: at 2000 MHz); loop median 0.227 -> 0.064 -> 0.012 %, max 6.34 -> 1.39 -> 0.29 % (32 nodes: at 2000 MHz).

    stack     2000 MHz | matrix  1.161 % = shift +0.018 % of the frequency, rest 0.396 % | transfer  0.327 % = shift +0.019 % of the frequency, rest 0.056 % | loop  1.387 % = shift +0.024 % of the frequency, rest 0.339 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.02 / 0.0 | 0.22 / 1.3 | 38.21 / 142.5 | 45.65 / 147.8 | 32.35 / 37.3 | 38.34 / 39.9 | 70.92 / 207.3 | 48.36 / 83.3 | 6.862 (5.244) | 620.2 (450.4) |
| liftb | 0.02 / 0.0 | 0.26 / 2.6 | 31.12 / 285.1 | 33.27 / 189.3 | 29.78 / 63.8 | 68.18 / 73.2 | 107.35 / 232.3 | 29.66 / 90.6 | 5.202 (5.244) | 748.4 (450.4) |
| variant (sheet,block) | 0.02 / 0.0 | 0.02 / 0.1 | 2.41 / 10.8 | 10.35 / 35.6 | 3.78 / 4.5 | 4.56 / 4.6 | 8.35 / 20.1 | 2.03 / 149.8 | 5.091 (5.244) | 422.9 (450.4) |

Read by the program as: 4 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2, 12 vias; P: PA 1218.1 mm2 + PB 1218.1 mm2, 12 vias. Warnings other than the four usual ones: none.

## seven

G1 (G, 18 um) / 0.1 mm / P (P, 18 um) / 0.1 mm / G2 (G, 18 um) / 0.15 mm / Q (Q, 18 um) / 0.15 mm / G3 (G, 18 um) / 0.1 mm / R (R, 18 um) / 0.1 mm / G4 (G, 18 um). Ports (mm): 1 P-G1 at (8.06, 9.07); 2 Q-G3 at (29.02, 20.96); 3 R-G4 at (14.11, 20.96). Vias: 12 G1-G2, 12 G2-G3, 12 G3-G4.

Cross-check exact2 / mlplane: scaled median 0.087 -> 0.029 -> 0.009 %, max 2.16 -> 0.49 -> 0.13 % (32 nodes: at 3000 MHz); transfer median 0.817 -> 0.203 -> 0.020 %, max 0.87 -> 0.23 -> 0.05 % (32 nodes: at 30 MHz).


| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | matrix 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.00 / 0.0 | 0.03 / 0.3 | 3.55 / 41.1 | 8.81 / 35.2 | 0.00 / 0.0 | 0.00 / 0.1 | 0.13 / 8.2 | 1.85 / 26.0 | 2.352 (1.985); 2.262 (1.879); 2.192 (1.811) | 133.2 (141.3); 135.4 (196.7); 125.8 (130.9) |
| liftb | 0.00 / 0.0 | 0.06 / 0.4 | 12.44 / 49.3 | 14.93 / 35.4 | 0.00 / 0.0 | 0.00 / 0.1 | 0.37 / 20.9 | 3.44 / 22.9 | 1.981 (1.985); 1.875 (1.879); 1.810 (1.811) | 127.9 (141.3); 141.3 (196.7); 118.5 (130.9) |

|Z12| between nets at 0.933, 10.3, 96.5, 1.07e+03 MHz, ohm: exact 8.98e-06, 1.2e-05, 6.46e-06, 1.38e-07; v040 3.32e-06, 4.65e-06, 3.59e-05, 0.00112; liftb 1.3e-05, 3.85e-05, 0.00022, 0.00251.

|Z13| between nets at 0.933, 10.3, 96.5, 1.07e+03 MHz, ohm: exact 1.84e-06, 2.24e-07, 7.15e-09, 1.49e-13; v040 1.96e-07, 2.42e-07, 1.85e-06, 9.37e-05; liftb 3.66e-06, 1.04e-06, 1.27e-06, 0.000321.

|Z23| between nets at 0.933, 10.3, 96.5, 1.07e+03 MHz, ohm: exact 2.35e-05, 2.34e-05, 1.24e-05, 1.6e-07; v040 1.47e-05, 4.04e-05, 0.000352, 0.00481; liftb 2.18e-05, 5.25e-05, 0.000455, 0.00601.

Read by the program as: 7 layers, 3 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2 + G3 1218.1 mm2 + G4 1218.1 mm2, 36 vias; P: P 1218.1 mm2, 0 vias; Q: Q 1218.1 mm2, 0 vias; R: R 1218.1 mm2, 0 vias. Warnings other than the four usual ones: none.

## deep

G1 (G, 18 um) / 0.1 mm / G2 (G, 18 um) / 0.1 mm / P (P, 18 um) / 0.4 mm / G3 (G, 18 um) / 0.1 mm / G4 (G, 18 um). Ports (mm): 1 P-G1 at (8.06, 9.07); 2 P-G1 at (29.02, 20.96). Vias: 12 G1-G2, 12 G2-G3, 12 G3-G4.

Cross-check exact2 / mlplane: scaled median 0.132 -> 0.035 -> 0.004 %, max 2.49 -> 0.55 -> 0.14 % (32 nodes: at 3000 MHz); transfer median 0.002 -> 0.001 -> 0.000 %, max 4.76 -> 1.16 -> 0.16 % (32 nodes: at 3000 MHz); loop median 0.199 -> 0.057 -> 0.012 %, max 2.83 -> 0.70 -> 0.12 % (32 nodes: at 600 MHz).

    deep      3000 MHz | matrix  0.555 % = shift +0.024 % of the frequency, rest 0.429 % | transfer  1.163 % = shift +0.023 % of the frequency, rest 0.984 % | loop  0.702 % = shift +0.021 % of the frequency, rest 0.584 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.00 / 0.0 | 0.19 / 1.2 | 36.08 / 91.3 | 27.43 / 32.3 | 30.73 / 31.5 | 31.06 / 31.5 | 42.11 / 615.6 | 33.13 / 58.8 | 6.816 (5.261) | 402.3 (602.2) |
| liftb | 0.00 / 0.0 | 0.15 / 0.9 | 21.55 / 57.7 | 22.19 / 32.9 | 13.56 / 23.4 | 23.51 / 23.9 | 31.10 / 210.0 | 24.80 / 32.0 | 5.256 (5.261) | 455.7 (602.2) |

Read by the program as: 5 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2 + G3 1218.1 mm2 + G4 1218.1 mm2, 36 vias; P: P 1218.1 mm2, 0 vias. Warnings other than the four usual ones: none.

## core

G1 (G, 18 um) / 0.1 mm / P (P, 18 um) / 0.1 mm / G2 (G, 18 um) / 1 mm / G3 (G, 18 um) / 0.1 mm / Q (Q, 18 um) / 0.1 mm / G4 (G, 18 um). Ports (mm): 1 P-G1 at (8.06, 9.07); 2 Q-G4 at (29.02, 20.96). Vias: 12 G1-G2, 12 G2-G3, 12 G3-G4.

Cross-check exact2 / mlplane: scaled median 0.089 -> 0.024 -> 0.004 %, max 1.92 -> 0.43 -> 0.11 % (32 nodes: at 3000 MHz).


| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | matrix 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.00 / 0.0 | 0.02 / 0.1 | 1.80 / 10.6 | 3.41 / 7.4 | 0.00 / 0.0 | 0.00 / 0.1 | 0.12 / 4.7 | 2.24 / 6.8 | 2.353 (1.989); 2.256 (1.879) | 134.0 (140.7); 129.5 (134.9) |
| liftb | 0.00 / 0.0 | 0.02 / 0.1 | 3.19 / 18.4 | 4.57 / 8.5 | 0.00 / 0.0 | 0.00 / 0.1 | 0.12 / 8.6 | 3.05 / 29.0 | 1.986 (1.989); 1.878 (1.879) | 133.4 (140.7); 129.8 (134.9) |

|Z12| between nets at 0.933, 10.3, 96.5, 1.07e+03 MHz, ohm: exact 2.42e-06, 2.88e-07, 8.79e-09, 7.92e-14; v040 3.03e-07, 1.4e-06, 1.25e-05, 0.000169; liftb 6.16e-06, 2.29e-06, 2.97e-06, 8.71e-05.

Read by the program as: 6 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2 + G3 1218.1 mm2 + G4 1218.1 mm2, 36 vias; P: P 1218.1 mm2, 0 vias; Q: Q 1218.1 mm2, 0 vias. Warnings other than the four usual ones: none.

## slotg

P (P, 18 um) / 0.1 mm / G1 (G [0.00..40.30 x 0.00..30.23 mm] without [17.13..21.16 x 5.04..25.19 mm], 18 um) / 0.2 mm / G2 (G, 18 um). Ports (mm): 1 P-G1 at (8.06, 9.07); 2 P-G1 at (29.02, 20.96). Vias: 12 G1-G2.

Cross-check exact2 / mlplane: scaled median 0.029 -> 0.007 -> 0.002 %, max 1.04 -> 1.14 -> 1.37 % (32 nodes: at 1500 MHz); transfer median 0.001 -> 0.001 -> 0.002 %, max 0.45 -> 1.05 -> 1.27 % (32 nodes: at 1500 MHz); loop median 0.142 -> 0.033 -> 0.012 %, max 2.13 -> 0.65 -> 0.16 % (32 nodes: at 1000 MHz).

    slotg     1500 MHz | matrix  1.136 % = shift -0.025 % of the frequency, rest 0.061 % | transfer  1.049 % = shift -0.025 % of the frequency, rest 0.032 % | loop  0.035 % = shift +0.004 % of the frequency, rest 0.023 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 2.25 / 2.2 | 2.20 / 2.2 | 3.49 / 43.8 | 25.04 / 437.9 | 20.31 / 23.9 | 9.96 / 10.4 | 12.25 / 86.7 | 61.14 / 668.8 | 7.004 (5.741) | 421.2 (410.9) |
| liftb | 2.25 / 2.2 | 2.26 / 2.3 | 4.07 / 25.6 | 37.96 / 392.0 | 7.30 / 9.2 | 8.45 / 8.5 | 10.05 / 21.0 | 44.02 / 398.9 | 5.511 (5.741) | 344.0 (410.9) |

Read by the program as: 3 layers, 2 ports, 0 parts; G: G1 1136.9 mm2 + G2 1218.1 mm2, 12 vias; P: P 1218.1 mm2, 0 vias. Warnings other than the four usual ones: none.

## split

G1 (G, 18 um) / 0.1 mm / PQ (P [0.00..19.55 x 0.00..30.23 mm] + Q [20.55..40.30 x 0.00..30.23 mm], 18 um) / 0.2 mm / G2 (G, 18 um). Ports (mm): 1 PQ-G2 at (8.06, 9.07); 2 PQ-G2 at (29.02, 20.96). Vias: 12 G1-G2.

Cross-check exact2 / mlplane: scaled median 0.056 -> 0.015 -> 0.004 %, max 4.41 -> 1.18 -> 0.31 % (32 nodes: at 600 MHz); transfer median 1.088 -> 0.241 -> 0.045 %, max 3.20 -> 0.76 -> 0.08 % (32 nodes: at 3000 MHz).

    split      600 MHz | matrix  1.182 % = shift +0.035 % of the frequency, rest 0.152 % | transfer  0.241 % = shift +0.203 % of the frequency, rest 0.001 %
    split     3000 MHz | matrix  1.046 % = shift +0.049 % of the frequency, rest 0.152 % | transfer  0.760 % = shift +0.053 % of the frequency, rest 0.031 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | matrix 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.00 / 0.0 | 0.05 / 0.3 | 6.80 / 80.9 | 20.14 / 39.2 | 0.00 / 0.0 | 0.01 / 0.2 | 1.95 / 37.0 | 17.34 / 29.6 | 2.277 (1.847); 2.244 (1.820) | 208.6 (248.9); 206.5 (245.7) |
| liftb | 0.00 / 0.0 | 0.01 / 0.0 | 0.22 / 1.8 | 0.50 / 6.8 | 0.00 / 0.0 | 0.00 / 0.0 | 0.07 / 1.0 | 0.46 / 11.6 | 1.850 (1.847); 1.821 (1.820) | 254.7 (248.9); 251.3 (245.7) |

|Z12| between nets at 0.933, 10.3, 96.5, 1.07e+03 MHz, ohm: exact 3.47e-05, 0.000148, 0.00128, 0.0186; v040 4.64e-05, 0.00031, 0.00278, 0.0384; liftb 3.47e-05, 0.000159, 0.00134, 0.0191.

Read by the program as: 3 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2, 12 vias; P: PQ 590.8 mm2, 0 vias; Q: PQ 596.9 mm2, 0 vias. Warnings other than the four usual ones: none.

## over

G1 (G, 18 um) / 0.1 mm / P (P, 18 um) / 0.1 mm / Q (Q [0.00..20.15 x 0.00..30.23 mm], 18 um) / 0.1 mm / G2 (G, 18 um). Ports (mm): 1 P-G1 at (8.06, 9.07); 2 P-G1 at (29.02, 20.96); 3 Q-G2 at (14.11, 20.96). Vias: 12 G1-G2.

Cross-check exact2 / mlplane: scaled median 0.055 -> 0.015 -> 0.005 %, max 1.82 -> 0.49 -> 0.12 % (32 nodes: at 600 MHz); transfer median 0.003 -> 0.001 -> 0.000 %, max 6.49 -> 1.61 -> 0.31 % (32 nodes: at 3000 MHz); loop median 0.189 -> 0.057 -> 0.011 %, max 1.85 -> 0.50 -> 0.30 % (32 nodes: at 600 MHz).

    over      3000 MHz | matrix  0.426 % = shift +0.008 % of the frequency, rest 0.348 % | transfer  1.606 % = shift +0.013 % of the frequency, rest 1.342 % | loop  0.194 % = shift +0.003 % of the frequency, rest 0.188 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 18.35 / 18.3 | 18.34 / 18.4 | 17.91 / 45.2 | 36.57 / 69.4 | 18.90 / 19.6 | 13.86 / 15.0 | 14.91 / 58.2 | 33.58 / 66.4 | 6.350 (5.316) | 346.8 (306.9) |
| liftb | 18.35 / 18.3 | 18.36 / 18.5 | 19.60 / 56.7 | 13.87 / 28.5 | 8.05 / 15.2 | 6.23 / 6.5 | 5.43 / 150.5 | 14.26 / 42.1 | 5.854 (5.316) | 410.7 (306.9) |
| variant (pairr) | 18.35 / 18.3 | 18.36 / 18.6 | 19.60 / 56.8 | 13.67 / 28.5 | 4.03 / 6.0 | 5.91 / 5.9 | 5.20 / 150.5 | 14.06 / 45.9 | 5.425 (5.316) | 340.6 (306.9) |

|Z13| between nets at 0.933, 10.3, 96.5, 1.07e+03 MHz, ohm: exact 134, 12.1, 1.29, 0.12; v040 158, 14.3, 1.53, 0.131; liftb 158, 14.3, 1.53, 0.133; variant 158, 14.3, 1.53, 0.133.

|Z23| between nets at 0.933, 10.3, 96.5, 1.07e+03 MHz, ohm: exact 134, 12.1, 1.29, 0.157; v040 158, 14.3, 1.53, 0.193; liftb 158, 14.3, 1.53, 0.165; variant 158, 14.3, 1.53, 0.166.

Read by the program as: 4 layers, 3 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2, 12 vias; P: P 1218.1 mm2, 0 vias; Q: Q 609.1 mm2, 0 vias. Warnings other than the four usual ones: none.

## isle2

P (P, 18 um) / 0.1 mm / G1 (G [0.00..20.15 x 0.00..30.23 mm], 18 um) / 0.4 mm / G2 (G, 18 um). Ports (mm): 1 P-G1 at (8.06, 9.07); 2 P-G1 at (14.11, 20.96); 3 P-G2 at (29.02, 20.96). Vias: 6 G1-G2.

Cross-check exact2 / mlplane: scaled median 0.174 -> 0.053 -> 0.004 %, max 5.77 -> 1.18 -> 0.41 % (32 nodes: at 1500 MHz); transfer median 0.003 -> 0.000 -> 0.000 %, max 1.27 -> 0.17 -> 0.22 % (32 nodes: at 1500 MHz); loop median 0.247 -> 0.102 -> 0.051 %, max 2.97 -> 0.63 -> 0.23 % (32 nodes: at 1500 MHz).

    isle2     1500 MHz | matrix  1.181 % = shift +0.013 % of the frequency, rest 0.278 % | transfer  0.168 % = shift +0.009 % of the frequency, rest 0.007 % | loop  0.631 % = shift +0.017 % of the frequency, rest 0.062 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 19.30 / 19.3 | 19.20 / 19.3 | 16.73 / 87.7 | 254.94 / 589.6 | 45.41 / 101.0 | 113.10 / 117.0 | 129.63 / 234.8 | 210.20 / 1401.7 | 6.241 (4.778) | 609.3 (303.4) |
| liftb | 19.30 / 19.3 | 19.22 / 19.3 | 16.31 / 65.9 | 124.07 / 523.8 | 26.44 / 74.2 | 83.70 / 86.6 | 96.81 / 210.3 | 197.65 / 1260.5 | 4.696 (4.778) | 532.8 (303.4) |

Read by the program as: 3 layers, 3 ports, 0 parts; G: G1 609.1 mm2 + G2 1218.1 mm2, 6 vias; P: P 1218.1 mm2, 0 vias. Warnings other than the four usual ones: liftb: 적응형 메시 · 목표 변화 2%에서 안정되기 전에 세분화 한도 도달 · 결과 확인 필요.

## mixed

G1 (G, 18 um) / 0.1 mm er 4 tand 0.02 / P (P, 18 um) / 0.2 mm er 3 tand 0.002 / G2 (G, 18 um). Ports (mm): 1 P-G2 at (8.06, 9.07); 2 P-G2 at (29.02, 20.96). Vias: 12 G1-G2.

Cross-check exact2 / mlplane: scaled median 0.155 -> 0.039 -> 0.007 %, max 1.91 -> 0.43 -> 0.16 % (32 nodes: at 3000 MHz); transfer median 0.004 -> 0.001 -> 0.000 %, max 4.64 -> 0.98 -> 0.24 % (32 nodes: at 3000 MHz); loop median 0.203 -> 0.060 -> 0.013 %, max 7.59 -> 2.21 -> 0.41 % (32 nodes: at 600 MHz).

    mixed      600 MHz | matrix  0.144 % = shift +0.041 % of the frequency, rest 0.026 % | transfer  0.007 % = shift +0.009 % of the frequency, rest 0.000 % | loop  2.208 % = shift +0.035 % of the frequency, rest 0.023 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.00 / 0.0 | 0.09 / 0.6 | 19.06 / 76.9 | 14.66 / 21.5 | 18.09 / 19.5 | 15.27 / 15.4 | 23.05 / 124.2 | 16.89 / 29.8 | 6.353 (5.352) | 456.3 (544.8) |
| liftb | 0.00 / 0.0 | 0.01 / 0.0 | 0.16 / 1.2 | 2.40 / 38.9 | 1.02 / 1.9 | 1.78 / 1.9 | 1.11 / 6.0 | 2.78 / 31.1 | 5.359 (5.352) | 555.5 (544.8) |
| variant (gndc) | 0.00 / 0.0 | 0.01 / 0.0 | 0.25 / 1.4 | 2.51 / 5.1 | 1.02 / 1.9 | 1.78 / 1.9 | 1.19 / 6.4 | 1.30 / 7.9 | 5.359 (5.352) | 555.5 (544.8) |

Read by the program as: 3 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2, 12 vias; P: P 1218.1 mm2, 0 vias. Warnings other than the four usual ones: none.

## thick

G1 (G, 18 um) / 0.1 mm / P (P, 70 um) / 0.1 mm / G2 (G, 35 um). Ports (mm): 1 P-G2 at (8.06, 9.07); 2 P-G2 at (29.02, 20.96). Vias: 12 G1-G2.

Cross-check exact2 / mlplane: scaled median 0.089 -> 0.024 -> 0.004 %, max 1.92 -> 0.43 -> 0.12 % (32 nodes: at 3000 MHz); transfer median 0.002 -> 0.001 -> 0.000 %, max 5.09 -> 1.28 -> 0.24 % (32 nodes: at 3000 MHz); loop median 0.190 -> 0.056 -> 0.012 %, max 1.53 -> 0.39 -> 0.13 % (32 nodes: at 3000 MHz).

    thick     3000 MHz | matrix  0.432 % = shift +0.011 % of the frequency, rest 0.399 % | transfer  1.284 % = shift +0.005 % of the frequency, rest 1.270 % | loop  0.395 % = shift +0.007 % of the frequency, rest 0.382 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.00 / 0.0 | 0.01 / 0.0 | 1.25 / 6.9 | 1.90 / 24.7 | 3.58 / 5.0 | 2.68 / 2.7 | 2.88 / 4.5 | 1.41 / 22.8 | 2.763 (2.753) | 328.0 (354.8) |
| liftb | 0.00 / 0.0 | 0.00 / 0.0 | 0.11 / 0.6 | 0.30 / 3.8 | 0.19 / 0.3 | 0.26 / 0.3 | 0.20 / 1.0 | 0.48 / 2.7 | 2.756 (2.753) | 355.8 (354.8) |

Read by the program as: 3 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2, 12 vias; P: P 1218.1 mm2, 0 vias. Warnings other than the four usual ones: none.

## wide

G1 (G, 18 um) / 0.1 mm / P (P [10.08..30.23 x 7.66..22.57 mm], 18 um) / 0.2 mm / G2 (G, 18 um). Ports (mm): 1 P-G2 at (12.49, 10.08); 2 P-G2 at (27.81, 19.75). Vias: 12 G1-G2.

Cross-check exact2 / mlplane: scaled median 0.070 -> 0.007 -> 0.014 %, max 3.50 -> 0.72 -> 0.36 % (32 nodes: at 3000 MHz); transfer median 0.001 -> 0.000 -> 0.000 %, max 2.23 -> 0.53 -> 0.03 % (32 nodes: at 3000 MHz); loop median 0.415 -> 0.068 -> 0.052 %, max 16.89 -> 3.89 -> 0.55 % (32 nodes: at 3000 MHz).

    wide      3000 MHz | matrix  0.722 % = shift +0.048 % of the frequency, rest 0.149 % | transfer  0.533 % = shift +0.057 % of the frequency, rest 0.066 % | loop  3.889 % = shift +0.049 % of the frequency, rest 0.057 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.00 / 0.0 | 0.17 / 1.1 | 14.02 / 419.9 | 122.90 / 202.2 | 44.32 / 78.1 | 81.49 / 83.7 | 99.69 / 187.6 | 190.04 / 796.2 | 6.885 (5.885) | 1054.0 (571.5) |
| liftb | 0.00 / 0.0 | 0.00 / 0.0 | 0.01 / 0.8 | 0.60 / 5.2 | 3.38 / 5.0 | 1.53 / 1.7 | 0.70 / 2.0 | 1.10 / 22.4 | 5.762 (5.885) | 604.4 (571.5) |

Read by the program as: 3 layers, 2 ports, 0 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2, 12 vias; P: P 300.5 mm2, 0 vias. Warnings other than the four usual ones: none.

## caps

G1 (G, 18 um) / 0.1 mm / P (P, 18 um) / 0.1 mm / G2 (G, 18 um). Ports (mm): 1 P-G2 at (8.06, 9.07); 2 P-G2 at (29.02, 20.96). Vias: 12 G1-G2. Parts: 6 of (1e-07, 0.015, 4e-10) (F, ohm, H).

Cross-check exact2 / mlplane: scaled median 0.194 -> 0.055 -> 0.014 %, max 5.09 -> 1.19 -> 0.21 % (32 nodes: at 3000 MHz); transfer median 0.074 -> 0.024 -> 0.011 %, max 8.00 -> 1.97 -> 0.17 % (32 nodes: at 3000 MHz); loop median 0.180 -> 0.053 -> 0.014 %, max 4.13 -> 1.00 -> 0.35 % (32 nodes: at 3000 MHz).

    caps      3000 MHz | matrix  1.189 % = shift +0.047 % of the frequency, rest 0.596 % | transfer  1.967 % = shift +0.051 % of the frequency, rest 0.823 % | loop  1.002 % = shift +0.059 % of the frequency, rest 0.449 %

| | open 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | closed 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz | R mohm | L pH |
|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| v040 | 0.01 / 0.6 | 2.35 / 5.2 | 1.66 / 4.3 | 2.69 / 8.0 | 13.06 / 13.7 | 3.26 / 7.2 | 2.58 / 15.0 | 3.53 / 21.3 | 6.041 (5.318) | 274.2 (289.6) |
| liftb | 0.00 / 0.0 | 0.11 / 0.2 | 0.09 / 0.6 | 0.20 / 1.6 | 0.06 / 0.1 | 0.09 / 0.3 | 0.07 / 1.8 | 0.32 / 5.7 | 5.320 (5.318) | 290.1 (289.6) |

Read by the program as: 3 layers, 2 ports, 6 parts; G: G1 1218.1 mm2 + G2 1218.1 mm2, 12 vias; P: P 1218.1 mm2, 0 vias. Warnings other than the four usual ones: none.
