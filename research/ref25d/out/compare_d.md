### Case (d): power sheet between two GND sheets (ports P1-P3 to the lower, P4 to the upper GND)

Base: `out/series_d.npz` (analytic series); |Z - Zbase| / |Zbase| in percent, median / P90 / max.

| view | entries | median abs(Zbase), ohm | against the base | 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz |
|---|---|---|---|---|---|---|---|
| GND sheets not joined | self lower | 1.1e+02 / 3.5 / 0.41 / 1.2 | v0.4.0 uniform | 0.00034 / 0.0041 / 0.016 | 0.08 / 0.576 / 1.46 | 11.7 / 50.9 / 186 | 16.7 / 94.5 / 144 |
| GND sheets not joined | self lower | 1.1e+02 / 3.5 / 0.41 / 1.2 | v0.4.0 adaptive | 0.00035 / 0.0039 / 0.015 | 0.075 / 0.512 / 1.32 | 11.6 / 44.5 / 167 | 16.9 / 98.2 / 150 |
| GND sheets not joined | self lower | 1.1e+02 / 3.5 / 0.41 / 1.2 | v0.4.0 fine | 0.00035 / 0.0039 / 0.015 | 0.075 / 0.511 / 1.31 | 11.5 / 44.4 / 166 | 16.9 / 97.8 / 150 |
| GND sheets not joined | self lower | 1.1e+02 / 3.5 / 0.41 / 1.2 | v0.4.0, GND sheet Z = 0, uniform | 0.00069 / 0.019 / 0.054 | 0.474 / 2.94 / 5.36 | 59.3 / 198 / 900 | 52.7 / 58.4 / 70.8 |
| GND sheets not joined | self lower | 1.1e+02 / 3.5 / 0.41 / 1.2 | v0.4.0, GND sheet Z = 0, adaptive | 0.00067 / 0.019 / 0.053 | 0.472 / 2.91 / 5.29 | 59 / 195 / 887 | 52.1 / 57.7 / 68 |
| GND sheets not joined | self lower | 1.1e+02 / 3.5 / 0.41 / 1.2 | mlplane h 0.5 mm | 2.2e-06 / 3.9e-05 / 9.4e-05 | 0.00095 / 0.0058 / 0.0092 | 0.095 / 0.42 / 1.82 | 0.138 / 0.227 / 0.443 |
| GND sheets not joined | self lower | 1.1e+02 / 3.5 / 0.41 / 1.2 | mlplane h 1 mm | 7.4e-06 / 0.00013 / 0.00031 | 0.0031 / 0.019 / 0.031 | 0.321 / 1.4 / 6.09 | 0.447 / 0.754 / 1.57 |
| GND sheets not joined | self upper | 1.1e+02 / 3.5 / 0.37 / 1.4 | v0.4.0 uniform | 0.00034 / 0.0028 / 0.0056 | 0.046 / 0.232 / 0.354 | 7.55 / 20.5 / 69.8 | 11.8 / 34.9 / 73.1 |
| GND sheets not joined | self upper | 1.1e+02 / 3.5 / 0.37 / 1.4 | v0.4.0 adaptive | 0.00037 / 0.0027 / 0.0049 | 0.034 / 0.161 / 0.242 | 5.66 / 14.2 / 48.3 | 10.7 / 35.6 / 73.5 |
| GND sheets not joined | self upper | 1.1e+02 / 3.5 / 0.37 / 1.4 | v0.4.0 fine | 0.00037 / 0.0027 / 0.0049 | 0.034 / 0.161 / 0.242 | 5.66 / 14.2 / 48.2 | 10.7 / 35.2 / 73.3 |
| GND sheets not joined | self upper | 1.1e+02 / 3.5 / 0.37 / 1.4 | v0.4.0, GND sheet Z = 0, uniform | 0.00059 / 0.016 / 0.039 | 0.402 / 2.38 / 3.77 | 61.6 / 210 / 726 | 53.2 / 56.5 / 58.3 |
| GND sheets not joined | self upper | 1.1e+02 / 3.5 / 0.37 / 1.4 | v0.4.0, GND sheet Z = 0, adaptive | 0.00057 / 0.016 / 0.038 | 0.397 / 2.34 / 3.71 | 60.7 / 207 / 715 | 52.2 / 55.7 / 57.4 |
| GND sheets not joined | self upper | 1.1e+02 / 3.5 / 0.37 / 1.4 | mlplane h 0.5 mm | 2.2e-06 / 3.9e-05 / 9.4e-05 | 0.00096 / 0.0057 / 0.0091 | 0.143 / 0.506 / 1.75 | 0.124 / 0.162 / 0.238 |
| GND sheets not joined | self upper | 1.1e+02 / 3.5 / 0.37 / 1.4 | mlplane h 1 mm | 7.4e-06 / 0.00013 / 0.00031 | 0.0031 / 0.019 / 0.03 | 0.47 / 1.66 / 5.76 | 0.401 / 0.472 / 0.803 |
| GND sheets not joined | transfer lower | 1.1e+02 / 3.6 / 0.47 / 0.27 | v0.4.0 uniform | 4.2e-05 / 0.0015 / 0.0058 | 0.037 / 0.22 / 0.517 | 3.65 / 41 / 347 | 62 / 156 / 579 |
| GND sheets not joined | transfer lower | 1.1e+02 / 3.6 / 0.47 / 0.27 | v0.4.0 adaptive | 4.2e-05 / 0.0015 / 0.0058 | 0.037 / 0.22 / 0.517 | 3.65 / 41.1 / 347 | 61.9 / 156 / 578 |
| GND sheets not joined | transfer lower | 1.1e+02 / 3.6 / 0.47 / 0.27 | v0.4.0 fine | 4.2e-05 / 0.0015 / 0.0058 | 0.037 / 0.22 / 0.517 | 3.65 / 41.1 / 347 | 61.7 / 156 / 576 |
| GND sheets not joined | transfer lower | 1.1e+02 / 3.6 / 0.47 / 0.27 | v0.4.0, GND sheet Z = 0, uniform | 7.4e-05 / 0.002 / 0.0085 | 0.051 / 0.296 / 0.764 | 5.05 / 44.1 / 364 | 46.6 / 74.4 / 282 |
| GND sheets not joined | transfer lower | 1.1e+02 / 3.6 / 0.47 / 0.27 | v0.4.0, GND sheet Z = 0, adaptive | 7.4e-05 / 0.002 / 0.0085 | 0.051 / 0.296 / 0.764 | 5.05 / 44.1 / 364 | 46.5 / 74.3 / 281 |
| GND sheets not joined | transfer lower | 1.1e+02 / 3.6 / 0.47 / 0.27 | mlplane h 0.5 mm | 3e-09 / 8.4e-08 / 4.5e-07 | 1.1e-06 / 1.5e-05 / 4.2e-05 | 0.00023 / 0.01 / 0.039 | 0.022 / 0.063 / 0.142 |
| GND sheets not joined | transfer lower | 1.1e+02 / 3.6 / 0.47 / 0.27 | mlplane h 1 mm | 1.4e-08 / 2.5e-07 / 9.3e-07 | 5.8e-06 / 3.6e-05 / 8.5e-05 | 0.0004 / 0.011 / 0.04 | 0.029 / 0.09 / 0.147 |
| GND sheets not joined | transfer lower-upper | 4.4e-05 / 3.9e-05 / 2.5e-06 / 3.2e-07 | v0.4.0 uniform | 93.7 / 201 / 315 | 999 / 3.49e+03 / 5.52e+03 | 4.6e+04 / 1.3e+06 / 4.4e+06 | 2.7e+07 / 1.8e+09 / 6.4e+09 |
| GND sheets not joined | transfer lower-upper | 4.4e-05 / 3.9e-05 / 2.5e-06 / 3.2e-07 | v0.4.0 adaptive | 93.9 / 200 / 316 | 997 / 3.49e+03 / 5.54e+03 | 4.6e+04 / 1.3e+06 / 4.4e+06 | 2.8e+07 / 1.8e+09 / 6.4e+09 |
| GND sheets not joined | transfer lower-upper | 4.4e-05 / 3.9e-05 / 2.5e-06 / 3.2e-07 | v0.4.0 fine | 93.9 / 200 / 316 | 993 / 3.47e+03 / 5.54e+03 | 4.5e+04 / 1.3e+06 / 4.4e+06 | 2.8e+07 / 1.8e+09 / 6.4e+09 |
| GND sheets not joined | transfer lower-upper | 4.4e-05 / 3.9e-05 / 2.5e-06 / 3.2e-07 | v0.4.0, GND sheet Z = 0, uniform | 67.8 / 296 / 467 | 1.64e+03 / 5.6e+03 / 8.2e+03 | 1.1e+05 / 2.1e+06 / 6.1e+06 | 2.8e+07 / 1.4e+09 / 3.0e+09 |
| GND sheets not joined | transfer lower-upper | 4.4e-05 / 3.9e-05 / 2.5e-06 / 3.2e-07 | v0.4.0, GND sheet Z = 0, adaptive | 68.1 / 296 / 467 | 1.63e+03 / 5.6e+03 / 8.2e+03 | 1.1e+05 / 2.1e+06 / 6.1e+06 | 2.8e+07 / 1.4e+09 / 3.0e+09 |
| GND sheets not joined | transfer lower-upper | 4.4e-05 / 3.9e-05 / 2.5e-06 / 3.2e-07 | mlplane h 0.5 mm | 0.0047 / 0.011 / 0.012 | 0.0047 / 0.011 / 0.011 | 0.0048 / 0.0098 / 0.091 | 0.036 / 0.155 / 0.771 |
| GND sheets not joined | transfer lower-upper | 4.4e-05 / 3.9e-05 / 2.5e-06 / 3.2e-07 | mlplane h 1 mm | 0.021 / 0.12 / 0.12 | 0.021 / 0.119 / 0.12 | 0.02 / 0.107 / 0.34 | 0.047 / 0.2 / 1.08 |
| 6 stitching vias | self lower | 57 / 1.7 / 0.29 / 1.2 | v0.4.0 uniform | 0.00071 / 0.0093 / 0.031 | 0.203 / 1.33 / 3.21 | 18.4 / 52.9 / 165 | 26 / 114 / 311 |
| 6 stitching vias | self lower | 57 / 1.7 / 0.29 / 1.2 | v0.4.0 adaptive | 0.00073 / 0.009 / 0.028 | 0.191 / 1.18 / 2.86 | 16.8 / 47.2 / 147 | 25.7 / 122 / 330 |
| 6 stitching vias | self lower | 57 / 1.7 / 0.29 / 1.2 | v0.4.0 fine | 0.00073 / 0.009 / 0.028 | 0.191 / 1.18 / 2.86 | 16.8 / 47.1 / 147 | 25.9 / 122 / 328 |
| 6 stitching vias | self lower | 57 / 1.7 / 0.29 / 1.2 | v0.4.0, GND sheet Z = 0, uniform | 0.0015 / 0.04 / 0.111 | 1.04 / 6.55 / 12.4 | 65.5 / 225 / 780 | 50 / 85.3 / 123 |
| 6 stitching vias | self lower | 57 / 1.7 / 0.29 / 1.2 | v0.4.0, GND sheet Z = 0, adaptive | 0.0015 / 0.04 / 0.11 | 1.03 / 6.47 / 12.2 | 64.8 / 225 / 782 | 49.1 / 84.3 / 124 |
| 6 stitching vias | self lower | 57 / 1.7 / 0.29 / 1.2 | mlplane h 0.5 mm | 4.7e-06 / 8.5e-05 / 0.00021 | 0.0021 / 0.014 / 0.023 | 0.157 / 0.543 / 2.49 | 0.217 / 0.684 / 2.19 |
| 6 stitching vias | self lower | 57 / 1.7 / 0.29 / 1.2 | mlplane h 1 mm | 1.6e-05 / 0.00029 / 0.0007 | 0.007 / 0.046 / 0.078 | 0.509 / 1.78 / 8.19 | 0.713 / 2.32 / 7.04 |
| 6 stitching vias | self upper | 57 / 1.7 / 0.27 / 1.4 | v0.4.0 uniform | 0.00069 / 0.0073 / 0.016 | 0.153 / 0.873 / 1.41 | 14.7 / 42.4 / 128 | 22.7 / 77.2 / 161 |
| 6 stitching vias | self upper | 57 / 1.7 / 0.27 / 1.4 | v0.4.0 adaptive | 0.00075 / 0.0068 / 0.015 | 0.128 / 0.713 / 1.14 | 12.4 / 40.3 / 105 | 25.9 / 75.3 / 165 |
| 6 stitching vias | self upper | 57 / 1.7 / 0.27 / 1.4 | v0.4.0 fine | 0.00075 / 0.0068 / 0.015 | 0.128 / 0.713 / 1.14 | 12.4 / 40.3 / 105 | 25.9 / 74.6 / 165 |
| 6 stitching vias | self upper | 57 / 1.7 / 0.27 / 1.4 | v0.4.0, GND sheet Z = 0, uniform | 0.0014 / 0.036 / 0.09 | 0.938 / 5.82 / 9.55 | 72.1 / 231 / 848 | 46.9 / 66.9 / 80 |
| 6 stitching vias | self upper | 57 / 1.7 / 0.27 / 1.4 | v0.4.0, GND sheet Z = 0, adaptive | 0.0013 / 0.036 / 0.089 | 0.926 / 5.75 / 9.43 | 71.2 / 228 / 837 | 46.4 / 67.4 / 79.5 |
| 6 stitching vias | self upper | 57 / 1.7 / 0.27 / 1.4 | mlplane h 0.5 mm | 4.7e-06 / 8.4e-05 / 0.0002 | 0.0021 / 0.013 / 0.022 | 0.176 / 0.577 / 2.47 | 0.162 / 0.426 / 1.95 |
| 6 stitching vias | self upper | 57 / 1.7 / 0.27 / 1.4 | mlplane h 1 mm | 1.6e-05 / 0.00028 / 0.00067 | 0.0069 / 0.043 / 0.072 | 0.579 / 1.9 / 8.16 | 0.504 / 1.39 / 6.23 |
| 6 stitching vias | transfer lower | 57 / 1.8 / 0.21 / 0.35 | v0.4.0 uniform | 4.2e-05 / 0.0016 / 0.0093 | 0.04 / 0.306 / 0.86 | 4.86 / 97.4 / 773 | 114 / 380 / 2.77e+03 |
| 6 stitching vias | transfer lower | 57 / 1.8 / 0.21 / 0.35 | v0.4.0 adaptive | 4e-05 / 0.0015 / 0.009 | 0.037 / 0.294 / 0.837 | 4.71 / 95.4 / 765 | 117 / 322 / 2.34e+03 |
| 6 stitching vias | transfer lower | 57 / 1.8 / 0.21 / 0.35 | v0.4.0 fine | 4e-05 / 0.0015 / 0.009 | 0.037 / 0.294 / 0.837 | 4.71 / 95.4 / 765 | 117 / 326 / 2.37e+03 |
| 6 stitching vias | transfer lower | 57 / 1.8 / 0.21 / 0.35 | v0.4.0, GND sheet Z = 0, uniform | 0.00012 / 0.0032 / 0.014 | 0.079 / 0.517 / 1.32 | 8.5 / 107 / 890 | 67.8 / 143 / 217 |
| 6 stitching vias | transfer lower | 57 / 1.8 / 0.21 / 0.35 | v0.4.0, GND sheet Z = 0, adaptive | 0.00012 / 0.0032 / 0.014 | 0.079 / 0.517 / 1.33 | 8.5 / 107 / 890 | 67.8 / 143 / 217 |
| 6 stitching vias | transfer lower | 57 / 1.8 / 0.21 / 0.35 | mlplane h 0.5 mm | 2.1e-07 / 5.8e-06 / 1.8e-05 | 0.00014 / 0.00087 / 0.0017 | 0.017 / 0.476 / 6.2 | 0.182 / 1 / 2.01 |
| 6 stitching vias | transfer lower | 57 / 1.8 / 0.21 / 0.35 | mlplane h 1 mm | 7e-07 / 1.9e-05 / 6e-05 | 0.00047 / 0.0028 / 0.0057 | 0.056 / 1.54 / 20.2 | 0.535 / 3.29 / 6.35 |
| 6 stitching vias | transfer lower-upper | 57 / 1.8 / 0.24 / 0.19 | v0.4.0 uniform | 6.4e-05 / 0.0026 / 0.0087 | 0.064 / 0.381 / 0.791 | 5.98 / 50.8 / 98.3 | 129 / 634 / 1.7e+03 |
| 6 stitching vias | transfer lower-upper | 57 / 1.8 / 0.24 / 0.19 | v0.4.0 adaptive | 6.2e-05 / 0.0025 / 0.0086 | 0.062 / 0.367 / 0.774 | 5.85 / 50.1 / 98.2 | 130 / 611 / 1.15e+03 |
| 6 stitching vias | transfer lower-upper | 57 / 1.8 / 0.24 / 0.19 | v0.4.0 fine | 6.2e-05 / 0.0025 / 0.0086 | 0.062 / 0.368 / 0.774 | 5.85 / 50.2 / 98.2 | 130 / 610 / 1.14e+03 |
| 6 stitching vias | transfer lower-upper | 57 / 1.8 / 0.24 / 0.19 | v0.4.0, GND sheet Z = 0, uniform | 0.00019 / 0.0051 / 0.016 | 0.124 / 0.745 / 1.46 | 11.2 / 68.6 / 99.4 | 106 / 265 / 1.05e+03 |
| 6 stitching vias | transfer lower-upper | 57 / 1.8 / 0.24 / 0.19 | v0.4.0, GND sheet Z = 0, adaptive | 0.00019 / 0.0051 / 0.016 | 0.124 / 0.745 / 1.46 | 11.2 / 68.6 / 99.4 | 106 / 264 / 1.06e+03 |
| 6 stitching vias | transfer lower-upper | 57 / 1.8 / 0.24 / 0.19 | mlplane h 0.5 mm | 2.3e-07 / 6.3e-06 / 1.7e-05 | 0.00016 / 0.00093 / 0.0015 | 0.016 / 0.24 / 3.1 | 0.334 / 1.09 / 1.43 |
| 6 stitching vias | transfer lower-upper | 57 / 1.8 / 0.24 / 0.19 | mlplane h 1 mm | 7.3e-07 / 2.1e-05 / 5.4e-05 | 0.00051 / 0.003 / 0.005 | 0.051 / 0.783 / 10.3 | 1.16 / 3.56 / 4.65 |
| 6 stitching vias, P3 closed on 1 mohm | self lower | 0.0057 / 0.063 / 0.46 / 1.3 | v0.4.0 uniform | 14.1 / 15.5 / 15.5 | 7 / 7.76 / 8.09 | 20.3 / 91.2 / 209 | 33.9 / 148 / 370 |
| 6 stitching vias, P3 closed on 1 mohm | self lower | 0.0057 / 0.063 / 0.46 / 1.3 | v0.4.0 adaptive | 14.7 / 16.2 / 16.2 | 6.34 / 7.19 / 7.6 | 19.1 / 91.5 / 198 | 35.6 / 114 / 391 |
| 6 stitching vias, P3 closed on 1 mohm | self lower | 0.0057 / 0.063 / 0.46 / 1.3 | v0.4.0 fine | 14.7 / 16.2 / 16.3 | 6.32 / 7.17 / 7.59 | 19.1 / 91.2 / 197 | 35.4 / 114 / 389 |
| 6 stitching vias, P3 closed on 1 mohm | self lower | 0.0057 / 0.063 / 0.46 / 1.3 | v0.4.0, GND sheet Z = 0, uniform | 25.6 / 47.2 / 50 | 50.2 / 51.1 / 51.7 | 69.3 / 492 / 3.87e+03 | 49.9 / 85 / 107 |
| 6 stitching vias, P3 closed on 1 mohm | self lower | 0.0057 / 0.063 / 0.46 / 1.3 | v0.4.0, GND sheet Z = 0, adaptive | 25.3 / 46.8 / 49.6 | 49.9 / 50.8 / 51.3 | 69 / 496 / 3.81e+03 | 48.8 / 84.7 / 107 |
| 6 stitching vias, P3 closed on 1 mohm | self lower | 0.0057 / 0.063 / 0.46 / 1.3 | mlplane h 0.5 mm | 0.09 / 0.106 / 0.109 | 0.111 / 0.116 / 0.121 | 0.173 / 1.1 / 2.08 | 0.255 / 0.964 / 2.65 |
| 6 stitching vias, P3 closed on 1 mohm | self lower | 0.0057 / 0.063 / 0.46 / 1.3 | mlplane h 1 mm | 0.298 / 0.351 / 0.36 | 0.365 / 0.382 / 0.397 | 0.565 / 3.64 / 6.79 | 0.851 / 3.34 / 8.38 |
| 6 stitching vias, P3 closed on 1 mohm | self upper | 0.0054 / 0.065 / 0.42 / 1.3 | v0.4.0 uniform | 15.5 / 15.9 / 15.9 | 12.4 / 12.8 / 12.9 | 13.3 / 30.5 / 83.7 | 24.7 / 88.9 / 115 |
| 6 stitching vias, P3 closed on 1 mohm | self upper | 0.0054 / 0.065 / 0.42 / 1.3 | v0.4.0 adaptive | 16.2 / 16.7 / 16.7 | 11.7 / 12.1 / 12.2 | 12.4 / 29.6 / 84.3 | 23.9 / 72.8 / 117 |
| 6 stitching vias, P3 closed on 1 mohm | self upper | 0.0054 / 0.065 / 0.42 / 1.3 | v0.4.0 fine | 16.2 / 16.7 / 16.7 | 11.7 / 12.1 / 12.2 | 12.3 / 29.5 / 84.1 | 23.9 / 73.5 / 117 |
| 6 stitching vias, P3 closed on 1 mohm | self upper | 0.0054 / 0.065 / 0.42 / 1.3 | v0.4.0, GND sheet Z = 0, uniform | 32.9 / 56.9 / 58.9 | 60 / 60.5 / 61.2 | 72.6 / 380 / 3.93e+03 | 46.5 / 69.1 / 94.9 |
| 6 stitching vias, P3 closed on 1 mohm | self upper | 0.0054 / 0.065 / 0.42 / 1.3 | v0.4.0, GND sheet Z = 0, adaptive | 32.6 / 56.6 / 58.6 | 59.8 / 60.2 / 60.9 | 72.1 / 379 / 3.88e+03 | 45.7 / 68.9 / 95 |
| 6 stitching vias, P3 closed on 1 mohm | self upper | 0.0054 / 0.065 / 0.42 / 1.3 | mlplane h 0.5 mm | 0.104 / 0.121 / 0.122 | 0.125 / 0.131 / 0.137 | 0.223 / 0.863 / 1.7 | 0.154 / 0.575 / 2.62 |
| 6 stitching vias, P3 closed on 1 mohm | self upper | 0.0054 / 0.065 / 0.42 / 1.3 | mlplane h 1 mm | 0.338 / 0.394 / 0.399 | 0.407 / 0.428 / 0.445 | 0.728 / 2.76 / 5.39 | 0.509 / 1.93 / 8.29 |
| 6 stitching vias, P3 closed on 1 mohm | transfer | 0.0031 / 0.027 / 0.22 / 0.24 | v0.4.0 uniform | 13.7 / 17.6 / 17.7 | 4.74 / 6.22 / 6.9 | 13.7 / 50.5 / 89.9 | 134 / 634 / 3.34e+03 |
| 6 stitching vias, P3 closed on 1 mohm | transfer | 0.0031 / 0.027 / 0.22 / 0.24 | v0.4.0 adaptive | 13.6 / 17.4 / 17.5 | 4.92 / 6.35 / 7 | 13.6 / 51.1 / 90.2 | 135 / 608 / 3.07e+03 |
| 6 stitching vias, P3 closed on 1 mohm | transfer | 0.0031 / 0.027 / 0.22 / 0.24 | v0.4.0 fine | 13.6 / 17.4 / 17.5 | 4.89 / 6.32 / 6.98 | 13.5 / 50.7 / 90 | 136 / 607 / 3.09e+03 |
| 6 stitching vias, P3 closed on 1 mohm | transfer | 0.0031 / 0.027 / 0.22 / 0.24 | v0.4.0, GND sheet Z = 0, uniform | 22.7 / 48.1 / 55.2 | 53.4 / 57.9 / 60.3 | 66.9 / 208 / 833 | 102 / 260 / 719 |
| 6 stitching vias, P3 closed on 1 mohm | transfer | 0.0031 / 0.027 / 0.22 / 0.24 | v0.4.0, GND sheet Z = 0, adaptive | 22.8 / 48.2 / 55.3 | 53.5 / 58 / 60.4 | 67 / 206 / 822 | 102 / 261 / 719 |
| 6 stitching vias, P3 closed on 1 mohm | transfer | 0.0031 / 0.027 / 0.22 / 0.24 | mlplane h 0.5 mm | 0.09 / 0.121 / 0.133 | 0.132 / 0.145 / 0.158 | 0.178 / 0.686 / 1.66 | 0.301 / 1.18 / 2.81 |
| 6 stitching vias, P3 closed on 1 mohm | transfer | 0.0031 / 0.027 / 0.22 / 0.24 | mlplane h 1 mm | 0.29 / 0.39 / 0.429 | 0.428 / 0.467 / 0.51 | 0.575 / 2.22 / 5.27 | 1.02 / 3.8 / 8.87 |

Lumped readings at the first port of each self group (base value, then each as a ratio to it):

| view | port | quantity | base | v0.4.0 uniform | v0.4.0 adaptive | v0.4.0 fine | v0.4.0, GND sheet Z = 0, uniform | v0.4.0, GND sheet Z = 0, adaptive | mlplane h 0.5 mm |
|---|---|---|---|---|---|---|---|---|---|
| GND sheets not joined | P1 | C from Im Z at 100 kHz, nF | 1.4172 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| GND sheets not joined | P1 | Re Z at 100 kHz, mohm | 22462 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| GND sheets not joined | P1 | L from Im Z at 10 MHz, pH | -1.8711e+05 | 1.0002 | 1.0001 | 1.0001 | 1.0005 | 1.0005 | 1.0000 |
| GND sheets not joined | P1 | largest abs(Z) above 100 MHz, ohm | 3.7774 | 0.6544 | 0.6652 | 0.6642 | 0.4859 | 0.4869 | 1.0000 |
| GND sheets not joined | P1 | frequency of that peak, MHz | 901.14 | 3.3291 | 3.3291 | 3.3291 | 1.0000 | 1.0000 | 1.0000 |
| GND sheets not joined | P4 | C from Im Z at 100 kHz, nF | 1.4172 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| GND sheets not joined | P4 | Re Z at 100 kHz, mohm | 22462 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| GND sheets not joined | P4 | L from Im Z at 10 MHz, pH | -1.8716e+05 | 1.0000 | 1.0000 | 1.0000 | 1.0004 | 1.0004 | 1.0000 |
| GND sheets not joined | P4 | largest abs(Z) above 100 MHz, ohm | 2.6805 | 0.8623 | 0.8742 | 0.8728 | 0.4884 | 0.4909 | 1.0005 |
| GND sheets not joined | P4 | frequency of that peak, MHz | 1791.7 | 1.5812 | 1.5812 | 1.5812 | 1.0000 | 1.0000 | 1.0000 |
| 6 stitching vias | P1 | C from Im Z at 100 kHz, nF | 2.8345 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 6 stitching vias | P1 | Re Z at 100 kHz, mohm | 11233 | 1.0000 | 1.0000 | 1.0000 | 0.9999 | 0.9999 | 1.0000 |
| 6 stitching vias | P1 | L from Im Z at 10 MHz, pH | -93455 | 1.0003 | 1.0003 | 1.0003 | 1.0011 | 1.0011 | 1.0000 |
| 6 stitching vias | P1 | largest abs(Z) above 100 MHz, ohm | 3.4074 | 0.6621 | 0.6660 | 0.6657 | 0.5540 | 0.5552 | 1.0021 |
| 6 stitching vias | P1 | frequency of that peak, MHz | 1897.3 | 0.4750 | 0.4750 | 0.4750 | 0.4750 | 0.4750 | 1.0000 |
| 6 stitching vias | P4 | C from Im Z at 100 kHz, nF | 2.8345 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 6 stitching vias | P4 | Re Z at 100 kHz, mohm | 11232 | 1.0000 | 1.0000 | 1.0000 | 0.9999 | 1.0000 | 1.0000 |
| 6 stitching vias | P4 | L from Im Z at 10 MHz, pH | -93500 | 1.0002 | 1.0001 | 1.0001 | 1.0009 | 1.0009 | 1.0000 |
| 6 stitching vias | P4 | largest abs(Z) above 100 MHz, ohm | 2.2282 | 1.0528 | 1.0696 | 1.0679 | 0.6011 | 0.6041 | 1.0008 |
| 6 stitching vias | P4 | frequency of that peak, MHz | 1791.7 | 1.5812 | 1.5812 | 1.5812 | 1.0000 | 1.0000 | 1.0000 |
| 6 stitching vias, P3 closed on 1 mohm | P1 | C from Im Z at 100 kHz, nF | -8.2257e+06 | 1.0785 | 1.0703 | 1.0700 | 2.0672 | 2.0524 | 0.9989 |
| 6 stitching vias, P3 closed on 1 mohm | P1 | Re Z at 100 kHz, mohm | 5.2142 | 1.1552 | 1.1625 | 1.1628 | 0.7968 | 0.8011 | 1.0009 |
| 6 stitching vias, P3 closed on 1 mohm | P1 | L from Im Z at 10 MHz, pH | 307.69 | 0.9270 | 0.9341 | 0.9344 | 0.4842 | 0.4877 | 1.0011 |
| 6 stitching vias, P3 closed on 1 mohm | P1 | largest abs(Z) above 100 MHz, ohm | 3.2373 | 0.8451 | 0.8404 | 0.8416 | 0.9341 | 0.9362 | 1.0023 |
| 6 stitching vias, P3 closed on 1 mohm | P1 | frequency of that peak, MHz | 1897.3 | 0.1347 | 0.1347 | 0.1347 | 0.5030 | 0.5030 | 1.0000 |
| 6 stitching vias, P3 closed on 1 mohm | P4 | C from Im Z at 100 kHz, nF | -7.8151e+06 | 1.1478 | 1.1378 | 1.1376 | 2.5278 | 2.5111 | 0.9988 |
| 6 stitching vias, P3 closed on 1 mohm | P4 | Re Z at 100 kHz, mohm | 5.0345 | 1.1593 | 1.1673 | 1.1674 | 0.7413 | 0.7449 | 1.0010 |
| 6 stitching vias, P3 closed on 1 mohm | P4 | L from Im Z at 10 MHz, pH | 323.91 | 0.8713 | 0.8789 | 0.8791 | 0.3959 | 0.3986 | 1.0012 |
| 6 stitching vias, P3 closed on 1 mohm | P4 | largest abs(Z) above 100 MHz, ohm | 3.4873 | 0.9528 | 0.9526 | 0.9541 | 0.6037 | 0.5947 | 0.9917 |
| 6 stitching vias, P3 closed on 1 mohm | P4 | frequency of that peak, MHz | 255.62 | 1.0000 | 1.0000 | 1.0000 | 1.4101 | 1.4101 | 1.0000 |

