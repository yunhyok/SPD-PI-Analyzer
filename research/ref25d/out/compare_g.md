### Case (g): one rail on two sheets (P above, Q below the GND sheet), joined by two vias

Base: `out/series_g.npz` (analytic series); |Z - Zbase| / |Zbase| in percent, median / P90 / max.

| view | entries | median abs(Zbase), ohm | against the base | 0.1-10 MHz | 10-100 MHz | 0.1-1 GHz | 1-3 GHz |
|---|---|---|---|---|---|---|---|
| sheets not joined | self | 1.1e+02 / 3.5 / 0.41 / 1.2 | v0.4.0 uniform | 0.00073 / 0.0075 / 0.018 | 0.157 / 1.02 / 1.71 | 16.3 / 71 / 345 | 24.5 / 37.9 / 79.3 |
| sheets not joined | self | 1.1e+02 / 3.5 / 0.41 / 1.2 | v0.4.0 adaptive | 0.00076 / 0.008 / 0.018 | 0.168 / 1.05 / 1.69 | 17.5 / 76.5 / 342 | 26.3 / 42.4 / 88.3 |
| sheets not joined | self | 1.1e+02 / 3.5 / 0.41 / 1.2 | v0.4.0 fine | 0.00076 / 0.008 / 0.018 | 0.169 / 1.06 / 1.7 | 17.5 / 76.7 / 343 | 26.3 / 42.3 / 87.8 |
| sheets not joined | self | 1.1e+02 / 3.5 / 0.41 / 1.2 | v0.4.0, GND sheet Z = 0, uniform | 1.9e-05 / 0.00039 / 0.0013 | 0.0076 / 0.066 / 0.131 | 0.787 / 3.66 / 24.4 | 1.57 / 3.73 / 5.78 |
| sheets not joined | self | 1.1e+02 / 3.5 / 0.41 / 1.2 | v0.4.0, GND sheet Z = 0, adaptive | 1.9e-06 / 3.5e-05 / 0.00011 | 0.00075 / 0.0061 / 0.011 | 0.122 / 0.411 / 2.18 | 0.464 / 1.48 / 3.86 |
| sheets not joined | self | 1.1e+02 / 3.5 / 0.41 / 1.2 | mlplane h 0.5 mm | 2.2e-06 / 3.9e-05 / 9.3e-05 | 0.00095 / 0.0058 / 0.0093 | 0.096 / 0.422 / 1.82 | 0.14 / 0.232 / 0.469 |
| sheets not joined | self | 1.1e+02 / 3.5 / 0.41 / 1.2 | mlplane h 1 mm | 9.6e-08 / 1.7e-06 / 5.7e-06 | 3.9e-05 / 0.00025 / 0.00057 | 0.007 / 0.023 / 0.084 | 0.018 / 0.051 / 0.108 |
| sheets not joined | transfer same sheet | 1.1e+02 / 3.6 / 0.44 / 0.35 | v0.4.0 uniform | 1.5e-05 / 0.00016 / 0.00072 | 0.0032 / 0.026 / 0.064 | 0.26 / 2.29 / 25.7 | 2.9 / 10.7 / 17.8 |
| sheets not joined | transfer same sheet | 1.1e+02 / 3.6 / 0.44 / 0.35 | v0.4.0 adaptive | 1.5e-05 / 0.00016 / 0.00072 | 0.0032 / 0.026 / 0.063 | 0.261 / 2.28 / 25.7 | 2.51 / 10.3 / 16.9 |
| sheets not joined | transfer same sheet | 1.1e+02 / 3.6 / 0.44 / 0.35 | v0.4.0 fine | 1.5e-05 / 0.00016 / 0.00071 | 0.0032 / 0.026 / 0.063 | 0.23 / 2.27 / 25.6 | 1.94 / 9.77 / 15.8 |
| sheets not joined | transfer same sheet | 1.1e+02 / 3.6 / 0.44 / 0.35 | v0.4.0, GND sheet Z = 0, uniform | 3.5e-08 / 6.2e-07 / 1.6e-06 | 1.5e-05 / 8.8e-05 / 0.00015 | 0.00095 / 0.144 / 0.429 | 0.98 / 3.09 / 7.76 |
| sheets not joined | transfer same sheet | 1.1e+02 / 3.6 / 0.44 / 0.35 | v0.4.0, GND sheet Z = 0, adaptive | 1e-07 / 1.7e-06 / 5.1e-06 | 4.2e-05 / 0.00025 / 0.00047 | 0.0036 / 0.112 / 0.301 | 0.628 / 2.21 / 6.56 |
| sheets not joined | transfer same sheet | 1.1e+02 / 3.6 / 0.44 / 0.35 | mlplane h 0.5 mm | 2.2e-09 / 3.6e-08 / 1.6e-07 | 8.8e-07 / 6.2e-06 / 1.5e-05 | 0.00013 / 0.0077 / 0.027 | 0.01 / 0.035 / 0.069 |
| sheets not joined | transfer same sheet | 1.1e+02 / 3.6 / 0.44 / 0.35 | mlplane h 1 mm | 7e-09 / 1.2e-07 / 3.5e-07 | 2.9e-06 / 1.8e-05 / 3.1e-05 | 0.00026 / 0.0093 / 0.026 | 0.023 / 0.104 / 0.276 |
| sheets not joined | transfer other sheet | 8.9e-05 / 6.7e-05 / 1.7e-05 / 6.8e-07 | v0.4.0 uniform | 100 / 125 / 126 | 103 / 317 / 852 | 1.09e+03 / 1.7e+04 / 2.4e+04 | 2.5e+05 / 2.3e+07 / 1.3e+08 |
| sheets not joined | transfer other sheet | 8.9e-05 / 6.7e-05 / 1.7e-05 / 6.8e-07 | v0.4.0 adaptive | 100 / 125 / 126 | 106 / 318 / 857 | 1.1e+03 / 1.7e+04 / 2.4e+04 | 3.0e+05 / 2.3e+07 / 1.4e+08 |
| sheets not joined | transfer other sheet | 8.9e-05 / 6.7e-05 / 1.7e-05 / 6.8e-07 | v0.4.0 fine | 100 / 125 / 126 | 106 / 318 / 854 | 1.09e+03 / 1.7e+04 / 2.4e+04 | 3.0e+05 / 2.3e+07 / 1.4e+08 |
| sheets not joined | transfer other sheet | 8.9e-05 / 6.7e-05 / 1.7e-05 / 6.8e-07 | v0.4.0, GND sheet Z = 0, uniform | 100 / 100 / 100 | 100 / 100 / 100 | 100 / 100 / 100 | 100 / 101 / 143 |
| sheets not joined | transfer other sheet | 8.9e-05 / 6.7e-05 / 1.7e-05 / 6.8e-07 | v0.4.0, GND sheet Z = 0, adaptive | 100 / 100 / 100 | 100 / 100 / 100 | 100 / 100 / 100 | 100 / 101 / 143 |
| sheets not joined | transfer other sheet | 8.9e-05 / 6.7e-05 / 1.7e-05 / 6.8e-07 | mlplane h 0.5 mm | 0.0015 / 0.0029 / 0.0029 | 0.0013 / 0.0029 / 0.0029 | 0.0025 / 0.0072 / 0.032 | 0.018 / 0.057 / 0.225 |
| sheets not joined | transfer other sheet | 8.9e-05 / 6.7e-05 / 1.7e-05 / 6.8e-07 | mlplane h 1 mm | 0.0068 / 0.0077 / 0.0077 | 0.0067 / 0.0076 / 0.0077 | 0.0058 / 0.011 / 0.046 | 0.028 / 0.247 / 0.747 |
| 2 vias | self | 57 / 1.7 / 0.31 / 1.2 | v0.4.0 uniform | 0.0019 / 0.016 / 0.035 | 0.29 / 2.11 / 3.63 | 18.5 / 69.2 / 208 | 24.6 / 40.1 / 79.1 |
| 2 vias | self | 57 / 1.7 / 0.31 / 1.2 | v0.4.0 adaptive | 0.002 / 0.018 / 0.037 | 0.333 / 2.26 / 3.94 | 19.6 / 67.7 / 224 | 25.8 / 44.8 / 97.5 |
| 2 vias | self | 57 / 1.7 / 0.31 / 1.2 | v0.4.0 fine | 0.002 / 0.018 / 0.037 | 0.333 / 2.26 / 3.95 | 19.6 / 67.5 / 224 | 25.7 / 44.6 / 97.3 |
| 2 vias | self | 57 / 1.7 / 0.31 / 1.2 | v0.4.0, GND sheet Z = 0, uniform | 0.00046 / 0.0034 / 0.008 | 0.045 / 0.275 / 0.601 | 4.2 / 27.9 / 79.8 | 1.79 / 4.29 / 15.4 |
| 2 vias | self | 57 / 1.7 / 0.31 / 1.2 | v0.4.0, GND sheet Z = 0, adaptive | 0.00054 / 0.0033 / 0.0066 | 0.012 / 0.021 / 0.024 | 0.238 / 1.09 / 1.96 | 0.512 / 1.34 / 2.1 |
| 2 vias | self | 57 / 1.7 / 0.31 / 1.2 | mlplane h 0.5 mm | 5.2e-06 / 9.8e-05 / 0.00024 | 0.0025 / 0.017 / 0.029 | 0.219 / 1.15 / 2.11 | 0.153 / 0.34 / 1.09 |
| 2 vias | self | 57 / 1.7 / 0.31 / 1.2 | mlplane h 1 mm | 2.2e-07 / 4.2e-06 / 1.4e-05 | 0.00011 / 0.00071 / 0.0017 | 0.01 / 0.043 / 0.077 | 0.02 / 0.043 / 0.113 |
| 2 vias | transfer same sheet | 57 / 1.8 / 0.31 / 0.37 | v0.4.0 uniform | 0.00047 / 0.0033 / 0.0061 | 0.037 / 0.185 / 0.357 | 2.95 / 29.7 / 63.9 | 3.54 / 9.68 / 16.8 |
| 2 vias | transfer same sheet | 57 / 1.8 / 0.31 / 0.37 | v0.4.0 adaptive | 0.00051 / 0.0033 / 0.0054 | 0.02 / 0.076 / 0.162 | 0.344 / 2.33 / 11.3 | 2.23 / 8.62 / 14.8 |
| 2 vias | transfer same sheet | 57 / 1.8 / 0.31 / 0.37 | v0.4.0 fine | 0.00051 / 0.0033 / 0.0054 | 0.02 / 0.077 / 0.163 | 0.308 / 2.48 / 11.9 | 2.1 / 8.15 / 14.1 |
| 2 vias | transfer same sheet | 57 / 1.8 / 0.31 / 0.37 | v0.4.0, GND sheet Z = 0, uniform | 0.00051 / 0.0034 / 0.0058 | 0.03 / 0.138 / 0.223 | 2.4 / 25.3 / 64 | 1.4 / 5.2 / 8.11 |
| 2 vias | transfer same sheet | 57 / 1.8 / 0.31 / 0.37 | v0.4.0, GND sheet Z = 0, adaptive | 0.00055 / 0.0035 / 0.0055 | 0.016 / 0.026 / 0.029 | 0.122 / 0.893 / 2.05 | 0.729 / 2.11 / 4.08 |
| 2 vias | transfer same sheet | 57 / 1.8 / 0.31 / 0.37 | mlplane h 0.5 mm | 7.4e-07 / 2.1e-05 / 5.1e-05 | 0.00052 / 0.0033 / 0.0054 | 0.077 / 0.85 / 1.87 | 0.027 / 0.262 / 0.471 |
| 2 vias | transfer same sheet | 57 / 1.8 / 0.31 / 0.37 | mlplane h 1 mm | 2e-08 / 6.7e-07 / 1.7e-06 | 1.7e-05 / 0.00011 / 0.00017 | 0.0041 / 0.032 / 0.07 | 0.032 / 0.096 / 0.171 |
| 2 vias | transfer other sheet | 57 / 1.8 / 0.38 / 0.11 | v0.4.0 uniform | 0.00036 / 0.0027 / 0.0077 | 0.025 / 0.118 / 0.208 | 1.52 / 15.2 / 69 | 4.46 / 32.8 / 90.2 |
| 2 vias | transfer other sheet | 57 / 1.8 / 0.38 / 0.11 | v0.4.0 adaptive | 0.00039 / 0.0027 / 0.0075 | 0.0094 / 0.026 / 0.037 | 0.149 / 1.01 / 16.6 | 1.93 / 29.9 / 91.2 |
| 2 vias | transfer other sheet | 57 / 1.8 / 0.38 / 0.11 | v0.4.0 fine | 0.00039 / 0.0027 / 0.0075 | 0.0094 / 0.026 / 0.038 | 0.13 / 0.928 / 16.3 | 1.58 / 28.9 / 91.6 |
| 2 vias | transfer other sheet | 57 / 1.8 / 0.38 / 0.11 | v0.4.0, GND sheet Z = 0, uniform | 0.00035 / 0.0027 / 0.0077 | 0.027 / 0.127 / 0.208 | 1.56 / 15.3 / 69 | 3.1 / 9.17 / 18.1 |
| 2 vias | transfer other sheet | 57 / 1.8 / 0.38 / 0.11 | v0.4.0, GND sheet Z = 0, adaptive | 0.00038 / 0.0027 / 0.0075 | 0.0094 / 0.027 / 0.036 | 0.076 / 0.457 / 1.42 | 0.718 / 3.72 / 21.1 |
| 2 vias | transfer other sheet | 57 / 1.8 / 0.38 / 0.11 | mlplane h 0.5 mm | 7.3e-07 / 2.1e-05 / 5.2e-05 | 0.00051 / 0.0031 / 0.0049 | 0.049 / 0.433 / 1.5 | 0.148 / 0.372 / 0.618 |
| 2 vias | transfer other sheet | 57 / 1.8 / 0.38 / 0.11 | mlplane h 1 mm | 4e-08 / 9.1e-07 / 2.4e-06 | 2.3e-05 / 0.00014 / 0.00023 | 0.0026 / 0.022 / 0.054 | 0.036 / 0.191 / 0.456 |
| 2 vias, P3 closed on 1 mohm | self upper sheet | 0.0056 / 0.062 / 0.49 / 1.4 | v0.4.0 uniform | 31.4 / 32.8 / 32.8 | 19.6 / 21.1 / 22.3 | 24.1 / 73 / 150 | 23 / 52.7 / 84.5 |
| 2 vias, P3 closed on 1 mohm | self upper sheet | 0.0056 / 0.062 / 0.49 / 1.4 | v0.4.0 adaptive | 32.3 / 33.7 / 33.7 | 20.5 / 21.9 / 23.1 | 25.7 / 86.6 / 162 | 26 / 59.6 / 95.4 |
| 2 vias, P3 closed on 1 mohm | self upper sheet | 0.0056 / 0.062 / 0.49 / 1.4 | v0.4.0 fine | 32.4 / 33.7 / 33.7 | 20.6 / 22 / 23.2 | 25.8 / 86.6 / 162 | 25.9 / 59.1 / 95.4 |
| 2 vias, P3 closed on 1 mohm | self upper sheet | 0.0056 / 0.062 / 0.49 / 1.4 | v0.4.0, GND sheet Z = 0, uniform | 0.557 / 0.644 / 0.654 | 0.654 / 0.657 / 0.657 | 2.98 / 22 / 45 | 2.96 / 5.15 / 7.86 |
| 2 vias, P3 closed on 1 mohm | self upper sheet | 0.0056 / 0.062 / 0.49 / 1.4 | v0.4.0, GND sheet Z = 0, adaptive | 0.065 / 0.081 / 0.082 | 0.085 / 0.087 / 0.087 | 0.185 / 1.04 / 1.61 | 0.78 / 1.46 / 1.77 |
| 2 vias, P3 closed on 1 mohm | self upper sheet | 0.0056 / 0.062 / 0.49 / 1.4 | mlplane h 0.5 mm | 0.091 / 0.106 / 0.108 | 0.11 / 0.115 / 0.12 | 0.17 / 1.36 / 2.03 | 0.2 / 0.427 / 0.751 |
| 2 vias, P3 closed on 1 mohm | self upper sheet | 0.0056 / 0.062 / 0.49 / 1.4 | mlplane h 1 mm | 0.0044 / 0.0051 / 0.0052 | 0.0053 / 0.0054 / 0.0055 | 0.01 / 0.052 / 0.076 | 0.033 / 0.054 / 0.063 |
| 2 vias, P3 closed on 1 mohm | self lower sheet | 0.0071 / 0.094 / 0.55 / 1.2 | v0.4.0 uniform | 36.1 / 44.7 / 45 | 11.5 / 12.7 / 13.9 | 38 / 115 / 268 | 25.2 / 40.4 / 78.3 |
| 2 vias, P3 closed on 1 mohm | self lower sheet | 0.0071 / 0.094 / 0.55 / 1.2 | v0.4.0 adaptive | 38 / 46.8 / 47 | 13.3 / 14.6 / 16.1 | 44.4 / 133 / 282 | 28 / 46.9 / 96.6 |
| 2 vias, P3 closed on 1 mohm | self lower sheet | 0.0071 / 0.094 / 0.55 / 1.2 | v0.4.0 fine | 38 / 46.8 / 47.1 | 13.4 / 14.6 / 16.1 | 44.4 / 134 / 282 | 28 / 46.9 / 96.4 |
| 2 vias, P3 closed on 1 mohm | self lower sheet | 0.0071 / 0.094 / 0.55 / 1.2 | v0.4.0, GND sheet Z = 0, uniform | 10.5 / 18.2 / 18.3 | 2.44 / 3.33 / 4.3 | 2.76 / 10.7 / 48.9 | 1.95 / 3.78 / 15.4 |
| 2 vias, P3 closed on 1 mohm | self lower sheet | 0.0071 / 0.094 / 0.55 / 1.2 | v0.4.0, GND sheet Z = 0, adaptive | 12.2 / 20 / 20.1 | 0.928 / 2.57 / 3.89 | 0.24 / 0.864 / 1.85 | 0.504 / 1.17 / 1.93 |
| 2 vias, P3 closed on 1 mohm | self lower sheet | 0.0071 / 0.094 / 0.55 / 1.2 | mlplane h 0.5 mm | 0.095 / 0.109 / 0.114 | 0.115 / 0.123 / 0.134 | 0.305 / 1.25 / 2.14 | 0.167 / 0.329 / 1.09 |
| 2 vias, P3 closed on 1 mohm | self lower sheet | 0.0071 / 0.094 / 0.55 / 1.2 | mlplane h 1 mm | 0.0037 / 0.0042 / 0.0044 | 0.0044 / 0.0046 / 0.005 | 0.013 / 0.045 / 0.082 | 0.02 / 0.041 / 0.103 |
| 2 vias, P3 closed on 1 mohm | transfer other sheet | 0.0027 / 0.023 / 0.32 / 0.14 | v0.4.0 uniform | 29.2 / 35 / 35 | 29.5 / 32.3 / 34.3 | 19.7 / 72.1 / 208 | 2.22 / 12.7 / 56.6 |
| 2 vias, P3 closed on 1 mohm | transfer other sheet | 0.0027 / 0.023 / 0.32 / 0.14 | v0.4.0 adaptive | 29 / 34.7 / 34.8 | 29.3 / 32.3 / 34.5 | 28 / 86 / 232 | 2.9 / 10.7 / 58 |
| 2 vias, P3 closed on 1 mohm | transfer other sheet | 0.0027 / 0.023 / 0.32 / 0.14 | v0.4.0 fine | 29 / 34.8 / 34.8 | 29.3 / 32.4 / 34.6 | 28 / 86.2 / 233 | 2.84 / 10.4 / 47 |
| 2 vias, P3 closed on 1 mohm | transfer other sheet | 0.0027 / 0.023 / 0.32 / 0.14 | v0.4.0, GND sheet Z = 0, uniform | 1.49 / 5.77 / 5.78 | 0.337 / 1.37 / 2.03 | 1.95 / 12.8 / 33.3 | 2.16 / 8.9 / 17.3 |
| 2 vias, P3 closed on 1 mohm | transfer other sheet | 0.0027 / 0.023 / 0.32 / 0.14 | v0.4.0, GND sheet Z = 0, adaptive | 1.54 / 5.88 / 5.89 | 0.232 / 1.31 / 2.01 | 0.129 / 0.494 / 1.37 | 0.711 / 3.78 / 18.4 |
| 2 vias, P3 closed on 1 mohm | transfer other sheet | 0.0027 / 0.023 / 0.32 / 0.14 | mlplane h 0.5 mm | 0.095 / 0.139 / 0.146 | 0.155 / 0.171 / 0.184 | 0.23 / 0.754 / 2.05 | 0.174 / 0.294 / 0.481 |
| 2 vias, P3 closed on 1 mohm | transfer other sheet | 0.0027 / 0.023 / 0.32 / 0.14 | mlplane h 1 mm | 0.0028 / 0.0039 / 0.0041 | 0.0043 / 0.0048 / 0.0053 | 0.0083 / 0.032 / 0.072 | 0.028 / 0.226 / 0.386 |

Lumped readings at the first port of each self group (base value, then each as a ratio to it):

| view | port | quantity | base | v0.4.0 uniform | v0.4.0 adaptive | v0.4.0 fine | v0.4.0, GND sheet Z = 0, uniform | v0.4.0, GND sheet Z = 0, adaptive | mlplane h 0.5 mm |
|---|---|---|---|---|---|---|---|---|---|
| sheets not joined | P1 | C from Im Z at 100 kHz, nF | 1.4172 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| sheets not joined | P1 | Re Z at 100 kHz, mohm | 22462 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| sheets not joined | P1 | L from Im Z at 10 MHz, pH | -1.8711e+05 | 0.9999 | 0.9998 | 0.9998 | 1.0000 | 1.0000 | 1.0000 |
| sheets not joined | P1 | largest abs(Z) above 100 MHz, ohm | 3.7774 | 1.0349 | 1.0382 | 1.0373 | 0.9996 | 1.0020 | 1.0001 |
| sheets not joined | P1 | frequency of that peak, MHz | 901.14 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 2 vias | P1 | C from Im Z at 100 kHz, nF | 2.8345 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 2 vias | P1 | Re Z at 100 kHz, mohm | 11233 | 1.0001 | 1.0001 | 1.0001 | 1.0000 | 1.0000 | 1.0000 |
| 2 vias | P1 | L from Im Z at 10 MHz, pH | -93401 | 0.9998 | 0.9997 | 0.9997 | 1.0001 | 1.0000 | 1.0000 |
| 2 vias | P1 | largest abs(Z) above 100 MHz, ohm | 2.7135 | 1.2823 | 1.0343 | 1.0321 | 1.2880 | 1.0080 | 1.0086 |
| 2 vias | P1 | frequency of that peak, MHz | 479.94 | 1.0589 | 1.0000 | 1.0000 | 1.0589 | 1.0000 | 1.0000 |
| 2 vias, P3 closed on 1 mohm | P1 | C from Im Z at 100 kHz, nF | -8.1447e+06 | 0.8415 | 0.8350 | 0.8348 | 1.0067 | 0.9992 | 0.9989 |
| 2 vias, P3 closed on 1 mohm | P1 | Re Z at 100 kHz, mohm | 5.2338 | 1.3280 | 1.3369 | 1.3372 | 0.9946 | 1.0006 | 1.0009 |
| 2 vias, P3 closed on 1 mohm | P1 | L from Im Z at 10 MHz, pH | 310.73 | 1.1888 | 1.1980 | 1.1984 | 0.9934 | 1.0008 | 1.0011 |
| 2 vias, P3 closed on 1 mohm | P1 | largest abs(Z) above 100 MHz, ohm | 3.8163 | 1.0068 | 0.7588 | 0.7586 | 0.8616 | 1.0030 | 1.0053 |
| 2 vias, P3 closed on 1 mohm | P1 | frequency of that peak, MHz | 569.91 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | 1.0000 |
| 2 vias, P3 closed on 1 mohm | P2 | C from Im Z at 100 kHz, nF | -5.5638e+06 | 0.9035 | 0.8883 | 0.8882 | 1.0245 | 1.0060 | 0.9989 |
| 2 vias, P3 closed on 1 mohm | P2 | Re Z at 100 kHz, mohm | 6.4214 | 1.3726 | 1.3920 | 1.3921 | 1.1060 | 1.1232 | 1.0009 |
| 2 vias, P3 closed on 1 mohm | P2 | L from Im Z at 10 MHz, pH | 455.12 | 1.1073 | 1.1263 | 1.1264 | 0.9762 | 0.9942 | 1.0011 |
| 2 vias, P3 closed on 1 mohm | P2 | largest abs(Z) above 100 MHz, ohm | 4.7974 | 0.9240 | 0.9934 | 0.9948 | 1.0581 | 0.9998 | 0.9924 |
| 2 vias, P3 closed on 1 mohm | P2 | frequency of that peak, MHz | 227.95 | 0.8918 | 0.8918 | 0.8918 | 1.0000 | 1.0000 | 1.0000 |

