# Timings on the test machine, 2026-12-26

Kernel as in 4e011ed, `machine.sh measure` from 01:18 to 03:11, one case after another; OCCT 7.6.3 native and occt-wasm 5.25.1 from the evening before.
Machine: `machine.txt`. From kernel-lab, where the harness and the cases are.

- **Not the whole sets:** 4427 of 8924 cases, those of the 244 ABC models a second source holds, and NIST. The models are not a random half, so
  these numbers must not be put beside the tables of the whole sets.
- Times count only where both results pass. "Wrong" for bzk is every failure that is not a refusal, for OCCT only finished results that fail the
  checks, not its errors and crashes.
- "Move faces" has no WebAssembly times: the occt-wasm driver does not support it.

Native, all five sets together (4427 cases): 22.1x geometric mean, 21.3x summed time, over the 3965 cases both solve. bzk solves 3965 of OCCT's
4002 (99.1 %) and 336 of the 425 OCCT fails; 38 wrong, 88 refused.

### corpus, native

| Operation | cases | faster (geometric mean) | median | summed time | cases where bzk is faster | bzk solves | OCCT solves | of OCCT's, bzk solves | wrong results, bzk / OCCT |
|---|---|---|---|---|---|---|---|---|---|
| Booleans: fuse, cut, intersect | 335 | **18.2×** | 18.9× | 12.0× | 100.0 % | 99.7 % | 92.5 % | 99.7 % | 1 / 9 |
| 12 holes in one cut | 57 | **21.8×** | 18.9× | 33.0× | 100.0 % | 98.2 % | 96.5 % | 100.0 % | 1 / 2 |
| Split by a plane | 114 | **16.4×** | 16.5× | 13.7× | 99.1 % | 96.5 % | 99.1 % | 96.5 % | 4 / 1 |
| Fillets | 60 | **12.2×** | 13.0× | 10.0× | 100.0 % | 98.3 % | 88.3 % | 100.0 % | 0 / 5 |
| Chamfers | 60 | **13.3×** | 14.8× | 8.8× | 100.0 % | 96.7 % | 85.0 % | 100.0 % | 1 / 5 |
| Shell | 57 | **12.1×** | 10.6× | 5.5× | 96.8 % | 78.9 % | 54.4 % | 100.0 % | 0 / 9 |
| Move faces | 137 | **36.8×** | 37.7× | 56.2× | 100.0 % | 98.5 % | 73.7 % | 100.0 % | 0 / 23 |
| Remove faces | 27 | **28.5×** | 30.5× | 24.8× | 100.0 % | 100.0 % | 100.0 % | 100.0 % | 0 / 0 |
| Draft (tilt faces) | 23 | **11.7×** | 8.5× | 5.2× | 100.0 % | 95.7 % | 69.6 % | 100.0 % | 0 / 6 |
| STEP import | 61 | **26.6×** | 31.4× | 15.8× | 100.0 % | 100.0 % | 95.1 % | 100.0 % | 0 / 3 |
| STEP export and import again | 57 | **38.5×** | 41.7× | 37.9× | 100.0 % | 96.5 % | 98.2 % | 96.4 % | 2 / 1 |
| Mesh for display | 57 | **38.8×** | 43.1× | 30.3× | 100.0 % | 96.5 % | 100.0 % | 96.5 % | 2 / 0 |
| **All** | 1045 | **20.9×** | 22.9× | 16.1× | 99.8 % | 97.3 % | 88.8 % | 99.0 % | 11 / 64 |

### corpus, WebAssembly

| Operation | cases | faster (geometric mean) | median | summed time | cases where bzk is faster | bzk solves | OCCT solves | of OCCT's, bzk solves | wrong results, bzk / OCCT |
|---|---|---|---|---|---|---|---|---|---|
| Booleans: fuse, cut, intersect | 335 | **12.0×** | 11.8× | 9.7× | 100.0 % | 99.7 % | 92.5 % | 99.7 % | 1 / 9 |
| 12 holes in one cut | 57 | **14.4×** | 12.9× | 44.0× | 100.0 % | 98.2 % | 96.5 % | 100.0 % | 1 / 2 |
| Split by a plane | 114 | **11.7×** | 10.3× | 16.0× | 100.0 % | 96.5 % | 99.1 % | 96.5 % | 4 / 1 |
| Fillets | 60 | **12.9×** | 12.8× | 10.0× | 100.0 % | 98.3 % | 88.3 % | 100.0 % | 0 / 4 |
| Chamfers | 60 | **14.1×** | 15.3× | 8.8× | 100.0 % | 96.7 % | 85.0 % | 100.0 % | 1 / 5 |
| Shell | 57 | **11.9×** | 10.2× | 13.2× | 100.0 % | 78.9 % | 52.6 % | 100.0 % | 0 / 3 |
| Move faces | 137 | **–** | – | – | – | 98.5 % | 0.0 % | – | 0 / 0 |
| Remove faces | 27 | **17.8×** | 18.1× | 16.4× | 100.0 % | 100.0 % | 100.0 % | 100.0 % | 0 / 0 |
| Draft (tilt faces) | 23 | **6.3×** | 4.9× | 2.9× | 100.0 % | 95.7 % | 69.6 % | 100.0 % | 0 / 6 |
| STEP import | 61 | **15.4×** | 17.6× | 9.6× | 100.0 % | 100.0 % | 95.1 % | 100.0 % | 0 / 3 |
| STEP export and import again | 57 | **19.6×** | 21.7× | 17.5× | 100.0 % | 96.5 % | 100.0 % | 96.5 % | 2 / 0 |
| Mesh for display | 57 | **22.7×** | 24.8× | 19.4× | 100.0 % | 96.5 % | 100.0 % | 96.5 % | 2 / 0 |
| **All** | 1045 | **13.5×** | 13.9× | 14.7× | 100.0 % | 97.3 % | 79.1 % | 98.9 % | 11 / 33 |

### holdout, native

| Operation | cases | faster (geometric mean) | median | summed time | cases where bzk is faster | bzk solves | OCCT solves | of OCCT's, bzk solves | wrong results, bzk / OCCT |
|---|---|---|---|---|---|---|---|---|---|
| Booleans: fuse, cut, intersect | 292 | **21.0×** | 21.4× | 23.9× | 100.0 % | 99.7 % | 98.3 % | 99.7 % | 1 / 5 |
| 12 holes in one cut | 50 | **20.3×** | 21.5× | 14.5× | 100.0 % | 100.0 % | 100.0 % | 100.0 % | 0 / 0 |
| Split by a plane | 100 | **16.1×** | 17.1× | 11.1× | 100.0 % | 93.0 % | 98.0 % | 94.9 % | 3 / 2 |
| Fillets | 49 | **18.5×** | 23.1× | 19.5× | 100.0 % | 98.0 % | 93.9 % | 100.0 % | 0 / 2 |
| Chamfers | 49 | **22.1×** | 30.1× | 24.2× | 100.0 % | 95.9 % | 93.9 % | 97.8 % | 0 / 2 |
| Shell | 49 | **21.1×** | 21.7× | 33.0× | 100.0 % | 79.6 % | 61.2 % | 100.0 % | 0 / 9 |
| Move faces | 110 | **46.9×** | 43.4× | 89.7× | 100.0 % | 96.4 % | 66.4 % | 100.0 % | 1 / 31 |
| Remove faces | 18 | **36.2×** | 40.7× | 41.8× | 100.0 % | 100.0 % | 94.4 % | 100.0 % | 0 / 1 |
| Draft (tilt faces) | 17 | **17.6×** | 12.2× | 14.7× | 100.0 % | 100.0 % | 52.9 % | 100.0 % | 0 / 7 |
| STEP import | 51 | **27.6×** | 35.2× | 7.5× | 98.0 % | 100.0 % | 98.0 % | 100.0 % | 0 / 1 |
| STEP export and import again | 50 | **37.5×** | 47.2× | 18.4× | 98.0 % | 98.0 % | 100.0 % | 98.0 % | 1 / 0 |
| Mesh for display | 50 | **43.6×** | 48.2× | 26.7× | 100.0 % | 94.0 % | 100.0 % | 94.0 % | 3 / 0 |
| **All** | 885 | **24.2×** | 25.1× | 24.3× | 99.7 % | 96.7 % | 91.1 % | 98.6 % | 9 / 60 |

### holdout, WebAssembly

| Operation | cases | faster (geometric mean) | median | summed time | cases where bzk is faster | bzk solves | OCCT solves | of OCCT's, bzk solves | wrong results, bzk / OCCT |
|---|---|---|---|---|---|---|---|---|---|
| Booleans: fuse, cut, intersect | 292 | **13.6×** | 12.9× | 19.6× | 99.0 % | 99.7 % | 98.6 % | 99.7 % | 1 / 4 |
| 12 holes in one cut | 50 | **13.3×** | 13.4× | 11.3× | 100.0 % | 100.0 % | 100.0 % | 100.0 % | 0 / 0 |
| Split by a plane | 100 | **10.0×** | 9.6× | 8.5× | 100.0 % | 93.0 % | 98.0 % | 94.9 % | 3 / 2 |
| Fillets | 49 | **18.5×** | 24.4× | 18.4× | 100.0 % | 98.0 % | 93.9 % | 100.0 % | 0 / 2 |
| Chamfers | 49 | **22.3×** | 26.3× | 22.8× | 100.0 % | 95.9 % | 93.9 % | 97.8 % | 0 / 2 |
| Shell | 49 | **17.3×** | 17.0× | 34.9× | 100.0 % | 79.6 % | 57.1 % | 100.0 % | 0 / 0 |
| Move faces | 110 | **–** | – | – | – | 96.4 % | 0.0 % | – | 1 / 0 |
| Remove faces | 18 | **22.7×** | 25.4× | 26.2× | 100.0 % | 100.0 % | 94.4 % | 100.0 % | 0 / 1 |
| Draft (tilt faces) | 17 | **7.8×** | 6.4× | 5.5× | 100.0 % | 100.0 % | 52.9 % | 100.0 % | 0 / 7 |
| STEP import | 51 | **15.8×** | 19.5× | 4.8× | 98.0 % | 100.0 % | 98.0 % | 100.0 % | 0 / 1 |
| STEP export and import again | 50 | **18.4×** | 22.8× | 9.5× | 98.0 % | 98.0 % | 100.0 % | 98.0 % | 1 / 0 |
| Mesh for display | 50 | **22.7×** | 23.9× | 16.6× | 100.0 % | 94.0 % | 100.0 % | 94.0 % | 3 / 0 |
| **All** | 885 | **14.8×** | 14.9× | 18.2× | 99.3 % | 96.7 % | 82.7 % | 98.5 % | 9 / 19 |

### dev2, native

| Operation | cases | faster (geometric mean) | median | summed time | cases where bzk is faster | bzk solves | OCCT solves | of OCCT's, bzk solves | wrong results, bzk / OCCT |
|---|---|---|---|---|---|---|---|---|---|
| Booleans: fuse, cut, intersect | 298 | **19.6×** | 19.8× | 11.5× | 100.0 % | 100.0 % | 97.7 % | 100.0 % | 0 / 7 |
| 12 holes in one cut | 50 | **21.3×** | 21.5× | 15.5× | 100.0 % | 98.0 % | 94.0 % | 100.0 % | 1 / 3 |
| Split by a plane | 100 | **16.0×** | 16.8× | 8.5× | 100.0 % | 99.0 % | 100.0 % | 99.0 % | 0 / 0 |
| Fillets | 60 | **14.1×** | 18.1× | 12.5× | 100.0 % | 98.3 % | 93.3 % | 100.0 % | 0 / 2 |
| Chamfers | 60 | **16.4×** | 21.4× | 13.8× | 100.0 % | 98.3 % | 88.3 % | 100.0 % | 0 / 3 |
| Shell | 50 | **15.6×** | 18.6× | 15.0× | 100.0 % | 78.0 % | 60.0 % | 100.0 % | 0 / 8 |
| Move faces | 118 | **38.7×** | 41.5× | 48.3× | 100.0 % | 100.0 % | 78.0 % | 100.0 % | 0 / 14 |
| Remove faces | 23 | **26.6×** | 25.6× | 16.3× | 100.0 % | 95.7 % | 95.7 % | 100.0 % | 0 / 1 |
| Draft (tilt faces) | 25 | **10.9×** | 10.1× | 5.8× | 100.0 % | 100.0 % | 72.0 % | 100.0 % | 0 / 7 |
| STEP import | 50 | **28.0×** | 33.2× | 20.2× | 100.0 % | 100.0 % | 100.0 % | 100.0 % | 0 / 0 |
| STEP export and import again | 50 | **39.5×** | 46.3× | 35.5× | 100.0 % | 100.0 % | 98.0 % | 100.0 % | 0 / 1 |
| Mesh for display | 50 | **43.9×** | 45.7× | 29.7× | 100.0 % | 96.0 % | 100.0 % | 96.0 % | 2 / 0 |
| **All** | 934 | **22.0×** | 22.8× | 13.6× | 100.0 % | 98.1 % | 91.9 % | 99.7 % | 3 / 46 |

### dev3, native

| Operation | cases | faster (geometric mean) | median | summed time | cases where bzk is faster | bzk solves | OCCT solves | of OCCT's, bzk solves | wrong results, bzk / OCCT |
|---|---|---|---|---|---|---|---|---|---|
| Booleans: fuse, cut, intersect | 243 | **22.1×** | 22.7× | 11.7× | 100.0 % | 100.0 % | 97.1 % | 100.0 % | 0 / 7 |
| 12 holes in one cut | 42 | **20.5×** | 22.9× | 10.7× | 100.0 % | 100.0 % | 100.0 % | 100.0 % | 0 / 0 |
| Split by a plane | 84 | **17.5×** | 17.7× | 15.7× | 100.0 % | 95.2 % | 97.6 % | 96.3 % | 4 / 2 |
| Fillets | 46 | **15.1×** | 22.4× | 13.4× | 100.0 % | 95.7 % | 91.3 % | 97.6 % | 1 / 3 |
| Chamfers | 46 | **17.6×** | 37.2× | 15.3× | 100.0 % | 95.7 % | 89.1 % | 97.6 % | 1 / 4 |
| Shell | 39 | **18.6×** | 17.3× | 18.6× | 100.0 % | 79.5 % | 61.5 % | 100.0 % | 0 / 4 |
| Move faces | 89 | **34.3×** | 38.8× | 40.1× | 100.0 % | 100.0 % | 79.8 % | 100.0 % | 0 / 16 |
| Remove faces | 19 | **28.4×** | 34.7× | 13.7× | 100.0 % | 94.7 % | 94.7 % | 100.0 % | 0 / 1 |
| Draft (tilt faces) | 18 | **15.3×** | 9.6× | 5.9× | 100.0 % | 100.0 % | 55.6 % | 100.0 % | 0 / 8 |
| STEP import | 43 | **30.3×** | 35.6× | 10.9× | 100.0 % | 100.0 % | 97.7 % | 100.0 % | 0 / 1 |
| STEP export and import again | 42 | **43.3×** | 46.6× | 41.9× | 100.0 % | 95.2 % | 97.6 % | 97.6 % | 2 / 1 |
| Mesh for display | 42 | **43.6×** | 50.9× | 27.8× | 100.0 % | 92.9 % | 100.0 % | 92.9 % | 3 / 0 |
| **All** | 753 | **23.7×** | 26.9× | 12.5× | 100.0 % | 97.1 % | 91.8 % | 98.7 % | 11 / 47 |

### dev4, native

| Operation | cases | faster (geometric mean) | median | summed time | cases where bzk is faster | bzk solves | OCCT solves | of OCCT's, bzk solves | wrong results, bzk / OCCT |
|---|---|---|---|---|---|---|---|---|---|
| Booleans: fuse, cut, intersect | 270 | **18.5×** | 19.4× | 41.0× | 98.8 % | 99.6 % | 95.9 % | 100.0 % | 1 / 11 |
| 12 holes in one cut | 47 | **18.4×** | 18.6× | 11.2× | 100.0 % | 100.0 % | 95.7 % | 100.0 % | 0 / 2 |
| Split by a plane | 94 | **15.6×** | 14.5× | 11.2× | 100.0 % | 97.9 % | 98.9 % | 97.8 % | 1 / 1 |
| Fillets | 44 | **14.3×** | 23.5× | 9.4× | 100.0 % | 93.2 % | 86.4 % | 100.0 % | 0 / 2 |
| Chamfers | 44 | **18.4×** | 30.2× | 11.6× | 100.0 % | 88.6 % | 86.4 % | 94.7 % | 0 / 3 |
| Shell | 45 | **16.1×** | 21.0× | 7.4× | 100.0 % | 71.1 % | 51.1 % | 100.0 % | 1 / 8 |
| Move faces | 93 | **28.2×** | 30.7× | 23.3× | 100.0 % | 96.8 % | 60.2 % | 100.0 % | 0 / 27 |
| Remove faces | 13 | **19.2×** | 18.4× | 9.6× | 100.0 % | 100.0 % | 100.0 % | 100.0 % | 0 / 0 |
| Draft (tilt faces) | 18 | **11.4×** | 9.9× | 4.9× | 100.0 % | 94.4 % | 72.2 % | 100.0 % | 0 / 5 |
| STEP import | 48 | **24.2×** | 29.6× | 14.5× | 100.0 % | 100.0 % | 97.9 % | 100.0 % | 0 / 1 |
| STEP export and import again | 47 | **31.4×** | 38.7× | 19.6× | 100.0 % | 100.0 % | 100.0 % | 100.0 % | 0 / 0 |
| Mesh for display | 47 | **40.0×** | 42.6× | 86.6× | 100.0 % | 97.9 % | 100.0 % | 97.9 % | 1 / 0 |
| **All** | 810 | **20.2×** | 22.1× | 33.0× | 99.6 % | 96.4 % | 88.8 % | 99.3 % | 4 / 60 |
