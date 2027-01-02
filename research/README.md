# 연구 자료 보관 폴더

[메시·해석 방법 연구 기록](../docs/method-research.md)의 근거 자료. 2027-01-01에 클라우드 개발 환경에서 수행한 연구 8갈래의 스크립트, 보고서, 실험 출력, 패키지 사본의 차이(diff), 합성 도면을 옮겨 둔 것. **프로그램의 일부가 아님.** 설치본, 자동 시험, `ruff` 검사 대상에 들어가지 않으며 `pi_analyzer`는 이 폴더를 참조하지 않음.

저장소에 두는 이유는 두 가지. 연구를 수행한 환경은 일시적이라 여기에 없는 것은 남지 않음. 오프라인 PC의 Codex가 `patches/`의 diff로 전후 비교를 해야 함([연구 기록 10절](../docs/method-research.md#10--codex가-오프라인-pc에서-확인할-것)).

## 읽는 순서

갈래별 요약은 연구 기록 06절, 갈래별 상세 기록(한국어)은 `docs/method-research/<갈래>.md`, 종합은 08절. 이 폴더는 그 수치의 출처를 확인하거나 실험을 이어갈 때 읽는 곳.

| 폴더 | 갈래 | 먼저 볼 파일 |
|:---|:---|:---|
| `multilayer/` | 층 사이 결합 (전원면–GND 결합식) | `REPORT.md`, `result.json` |
| `ref25d/` | 2.5D 독립 기준과의 비교 | `README.md`, `progress.md` |
| `adaptive/` | 대표 주파수 기반 점진 세분화 | `REPORT.md`, `result.json` |
| `element/` | 요소 차수와 질량 행렬 | `REPORT.md` |
| `meshgen/` | 메시 생성 방법 | `REPORT.md`, `result.json` |
| `contacts/` | 접점(비아·핀) 처리 | `REPORT.md`, `result.json` |
| `holes/` | 미세 홀 처리 | `REPORT.md`, `result.json` |
| `ref3d/` | 3D 기준 해석 | `README.md`, `progress.md` |
| `lift/` | 결합식을 고칠 후보 `lift` (진행 중). 저장소 안의 상대 경로로 동작 | `out/all33_lift_e.txt`, `out/own_boards.txt`, 기록은 `docs/method-research/lift.md` |
| `lift/complex/` | 복잡한 도면에서 `lift`를 한 연립식으로 푸는 시제품과 구멍·틈 도면 13개 (진행 중) | `out/refs3.txt`, `out/r1_reduced_basis.txt`, 기록은 `docs/method-research/one-system.md` |
| `lift/system/` | 모든 면을 한 연립식으로 푸는 시제품 m(`lift/patches/lift_m.diff`)의 시험. 저장소의 맨 위에서 실행 | `out/modal.txt`, `out/refs3_adaptive.txt`, `out/strips.txt`, `out/seam3_no_net_current.txt`, 기록은 `docs/method-research/one-system.md` |
| `shared/` | 여러 갈래가 쓰는 합성 도면 생성기 `vb.py`, 비아와 포트가 많은 도면을 만드는 `gen_spd.py`와 `gen_board.py` | |
| `main/` | 갈래 밖에서 주 작업이 직접 한 확인 (연구 기록 08.1~08.3절, 10.4절, 10.7절) | `first_minimum.txt`, `run_ab2.txt`, `codex_commands.md` |

## 파일 종류

| 파일 | 내용 | 주의 |
|:---|:---|:---|
| `REPORT.md`, `README.md` | 갈래를 수행한 쪽이 직접 쓴 보고서 (영어). 유도, 표, 실행 명령, 하지 않은 것 | 같은 내용이 `progress.md`와 다르면 이 파일이 우선 |
| `progress.md` | 갈래가 진행되는 동안 남긴 중간 기록 (한국어). 스냅샷 시각이 머리말에 있음 | 보고서보다 이른 시각에 작성됨. 진행 중이던 항목은 그 뒤 바뀌었음. `T1#…`, `T2#206`, `F1 …`, `F2 363`, `1차 #…`, `2차 #149` 꼴의 번호는 실행 기록의 항목 번호이고 그 기록은 저장소에 없으므로, 수치는 함께 적힌 `out/` 파일로 확인할 것. 최종 내용은 `docs/method-research/<갈래>.md`와 `REPORT.md` |
| `result.json` | 갈래의 최종 결과 (요약, 후보별 판단과 근거, 음성 결과, 열린 질문, 하지 않은 것) | 여덟 갈래 모두 있음 |
| `out/` | 실험 스크립트의 텍스트 출력. 문서에 적힌 수치의 1차 근거 | 파일당 150 KB 이하만 옮김 |
| `patches/*.diff` | 연구용으로 고친 패키지 사본과 v0.4.0(`ffd08a5`)의 차이. `git apply`로 v0.4.0에 적용 가능 | 연구용 스위치가 들어 있음. 제품 코드가 아님. 자동 시험은 일부만 실행함(L8, m은 통과, F, D와 혼합 질량 두 형식은 1개씩 실패. `main/tests_with_patches.txt`, 연구 기록 08.4절) |
| `*.py`, `*.sh` | 실험과 기준 풀이 스크립트 | 아래 "다시 실행하려면" |
| `*.spd` | 합성 도면. `ref25d/boards/`(a~g), `main/boards/b0.spd`, `ref3d/out/`(기본 6개와 그 변형 13개) | 실제 도면이 아니며 기밀이 아님. 연구 기록 10.4절의 PowerSI 확인에 씀 |

`multilayer/patches/prototype_exact2.diff`는 이전 작업의 접점 형식 시제품 전체이고, `variant_b.diff`는 v0.4.0이 아니라 그 시제품에 적용하는 차이임. `multilayer/earlier/`는 그 시제품을 만들 때의 스크립트와 출력. `main/patches/`의 세 파일은 갈래의 패치에서 기본값만 바꾼 것(연구 기록 10.2절).

## 다시 실행하려면

보고서, 기록, 출력 안의 개발 환경 경로는 옮기면서 저장소 기준으로 바꿔 적었음: 연구 폴더는 `research/<갈래>/`, 저장소 밖의 작업 폴더는 `<scratch>/`, 저장소 자체는 `<repo>`나 상대 경로. 스크립트(`*.py`, `*.sh`)도 경로 두 가지만 같은 표기로 바꿨고 나머지는 실행한 그대로임. 예외는 `adaptive/boards.py`와 `adaptive/h.py`로, `vb.py`를 찾는 경로를 `shared/`로 바꿈. `<scratch>/research/<갈래>/`는 이 폴더의 `research/<갈래>/`로 읽을 것.

저장소를 받은 그대로 동작하는 것(v0.4.0의 가상환경에서 실행):

- `main/`의 `.py`와 `lift/`의 `bench.py`, `bench3d.py`, `all33.py`, `own.py`, `pins_apart.py`, `dc.py`, `syn.py`(명령은 `docs/method-research/lift.md`의 `다시 실행`과 각 파일의 첫머리). `spawn_check.py`는 `variant_g0.diff`를, `demo_pairs.py`는 `variant_d.diff`와 `variant_f.diff`를 적용한 폴더를 인자로 받음. `fastpair.py`와 `port_radius.py`의 인자는 비교할 폴더(v0.4.0이면 저장소 폴더).
- 2.5D 기준의 자체 시험 `ref25d/cavity.py`, `ref25d/mlplane.py`, `ref25d/scripts/check_stack.py`.
- 기록을 검증하면서 더한 `multilayer/other_reference.py`(v0.4.0 폴더와 `variant_d.diff`를 적용한 폴더를 인자로 받음), `adaptive/passive.py`, `holes/dc_trace.py`(`variant_g0.diff`를 적용한 폴더를 인자로 받음. 적용하지 않은 폴더에서는 GND 면을 끄는 행이 오류 없이 v0.4.0 값으로 나옴), `ref3d/`의 `stitch25d.py`, `slot25d.py`, `holes25d.py`, `modes60.py`.

`adaptive/`의 나머지 `.py`에는 저장소 밖의 경로가 없어, v0.4.0의 `pi_analyzer/`를 `adaptive/variant/`에 복사해 두면 동작함(`check_harness.py cavity`로 확인). 저장된 결과를 읽는 분석 스크립트는 그 결과를 만드는 스크립트를 먼저 실행해야 함. `holes/e6_e8_check.py`와 `holes/env_check.py`는 `holes/variant/`의 패키지 사본이, `meshgen/e10_cost.py`와 `ref3d/`의 `curves.py`, `candidates.py`는 저장소에 없는 이진 결과가 필요함(`candidates.py`는 v0.4.0 폴더와 `variant_f.diff`, `variant_d.diff`, `variant_g0.diff`를 적용한 폴더도 이 순서로 받음).

나머지 스크립트는 `<repo>`, `<scratch>` 경로, 같은 위치의 패키지 사본(`variant*/`), 개발 환경의 가상환경(저장소의 `.venv`)을 전제로 작성되어 **다른 PC에서는 그대로 실행되지 않음.** 이어서 쓰려면 경로를 바꾸고, 패키지 사본은 v0.4.0에 해당 diff를 적용해 다시 만들 것.

옮기지 않은 것:

- 위 세 곳 밖의 합성 도면 `.spd`. 각 갈래의 `boards.py`, `cases.py`와 `shared/`의 생성기가 다시 만듦. 실제 도면은 이 연구에 쓰이지 않았고 이 폴더에 없음.
- 이진 결과(`.npz`, `.pkl`)와 로그. 예외로 `lift/`의 `ref/`, `ref3d/`, `refs2/ref/`, `own/`, `complex/ref/`에 기준 해 85개(약 690 KB)를 둠. 3D 갈래의 실행 로그만 `ref3d/logs/`에 옮겼음(기록의 일부 수치가 로그에만 인쇄됨).
- 내려받은 외부 자료, 외부 소스와 빌드(FastHenry, openEMS 등), 연구용으로 설치한 Python 패키지.
- 패키지 사본 자체. `patches/`의 diff로 대체.

일부 스크립트는 프로그램의 의존성이 아닌 외부 도구(scikit-fem, NGSolve, Triangle, Gmsh, PythonCDT, FastHenry, openEMS 등)를 부름. 연구용으로만 썼으며 프로그램에 넣지 않음. 라이선스 검토 결과는 `meshgen/`의 기록 참고.

## 신뢰 수준

- 실험은 모두 합성 도면. 실제 도면, PowerSI, 측정과 비교한 수치는 없음.
- 기준의 대부분은 프로그램과 같은 2.5D 평면 쌍 모델을 독립 코드나 해석식으로 푼 것. 모델 자체의 오차는 이 기준으로 보이지 않음.
- 갈래 보고서는 각각 한 번의 수행 결과임. 갈래별 상세 기록에 옮긴 수치는 옮기면서 출력 파일과 대조했고, 갈래가 낸 결론을 다른 쪽이 다시 실험해 확인한 것은 `main/`의 출력들(`first_minimum.txt`, `port_radius.txt`, `demo_pairs.txt`, `fastpair.txt`, `fastpair_gnd.txt`)과 `multilayer/out/other_reference.txt`, `holes/out/dc_trace.txt`, `ref3d/out/`의 `stitch25d.txt`, `slot25d.txt`, `holes25d.txt`, `modes60.txt`, `candidates.txt`뿐임. 나머지는 해당 출력 파일로 확인할 것.
