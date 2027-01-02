# SPD PI Analyzer v0.4.0 / 오프라인 PC 검증 지시서

이 문서는 Codex 같은 작업 도구가 처음부터 끝까지 따라 할 수 있게 쓴 지시서입니다. v0.4.0은 GPU와 실제 도면이 없는 개발 환경에서 만들었으므로, 아래 시험은 **NVIDIA GPU와 대표 도면, PowerSI Touchstone이 있는 Windows PC**에서만 할 수 있습니다. 결과는 [07절의 틀](#07--보고서)대로 `docs/validation-v0.4.0.md`에 남길 것.

**지켜야 할 것**

- 기준값을 맞추려고 계산식, 허용치, 시험을 고치지 말 것. 기준에 못 미치면 그대로 기록.
- 도면(.spd), Touchstone(.sNp), 결과(.npz, .log)와 실제 도면명, 전원망(NET)·포트·부품·모델 이름은 저장소와 외부 서비스에 올리지 말 것. 보고서에는 `64포트`, `전원망 1`처럼만 표기. 결과 폴더는 저장소 밖에 둘 것.
- 시간을 재는 동안 다른 작업을 실행하지 말 것. 노트북은 전원을 연결하고 최고 성능 모드로 설정하며, 절전은 끌 것(`powercfg /change standby-timeout-ac 0`).
- 명령이 실패하면 `.log`의 마지막 20줄을 보고서에 옮기고 다음 도면으로 진행. `.log`와 오류 메시지에는 전원망, 포트, 부품과 모델 이름, SPICE 구문, 파일 경로가 그대로 들어 있으므로 **옮기기 전에 바꿔 쓸 것**.

## 01 / 무엇이 남았는가

| 항목 | 개발 환경에서 확인한 것 | 이 PC에서 확인할 것 |
|:---|:---|:---|
| 정확도 | 합성 도면에서 촘촘한 메시, 축소하지 않은 직접 풀이, 해석식과 비교 | PowerSI 결과와 비교. v0.3.0보다 나아졌는지 (B, C) |
| 도면 규모 | 전원 53만, GND 56만 삼각형인 합성 도면 하나의 완주 | 전원 삼각형 66만\~327만 개, GND 160만~200만 개인 대표 도면의 완주, 시간, 메모리 (B) |
| 메시와 축소 모델 | 합성 도면의 수렴과 경고 | 실제 도면에서 수렴하는지, 경고가 나오는지 (D) |
| GPU | 흉내 낸 드라이버로 호스트 논리, CPU에서 실행한 PTX로 계산 결과 | 실제 장치의 시험 통과, CPU와 일치, 속도 (A, E) |
| Windows | CI에서 시험, 설치 파일 빌드, `--self-test` | 설치본 실행과 실제 화면 (F) |

판정은 A~F마다 `통과`, `미달`, `실행 못 함` 중 하나. 한 항목이 미달이어도 나머지를 끝까지 수행할 것.

## 02 / 준비

필요한 것은 Windows x64, CUDA 12 지원 드라이버와 연산 능력 7.5 이상인 NVIDIA GPU, Python 3.12, Git, 여유 디스크 20 GB. RAM은 v0.3.0 검증과 같은 64 GB 권장.

```powershell
git clone https://github.com/yunhyok/SPD-PI-Analyzer.git
cd SPD-PI-Analyzer
git switch --detach v0.4.0
git worktree add ..\spd-v030 v0.3.0
py -3.12 -m venv .venv
.venv\Scripts\python.exe -m pip install -r requirements-build.txt
```

인터넷이 없는 PC라면 인터넷이 되는 PC에서 아래 두 가지를 만들고(첫 명령은 클론한 폴더에서 실행) 릴리스의 `Setup-x64.exe`와 함께 옮긴 뒤, `git clone spd.bundle SPD-PI-Analyzer`와 `pip install --no-index --find-links <wheels 폴더> -r requirements-build.txt`로 바꿔 실행.

```powershell
git bundle create spd.bundle --all
py -3.12 -m pip download -r requirements-build.txt -d wheels --platform win_amd64 --python-version 3.12 --only-binary=:all:
```

도면 폴더에는 대표 도면 5개와 각 도면의 PowerSI 결과를 **확장자 앞 이름이 같도록** 둘 것. 예: `64port.spd`와 `64port.s64p`. 기준 파일은 Touchstone 1.x의 S 파라미터이며 형식(RI, MA, DB)과 주파수 단위는 자동 판별. 이후 명령은 같은 PowerShell 창에서 실행.

```powershell
$env:PYTHONUTF8 = "1"
[Console]::OutputEncoding = [Text.Encoding]::UTF8
$py = ".venv\Scripts\python.exe"
$check = "tests\real_boards.py"
$boards = "D:\pi-check\boards"
$out = "D:\pi-check\out"
```

처음 두 줄이 없으면 Windows에서 `accuracy.md`의 한글이 깨짐. `.log`는 UTF-8이므로 `Get-Content -Encoding utf8 -Tail 20`으로 읽을 것.

[`tests/real_boards.py`](../tests/real_boards.py)는 세 가지 일을 함. `solve`는 도면마다 새 프로세스에서 기준 파일의 주파수 그대로 해석해 `.npz`와 `.log`(진행 단계별 경과 시간, 해석 정보, 경고)를 저장. 이미 있는 결과는 건너뛰므로 중단한 뒤 같은 명령을 다시 실행하면 이어서 진행. `accuracy`는 기준 파일 대비 오차 표, `differ`는 두 결과의 차이 표를 Markdown으로 출력. `differ`의 `최대 차이`는 abs(ΔZij) ÷ √(abs(Zii) × abs(Zjj))의 최댓값을 비율로 적은 것(5.0e-03이 0.5%)이며, 나누는 쪽은 뒤에 적은 결과.

`solve` 명령 하나가 도면 5개 × 제한 시간, 즉 15~30시간까지 걸릴 수 있음. 작업 도구의 명령 시간 제한에 걸리지 않는 별도 PowerShell 창에서 실행하고, 강제로 끊겼으면 남은 `python.exe`를 작업 관리자에서 끝낸 뒤 다시 실행할 것. 남겨 두면 같은 도면을 두 프로세스가 함께 계산해 시간이 틀어짐.

## 03 / A. 자동 시험과 실제 GPU

```powershell
nvidia-smi --query-gpu=name,driver_version,memory.total --format=csv
& $py -m pytest -q -rs
& $py run_app.py --self-test
```

- **기준** · 실패 0개, 건너뜀 0개. 건너뛴 시험이 있으면 GPU를 열지 못한 것이므로 `-rs`가 출력한 이유를 기록하고 E는 `실행 못 함`으로 처리.
- `tests/test_cuda.py`의 `device` 시험은 1~512차 선형계를 실제 GPU에서 풀어 CPU와 대조. 256차를 넘는 크기는 v0.4.0에서 처음 지원하며 실제 GPU에서 실행한 적이 없음.
- self-test 출력의 `details`에 `CUDA로 계산한 선형계`가 있는지 확인.

## 04 / B. 대표 도면 해석 - 완주, 시간, 메모리

```powershell
& $py $check solve $boards $out\v030 --tree ..\spd-v030 --limit 180
& $py $check accuracy $boards $out\v030
& $py $check solve $boards $out\uniform --mesh uniform --limit 180
& $py $check solve $boards $out\adaptive --mesh adaptive --limit 180
& $py $check differ $boards $out\v030 $out\uniform
& $py $check differ $boards $out\uniform $out\adaptive
```

처음 두 줄을 먼저 실행해 05절 1번을 확인한 뒤 나머지를 진행. 도면이나 기준 파일이 다르면 여기서 바로잡아야 나머지 해석을 버리지 않음. 제한 시간을 모두 쓰면 B는 45시간, D는 60시간, E는 30시간.

세 결과의 차이는 다음과 같음.

| 이름 | 메시와 접점 | 축소 모델 |
|:---|:---|:---|
| `v030` | v0.3.0 | v0.3.0 |
| `uniform` · 세분화 없음 | v0.3.0과 같음 | v0.4.0 · 고유값이 비슷한 정재파 쌍 유지 포함 |
| `adaptive` · 변화 2% 이내, 기본값 | v0.4.0 | v0.4.0 |

- **기준** · 도면 5개 모두 세 방식으로 완료. 메모리 부족 오류 없음. `S 최대 특이값` 1.00001 미만.
- 시간은 도면별로 v0.3.0 대비 몇 배인지 기록. **v0.4.0은 더 오래 걸릴 수 있음.** 180분 안에 끝나지 않으면 `.log`에서 가장 오래 머문 단계와 그때의 메시지를 기록. 개발 환경의 가장 큰 합성 도면(전원망 8개, 64포트, 전원 53만 + GND 56만 삼각형, 101점)은 4코어에서 v0.3.0 133초(프로세스 4개), `uniform` 348초, `adaptive` 494초. 늘어난 시간의 대부분은 GND 단계. 스크립트는 BLAS 스레드를 1개로 제한하며, 스스로 제한하지 않는 v0.3.0을 창에서 직접 실행하면 이보다 오래 걸릴 수 있음.
- `.log`에서 `미수렴`, `한도 도달`, `제외`, `오차 가능`, `추정`이 들어간 경고를 도면별로 옮겨 적을 것.
- `v030`과 `uniform`은 같은 메시이므로 차이는 축소 모델과, 고유값 차이가 2% 미만인 정재파 쌍을 함께 유지하는 변경([한계](adaptive-mesh.md#09--한계))에서 생김. 합성 도면에서는 v0.3.0의 축소 오차가 최대 수백 %였으므로 큰 차이가 나와도 그 자체는 결함이 아님.

## 05 / C. PowerSI 비교

```powershell
& $py $check accuracy $boards $out\v030 $out\uniform $out\adaptive | Tee-Object $out\accuracy.md
```

표의 정의는 [v0.3.0 검증](ground-validation.md)과 같음. 크기 오차는 100 × abs(abs(Z계산) ÷ abs(Z기준) − 1), 대상은 500 MHz 이상의 자체 임피던스, 포트와 주파수의 각 조합에 같은 가중치. 피크는 돌출도 3 dB 이상이며 ±10% 이내를 일치로 셈.

1. **먼저 표를 믿을 수 있는지 확인.** 도면 5개가 모두 들어갔으면 대역별 표의 조합 수는 `500 MHz 이상` 91,504개, `0 MHz 이상` 180,272개. `결과 없음`으로 빠진 도면이 있으면 전체 값이 달라지므로 이 확인은 B에서 `v030`만으로 만든 표로 하고, 2번은 `실행 못 함`으로 적고 나온 도면의 값을 남길 것. 5개가 모두 있으면 `v030` 열의 전체 값이 공개된 v0.3.0 값(중앙값 9.50%, P90 56.35%, 최대 2,954.74%)과 중앙값과 P90에서 0.2%p 이내여야 함. v0.3.0은 GND 절점 순서가 실행마다 달라 조금 움직임. 더 다르면 도면, 기준 파일, 포트 순서 중 하나가 다른 것이므로 바로잡기 전에는 판정하지 말 것. `포트 이름 대조 필요`가 출력되면 포트 순서를 직접 확인.
2. **판정** · `adaptive`의 전체 중앙값과 P90이 모두 `v030` 이하이면 통과. 하나라도 크면 미달.
3. **원인 구분** · `v030`에서 `uniform`으로 바뀐 부분은 축소 모델과 정재파 쌍 유지, `uniform`에서 `adaptive`로 바뀐 부분은 메시와 접점 규칙의 효과. 내장 예제에서 `adaptive`는 접점 규칙 때문에 v0.3.0보다 100 MHz 자체 인덕턴스가 포트별로 6~11% 큼. 실제 도면에서 이 방향이 기준에 가까워지는지가 가장 중요한 질문.
4. 500 MHz 미만, 피크 일치 수, 전달 임피던스도 v0.3.0과 비교해 기록. v0.3.0의 전체 피크는 `329 / 455 / 523`(일치 / 기준 / 계산).

## 06 / D~F

### D. 메시 수렴과 축소 모델

```powershell
& $py $check solve $boards $out\fine --mesh fine --limit 360
& $py $check differ $boards $out\adaptive $out\fine
& $py $check solve $boards $out\gnd --set reference.SETTLED=1e-5 --limit 360
& $py $check differ $boards $out\adaptive $out\gnd
```

- **기준** · `fine` 대비 자체 임피던스 차이의 P90이 2% 이하이고, `gnd` 대비 최대 차이가 0.5% 이하. 합성 도면 35개에서 GND 기준을 낮춘 차이는 최대 0.27%.
- `gnd`는 GND 축소 모델의 판정 기준을 2 × 10⁻³에서 10⁻⁵으로 낮춘 시험. 이 시험에서는 `GND 축소 모델 미수렴` 경고가 나와도 됨.
- `한도 도달` 경고가 나온 도면은 메시가 목표까지 수렴하지 않은 것. 마지막 변화를 기록하고 `fine`과의 차이로 크기를 가늠할 것.

### E. CPU와 GPU의 일치, 속도

`adaptive`는 `자동`으로 계산한 결과이므로 CPU 전용과 CUDA 전용만 추가로 해석. 시간이 부족하면 `--only`로 포트 수가 가장 적은 도면과 가장 많은 도면만 실행.

```powershell
& $py $check solve $boards $out\cpu --backend cpu --limit 180
& $py $check solve $boards $out\cuda --backend cuda --limit 180
& $py $check differ $boards $out\cpu $out\cuda
& $py $check differ $boards $out\cpu $out\adaptive
Select-String -Path $out\cuda\*.log, $out\adaptive\*.log -Pattern "CUDA"
```

- **기준** · 두 표의 최대 차이 1e-6 이하. `CUDA 계산 검증 실패` 경고 없음.
- `CUDA로 계산한 선형계 N/M개`의 비율, `differ`의 전체 시간, `.log`에서 `전원면·GND 연립 풀이`의 첫 줄부터 `S 변환`의 첫 줄까지의 시간을 세 방식으로 비교. `주파수 응답` 줄 사이의 시간은 다음 전원망의 메시를 기다린 시간을 포함하므로 비교하지 말 것. `자동`이 CPU 전용보다 5% 넘게 느린 도면이 있으면 미달로 기록. GPU의 속도 이득은 측정한 적이 없고, 배정밀도가 느린 GPU에서는 작을 수 있음.
- GPU 사용률은 해석 중 다른 창에서 `nvidia-smi dmon -s um`으로 확인.

### F. 설치본과 화면

릴리스의 `Setup-x64.exe`를 v0.3.0이 설치된 상태에서 실행한 뒤, 설치본으로 확인. 사람이 보거나 화면을 캡처해 판단.

1. README 04절의 명령으로 설치본 `--self-test`. 종료 코드 0.
2. 화면 배율 100%, 150%, 200%에서 창이 화면 안에 들어오고 글자가 잘리지 않는지. 기준 임피던스 기호 `Z₀`가 네모로 나오지 않는지.
3. Ctrl+D, Ctrl+Enter로 내장 예제 해석. 실행 단추 아래에 해석 시간과 사용 자원 표시, 표의 최대 피크 열, 목표 임피던스 선, Ctrl+F 검색, Ctrl+I 해석 정보, Ctrl+S 저장.
4. 큰 도면을 해석하는 중 Esc. 30초가 지났으면 확인 창이 나오고, 취소하면 멈추고 바로 다시 실행되는지. 보통 1초 안에 멈추며, 큰 GND의 다중격자를 준비하는 동안에는 수십 초 걸릴 수 있음. 작업 관리자에 남은 프로세스가 없는지.
5. 내장 예제를 해석한 뒤 기준 임피던스만 바꿨을 때 다시 해석하지 않고 S가 바뀌는지. 큰 도면(주파수 301개면 100포트부터)은 다시 해석해야 하는 것이 정상.
6. 내장 예제의 결과 화면을 배율 100%, 1300 × 820으로 캡처해 `docs/demo.png` 교체.

## 07 / 보고서

`docs/validation-v0.4.0.md`에 아래 순서로 작성하고 PR로 올릴 것. PC에 인터넷이 없으면 브랜치 `validation-v0.4.0`에 커밋한 뒤 `git bundle create report.bundle v0.4.0..validation-v0.4.0`으로 옮기고, 인터넷이 되는 PC의 클론에서 `git fetch report.bundle validation-v0.4.0:validation-v0.4.0`으로 받아 올릴 것.

1. **환경** · CPU, RAM, GPU와 드라이버, Windows 판, 커밋, 날짜.
2. **판정표** · A~F마다 통과, 미달, 실행 못 함과 한 줄 근거.
3. **표** · `accuracy.md`의 네 표, B·D·E의 `differ` 표. 도면명은 포트 수로 변경.
4. **미달 항목** · 재현 명령, 측정값, 원인이 `uniform`과 `adaptive` 중 어디에서 생겼는지.

이어서 할 일은 판정에 따라 다름.

| 결과 | 할 일 |
|:---|:---|
| C 통과 | README와 `packaging/release.md`의 "실제 도면의 PowerSI 결과와 다시 비교하지 못했습니다"를 측정값으로 교체 |
| C 미달 | README 첫머리에 측정값과 함께 `메시 수렴 · 세분화 없음` 또는 v0.3.0 사용을 안내. 접점 계수나 물성을 기준 파일에 맞춰 조정하지 말 것. 원인을 찾으면 해석식이 있는 시험을 먼저 추가 |
| B에서 완주 못 하거나 v0.3.0보다 5배 넘게 느림 | 오래 걸린 단계를 기록하고 그 단계만 개선. 결과가 바뀌면 C를 다시 실행 |
| A 또는 E 미달 | 연산 장치 기본값을 CPU로 바꾸는 수정을 우선 검토. `자동`은 검증에 실패한 구간을 CPU로 다시 계산하므로 결과 자체는 보호됨 |

코드를 고친 뒤의 결과는 새 이름의 폴더에 저장할 것(예: `$out\adaptive-fix`). 이미 있는 결과는 다시 계산하지 않으며, `accuracy`는 폴더 이름으로 열을 구분함. 코드를 고치면 `& $py -m ruff check .`와 `& $py -m pytest -q`를 통과시키고 `pi_analyzer/__init__.py`의 버전과 `packaging/release.md`의 첫 줄을 함께 올릴 것. 릴리스는 `main`에서 `build` 워크플로를 `publish`로 실행하면 태그와 함께 게시됨.

## 08 / 개발 환경에서 끝내지 못한 점검

아래는 결함이 확인된 것이 아니라 개발 환경에서 끝까지 확인하지 못한 부분. 시간이 남으면 이 순서로 확인할 것.

- **점검하지 않는 전원망** · 첫 기저가 320을 넘는 전원망(대략 구동 20개 이상)은 축소 모델을 점검하지 않음. 합성 전원망에서는 커패시터가 있는 포트 16개 이상이 여기에 해당하며, 실제 도면에서 얼마나 해당하는지는 모름. 합성 전원망 9개에서는 메시가 대역을 해상하면 오차 1.3 × 10⁻⁷ 이하. `pi_analyzer/reduce.py`의 `project`에서 `<= 320`을 `<= 768`로 바꾼 사본을 만들어 `--tree`로 실행하고 `differ`로 비교하면 확인 가능.
- **큰 GND의 반복 풀이** · 절점 수가 많으면 직접 분해 대신 반복 풀이를 사용하며, 실제 도면은 대부분 이 경로일 것으로 예상. 절점 12만 5천 개까지의 행렬과 42만 개까지의 합성 도면 하나에서만 시험했고, 큰 도면은 직접 풀이 기준이 없어 보강의 수렴(1.44% → 0.30% → 0.01%)만 확인. `.log`에서 `GND 축소 모델 보강`의 변화가 줄어드는지 볼 것.
- **GND 직접 분해의 메모리 추정** · `pi_analyzer/reference.py`의 `hierarchy`에 있는 계수 50은 합성 적층에서 얻은 값. 실제 도면의 최대 메모리를 재면 이 값으로 바꿀 수 있음.
- **전원면과 GND의 정재파 결합** · 합성 도면에서 P90 0.5~12.5%로 v0.4.0에 남은 가장 큰 수치 오차이며 v0.3.0과 같은 근사([한계](adaptive-mesh.md#09--한계)). C에서 공진 위치 오차가 크면 먼저 의심할 곳.
