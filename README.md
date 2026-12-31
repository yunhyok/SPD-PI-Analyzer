# SPD PI Analyzer

Windows x64용 전원망 주파수 응답 해석기. 준비된 텍스트 SPD 한 개에서 포트, 형상, 적층, 수동소자를 읽고 복소 임피던스와 S 파라미터를 계산합니다. 기존 Touchstone 결과나 Cadence 프로그램은 필요하지 않습니다.

**v0.3.0은 전원면과 GND를 모두 2.5D 삼각형 메시로 해석합니다.** 포트 음극과 커패시터의 실제 귀환 위치에 따른 전압 강하, 미세 홀 주변 전류 집중, 가까운 비아 사이의 상호 인덕턴스와 표피 손실을 반영합니다. 결과의 **해석 정보**에서 각 메시의 규모, 축소 전후 자유도, 홀 처리 내역과 모델 경고를 확인할 수 있습니다.

[Windows x64 오프라인 설치 파일](https://github.com/yunhyok/SPD-PI-Analyzer/releases/tag/v0.3.0) · [v0.3.0 대표 도면 5개 비교](docs/ground-validation.md) · [v0.2.0 검증 이력](docs/mesh-validation.md) · [v0.1.0 검증 이력](docs/validation.md)

대표 도면 5개, 304포트의 기존 PowerSI 결과와 비교한 500 MHz~2 GHz 자체 임피던스 크기 오차 중앙값은 v0.2.0 개발본 17.85%, v0.3.0 9.50%입니다. **v0.3.0의 90백분위 오차는 56.35%, 최대 오차는 2,954.74%입니다.** 개발에 사용한 도면에서 얻은 분포 RLC 근사값입니다. 설계 판정 전에는 개별 공진 위치, 피크 높이 및 전달 임피던스를 측정 또는 별도 해석 결과와 대조할 것.

![합성 3포트 예제의 주파수 응답](docs/demo.png)

## 01 / 설치와 첫 해석

1. 릴리스의 `Setup-x64.exe` 한 개를 대상 PC에 복사해 실행할 것. 기본 위치는 `Program Files\SPD PI Analyzer`. 설치 화면에서 다른 드라이브 또는 폴더 선택 가능.
2. 프로그램을 열고 **Ctrl+D**로 내장 예제 확인. 실제 도면은 **Ctrl+O** 또는 파일 한 개 드래그.
3. 포트 수·주파수 범위·해석점 수·기준 임피던스를 확인한 뒤 **Ctrl+Enter**로 실행. **Esc**로 취소.
4. 자체 임피던스는 **|Z| (mΩ)**와 **각 포트 자체 응답** 선택. 전달 임피던스는 입력 포트 j를 지정하고 응답 포트 i를 체크. S 크기는 dB, 위상은 도 단위.
5. 휠로 확대, 드래그로 이동, 클릭으로 커서 고정. **Ctrl+F**로 포트 검색. **Ctrl+I**로 모델 경고 및 연산 장치 확인.
6. **Ctrl+S**로 전체 포트의 `.sNp` 저장. 그래프 선택과 무관하게 모든 주파수의 복소 S 행렬을 기록합니다.

설치 전에 파일 무결성을 확인하려면 Windows PowerShell에서 아래 명령을 실행하고 릴리스의 `SHA256SUMS.txt`와 비교할 것. 설치 프로그램은 코드 서명이 없어 Windows에서 게시자 확인 경고가 표시될 수 있습니다.

```powershell
Get-FileHash .\SPD-PI-Analyzer-0.3.0-Setup-x64.exe -Algorithm SHA256
```

## 02 / 입력 조건

- 단일 패키지 텍스트 SPD. 적층 두께, NET이 있는 Node, Trace·Via 또는 Shape와 Patch, 양극·음극이 명시된 .Port 필요.
- 평면 사용 시 음극 단자는 공통 기준 NET과 기준면 필요. 같은 포트의 양극끼리, 음극끼리만 묶음. 나머지 GND 위치는 메시·배선·비아의 임피던스로 연결.
- .Connect와 .PartialCkt에 내장된 두 단자 고정값 R·L·C 회로 지원. 활성 모델의 미지원 소자는 오류로 표시. 비활성 NET·부품 및 소자 정의가 없는 패키지는 제외 내역 확인 필요.
- 외부 회로·물성 파일 실행 또는 다운로드 없음. 비선형 소자, 스위치, 외부 전원 제어, 임의 SPICE 문법 및 암호화된 도면 미지원.
- AC 전용. 시작값 0 Hz는 양의 주파수로 변경하고 경고 표시. Adaptive는 고정 로그 간격, 여러 구간은 전체 범위의 로그 간격으로 변환. 2~10,001점.
- 내보내기는 [IBIS Touchstone](https://ibis.org/touchstone_ver2.0/touchstone_ver2_0.pdf) 1.x 호환 형식. Hz, S, RI, 공통 실수 기준 임피던스. 2포트 순서는 S11, S21, S12, S22. 3포트 이상은 행 우선.

## 03 / 연산 환경

인터넷, 별도 Python 설치, 별도 CUDA Toolkit 없이 사용 가능. 설치본에 Python, Qt, 수치 계산 라이브러리, 예제, GPU 커널 포함.

- 자동 모드는 사용 가능한 NVIDIA GPU를 찾고 초기화가 어려우면 CPU 사용. GPU는 CUDA 12 지원 Windows 드라이버와 연산 능력 7.5 이상 필요. 드라이버는 설치본에 포함되지 않음.
- 평면 처리·회로 구성·축소는 다중 CPU 프로세스. 주파수별 축소 행렬 구성, 복소 선형계 풀이와 잔차 검증은 CUDA 사용. 행렬 한 변이 256을 넘거나 잔차 검증에 실패한 경우 CPU 계산. CPU 전용 설정도 가능.
- CPU 작업 수 자동은 물리 코어와 가용 메모리를 기준으로 결정. 큰 GND 메시의 축소 기저와 행렬 계산에는 CPU 스레드 병행 사용. 작은 도면은 프로세스 생성 생략. 해석점 수와 포트 수에 따라 메모리·디스크 사용량 증가.
- 32코어 워크스테이션은 연산 장치와 CPU 작업 수 모두 **자동**으로 시작. 해석 정보에서 실제 프로세스 수, 장치 이름, CUDA로 계산한 선형계 수를 확인할 것. 형상 처리 비중과 GPU의 배정밀도 성능에 따라 CPU 전용이 더 빠를 수 있음.
- 설정과 해석 결과는 현재 창에만 유지. 원본 SPD를 수정하지 않음.

## 04 / 소스 실행과 설치 파일 빌드

Windows x64, Python 3.12, uv, 한국어 언어 팩이 있는 Inno Setup 사용. 빌드 PC에서 실행할 것.

```powershell
uv venv --python 3.12
uv pip install -r requirements-build.txt
.venv\Scripts\python.exe run_app.py
.venv\Scripts\python.exe -m pytest -q
.\packaging\build.ps1
```

빌드 결과는 `dist`의 설치 파일과 SHA-256 목록. 포함된 PTX의 재생성은 CUDA 소스 수정 시에만 필요하며, 이 경우 빌드 환경에 `nvidia-cuda-nvrtc-cu12==12.0.140` 설치 후 `packaging/compile_cuda.py` 실행.

설치본의 `--self-test`는 내장 예제 해석, 화면 구성, CPU 대조, 임시 Touchstone 저장과 재읽기를 검사합니다. 설치 폴더에서 다음 명령으로 결과 파일 생성 가능. 종료 코드 0은 성공이며, 기록 경로에는 기존 파일이 없어야 합니다.

```powershell
$log = Join-Path $env:TEMP ("spd-pi-" + [guid]::NewGuid() + ".json")
$test = Start-Process -FilePath ".\SPD PI Analyzer.exe" -ArgumentList ('--self-test "' + $log + '"') -Wait -PassThru -WindowStyle Hidden
$test.ExitCode
Get-Content -LiteralPath $log -Encoding utf8
```

제3자 라이브러리 고지는 설치 폴더의 `notices` 참조.
