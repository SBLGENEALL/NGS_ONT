# MCET13 팀 공용 PC 설치

MCET03과 같은 서버에서 별도 Linux 계정 MCET13으로 접속합니다. MCET03의 실행 파일과 결과 폴더는 변경하지 않습니다.

1. 이 브랜치 전체를 ZIP으로 받아 압축을 풉니다. MCET13으로 MobaXterm에 로그인하고 app.py와 mcet13.sh가 바로 아래에 있도록 프로젝트를 /data/user/MCET13/04_ONT/NGS_ONT_team 에 복사합니다. 개인 분석 결과나 암호, SSH 키는 복사하지 않습니다. 셸 파일은 LF 형식을 유지하세요.
2. MCET13 터미널에서 아래 명령으로 점검합니다.

    cd /data/user/MCET13/04_ONT/NGS_ONT_team
    bash mcet13.sh --check

3. Windows 공용 PC에 ONT_MCET13.bat을 복사합니다. 매번 서버 주소를 입력하지 않으려면 BAT의 첫 SERVER_HOST 설정을 기존 MobaXterm 서버 주소로 바꾸거나 Windows 사용자 환경 변수 ONT_SERVER_HOST에 주소만 저장하세요. 암호는 MobaXterm에서 입력합니다.
4. BAT를 실행하고 SSH 터널 탭을 열어 둡니다. 브라우저 주소는 http://127.0.0.1:18513 입니다. 팀 PC 사용 후에는 브라우저와 터널 탭을 닫아 주세요. 서버 UI는 유지됩니다. 재접속은 실행 중인 분석을 재시작하지 않습니다.

## 환경과 저장 위치

- 서버는 127.0.0.1:8513으로 실행됩니다. 계정별 포트는 충돌을 줄이지만 서버 내부의 접근 권한을 제한하지는 않습니다. 팀 계정에서 허용된 자료만 사용하세요.
- MCET13 홈의 conda_envs/NGS_ONT_env 또는 conda_envs/NGS_env 등을 확인합니다. 기존 환경 위치가 다르면 다음처럼 경로 한 줄을 저장합니다. 아래 경로는 실제 환경에 맞게 바꾸세요.

    mkdir -p "$HOME/.config/ont-analyzer"
    printf '%s\n' "$HOME/conda_envs/NGS_ONT_env" > "$HOME/.config/ont-analyzer/env-path"

- 환경이 없다면 사내 패키지 저장소 또는 준비된 Conda 캐시로 environment.yml을 사용합니다. 오프라인 캐시가 완비된 경우에만 다음 명령을 사용할 수 있습니다.

    conda env create --offline -p "$HOME/conda_envs/NGS_ONT_env" -f environment.yml

- Reference 시작 위치는 /data, ONT sample 시작 위치는 /var/lib/minknow/data입니다. MCET13의 폴더 읽기 및 탐색 권한을 확인하세요. 조합 결과는 individual 폴더를 선택합니다.
- 결과와 기록은 NGS_ONT_team/ui_runs 및 NGS_ONT_team/usage_logs에 저장합니다. MCET03의 이전 결과나 세션 설정은 자동 복제되지 않습니다.
- 실행 실패 시 프로젝트 폴더의 ui_launcher.log와 점검 메시지를 확인하세요. 이미 실행 중인 서버에는 코드가 자동 반영되지 않습니다.
