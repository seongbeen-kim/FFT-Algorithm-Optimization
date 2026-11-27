AD-FWFFT (Anomaly Detection Frequency-Weighted FFT)

■ 파일별 역할

src/original.c : 1차 과제의 원본 FFT 코드

src/baseline.c : 원본 FFT를 성능 비교에 사용하기 위한 연결 코드

src/fft.h : 복소수, Butterfly 연산, FFT 실행 계획 자료구조 및 함수 선언

src/fft.c : FFT 실행 계획 생성 및 전체/부분 FFT 실행

src/dag.c : Butterfly 의존성 역추적 및 필요한 연산 계획 생성

src/cache.c : 회전인자 사전 계산 및 저장

src/ad_fwfft.h : 정상 학습 모델 및 이상 탐색 자료구조 선언

src/ad_fwfft.c : 정상 학습, 가중치 기반 주파수 선택 및 이상 판정 (핵심 코드)

src/experiment.c : 합성 신호를 이용한 실행 시간, 연산량, 검출 성능 비교

src/verify.c : 직접 DFT와의 비교 및 이상 탐색 동작 검증

Makefile : 컴파일, 검증 및 실험 실행 자동화

■ 실행 환경

- OS: Linux (Windows의 경우 WSL 사용 가능)
- 컴파일러: GCC
- 언어: C11
- 최적화 옵션: -O3
- 빌드 도구: GNU Make

■ 실행 방법

압축 해제 후 Makefile이 위치한 디렉터리에서 다음 명령어를 실행한다.

- make : 전체 프로그램 컴파일
- make test : 알고리즘의 정확성 및 정상 동작 검증
- make run : 알고리즘별 성능 비교 실험 수행
- make clean : 컴파일된 실행 파일 제거

■ 실험 결과

make run 실행 시 results 디렉터리에 실험 결과가 저장된다.

실행 시간은 CPU, 컴파일러 및 시스템 부하에 따라 보고서에 기록된 측정값과 차이가 발생할 수 있다.

	