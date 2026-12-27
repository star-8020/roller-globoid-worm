# roller-globoid-worm

휠과 한 몸인 경사 톱니의 양쪽 면에서 롤러 두 줄이 순환하는 장구형 웜기어의 구조와 계산을 공개합니다. 다른 사람이 이 구조를 독점하지 못하게 하려는 방어 공개입니다.
A defensive publication of an hourglass worm gear in which two roller rows recirculate along the flanks of tapered one-piece wheel teeth: structure, drawings and calculation code.

- 한국어: [DISCLOSURE.ko.md](DISCLOSURE.ko.md)
- English: [DISCLOSURE.en.md](DISCLOSURE.en.md)

## 첫 시제품 / First prototype: 휠 320 mm, 20:1
2026-12-27: 아래 그림은 처음 치형입니다. 지금은 [작은 웜 K와 L](square-axis/) 두 안으로 줄였습니다. The pictures below show the first tooth form. The candidates are now the compact worms [K and L](square-axis/).

![320 mm prototype](figures/fig9_prototype.png)

![3D assembly](figures/fig10_assembly.png)

STEP: [step/](step/) (배치 확인용 / for checking the layout only). 2026-12-27: 톱니 옆면 좌표와 토크를 고쳤습니다. Tooth flank coordinates and torque corrected. 처음 조립 STEP은 이웃 롤러가 겹쳐 만들 수 없습니다. `assembly-320_circulation-162.zip`을 보세요. Neighbouring rollers overlap in the first assembly STEP; use `assembly-320_circulation-162.zip`.

## 기본 구조 / Basic structure
![Assembly](figures/fig1_one_piece.png)

**상태 / Status:** 형상과 하중 분담만 계산했고 시제품은 없습니다. Geometry and load sharing calculated only, no prototype.

## 3D 순환 솔버 / 3D roller circulation

[한국어 실행 안내와 검증 범위](circulation/README.ko.md) · RGW320, Ø4 × 11.8 mm.
Run `python -m circulation solve --out run` then `python -m circulation view --out run`.
The interval clearance test covers rigid rollers under the computed spacing law.
[예시 결과와 3D 뷰어 / Example results and 3-D viewer](circulation/example/) (HTML을 내려받아 여세요 / download the HTML and open it).
STEP body checks are separate and sampled. Working contacts need an elastic model.

## 이어지는 자료 / Further work
- [worm-support/](worm-support/): 웜 축을 받칠 베어링 비교 / worm shaft bearings compared (Korean)
- [tooth-form/](tooth-form/): 힘을 받는 롤러가 평균 5개에서 13개로 느는 치형 후보 / tooth form candidate that raises the mean number of loaded rollers from 5 to 13
- [roller-lip/](roller-lip/): 롤러가 넘어지지 않게 잡는 홈 턱 / lip in the groove that keeps rollers from tipping
- [return-path/](return-path/): 방향 전환부를 엔드캡으로 옮긴 회수로 / return path with the turns in the end caps
- [end-cap/](end-cap/): 엔드캡의 상세 형상, STEP, 가공과 조립 순서 / detailed end cap with STEP, machining and assembly order
- [circulation-dynamics/](circulation-dynamics/): 롤러 순환을 시간 순서로 계산한 결과와 영상 / time-stepped roller circulation, with video
- [form-options/](form-options/): 먼저 비교한 치형 안 다섯 가지와 STEP / the first five tooth form options compared, with STEP
- [square-axis/](square-axis/): 직각 축의 안 F부터 L까지 비교, STEP. **첫 시제품 후보를 작은 웜 K와 L로 줄였습니다** / forms F to L with a square axis, with STEP; the first prototype is now narrowed to the compact worms K and L
- [rack/](rack/): 웜휠 대신 웜을 감싸는 오목한 랙을 구동하는 직선 이송 형태, STEP / linear drive with a concave rack that wraps the worm instead of a wheel, with STEP
- [grinder/](grinder/): 기어비 20:1로 웜과 휠을 가는 연삭기 구상, 그림과 영상, 첫 실험 도면 / grinder concept, pictures, video and first test drawings (Korean)

## 계산 다시 하기 / Reproduce
```
pip install numpy scipy matplotlib
cd src
python verify.py            # 검산 / independent check
python twist.py             # 비틀림, 미끄럼 / twist and sliding
python study.py             # results.csv
python results.py           # capacity.csv. 옆면을 다시 찾으려면 --search / add --search to repeat the flank search
python scan2000.py          # 설계 탐색 / design search (plain flank)
python oversize.py          # 굵은 롤러 예압 / preload by thicker rollers
python figures.py           # 그림 / drawings
cd table                    # 테이블 크기 / table size
PYTHONPATH=.. python sizing.py     # 토크, 강성, 수명, 처짐 / torque, stiffness, life, deflection
PYTHONPATH=.. python check3d.py    # 3차원 확인 / independent 3-D check
PYTHONPATH=.. python surfaces.py   # 시제품의 면 좌표와 확인 / prototype surfaces and check (이전 보정형, 좌표 파일을 덮어쓰지 않음 / earlier corrected version, does not write the point files)
cd ../backlash
python clamp.py             # 변형: 부싱을 옮겨 조정 / variant: shifting the bushing
python thrust.py            # 부싱 턱 하중과 효율 / flange load and efficiency
```

## 특허 / Patents
공개자는 이 내용으로 특허를 받지 않으며, 누구나 만들고 쓸 수 있습니다. 다른 사람의 특허에 대한 권리를 주지는 않습니다.
The person disclosing this will not seek patents on it. Anyone may make and use it. No rights under patents of others are granted.

## 라이선스 / Licence
- 코드 / Code (`src/`, `circulation/`, `tests/`, `tooth-form/src/`, `roller-lip/calc/`, `return-path/*.py`, `end-cap/src/`, `circulation-dynamics/src/`, `rack/src/`, `square-axis/src/`): Apache-2.0, [LICENSE](LICENSE)
- 문서, 그림, 좌표, STEP / Text, figures, points, STEP: CC BY 4.0, [LICENSE-docs](LICENSE-docs)
