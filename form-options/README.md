# 먼저 비교한 치형 안 다섯 가지 (휠 320 mm)

**이어진 비교:** 직각 축의 안 F부터 L까지는 [square-axis/](../square-axis/)에 있고, 첫 시제품 후보는 그 가운데 K와 L로 줄였다. *The comparison continues in [square-axis/](../square-axis/); the candidates are now K and L.*

2026-12-27. 가공과 조립을 쉽게 하려고 간단히 계산하고 3D로 그린 안이다. 어느 것도 정하지 않았고, 만들거나 시험하지 않았다. 기준은 [웜 축을 3.4° 기울인 치형](../tooth-form/)과 [처음 치형](../step/)이다.

**English summary.** Five quickly screened variants for the 320 mm prototype. A: the tilted-axis form with the worm divided into two identical rings on a straight shaft, one turned round; each ring carries one direction of load, so turning one ring slightly and clamping it removes backlash, and the inner end faces become reachable for end caps. B: thicker rollers, 5 × 15.8 mm, and 32 teeth. C: a short, slim worm at 190 mm centre distance. D: half the tilt. E: worm axis square to the wheel with the first tooth form and 5 × 15.8 mm rollers. Screening calculations only; none chosen, built or tested.

| 안 | 웜 축 기울기 | 롤러, mm | 이 수, 기어비 | 힘을 받는 롤러, 평균 | 토크 평균 / 약한 순간, N·m | 휠 최고 rpm | 웜 |
|---|---|---|---|---|---|---|---|
| 처음 치형 | 0° | 4 × 11.8 | 40, 20:1 | 5.3 | 1,080 / 660 | 33 | 한 덩어리 |
| 기울인 치형 | 3.4° | 4 × 11.8 | 40, 20:1 | 12.7 | 2,060 / 1,870 | 21 | 한 덩어리, 21 kg |
| **A** 두 조각 웜 | 3.4° | 4 × 11.8 | 40, 20:1 | 12.7 | 2,060 / - | 21 | 고리 2개와 축 |
| **B** 굵은 롤러 | 4.7° | 5 × 15.8 | 32, 16:1 | 9.3 | 2,200 / 1,750 | 25 | 한 덩어리 |
| **C** 짧고 가는 웜 | 3.85° | 4 × 11.8 | 40, 20:1 | 9.4 | 1,450 / 1,120 | 29 | 지름 139, 길이 169 mm, 약 10 kg |
| **D** 절반 기울기 | 1.7° | 4 × 11.8 | 40, 20:1 | 6.4 | 1,290 / 890 | 23 | 한 덩어리 |
| **E** 직각 축 | 0° | 5 × 15.8 | 32, 16:1 | 5.2 | 1,460 / 760\~950 | 39 | 지름 143, 길이 116 mm, 약 10 kg |

토크는 최대 접촉 압력 2000 MPa에서의 계산값이다. 2026-12-27: E의 약한 순간을 950에서 760\~950으로 고쳤다. 롤러 위치에 따라 달라진다. 어림 계산이라 안끼리 견주는 데만 쓴다. C의 축 사이 거리는 190 mm, 나머지는 200 mm다.

## A. 두 조각 웜
![A](A_two-piece-worm.png)

기울인 치형은 그대로 두고 웜을 곧은 축에 끼우는 고리 두 개로 나눈다. 두 고리는 같은 부품이고 하나를 뒤집어 끼운다. 고리 하나가 한 방향 하중만 받으므로, 한쪽을 조금 돌려 백래시를 맞춘 뒤 클램프한다. 고리 안쪽 끝면이 열려서 롤러 길의 안쪽 끝에도 [엔드캡](../end-cap/)을 붙일 여지가 생긴다. 웜 부품이 1개에서 3개로 늘고, 축 기울기는 그대로다. 고리의 고정과 회수로는 아직 그리지 않았다.

## B. 굵은 롤러
![B](B_thicker-rollers.png)

이가 굵고 수가 적어 깎기가 수월하다. 축을 더 기울여야 하고, 웜 속에 회수로를 낼 자리가 좁다.

## C. 짧고 가는 웜
![C](C_short-worm.png)

웜이 절반 무게라 작은 연삭기에 올리기 좋다. 허리가 지름 70 mm로 가늘어 회수로를 낼 자리가 준다.

## D. 절반 기울기
![D](D_half-tilt.png)

기울기를 절반으로 줄이면 토크가 크게 준다. 하우징과 연삭기는 여전히 기울여 맞춰야 한다. 기울이는 효과를 보여 주는 비교용이다.

## E. 직각 축
![E](E_square-axis.png)

처음 치형에 굵은 롤러를 쓰고, 웜이 덮는 범위를 앞뒤 20°로 넓혔다. 축이 직각이라 하우징과 연삭기 맞추기가 가장 쉽다. 여러 롤러가 함께 받는 효과는 없다. 직각 축에서 바깥쪽을 보는 면으로 받는 방식도 계산했으나 롤러가 2\~3개만 물려 뺐다.

## 파일
안마다 STEP을 압축해 두었다: [A](A_two-piece-worm.zip), [B](B_thicker-rollers.zip), [C](C_short-worm.zip), [D](D_half-tilt.zip), [E](E_square-axis.zip). 휠은 일부 각도만 넣었고, 회수로와 롤러를 잡는 턱은 없다. B, C, D, E는 회전할 때 웜과 휠이 부딪히지 않는 것을 확인했고, A는 같은 모양인 기울인 치형에서 확인한 결과를 따른다.
