# 롤러 회수로: 방향 전환부를 회전하는 엔드캡으로 (휠 320 mm 시제품)

2026-12-27. 1차 검토다. 제안과 어림이며, 상세 형상은 설계 중이고 만들거나 시험하지 않았다.

**English summary.** Proposed main arrangement: the worm stays in one piece and has straight return slots running from end face to end face. Only the two turns, from raceway to slot and back, are moved into two end caps that are fixed to the worm and rotate with it, like the end plates of a linear roller guide. The turning channel is cut into the inner face of the cap as an open channel, and the end face of the worm closes it. One cap is taken off to fill in the rollers. Two alternatives are also described: a stationary return channel in the cover outside the worm, and a bored worm sleeve on a separate shaft with the return slots cut from the bore. Not built.

2026-12-27 추가: 상세 형상은 [../end-cap](../end-cap/)에 있다. 끝면을 평평하게 자르지 않고 길만 파는 모양으로 바꿨다. / The detailed design is in [../end-cap](../end-cap/).

## 왜 바꾸나
처음 안은 방향 전환부가 한 덩어리 웜 속에 숨어 있어 공구가 닿지 않고 조립도 어렵다.

## 제안: 시작과 끝만 엔드캡으로
공개자의 생각이다. LM 가이드의 엔드캡과 같은 원리다.

- **웜:** 한 덩어리다. 회수로 4개는 끝면에서 끝면까지 곧게 뚫린 4.2 × 12.2 mm 긴 구멍이다.
- **엔드캡:** 웜 양 끝에 고정되어 웜과 함께 돈다. 레이스에서 나온 롤러가 안쪽으로 내려가 곧은 구멍으로 들어가는 길을 캡의 안쪽 면에 열린 홈으로 판다. 웜 끝면이 이 홈의 뚜껑이 된다.
- **부품 수:** 캡 두 개는 원래 설계에도 있어 늘지 않는다.
- **조립:** 한쪽 캡을 열고 롤러를 채운 뒤 닫는다.
- **자리:** 처음 모델에서 방향 전환부의 롤러 중심은 웜 가운데에서 축 방향으로 약 38~42 mm 사이에 모두 들어 있다. 그래서 끝면을 약 38 mm에 두면 전환부 전체가 캡으로 넘어간다.

풀어야 할 점:
- 웜 끝에서 홈의 벽이 얇아진다. 얇은 끝을 두께가 남는 곳에서 끊고 나머지를 캡이 이어받는 방법을 검토하고 있다.
- 캡과 웜의 이음매에 단차가 있으면 롤러가 걸린다. 맞춤 방법과 들어가는 쪽의 경사가 필요하다.
- [새 치형](../tooth-form/)에서는 롤러 길의 한쪽 끝이 웜 가운데 쪽에 있다. 캡은 바깥쪽 끝에만 그대로 쓸 수 있다.

## 함께 검토한 두 가지
![회수 방식 비교](return_types.png)

### 바깥 순환: 고정 덮개로 회수
- 웜 속에 구멍이 없다. 웜 양 끝에 둥근 고리 홈을 두고, 고정된 갈퀴가 롤러를 건져 덮개 속의 길로 돌려보낸다.
- 롤러는 웜 표면의 약 절반 속도로 움직인다. 웜 660 rpm에서 약 1.8 m/s, 회로마다 초당 약 390개다.
- 롤러를 점으로 본 계산(`ring_flow.py`)에서 갈퀴 하나로 두 줄을 받으면 롤러가 부딪히고, 줄 수만큼 두면 흐름이 이어진다. 가는 롤러가 갈퀴에서 비틀리는지는 계산하지 않았다.
- 고리 홈의 롤러가 휠의 이와 부딪히지 않으려면 웜이 약 190 mm로 길어지거나 롤러를 약 15 mm 안쪽으로 가라앉혀야 한다(어림).
- 고정된 바깥 회수로는 DE102012001065B3에 공개되어 있다.

### 축 분리형: 축과 웜 사이로 회수
- 웜 속을 뚫어 회수 홈을 안쪽에서 파고, 따로 만든 축을 끼워 막는다. 방향 전환부는 끝면에서 가공하고 마개로 막는다.
- 홈 바닥과 회수 홈 사이의 벽은 가장 얇은 곳에서 약 5.5 mm다. 강도와 토크 전달은 계산하지 않았다.
- 축과 웜 사이의 회수는 WO2006082934A1에 공개되어 있다.
