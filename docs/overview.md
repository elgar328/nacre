# nacre

순수 Rust CAD 커널. 정확한 b-rep(NURBS/해석적 곡면)을 진실로 보관하면서, append-only 단일 참조 저장과 출처 태그 근사를 결합한 하이브리드 설계. 목표는 정밀 기계 CAD(STEP 출력 포함), 개인 프로젝트.

이 파일은 불변 규칙이다. 설계의 「왜 이 모양인가」와 타입은 `docs/design.md`, 지금 하는 일과 남은 일은 `docs/todo.md`. **작업 전 overview 는 전부 읽는다. design 과 todo 는 앞부 — design 은 어떤 변경이든 닿는 「어디서나 닿는 규칙」 부, todo 는 지금 하는 일과 고를 일·알려진 결함인 「보류」 앞 — 를 전부 읽고, 나머지(design 의 「층과 하위 체계」, todo 의 「보류」부터 끝)는 그 작업이 닿는 절만 읽는다** — 절 목록(`grep -n '^#' docs/design.md docs/todo.md`)과, 손댈 파일·타입·함수의 이름으로 그 문서를 grep 해 걸리는 절이 그것이다. 작업이 넓어지면 새로 닿는 절을 그때 읽는다. 코드를 바꾸는 계획(고침·성능 포함)을 세우기 전에는 「가지 말 것」 절의 첫 칸(「하지 말 것」)을 통째로 읽고(`awk -F' \\| ' '/^## 가지 말 것/{f=1} f{print $1}' docs/design.md`), 계획이 닿는 행은 이유까지 읽는다 — 주제를 가리지 않는 표라 일부 행만 읽으면 같은 길을 다시 간다. 문서에 사실을 적거나 고치기 전에는 그 이름으로 `docs/` 를 grep 한다(「문서 규칙」 4·5).

## 이름

nacre = 진주층(자개). 한 겹씩 침착만 되고 이미 만든 겹은 절대 고쳐지지 않으며(append-only), 그 층상 구조 덕분에 원료 광물보다 수천 배 강해진다(robustness).

## 절대 원칙 (설계의 DNA — 위반 금지)

1. **정확 기하가 진실이다.** 평면·원통·구·NURBS는 해석적 형태로 영구 보관한다. 메시는 파생물(캐시)이다. 메시를 진실로 만들지 않는다.
2. **모든 객체는 append-only 저장소(`Store<T>`)에 한 번만 존재하고 `Handle<T>`로만 참조된다.** 수정·삭제 없음. 동일성은 Handle 비교(정수)이지 좌표 비교(부동소수점)가 아니다. Handle 유효성은 자기 Model 안에서만 성립한다.
3. **연산 이력을 보존한다.** 모델은 연산 로그의 재생 결과다. replay 보장은 「동일 로그·동일 파라미터 → 동일 모델」까지. 파라메트릭 편집(로그 중간 수정)은 v1 비목표.
4. **tolerance는 「발견된」 교차에만 존재한다.** 구성 시 동일성을 아는 점에는 tolerance 개념 자체가 없다. 이 구분은 정점의 실현 캐시가 든다: 좌표에는 증명된 축별 경계가 있거나(`Realized` — 정의에서 실현됨), 싼 도로가 멈춰 아직 안 된 것이거나(`Ceiling` — 더 물으면 답이 있다), 실현이 뒤에 없다(`Unrealized`). 경계는 좌표가 참값에서 얼마나인지이지 tolerance가 아니다. 발견된 점도 좌표의 증명된 경계만 든다 — 배열의 seam 표는 정점이 받을 실현 캐시(`SeamVertex.cache`)를 들고, 자기접촉 체는 그 경계를 읽는다. 잔차(담체까지의 거리)는 좌표가 참값에서 얼마나인지를 말하지 않으므로 어디에도 싣지 않는다.
5. **진실/캐시 분리.** 교차곡선 = 곡면쌍(진실) + 평가 가능한 곡선(캐시), 모델 = 연산로그(진실) + tessellation(캐시), 정점 = 곡면들(진실) + f64 좌표(캐시), 인접 = 위상 store(진실) + 쓰는 쪽이 짓는 Adjacency. 캐시는 언제든 버리고 재생성할 수 있다.

## 범위 (비목표 — 요청받아도 커널에 넣지 않는다)

순수 기하 커널만: 기하·위상·수치봉합·연산·tessellation·검증까지. **제외:** GD&T/PMI(제작공차), 스타일·색상·레이어·visibility, 제작자·승인·날짜, 제품구조·조립·리비전. 코드-CAD 스크립트의 편의(다중 솔리드 값, 다인수 불리언, 패턴·미러, 값 의미론)와 메시 파일 쓰기도 커널 밖 — 편의 레이어(`nacre-kit`, 워크스페이스 밖 별도 리포)의 몫이다. 커널은 영구 Handle만 제공하고 응용이 사이드카(`HashMap<Handle<_>, 응용데이터>`)로 매단다.

**설탕 vs 커널 판별 기준.** 편의 레이어는 커널 op을 **조합**만 한다. 새로운 exact 술어 판단(내/외·일치·방향)이 필요해지는 순간 그것은 커널 몫이다. 근거: exactness 규율(간접 술어·정점의 정의·`validate`)이 전부 커널에 살아서, 앱이 f64로 포함 판정을 시작하면 커널이 없앤 「조용히 틀림」이 한 층 위에서 소비자마다 다르게 부활한다. 예 — 다인수 fuse/cut/common(fold)·다중 솔리드 값·섬마다 extrude 호출 = 설탕; 구멍 있는 스케치(`Profile2d` 다중 루프)·링 중첩 판정 = 커널.

`nacre-step`은 커널 Model을 AP242 형상 서브셋 엔티티로 번역하는 어댑터다(직렬화 백엔드는 교체 가능). STEP 가져오기는 v1 비목표 — healing·근사→정확 승격·히스토리 없는 dumb solid를 동반하므로 앱 레이어 전제다.

## 불리언 전략

자체 구현을 커버리지 사다리로 쌓는다. **OCCT에 위임하지 않는다.**

- **M5 평면 솔리드.** 평면-평면 교차는 닫힌 형식 직선, 내/외 판정은 exact 술어. 엔진은 **평면 클래스당 셀 복합체 하나**(`nacre-ops::arrangement`, 문헌의 winding 단일 배열)다. 실패하는 배치마다 경로를 덧대지 않는다 — 새 결함은 그 엔진을 일반화해서 닫는다.
- **M6 해석 곡면**(평면·원통·원뿔·구·토러스). 교선이 저차 대수 곡선이라 행진 없이 정확 판정.
- **M7 일반 NURBS SSI.** 출처태그 메시 → 조합 결정 → 정확 곡면 스냅백. 연구 구간.
- 커버리지 밖 입력은 `BoolError::Rejected`로 **이름 붙여 거절**한다. 조용히 틀리지 않는다.

## OCCT / 외부 코드 규칙

- **OCCT는 오라클(dev 테스트 채점자) 전용.** 제품 경로에 위임·링크 없음. 연동은 out-of-process(STEP 왕복), macOS는 `brew install opencascade` 1순위 / uv+OCP 폴백. 헬퍼는 `tools/occt-helper/`, 프로토콜 `helper <fuse|cut|common> <a> <b> <out>` + exit 0/1/2 + stdout key-value 줄(design 「OCCT 오라클(`nacre-oracle`)」).
- **OCCT 코드는 읽되 베끼지 않는다** — LGPL-2.1이라 번역·차용은 라이선스 오염이고, OCCT 아키텍처가 딸려와 우리 설계와 충돌한다.
- **알고리즘 차용 가능 소스:** Manifold(Apache-2.0), 문헌(Piegl & Tiller *The NURBS Book*, Hoffmann).
- **제품 경로의 의존성은 순수 Rust다 — 성능을 이유로도 예외를 두지 않는다.** 목표 환경이 브라우저(`wasm32-unknown-unknown`)이고, C 의존은 거기서 빌드되지 않는다.

## 정밀도 인프라

- **판정(부호)은 좌표가 아니라 정의로 한다.** 전부 유리수면 exact 적응 술어(`nacre-predicates`)로 끝난다. 모션이 좌표를 무리수로 만들면 **CIP**(`nacre-judge`)가 받는다 — 점을 `정의 + 방향별 tol`로 들고, sound 필터로 거르고, 못 거르면 정밀도를 올린다. 틀린 부호는 결코 내지 않는다.
- **고정밀 층은 `astro-float`(순수 Rust 임의정밀).** 임의정밀 유리수(`Rat`)는 **정의**에 쓰고 반복 계산에는 쓰지 않는다(비트 폭발).
- **판정의 정밀도는 상수가 아니라 모델이 정한다.** 필요한 비트를 조건수에서 계산해 **한 번에 점프**한다(배증 아님). 상한 `JUDGE_PREC_CAP`은 정확성이 아니라 비용 한계다.
- **증명하지 못한 판정은 조용한 0이 아니다.** 일치 정밀도보다 가깝다고 *증명되면* 일치로 처리하고 근거를 보고하며(`boolean_with_report`), 못 좁히면 원인에 이름을 붙여 거절한다(`JudgeExhausted`·`DegenerateWitness`·`PrecisionBudget`). 사용자에게 되묻지 않는다.
- **정확한 점은 정의에서 실현하고, 호출자가 고른 정밀도로 올린다**(`nacre_ops::realize_vertex`). f64 좌표를 만드는 통로는 실현 하나다. 실패를 삼키지 않는다.
- `validate` 는 순수 함수이고 테스트·proptest·census·오라클이 연산마다 부른다(연산 자신은 부르지 않는다 — `nacre-ops` 는 `nacre-validate` 에 dev-의존만 한다). 오일러-푸앵카레는 내부 루프 항 포함형 `V−E+F = 2(S−G) + L_i`.
- proptest로 불변식(멱등성·부피보존·불리언 대수)과 OCCT 오라클 diff.

## 마일스톤

M1 뼈대(Store/Handle, 평면·직선, 정육면체, validate, STEP 출력) → M2 스케치·extrude·replay·STEP → M3 곡선기하(NURBS·Arc·Cylinder, tess 출처태그) → M4 면 위 작업(면 프레임 위 돌출 + 불리언, 오라클 가동) → M5~M7 불리언 사다리. 상세는 `design.md` 「마일스톤 사다리」, **현재 위치는 `todo.md` 의 맨 위 항목**이다.

## 작업 스타일

- 큰 덩어리 말고 작은 단위로. 각 단위는 테스트를 남기고 끝낸다. **인프라(검증·테스트)가 코드보다 먼저다.**
- **처음부터 근본 규칙으로 짓는다 — 계획도, 고침도.** 먼저 «무엇이 참이어야
  하는가»를 개수·예외 없는 한 문장으로 적고 그 규칙을 설계한다. 규칙에 개수(«둘이면»)나 예외 갈래(«단, …면 남긴다»),
  특정 배치만 비켜 가는 갈래가 들어가면 땜빵의 신호다 — 일반 규칙을 찾는다(OCCT·문헌은 대개 개수 없는 꼴을 든다). 같은
  명제는 한 함수가 답한다. 비용(배관·시험 호출 수)은 덜 근본인 길을 고를 이유가 아니다. 근본 규칙을 한 단위에 다 담을 수
  없으면 덧대지 않고, 그 이유와 남는 범위를 계획 단계에서 먼저 말한다. 권하는 안은 범위 사다리를 든다: 이 자리 · 이 연산 ·
  모든 연산 · 타입과 불변식의 네 단마다 고침을 적고, 고른 단의 위가 필요 없는 까닭을 잰 수나 코드로 댄다. «근본이냐»는
  물음에 답을 바꾸려면 새로 드러난 사실을 댄다 — 없으면 처음 답의 근거를 다시 보인다.
- **다음 일 고르기.** 다음 능력 단위(todo 「다음 — 사용자가 만나는 한계」)를 먼저 정하고, 결함·정비 항목은 네 물음 가운데
  하나라도 «예»면 그 능력 앞에, 아니면 뒤에 둔다: 조용히 틀린 답을 내는가(거짓 거절은 한계라 능력 쪽에 선다), 모든 단위가
  지나는 인프라(관문·오라클·계측)인가, 새 코드가 쓰일수록 커지는 부채(사본·갈린 규약·한 명제를 여러 함수가 답함)인가, 그 능력
  단위가 닿는 코드·명제에 걸치는가. 마지막 물음은 계획할 때 손댈 파일·타입·함수 이름으로 todo 를 grep 해 답하고, 걸린 항목은
  그 계획의 첫 단계가 된다.
- 커밋은 작게, 의미 단위로. **커밋 본문이 그 단위의 기록이다** — 무엇을 재고 무엇이 반증됐는지는 거기 적는다.
- 크레이트는 필요해질 때 추가한다.
- **모듈의 자리.** 여러 단계·관심사를 담은 모듈은 폴더다(`src/arrangement/` — 줄 수는 신호지 규칙이 아니다). `mod.rs` 는 그 모듈의 **어휘와 선언**이다: 둘 이상의 단계가 주고받는 타입, 매크로, `mod` 줄, 재수출. 단계는 파일 하나씩. 타입의 필드는 올리지 않는다 — 다른 파일이 필드를 읽어야 하면 그 타입은 단계 사이의 기록이므로 `mod.rs` 로 간다(private 은 정의 모듈과 그 **후손**에서 보인다). 자기가 한 단계인 타입은 필드를 쥐고 다른 단계가 부르는 메서드만 `pub(super)` 로 연다. 함수의 `pub(super)` 는 「이 단계의 입구」라는 뜻이고, 두 파일이 서로를 부르면 그 둘은 한 단계다. 자식 파일은 `use super::*;` 로 시작한다 — 그래서 `mod.rs` 안의 **정의**는 glob 이 들여온 같은 이름을 가리지만 자식에서 재수출한 이름은 못 가린다(`arrangement` 의 `boolean`·`Wall` 이 `mod.rs` 에 있는 이유). **계측의 자리**: 엔진의 어휘를 이름하는 계측은 그 모듈의 것이고 파일만 `src/tests/probes/` 로 내보낸다(`#[path]` 로 마운트해 모듈은 제자리에 둔다 — 최상위로 올리면 거는 쪽과 이름하는 쪽이 양방향 간선을 만들어 순환이 는다). 아무것도 이름하지 않는 계측만 최상위로 간다(`phase`).
- **파일 경로에 기대는 테스트가 열넷 있다.** 저장소를 경로로 읽는 스캔 아홉 — 걷기는 `walk.rs` 하나다 — `tests/instruments/module_graph.rs`(`src` 의 모듈 파일을 읽어 간선을 센다), `tests/instruments/silencers.rs`·`tests/instruments/reject_calls.rs`(둘 다 `src` 전체를 걷는다), `tests/instruments/comparators.rs`·`tests/instruments/vec_arith.rs`(워크스페이스의 `crates/*/src` 를 걷고, 허용 목록을 파일 경로와 개수로 든다), `tests/instruments/disallowed.rs`(`crates/*/src`·`crates/*/tests` 를 걷고 `clippy.toml`·`Cargo.toml`·`.cargo/config` 를 읽으며, 허용 목록을 파일 경로와 개수로 든다), `tests/instruments/manifest.rs`(`crates/*/Cargo.toml` 을 읽는다), `tests/instruments/markers.rs`(`crates/`·`docs/`·`tools/` 를 걷고 루트의 글 파일을 이름으로 읽으며, 허용 목록을 파일 경로와 개수로 든다), `tests/instruments/history_words.rs`(`markers.rs` 가 걷는 파일 가운데 `.rs`·`.md` 를 읽고, `CHANGELOG.md` 를 이름으로 빼고 `docs/design.md` 의 「가지 말 것」 절을 건너뛴다) — 과, 가드가 울린 **파일**을 경로로 고정하는 `tests/reject_census.rs`, 세 문서를 이름으로 읽는 `tests/instruments/doc_budget.rs`, overview 의 관문 블록을 읽는 `tools/tests/test_gate.py`, `tools/probe.rs` 를 경로로 짓는 `tools/tests/test_probe.py`, `nacre/tests/facade.rs`·`CHANGELOG.md`·`tools/public-api/`·`crates/` 의 시험 이름을 읽는 `tools/public_api_checks.py`. 파일을 옮기면 스캔은 걷는 범위 밖으로 나간 파일을 조용히 놓칠 수 있고 `reject_census`·`doc_budget` 은 빨개진다: 옮긴 뒤 위반을 심어 빨개지는지 본다. `markers.rs` 는 루트를 이름으로 읽으므로, 루트에 새 글 파일을 두면 그 목록에 더한다. `nacre/tests/facade.rs` 도 `Cargo.toml` 을 읽지만 제 것을 `CARGO_MANIFEST_DIR` 로 읽어 옮김에 흔들리지 않는다.
- **테스트의 자리.** 단위 테스트는 제품 파일 안이 아니라 `src/tests/<모듈>.rs` 에 산다(제품 모듈의 자식으로 남도록 `#[path]` 로 선언한다 — private 항목을 본다). **자식은 테스트가 시험하는 그 모듈의 자식이다** — 단계 파일(`planes/cyl_gate.rs`)의 private 을 시험하는 테스트는 부모(`planes`)가 아니라 그 단계 파일이 마운트한다(`src/tests/cyl_gate/`). 부모에 두면 그 항목을 `pub(super)` 로 열게 되고, 그러면 «단계의 입구»라는 표시가 거짓이 된다. 2,000줄을 넘으면 `src/tests/<모듈>/` 폴더로 주제별로 나눈다. 200줄 미만이고 proptest 가 없으면 인라인으로 둬도 된다. 테스트를 한 단 깊은 모듈로 옮기면 `super::` 의 뜻이 바뀐다 — 옮긴 뒤 `super::`·`self::` 경로를 훑는다.
- **proptest 시드는 테스트 파일 옆에 자동으로 기록되고 커밋한다**(`<파일>.proptest-regressions`). 단위 테스트의 `proptest!` 블록은 `WithSource` 설정을 달고 `src/tests/` 아래에만 산다 — 기본 설정은 시드를 크레이트 루트의 별도 트리에 써서, 파일을 옮기면 조용히 끊긴다.
- **픽스처는 한 벌** — `crates/nacre-ops/tests/support/`(`fixtures.rs`·`stated.rs`)를 단위·통합 테스트가 함께 읽는다. 제품 조작으로 짓는 원통·상자·pad/pocket·홈 판 정육면체(`pocketed_cube`)는 `nacre_ops::fixtures`(`test-util`) 한 곳이고 다른 크레이트의 테스트도 그것을 부른다 — 원통·상자 원시체 문은 없다(topo 의 `test-util` 에 남은 것은 틀린 모델을 심는 문·`reversed_shell`·`plane_name_through`·계측이다). 상자는 «바닥 + 높이»다(`cuboid_on`): 두 모서리로 적은 `cuboid` 는 높이가 f64 의 최단 십진수로 실릴 때만 짓고, 아니면 패닉한다(압출의 거리는 그 십진수로 읽힌다). 본문이 같은 헬퍼만 합친다(같은 이름 ≠ 같은 일). `census.rs`·`reject_census.rs` 는 코퍼스를 동결하려고 자기 픽스처를 들고, 공용 문은 상자와 원통(`nacre_ops::fixtures::cuboid`·`cylinder_with_seam`)만 부른다.
- **프로세스 전역 상태를 읽는 테스트는 자기 바이너리를 갖는다**(`census`·`reject_census`·`wide_datum_cost`) — 같은 프로세스의 어떤 불리언이든 그 카운터를 움직인다. 같은 바이너리 안의 계측(`ledger::Ledger`)은 행마다 **주인**(그 일을 시킨 테스트)을 싣는다: 일을 `ledger::owned` 안에서 돌리고 `mine()` 을 읽으면 **개수를 단언할 수 있고**, 전칭은 바이너리 전체(`all()`)에 건다. 개수를 적을 때 두 가지가 그 수를 움직인다 — 거절되는 픽스처는 빌드마다 하는 일의 양이 달라(병렬은 첫 오류 뒤 남은 클래스도 평가한다) 하한으로 두고, `debug_assertions` 빌드는 배열을 reuse 없이 한 번 더 도는 **참조 실행**을 하므로 추적 단계의 행은 두 벌이다(그 이유를 수 옆에 적는다).
- **계측의 문.** 읽는 쪽이 테스트뿐인 계측은 제품 빌드에 아무것도 남기지 않는다 — 카운터도, 기록하는 호출도. 자기 단위 테스트만 읽으면 `cfg(test)`(`nacre-exact` 의 반올림 상승 카운터), 통합 테스트나 다른 크레이트가 읽으면 `test-util`(topo 의 push 계측·`nacre_ops::reject_census`·`nacre_judge` 의 `climb_census`) — 통합 테스트는 `cfg(test)` 가 꺼진 라이브러리를 링크하기 때문이다. 근거는 소비자와 발행 표면이지 비용이 아니다: 실패·상승을 이미 정한 경로처럼 싼 자리도 같다. **스파이크의 계측 줄**은 `tools/probe.rs` 를 `include!` 해 `probe!` 로 쓴다(`eprintln!`·`writeln!` 이 아닌 까닭과 쓰는 법은 그 파일).
- 기하 코드 버그는 눈으로 잡는다 — 애매하면 예제로 OBJ를 덤프해서 확인한다(출력은 `target/` 아래).

### 문서 규칙

| 내용 | 집 |
|---|---|
| 불변 규칙·범위·관문 | `docs/overview.md` |
| 설계 — 왜 이 모양인가, 타입, 「가지 말 것」 표 | `docs/design.md` |
| 지금 하는 일·다음·알려진 결함·보류 | `docs/todo.md` |
| 릴리스 절차 — 버전·CHANGELOG·crates.io 발행 | `docs/RELEASING.md` |

1. **현재형만 적는다.** 「지금 무엇이 참인가」만. 고친 흔적·날짜·작업 번호·경위를 덧붙이지 않는다 — 바뀌면 그 문장을 **고쳐 쓴다**. 결정을 받치는 측정치는 경위가 아니므로 남긴다.
2. **역사는 git이 든다.** 경위는 커밋 본문에. 재 보고 버린 접근만 `design.md` 의 「가지 말 것」 표에 한 행으로 남긴다(무엇을 · 왜 · 커밋). 첫 칸은 홀로 그 접근을 알아볼 수 있게 쓴다(첫 문단의 읽기 규칙).
3. **`todo.md` 의 끝난 항목은 체크하지 않고 지운다.** 항목은 번호가 아니라 이름을 갖는다.
4. 같은 사실을 두 곳에 적지 않는다. 다른 문서의 내용은 절 **이름**으로 가리킨다.
5. 규칙이 `design.md` 에 살려면 코드에 집이 있어야 한다 — 코드에 없는 이름을 현재형으로 가르치지 않는다. 타입을 바꾸는 변경은 `design.md` 의 그림을 같은 커밋에서 고친다.
6. 소스 주석도 같다: 코드가 **왜 이 모양인지**를 현재형으로. 문서의 절 번호·작업 번호·날짜를 인용하지 않는다. 이유는 옛 동작 이야기가 아니라 논증으로 쓰고, 옛 코드에서 잰 숫자는 그 숫자가 잰 **버린 대안의 속성**으로만 남긴다(«X 가 없으면 이렇다»는 아무도 재지 않은 새 주장이다). 어느 자리에 두는지는 규칙 9.
7. **한 주석 문장이 제 값을 하는가는 «지우면 주장이 사라지는가»로 판단한다.** 주장은 넷이다 — 불변식·전제 · 측정치 · 거절한 대안 · 위험. 사라지는 것이 강조·되풀이·코드의 재진술뿐이면 그 문장은 간다. 같은 주장을 한 덩어리 안에서 두 번 말하지 않는다.
8. **중요도 표시(`★`·`⚠` 류)를 넣지 않는다.** 무게는 문장이 말한다 — 위험이면 위험을, 전제면 전제를 적는다. `tests/instruments/markers.rs` 가 소스·문서·도구의 글을 훑어 지킨다.
9. **주석은 읽는 사람의 자리에 둔다.**
   - **공개 API 의 doc(`///`·`//!`)** — 파사드 `nacre` 가 내보내는 `pub` 항목 가운데 `#[doc(hidden)]` 이 아닌 것, 사용자가 `nacre` 의 문서에서 읽는 것(층 크레이트도 docs.rs 에 따로 렌더되지만 약속하는 API 는 파사드뿐이다 — `crates/LAYER-README.md`; `test-util` 뒤 항목과 숨은 항목은 렌더되지 않는다 — 무엇이 숨는가는 design 「파사드 `nacre`」) — 은 커널을 쓰는 사람의 설명서다: 무엇을 하는가, 입력·출력, 어떤 이유로 거절하는가, 무엇을 보장하는가, 예. «왜»는 호출자가 그 때문에 다르게 해야 할 때만 적는다. 내부 기계의 이름·구현의 사정·버린 대안은 적지 않는다 — 그런 «왜»는 지우지 않고(규칙 7) 아래 자리로 옮긴다. 이름은 관문이 잠근다(「관문」의 `cargo doc` 문단).
   - **그 밖의 doc** — 비공개·`pub(crate)`·숨은 항목, 파사드가 보이지 않는 `nacre-judge`·`nacre-predicates` 항목, 시험 — 은 고치는 사람의 것이다: 그 항목의 약속(불변식·전제)과 왜 이 모양인지.
   - **본문 주석(`//`)** 은 바로 아래 코드의 «왜» — 그 자리에서 버린 대안·측정·위험.
   - **여러 모듈에 걸친 «왜»** 와 구조는 `design.md` 에 둔다 — 어떤 변경이든 닿는 규칙이면 앞의 「어디서나 닿는 규칙」 부에.
   - 어느 자리든 다른 모듈이 하는 일은 산문으로 옮겨 적지 않고 그 항목을 가리킨다 — doc 에서 풀리는 자리는 intra-doc 링크로(저쪽 이름이 바뀌면 문서 관문이 깨진다), 고치는 사람의 doc 에서 풀리지 않는 자리와 본문 주석은 코드 스팬으로(「관문」의 `cargo doc` 문단). 옮겨 적은 남의 동작은 저쪽이 바뀌어도 아무도 고치지 않는다(규칙 4 의 소스판). 코드의 구조를 세는 주장(호출처 수·변종 수·고정물 수·«이 갈래로 오는 호출자는 없다»)은 시험이나 단언이 잠글 때만 적고 그 잠금을 가리킨다 — 실행을 잰 측정(«스윕에서 한 번도 울리지 않는다»·«91,394 가운데 454»)은 규칙 1·6 대로 남는다.
   - 공개 doc 밖의 이미 있는 주석은 한꺼번에 옮기지 않는다 — 그 코드를 만질 때 이 자리로 다듬는다.
10. **경위를 말하는 고정 표현은 `tests/instruments/history_words.rs` 가 소스 주석과 문서를 훑어 막는다** — 낱말 목록은 그 파일의 `PHRASES`·`PHRASES_KO`, 그리고 작업 칸 번호·가족 코드·커밋 해시. `design.md` 의 「가지 말 것」 절은 규칙 2 대로 경위와 커밋을 적는 자리라 이 스캔은 읽지 않는다. 글자 스캔이라 덫이지 증명이 아니다 — 낱말을 피한 경위는 규칙 1·6 으로 판단한다.
11. **문서의 크기는 `tests/instruments/doc_budget.rs` 의 상한 안에 둔다** — 세션이 읽는 비용이 크기를 따른다(첫 문단의 읽기 규칙). 상한을 넘으면 그 변경이 닿은 절에서 다른 곳에 이미 있거나(규칙 4·9) 낡은 문장을 덜어낸다. 정말 늘어야 하면 상한을 올리고 커밋 본문에 왜인지 적는다(「가지 말 것」은 규칙 2 대로 행이 느는 자리라 이쪽이 보통이다). 하한이 있는 부분이 그 아래로 줄면 상한을 내린다 — 줄인 뒤의 빈 여유가 조용히 다시 차지 않게.

### 관문 (한 단위를 닫기 전에 도는 것) — 여기가 유일한 원본이다

`python3 tools/gate.py` 가 이 블록을 줄마다 돌고(백그라운드로) 줄 뒤에 읽을 것 — CPU 확인·census 비교·rayon — 도 읽는다. 블록의 사본은 커밋 훅이 옮겨 도는 몇 줄뿐이다. 둘 다 코어 넷을 남기고 낮은 우선순위로 돌고(perf 줄 빼고), 관문이 통과한 줄을 훅은 같은 내용의 커밋에서 건너뛴다(`tools/passed.py`) — 관문은 커밋할 내용 그대로에서 돈다.

```sh
cargo fmt --all -- --check                                               # [글]
cargo clippy --workspace --all-targets -- -D warnings                    # [글]
cargo test --workspace --no-fail-fast
cargo test -p nacre-ops --no-default-features                          # 순차 빌드 = wasm 제품
cargo clippy -p nacre-ops -p nacre-judge --no-default-features --all-targets -- -D warnings   # [글]
cargo clippy -p nacre-ops --all-features --all-targets -- -D warnings   # [글] 추적 기능(`reject-trace`·`tangency-trace`) 뒤의 코드
cargo tree -p nacre-ops --no-default-features -e normal,dev > target/tree-serial.txt   # [글] rayon 이 없어야 한다
cargo test -p nacre-ops --test census -- --ignored --nocapture > target/census-debug.txt
cargo test -p nacre-ops --release --test census -- --ignored --nocapture > target/census-release.txt
cargo test -p nacre-ops --no-default-features --test census -- --ignored --nocapture > target/census-serial.txt
cargo test -p nacre-ops --test reject_census
cargo test --workspace --no-fail-fast -- --ignored --skip measure_
cargo test -p nacre-ops --test perf -- --ignored                       # perf 의 fold 를 debug_assert 아래서 — 시간은 읽지 않는다
top -l 2 -n 5 -o cpu -s 1 -stats command,cpu > target/cpu-before-perf.txt   # CPU 확인(perf 문단) — 걸리면 perf 줄만 다시 돈다
cargo test -p nacre-ops --release --test perf -- --ignored --nocapture --test-threads=1   # 성능은 release로 따로, 하나씩
RUSTDOCFLAGS="-D warnings -A rustdoc::private_intra_doc_links" cargo doc --workspace --no-deps --document-private-items                  # [글] intra-doc 링크, 비공개 항목까지 — 훅도 돈다
RUSTDOCFLAGS="-D warnings -A rustdoc::private_intra_doc_links" cargo doc --workspace --no-deps --document-private-items --all-features   # [글] 기능 뒤 항목의 doc
cargo build --workspace                                                  # [글] 테스트 기능을 끈 제품 빌드 — 경고 0
cargo build --release -p nacre-ops                                       # [글] debug_assertions 를 «끈» 빌드 — 경고 0
python3 -B -m unittest discover -s tools/tests -t tools                  # [글] 도구의 시험 — 이 블록을 읽는다
python3 tools/public_api.py --check                                      # [글] 파사드의 약속 — nightly rustdoc JSON
v=$(sed -n 's/^rust-version = "\(.*\)"$/\1/p' Cargo.toml) && cargo "+$v" check -p nacre --lib && cargo "+$v" check -p nacre --lib --no-default-features   # 선언한 rust-version 으로
cargo check -p nacre --no-default-features --target wasm32-unknown-unknown   # 파사드 단독 wasm — 형제 줄은 소비자의 의존을 더해 짓는다
(cd ../nacre-kit && cargo fmt --all -- --check && cargo clippy --all-targets -- -D warnings && cargo test && v=$(sed -n 's/^rust-version = "\(.*\)"$/\1/p' Cargo.toml) && cargo "+$v" check --lib && cargo "+$v" check --lib --no-default-features)
(cd ../nacre-playground/wasm && cargo clippy --all-targets -- -D warnings)
(cd ../nacre-playground/web && npm run wasm:all && npx tsc --noEmit && npx vitest run)
```

- **관문 전체는 단위를 닫기 전에 한 번 돈다. 그 뒤의 고침이 글(주석·doc·문서)만 바꿨으면 시험을 «실행하는» 줄은 다시 돌지 않는다** — 글은 실행을 바꾸지 않는다. 다시 도는 줄은 `[글]` 을 단 줄이고(`python3 tools/gate.py --text`) 각각 몇 초다 — clippy 에는 doc 주석 lint 가 있고 기능마다 보는 코드가 다르다. 저장소를 글로 읽는 시험(`tests/instruments/` 의 스캔)과 doctest 는 커밋 훅의 스위트가 돈다. 문자열 리터럴(`expect` 메시지·`#[ignore = …]` 이유)과 doc 안의 코드 블록은 코드로 친다 — 그것을 바꿨으면 관문 전체를 다시 돈다. `tests/instruments/doc_budget.rs` 의 상한 숫자만 바꾼 고침은 글로 친다.
- **커밋 훅이 못 보는 것 넷.** 훅은 `clippy --all-targets` 와 `test` 를 돈다 — dev-의존이 `test-util` 을 켠 채로고, `cfg(test)` 와 `debug_assertions` 가 **둘 다 켜진** 빌드다(그리고 아래 기본 기능 `cargo doc` 줄을 돈다). 그래서 (1) 어떤 항목을 `test-util` 뒤로 보내 제품 빌드에서 그 항목만 쓰던 헬퍼가 죽은 코드가 돼도 훅은 초록이고(맨 `cargo build --workspace` 가 경고한다), (2) **`debug_assertions` 가 꺼져야 드러나는 것**은 훅도 `cargo build --workspace`(디버그)도 못 본다 — `cfg(debug_assertions)` 항목만 담던 glob 재수출이 릴리스에서 비거나, 그런 항목만 쓰던 `use` 가 릴리스에서 죽은 코드가 되는 부류다. **`cargo build --release` 가 그 눈이고, 훅 밖에 있다.** 가시성·`cfg`·게이트를 건드린 변경은 둘 다 돌린다. (3) 훅은 **기본 기능**(`parallel`)으로만 짓는다 — 순차 빌드(wasm 제품)에서만 드러나는 것은 `--no-default-features` 줄들이 본다: 순차 스위트·순차 clippy·순차 census(`c` 행이 같은 상태의 debug census 와 같아야 한다 — 한 바이너리 안에서는 두 기능 조합을 비교할 수 없다). 그 줄들이 순차인 것은 자기 dev-의존이 기본 기능을 고르지 않기 때문이고(`tests/instruments/manifest.rs`), `cargo tree` 줄이 cargo 자신의 해석으로 확인한다. census 세 줄은 파일로 받아 각 `$?` 를 읽은 뒤 `c` 행을 비교한다 — 변경 전후를 줄마다, 그리고 순차와 release 를 같은 상태의 debug 와 — `tools/gate.py` 가 한다. 파이프로 받으면 census 가 단언으로 멈출 때 출력이 그 행에서 끊기고, 세 빌드가 같은 행에서 끊기면 비교는 비어도 같다. (4) 훅의 문서 줄도 기본 기능으로만 짓는다 — `test-util`·추적 기능 뒤 항목의 doc 에서 깨진 링크는 `--all-features` 문서 줄이 본다.
- **`cargo doc`**: 이 저장소는 intra-doc 링크를 2,000곳 넘게 쓰고 `fmt`·`clippy`·`test` 중 무엇도 그것을 해석하지 않는다. **비공개 항목까지** 짓는다 — 공개 빌드는 비공개 항목의 doc 을 렌더하지 않아 그 안의 깨진 링크를 못 보고, 이 빌드의 경고는 공개 빌드의 것을 모두 담는다. 문서 경고는 **모두 오류**(`-D warnings`)라 종료 코드가 가른다 — 깨진 링크(unresolved, 그리고 함수이자 모듈인 이름의 모호 링크 — 모호하면 `[x](fn@x)`)가 그 대부분이다. **꺼 둔 것은 하나**, 「공개 문서가 비공개 항목을 링크」(`private_intra_doc_links`)다 — 파사드가 보이지 않는 judge·predicates 의 공개 항목은 고치는 사람의 doc 이고, 그 링크는 대상의 이름이 바뀌면 깨진 링크가 되어 잡힌다(코드 스팬은 아무도 모르게 낡는다). **두 줄이 서로 다른 것을 본다.** 기본 기능 줄은 docs.rs 와 같은 기능 조합이라, 제품 doc 이 `test-util` 항목을 링크하면 잡는다(그 항목이 없다). `--all-features` 줄은 `test-util`·추적 기능 뒤 항목의 doc 안 링크를 본다 — 거기서는 그 항목이 있어 앞의 것을 못 잡으므로 하나로 합치지 않는다. 커밋 훅은 기본 기능 줄만 돈다. 어느 줄도 `cfg(test)` 모듈은 짓지 않고 docs.rs 에는 `test-util` 항목이 없으므로, 고치는 사람의 doc 은 그런 항목과 다른 모듈의 비공개 도우미(밖에서는 어떤 경로로도 안 풀린다)를 링크가 아니라 코드 스팬으로 쓴다. 위치(`-->`) 없이 «the link appears in this line» 으로만 찍히는 unresolved 경고는 대개 `mod x;` 위의 `///` 와 파일의 `//!` 가 합쳐져 부모 모듈의 범위에서 풀린 탓이다 — doc 을 한쪽으로 모은다. `#[doc(hidden)]` 항목은 어느 줄도 짓지 않는다 — 그 doc 의 링크는 `tools/public_api.py` 줄이 본다; 보이는 doc 은 파사드가 보이지 않는 것(숨은·비공개 항목, 내보내지 않는 크레이트, 시험, 저장소의 파일과 문서의 절)을 이름하지 않고 크레이트 경로는 `nacre::` 로 적는다 — `tools/public_api.py` 줄이 잠근다. 이 계기는 이름이 사라져 깨지는 링크만 잡는다 — 이름이 살아 있는데 가리키는 대상이 바뀐 링크는 개명한 사람이 손으로 훑는다.
- **모듈을 옮겼으면 그래프를 본다**: `cargo test -p nacre-ops --test instruments module_graph`. 두 겹이다 — 불리언 파이프라인이 한 방향으로 흐르는지(`draft` 는 바닥, `assembly` 는 엔진을 안 부른다, 엔진은 앞문을 안 부른다)와 엔진 **밑**의 넷(`bands`·`combinatorics`·`nesting`·`planes`)이 엔진을 안 부르는지와 클래스 표가 그 위의 이름을 안 부르는지(`planes` → `combinatorics`)를 **단언**하고, 나머지 간선은 **얼린 표**로 든다. 표에 없는 간선이 생기면 답은 둘뿐이다: 없애거나, 표에 넣고 **커밋 본문에 왜 그 방향이 맞는지 적는다**. 그래프는 DAG 가 아니다(순환 1쌍 — `construct ⇄ ops`, 같은 층이라 결함이 아니다 — 이 남아 있고 표가 그것을 든다) — 이 관문은 «더 나빠지지 않는다»를 지킨다. 오늘의 표는 `measure_module_graph` 가 찍는다.
- **검사가 무는지는 위반을 심어 본다 — `python3 tools/plant.py`** 가 들어갔나·재어졌나(컴파일·심은 크레이트의 재빌드·기대한 시험의 실행)·무엇이 빨개졌나·트리가 돌아왔나를 확인한다. 손으로 심고 `git checkout` 으로 되돌리지 않는다 — 커밋 안 한 작업이 함께 지워진다.
- **이름을 개명·은퇴시켰으면 문서도 훑는다**: `python3 tools/deadname-sweep.py` (기본 인자 = 세 문서; 소스 파일을 인자로 주면 주석도 훑는다 — 죽은 이름은 낡은 주석의 가장 확실한 흔적이다. `rg` 필요). 이 계기는 한 물음만 답한다 — 「`crates/` 비주석 사용이 0인가」. 출력은 후보지 작업 목록이 아니다(수식 기호·외부 도구가 섞인다). 값(개수·변종 수)이 바뀐 변경은 이름이 아니라 **옛 숫자**로 문서를 훑는다.
- **이름이 `measure_` 로 시작하는 테스트는 스윕에서 빠진다.** 단언 없이 표를 찍는 계측·스파이크다(스윕에서는 출력이 캡처돼 시간만 쓰고, 전역 타이머를 읽는 것은 병렬이면 숫자가 틀린다). 따로 돌린다: `cargo test -p nacre-ops <이름> -- --ignored --nocapture --test-threads=1`. `#[ignore]` 가 붙었어도 **단언이 있는 테스트에는 이 접두사를 주지 않는다** — 스윕이 그 단언이 도는 유일한 자리다. 예외는 `measure_census` 하나다: 표를 찍으면서 행마다 `validate`·캐시·향·메시 잠금을 단언하지만, 관문이 이름으로 세 빌드에서 따로 돌리므로 스윕에서 한 번 더 돌 까닭이 없다.
- **`perf.rs` 는 불리언의 벽시계만 재고, 스윕에서 빠져 release 로 따로 돈다**(7.6초). `Profile2d::check` 의 비용은 그 단위 시험 곁(`src/tests/sketch.rs`)의 `measure_` 시험이 잰다 — 5,000점 한 번이 78초라 관문에 두지 않고, `check` 를 바꿀 때 돌린다. `measure_boolean_wall_clock` 은 큰 회전 fold 를 수십 번 쌓는 커버리지이기도 한데 release 에서는 `debug_assert!` 가 꺼지므로, 같은 파일을 debug 로도 돈다(13초; debug 의 시간 숫자는 읽지 않는다). **각 측정은 한 번 잰다** — 반복은 시간을 쓰고, 다른 작업의 간섭은 앞의 CPU 확인 줄이 본다. 픽스처마다 첫 실행을 버리는 것은 평균이 아니라 프로세스당 한 번 드는 기동 비용을 빼는 것이다. **CPU 확인은 `top` 의 두 번째 표본으로 한다** — 1분 부하 평균은 직전 관문 줄(14코어 스윕)이 남긴 값이라 지금 아무것도 돌지 않아도 높고, 두 번째 표본은 1초 동안 실제로 쓴 CPU 다. 기준은 «한 코어(100%)를 넘는 다른 프로세스»다: 조용한 기계도 idle 89%, 상위 다섯 프로세스 합 84%(창 서버·커널 등)라 idle 이나 합계 문턱은 평소에도 걸리고, 한 코어는 cargo·rustc·브라우저 같은 실제로 무거운 작업의 단위다. 한 코어 밑의 프로세스 여럿이 함께 풀을 늦추는 경우는 못 잡는다. perf 숫자를 커밋 본문에 적을 때 그 파일의 줄도 함께 적는다. **관문 줄은 하나씩 돈다**(`--test-threads=1`) — 같이 돌면 서로의 벽시계를 흔들고, `measure_long_decimal_boxes` 가 찍는 상승 수는 프로세스 전역 카운터라 다른 시험의 상승까지 센다(혼자 0, 같이 8,983). **그 픽스처는 전부 프리즘이다** — 원통이 낀 도로의 비용은 이 관문이 재지 않는다. 그 도로를 바꾸면 census release 벽시계를 같은 세션에서 A/B 한다(거친 대리이고, 그렇게 적는다).
- **dev·test 프로파일은 `opt-level = 2`, `debug = 1`** 이다 — 왜와 측정은 루트 `Cargo.toml` 의 주석.
- **카고는 한 번에 하나만** — 겹치면 서로 6배 느려진다. 커밋 훅이 스위트를 돌므로 커밋 중에는 다른 cargo 를 시작하지 않는다.
- **성능 비교는 같은 세션 A/B 로만 한다** — `python3 tools/ab.py --base <기준>` 이 기준 커밋을 `target/ab/` 에 따로 지어, 두 쪽의 순차 release 시험 바이너리를 **한 번씩** 돌고(각 실행 앞에 CPU 확인) `/usr/bin/time -l` 의 «instructions retired» 를 잰다. 저장된 기준선은 만료된 것으로 본다 — 한 줄도 안 건드린 단계가 +9% 움직인다. 구조적 변화는 trip 수가, 상수 인자는 명령어 수가 말한다. 순차 빌드의 명령어 수는 다른 작업의 부하로 늘지 않으므로 반복해서 평균이나 최솟값을 낼 까닭이 없고, 벽시계는 거친 확인이다. 둘이 어긋나면(명령어 수는 같은데 시간이 움직이면) 그때 다시 재고 코드 배치를 의심한다.
- **관문 명령은 파이프로 감싸지 말고 파일로 받아 cargo 자신의 `$?` 를 읽는다** — `| tail` 의 exit code 는 `tail` 의 것이다.
- 형제 리포(kit·앱)의 줄은 블록의 끝 셋이다. 커널만 바뀌어도 wasm 재빌드(`npm run wasm:all`)가 필요하다. 거절 이유의 이름을 개명·분할한 커밋은 kit 의 `reason_sentence` 표도 함께 고친다(모르는 이름은 틀리지 않고 덜 풍부해질 뿐이지만, 조용히 그렇게 된다).
