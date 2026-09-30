**DelPi single-run FDP 재분석 — 2026-09-29**

대상은 `HF_20210517_M200-Y800_DIA_2` 한 run이다. 저장된 `first_results` 후보 157,635개, base logit, out-of-fold score, 현재 DB 및 두 도구의 최종 report를 읽었다. 이번 작업은 기존 점수로 후보 선택과 q-value를 재계산한 진단이다. classifier 재학습이나 다른 decoy로 재검색한 실험은 수행하지 않았다.

**판단**

Split 개선과 regularization은 시도할 가치가 있다. 그러나 현재 자료는 “MLP가 noisy positive를 학습해서 FDP를 악화시켰다”는 인과 설명을 지지하지 않는다. 높은 entrapment 추정치는 base score 단계에 이미 있고, 현재 rescoring은 sensitivity와 entrapment 추정치를 함께 개선한다. 우선 조사할 것은 upstream 후보 선택 이후 entrapment와 decoy의 분포 차이이며, 동시에 validation의 독립성을 개선해야 한다.

**동일 후보 집합에서 재현한 결과**

모든 수치는 precursor 수준, nominal q ≤ 1%이다. Target은 MOUSE/YEAST, entrapment는 ARATH이다. 공유 precursor와 기타 종은 benchmark의 기존 규칙대로 제외했다. q 계산에는 이들을 포함한 전체 non-decoy가 사용된다.

| 점수 및 후보 선택 | Target | Entrapment | FDP_comb |
|---|---:|---:|---:|
| DIA-NN 2.6.0 report | 77,026 | 194 | 0.658% |
| DelPi base logit + cluster 최고점 | 70,414 | 545 | 2.011% |
| DelPi rescored + 동일 cluster 최고점 | 77,198 | 508 | 1.712% |
| DelPi base logit + 현재 production 배정 | 69,996 | 523 | 1.942% |
| DelPi rescored + 현재 production 배정 | 76,661 | 468 | 1.589% |

Cluster 선택을 고정한 비교에서 rescoring은 target을 6,784개 늘리고 entrapment를 37개 줄였다. Production 배정에서는 재점수화 후 target이 6,665개 늘고 entrapment가 55개 줄었다. 따라서 rescoring 자체의 부정적 효과를 전제하고 개선책을 고르면 원인을 잘못 겨냥할 수 있다. 단, base score 자체가 이미 학습된 모델의 출력이며 이 비교는 완전히 독립적인 통계 검증은 아니다.

Production 경로는 `search_manager.py:752` 이후의 precursor별 score 사전 필터와 intensity weight 4.0의 joint assignment를 재현했다. q ≤ 1%에서 저장된 78,440개 PmSM ID 집합과 정확히 일치함을 assertion으로 확인했다. 이 중 target/entrapment로 분류되지 않는 non-decoy 535개와 decoy 776개도 포함된다.

`tda_global_debug.py`는 cluster 최고점 선택 후 FDR을 계산한다. 현재 production과 배정 방식이 다르고, `_join_database_columns`처럼 현재 TDAProcessor에 없는 메서드도 호출한다. 또한 `.all.parquet`를 쓰고 `.test.parquet`를 읽으며 benchmark reader는 `pmsm_results.parquet`를 읽는다. 그러므로 이 디버그 파일을 그대로 실행한 결과와 benchmark report가 같은 실험이라는 보장은 없다. 실험별 출력 경로, 점수 파일, split seed, 모델 설정, 배정 방식을 고정해야 한다.

**FDP_comb의 해석**

현재 공식은 `E * (1 + 1/r) / (T + E)`이며 DB의 entrapment/target precursor 비율 r은 0.6178024132이다. 확대 배율은 약 2.619이다. 이는 target+entrapment 보고 집합에 대한 추정이고, entrapment를 제거한 target-only 오류율을 직접 측정한 값이 아니다.

Entrapment 연구에서 combined estimator는 가정 아래 FDP의 상한을 추정하는 성격을 갖는다. 상한 추정치가 1%보다 크다는 사실만으로 실제 FDR이 1%를 초과한다고 결론 내릴 수는 없다. DelPi의 직접 관측 하한 E/(T+E)은 0.607%, combined 추정치는 1.589%여서 1%를 사이에 둔다. Foreign-species entrapment의 교환가능성, 종 간 공유/유사 서열, 반복 실험 변동도 고려해야 한다. 이 구간은 통계적 신뢰구간이 아니다. 다만 같은 벤치마크에서 비슷한 target 수에 entrapment가 468 대 194라는 상대적 차이는 분명한 개선 동기다. [Entrapment 방법론 원문, 공개 preprint](https://pmc.ncbi.nlm.nih.gov/articles/PMC11185562/)

q ≤ 0.5%에서는 DelPi 70,527 target / 295 entrapment / FDP_comb 1.091%, DIA-NN 71,578 / 95 / 0.347%를 재현했다. q ≥ 2%의 기존 report 비교는 금지해야 한다. 두 report는 이미 1% 부근에서 저장 필터를 거쳤다. 진단 TSV의 2%, 5% 값은 원본 후보에서 재계산한 DelPi 경로에만 제공한다.

Protein group은 별도 문제다. 기존 sensitivity 표의 DelPi FDP_lb_pg=1.735%, FDP_comb_pg=4.284%로 precursor보다 우려가 크다. 이 수준에서는 entrapment 하한 자체가 nominal 1%보다 높다. 한 run의 관측이라는 한계는 있지만 protein grouping, confident-precursor 사전 필터, protein picker, top-2 peptide score 집계를 독립적으로 점검할 근거가 있다. Precursor classifier 개선만으로 protein FDR까지 해결된다고 가정해서는 안 된다.

**기존 분석에서 맞는 부분과 수정할 부분**

1. `tda_processor.py:299`의 label은 실제로 `~is_decoy`이다. 학습에는 non-decoy 146,573행과 decoy 11,062행이 들어간다. Non-decoy 중 ARATH는 4,552행이다. q 기반 positive 선택이나 iterative label 갱신은 없다. 따라서 Percolator식 iterative semi-supervised rescoring이라기보다 target/decoy 약한 라벨을 이용하는 분류다.

2. 그러나 “all-target positive”만으로 ranking이나 FDR이 반드시 잘못되는 것은 아니다. False-target과 decoy의 feature 분포가 같고 target이 true/false mixture라면 target/decoy density ratio는 true/false density ratio의 단조 함수가 된다. 이 이상적 조건에서는 noisy target label로도 유효한 순위를 학습할 수 있다. 문제는 decoy가 실제 false target을 잘 대리하지 못하는 경우이며, confident-positive 선택만으로 이 불일치를 제거할 수는 없다. 이는 mixture model에서의 논리적 설명이며 현재 데이터가 이 가정을 만족한다는 주장이 아니다.

3. Inner validation은 `trainer.py:128–145`의 row `random_split`이다. Production outer seed 42와 inner seed 928을 재현하면 validation 고유 peptide의 55.46%/56.24%, precursor의 40.24%/41.52%가 inner training에도 있다. 이는 독립 validation이 아니다. 다만 outer test의 동일 peptide 누수와는 구분해야 하며, 이 수치만으로 최종 FDP 상승 폭을 추정할 수는 없다.

4. 관측된 양쪽 peptide가 모두 존재하는 고유 target–decoy pair 717개 중 53.14%가 서로 다른 outer fold에 있다. 디버그 seed 123에서는 54.11%다. 기존 55.77%와 정확히 일치하지 않으며 seed 및 중복 pair 집계 정의에 의존한다. “전체 후보의 절반이 pair leakage”라는 뜻이 아니다. 생성상 parent pair는 실제 같은 spectrum/cluster에서 경쟁하는 pair와도 다르다.

5. 추가로 7,465개 multi-candidate cluster 중 2,286개(30.62%)가 outer fold를 가로지른다. 같은 관측 peak를 공유하는 후보의 학습/평가 의존성도 점검해야 한다. Peptide split만으로 해결되지 않는다. Mokapot은 동일 spectrum의 PSM을 같은 fold에 둔다. DelPi DIA에서는 전체 isolation frame보다 실제 peak-sharing cluster를 출발점으로 삼는 편이 적합하다. [Mokapot 공식 문서](https://mokapot.readthedocs.io/en/latest/api/functions.html)

6. 실제 모델은 192차원 pretrained embedding + signed ΔRT/1000 → LayerNorm → [64,32] MLP → logit이다. BCE를 사용하고 dropout=0, AdamW weight_decay=0.05이다. Base logit은 rescoring 입력에 명시적으로 추가되지 않는다. `classfier.py`의 dropout 기본값 0.1은 trainer의 0에 덮인다.

**가장 강하게 의심되는 지점**

전체 후보 base logit의 중앙값은 target 7.094, entrapment 1.251, decoy 0.909이다. 하지만 중앙값보다 수락 임계값 근처 꼬리 분포가 중요하다. Base logit 90분위는 entrapment 8.508 대 decoy 2.875이고, rescored 90분위는 4.298 대 2.704이다. 이는 보존된 후보 집합에서 entrapment가 높은 점수 꼬리에 더 많이 존재함을 보여준다. 조건부 분포 차이의 관측이지 mutation만의 인과 효과를 확정하는 검정은 아니다.

추가 탐색에서 ARATH 유래 decoy만 비교해도 cluster 선택 후 후보 수는 entrapment 약 3,135 대 ARATH decoy 3,261인데, base-score 1% q 임계값 통과는 545 대 225였다. Rescored 임계값에서는 508 대 252다. Species별 decoy도 포함한 꼬리 비교를 다음 실험에서 반복할 가치가 있다. Float16 base-score 동점은 pmsm_index를 추가 선택 기준으로 사용해 재현성을 고정했다.

Upstream `dia/engine.py:149`는 base logit cutoff를 통과한 후보만 저장한다. 현재 default cutoff는 0이다. 따라서 저장된 decoy는 모든 가능한 negative가 아니라 base model과 peak search를 통과한 조건부 negative이다. 이 전처리가 양쪽에 같은 코드로 적용된다는 사실만으로 실제 false-target/decoy 분포가 같아지는 것은 아니다. 반대로 대칭적 score prefilter 자체가 무조건 잘못된 것도 아니다. 해당 run에서 저장된 후보 이전 단계의 영향은 재검색 없이는 분리할 수 없다.

DIA-NN 로그는 NN 학습에 target 214,149 / decoy 185,482 PSM을 사용한 것으로 기록한다. DelPi의 146,573 / 11,062와 negative 집합의 규모·선택이 상당히 다르다. 두 도구의 후보 단위가 완전히 동일하지 않으므로 숫자만으로 어느 쪽이 옳다고 판정할 수는 없다. DelPi DB의 측정 m/z 범위에서 target 9,879,684 대 decoy 9,830,485의 차이는 약 0.5%로, 단순 DB 크기 불균형만으로 현재 격차를 설명하기는 어렵다.

DIA-NN 2.6.0 실행 로그에는 variable-modification peptidoform scoring 활성화가 기록돼 있다. 공식 문서도 현재 decoy 생성에서 shuffle 및 single-residue mutation을 구분한다. DelPi의 고정 위치 2-residue mutation과 동일한 decoy 전략이라고 가정하면 안 된다. 실제 library의 decoy와 modification/charge별 검색 공간을 검증해야 한다. [DIA-NN 공식 문서](https://github.com/vdemichev/DiaNN)

**제안하는 실험과 구현 순서**

| 실험 | 변경 | 확인할 가설 |
|---|---|---|
| A0 | 현행 학습을 고정 seed로 재현 | 이후 ablation의 비교 기준 |
| A1 | Inner validation만 peptide group으로 분리 | Early stopping 의존성의 기여 |
| A2 | A1 + outer/inner에 peptide·parent-decoy·competition cluster 통합 group | 연관 후보가 fold를 가로지르는 영향 |
| A3 | A1 + confident-positive 선택 | Label selection의 독립적 영향 |
| A4 | A2 + confident-positive 선택 | Split과 label selection의 상호작용 |
| A5 | A4 기준 linear / [32] / [64,32]+dropout 0.1 | 모델 용량과 regularization의 영향 |

A3를 A2 없이도 실행해야 label 효과와 split 효과를 구분하기 쉽다. 우선 seed 1개로 구현·재현을 확인한 뒤 미리 정한 seed 5개와 별도 run에서 반복한다. Seed 반복은 학습 변동을 평가하며 독립 entrapment 실험의 대체물이 아니다. Ablation 동안 candidate set, assignment, q 계산, 보고 단위를 고정한다. Fold score 정규화도 동시에 바꾸지 않는다.

통합 group은 peptide를 node로 놓고 parent-decoy edge와 동일 `(run_index, cluster)` 후보 edge를 연결한 connected component로 만들 수 있다. 동일 peptide의 charge/modification/run 변형은 자동으로 묶인다. 관측 후보와 관측 decoy의 parent mapping을 사용한 탐색에서는 83,558개 group, 최대 305행, group 크기 99분위 10행으로 실험 가능한 규모였다. 구현할 때는 DB의 다중 parent mapping을 모두 처리하고 큰 component, class balance, row 수 균형을 검증해야 한다. 이 grouping도 RT calibration이나 공유 peak의 모든 의존성을 제거한다는 보장은 없다.

Confident-positive 구현에서는 먼저 outer/inner group을 나눈다. Training subset 안에서 base score로 동일한 경쟁 규칙과 report 수준의 q를 계산하고, q ≤ 0.01의 target winning PmSM만 positive, decoy는 negative, 나머지 target은 unlabeled로 둔다. Confident precursor에 속한다는 이유만으로 그 precursor의 모든 약한 peak를 positive로 확대하면 안 된다. 0.005는 후속 사전 지정 비교값으로 둔다. Entrapment 종 label은 positive 선택·학습 feature·early stopping에 사용하지 않는다.

현재 outer fold 내부의 초기 선택을 탐색하면 1% 기준 positive가 각 약 35,000행으로, 기존 non-decoy 약 73,000행의 절반 수준이다. 이 positive 안에도 ARATH가 263/324행 남는다. 0.5% 기준에서도 약 28–29천 positive에 ARATH 174/192행이 남는다. Base q 기반 선별은 label contamination을 줄일 후보이지 제거하는 보장은 아니다. 이 초기 집계는 outer training fold 전체에서 했으며, 실제 early-stopping 실험은 inner split 후 training 부분에서 선택을 다시 해야 한다.

MLP로 label을 2–3회 갱신한다면 training fold 내 cross-fitting으로 얻은 점수를 이용하는 방식을 우선 검토한다. In-sample MLP score로 pseudo-label을 확장하면 자기 확신을 증폭시킬 수 있다. Outer test는 어떤 label 갱신에도 사용하지 않는다. Validation의 unlabeled target까지 모두 positive로 두고 기존 BCE로 early stopping을 하면 원래 목적의 불일치가 남으므로 validation target/decoy 발견 수와 고정된 validation label에 대한 loss를 함께 비교한다. Test entrapment FDP로 epoch나 hyperparameter를 선택하지 않는다.

Regularization 후보는 현재 [64,32]에 dropout 0.1, 작은 [32], linear head 순으로 비교한다. `layers=[]`도 LayerNorm은 남으므로 “LayerNorm+linear”와 training-only 표준화 후 logistic regression을 구별한다. Weight decay는 현행 0.05를 먼저 고정하고 0.01/0.1을 후속 비교한다. Focal loss는 잘못 라벨된 어려운 target의 영향도 키울 수 있어 첫 대안으로 추천하지 않는다.

설정 전달도 수정해야 한다. `_train_model`에는 `model_params`가 있지만 `_train_and_score_fold`와 `run_global`에서 받거나 전달하지 않는다. `training_params={'dropout':0.1}`은 효과가 없다. Trainer의 `_create_model`은 `weight_decay`와 `max_lr`를 전달하지 않으므로 `model_params`에 이 값만 추가해도 실험이 바뀌지 않는다. 실제 checkpoint hparams로 적용을 검증해야 한다. 현재 저장된 checkpoint는 max epoch 50/warmup 5 설정이며 현재 기본 40/4, 디버그 100/5와 다르다.

Decoy 실험은 다음 단계로 mutation/pseudo-shuffle/pseudo-reverse를 각각 새 DB 및 재검색으로 비교한다. 기존 HDF에 새 decoy label만 붙이면 새로운 decoy의 peak·RT·base-score 선택 과정이 반영되지 않는다. Modification eligibility, charge, peptide length, m/z, ΔRT, 후보 multiplicity를 맞춘 entrapment/decoy 꼬리 분포를 보고, modified/unmodified를 따로 평가한다. 다른 negative 생성에서도 일관된 결과인지 별도 run/entrapment 구성으로 확인한다.

**우선순위가 낮거나 별도로 처리할 항목**

- Fold 0/1 최종 수락 decoy는 372/404, entrapment는 224/244다. 극단적인 fold 불균형은 없다. 그렇다고 raw logit의 공통 척도가 보장되는 것은 아니므로 tail cutoff와 fold별 calibration을 확인한다. Percolator도 fold score를 정규화하고 합친다. [Cross-validation 방법론](https://pmc.ncbi.nlm.nih.gov/articles/PMC3489528/)
- 현행 q 계산은 D/T이며 +1 보정이 없다. Production에 +1을 적용한 진단에서는 target 76,647 / entrapment 468 / FDP_comb 1.589%로 거의 동일하다. 기본 구현의 finite-sample 보완 가치와 별개로 현재 격차의 주원인은 아니다.
- Base logit은 float16이라 동점을 동일 임계값으로 처리해야 한다. 최종 float32 score의 이번 결과는 동점 처리 변경에도 동일했다. 극저 q의 base-score 결과는 소수의 최고점과 D=0에 민감하므로 그림에서 base curve는 0.5% 이상만 표시했다.
- `posterior_error=1-sigmoid(score)`는 target/decoy classifier의 출력 보수이며 검증된 PEP가 아니다. 현재 precursor q는 이 열을 쓰지 않으므로 직접적인 FDP 원인은 아니다. 선택 집합이 고정되면 공통 단조 score 변환은 ranking 기반 q를 바꾸지 않는다. 반면 현재 production assignment는 score 차이, 0 기준, intensity weight를 사용하므로 score 척도를 바꾸면 assignment도 바뀔 수 있다.

**산출물과 재실행**

- `../../benchmark/fdp_rescoring_audit.py`: 핵심 FDP 재계산 및 split 진단. 입력을 덮어쓰지 않는다.
- `fdp_curves.tsv`, `fdp_curves.png`: q별 target/entrapment/decoy 수와 추정치.
- `audit.json`, `candidate_scores.tsv`, `fold_scores_seed42.tsv`, `fold_scores_seed123.tsv`, `candidate_audit.parquet`: 입력 provenance와 진단 데이터.
- `supplementary.json`, `entrapment_decoy_tail.tsv`, `initial_training_labels.tsv`, `accepted_by_fold.tsv`: 추가 탐색 산출물. 핵심 재실행 스크립트에는 이 추가 탐색 단계가 포함되지 않는다.

작업 루트에서 `/home/jungkap/anaconda3/envs/delpi-dev/bin/python delpi-benchmark/benchmark/fdp_rescoring_audit.py`로 핵심 분석을 재실행한다. 원본 검색·학습 코드와 기존 benchmark 결과는 수정하지 않았다. 현재 자료로 가능한 결론은 “upstream부터 존재하는 entrapment/decoy 차이, 확인된 validation 의존성, 개선 가능한 설정·실험 경로”이며, 어느 수정이 FDP를 얼마나 낮추는지는 위 재학습/재검색 실험으로 결정해야 한다.
