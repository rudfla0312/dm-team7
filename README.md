# dm-team7: 데이터 마이닝 기반 약물 재창출 후보 추천

SCE331 데이터 마이닝 7팀 프로젝트 저장소입니다. 보고서 제목은 "Drug Repurposing Candidate Recommendation Using Data Mining"입니다.

## Overview

질병이 주어졌을 때 그 질병에 쓰일 가능성이 높은 기존 약물을 순위로 추천하는 문제를 다룹니다. 지식 그래프 OptimusKG v3.2의 약물–질병 적응증, 질병–유전자, 약물–유전자 관계를 사용하고, 서로 다른 네 알고리즘을 같은 데이터 분할과 같은 평가 코드로 비교했습니다.

- Personalized PageRank (PPR): 기본 PPR과 관계 가중 PPR
- Content-Based Filtering (CBF): 질병–유전자 프로필 유사도 기반 이웃 전이
- Louvain: 질병 유사도 그래프의 군집 기반 추천
- Truncated SVD: 질병–약물 적응증 행렬 분해

테스트에 포함된 질병 1,661개에서 각 방법의 추천 성능을 비교했습니다. 비교 기준으로는 인기순 추천(Popularity)을 사용했습니다.

| 방법 | Recall@10 (%) | NDCG@10 (%) |
| --- | --- | --- |
| Popularity | 6.05 | 5.73 |
| Louvain | 17.10 | 16.72 |
| CBF | 18.52 | 17.82 |
| 기본 PPR | 30.11 | 26.62 |
| 관계 가중 PPR | 31.16 | 28.34 |
| SVD | 31.50 | 30.28 |

SVD와 관계 가중 PPR의 Recall@10 차이는 통계적으로 뚜렷하지 않았습니다(차이 0.34%p, 95% 신뢰구간 −0.83~1.46).

## Team

| 이름 | 담당 |
| --- | --- |
| 김경림 | PPR 구현과 실험, 방법 간 최종 비교(paired bootstrap) |
| 이아름 | 공통 분할·평가 코드, Louvain·SVD 구현 및 실험 |
| 김예은 | CBF 구현 및 실험, 파라미터 최적화와 성능 분석 |

## Repository layout

- `common/`: 입력 CSV 재생성, 공통 분할, 특징 준비, 평가, 최종 비교 스크립트
- `cbf/`: 콘텐츠 기반 필터링
- `louvain/`: Louvain 실행 코드, 군집 경계 분석
- `ppr/`: PPR 실행 코드와 공통 평가 결과
- `svd/`: 정규화 SVD 실행 코드
- `figures/`: 보고서 그림 1~5 재현 코드

## Environment/setup

아래 명령은 모두 저장소 최상위 폴더에서 실행합니다. 방법별로 기록된 환경이 달라서 각 폴더의 `requirements.txt`를 사용합니다.

| 대상 | 기록된 환경 |
| --- | --- |
| common/ | Python 표준 라이브러리만 사용 (prepare_from_parquet.py만 PyArrow 필요) |
| cbf/ | Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, pandas 2.2.3, scikit-learn 1.8.0, Matplotlib 3.10.8 |
| ppr/ | Python 3.13 (정리본 재실행 검증은 Python 3.14), NumPy 2.4.6, SciPy 1.18.0, PyArrow 26.0.1 |
| louvain/, svd/ | Python 3.12, NumPy 2.5.4, SciPy 1.18.1, NetworkX 3.7 (Louvain만) |
| figures/ | Matplotlib 3.11.2 |

```sh
python -m pip install -r cbf/requirements.txt
python -m pip install -r ppr/requirements.txt
python -m pip install -r louvain/requirements.txt -r svd/requirements.txt
python -m pip install -r figures/requirements.txt
```

PPR과 CBF는 서로 다른 NumPy 버전을 사용하므로, 위 명령은 해당 방법의 가상환경에서 각각 실행합니다.

## Data sources and acquisition

- 데이터: OptimusKG v3.2, Harvard Dataverse, DOI 10.7910/DVN/IYNGEV (https://doi.org/10.7910/DVN/IYNGEV)
- 구성: 10종류의 개체 190,939개, 27종류의 관계 21,818,752개 (Apache Parquet)
- 2026년 11월 5일 기준으로 원본 파일 6개의 다운로드와 MD5 검증을 완료했습니다.
- 라이선스: CC BY-NC-SA 4.0 (OptimusKG 데이터셋 표기). 원본과 가공 데이터는 **저장소에 포함하지 않습니다.** data/, outputs/, 추천 점수 파일(scores.csv)은 올리지 않습니다.

CSV 6개 중 3개는 실험에 사용한 관계 데이터이고, 나머지 3개는 질병·약물·유전자의 이름과 속성을 담은 파일입니다. 질병–유전자 관계는 CSV를 만들 때 근거 점수가 0.3 이상인 쌍만 남겼습니다. 원본에서 CSV를 다시 만드는 명령은 `Experiment commands/configurations`에 있습니다.

| 원본 파일 | 추출 기준 | 실험 입력 | 관계 수 |
| --- | --- | --- | ---: |
| `edges/drug_disease.parquet` | `relation`이 `INDICATION`인 약물–질병 관계 | `indication.csv` | 58,174쌍 |
| `edges/disease_gene.parquet` | `properties.evidence_score`가 0.3 이상인 질병–유전자 관계 | `disease_gene_t03.csv` | 810,225쌍 |
| `edges/drug_gene.parquet` | 약물–표적 유전자 관계 | `drug_gene.csv` | 36,611쌍 |

## Preprocessing

- `indication.csv`에는 적응증 58,174쌍이 들어 있습니다. 이후 공통 전처리에서 금기로도 기록된 339쌍을 제외하고, 남은 57,835쌍을 학습·검증·테스트로 나눴습니다.
- 시드를 42로 고정해 학습용 35,068쌍, 검증용 11,290쌍, 테스트용 11,477쌍으로 나눴습니다. 테스트에는 질병 1,661개가 포함됐습니다.
- 분할 파일 해시(SHA-256)
  - team_split.csv: 7514f8a689313d6f01827f1ddffe9b527334784132eb4a36edf406d65cb2d380
  - contraindication_conflicts.csv: fdb96c5bc6774ab1ea0c63ed247cc89edcc7565f127b21ec572af7355bf385ce
- 실행: common/prepare_splits.py, common/prepare_features.py (아래 실험 실행 방법 참고)

## Algorithms

- **PPR**: 질병 노드에서 시작해 일정 확률로 되돌아오는 무작위 걸음을 하고, 약물 노드의 방문 확률로 순위를 만듭니다. 최종 설정은 α=0.65, b=0.95입니다. α는 이웃으로 이동할 확률이고, b는 질병에 약물 이웃과 유전자 이웃이 모두 있을 때 약물 방향에 배분하는 이동 확률의 비중입니다.
- **CBF**: 질병을 유전자 연관성 벡터로 표현하고 코사인 유사도가 높은 질병들의 학습 적응증을 약물 점수로 옮깁니다(선택 설정 IDF, k=50, p=2). 약물–유전자 관계는 점수 계산에 쓰지 않습니다.
- **Louvain**: 질병 유사도 그래프를 군집화하고 같은 군집의 질병이 가진 적응증을 후보 약물에 반영합니다(IDF 코사인 유사도, 유사도 지수 2, 해상도 1.0, 시드 42).
  그래프를 만들 때는 질병별 상위 30개 이웃을 사용하고, 약물 점수를 합산할 때는 같은 군집 안에서 별도의 이웃 수 제한을 두지 않습니다.
- **Truncated SVD**: 질병×약물 이진 적응증 행렬을 행·열 스케일링 후 rank 300으로 근사합니다. 유전자 관계는 사용하지 않습니다.

## Experiment commands/configurations

아래 예시는 세 관계 Parquet 파일을 `raw/edges/`에 둔 상태에서 시작합니다. `data/`와 `outputs/`는 새 디렉터리여야 합니다. 입력 준비는 PyArrow가 설치된 PPR 환경에서 실행합니다. 관계 CSV 3개를 이미 `data/`에 두었다면 첫 명령은 생략합니다.

```sh
python common/prepare_from_parquet.py --parquet-dir raw/edges --output-dir data
python ppr/prepare_inputs.py --data-dir data --parquet raw/edges/drug_disease.parquet --output-dir outputs
```

질병–유전자 CSV의 `score` 열은 입력 준비 단계에서 `evidence_score`로 바뀝니다. 이 단계에서 원본 Parquet와 대조해 적응증의 금기 충돌을 표시하고 공통 분할과 특징 파일을 생성합니다. Louvain은 점수 열을 변환한 파일을 `disease_gene_t03.csv`라는 이름으로 읽습니다.

```sh
mkdir -p outputs/louvain_input
cp outputs/features/disease_gene.csv outputs/louvain_input/disease_gene_t03.csv
```

다음 명령은 각 방법의 가상환경에서 실행합니다.

```sh
python ppr/run_ppr.py --data-dir outputs --output-dir outputs/ppr
python cbf/run_cbf.py --data-dir outputs --output-dir outputs/cbf
python louvain/run_louvain.py --split-dir outputs/splits --processed outputs/louvain_input --output outputs/louvain
python svd/run_svd.py --split-dir outputs/splits --processed data --output outputs/svd
python louvain/compare_louvain_boundary.py --split-dir outputs/splits --processed outputs/louvain_input --output outputs/boundary
```

- PPR: [실행 안내](ppr/README.md) (ppr/prepare_inputs.py, ppr/run_ppr.py)
- CBF: [실행 안내](cbf/README.md) (cbf/prepare_inputs.py, cbf/run_cbf.py, 단위 테스트 파일 2개)
- Louvain: [실행 코드](louvain/run_louvain.py) · [보조실험 안내](louvain/AUXILIARY.md)
- SVD: [실행 코드](svd/run_svd.py) · [보조실험 안내](svd/AUXILIARY.md)

검증 단계에서는 학습 데이터만 사용해 모델을 훈련하고, 검증 성능을 기준으로 설정을 골랐습니다. 이어서 학습 데이터와 검증 데이터를 합쳐 같은 설정으로 다시 학습한 뒤, 테스트 데이터에서 한 번만 평가했습니다.

## Evaluation

- 지표: 질병별 Recall@K와 NDCG@K를 구한 뒤 평가 질병 전체에서 평균합니다. K=10이 주 지표이고 50, 100을 보조로 보고합니다.
- 후보 약물: 학습에 등장한 약물이며, 학습 적응증과 금기 충돌쌍은 마스킹한 뒤 최대 100개를 추천합니다.
- 추천이 비어 있는 질병은 제외하지 않고 0점으로 계산합니다.
- 평가 실행:

```sh
python common/evaluate.py --split outputs/splits/team_split.csv --conflicts outputs/splits/contraindication_conflicts.csv --scores path/to/scores.csv --stage test --output-dir outputs/my_test
```

점수 파일은 disease_id,drug_id,score 형식이며, --stage validation은 Train만으로 학습한 예측에, --stage test는 Train+Validation으로 학습한 예측에 사용합니다. 평가기는 summary.json과 per_disease.csv를 씁니다.

## Reproducing tables/figures

표 1은 입력 관계 통계이고, 표 2는 검증 단계의 탐색 범위와 최종 설정입니다. 모든 방법을 같은 테스트 데이터로 평가해 각 방법의 summary.json과 per_disease.csv를 만든 뒤 한 번에 비교합니다. 출력 폴더는 미리 존재하지 않아야 합니다.

```sh
# 표 3의 최종 성능 비교와 대응 부트스트랩 (2,000회, seed 42)
python common/compare_methods.py \
  --popularity outputs/ppr/test/popularity/evaluation \
  --cbf outputs/cbf/test \
  --louvain outputs/louvain/louvain_test_idf_cosine_k30_r1.0_p2 \
  --basic-ppr outputs/ppr/test/basic_alpha_0.65/evaluation \
  --weighted-ppr outputs/ppr/test/weighted_alpha_0.65_budget_0.95/evaluation \
  --svd outputs/svd/svd_test_rank300 \
  --disease-gene outputs/features/disease_gene.csv \
  --output-dir outputs/final_comparison

# 보조분석: 질병 집단별 성능
python common/group_analysis.py \
  --split outputs/splits/team_split.csv \
  --disease-gene outputs/features/disease_gene.csv \
  --method "Weighted PPR=outputs/ppr/test/weighted_alpha_0.65_budget_0.95/evaluation" \
  --method "CBF=outputs/cbf/test" \
  --output-dir outputs/group_analysis

# 그림 1~4
mkdir -p outputs/figures
python figures/plot_data_distribution.py --indications data/indication.csv --output outputs/figures/data_distribution.png
python figures/plot_pipeline.py --output outputs/figures/pipeline.png
python figures/plot_sensitivity.py --input ppr/results/validation_comparison.csv --output outputs/figures/ppr_sensitivity.png
python figures/plot_cbf_sensitivity.py --results-dir cbf/results --output outputs/figures/cbf_sensitivity.png
```

- 위 예시 경로는 새로 실행한 로컬 결과 기준입니다. 저장소의 ppr/results/test/에는 PPR 요약과 질병별 파일이 방법별 이름으로 함께 들어 있으므로, 비교할 때는 짝이 되는 파일을 각각 summary.json, per_disease.csv라는 이름으로 폴더에 모아 사용합니다.
- 그림 1은 충돌 제거 전 원본 적응증 58,174쌍의 분포입니다. 그림 3은 검증 데이터에서 PPR 설정에 따라 NDCG@10이 어떻게 달라지는지 보여 줍니다.
- 그림 4는 CBF 설정별 검증 성능과 대응 부트스트랩 신뢰구간입니다. [설정별 점수](cbf/results/validation_comparison.csv)와 [신뢰구간](cbf/results/validation_paired_bootstrap.json)에서 두 패널의 수치를 확인할 수 있습니다.
- 그림 5는 Louvain 군집 경계 비교입니다. 저장소 최상위에서 `python figures/plot_louvain_auxiliary.py --output outputs/louvain-figures`를 실행하면 저장된 집계값으로 그림을 생성합니다. [Louvain 보조실험 안내](louvain/AUXILIARY.md)
- 보고서 5.4절의 SVD 보조실험은 rank 300과 1,227을 비교합니다. 에너지 보존율은 39.27%에서 90.01%로 높아졌고 검증 Recall@10은 24.76%에서 13.84%로 낮아졌습니다. [실험 코드와 재현 절차](svd/AUXILIARY.md)

## References and external code

참고문헌 전체 목록은 보고서의 References 절을 따릅니다. 주요 항목:

- Vittor et al., OptimusKG v3.2, Harvard Dataverse, 2026
- Page et al., The PageRank citation ranking, 1999; Haveliwala, Topic-sensitive PageRank, WWW 2002
- Blondel et al., Fast unfolding of communities in large networks, 2008
- Golub and Reinsch, Singular value decomposition and least squares solutions, 1970
- Järvelin and Kekäläinen, Cumulated gain-based evaluation of IR techniques, 2002
- Efron and Tibshirani, An Introduction to the Bootstrap, 1993

실험에는 NumPy, SciPy, pandas, scikit-learn, Matplotlib, PyArrow, NetworkX를 사용했습니다. Louvain 군집화에는 NetworkX의 `louvain_communities` 함수를 사용했습니다.

## AI-use statement

2026년 11월에는 OpenAI의 ChatGPT와 Codex, Anthropic의 Claude를 실험 코드 작성·검증, 결과 표와 그림 제작 등 일부 작업에 활용했습니다. 12월에는 보고서 문장 교정에 도움을 받았습니다. 팀은 테스트로 계산 결과를 확인하고, 보고서 4~5절의 실험 설정과 주요 수치를 저장소의 코드 및 평가 결과와 대조했습니다.
