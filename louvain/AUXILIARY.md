# Louvain 보조실험

| 실험 | 평가 단계 | 실행 코드 | 그림에 사용한 집계 |
|---|---|---|---|
| 군집 병합 수준별 모듈러리티, conductance 및 순위 성능 | Validation | [run_hierarchy_ablation.py](run_hierarchy_ablation.py) | [hierarchy_validation.json](results/auxiliary/hierarchy_validation.json) |
| 군집 경계 제한 유무 및 상위 유사 이웃 보존율 | Test | [compare_louvain_boundary.py](compare_louvain_boundary.py) | [boundary_test.json](results/auxiliary/boundary_test.json) |

군집 경계 그림의 왼쪽 패널은 같은 군집으로 제한한 경우와 양의 유사도 이웃 전체를 사용한 경우를 비교한다. 각각 Recall@10은 17.10%와 18.00%, NDCG@10은 16.72%와 17.47%, 약물 Coverage@10은 22.39%와 19.58%, 질병 Coverage는 모두 85.91%다. 오른쪽 패널의 상위 10·30·50개 유사 이웃 보존율은 78.45%, 70.43%, 63.50%다. 그림에서는 보존율을 소수 첫째 자리까지 표시한다.

## 그림 재생성

저장소 루트에서 실행한다. 집계 JSON을 읽어 PNG와 PDF를 생성한다.

```sh
python -m pip install -r figures/requirements.txt
python figures/plot_louvain_auxiliary.py --output outputs/louvain-figures
```

## 실험 재실행

루트 README의 입력 준비 단계를 따라 공통 분할을 `outputs/splits/`에, `evidence_score` 열이 있는 `disease_gene_t03.csv`를 `outputs/louvain_input/`에 준비한다. Validation은 Train으로 학습한다. Test의 두 변형은 Train + Validation을 공통으로 사용한다. 결과 폴더에는 집계와 로컬 확인용 점수 파일이 저장된다.

```sh
python -m pip install -r louvain/requirements.txt
python louvain/run_hierarchy_ablation.py --split-dir outputs/splits --processed outputs/louvain_input --output outputs/louvain-hierarchy
python louvain/compare_louvain_boundary.py --split-dir outputs/splits --processed outputs/louvain_input --output outputs/louvain-boundary
python figures/plot_louvain_auxiliary.py --hierarchy outputs/louvain-hierarchy/hierarchy_validation.json --boundary outputs/louvain-boundary/boundary_comparison.json --output outputs/louvain-figures
```
