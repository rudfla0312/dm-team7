# SVD 보조실험

[run_energy_ablation.py](run_energy_ablation.py)는 공통 Train으로 정규화한 질병–약물 행렬을 만들고, rank별 에너지 보존율·상대 Frobenius 오차와 공통 Validation의 Recall@10·NDCG@10을 비교한다. 그림은 [energy_validation.json](results/auxiliary/energy_validation.json)의 집계 값을 사용한다.

| rank | 에너지 보존율 | Validation Recall@10 | Validation NDCG@10 |
|---:|---:|---:|---:|
| 300 | 39.27% | 24.76% | 22.27% |
| 1,227 (90% 기준) | 90.01% | 13.84% | 11.97% |

저장된 JSON은 원래 실험 집계다. 공통 분할 재실행에서 그림에 사용한 에너지·복원 오차·Recall@10·NDCG@10은 일치했다. 그림에 쓰지 않은 약물 Coverage와 rank 200의 NDCG@100은 원래 집계와 소폭 차이가 있었다.

## 그림 재생성

저장소 루트에서 실행한다. 집계 JSON을 읽어 PNG와 PDF를 생성한다.

```sh
python -m pip install -r figures/requirements.txt
python svd/plot_auxiliary.py --output outputs/svd-figures
```

## 실험 재실행

공통 분할을 `outputs/splits/`에 준비한다. 결과 폴더에는 집계와 로컬 확인용 점수 파일이 저장된다.

```sh
python -m pip install -r svd/requirements.txt
python svd/run_energy_ablation.py --split-dir outputs/splits --output outputs/svd-energy
python svd/plot_auxiliary.py --energy outputs/svd-energy/energy_validation.json --output outputs/svd-figures
```
