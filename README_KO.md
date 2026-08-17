# NIEB 코드 저장소 안내

**NIEB (network-informed empirical Bayes)** 를 Python으로 구현한 패키지입니다.
NIEB는 SAIGE-GENE+나 Meta-SAIGE 같은 유전자 수준 검정을 대체하지 않습니다.
이미 계산된 유전자 수준 P 값을 입력으로 받아, STRING 직접 이웃의 표현형별
근거를 이용해 후보 유전자를 후처리 방식으로 우선순위화합니다.

## 핵심 구현

- `p_i -> z_i = Phi^{-1}(1-p_i)` 변환
- 반정규분포 대립가설에 따른 one-sided Bayes factor
- STRING combined score 700 이상 직접 이웃
- 양의 null correlation 감쇠
- 동일 염색체 이웃은 softmax 분모에는 유지하되 직접 근거는 baseline 으로 대체
- softmax-weighted network score
- 총합을 고정하는 fixed-sum prior calibration
- beta grid 탐색과 BIC-like selection
- primary local FDR 및 secondary posterior-FDR step-up

## 가장 빠른 실행

```bash
python -m pip install -e .
bash examples/run_quickstart.sh
```

실제 분석에서는 다음 네 입력이 필요합니다.

1. `gene, p_value` 유전자 수준 P 값
2. `gene_a, gene_b, combined_score` STRING edge
3. `gene, chromosome` 염색체 매핑
4. `gene_a, gene_b, correlation` edge correlation

4번은 자기 파이프라인의 null replicate 에서 `nieb estimate-correlations` 로
직접 만들 수 있습니다. 여러 표현형을 한 번에 돌릴 때는 `phenotype` 열을 추가한
뒤 `nieb batch` 를 사용합니다.

## 데이터 주의

UK Biobank 및 All of Us 개인 수준 데이터는 절대 이 저장소에 올리지 않습니다.
`data/private/`, `data/raw/`, `results/` 는 `.gitignore` 에 포함되어 있습니다.
