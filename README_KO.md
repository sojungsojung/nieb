# NIEB 코드 저장소 안내

이 저장소는 AJHG 제출 원고의 **NIEB (network-informed empirical Bayes)**
방법을 Python으로 구현한 것입니다. NIEB는 SAIGE-GENE+나 Meta-SAIGE를
대체하지 않고, 이미 계산된 유전자 수준 P 값을 입력으로 받아 STRING 직접
이웃의 표현형별 근거를 이용해 후보 유전자를 후처리 방식으로 우선순위화합니다.

## 핵심 구현

- `p_i -> z_i = Phi^{-1}(1-p_i)` 변환
- 반정규분포 대립가설에 따른 one-sided Bayes factor
- STRING combined score 700 이상 직접 이웃
- 양의 null correlation 감쇠
- 동일 염색체 이웃은 softmax 분모에는 유지하되 직접 근거는 0으로 처리
- softmax-weighted network score
- 평균을 고정하는 fixed-sum prior calibration
- 원고에 기재된 beta grid와 BIC-like selection
- primary local FDR 및 secondary posterior-FDR step-up
- degree-preserving rewiring, phenotype-label permutation, 외부 근거 기준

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

83개 표현형 일괄 분석은 `analysis/scripts/run_nieb_batch.py`, 80개 null
replicate의 leave-one-out 분석은 `run_null_leave_one_out.py`, 99개 rewired
network 분석은 `run_network_rewiring.py`를 사용합니다.

## 데이터 주의

UK Biobank 및 All of Us 개인 수준 데이터는 절대 이 저장소에 올리지 않습니다.
`data/private/`, `data/raw/`, `results/`는 `.gitignore`에 포함되어 있습니다.
Supplemental Tables에서 가져온 집계형 reference table만
`analysis/reference/`에 포함했습니다.
