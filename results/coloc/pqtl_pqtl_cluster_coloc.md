# Faz 4C — pQTL-pQTL coloc (multi-protein cluster)

Aynı LD bloğunda iki protein hedefi MR-pozitif olduğunda, gerçekten aynı causal variant'ı mı paylaşıyorlar yoksa ayrı sinyaller mi? Hocanın D016 kuralı.

**Yorum:**
- `shared_causal_likely` (PP.H4 ≥0.80 & H4/H3 ≥5): iki protein aynı causal variant tarafından regule ediliyor → **target unresolved**
- `distinct_causal_likely` (PP.H3 ≥0.80): farklı causal variantlar → her iki protein bağımsız hedef adayı
- `ambiguous`: ne biri ne diğeri net

## Cluster sonuçları

| Cluster | Protein 1 | Protein 2 | n_intersect | PP.H4 | PP.H3 | H4/H3 | Decision |
|---------|-----------|-----------|------------:|------:|------:|------:|----------|
| 15q26_FES_FURIN | FES | FURIN | 10901 | 0.795 | 0.205 | 3.9 | ambiguous |
| 12_C1S_C1R | C1S | C1R | 10439 | 0.995 | 0.005 | 204.4 | shared_causal_likely |
| 1p13_CELSR2_SORT1 | CELSR2 | SORT1 | 8760 | 0.000 | 1.000 | 0.0 | distinct_causal_likely |
| 2_85M_VAMP5_VAMP8 | VAMP5 | VAMP8 | 9724 | 0.001 | 0.999 | 0.0 | distinct_causal_likely |
