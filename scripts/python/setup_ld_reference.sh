#!/usr/bin/env bash
# 1000G phase 3 EUR PLINK bfile setup — coloc.susie LD reference için.
#
# Strateji:
#   1. MRC-IEU'nun pre-built 1KG v3 bfile'ı (clumping + LD matrix uyumlu) indir.
#   2. Açıp data/raw/ld_reference/1kg_v3_EUR/ altına yerleştir.
#   3. Plink ile EUR alt-örnek doğrulaması (zaten EUR-only).
#
# Boyut: tar ~10 GB, açıldıktan sonra ~12-14 GB.
# Süre: 30-60 dakika (network'e bağlı).

set -euo pipefail

ROOT="${HOME}/Desktop/gwas"
LD_DIR="${ROOT}/data/raw/ld_reference"
EUR_DIR="${LD_DIR}/1kg_v3_EUR"
TAR_URL="http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz"
TAR_FILE="${LD_DIR}/1kg.v3.tgz"

mkdir -p "${LD_DIR}"

if [[ -f "${EUR_DIR}/EUR.bed" ]]; then
  echo "✓ Mevcut: ${EUR_DIR}/EUR.bed"
  ls -la "${EUR_DIR}"/EUR.* | awk '{printf "  %s  %.0f MB\n", $NF, $5/1e6}'
  exit 0
fi

if [[ ! -f "${TAR_FILE}" ]]; then
  echo "İndiriliyor: ${TAR_URL}"
  echo "Hedef: ${TAR_FILE}"
  curl -fL --retry 3 --retry-delay 10 -o "${TAR_FILE}.part" "${TAR_URL}"
  mv "${TAR_FILE}.part" "${TAR_FILE}"
fi

echo "Açılıyor → ${LD_DIR}"
tar -xzf "${TAR_FILE}" -C "${LD_DIR}"

# tar normalde 1kg.v3/EUR.bed/.bim/.fam ürünlerini çıkarır
if [[ -d "${LD_DIR}/1kg.v3" ]]; then
  mv "${LD_DIR}/1kg.v3" "${EUR_DIR}"
fi

ls -la "${EUR_DIR}"/EUR.* 2>/dev/null && echo "✓ EUR bfile hazır" || echo "⚠️  EUR.* dosyaları beklenen yerde değil — ls ${EUR_DIR}"

echo "Boyutlar:"
du -sh "${EUR_DIR}" "${TAR_FILE}"

# Plink2 sanity check (eğer brew/conda kuruluysa)
if command -v plink2 &> /dev/null; then
  plink2 --bfile "${EUR_DIR}/EUR" --freq --out "${EUR_DIR}/EUR_sanity" 2>&1 | tail -5
elif command -v plink &> /dev/null; then
  plink --bfile "${EUR_DIR}/EUR" --freq --out "${EUR_DIR}/EUR_sanity" 2>&1 | tail -5
else
  echo "(plink/plink2 yok — sanity check skipped)"
fi
