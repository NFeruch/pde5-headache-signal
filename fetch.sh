set -e
mkdir -p data
cd data
for f in barcode_meta.csv.gz raw_counts.RDS.gz; do
curl -fsSL --retry 2 -O https://ftp.ncbi.nlm.nih.gov/geo/series/GSE197nnn/GSE197289/suppl/GSE197289_snRNA-seq_human_$f
done
curl -fsSL --retry 2 -o cc.tar https://ftp.ncbi.nlm.nih.gov/geo/series/GSE206nnn/GSE206528/suppl/GSE206528_RAW.tar
curl -fsSL --retry 2 -r 0-134217727 -o dura-prefix.rds https://zenodo.org/records/6473604/files/Final_CD45_neg_Dura.rds
cd ..
sha256sum -c sums
