set -eu
mkdir -p data
zenodo=https://zenodo.org/records/6473604/files/Final_CD45_neg_Dura.rds
geo=https://ftp.ncbi.nlm.nih.gov/geo/series

fetch() (
    file=$1
    shift
    if [ "$file" = data/Final_CD45_neg_Dura.rds ]; then
        # Serialize access to the shared partial file through publication.
        exec 9<data
        flock 9
        check=md5sum
        digest=63fc74ba2d15ab1ac9cd9b6ada022833
    else
        check=sha256sum
        digest=$(awk -v path="$file" '$2 == path {print $1}' sums)
        test -n "$digest"
    fi
    verify() { printf '%s  %s\n' "$digest" "$1" | "$check" -c -; }
    if [ -e "$file" ]; then
        verify "$file"
        exit
    fi
    if [ "$check" = md5sum ]; then
        tmp=$file.part
        test ! -L "$tmp"
        curl -fsSL --retry 2 -o "$tmp" -C - "$@"
    else
        tmp=$(mktemp data/.download.XXXXXXXX)
        trap 'rm -f "$tmp"' EXIT
        curl -fsSL --retry 2 -o "$tmp" "$@"
    fi
    verify "$tmp"
    ln -T "$tmp" "$file"
    if [ "$check" = md5sum ]; then rm -f "$tmp"; fi
)

case ${1:-pilot} in
    geo|pilot)
        for suffix in barcode_meta.csv.gz raw_counts.RDS.gz; do
            name=GSE197289_snRNA-seq_human_$suffix
            fetch "data/$name" "$geo/GSE197nnn/GSE197289/suppl/$name"
        done
        fetch data/cc.tar "$geo/GSE206nnn/GSE206528/suppl/GSE206528_RAW.tar"
        if [ "${1:-pilot}" = pilot ]; then
            fetch data/dura-prefix.rds -r 0-134217727 "$zenodo"
        fi ;;
    full) fetch data/Final_CD45_neg_Dura.rds "$zenodo" ;;
    *) echo 'Usage: bash fetch.sh [geo|pilot|full]' >&2; exit 2 ;;
esac
