set -eu
cd "$(dirname "$0")"
mode=${1:-pilot}
case "$mode" in
    geo|pilot|full) ;;
    *) echo 'Usage: bash reproduce.sh [geo|pilot|full]' >&2; exit 2 ;;
esac
bash fetch.sh geo
root=$PWD
mkdir -p runs
run=$(mktemp -d runs/run.XXXXXXXX)
echo "Results in $root/$run"
ln -s "$root/data" "$run/data"
cd "$run"
python "$root/tg.py"
python "$root/cc.py"
if [ "$mode" = full ]; then
    (cd "$root" && bash fetch.sh full)
    head -c 134217728 data/Final_CD45_neg_Dura.rds > dura-prefix.rds
    sed -n "s|  data/dura-prefix.rds$|  dura-prefix.rds|p" "$root/sums" | sha256sum -c -
    R --vanilla --slave -f "$root/inspect.R" > inspection.txt
    cat inspection.txt
    python "$root/dura.py" RNA.rds dura-prefix.rds
elif [ "$mode" = pilot ]; then
    (cd "$root" && bash fetch.sh pilot)
    python "$root/dura.py"
fi
status=0
for ref in "$root"/*.csv; do
    case "$mode:${ref##*/}" in
        geo:dura*.csv|geo:coverage.csv) continue ;;
    esac
    cmp "$ref" "${ref##*/}" || status=1
done
exit "$status"
