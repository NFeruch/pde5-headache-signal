import gzip, tarfile, csv

with tarfile.open("data/cc.tar") as t, open("erectile.csv", "w") as out:
    w = csv.writer(out)
    w.writerow(["sample", "gene", "cells", "detected"])
    for m in t:
        with gzip.open(t.extractfile(m)) as f:
            n = next(f).count(b",")
            for line in f:
                g = line.split(b",", 1)[0].strip(b'"').decode()
                if g in "PDE5A PRKG1 GUCY1A1 GUCY1A3 KCNJ8 ABCC9 MYH11".split():
                    vals = list(map(float, line.split(b",")[1:]))
                    assert len(vals) == n
                    w.writerow([m.name.split("_")[0], g, n, sum(x > 0 for x in vals)])
            out.flush()
