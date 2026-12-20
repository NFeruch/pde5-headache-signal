from pathlib import Path
import sys

import pandas as pd



def identifiers(absent):
    missing = set(absent.split())
    rows = {"GUCY1A1", "GUCY1A3"} - missing
    if len(rows) > 1:
        raise ValueError("Ambiguous GUCY1A1 rows")
    return next(iter(rows), "absent")


def eligibility(frame):
    donors = frame[["group", "donor", "sample"]].drop_duplicates()
    labels = frame[["cellID"]].drop_duplicates()
    grid = donors.merge(labels, how="cross")
    keys = ["group", "donor", "sample", "cellID"]
    grid = grid.merge(frame[keys + ["N"]], how="left", validate="one_to_one")
    grid["N"] = grid.N.fillna(0).astype(int)
    grid["sample_N"] = grid.groupby("sample").N.transform("sum")
    groups = grid.groupby(["group", "cellID"])
    grid["label_N"] = groups.N.transform("sum")
    grid["majority"] = 2 * grid.N > grid.label_N
    grid["state"] = "observed"
    grid.loc[grid.N == 0, "state"] = "absent"
    grid.loc[grid.cellID == "unresolved", "state"] = "unresolved"
    grid["minimum_N"] = groups.N.transform("min")
    for floor in (10, 30, 50):
        eligible = (grid.minimum_N >= floor) & grid.cellID.ne("unresolved")
        grid[f"status_{floor}"] = grid.state.mask((grid.state == "observed") & (grid.N < floor), "below_floor")
        grid[f"group_{floor}"] = eligible
        grid[f"all_groups_{floor}"] = eligible.groupby(grid.cellID).transform("all")
    return grid.drop(columns="state")


def main(source, out):
    out.mkdir(parents=True)
    for name in ("snRNA", "scRNA", "features"):
        path = source / f"{name}.csv"
        if path.read_bytes() != (Path("qc/results") / path.name).read_bytes():
            raise ValueError(f"Task 002 mismatch in {name}")
        frame = pd.read_csv(path, keep_default_na=False)
        if name == "features":
            frame["gene_2982_source"] = frame.absent.map(identifiers)
        else:
            frame = eligibility(frame)
        frame.to_csv(out / path.name, index=False)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
