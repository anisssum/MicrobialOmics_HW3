"""
Apply the rule where the answer is not known.

Many viruses in these families were found by sequencing an environment rather
than an organism, so their record names no host. If the rule of block B holds,
the cell such a virus replicates in should be the cellular genome its codon
usage sits closest to. This script asks that question of every host-less virus
and, in particular, whether any of them lands on a microsporidium.

Input   data/features_viral.tsv, data/features_cellular.tsv,
        data/viruses_labelled.tsv, data/raw/cellular_index.tsv
Output  results/tables/screen_unknown_host.tsv
        results/tables/microsporidia_candidates.tsv
"""
import sys
from pathlib import Path
from importlib import import_module

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
SYN_CODONS = import_module("02_composition").SYN_CODONS
tests = import_module("03_tests")

TAB = Path("results/tables")
TAB.mkdir(parents=True, exist_ok=True)


def main():
    vir, cel = tests.load()
    vir = vir[vir.n_codons >= 300]
    D = tests.distances(vir, cel, SYN_CODONS)
    role = cel.set_index("id").role

    unknown = vir[vir.host_class.isin(["unknown", "none"]) | vir.host_class.isna()]
    rows = []
    for _, v in unknown.iterrows():
        d = D.loc[v.id].sort_values()
        best, second = d.index[0], d.index[1]
        by_role = d.groupby(role).min()
        runner_up = by_role.drop(role[best]).min()
        rows.append(dict(
            acc=v.id, virus=v.organism, family=str(v.lineage).split(";")[-2:],
            mol_type=v.mol_type, length=v.length,
            nearest=best, nearest_role=role[best], d_nearest=d.iloc[0],
            second=second, d_second=d.iloc[1],
            margin_over_next_role=float(runner_up - d.iloc[0]),
            **{f"d_{r}": by_role.get(r, np.nan) for r in sorted(role.unique())}))
    S = pd.DataFrame(rows)
    S.to_csv(TAB / "screen_unknown_host.tsv", sep="\t", index=False)
    print(f"{len(S)} viruses with no host in the record")
    if not S.empty:
        print(S.nearest_role.value_counts().to_string())

    cand = S[S.nearest_role == "microsporidium"].sort_values("margin_over_next_role",
                                                             ascending=False)
    cand.to_csv(TAB / "microsporidia_candidates.tsv", sep="\t", index=False)
    print(f"\n{len(cand)} land on a microsporidium")
    if not cand.empty:
        print(cand[["acc", "virus", "nearest", "d_nearest",
                    "margin_over_next_role"]].to_string(index=False))


if __name__ == "__main__":
    main()
