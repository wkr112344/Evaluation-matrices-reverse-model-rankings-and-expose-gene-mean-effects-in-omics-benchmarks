"""Score the seven published models on the same 3,603 records against the archived SDST benchmark target,
beta2020 (MODZ) and dcic2021 (CD).

Inputs:
  --archive : benchmark_predictions.zip (predictions, target arrays, test identities, run index)
  --af1-root: extracted Additional file 1 (reads Table S31)
Outputs in --out:
  S57_benchmark_target_per_record.csv
  S57b_benchmark_target_model_scores.csv
  S57c_benchmark_target_pairwise_contrasts.csv
  S57_target_runs.csv

Each model's archived target array is used (canonical treated-minus-control for CIGER, DeepCE, MultiDCP,
TranSiGen and XPert; model-specific normalized target for PRnet and PertDiT). r_sdst_canonical gives the
common-scale sensitivity using the MultiDCP seed-343 target for every model.
"""
import argparse
import io
import os
import zipfile
from pathlib import Path

import numpy as np
import pandas as pd

MODELS = ["CIGER", "DeepCE", "MultiDCP", "PRnet", "PertDiT", "TranSiGen", "XPert"]
PRIMARY_REFS = ["r_sdst", "r_modz", "r_cd"]
ALL_REFS = ["r_sdst", "r_sdst_canonical", "r_modz", "r_cd"]


def row_pcc(x, y):
    x = np.asarray(x, dtype=np.float64)
    y = np.asarray(y, dtype=np.float64)
    x = x - x.mean(axis=1, keepdims=True)
    y = y - y.mean(axis=1, keepdims=True)
    num = (x * y).sum(axis=1)
    den = np.sqrt((x * x).sum(axis=1) * (y * y).sum(axis=1))
    assert np.all(den > 0), "constant vector in Pearson calculation"
    return num / den


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive", default=os.environ.get("BENCH_PRED_ZIP", "benchmark_predictions.zip"))
    ap.add_argument("--af1-root", default=".")
    ap.add_argument("--out", default="reproduced_S57")
    ap.add_argument("--bootstrap", type=int, default=20000)
    ap.add_argument("--seed", type=int, default=20261218)
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    af1 = Path(args.af1_root)

    s31 = pd.read_csv(next((af1 / "csv").glob("* - S31_*.csv")), encoding="utf-8-sig")
    assert list(s31.columns) == [
        "model", "fold", "sample_id", "cell", "drug",
        "pearson_beta2020", "pearson_dcic2021", "difference",
    ]
    assert set(s31.model) == set(MODELS)
    assert s31.groupby("model").size().eq(3603).all()
    assert s31.groupby("model").sample_id.nunique().eq(3603).all()

    with zipfile.ZipFile(args.archive) as z:
        ri = pd.read_csv(io.BytesIO(z.read("benchmark_predictions/run_index.csv")))
        ai = pd.read_csv(io.BytesIO(z.read("benchmark_predictions/asset_index.csv")))
        ai["key"] = ai.run_id + "|" + ai.role
        assets = ai.set_index("key").to_dict("index")

        ri["is_primary"] = ri.cohorts.fillna("").str.split("|").apply(lambda xs: "primary" in xs)
        f = ri[
            (ri.condition == "Full")
            & (ri.split_seed == 131419)
            & (ri.model.isin(MODELS))
            & ri.is_primary
        ].copy()
        f["fold"] = f.fold.astype(int)
        assert f.groupby(["model", "fold"]).size().eq(1).all()
        runs = {(r.model, int(r.fold)): r for _, r in f.iterrows()}
        assert len(runs) == 35

        def read_asset(run_id, role):
            a = assets[f"{run_id}|{role}"]
            return z.read(a["path"]), a

        canonical = {}
        for fold in range(5):
            run_id = runs[("MultiDCP", fold)].run_id
            ids_bytes, _ = read_asset(run_id, "test_identities")
            ti = pd.read_csv(io.BytesIO(ids_bytes))
            gt_bytes, _ = read_asset(run_id, "ground_truth")
            gt = np.load(io.BytesIO(gt_bytes))
            assert len(ti) == len(gt) and ti.sample_id.is_unique
            canonical[fold] = (pd.Series(np.arange(len(ti)), index=ti.sample_id.values), gt)

        rows = []
        run_rows = []
        for m in MODELS:
            for fold in range(5):
                r = runs[(m, fold)]
                run_id = r.run_id
                ids_bytes, _ = read_asset(run_id, "test_identities")
                ti = pd.read_csv(io.BytesIO(ids_bytes))
                assert ti.sample_id.is_unique
                sidx = pd.Series(np.arange(len(ti)), index=ti.sample_id.values)
                sub = s31[(s31.model == m) & (s31.fold == fold)].copy()
                idx = sidx.reindex(sub.sample_id.values)
                assert idx.notna().all(), (m, fold, "missing sample ids")
                idx = idx.astype(int).values
                pbytes, pmeta = read_asset(run_id, "predictions")
                pred = np.load(io.BytesIO(pbytes))
                gbytes, gmeta = read_asset(run_id, "ground_truth")
                gt = np.load(io.BytesIO(gbytes))
                assert len(pred) == len(gt) == len(ti)
                sub["run_id"] = run_id
                sub["target_space"] = r.target_space
                sub["r_sdst"] = row_pcc(pred[idx], gt[idx])
                cidx = canonical[fold][0].reindex(sub.sample_id.values).astype(int).values
                sub["r_sdst_canonical"] = row_pcc(pred[idx], canonical[fold][1][cidx])
                assert np.isfinite(sub[["r_sdst", "r_sdst_canonical"]].to_numpy()).all()
                rows.append(sub)
                run_rows.append(
                    {
                        "model": m,
                        "fold": fold,
                        "run_id": run_id,
                        "training_seed": int(r.training_seed),
                        "target_space": r.target_space,
                        "n_records": len(sub),
                        "prediction_sha256": pmeta["sha256"],
                        "ground_truth_sha256": gmeta["sha256"],
                        "prediction_original_name": pmeta["original_name"],
                        "ground_truth_original_name": gmeta["original_name"],
                    }
                )

    df = pd.concat(rows, ignore_index=True)
    df = df.rename(columns={"pearson_beta2020": "r_modz", "pearson_dcic2021": "r_cd"})
    df = df.drop(columns=["difference"])
    df["model"] = pd.Categorical(df["model"], categories=MODELS, ordered=True)
    df = df.sort_values(["model", "fold", "sample_id"]).reset_index(drop=True)
    df["model"] = df["model"].astype(str)
    df = df[
        [
            "model", "fold", "sample_id", "cell", "drug", "run_id", "target_space",
            "r_sdst", "r_sdst_canonical", "r_modz", "r_cd",
        ]
    ]
    assert len(df) == 25221 and df[ALL_REFS].notna().all().all()
    df.to_csv(
        out / "S57_benchmark_target_per_record.csv",
        index=False, encoding="utf-8-sig", lineterminator="\r\n",
    )
    pd.DataFrame(run_rows).to_csv(
        out / "S57_target_runs.csv",
        index=False, encoding="utf-8-sig", lineterminator="\r\n",
    )

    drug = df.groupby(["model", "drug"], observed=True)[ALL_REFS].mean().reset_index()
    assert drug.groupby("model").size().eq(686).all()
    means = drug.groupby("model", observed=True)[ALL_REFS].mean().reindex(MODELS)
    ranks = means.rank(ascending=False, method="min").astype(int)

    nd = drug.drug.nunique()
    piv = drug.pivot(index="drug", columns="model", values=ALL_REFS).reindex(
        columns=pd.MultiIndex.from_product([ALL_REFS, MODELS])
    )
    x = np.stack([piv[ref].to_numpy() for ref in ALL_REFS], axis=-1)
    assert x.shape == (nd, len(MODELS), len(ALL_REFS)) and np.isfinite(x).all()
    B = args.bootstrap
    rng = np.random.default_rng(np.random.SeedSequence([args.seed, 57]))
    boot = np.empty((B, len(MODELS), len(ALL_REFS)))
    chunk = 2000
    for start in range(0, B, chunk):
        stop = min(start + chunk, B)
        idx = rng.integers(0, nd, (stop - start, nd))
        boot[start:stop] = x[idx].mean(axis=1)
    lo = np.percentile(boot, 2.5, axis=0)
    hi = np.percentile(boot, 97.5, axis=0)

    summ = pd.DataFrame({"model": MODELS})
    for k, ref in enumerate(ALL_REFS):
        summ[f"{ref}_mean"] = means[ref].values
        summ[f"{ref}_lo95"] = lo[:, k]
        summ[f"{ref}_hi95"] = hi[:, k]
        summ[f"{ref}_rank"] = ranks[ref].values
    summ["n_records"] = 3603
    summ["n_drugs"] = nd
    summ.to_csv(
        out / "S57b_benchmark_target_model_scores.csv",
        index=False, encoding="utf-8-sig", lineterminator="\r\n",
    )

    keep = [ALL_REFS.index(ref) for ref in PRIMARY_REFS]
    pairs = [(i, j) for i in range(len(MODELS)) for j in range(i + 1, len(MODELS))]
    diff = np.empty((len(pairs), len(keep)))
    for p, (i, j) in enumerate(pairs):
        diff[p] = means.iloc[i][PRIMARY_REFS].values - means.iloc[j][PRIMARY_REFS].values
    draw = np.empty((B, len(pairs), len(keep)))
    for p, (i, j) in enumerate(pairs):
        draw[:, p, :] = boot[:, i, :][:, keep] - boot[:, j, :][:, keep]
    se = draw.std(axis=0, ddof=1)
    crit = float(np.quantile(np.max(np.abs((draw - diff) / se), axis=(1, 2)), 0.95))
    lo_s = diff - crit * se
    hi_s = diff + crit * se
    lo_m = np.percentile(draw, 2.5, axis=0)
    hi_m = np.percentile(draw, 97.5, axis=0)
    out_rows = []
    for p, (i, j) in enumerate(pairs):
        row = {"model_A": MODELS[i], "model_B": MODELS[j]}
        for k, ref in enumerate(PRIMARY_REFS):
            row[f"{ref}_A_minus_B"] = diff[p, k]
            row[f"{ref}_lo95_simultaneous"] = lo_s[p, k]
            row[f"{ref}_hi95_simultaneous"] = hi_s[p, k]
            row[f"{ref}_sign_simultaneous"] = (
                1 if lo_s[p, k] > 0 else (-1 if hi_s[p, k] < 0 else 0)
            )
            row[f"{ref}_lo95_marginal"] = lo_m[p, k]
            row[f"{ref}_hi95_marginal"] = hi_m[p, k]
        row["flip_sdst_vs_modz"] = int(np.sign(diff[p, 0]) != np.sign(diff[p, 1]))
        row["flip_sdst_vs_cd"] = int(np.sign(diff[p, 0]) != np.sign(diff[p, 2]))
        out_rows.append(row)
    pw = pd.DataFrame(out_rows)
    pw.to_csv(
        out / "S57c_benchmark_target_pairwise_contrasts.csv",
        index=False, encoding="utf-8-sig", lineterminator="\r\n",
    )

    print(pd.DataFrame({"model": MODELS, **{ref: means[ref].values for ref in ALL_REFS}}).round(6).to_string(index=False))
    print("simultaneous critical multiplier (63 contrasts): %.5f" % crit)
    print("flips SDST vs MODZ: %d | SDST vs CD: %d" % (pw.flip_sdst_vs_modz.sum(), pw.flip_sdst_vs_cd.sum()))
    tx = pw[(pw.model_A == "TranSiGen") & (pw.model_B == "XPert")].iloc[0]
    for ref in PRIMARY_REFS:
        print(
            "XPert minus TranSiGen %s: %.6f [%.6f, %.6f]"
            % (ref, -tx[f"{ref}_A_minus_B"], -tx[f"{ref}_hi95_simultaneous"], -tx[f"{ref}_lo95_simultaneous"])
        )


if __name__ == "__main__":
    main()
