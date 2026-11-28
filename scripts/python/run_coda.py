# /// script
# requires-python = ">=3.13,<3.14"
# dependencies = [
#     "pertpy==1.1.1",
#     "anndata==0.12.18",
#     "mudata==0.3.9",
#     "jax==0.10.2",
#     "jaxlib==0.10.2",
#     "numpyro==0.21.0",
#     "arviz==1.2.0",
#     "pandas==2.3.3",
#     "numpy==2.4.6",
# ]
# ///
"""Bayesian compositional test (scCODA) on sample-level counts.

Usage:
  uv run --script scripts/python/run_coda.py sccoda <in.h5ad> <out_prefix> [seed]

<in.h5ad> is a sample-level AnnData written by anndataR: X = cell counts
(samples x classes), obs columns `sample`, `reference` and `baseline` (the
baseline reference name), var column `class`.

pertpy scCODA (numpyro backend): reference class chosen automatically;
NUTS with 10,000 samples after 2,000 warm-up, seeded; spike-and-slab
effects, FDR 0.05 on the inclusion probabilities, 95 % equal-tailed
intervals.

Outputs: <out_prefix>_effects.csv, _intercepts.csv, _diagnostics.csv
(arviz summary: ess; one chain, so no r_hat) and _sampling.csv
(acceptance rate, reference class).
"""

import sys

import anndata as ad
import arviz as az
import numpy as np
import pandas as pd
import pertpy as pt


def main(model: str, in_h5ad: str, out_prefix: str, seed: int) -> None:
    adata = ad.read_h5ad(in_h5ad)
    adata.X = np.asarray(adata.X, dtype=float)
    baseline = str(adata.obs["baseline"].iloc[0])
    formula = f"C(reference, Treatment('{baseline}'))"
    if model == "sccoda":
        tool = pt.tl.Sccoda()
        mdata = tool.load(adata, type="sample_level")
        mdata = tool.prepare(mdata, formula=formula, reference_cell_type="automatic")
    else:
        sys.exit(f"Unknown model {model!r}.")
    tool.run_nuts(mdata, num_samples=10_000, num_warmup=2_000, rng_key=seed)
    tool.set_fdr(mdata, est_fdr=0.05, ci_prob=0.95)
    effects = tool.get_effect_df(mdata).reset_index()
    effects.to_csv(f"{out_prefix}_effects.csv", index=False)
    tool.get_intercept_df(mdata).reset_index().to_csv(
        f"{out_prefix}_intercepts.csv", index=False
    )
    params = mdata["coda"].uns["scCODA_params"]
    pd.DataFrame(
        {
            "model": [model],
            "reference_class": [params.get("reference_cell_type", "")],
            "baseline": [baseline],
            "acceptance_rate": [params.get("mcmc", {}).get("acceptance_rate", np.nan)],
            "seed": [seed],
        }
    ).to_csv(f"{out_prefix}_sampling.csv", index=False)
    try:
        arviz_data = tool.make_arviz(mdata, num_prior_samples=0)
        az.summary(arviz_data, var_names=["alpha"]).reset_index().to_csv(
            f"{out_prefix}_diagnostics.csv", index=False
        )
    except Exception as err:  # noqa: BLE001 (diagnostics must not lose the effects)
        print(f"arviz summary failed: {err}", file=sys.stderr)


if __name__ == "__main__":
    if len(sys.argv) not in (4, 5):
        sys.exit(__doc__)
    main(
        sys.argv[1],
        sys.argv[2],
        sys.argv[3],
        int(sys.argv[4]) if len(sys.argv) == 5 else 20261127,
    )
