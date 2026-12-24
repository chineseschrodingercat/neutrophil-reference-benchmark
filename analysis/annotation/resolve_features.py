"""Keep the original training-only cutoff resolution. Refuse changes outside the boundary tie."""

import numpy as np
from common import H, W, X, jwrite, rd, write


def resolve(a):
    ref = W.parents[1] / "environment/models"
    idx = rd(ref / "hvg_selection.tsv").set_index("gene", verify_integrity=True)
    runtime = a.var.copy()
    frozen = (ref / "hvgs.txt").read_text(encoding="utf8").splitlines()
    assert len(frozen) == len(set(frozen)) == 2000
    assert idx.index.equals(runtime.index) and len(idx) == 12842
    assert idx.index[idx.highly_variable].tolist() == frozen
    assert idx.index.tolist() == (ref / "shared_genes.txt").read_text(encoding="utf8").splitlines()
    assert (X / "shared_genes.txt").read_text(encoding="utf8").splitlines() == idx.index.tolist()
    # The supplied historical TSV stores eleven significant digits.
    for column in ["means", "variances", "variances_norm"]:
        observed = runtime[column].to_numpy(dtype=float)
        expected = idx[column].to_numpy(dtype=float)
        if not np.isfinite(observed).all() or not np.allclose(
            observed, expected, rtol=6e-11, atol=1e-14
        ):
            raise ValueError(
                "Training statistics differ for "
                + column
                + ". Verify input cells, versions and common symbols."
            )
    rank = runtime["variances_norm"].to_numpy(dtype=float)
    cut = np.sort(rank)[-2000]
    tied = np.isclose(rank, cut, rtol=1e-12, atol=1e-14)
    higher = (rank > cut) & ~tied
    primary = idx.highly_variable.to_numpy(dtype=bool)
    trial = runtime.highly_variable.to_numpy(dtype=bool)
    if higher.sum() != 1991 or tied.sum() != 16 or trial.sum() != 2000:
        raise ValueError("Unexpected membership of the training variance boundary.")
    assert np.array_equal(trial[~tied], higher[~tied]) and np.array_equal(
        primary[~tied], higher[~tied]
    )
    assert (tied & primary).sum() == (tied & trial).sum() == 9
    log = runtime.rename_axis("gene").reset_index()
    log["boundary_tie"] = tied
    log["used_for_recorded_fit"] = primary
    write(log, W / "audit/hvg_selection_runtime.tsv")
    jwrite(
        W / "audit/hvg_resolution.json",
        dict(
            higher=int(higher.sum()),
            tied=int(tied.sum()),
            selected_from_tie=int((tied & primary).sum()),
            runtime_only=idx.index[trial & ~primary].tolist(),
            recorded_only=idx.index[primary & ~trial].tolist(),
            list_sha256=H(ref / "hvgs.txt"),
            policy="Use the training list for the recorded fits only after checking all training statistics and every non-tied decision.",
        ),
    )
    # Preserve list bytes. No target labels or performance values are used here.
    (X / "hvgs.txt").write_bytes((ref / "hvgs.txt").read_bytes())
    print("Verified 1,991 higher and 9 of 16 tied genes. Runtime swaps", int(sum(primary & ~trial)))
    return frozen
