#!/usr/bin/env python3
"""05  Network test of the parcel effect maps against spin-test spatial nulls.

For each of the two Hedges' g maps from scripts/03 (baseline effect and Group x Time
interaction), tests each of the seven Yeo networks: the mean g of the network's parcels
minus the mean g of all other parcels, against 10,000 Hungarian spin rotations
(Alexander-Bloch et al., 2018; Markello & Misic, 2021) made with neuromaps
(Markello et al., 2022), as in Sebenius et al. (2023). Two-sided p with +1 correction;
Benjamini-Hochberg FDR across the seven networks of each map. Parcel positions: the
parcel vertex nearest the mean of its vertices' fsaverage sphere coordinates. Parcel
order (the rotations depend on it): 200 left-hemisphere parcels, then 200
right-hemisphere parcels, each sorted by name.

Checks (the run stops if any fails)
-----------------------------------
* 400 unique parcels with complete g values, 200 per hemisphere, all 7 networks in each
  hemisphere.
* 400 sphere positions that match the parcels exactly, all on the sphere surface.
* Every rotation keeps values within their hemisphere and is a one-to-one permutation.
* The null differences of the first rotations, recomputed parcel by parcel with pandas,
  equal the vectorized values; the p-values, recomputed with a plain loop, are equal.
Reported (not stopping): rotations identical to the observed map, duplicated rotations,
mean rotation distance.

Outputs (<output-dir>/)
-----------------------
network_difference_spin.csv          one row per map x network (Table 2)
parcel_data_analysis_order.csv       the analysed g maps in the parcel order used here
sphere_positions.csv                 the parcel positions on the sphere
spin_indices_hungarian.npz           the rotations (400 x n), for exact reproduction
null_statistics_<map>_hungarian.npz  null network differences (rotations x 7)
spin_qc.csv                          rotation checks
spin_metadata.json                   settings, seed, package versions, input hashes
figure_data/null_difference_<map>_hungarian.csv  null network differences (figure)
figure_data/rotated_maps_<map>_hungarian.csv     observed map and the first 5 rotations

Usage (from the repository root)
--------------------------------
python scripts/05_network_spin_test.py --fsaverage-dir $FREESURFER_HOME/subjects/fsaverage
Options:
  --stats          scripts/03 parcel statistics
                   (default outputs/03_stats/MIND_PRIMARY_EULER_KR_stats_baseline_age.csv)
  --annot-dir      folder with ?h.Schaefer2018_400Parcels_7Networks_order.annot for that
                   fsaverage (default <fsaverage-dir>/label)
  --positions-csv  reuse sphere_positions.csv from an earlier run instead of reading
                   fsaverage (the parcel order must match)
  --n-rotations 10000, --seed 20960805, --output-dir outputs/05_spin_test, --overwrite

Requires: numpy, pandas, scipy, nibabel, neuromaps (tested with neuromaps 0.0.7; see
requirements.txt). The rotations depend only on the positions, the seed and the
neuromaps code, so the same inputs and seed give the same rotations.

"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import time
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
SCRIPT_VERSION = "2026-11-28-v1"

N_PARCELS = 400
N_PER_HEMI = 200
HEMIS = ("lh", "rh")
ANNOT_NAME = "Schaefer2018_400Parcels_7Networks_order"
NON_CORTEX = ("Unknown", "Background+FreeSurfer_Defined_Medial_Wall", "Medial_Wall")
NETWORK_ORDER = ["Vis", "SomMot", "DorsAttn", "SalVentAttn", "Limbic", "Cont", "Default"]
N_NETWORKS = len(NETWORK_ORDER)
NETWORK_LABELS = {
    "Vis": "Visual",
    "SomMot": "Somatomotor",
    "DorsAttn": "Dorsal attention",
    "SalVentAttn": "Salience/ventral attention",
    "Limbic": "Limbic",
    "Cont": "Frontoparietal control",
    "Default": "Default mode",
}
OUTCOMES = {"baseline": "hedges_g_baseline", "interaction": "hedges_g_interaction_scaled"}
METHOD = "hungarian"
SPHERE_RADIUS_TOL = 0.02           # relative tolerance for "on the sphere surface"
N_ROTATED_MAPS_SAVED = 5


# ============================================================================
# Small utilities
# ============================================================================
def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def pkg_version(name: str):
    try:
        return version(name)
    except PackageNotFoundError:
        return None


def parse_network(region: str) -> str:
    parts = str(region).split("_")
    try:
        network = parts[parts.index("7Networks") + 2]
    except (ValueError, IndexError) as exc:
        raise SystemExit(f"Cannot parse the network from parcel name {region!r}") from exc
    if network not in NETWORK_ORDER:
        raise SystemExit(f"Unexpected network {network!r} in {region!r}")
    return network


def parse_hemisphere(region: str) -> str:
    lower = str(region).lower()
    if lower.startswith("lh_"):
        return "LH"
    if lower.startswith("rh_"):
        return "RH"
    raise SystemExit(f"Cannot parse the hemisphere from parcel name {region!r}")


def bh_fdr(p_values) -> np.ndarray:
    """Benjamini-Hochberg adjusted p-values."""
    p = np.asarray(p_values, dtype=float)
    order = np.argsort(p)
    adjusted = p[order] * p.size / np.arange(1, p.size + 1)
    adjusted = np.clip(np.minimum.accumulate(adjusted[::-1])[::-1], 0.0, 1.0)
    out = np.empty_like(adjusted)
    out[order] = adjusted
    return out


def p_two_sided_centered(null: np.ndarray, observed: float) -> float:
    """Two-sided p: rotations at least as far from the null mean as the observed value, +1."""
    c = float(np.mean(null))
    return float((1 + np.sum(np.abs(null - c) >= abs(observed - c))) / (null.size + 1))


def network_difference(maps: np.ndarray, codes: np.ndarray) -> np.ndarray:
    """Network mean minus the mean of all other parcels, for every map (rows) and network."""
    maps = np.atleast_2d(np.asarray(maps, dtype=float))
    out = np.empty((maps.shape[0], N_NETWORKS))
    for k in range(N_NETWORKS):
        m = codes == k
        out[:, k] = maps[:, m].mean(axis=1) - maps[:, ~m].mean(axis=1)
    return out


# ============================================================================
# Inputs
# ============================================================================
def load_maps(stats_path: Path) -> pd.DataFrame:
    """The two g maps in the analysis order: LH parcels then RH parcels, each sorted by name."""
    if not stats_path.exists():
        raise SystemExit(f"Missing statistics file: {stats_path} (run scripts/03 first)")
    stats = pd.read_csv(stats_path)
    need = {"region", *OUTCOMES.values()}
    if need - set(stats.columns):
        raise SystemExit(f"{stats_path} is missing columns {sorted(need - set(stats.columns))}")
    if len(stats) != N_PARCELS or stats["region"].duplicated().any():
        raise SystemExit(f"{stats_path} must have {N_PARCELS} unique parcels")
    regions = stats["region"].astype(str).tolist()
    lh = sorted(r for r in regions if r.lower().startswith("lh_"))
    rh = sorted(r for r in regions if r.lower().startswith("rh_"))
    if len(lh) != N_PER_HEMI or len(rh) != N_PER_HEMI:
        raise SystemExit(f"Expected 200 parcels per hemisphere; got LH={len(lh)}, RH={len(rh)}")
    data = stats.set_index("region").loc[lh + rh, list(OUTCOMES.values())].reset_index()
    data.insert(1, "hemisphere", data["region"].map(parse_hemisphere))
    data.insert(2, "network", data["region"].map(parse_network))
    data.insert(3, "network_label", data["network"].map(NETWORK_LABELS))
    if data[list(OUTCOMES.values())].isna().any().any():
        raise SystemExit("The g maps contain missing values")
    for hemi in ("LH", "RH"):
        present = set(data.loc[data.hemisphere == hemi, "network"])
        if present != set(NETWORK_ORDER):
            raise SystemExit(f"{hemi} is missing networks: {sorted(set(NETWORK_ORDER) - present)}")
    return data


def representative_vertices(sphere: dict, annot: dict) -> dict:
    """{region: (hemi, vertex)}: the parcel vertex nearest the mean of its sphere coordinates."""
    out = {}
    for hemi in HEMIS:
        coords = sphere[hemi][0]
        labels, _, names = annot[hemi]
        names = [n.decode() if isinstance(n, bytes) else n for n in names]
        for lab_id, name in enumerate(names):
            if name in NON_CORTEX:
                continue
            vidx = np.where(labels == lab_id)[0]
            if vidx.size == 0:
                continue
            pts = coords[vidx]
            centre = pts.mean(axis=0)
            nearest = vidx[np.argmin(((pts - centre) ** 2).sum(axis=1))]
            out[f"{hemi}_{name}"] = (hemi, int(nearest))
    return out


def positions_from_fsaverage(fsaverage_dir: Path, annot_dir: Path, regions: list):
    import nibabel.freesurfer.io as fsio
    sphere_files = {h: fsaverage_dir / "surf" / f"{h}.sphere" for h in HEMIS}
    annot_files = {h: annot_dir / f"{h}.{ANNOT_NAME}.annot" for h in HEMIS}
    for f in list(sphere_files.values()) + list(annot_files.values()):
        if not f.exists():
            raise SystemExit(f"Missing fsaverage file: {f}")
    sphere = {h: fsio.read_geometry(str(sphere_files[h])) for h in HEMIS}
    annot = {h: fsio.read_annot(str(annot_files[h])) for h in HEMIS}
    for h in HEMIS:
        if sphere[h][0].shape[0] != annot[h][0].shape[0]:
            raise SystemExit(f"{h}: sphere and annotation have different vertex counts")
    reps = representative_vertices(sphere, annot)
    lookup = {k.lower(): v for k, v in reps.items()}
    missing = [r for r in regions if r.lower() not in lookup]
    if missing or len(reps) != len(regions):
        raise SystemExit(f"Sphere parcels do not match the statistics parcels (missing: {missing[:5]})")
    vertex = [lookup[r.lower()][1] for r in regions]
    coords = np.asarray([sphere[lookup[r.lower()][0]][0][v] for r, v in zip(regions, vertex)], float)
    files = {f"{h}_{kind}": p for kind, d in (("sphere", sphere_files), ("annot", annot_files))
             for h, p in d.items()}
    return coords, vertex, {k: sha256(p) for k, p in files.items()}


def positions_from_csv(path: Path, regions: list):
    pos = pd.read_csv(path)
    if pos["region"].astype(str).tolist() != regions:
        raise SystemExit(f"{path}: parcels are not in the analysis order")
    return pos[["x", "y", "z"]].to_numpy(float), pos["sphere_vertex"].astype(int).tolist(), {path.name: sha256(path)}


def check_positions(coords: np.ndarray):
    radius = np.linalg.norm(coords, axis=1)
    if coords.shape != (N_PARCELS, 3) or np.any(np.abs(radius / radius.mean() - 1) > SPHERE_RADIUS_TOL):
        raise SystemExit("Some parcel positions are not on the sphere surface; check --fsaverage-dir")
    if np.unique(coords, axis=0).shape[0] != N_PARCELS:
        raise SystemExit("Two parcels have the same sphere position")
    return float(radius.min()), float(radius.max())


# ============================================================================
# Rotations and checks
# ============================================================================
def make_spins(coords, hemiid, n, seed):
    from neuromaps.nulls.spins import gen_spinsamples
    t0 = time.time()
    spins, cost = gen_spinsamples(coords, hemiid, n_rotate=n, method=METHOD, seed=seed,
                                  check_duplicates=True, return_cost=True)
    return np.asarray(spins, dtype=int), np.asarray(cost, float), time.time() - t0


def check_spins(spins: np.ndarray, hemiid: np.ndarray) -> dict:
    n_parcels, n_rot = spins.shape
    if not np.all(hemiid[spins] == hemiid[:, None]):
        raise SystemExit("A rotation moved values between hemispheres")
    if not np.all(np.sort(spins, axis=0) == np.arange(n_parcels)[:, None]):
        raise SystemExit("Some rotations are not one-to-one permutations")
    return {"n_rotations": n_rot,
            "rotations_identical_to_observed": int(np.sum(np.all(spins == np.arange(n_parcels)[:, None], axis=0))),
            "duplicated_rotations": int(n_rot - np.unique(spins, axis=1).shape[1])}


def pandas_null_check(observed, spins, network, null, n_check=5):
    """Recompute the first null differences parcel by parcel with pandas."""
    for j in range(n_check):
        frame = pd.DataFrame({"g": observed[spins[:, j]], "network": network})
        for k, net in enumerate(NETWORK_ORDER):
            diff = frame.loc[frame.network == net, "g"].mean() - frame.loc[frame.network != net, "g"].mean()
            if not np.isclose(diff, null[j, k], rtol=0, atol=1e-12):
                raise SystemExit("Pandas check of the null differences failed")


def loop_p(null_col, obs):
    c = sum(null_col) / len(null_col)
    k = sum(1 for v in null_col if abs(v - c) >= abs(obs - c))
    return (k + 1) / (len(null_col) + 1)


# ============================================================================
# Main
# ============================================================================
def run(args):
    stats_path = Path(args.stats)
    out = Path(args.output_dir)
    if out.exists() and any(out.iterdir()) and not args.overwrite:
        raise SystemExit(f"{out} is not empty; use --overwrite to replace its contents")
    if args.positions_csv is None and args.fsaverage_dir is None:
        raise SystemExit("Give --fsaverage-dir (or --positions-csv from an earlier run)")
    out.mkdir(parents=True, exist_ok=True)
    fig_dir = out / "figure_data"
    fig_dir.mkdir(exist_ok=True)

    print("[1/4] Loading the g maps", flush=True)
    data = load_maps(stats_path)
    regions = data["region"].tolist()
    codes = data["network"].map({n: i for i, n in enumerate(NETWORK_ORDER)}).to_numpy(int)
    hemiid = (data["hemisphere"] == "RH").to_numpy(int)
    data.to_csv(out / "parcel_data_analysis_order.csv", index=False, float_format="%.17g")

    print("[2/4] Parcel positions on the fsaverage sphere", flush=True)
    if args.positions_csv is not None:
        coords, vertex, pos_hashes = positions_from_csv(Path(args.positions_csv), regions)
        pos_source = f"reused from {Path(args.positions_csv).name}"
    else:
        fs_dir = Path(args.fsaverage_dir)
        annot_dir = Path(args.annot_dir) if args.annot_dir else fs_dir / "label"
        coords, vertex, pos_hashes = positions_from_fsaverage(fs_dir, annot_dir, regions)
        pos_source = "fsaverage ?h.sphere and Schaefer-400 annotation"
    rmin, rmax = check_positions(coords)
    pd.DataFrame({"region": regions, "hemisphere": data["hemisphere"], "network": data["network"],
                  "sphere_vertex": vertex, "x": coords[:, 0], "y": coords[:, 1], "z": coords[:, 2]}
                 ).to_csv(out / "sphere_positions.csv", index=False)
    print(f"      400 positions; radius {rmin:.2f}-{rmax:.2f} mm", flush=True)

    print(f"[3/4] Generating {args.n_rotations} rotations (seed {args.seed})", flush=True)
    spins, cost, secs = make_spins(coords, hemiid, args.n_rotations, args.seed)
    qc = check_spins(spins, hemiid)
    qc.update({"method": METHOD, "mean_reassignment_distance_mm": float(cost.mean()), "runtime_s": round(secs, 1)})
    pd.DataFrame([qc]).to_csv(out / "spin_qc.csv", index=False)
    np.savez_compressed(out / f"spin_indices_{METHOD}.npz", spins=spins.astype(np.int16), regions=np.asarray(regions))
    print(f"      {secs:.0f} s; identical rotations {qc['rotations_identical_to_observed']}; "
          f"duplicated rotations {qc['duplicated_rotations']}", flush=True)

    print("[4/4] Network differences, p-values and FDR", flush=True)
    rows = []
    for key, column in OUTCOMES.items():
        observed = data[column].to_numpy(float)
        obs = network_difference(observed, codes)[0]
        null = network_difference(observed[spins].T, codes)
        p = np.array([p_two_sided_centered(null[:, k], obs[k]) for k in range(N_NETWORKS)])
        q = bh_fdr(p)
        pandas_null_check(observed, spins, data["network"].to_numpy(), null)
        for k in range(N_NETWORKS):
            if not np.isclose(loop_p(null[:, k].tolist(), obs[k]), p[k], rtol=0, atol=1e-12):
                raise SystemExit("Loop check of the p-values failed")
        np.savez_compressed(out / f"null_statistics_{key}_{METHOD}.npz", observed_difference=obs,
                            null_difference=null, networks=np.asarray(NETWORK_ORDER))
        pd.DataFrame(null, columns=NETWORK_ORDER).to_csv(
            fig_dir / f"null_difference_{key}_{METHOD}.csv", index=False, float_format="%.17g")
        rot = pd.DataFrame({"region": regions, "network": data["network"], "observed": observed})
        for j in range(min(N_ROTATED_MAPS_SAVED, spins.shape[1])):
            rot[f"rotation_{j + 1}"] = observed[spins[:, j]]
        rot.to_csv(fig_dir / f"rotated_maps_{key}_{METHOD}.csv", index=False, float_format="%.17g")
        for k, net in enumerate(NETWORK_ORDER):
            m = codes == k
            rows.append({
                "outcome": key, "outcome_column": column, "spin_method": METHOD,
                "network": net, "network_label": NETWORK_LABELS[net], "n_parcels": int(m.sum()),
                "network_mean": float(observed[m].mean()), "other_parcels_mean": float(observed[~m].mean()),
                "network_difference": float(obs[k]), "null_mean": float(null[:, k].mean()),
                "null_q025": float(np.quantile(null[:, k], 0.025)),
                "null_q975": float(np.quantile(null[:, k], 0.975)),
                "spin_p_two_sided": float(p[k]), "spin_q_bh_7": float(q[k]),
                "n_rotations": int(null.shape[0])})
    res = pd.DataFrame(rows)
    res.to_csv(out / "network_difference_spin.csv", index=False)

    meta = {
        "script": Path(__file__).name, "script_version": SCRIPT_VERSION,
        "script_sha256": sha256(Path(__file__).resolve()),
        "stats_file": stats_path.name, "stats_sha256": sha256(stats_path),
        "positions": pos_source, "positions_sha256": pos_hashes,
        "parcel_order": "200 LH parcels then 200 RH parcels, each sorted by parcel name",
        "parcel_position": "parcel vertex nearest the mean of its vertices' fsaverage sphere coordinates",
        "n_rotations": args.n_rotations, "method": METHOD, "seed": args.seed, "check_duplicates": True,
        "statistic": "network mean g minus mean g of all other parcels",
        "p_value": "two-sided around the null mean, +1 correction", "fdr": "BH across 7 networks per map",
        "versions": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__,
                     "scipy": pkg_version("scipy"), "neuromaps": pkg_version("neuromaps"),
                     "nibabel": pkg_version("nibabel"), "scikit-learn": pkg_version("scikit-learn")},
        "runtime_s": round(secs, 1),
        "checks_passed": ["400 complete parcels, 200 per hemisphere, 7 networks per hemisphere",
                          "400 sphere positions on the sphere", "no values moved between hemispheres",
                          "one-to-one permutations", "pandas recomputation of first null values",
                          "loop recomputation of p-values"],
    }
    (out / "spin_metadata.json").write_text(json.dumps(meta, indent=2))
    shutil.copy2(Path(__file__).resolve(), out / Path(__file__).name)

    show = res[["outcome", "network_label", "n_parcels", "network_difference", "spin_p_two_sided", "spin_q_bh_7"]]
    print("\n" + show.to_string(index=False), flush=True)
    print(f"Done. Outputs in {out}", flush=True)


def build_parser():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--stats", default=str(REPO / "outputs" / "03_stats" / "MIND_PRIMARY_EULER_KR_stats_baseline_age.csv"),
                    help="Parcel statistics CSV from scripts/03")
    ap.add_argument("--fsaverage-dir", default=None, help="FreeSurfer fsaverage folder (uses surf/?h.sphere)")
    ap.add_argument("--annot-dir", default=None,
                    help="Folder with ?h.Schaefer2018_400Parcels_7Networks_order.annot for that fsaverage "
                         "(default: <fsaverage-dir>/label)")
    ap.add_argument("--positions-csv", default=None,
                    help="sphere_positions.csv from an earlier run, used instead of --fsaverage-dir")
    ap.add_argument("--output-dir", default=str(REPO / "outputs" / "05_spin_test"))
    ap.add_argument("--n-rotations", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=20960805, help="Random seed for the rotations")
    ap.add_argument("--overwrite", action="store_true")
    return ap


if __name__ == "__main__":
    run(build_parser().parse_args())
