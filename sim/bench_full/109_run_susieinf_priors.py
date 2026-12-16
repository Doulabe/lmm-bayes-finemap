# ==============================================================================
# 109_run_susieinf_priors.py
# SuSiE-inf (Cui et al. 2024, https://github.com/FinucaneLab/fine-mapping-inf) with the
# per-variant prior weights of 109_geuvadis_priors.R, on the replicates at
# sigma_g2 in {0.10, 0.50}. Settings as in 108_run_susieinf.py, pi0 = pi_j / sum(pi).
# Usage: python3 109_run_susieinf_priors.py <directory containing susieinf.py> [processes]
# ==============================================================================
import os, sys, csv
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import numpy as np
from multiprocessing import Pool

SRC = sys.argv[1]
NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 1
EXP = "results/bench_full_exact/69_geuvadis_dose_susieinf/export"
OUT = "results/bench_full_exact/70_geuvadis_priors"
L, B, SC, RG = 10, 25, ("inf", "mis", "mix"), ("sg0.10", "sg0.50")


def run_locus(locus):
    sys.path.insert(0, SRC)
    import susieinf
    out_fn = os.path.join(OUT, locus + "_susieinf_priors.csv")
    if os.path.exists(out_fn) and os.path.getsize(out_fn) > 0:
        return locus + " cached"
    with open(os.path.join(EXP, locus + "_jobs.csv")) as f:
        jobs = list(csv.DictReader(f))
    n, m = int(jobs[0]["n"]), int(jobs[0]["m"])
    X = np.fromfile(os.path.join(EXP, locus + "_X.bin"), dtype=np.float64).reshape((n, m), order="F")
    Y = np.fromfile(os.path.join(EXP, locus + "_Y.bin"), dtype=np.float64).reshape((n, len(jobs)), order="F")
    P = np.fromfile(os.path.join(OUT, locus + "_priors.bin"), dtype=np.float64).reshape((m, B * len(SC)), order="F")
    X = X * np.sqrt(n / (n - 1.0))
    LD = X.T.dot(X) / n
    eigvals, V = np.linalg.eigh(LD)
    Dsq = np.maximum(n * eigvals, 0)
    rows = []
    for i, job in enumerate(jobs):
        b = int(job["b"])
        if job["regime"] not in RG or b > B:
            continue
        y = Y[:, i] - Y[:, i].mean()
        z = X.T.dot(y) / np.sqrt(n)
        for s, sc in enumerate(SC):
            pj = P[:, (b - 1) * len(SC) + s]
            fit = susieinf.susie(z, float(y.dot(y)) / n, n, L, V=V, Dsq=Dsq, pi0=pj / pj.sum(), verbose=False)
            cs = susieinf.cred(fit["PIP"], coverage=0.95, purity=0.5, LD=LD)
            pip = 1.0 - np.prod(1.0 - fit["PIP"], axis=1)
            lead = []
            for c in cs:
                j = int(c[int(np.argmax(pip[c]))]) + 1
                if j not in lead:
                    lead.append(j)
            rows.append({"locus": locus, "regime": job["regime"], "b": b, "scenario": sc, "n_cs": len(cs),
                         "cs_top": ";".join(str(j) for j in lead), "tausq": fit["tausq"],
                         "sigmasq": fit["sigmasq"], "converged": fit["converged"]})
    with open(out_fn, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    return locus + " done"


if __name__ == "__main__":
    loci = sorted(f[:-9] for f in os.listdir(EXP) if f.endswith("_jobs.csv"))
    with Pool(NPROC) as pool:
        for msg in pool.imap_unordered(run_locus, loci):
            print(msg, flush=True)
