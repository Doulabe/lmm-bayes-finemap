# ==============================================================================
# 108_run_susieinf.py
# Fits SuSiE-inf (Cui et al. 2024, https://github.com/FinucaneLab/fine-mapping-inf)
# on the phenotypes exported by 108_geuvadis_dose_susieinf.R.
# Usage: python3 108_run_susieinf.py <directory containing susieinf.py> [processes]
# Settings: L = 10, method of moments (package default), 95% credible sets with
# purity 0.5, one lead variant (largest PIP) per credible set.
# ==============================================================================
import os, sys, csv
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[v] = "1"
import numpy as np
from multiprocessing import Pool

SRC = sys.argv[1]
NPROC = int(sys.argv[2]) if len(sys.argv) > 2 else 4
OUT = "results/bench_full_exact/69_geuvadis_dose_susieinf"
EXP = os.path.join(OUT, "export")
L = 10


def run_locus(locus):
    sys.path.insert(0, SRC)
    import susieinf
    out_fn = os.path.join(OUT, locus + "_susieinf.csv")
    if os.path.exists(out_fn) and os.path.getsize(out_fn) > 0:
        return locus + " cached"
    with open(os.path.join(EXP, locus + "_jobs.csv")) as f:
        jobs = list(csv.DictReader(f))
    n, m = int(jobs[0]["n"]), int(jobs[0]["m"])
    X = np.fromfile(os.path.join(EXP, locus + "_X.bin"), dtype=np.float64).reshape((n, m), order="F")
    Y = np.fromfile(os.path.join(EXP, locus + "_Y.bin"), dtype=np.float64).reshape((n, len(jobs)), order="F")
    X = X * np.sqrt(n / (n - 1.0))            # columns with X'X/n of unit diagonal
    LD = X.T.dot(X) / n
    eigvals, V = np.linalg.eigh(LD)
    Dsq = np.maximum(n * eigvals, 0)
    rows = []
    for i, job in enumerate(jobs):
        y = Y[:, i] - Y[:, i].mean()
        z = X.T.dot(y) / np.sqrt(n)
        fit = susieinf.susie(z, float(y.dot(y)) / n, n, L, V=V, Dsq=Dsq, verbose=False)
        cs = susieinf.cred(fit["PIP"], coverage=0.95, purity=0.5, LD=LD)
        pip = 1.0 - np.prod(1.0 - fit["PIP"], axis=1)
        lead = []
        for s in cs:
            j = int(s[int(np.argmax(pip[s]))]) + 1          # 1-based index
            if j not in lead:
                lead.append(j)
        rows.append({"locus": locus, "regime": job["regime"], "b": job["b"], "n_cs": len(cs),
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
