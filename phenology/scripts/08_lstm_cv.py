"""
LSTM start and end models, scored out of fold with the same 10 folds as every other method.

The network and training, per species and fold:

    LSTM(21 -> 64, 2 layers) -> Linear(64, 1) -> ReLU on the last time step
    L1 loss, Adam lr 1e-3, 60 epochs, mini-batches of 64 observations
    inputs min-max scaled per feature over the training set, clipped to [0, 1]

    start  sequence = 2 October of the previous year onward, first 90 + MFD days
           (MFD = the species' mean start day, as in 06_build_seasonal_features.py);
           target scaled as (DOY - 1) / 364; rows and order of start_seasonal.parquet
    end    (--stage end) the 90 days from the observed start; target the flowering
           DURATION scaled by 1/90; rows and order of end_pairs.parquet

Folds are `folds` of 09_start_models.py (same seed and assignment). The
initialisation is redrawn when the final ReLU starts dead, i.e. outputs zero for
every training sequence (see `_train_claimed`).

Work is one unit per (species, fold). Any number of processes -- CPU array tasks
and GPU jobs together -- share the pool through claim files: a unit is taken by
atomically creating `<unit>.claim`, and finished by writing `<unit>.npz`. GPU jobs
take the largest units first (--order desc), CPU jobs the smallest (--order asc,
optionally --max-work to leave the big ones to the GPUs). Claims left by a job
that is no longer running are cleared at start-up, so every run is resumable.
`submit_lstm_cv.sh` is a Slurm template for the CPU jobs.

The full-data models used in simulation are trained by 13_fit_final_models.py
(phen_models.train_lstm, the same procedure on all rows).

Config keys: work_dir.

Outputs (in <work_dir>/phenology/)
    lstm_start/mb64/preds/<species>_f<fold>.npz
    lstm_end/mb64/preds/<species>_f<fold>.npz               (--stage end)
    lstm_start/mb64_preds.parquet, lstm_end/mb64_preds.parquet   (after --collect)

Usage
    python 08_lstm_cv.py --workers 30
    python 08_lstm_cv.py --species 163 --workers 10
    python 08_lstm_cv.py --order asc --max-work 2e7 --workers 32     # CPU
    python 08_lstm_cv.py --device cuda --order desc --workers 2      # GPU
    python 08_lstm_cv.py --collect
    python 08_lstm_cv.py --stage end ...                             # the same for the end
"""

from __future__ import annotations

import argparse
import logging
import os
import socket
import subprocess
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd

import phen_paths as P

FEATURE_DIR = P.FEATURES
SEASONAL = FEATURE_DIR / "start_seasonal.parquet"
SEQ = FEATURE_DIR / "lstm_seq.npy"
SEQ_INDEX = FEATURE_DIR / "lstm_seq_index.parquet"
OUT_ROOT = P.LSTM_START
END_PAIRS = FEATURE_DIR / "end_pairs.parquet"
SEQ_END = FEATURE_DIR / "lstm_end_seq.npy"
SEQ_END_INDEX = FEATURE_DIR / "lstm_end_seq_index.parquet"
OUT_ROOT_END = P.LSTM_END
END_DAYS = 90

MIN_N = 5           # as 09_start_models.py
BATCH_SIZE = 64
KFOLD = 10
SEED = 42
EPOCHS = 60
LR = 1e-3
HIDDEN = 64
LAYERS = 2
N_FEATURES = 21
CHUNK = 512         # sequences per forward pass; memory only, not the method
CHUNK_GPU = 4096
MAX_REDRAWS = 50    # re-initialisations allowed when the ReLU head starts dead

log = logging.getLogger("lstm_start")


def folds(n: int, k: int = KFOLD):
    """Identical to 09_start_models.folds -- the same seed and assignment."""
    rng = np.random.default_rng(42)
    f = rng.permutation(n) % min(k, n)
    for j in range(min(k, n)):
        te = f == j
        if te.any() and not te.all():
            yield ~te, te


def variant_name(batch_size: int) -> str:
    return f"mb{batch_size}"


# ------------------------------------------------------------------ units
def build_units(species: list[int] | None, min_n: int = MIN_N,
                stage: str = "start") -> list[dict]:
    """One unit per (species, fold), carrying only small arrays."""
    if stage == "end":
        return build_end_units(species, min_n)
    d = pd.read_parquet(SEASONAL, columns=["species_id", "cell", "year", "mfd",
                                           "start_doy"])
    idx = pd.read_parquet(SEQ_INDEX)
    lookup = {(c, int(y)): int(r) for c, y, r in idx.itertuples(index=False)}
    units = []
    for sid, g in d.groupby("species_id"):        # same grouping and order as 09
        if species and sid not in species:
            continue
        y = g["start_doy"].to_numpy(float)
        if len(y) < min_n or np.std(y) < 1e-9:
            continue
        rows = np.array([lookup.get((c, int(yr)), -1)
                         for c, yr in zip(g["cell"], g["year"])], dtype=np.int64)
        T = 90 + int(g["mfd"].iloc[0])
        for j, (tr, te) in enumerate(folds(len(y))):
            tr = tr & (rows >= 0)
            units.append({"sid": int(sid), "fold": j, "T": T, "n": len(y),
                          "tr_rows": rows[tr], "tr_y": y[tr],
                          "te_pos": np.nonzero(te)[0], "te_rows": rows[te],
                          "work": int(tr.sum()) * T,
                          "seq": str(SEQ), "y0": 1.0, "yscale": 364.0})
    return units


def build_end_units(species, min_n: int) -> list[dict]:
    """End stage: duration from the 90 days after the observed start."""
    d = pd.read_parquet(END_PAIRS, columns=["species_id", "cell", "year",
                                            "start_doy", "duration"])
    idx = pd.read_parquet(SEQ_END_INDEX)
    lookup = {(c, int(y), int(sd)): int(r)
              for c, y, sd, r in idx.itertuples(index=False)}
    units = []
    for sid, g in d.groupby("species_id"):        # same grouping and order as 10
        if species and sid not in species:
            continue
        y = g["duration"].to_numpy(float)
        if len(y) < min_n or np.std(y) < 1e-9:
            continue
        sd = np.rint(g["start_doy"].to_numpy(float)).astype(int)
        rows = np.array([lookup.get((c, int(yr), int(s)), -1)
                         for c, yr, s in zip(g["cell"], g["year"], sd)], dtype=np.int64)
        for j, (tr, te) in enumerate(folds(len(y))):
            tr = tr & (rows >= 0)
            units.append({"sid": int(sid), "fold": j, "T": END_DAYS, "n": len(y),
                          "tr_rows": rows[tr], "tr_y": y[tr],
                          "te_pos": np.nonzero(te)[0], "te_rows": rows[te],
                          "work": int(tr.sum()) * END_DAYS,
                          "seq": str(SEQ_END), "y0": 0.0, "yscale": float(END_DAYS)})
    return units


def assign_shards(units: list[dict], n_shards: int) -> list[int]:
    """Greedy longest-first balancing; deterministic, so every shard agrees."""
    load = [0] * n_shards
    shard = [0] * len(units)
    for i in sorted(range(len(units)), key=lambda i: -units[i]["work"]):
        s = int(np.argmin(load))
        shard[i] = s
        load[s] += units[i]["work"]
    return shard


# ------------------------------------------------------------------ claims
def _owner() -> str:
    return f"{os.environ.get('SLURM_JOB_ID', '-')}:{socket.gethostname()}:{os.getpid()}"


def _claim(path: Path) -> bool:
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
    except FileExistsError:
        return False
    with os.fdopen(fd, "w") as fh:
        fh.write(_owner())
    return True


def clear_stale_claims(out_dir: Path) -> int:
    """Remove claims whose owner is gone: its SLURM job is no longer running, or it
    was a local process on this host that has exited."""
    try:
        running = set(subprocess.run(["squeue", "-h", "-u", os.environ.get("USER", ""),
                                      "-o", "%A"], capture_output=True, text=True,
                                     check=True).stdout.split())
    except Exception:                          # noqa: BLE001
        return 0                               # cannot tell; clear nothing
    host = socket.gethostname()
    n = 0
    for c in out_dir.glob("*.claim"):
        try:
            job, h, pid = c.read_text().strip().split(":")
        except (OSError, ValueError):
            continue
        # A claim from a process started outside SLURM carries job "-": judge it
        # by its process alone. Otherwise the job must still be running.
        alive = job in running or job == "-"
        if alive and h == host:
            try:
                os.kill(int(pid), 0)
            except (ProcessLookupError, ValueError):
                alive = False
            except PermissionError:
                pass
        if not alive:
            c.unlink(missing_ok=True)
            n += 1
    return n


# ------------------------------------------------------------------ training
def _train_unit(u: dict, batch_size: int, out_dir: str, device: str = "cpu"
                ) -> tuple[str, float, int]:
    out = Path(out_dir) / f"{u['sid']}_f{u['fold']}.npz"
    claim = out.with_suffix(".claim")
    if out.exists() or not _claim(claim):
        return out.name, -1.0, 0                 # done or taken by another process
    try:
        return _train_claimed(u, batch_size, out, device)
    finally:
        claim.unlink(missing_ok=True)


def _train_claimed(u: dict, batch_size: int, out: Path, device: str
                   ) -> tuple[str, float, int]:
    import torch
    from torch import nn
    torch.set_num_threads(1)
    torch.manual_seed(SEED + u["fold"])
    rng = np.random.default_rng(SEED + u["fold"])
    dev = torch.device(device)
    chunk = CHUNK_GPU if dev.type == "cuda" else CHUNK

    class LSTMModel(nn.Module):
        def __init__(self, input_size, hidden_size=HIDDEN, num_layers=LAYERS):
            super().__init__()
            self.lstm = nn.LSTM(input_size, hidden_size, num_layers, batch_first=True)
            self.fc = nn.Linear(hidden_size, 1)
            self.relu = nn.ReLU()

        def forward(self, x):
            out, _ = self.lstm(x)
            return self.relu(self.fc(out[:, -1, :])).squeeze(-1)

    t0 = time.time()
    seq = np.load(u["seq"], mmap_mode="r")
    T = u["T"]

    # Training sequences must be complete over the window actually used.
    uniq, inv = np.unique(u["tr_rows"], return_inverse=True)
    ok_u = np.ones(len(uniq), bool)
    lo = np.full(N_FEATURES, np.inf)
    hi = np.full(N_FEATURES, -np.inf)
    for a in range(0, len(uniq), 4096):
        x = seq[uniq[a:a + 4096], :T]
        good = np.isfinite(x).all(axis=(1, 2))
        ok_u[a:a + 4096] = good
        if good.any():
            lo = np.minimum(lo, x[good].min(axis=(0, 1)))
            hi = np.maximum(hi, x[good].max(axis=(0, 1)))
    keep = ok_u[inv]
    uniq_map = -np.ones(len(uniq), np.int64)
    uniq_map[ok_u] = np.arange(ok_u.sum())
    uniq, inv, y = uniq[ok_u], uniq_map[inv[keep]], u["tr_y"][keep]
    span = np.where(hi > lo, hi - lo, 1.0)
    const = ~(hi > lo)

    def load(rows):
        x = (np.asarray(seq[rows, :T], dtype=np.float32) - lo) / span
        x[..., const] = 0.0
        return torch.from_numpy(np.clip(x, 0.0, 1.0).astype(np.float32))

    # On a GPU the whole training set is scaled once and kept on the device; on a
    # CPU it is streamed from the memory map chunk by chunk.
    if dev.type == "cuda" and len(uniq):
        Xd = torch.cat([load(uniq[a:a + 8192]) for a in range(0, len(uniq), 8192)]).to(dev)

        def get(idx):
            return Xd[torch.as_tensor(idx, device=dev)]
    else:
        def get(idx):
            return load(uniq[idx])

    ys = torch.from_numpy(((y - u["y0"]) / u["yscale"]).astype(np.float32)).to(dev)
    N = len(y)

    # The head ends in a ReLU on a single output. For roughly half of all
    # random initialisations that output is negative for EVERY input, the ReLU
    # passes zero gradient, and the model is frozen at DOY 1 for good. Redraw the
    # initialisation until it is alive on the training sequences (training data
    # only; the held-out fold is never looked at). The count is recorded.
    probe = get(np.arange(min(len(uniq), 2048))) if len(uniq) else None
    redraws = 0
    while True:
        torch.manual_seed(SEED + u["fold"] + 1000 * redraws)
        model = LSTMModel(N_FEATURES).to(dev)
        if probe is None or redraws >= MAX_REDRAWS:
            break
        with torch.no_grad():
            if (model(probe) > 0).any():
                break
        redraws += 1
    opt = torch.optim.Adam(model.parameters(), lr=LR)

    if N >= 5:
        model.train()
        for _ in range(EPOCHS):
            perm = rng.permutation(N)
            for a in range(0, N, batch_size):
                b = perm[a:a + batch_size]
                opt.zero_grad()
                p = model(get(inv[b]))
                loss = (p - ys[torch.from_numpy(b).to(dev)]).abs().mean()
                loss.backward()
                opt.step()

    # Held-out predictions; rows without a complete sequence stay NaN.
    pred = np.full(len(u["te_pos"]), np.nan)
    te_rows = u["te_rows"]
    if N >= 5:
        model.eval()
        valid = np.nonzero(te_rows >= 0)[0]
        with torch.no_grad():
            for a in range(0, len(valid), chunk):
                v = valid[a:a + chunk]
                x = np.asarray(seq[te_rows[v], :T])
                fin = np.isfinite(x).all(axis=(1, 2))
                if fin.any():
                    p = model(load(te_rows[v][fin]).to(dev)).cpu().numpy()
                    pred[v[fin]] = p * u["yscale"] + u["y0"]

    tmp = out.with_suffix(".tmp.npz")
    np.savez(tmp, te_pos=u["te_pos"], pred=pred, n_train=N, redraws=redraws)
    os.replace(tmp, out)
    return out.name, time.time() - t0, N


def collect(variant: str, root: Path = OUT_ROOT) -> int:
    pdir = root / variant / "preds"
    files = sorted(pdir.glob("*_f*.npz"))
    if not files:
        log.error("no prediction files in %s", pdir)
        return 1
    parts = []
    for f in files:
        sid, fold = f.stem.split("_f")
        z = np.load(f)
        parts.append(pd.DataFrame({"species_id": int(sid), "fold": int(fold),
                                   "pos": z["te_pos"], "pred": z["pred"],
                                   "redraws": int(z["redraws"])}))
    p = pd.concat(parts, ignore_index=True)
    # A species with fewer than KFOLD rows has one fold per row.
    nf = p.groupby("species_id").fold.nunique()
    n_rows = p.groupby("species_id").pos.nunique()
    done = nf[nf == np.minimum(KFOLD, n_rows)].index
    p = p[p.species_id.isin(done)]
    out = root / f"{variant}_preds.parquet"
    p.to_parquet(out, index=False)
    log.info("wrote %s: %d species complete (%d incomplete skipped), %s predictions",
             out.name, len(done), len(nf) - len(done), f"{len(p):,}")
    return 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--species", type=int, nargs="+")
    ap.add_argument("--workers", type=int, default=30)
    ap.add_argument("--batch-size", type=int, default=BATCH_SIZE,
                    help="observations per optimiser step")
    ap.add_argument("--shard", type=int, default=0)
    ap.add_argument("--n-shards", type=int, default=1)
    ap.add_argument("--collect", action="store_true")
    ap.add_argument("--min-n", type=int, default=MIN_N)
    ap.add_argument("--stage", choices=("start", "end"), default="start")
    ap.add_argument("--device", default="cpu", help="cpu or cuda")
    ap.add_argument("--order", choices=("asc", "desc"), default="desc",
                    help="take the smallest (asc) or largest (desc) units first")
    ap.add_argument("--max-work", type=float, default=None,
                    help="skip units above this size (seq-steps per epoch), "
                         "leaving them to GPU jobs")
    args = ap.parse_args()
    logging.basicConfig(level=logging.INFO,
                        format="%(asctime)s %(levelname)s %(message)s",
                        datefmt="%H:%M:%S")
    variant = variant_name(args.batch_size)
    root = OUT_ROOT_END if args.stage == "end" else OUT_ROOT
    if args.collect:
        return collect(variant, root)

    out_dir = root / variant / "preds"
    out_dir.mkdir(parents=True, exist_ok=True)
    units = build_units(set(args.species) if args.species else None, args.min_n,
                        args.stage)
    shard = assign_shards(units, args.n_shards)
    todo = [u for u, s in zip(units, shard) if s == args.shard
            and not (out_dir / f"{u['sid']}_f{u['fold']}.npz").exists()]
    if args.max_work:
        todo = [u for u in todo if u["work"] <= args.max_work]
    todo.sort(key=lambda u: u["work"], reverse=args.order == "desc")
    total = sum(u["work"] for u in todo)
    log.info("cleared %d stale claims", clear_stale_claims(out_dir))
    log.info("variant %s on %s, shard %d/%d, order %s: %d of %d units eligible, "
             "%.2e seq-steps/epoch", variant, args.device, args.shard, args.n_shards,
             args.order, len(todo), len(units), total)

    done_work, t0 = 0, time.time()
    ctx = None
    if args.device.startswith("cuda"):
        import multiprocessing as mp
        ctx = mp.get_context("spawn")            # CUDA cannot be forked into
    with ProcessPoolExecutor(max_workers=args.workers, mp_context=ctx) as pool:
        futs = {pool.submit(_train_unit, u, args.batch_size, str(out_dir),
                            args.device): u for u in todo}
        for i, fut in enumerate(as_completed(futs), 1):
            u = futs[fut]
            name, secs, n = fut.result()
            done_work += u["work"]
            if secs < 0:
                continue                         # finished or claimed elsewhere
            log.info("  [%d/%d] %s  n_train=%d T=%d  %.0fs  (%.0f%% of work, %.1f h elapsed)",
                     i, len(todo), name, n, u["T"], secs,
                     100 * done_work / max(total, 1), (time.time() - t0) / 3600)
    log.info("shard %d finished", args.shard)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
