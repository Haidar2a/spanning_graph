import csv, io, os, sys, tarfile, time
from collections import deque
from multiprocessing import Pool

import numpy as np
import pandas as pd
import soundfile as sf
import torch
import torch.nn.functional as F
import torchaudio.functional as AF

sys.path.insert(0, os.environ["ECAPA_DIR"])
import ecapa_v2 as E

csv.field_size_limit(10**9)
CV = os.environ["CV_DIR"]
TAR = os.environ["CV_TAR"]
MODEL = os.path.join(os.environ["ECAPA_DIR"], "ecapa_v2b_best.pt")
SR, MAXS, N_PER, SEED = 16000, 4, 200, 2026
CROP = float(os.environ.get("CROP_S", "0"))
TAG = f"_crop{CROP:g}s" if CROP > 0 else ""

def decode(b):
    torch.set_num_threads(1)
    try:
        x, sr = sf.read(io.BytesIO(b), dtype="float32", always_2d=True)
        x = AF.resample(torch.from_numpy(x.mean(1)), sr, SR).numpy()
        if CROP <= 0: x = x[: MAXS * SR]
        return (np.clip(x, -1, 1) * 32767).astype(np.int16)
    except Exception:
        return np.zeros(0, np.int16)

def write_splits(df, name, k, seed=SEED):
    os.makedirs("data/splits/train", exist_ok=True); os.makedirs("data/splits/test", exist_ok=True)
    X = df.filter(regex=r"^e\d+$").to_numpy(); y = df["label"].to_numpy()
    X = -1 + 2 * (X - X.min(0)) / (X.max(0) - X.min(0))
    def write(path, idx):
        with open(path, "w") as fh:
            for i in idx:
                fh.write(f"{y[i]} " + " ".join(f"{j}:{v:.8g}" for j, v in enumerate(X[i], 1) if v != 0) + "\n")
    rng = np.random.default_rng(seed)
    for s in range(20):
        ntr = np.full(k, 300 // k); ntr[rng.choice(k, 300 % k, replace=False)] += 1
        nte = np.full(k, 500 // k); nte[rng.choice(k, 500 % k, replace=False)] += 1
        tr, te = [], []
        for c in range(1, k + 1):
            idx = rng.permutation(np.where(y == c)[0])
            tr += list(idx[: ntr[c - 1]]); te += list(idx[ntr[c - 1]: ntr[c - 1] + nte[c - 1]])
        write(f"data/splits/train/{name}.scale-{s}", rng.permutation(tr)); write(f"data/splits/test/{name}.scale.t-{s}", rng.permutation(te))
    print(name, X.shape, "train/class", np.bincount(y[tr])[1:], "test/class", np.bincount(y[te])[1:], flush=True)

if __name__ == "__main__":
    test_spk = sorted(set(r["speaker"] for r in csv.DictReader(open(os.environ["TEST_SPEAKERS"]))))
    val = pd.read_csv(f"{CV}/validated.tsv", sep="\t", quoting=3, usecols=["client_id", "path"], dtype=str)
    val = val[val.client_id.isin(test_spk)]
    counts = val.client_id.value_counts()
    elig = sorted(counts[counts >= N_PER].index)
    rng = np.random.default_rng(SEED)
    spk10 = list(rng.choice(elig, 10, replace=False))
    pick = pd.concat([val[val.client_id == s].sample(N_PER, random_state=SEED + i) for i, s in enumerate(spk10)])
    print(f"{len(elig)} eligible speakers; picked 10, {len(pick)} clips", flush=True)

    want = {p: i for i, p in enumerate(pick.path)}
    wav = [np.zeros(0, np.int16)] * len(want); pend = deque(); seen = 0; t0 = time.time()
    def flush(n):
        while len(pend) > n:
            i, res = pend.popleft(); wav[i] = res.get()
    with Pool(os.cpu_count() - 1) as pool, tarfile.open(TAR, "r|gz") as tf:
        for m in tf:
            base = os.path.basename(m.name)
            if base in want and m.isfile():
                pend.append((want[base], pool.apply_async(decode, (tf.extractfile(m).read(),)))); flush(600); seen += 1
                if seen % 500 == 0: print(seen, "of", len(want), "%.0fs" % (time.time() - t0), flush=True)
                if seen == len(want): break
        flush(0)
    if CROP > 0:
        L = int(CROP * SR); crng = np.random.default_rng(SEED + 7)
        wav = [w[(st := crng.integers(0, max(1, len(w) - L + 1))): st + L] if len(w) >= L else np.zeros(0, np.int16) for w in wav]
    ok = np.array([len(w) >= (int(CROP * SR) if CROP > 0 else SR) for w in wav])
    print("decoded %.0fs" % (time.time() - t0), "usable", int(ok.sum()), "of", len(want), flush=True)

    m = E.ECAPA().to(E.dev); m.load_state_dict(torch.load(MODEL, map_location=E.dev)); m.eval()
    lens = np.array([len(w) for w in wav]); order = np.argsort(lens); order = order[ok[order]]
    emb = np.zeros((len(wav), 192), np.float32)
    with torch.no_grad():
        for i in range(0, len(order), 64):
            b = order[i: i + 64]; n = int(lens[b].min())
            x = torch.from_numpy(np.stack([wav[j][:n] for j in b]).astype(np.float32) / 32768).to(E.dev)
            emb[b] = F.normalize(m(x)).cpu().numpy()

    lab = {s: c + 1 for c, s in enumerate(spk10)}
    df = pd.DataFrame(emb, columns=[f"e{j}" for j in range(1, 193)])
    df.insert(0, "file", list(pick.path)); df.insert(0, "label", [lab[s] for s in pick.client_id])
    df.insert(0, "speaker", list(pick.client_id)); df = df[ok].reset_index(drop=True)
    os.makedirs("data/catalan_embeddings", exist_ok=True)
    df.to_csv(f"data/catalan_embeddings/catalan_10speakers{TAG}.csv", index=False, float_format="%.7g")
    if CROP > 0:
        write_splits(df, "catalan", 10)
    print("done %.0fs" % (time.time() - t0), flush=True)
