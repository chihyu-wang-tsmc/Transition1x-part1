#!/usr/bin/env python3
"""把五個 repo 的資料還原成 Transition1x.h5，並核對 figshare 公布的 MD5。

需要 Python 3.8 以上和 numpy。先把 part1 到 part5 五個 repo 放在同一個資料夾底下，再執行：
    python restore.py                          # 還原到這個資料夾
    python restore.py --out 資料夾              # 還原到別的資料夾
    python restore.py --data 路徑1 路徑2 ...    # 其他 repo 放在別處時，指定它們的位置

座標是照作者的 NEB 最佳化步驟重算出來的，再加上修正量，所以分塊很小，但還原要花幾分鐘。
計算只用逐元素的加減乘除和開根號，在不同電腦上結果相同；最後的 MD5 會再確認一次。
"""
import argparse
import csv
import glob
import hashlib
import lzma
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np

NAME = "Transition1x.h5"
SIZE = 6623929000
MD5 = "faab0413cf6b042b6d50e6272dea9a8c"  # https://doi.org/10.6084/m9.figshare.19614657.v4
HARTREE, BOHR = 27.211386024367243, 0.5291772105638411  # ASE 的單位換算值
SPRING = 0.1  # ASE NEB 的彈簧常數
ALPHA = 70.0  # ASE BFGS 的初始曲率
HERE = os.path.dirname(os.path.abspath(__file__))


# ---- 重算座標。陣列最後一軸是不同反應，彼此獨立，所以分批方式不影響結果 ----

def dot(a, b):
    """沿第 0 軸的內積，用固定順序兩兩相加。"""
    c = a * b
    n = len(c)
    while n > 1:
        h = n // 2
        c[:h] += c[h:2 * h]
        if n % 2:
            c[0] += c[n - 1]
        n = h
    return c[0]


def neb_force(x, f, e, xa, xb):
    """爬升影像 NEB 的受力（ASE 的 aseneb 方法）。x、f 是 (3N, 8, R)，e 是 (8, R)，xa、xb 是兩端。"""
    t = np.empty((x.shape[0], 9, x.shape[2]))
    t[:, 0] = x[:, 0] - xa
    t[:, 1:8] = x[:, 1:] - x[:, :-1]
    t[:, 8] = xb - x[:, 7]
    s1, s2 = t[:, :8], t[:, 1:]
    i = np.arange(8)[:, None]
    top = np.argmax(e, axis=0)
    tan = np.where(i < top, s2, np.where(i > top, s1, s1 + s2))
    mag = dot(tan, tan)
    along = dot(f, tan)
    spring = dot(s1 * SPRING - s2 * SPRING, tan)
    unit = tan / np.where(mag == 0, 1.0, mag)
    return np.where(i == top, f - 2 * along * unit, f - along * unit - spring * unit)


def bfgs_step(g, s, y, rho, cap):
    """BFGS 的下一步。g 是 (D, R)，s、y 是歷次的位移和受力差，cap 是每個原子的步長上限。"""
    q = g.copy()
    a = [None] * len(s)
    for k in range(len(s) - 1, -1, -1):
        a[k] = rho[k] * dot(s[k], q)
        q -= a[k] * y[k]
    q /= ALPHA
    for k in range(len(s)):
        q += (a[k] - rho[k] * dot(y[k], q)) * s[k]
    v = q.reshape(-1, 3, 8, q.shape[1])
    longest = np.sqrt((v[:, 0] * v[:, 0] + v[:, 1] * v[:, 1] + v[:, 2] * v[:, 2]).max(axis=(0, 1)))
    return q * np.where(longest >= cap, cap / np.where(longest == 0, 1.0, longest), 1.0)


def replay(x, xa, xb, f, e, steps, cap, h, fix, encode=False):
    """逐步重算座標 x，形狀 (T, 3N, 8, R)，x[0] 是已知的第一條路徑。

    f、e 是受力和能量，steps 是各反應的步數（由多到少）。cap 不是 None 時用 BFGS，否則用 h 記錄的步長。
    還原時加上修正量 fix；encode=True 時 x 是正確座標，改成把修正量寫進 fix。
    """
    t_max, d3, _, nr = x.shape
    s = y = rho = prev = None
    if cap is not None:
        s, y, rho = np.zeros((t_max, d3 * 8, nr)), np.zeros((t_max, d3 * 8, nr)), np.zeros((t_max, nr))
    for t in range(t_max - 1):
        r = int((steps > t + 1).sum())
        if not r:
            break
        now = x[t][..., :r]
        g = neb_force(now, f[t][..., :r], e[t][:, :r], xa[:, :r], xb[:, :r])
        if cap is None:
            new = now + h[t, :r] * g
        else:
            g = g.reshape(-1, r)
            if t:
                ds = (now - x[t - 1][..., :r]).reshape(-1, r)
                dy = prev[:, :r] - g
                ys = dot(dy, ds)
                ok = (np.abs(ds).max(axis=0) >= 1e-7) & (ys != 0)
                s[t - 1][:, :r], y[t - 1][:, :r] = ds, dy
                rho[t - 1, :r] = np.where(ok, 1.0 / np.where(ok, ys, 1.0), 0.0)
            step = bfgs_step(g, [a[:, :r] for a in s[:t]], [a[:, :r] for a in y[:t]], rho[:, :r], cap[:r])
            prev = g
            new = now + step.reshape(now.shape)
        new = np.ascontiguousarray(np.where(np.isfinite(new), new, now)).view("<i8")
        if encode:
            fix[t + 1][..., :r] = np.ascontiguousarray(x[t + 1][..., :r]).view("<i8") - new
        else:
            x[t + 1][..., :r] = (new + fix[t + 1][..., :r]).view("<f8")


# ---- 解開分塊 ----

def unplane(buf, pos, n):
    """讀出 n 個 64 位元整數：高位元組在前、逐層存放，並還原 zigzag 編碼。"""
    planes = np.frombuffer(buf, "u1", n * 8, pos).reshape(8, n)
    z = np.zeros(n, "<u8")
    for p in planes:
        z = (z << np.uint64(8)) | p
    return (z >> np.uint64(1)) ^ (np.uint64(0) - (z & np.uint64(1))), pos + n * 8


def undelta(d):
    """差分還原。前 10 列是初始路徑，之後每 8 列是一次迭代，和上一次迭代的同一個影像相減。"""
    first = np.cumsum(d[:10], axis=0, dtype="<u8")
    rest = np.concatenate([first[None, 1:9], d[10:].reshape((-1, 8) + d.shape[1:])])
    return np.concatenate([first, np.cumsum(rest, axis=0, dtype="<u8")[1:].reshape(d[10:].shape)])


def batches(rows):
    """把原子數和最佳化器相同、步數相近的反應排成一批。rows 是 (結構數, 原子數, 步長上限)。"""
    order = sorted(range(len(rows)), key=lambda i: (rows[i][1], rows[i][2] > 0, -rows[i][0]))
    batch = []
    for i in order:
        if batch:
            a, b = rows[batch[0]], rows[i]
            if (a[1], a[2] > 0) != (b[1], b[2] > 0) or a[0] > 1.5 * b[0] or len(batch) * a[0] * a[1] > 400000:
                yield batch
                batch = []
        batch.append(i)
    if batch:
        yield batch


def stack(arrays, t_max):
    """把各反應的 (T, 8, ...) 陣列補零後，疊成 (T, ..., 8, R)。"""
    out = np.zeros((t_max,) + arrays[0].shape[2:] + (8, len(arrays)), arrays[0].dtype)
    for j, a in enumerate(arrays):
        out[:len(a), ..., j] = a if a.ndim == 2 else a.transpose(0, 2, 1)
    return out


def decode(buf, rows):
    """解出一個分塊裡每個反應的 (座標, 受力, 能量)。rows 是 (結構數, 原子數, 步長上限)。"""
    n3, n1 = sum(r * n * 3 for r, n, _ in rows), sum(r for r, _, _ in rows)
    nh = sum((r - 2) // 8 for r, _, c in rows if not c)
    pos, at = unplane(buf, 0, n3)
    frc, at = unplane(buf, at, n3)
    ene, at = unplane(buf, at, n1)
    if at + nh * 8 != len(buf):
        raise ValueError("分塊長度不符")
    hs = np.frombuffer(buf, "<f8", nh, at)
    data = []
    i = j = k = 0
    for r, n, c in rows:
        m, t = r * n * 3, (r - 2) // 8
        p = pos[i:i + m].reshape(r, n * 3)
        f = -(undelta(frc[i:i + m].reshape(r, n * 3)).view("<i8") / 1e12) * HARTREE / BOHR
        e = undelta(ene[j:j + r]).view("<i8") / 1e12 * HARTREE
        data.append([p, f, e, None if c else hs[k:k + t]])
        i, j, k = i + m, j + r, k + (0 if c else t)
    for batch in batches(rows):
        n = rows[batch[0]][1]
        steps = np.array([(rows[b][0] - 2) // 8 for b in batch])
        t_max, first = int(steps.max()), [np.cumsum(data[b][0][:10], axis=0, dtype="<u8").view("<f8") for b in batch]
        inner = [[data[b][q][1:9][None] if q else first[c][1:9][None] for q in range(3)] for c, b in enumerate(batch)]
        f = stack([np.concatenate([inner[c][1], data[b][1][10:].reshape(-1, 8, n * 3)])
                   for c, b in enumerate(batch)], t_max)
        e = stack([np.concatenate([inner[c][2], data[b][2][10:].reshape(-1, 8)]) for c, b in enumerate(batch)], t_max)
        fix = stack([np.concatenate([np.zeros((1, 8, n * 3), "<i8"), data[b][0][10:].view("<i8").reshape(-1, 8, n * 3)])
                     for b in batch], t_max)
        x = np.zeros(f.shape)
        x[0] = stack([a[0] for a in inner], 1)[0]
        xa, xb = (np.stack([a[q] for a in first], axis=-1) for q in (0, 9))
        cap = h = None
        if rows[batch[0]][2]:
            cap = np.array([rows[b][2] for b in batch])
        else:
            h = np.zeros((t_max, len(batch)))
            for c, b in enumerate(batch):
                h[:steps[c], c] = data[b][3]
        replay(x, xa, xb, f, e, steps, cap, h, fix)
        for c, b in enumerate(batch):
            rest = x[1:steps[c], ..., c].transpose(0, 2, 1).reshape(-1, n * 3)
            data[b][0] = np.concatenate([first[c], rest])
    return [d[:3] for d in data]


# ---- 寫回 HDF5 ----

def restore_block(job):
    path, out, rows = job
    try:
        with lzma.open(path) as src:
            buf = src.read()
    except (lzma.LZMAError, EOFError):
        raise ValueError("檔案損壞或沒有下載完整：" + path) from None
    arrays = decode(buf, [(int(r["rows"]), int(r["natoms"]), float(r["maxstep"])) for r in rows])
    with open(out, "r+b") as dst:
        for r, a in zip(rows, arrays):
            for key, v in zip(("off_positions", "off_forces", "off_energy"), a):
                dst.seek(int(r[key]))
                dst.write(np.ascontiguousarray(v).astype("<f8").tobytes())


def main():
    ap = argparse.ArgumentParser(description="還原 " + NAME)
    ap.add_argument("--out", default=HERE, help="輸出資料夾")
    ap.add_argument("--data", nargs="*", default=[], help="其他 repo 的位置")
    ap.add_argument("--jobs", type=int, default=min(4, os.cpu_count() or 1), help="同時處理的行程數")
    args = ap.parse_args()

    with open(os.path.join(HERE, "layout.tsv"), encoding="utf-8", newline="") as f:
        blocks = {}
        for r in csv.DictReader(f, delimiter="\t"):
            blocks.setdefault(r["block"], []).append(r)

    found = {}
    for root in [HERE] + args.data + sorted(glob.glob(os.path.join(os.path.dirname(HERE), "*"))):
        for p in glob.glob(os.path.join(glob.escape(root), "blocks", "t1x_*.xz")):
            found.setdefault(os.path.basename(p), p)
    missing = sorted(b for b in blocks if b not in found)
    if missing:
        sys.exit("缺少 %d 個分塊（%s … %s）。請確認五個 repo 都下載了，放在同一個資料夾底下，"
                 "或用 --data 指定位置。" % (len(missing), missing[0], missing[-1]))

    os.makedirs(args.out, exist_ok=True)
    out = os.path.join(args.out, NAME)
    tmp = out + ".tmp"
    # 先寫入 HDF5 的結構和小型資料，再把各分塊填進原本的位置
    spans = sorted((int(r[k]), int(r["rows"]) * 8 * (int(r["natoms"]) * 3 if k != "off_energy" else 1))
                   for rs in blocks.values() for r in rs for k in ("off_positions", "off_forces", "off_energy"))
    with lzma.open(os.path.join(HERE, "skeleton.xz")) as src, open(tmp, "wb") as dst:
        at = 0
        for off, size in spans + [(SIZE, 0)]:
            dst.seek(at)
            dst.write(src.read(off - at))
            at = off + size
        dst.truncate(SIZE)

    pool = ProcessPoolExecutor(args.jobs)
    tasks = [pool.submit(restore_block, (found[b], tmp, blocks[b])) for b in sorted(blocks)]
    try:
        for i, task in enumerate(as_completed(tasks), 1):
            task.result()
            print("\r還原 %d／%d" % (i, len(tasks)), end="", flush=True)
    except ValueError as err:
        for task in tasks:
            task.cancel()
        pool.shutdown()
        os.remove(tmp)
        sys.exit("\n還原失敗。" + str(err))
    pool.shutdown()

    print("\n核對 MD5……", flush=True)
    digest = hashlib.md5()
    with open(tmp, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 22), b""):
            digest.update(chunk)
    if digest.hexdigest() != MD5:
        os.remove(tmp)
        sys.exit("還原失敗：MD5 不符。請用各 repo 的 SHA256SUMS 檢查檔案是否下載完整。")
    os.replace(tmp, out)
    print("完成，MD5 相符：", out)


if __name__ == "__main__":
    main()
