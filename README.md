# Transition1x（第 1／5 份）

過渡態資料集：10,073 個有機反應，沿反應路徑算了約 960 萬個結構的能量和受力。只含氫、碳、氮、氧，每個分子 4 到 23 個原子，其中重原子最多 7 個。計算方法是 ωB97x/6-31G(d)。

內容來自 figshare [10.6084/m9.figshare.19614657.v4](https://doi.org/10.6084/m9.figshare.19614657.v4)，完整收錄，沒有修改。原檔 `Transition1x.h5` 有 6.62 GB，無損壓縮成 1.79 GB，再分成五個 repo，方便有大小限制的環境下載。每個 repo 不到 370 MB，單一檔案不到 25 MB：

| Repo | 內容 | 大小 |
|---|---|---:|
| [Transition1x-part1](https://github.com/chihyu-wang-tsmc/Transition1x-part1) | 說明、還原程式、過渡態小檔、分塊 000～016 | 361 MB |
| [Transition1x-part2](https://github.com/chihyu-wang-tsmc/Transition1x-part2) | 分塊 017～035 | 357 MB |
| [Transition1x-part3](https://github.com/chihyu-wang-tsmc/Transition1x-part3) | 分塊 036～053 | 355 MB |
| [Transition1x-part4](https://github.com/chihyu-wang-tsmc/Transition1x-part4) | 分塊 054～072 | 366 MB |
| [Transition1x-part5](https://github.com/chihyu-wang-tsmc/Transition1x-part5) | 分塊 073～091 | 353 MB |

## 只要反應物、過渡態和產物

只需要這個 repo，不用還原。`endpoints.h5`（14 MB）是從原檔抽出來的，收錄全部 10,073 個反應，數值和原檔相同：

```python
import h5py

with h5py.File("endpoints.h5", "r") as f:
    energy, positions = f["energy"][()], f["positions"][()]
    numbers, natoms = f["atomic_numbers"][()], f["natoms"][()]
    names, split = f["reaction"].asstr()[()], f["split"].asstr()[()]

i = 0                                          # 第幾個反應
n = natoms[i]
barrier = energy[i, 1] - energy[i, 0]          # 過渡態減反應物，eV
print(names[i], split[i], numbers[i, :n], barrier)
print(positions[i, 1, :n])                     # 過渡態座標，Å
```

| 欄位 | 內容 |
|---|---|
| `formula`、`reaction`、`split` | 分子式、反應編號、屬於 `train`、`val` 或 `test` |
| `natoms`、`atomic_numbers` | 原子數、原子序（不足 23 個的補 0） |
| `energy` | （反應, 3），總能量，eV |
| `positions`、`forces` | （反應, 3, 23, 3），座標 Å、受力 eV/Å，多出的原子補 0 |

長度 3 的那一軸依序是反應物、過渡態、產物。

## 還原完整資料

五個 repo 放在同一個資料夾底下，再執行還原程式。需要 Python 3.8 以上、`numpy`，以及約 7 GB 的硬碟空間：

```bash
python Transition1x-part1/restore.py
```

程式會自己到旁邊的資料夾找其他分塊，資料夾改過名字也沒關係。實測 4 個行程約 3 分鐘，每個行程約用 360 MB 記憶體；電腦核心多時可以加 `--jobs 8` 加快。要還原到別的硬碟，加上 `--out 資料夾`。

程式會核對 figshare 公布的 MD5（`faab0413cf6b042b6d50e6272dea9a8c`），不符就不產生檔案。

## 完整資料的格式

還原後的 `Transition1x.h5`，`data/<分子式>/<反應編號>/` 底下：

| 名稱 | 內容 |
|---|---|
| `atomic_numbers` | 原子序 |
| `positions` | 座標（Å），形狀是（結構數, 原子數, 3） |
| `wB97x_6-31G(d).energy` | 總能量（eV） |
| `wB97x_6-31G(d).forces` | 各原子受力（eV/Å） |
| `reactant`、`transition_state`、`product` | 兩端與過渡態，各一個結構，欄位同上，另有 `hash` |

結構的順序是：前 10 個為初始路徑，第 1 個是反應物，第 10 個是產物；之後每 8 個是一次迭代的中間結構。

`train`、`val`、`test` 是作者依分子式做的分割，連到 `data` 裡的同一份資料：

| 分割 | 分子式 | 反應 | 結構 |
|---|---:|---:|---:|
| `train` | 155 | 9,561 | 9,072,666 |
| `val` | 8 | 225 | 269,186 |
| `test` | 8 | 287 | 282,742 |

結構數沒有重複計入 `reactant`、`transition_state`、`product`；反應物和產物就是路徑的第 1 和第 10 個結構。作者的讀取程式會另外輸出反應物和產物，所以筆數會多 20,146。

## 使用前要注意

- **過渡態沒有附虛頻驗證。** 它是最後一次迭代裡能量最高的結構，來自 NEB 路徑，資料裡沒有振動頻率。
- **有 898 個過渡態（8.9%）的最大原子受力超過 0.05 eV/Å**，最大到 6.8 eV/Å。需要精確的過渡態時，先依受力篩選，再重新最佳化。
- **能障有離群值。** 正向能障的中位數是 3.90 eV，有 8 個超過 8 eV，最高 22.2 eV；另有 8 個反應的過渡態能量沒有高於產物。
- **不要直接拿來評比 eSEN 或 UMA。** 它們的訓練資料 OMol25 收錄了 Transition1x 的結構，分數可能偏高。

這些數字都是直接從檔案數出來的。

## 檔案

| 檔案 | 內容 |
|---|---|
| `endpoints.h5` | 反應物、過渡態、產物的小檔 |
| `restore.py` | 還原程式 |
| `blocks/t1x_*.xz` | 路徑上的座標、受力、能量，共 92 個分塊，分在五個 repo |
| `skeleton.xz` | 原檔的其餘部分：HDF5 結構和小型資料 |
| `layout.tsv` | 每個反應在哪個分塊、在原檔的哪個位置；`maxstep` 是最佳化的步長上限（Å），0 表示用的是 ODE 最佳化器 |
| `SHA256SUMS` | 這個 repo 各檔案的 SHA-256，用 `sha256sum -c SHA256SUMS` 核對 |

壓縮方式：

- **能量和受力**換回 ORCA 輸出的 12 位小數，以整數存放，再和上一次迭代相減。
- **座標**不直接存。作者用 ASE 的 NEB 最佳化產生路徑，下一步的座標可以從前幾步的座標、受力和能量算出來，所以只存和實際值的差距，大多是 0。

還原後每個位元都和原檔相同。

## 來源與授權

- **資料：** Schreiner, Mathias. *Transition1x.* figshare, 2022-06-26. https://doi.org/10.6084/m9.figshare.19614657.v4 。授權是 MIT（見 `LICENSE`）。
- **論文：** Schreiner, M.; Bhowmik, A.; Vegge, T.; Busk, J.; Winther, O. *Transition1x – a dataset for building generalizable reactive machine learning potentials.* Scientific Data 9, 779 (2022). https://doi.org/10.1038/s41597-022-01870-w
- **作者的程式碼：** [gitlab.com/matschreiner/Transition1x](https://gitlab.com/matschreiner/Transition1x)，有讀取程式、轉成 ASE 資料庫的範例，以及 10 組資料分割。那個 repo 沒有標示授權，所以沒有收錄。
