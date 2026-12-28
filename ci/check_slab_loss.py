#!/usr/bin/env python3
"""発熱量密度 P_loss の絶対値の検証 (FDTD 平面波入射。CI の回帰チェック用)。

無限に広い損失板 (厚さ d = 12.5 mm) に平面波 (3 GHz) を垂直に当て、P_loss の体積積分を
入射電力 A / (2 eta0) (振幅 1 V/m、A = 入力の x-y 面積) で割った吸収率を解析解
1 - |R|^2 - |T|^2 と比べる。入力は data/sample/slab_rt.ofd の材料だけを変える。

  eps  : epsr = 1, sigma_e = 0.05 S/m
  mu   : mur = 1, sigma_m = 0.05 eta0^2   (双対なので吸収率は同じ)
  disp : 分散材料 (type = 2) einf = 1, ae = sigma_e / eps0  (eps と同じ材料の別の書き方)

電気の損失は、板の表面に載る E の辺にも板の材料が入る (sol/setupId.c) ので、FDTD の板は
1 セル (1.25 mm) 厚い。mu は面の中心の H なので d のまま。

平面波は散乱界で解くので、入射界を足さないと eps は 0.002 になる。FDTD の H は eta0 倍した
値なので、eta0^2 で割らないと mu は 2.7e4 になる。

使い方: check_slab_loss.py <orcwa(絶対パス)> <作業ディレクトリ>
"""

import cmath
import math
import os
import re
import subprocess
import sys

import h5py
import numpy as np

ETA0 = 376.730313
EPS0 = 8.8541878e-12
FREQ = 3e9
SIGMA = 0.05
D = 0.0125
DZ = 0.00125
TOL = 0.01


def absorption(d):
    """損失板の 1 - |R|^2 - |T|^2"""
    w = 2 * math.pi * FREQ
    n = cmath.sqrt(1 - 1j * SIGMA / (w * EPS0))
    r = (1 - n) / (1 + n)
    e = cmath.exp(-1j * w / 2.99792458e8 * n * d)
    den = 1 - r * r * e * e
    return 1 - abs(r * (1 - e * e) / den) ** 2 - abs((1 - r * r) * e / den) ** 2


def absorbed(h5):
    """最後の出力の P_loss を積分して入射電力で割る"""
    with h5py.File(h5, "r") as f:
        g = sorted(k for k in f if k.startswith("data"))[-1]
        p = f[g + "/P_loss"][0, 0, :, 0]
        m = f["metadata"]
        nx, ny, nz = (int(m[k][()]) for k in ("Nx", "Ny", "Nz"))
        ni, nj, nk, n0 = (int(m[k][()]) for k in ("Ni", "Nj", "Nk", "N0"))
        x, y, z = (m[k][()] for k in ("Xn", "Yn", "Zn"))
    # 周期境界なので最後の節点は最初の節点と同じ。セルの数だけ足す
    i, j, k = np.meshgrid(np.arange(nx), np.arange(ny), np.arange(nz), indexing="ij")
    dv = np.diff(x)[:, None, None] * np.diff(y)[None, :, None] * np.diff(z)[None, None, :]
    total = float((p[i * ni + j * nj + k * nk + n0] * dv).sum())
    return total / ((x[-1] - x[0]) * (y[-1] - y[0]) / (2 * ETA0))


def main(argv):
    if len(argv) != 2:
        print(__doc__, file=sys.stderr)
        return 2
    orcwa, work = argv
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "sample", "slab_rt.ofd")
    with open(src, encoding="utf-8") as f:
        text = f.read()
    cases = [
        ("eps", f"1 1 {SIGMA} 1 0", D + DZ),
        ("mu", f"1 1 0 1 {SIGMA * ETA0 ** 2:.8e}", D),
        ("disp", f"2 1 {SIGMA / EPS0:.8e} 0 0", D + DZ),
    ]
    bad = 0
    for name, material, d in cases:
        wd = os.path.join(work, name)
        os.makedirs(wd, exist_ok=True)
        with open(os.path.join(wd, "run.ofd"), "w", encoding="utf-8") as f:
            f.write(re.sub(r"^material = .*$", "material = " + material, text, flags=re.M))
        subprocess.run([orcwa, "-n", "2", "run.ofd"], cwd=wd, check=True, stdout=subprocess.DEVNULL)
        a = absorbed(os.path.join(wd, "time_series_data.h5"))
        ref = absorption(d)
        ok = abs(a - ref) <= TOL * ref
        bad += not ok
        print(f"{name:4s} : absorbed = {a:.5f} (exact {ref:.5f} +-{TOL:.0%}) -> {'OK' if ok else 'NG'}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
