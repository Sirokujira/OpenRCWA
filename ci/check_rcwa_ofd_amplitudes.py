#!/usr/bin/env python3
""".ofd の RCWA の回折次数ごとの複素振幅 (rcwa_amplitudes.csv) の回帰チェック。

列: frequency[Hz],lambda[m],pol,m,n, rx,ry,rz,tx,ty,tz (それぞれ _re,_im)
単位振幅の入射に対する電場。位相の基準は反射が最初の界面、透過が最後の界面の
xy 原点。時間規約 exp(-iωt) (伝搬 = exp(+ikz)、損失 = 誘電率の正の虚部)。

  1. 薄膜の解析解 (特性行列法) と複素数で一致: 法線 / コニカル入射、TE / TM、
     無損失 / 損失。位相の符号・基準面・Ez の符号がすべて効く。
  2. 振幅から求めた効率 = rcwa_orders.csv の R, T。
  3. 横ずらし: 格子を (dx, dy) ずらすと次数 (m, n) の振幅は
     exp(-i 2π(m dx/Λx + n dy/Λy)) 倍になる (0 次は不変)。
  4. 書く次数は rcwa_orders.csv と同じ。

    python3 ci/check_rcwa_ofd_amplitudes.py --orcwa bin/orcwa

すべて満たせば exit 0、外れれば内容を表示して exit 1。
"""
import argparse
import cmath
import csv
import math
import os
import subprocess
import sys
import tempfile

P = 0.7e-6
TOL = 1e-6
FREQ = "frequency1 = 3.4e14 4.8e14 2"
COMP = ("rx", "ry", "rz", "tx", "ty", "tz")


def run(orcwa, work, name, rcwa, layers, extra):
    d = os.path.join(work, name)
    os.makedirs(d, exist_ok=True)
    lines = ["OpenRCWA 4 2", f"title = {name}", f"rcwa = {rcwa}"]
    lines += [f"rcwalayer = {l}" for l in layers] + extra + [FREQ, "end"]
    with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as fp:
        fp.write("\n".join(lines) + "\n")
    r = subprocess.run([orcwa, "-n", "2", "in.ofd"], cwd=d, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, encoding="utf-8", errors="replace")
    if r.returncode != 0:
        print(r.stdout[-2000:])
        raise RuntimeError(f"{name}: orcwa exited {r.returncode}")

    def key(row):
        return (row["frequency[Hz]"], row["pol"], int(row["m"]), int(row["n"]))
    with open(os.path.join(d, "rcwa_amplitudes.csv"), encoding="utf-8") as fp:
        amp = {key(q): {c: complex(float(q[c + "_re"]), float(q[c + "_im"])) for c in COMP}
               for q in csv.DictReader(fp)}
    with open(os.path.join(d, "rcwa_orders.csv"), encoding="utf-8") as fp:
        eff = {key(q): (float(q["R"]), float(q["T"])) for q in csv.DictReader(fp)}
    return amp, eff


def film(lam, pol, th, ph, e0, e1, e2, d):
    """空気側 e0 / 膜 e1 (厚さ d) / 基板 e2。界面の横電場で書いた特性行列法"""
    s = math.sqrt(e0) * math.sin(th)
    q = [cmath.sqrt(e - s * s) for e in (e0, e1, e2)]          # kz / k0
    y = [(qi if pol == "TE" else e / qi) for qi, e in zip(q, (e0, e1, e2))]
    dl = 2 * math.pi / lam * q[1] * d
    b = cmath.cos(dl) - 1j * cmath.sin(dl) * y[2] / y[1]
    c = -1j * y[1] * cmath.sin(dl) + y[2] * cmath.cos(dl)
    r = (y[0] * b - c) / (y[0] * b + c)
    t = 2 * y[0] / (y[0] * b + c)
    if pol == "TE":
        ex, ey = (0.0, 1.0) if th == 0 else (-math.sin(ph), math.cos(ph))
    else:
        ex, ey = (1.0, 0.0) if th == 0 else (math.cos(th) * math.cos(ph),
                                             math.cos(th) * math.sin(ph))
    k = s * (math.cos(ph) * ex + math.sin(ph) * ey)
    # ガウス則: 反射波は −z へ進む (kz < 0)
    return {"rx": r * ex, "ry": r * ey, "rz": r * k / q[0],
            "tx": t * ex, "ty": t * ey, "tz": -t * k / q[2]}


def check(cond, msg, failures):
    print(("  ok  " if cond else "  NG  ") + msg)
    if not cond:
        failures.append(msg)


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("--orcwa", required=True)
    orcwa = os.path.abspath(ap.parse_args().orcwa)
    failures = []
    c0 = 2.99792458e8

    with tempfile.TemporaryDirectory() as work:
        print("[1] 薄膜の解析解 (複素振幅)")
        d = 1.7e-7
        for ei in (0.0, 0.8):
            for th, ph in ((0, 0), (35, 25)):
                amp, _ = run(orcwa, work, f"film_{ei}_{th}", f"1 {P} 1 {P}",
                             ["1 1 1 0", f"4 4 1 {d} {ei} {ei}", "2.25 2.25 1 0"],
                             [f"rcwaincidence = {th} {ph}"])
                worst, n = 0.0, 0
                for (f, pol, m, k), a in amp.items():
                    if (m, k) != (0, 0):
                        continue
                    ref = film(c0 / float(f), pol, math.radians(th), math.radians(ph),
                               1.0, 4 + 1j * ei, 2.25, d)
                    worst = max([worst] + [abs(a[q] - ref[q]) for q in COMP])
                    n += 1
                check(n == 6 and worst < TOL,
                      f"eps = 4+{ei}i, (θ, φ) = ({th}, {ph}): {worst:.1e}", failures)

        # 2D 格子 (非対称な位置の矩形)。±1 次が基板側・空気側で伝搬する周期
        lay = ["1 1 1 0", "4 1 1 2e-7", "2.25 2.25 1 0"]
        inc = ["rcwaincidence = 20 30"]
        grid = f"3 {P} 3 {P}"

        def rect(x, y):
            return [f"rcwashape = 2 rect {x * P} {y * P} {0.5 * P} {0.3 * P}"]
        a0, eff = run(orcwa, work, "g0", grid, lay, rect(0.3, 0.4) + inc)

        print("[2] 振幅から求めた効率 = rcwa_orders.csv")
        check(a0.keys() == eff.keys() and len(a0) > 12,
              f"書く次数が rcwa_orders.csv と同じ ({len(a0)} 行)", failures)
        worst = 0.0
        th, ph = math.radians(20), math.radians(30)
        for (f, pol, m, n), a in a0.items():
            lam = c0 / float(f)
            kx = math.sin(th) * math.cos(ph) + m * lam / P
            ky = math.sin(th) * math.sin(ph) + n * lam / P
            for i, (eps, side) in enumerate(((1.0, "r"), (2.25, "t"))):
                kz = math.sqrt(max(eps - kx * kx - ky * ky, 0.0))
                p = sum(abs(a[side + q]) ** 2 for q in "xyz") * kz / math.cos(th)
                worst = max(worst, abs(p - eff[(f, pol, m, n)][i]))
        check(worst < TOL, f"最大差 {worst:.1e}", failures)

        print("[3] 横ずらしの位相")
        dx, dy = 0.17, 0.29
        a1, _ = run(orcwa, work, "g1", grid, lay, rect(0.3 + dx, 0.4 + dy) + inc)
        worst = moved = 0.0
        for k, a in a0.items():
            w = cmath.exp(-2j * math.pi * (k[2] * dx + k[3] * dy))
            worst = max([worst] + [abs(a1[k][q] - w * a[q]) for q in COMP])
            moved = max([moved] + [abs(a1[k][q] - a[q]) for q in COMP])
        check(worst < TOL, f"exp(-iG·d) 倍と一致: {worst:.1e}", failures)
        check(moved > 1e-2, f"ずらすと位相は実際に変わる: {moved:.1e}", failures)

    if failures:
        print(f"NG: {len(failures)} 件")
        return 1
    print("OK: .ofd の RCWA の次数別の複素振幅 (rcwa_amplitudes.csv)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
