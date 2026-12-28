#!/usr/bin/env python3
""".ofd の RCWA の円・楕円・矩形の層 (rcwashape / rcwaraster) の回帰チェック。

    rcwashape  = <layer(1..)> circle  <cx[m]> <cy[m]> <r[m]>
    rcwashape  = <layer(1..)> ellipse <cx[m]> <cy[m]> <rx[m]> <ry[m]>
    rcwashape  = <layer(1..)> rect    <cx[m]> <cy[m]> <wx[m]> <wy[m]> [<angle[deg]>]
                                       (全幅。angle = 反時計回りの回転、省略時 0)
    rcwaraster = <n>     (円・楕円・傾いた矩形の層の格子の 1 軸あたりのセル数、既定 64)

形状を持つ層は、形状の和集合の内側が eps1・外側が eps2 (rcwalayer の fill は
使わない)。境界のセルは形状が占める面積の割合で誘電率を混ぜる。orcwa を実際に
走らせて次を確認する:

  1. 極限: 周期を覆う円 (r = 0.75Λ) は eps1 の一様層、ごく小さい円は eps2 の
     一様層と一致する (内側が eps1 という意味付けの確認)。
  2. C4 対称: 正方格子の中心の円は、法線入射で TE = TM。(θ, φ=0) と (θ, φ=90°)
     も一致する。
  3. 平行移動: 円を角 (周期で 4 つに割れる) に置いても中心と同じ R/T。
     格子点から外れた位置でも差は離散化の誤差程度。
  4. 楕円: rx = ry の楕円は円とバイト単位で一致。楕円 (rx, ry) の φ=0 と
     楕円 (ry, rx) の φ=90° が一致し、法線入射で TE ≠ TM (複屈折)。
  5. エネルギー保存: 無損失なら柱・穴・楕円・矩形層との混在で R + T = 1
     (法線入射・コニカル入射)。損失 (eps1i > 0) があれば R + T < 1。
  6. 収束: rcwaraster を 16 → 32 → 64 と細かくすると 128 との差が単調に減る。
  7. 六方格子: 長方形セル (Λy = √3Λx) の中心と角に円。R + T = 1、セルの
     1/4 ずらし (格子点への平行移動) で一致、法線入射で TE ≈ TM。
  8. 互換: 形状が無ければ rcwaraster を書いても結果はバイト単位で同じ。
  9. 入力エラー: 1D 格子・半無限層への形状、半径 0 / 周期超え、未知の形状、
     値の数の誤り、rcwaraster の範囲外、rcwalayer なし。
 10. 矩形: rcwalayer の fill / fill_y の矩形と一致 (1D 線格子も)、平行移動で
     一致、rcwaraster に依存しない。十字 (矩形 2 つ) は TE = TM・R + T = 1 で、
     同じ十字を補集合 (eps を入れ替えた角の矩形) で書いても一致。
 11. 傾いた矩形: 0 / 90 / 180° は軸に平行な矩形とバイト単位で同じ。45° は法線入射で
     TE = TM、鏡映 (角度と φ の符号を反転) で一致、R + T = 1。正方格子の十字を、
     45° 回した座標の周期 (√2Λ 角に 2 個) と入射面で解いた値と一致する。
 12. 回折波が界面すれすれに出る波長 (kz = 0): R + T = 1、TE = TM、隣の波長と連続。

    python3 ci/check_rcwa_ofd_shapes.py --orcwa bin/orcwa

すべて満たせば exit 0、外れれば内容を表示して exit 1。
"""
import argparse
import csv
import math
import os
import subprocess
import sys
import tempfile

C = 2.99792458e8           # 光速 [m/s]
P = 0.5e-6                 # 周期 [m] (x, y とも)
NH = 4                     # 高調波次数 (x, y とも)
THICK = 2.0e-7
# λ = 0.62-0.9 μm (Wood アノマリーの λ = Λ と λ = nΛ = 0.75 μm を避ける)
FREQ = "frequency1 = 3.4e14 4.8e14 2"
# 対称性など厳密に成り立つ量の許容差 (Eigen フォールバック経路の縮退対策の
# 対角摂動でわずかに破れる分。check_rcwa_ofd2d.py と同じ)
TOL = 1e-6
KEYS = ("R_TE", "T_TE", "R_TM", "T_TM")


def write_and_run(orcwa, work, name, lines):
    d = os.path.join(work, name)
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, "in.ofd"), "w", encoding="utf-8") as fp:
        fp.write("\n".join(["OpenRCWA 4 2", f"title = {name}"] + lines + ["end"]) + "\n")
    r = subprocess.run([orcwa, "-n", "2", "in.ofd"], cwd=d, stdout=subprocess.PIPE,
                       stderr=subprocess.STDOUT, encoding="utf-8", errors="replace")
    return d, r


def solve(orcwa, work, name, layers, extra, rcwa=f"{NH} {P} {NH} {P}", freq=FREQ):
    lines = [f"rcwa = {rcwa}"] + [f"rcwalayer = {l}" for l in layers] + extra + [freq]
    d, r = write_and_run(orcwa, work, name, lines)
    if r.returncode != 0:
        print(r.stdout[-2000:])
        raise RuntimeError(f"{name}: orcwa exited {r.returncode}")
    path = os.path.join(d, "rcwa_efficiency.csv")
    with open(path, encoding="utf-8") as fp:
        rows = [{k: float(v) for k, v in row.items()} for row in csv.DictReader(fp)]
    with open(path, "rb") as fp:
        raw = fp.read()
    return rows, raw, r.stdout


def stack(eps1, eps2, eps1i=0.0):
    """空気 / 形状の層 (厚さ THICK) / ガラス基板"""
    mid = f"{eps1} {eps2} 1 {THICK}"
    if eps1i:
        mid += f" {eps1i} 0"
    return ["1 1 1 0", mid, "2.25 2.25 1 0"]


def check(cond, msg, failures):
    print(("  ok  " if cond else "  NG  ") + msg)
    if not cond:
        failures.append(msg)


def diff(a, b, ka=KEYS, kb=KEYS):
    return max(abs(x[i] - y[j]) for x, y in zip(a, b) for i, j in zip(ka, kb))


def cons(rows):
    return max(max(abs(r["R_TE"] + r["T_TE"] - 1), abs(r["R_TM"] + r["T_TM"] - 1))
               for r in rows)


def main():
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    ap = argparse.ArgumentParser()
    ap.add_argument("--orcwa", required=True)
    args = ap.parse_args()
    orcwa = os.path.abspath(args.orcwa)
    failures = []
    c = P / 2

    with tempfile.TemporaryDirectory() as work:
        print("[1] 極限: 周期を覆う円 = eps1 の一様層、ごく小さい円 = eps2 の一様層")
        full, _, log = solve(orcwa, work, "full", stack(4, 1),
                             [f"rcwashape = 2 circle {c} {c} {0.75 * P}"])
        uni1, _, _ = solve(orcwa, work, "uni1", stack(4, 4), [])
        check(diff(full, uni1) < TOL, f"r = 0.75Λ と eps1 の一様層: {diff(full, uni1):.1e}",
              failures)
        check("shaped layers : 1" in log, "ログに形状の層の数が出る", failures)
        tiny, _, _ = solve(orcwa, work, "tiny", stack(4, 1),
                           [f"rcwashape = 2 circle {c} {c} {1e-3 * P}"])
        uni2, _, _ = solve(orcwa, work, "uni2", stack(1, 1), [])
        check(diff(tiny, uni2) < 1e-5, f"r = 0.001Λ と eps2 の一様層: {diff(tiny, uni2):.1e}",
              failures)
        check(diff(full, uni2) > 1e-2, "柱の有無で結果が変わる (自明な一致でない)", failures)

        print("[2] C4 対称: 中心の円は法線入射で TE = TM、φ=0 と φ=90° が一致")
        pillar = [f"rcwashape = 2 circle {c} {c} {0.3 * P}"]
        n0, _, _ = solve(orcwa, work, "c4", stack(4, 1), pillar)
        check(diff(n0, n0, ("R_TE", "T_TE"), ("R_TM", "T_TM")) < TOL,
              f"法線入射の TE と TM: {diff(n0, n0, ('R_TE', 'T_TE'), ('R_TM', 'T_TM')):.1e}",
              failures)
        a0, _, _ = solve(orcwa, work, "c4_phi0", stack(4, 1), pillar + ["rcwaincidence = 30 0"])
        a9, _, _ = solve(orcwa, work, "c4_phi90", stack(4, 1), pillar + ["rcwaincidence = 30 90"])
        check(diff(a0, a9) < TOL, f"(30, 0) と (30, 90): {diff(a0, a9):.1e}", failures)
        check(diff(a0, n0) > 1e-3, "斜入射は法線入射と異なる", failures)

        print("[3] 平行移動: 角の円 (周期で 4 つに割れる) = 中心の円")
        corner, _, _ = solve(orcwa, work, "corner", stack(4, 1),
                             [f"rcwashape = 2 circle 0 0 {0.3 * P}"])
        check(diff(corner, n0) < TOL, f"角と中心: {diff(corner, n0):.1e}", failures)
        cobl, _, _ = solve(orcwa, work, "corner_obl", stack(4, 1),
                           [f"rcwashape = 2 circle 0 {P} {0.3 * P}", "rcwaincidence = 30 20"])
        cobl0, _, _ = solve(orcwa, work, "center_obl", stack(4, 1),
                            pillar + ["rcwaincidence = 30 20"])
        check(diff(cobl, cobl0) < TOL, f"コニカル入射でも角と中心が一致: {diff(cobl, cobl0):.1e}",
              failures)
        off, _, _ = solve(orcwa, work, "offgrid", stack(4, 1),
                          [f"rcwashape = 2 circle {0.37 * P} {0.21 * P} {0.3 * P}"])
        check(diff(off, n0) < 5e-4, f"格子点から外れた位置: {diff(off, n0):.1e} (< 5e-4)", failures)

        print("[4] 楕円")
        ell_c, ell_craw, _ = solve(orcwa, work, "ell_circ", stack(4, 1),
                                   [f"rcwashape = 2 ellipse {c} {c} {0.3 * P} {0.3 * P}"])
        _, n0raw, _ = solve(orcwa, work, "c4_again", stack(4, 1), pillar)
        check(ell_craw == n0raw, "rx = ry の楕円と円の rcwa_efficiency.csv がバイト単位で一致",
              failures)
        exy = [f"rcwashape = 2 ellipse {c} {c} {0.35 * P} {0.2 * P}"]
        eyx = [f"rcwashape = 2 ellipse {c} {c} {0.2 * P} {0.35 * P}"]
        e0, _, _ = solve(orcwa, work, "ell_phi0", stack(4, 1), exy + ["rcwaincidence = 30 0"])
        e9, _, _ = solve(orcwa, work, "ell_phi90", stack(4, 1), eyx + ["rcwaincidence = 30 90"])
        check(diff(e0, e9) < TOL, f"楕円 (rx, ry) の φ=0 と (ry, rx) の φ=90°: {diff(e0, e9):.1e}",
              failures)
        en, _, _ = solve(orcwa, work, "ell_n", stack(4, 1), exy)
        en2, _, _ = solve(orcwa, work, "ell_n2", stack(4, 1), eyx)
        bir = diff(en, en, ("R_TE",), ("R_TM",))
        check(bir > 1e-3, f"楕円は法線入射で TE ≠ TM (複屈折): {bir:.2e}", failures)
        check(diff(en, en2, KEYS, ("R_TM", "T_TM", "R_TE", "T_TE")) < TOL,
              "楕円を 90° 回すと法線入射の TE と TM が入れ替わる", failures)

        print("[5] エネルギー保存")
        cases = (
            ("pillar", stack(4, 1), pillar),
            ("hole", stack(1, 4), pillar),
            ("ellipse", stack(4, 1), exy),
            ("two", stack(4, 1), [f"rcwashape = 2 circle {0.3 * P} {0.3 * P} {0.2 * P}",
                                  f"rcwashape = 2 ellipse {0.7 * P} {0.6 * P} {0.25 * P} {0.15 * P}"]),
            # 形状の層と矩形の層の混在 (共通格子に矩形の fill 境界と raster の境界が混ざる)
            ("mixed", ["1 1 1 0", f"4 1 1 {THICK}", f"3 1 0.37 1.5e-7 0 0 0.61", "2.25 2.25 1 0"],
             pillar),
        )
        for name, layers, shapes in cases:
            for th, ph in ((0, 0), (40, 30)):
                rows, _, _ = solve(orcwa, work, f"cons_{name}_{th}", layers,
                                   shapes + [f"rcwaincidence = {th} {ph}"])
                check(cons(rows) < TOL, f"{name} (θ={th}, φ={ph}): max|R+T-1| = {cons(rows):.1e}",
                      failures)
        lossy, _, _ = solve(orcwa, work, "lossy", stack(4, 1, eps1i=0.5), pillar)
        absorb = min(1 - r[k1] - r[k2] for r in lossy
                     for k1, k2 in (("R_TE", "T_TE"), ("R_TM", "T_TM")))
        check(absorb > 1e-3, f"損失のある柱は吸収する: min(1-R-T) = {absorb:.2e}", failures)

        print("[6] rcwaraster の収束 (128 との差)")
        ref, _, _ = solve(orcwa, work, "r128", stack(4, 1), pillar + ["rcwaraster = 128"])
        errs = []
        for n in (16, 32, 64):
            rows, _, _ = solve(orcwa, work, f"r{n}", stack(4, 1), pillar + [f"rcwaraster = {n}"])
            errs.append(diff(rows, ref))
        check(errs[0] > errs[1] > errs[2] and errs[2] < 1e-3,
              "差が単調に減る: " + ", ".join(f"{n}: {e:.1e}" for n, e in zip((16, 32, 64), errs)),
              failures)
        _, d64raw, _ = solve(orcwa, work, "r64", stack(4, 1), pillar + ["rcwaraster = 64"])
        check(d64raw == n0raw, "既定の rcwaraster は 64", failures)

        print("[7] 六方格子 (長方形セル Λy = √3Λx の中心と角に円)")
        py = math.sqrt(3) * P
        hexr = f"{NH} {P} {NH + 2} {py}"
        rr = 0.3 * P
        hex_a = [f"rcwashape = 2 circle 0 0 {rr}", f"rcwashape = 2 circle {P / 2} {py / 2} {rr}"]
        hex_b = [f"rcwashape = 2 circle {P / 4} {py / 4} {rr}",
                 f"rcwashape = 2 circle {3 * P / 4} {3 * py / 4} {rr}"]
        ha, _, _ = solve(orcwa, work, "hex_a", stack(4, 1), hex_a, rcwa=hexr)
        hb, _, _ = solve(orcwa, work, "hex_b", stack(4, 1), hex_b, rcwa=hexr)
        check(cons(ha) < TOL, f"R + T = 1: {cons(ha):.1e}", failures)
        check(diff(ha, hb) < TOL, f"1/4 セルの平行移動で一致: {diff(ha, hb):.1e}", failures)
        hp = diff(ha, ha, ("R_TE", "T_TE"), ("R_TM", "T_TM"))
        check(hp < 2e-3, f"法線入射で TE ≈ TM (C6、残りは打ち切りと離散化): {hp:.1e}", failures)

        print("[8] 互換: 形状が無ければ rcwaraster は結果を変えない")
        rect = ["1 1 1 0", f"4 1 0.5 {THICK} 0 0 0.5", "2.25 2.25 1 0"]
        _, r0raw, _ = solve(orcwa, work, "rect", rect, [])
        _, r1raw, _ = solve(orcwa, work, "rect_raster", rect, ["rcwaraster = 128"])
        check(r0raw == r1raw, "rcwa_efficiency.csv がバイト単位で一致", failures)

        print("[9] 入力エラー")
        base = [f"rcwa = {NH} {P} {NH} {P}"] + [f"rcwalayer = {l}" for l in stack(4, 1)] + [FREQ]
        base1d = [f"rcwa = {NH} {P}"] + [f"rcwalayer = {l}" for l in stack(4, 1)] + [FREQ]
        circ = f"{c} {c} {0.3 * P}"
        for name, lines, msg in (
                ("1d", base1d + [f"rcwashape = 2 circle {circ}"], "needs a 2D grating"),
                ("first", base + [f"rcwashape = 1 circle {circ}"], "invalid rcwashape layer"),
                ("last", base + [f"rcwashape = 3 circle {circ}"], "invalid rcwashape layer"),
                ("zero", base + [f"rcwashape = 0 circle {circ}"], "invalid rcwashape layer"),
                ("r0", base + [f"rcwashape = 2 circle {c} {c} 0"], "invalid rcwashape data"),
                ("rbig", base + [f"rcwashape = 2 circle {c} {c} {1.01 * P}"],
                 "invalid rcwashape data"),
                ("rybig", base + [f"rcwashape = 2 ellipse {c} {c} {0.2 * P} {1.5 * P}"],
                 "invalid rcwashape data"),
                ("type", base + [f"rcwashape = 2 square {circ}"], "invalid rcwashape data"),
                ("circ_n", base + [f"rcwashape = 2 circle {c} {c}"], "invalid rcwashape data"),
                ("circ_m", base + [f"rcwashape = 2 circle {circ} 1e-7"], "invalid rcwashape data"),
                ("ell_n", base + [f"rcwashape = 2 ellipse {circ}"], "invalid rcwashape data"),
                ("rect_n", base + [f"rcwashape = 2 rect {circ}"], "invalid rcwashape data"),
                ("rect_0", base + [f"rcwashape = 2 rect {circ} 0"], "invalid rcwashape data"),
                ("rect_big", base + [f"rcwashape = 2 rect {circ} {1.01 * P}"],
                 "invalid rcwashape data"),
                ("rect_m", base + [f"rcwashape = 2 rect {circ} {0.2 * P} 30 1"],
                 "invalid rcwashape data"),
                ("rect_nan", base + [f"rcwashape = 2 rect {circ} {0.2 * P} nan"],
                 "invalid rcwashape data"),
                ("rect_turn", base + [f"rcwashape = 2 rect {c} {c} {1.5 * P} {1.5 * P} 45"],
                 "must fit twice the period"),
                ("ell_a", base + [f"rcwashape = 2 ellipse {circ} {0.2 * P} 30"],
                 "invalid rcwashape data"),
                ("raster_lo", base + ["rcwaraster = 2"], "rcwaraster must be within"),
                ("raster_hi", base + ["rcwaraster = 2000"], "rcwaraster must be within"),
                ("raster_n", base + ["rcwaraster = 64 2"], "invalid rcwaraster data"),
                ("nolayer", [f"rcwashape = 2 circle {circ}", FREQ], "needs rcwalayer data")):
            _, r = write_and_run(orcwa, work, "err_" + name, lines)
            check(r.returncode != 0 and msg in r.stdout,
                  f"{name}: exit {r.returncode}, '{msg}'", failures)

        print("[10] 矩形・十字")
        fx, fy = 0.6, 0.35
        lay = ["1 1 1 0", f"4 1 {fx} {THICK} 0 0 {fy}", "2.25 2.25 1 0"]
        r_at = lambda x, y: [f"rcwashape = 2 rect {x * P} {y * P} {fx * P} {fy * P}"]
        for th, ph in ((0, 0), (30, 20)):
            inc = [f"rcwaincidence = {th} {ph}"]
            ref, _, _ = solve(orcwa, work, f"rect_ref{th}", lay, inc)
            r1, _, rlog = solve(orcwa, work, f"rect_same{th}", stack(4, 1), r_at(fx / 2, fy / 2) + inc)
            r2, _, _ = solve(orcwa, work, f"rect_move{th}", stack(4, 1), r_at(0.93, 0.11) + inc)
            check(diff(r1, ref) < TOL, f"fill の矩形と一致 (θ={th}): {diff(r1, ref):.1e}", failures)
            check(diff(r2, ref) < TOL,
                  f"格子点から外れた折り返す位置でも一致 (θ={th}): {diff(r2, ref):.1e}", failures)
        check("exact edges" in rlog, "矩形だけなら raster の格子を足さない", failures)
        _, ra, _ = solve(orcwa, work, "rect_ra", stack(4, 1), r_at(0.5, 0.5))
        _, rb, _ = solve(orcwa, work, "rect_rb", stack(4, 1), r_at(0.5, 0.5) + ["rcwaraster = 128"])
        check(ra == rb, "矩形は rcwaraster に依存しない (バイト単位)", failures)
        line, _, _ = solve(orcwa, work, "line", ["1 1 1 0", f"4 1 {fx} {THICK}", "2.25 2.25 1 0"], [])
        rline, _, _ = solve(orcwa, work, "rect_line", stack(4, 1),
                            [f"rcwashape = 2 rect {c} {c} {fx * P} {P}"])
        check(diff(line, rline) < TOL, f"wy = Λy は線格子と一致: {diff(line, rline):.1e}", failures)

        ln, wd = 0.7, 0.25
        cross = [f"rcwashape = 2 rect {c} {c} {ln * P} {wd * P}",
                 f"rcwashape = 2 rect {c} {c} {wd * P} {ln * P}"]
        x0, _, _ = solve(orcwa, work, "cross", stack(4, 1), cross)
        tm = diff(x0, x0, ("R_TE", "T_TE"), ("R_TM", "T_TM"))
        check(tm < TOL, f"十字は法線入射で TE = TM: {tm:.1e}", failures)
        inc = ["rcwaincidence = 40 30"]
        x4, _, _ = solve(orcwa, work, "cross_obl", stack(4, 1), cross + inc)
        check(max(cons(x0), cons(x4)) < TOL,
              f"十字の R + T = 1 (法線・コニカル): {max(cons(x0), cons(x4)):.1e}", failures)
        # 十字の外側 = 枠 (|x| か |y| > ln/2) + 腕の間の四隅。eps1 と eps2 を入れ替えて書く
        a = (ln - wd) / 2
        o = (ln + wd) / 4
        comp = [f"rcwashape = 2 rect 0 {c} {(1 - ln) * P} {P}",
                f"rcwashape = 2 rect {c} 0 {P} {(1 - ln) * P}"]
        comp += [f"rcwashape = 2 rect {(0.5 + sx * o) * P} {(0.5 + sy * o) * P} {a * P} {a * P}"
                 for sx in (-1, 1) for sy in (-1, 1)]
        xc, _, _ = solve(orcwa, work, "cross_comp", stack(1, 4), comp + inc)
        check(diff(xc, x4) < TOL, f"補集合で書いた十字と一致: {diff(xc, x4):.1e}", failures)
        sq, _, _ = solve(orcwa, work, "bar", stack(4, 1), cross[:1])
        check(diff(sq, x0) > 1e-3, "腕 1 本 (矩形) とは異なる", failures)
        mix, _, _ = solve(orcwa, work, "mix_shapes", stack(4, 1),
                          cross + [f"rcwashape = 2 circle 0 0 {0.12 * P}"] + inc)
        check(cons(mix) < TOL, f"十字と円の混在で R + T = 1: {cons(mix):.1e}", failures)

        print("[11] 傾いた矩形")
        low = f"2 {P} 2 {P}"      # 次数によらず成り立つ比較なので低い次数で速く済ませる
        bar = lambda wx, wy, tail="": [f"rcwashape = 2 rect {c} {c} {wx * P} {wy * P}{tail}"]
        inc = ["rcwaincidence = 30 20"]
        _, b0, _ = solve(orcwa, work, "bar0", stack(4, 1), bar(0.7, 0.25) + inc, low)
        _, b90, _ = solve(orcwa, work, "bar90", stack(4, 1), bar(0.25, 0.7) + inc, low)
        for name, spec, ref in (("t0", bar(0.7, 0.25, " 0"), b0), ("t180", bar(0.7, 0.25, " 180"), b0),
                                ("t90", bar(0.7, 0.25, " 90"), b90),
                                ("tm90", bar(0.7, 0.25, " -90"), b90)):
            _, raw, tlog = solve(orcwa, work, name, stack(4, 1), spec + inc, low)
            check(raw == ref and "exact edges" in tlog,
                  f"{spec[0].split()[-1]}° は軸に平行な矩形と同じ (バイト単位)", failures)
        d45, _, _ = solve(orcwa, work, "t45", stack(4, 1), bar(0.7, 0.25, " 45"), low)
        tm = diff(d45, d45, ("R_TE", "T_TE"), ("R_TM", "T_TM"))
        check(tm < TOL, f"45° は法線入射で TE = TM: {tm:.1e}", failures)
        p30, _, _ = solve(orcwa, work, "t30", stack(4, 1), bar(0.7, 0.25, " 30") + inc, low)
        m30, _, _ = solve(orcwa, work, "tm30", stack(4, 1),
                          bar(0.7, 0.25, " -30") + ["rcwaincidence = 30 -20"], low)
        w30, _, _ = solve(orcwa, work, "tw30", stack(4, 1), bar(0.7, 0.25, " -30") + inc, low)
        check(diff(p30, m30) < TOL, f"鏡映で一致: {diff(p30, m30):.1e}", failures)
        check(diff(p30, w30) > 1e-3, "回す向きが逆なら異なる", failures)
        check(max(cons(d45), cons(p30)) < TOL,
              f"R + T = 1: {max(cons(d45), cons(p30)):.1e}", failures)
        # 細長い周期: 傾いた軸の半幅が短い方の周期を超えても、外接長方形が収まれば解ける
        slim = f"2 {0.4 * P} 2 {1.6 * P}"
        s80, _, _ = solve(orcwa, work, "slim80", stack(4, 1),
                          [f"rcwashape = 2 rect {0.2 * P} {0.8 * P} {1.2 * P} {0.2 * P} 80"], slim)
        s10, _, _ = solve(orcwa, work, "slim10", stack(4, 1),
                          [f"rcwashape = 2 rect {0.2 * P} {0.8 * P} {0.2 * P} {1.2 * P} -10"], slim)
        check(diff(s80, s10) < TOL, f"細長い周期で 80° と縦横を替えた -10° が一致: "
              f"{diff(s80, s10):.1e}", failures)
        # 正方格子 (周期 Λ) の L 字に近い非対称な模様を −45° 回した座標で書く。周期は
        # √2Λ 角で 2 個入る。誘電率の差を小さくして打ち切りの誤差を抑える
        h = math.sqrt(0.5)
        arms = ((0.5, 0.5, 0.7, 0.2), (0.65, 0.5, 0.2, 0.7))
        flat = [f"rcwashape = 2 rect {x * P} {y * P} {wx * P} {wy * P}" for x, y, wx, wy in arms]
        turned = [f"rcwashape = 2 rect {(x + k + y) * h * P} {(y - x - k) * h * P} "
                  f"{wx * P} {wy * P} -45" for k in (0, 1) for x, y, wx, wy in arms]
        q = 2 * h * P
        for th, ph in ((0, 0), (25, 15)):
            sq, _, _ = solve(orcwa, work, f"lat{th}", stack(2.25, 1),
                             flat + [f"rcwaincidence = {th} {ph}"])
            tq, _, _ = solve(orcwa, work, f"lat45{th}", stack(2.25, 1),
                             turned + [f"rcwaincidence = {th} {ph - 45}"], f"6 {q} 6 {q}")
            keys = KEYS
            if th == 0:       # 法線入射では偏波の基準も 45° 回るので、TE と TM の和で比べる
                fold = lambda rows: [{"R": r["R_TE"] + r["R_TM"], "T": r["T_TE"] + r["T_TM"]}
                                     for r in rows]
                sq, tq, keys = fold(sq), fold(tq), ("R", "T")
            dl = diff(sq, tq, keys, keys)
            check(dl < 1e-3, f"格子ごと 45° 回した計算と一致 (θ={th}): {dl:.1e}", failures)

        print("[12] 回折波が界面すれすれに出る波長 (kz = 0)")
        # 法線入射で波長が周期 × 屈折率などにちょうど等しいと、回折波の kz が 0 になる。
        # 以前は R = T = 0 になるか、エネルギー保存が崩れていた。中心の円は 90° 対称
        # なので TE と TM が等しく、波長を僅かにずらした答えにつながる
        circle = [f"rcwashape = 2 circle {P / 2} {P / 2} {0.3 * P}"]
        at_f = lambda lam: f"frequency1 = {C / lam!r} {C / lam!r} 0"
        for i, (what, lam) in enumerate((("空気側の (1,0) 次", P), ("ガラス側の (1,0) 次", 1.5 * P),
                                         ("空気側の (1,1) 次", P * math.sqrt(0.5)))):
            at, _, _ = solve(orcwa, work, f"graze{i}", stack(4, 1), circle, f"3 {P} 3 {P}", at_f(lam))
            by, _, _ = solve(orcwa, work, f"near{i}", stack(4, 1), circle, f"3 {P} 3 {P}",
                             at_f(lam * (1 + 1e-9)))
            pol = diff(at, at, ("R_TE", "T_TE"), ("R_TM", "T_TM"))
            check(max(cons(at), pol) < TOL and diff(at, by) < 1e-4,
                  f"{what}: R + T = 1 {cons(at):.1e}、TE = TM {pol:.1e}、"
                  f"隣の波長との差 {diff(at, by):.1e}", failures)

    if failures:
        print(f"NG: {len(failures)} 件")
        return 1
    print("OK: .ofd の RCWA の円・楕円・矩形の層 (rcwashape / rcwaraster)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
