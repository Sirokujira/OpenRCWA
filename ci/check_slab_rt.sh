#!/bin/sh
# check_slab_rt.sh — FDTD の平面波を誘電体・磁性体の板に当てたときの反射と透過の検証
#
# data/sample/slab_rt.ofd (媒質の中で 1/4 波長の厚さの無限に広い板に垂直入射) を
# εr = 4 と μr = 4 の 2 通りで走らせ、解析解 |R| = 0.6、|T| = 0.8 と比べる
# (導出は .ofd のコメント)。実測 (2026-12):
#            |R|     |T|     |R|^2 + |T|^2
#   εr = 4   0.5967  0.8025  0.9999
#   μr = 4   0.6016  0.7988  0.9999
#   入射波の微分を半ステップ遅い時刻で取ると |T| = 0.826 / 0.821、和 = 1.039 / 1.037
#
# 使い方 : check_slab_rt.sh <orcwa(絶対パス)> <orcwa_post(絶対パス)> <作業ディレクトリ>
set -e

if [ $# -ne 3 ]; then
	echo "Usage: check_slab_rt.sh <orcwa> <orcwa_post> <workdir>" >&2
	exit 2
fi
SRC="$(cd "$(dirname "$0")/.." && pwd)/data/sample/slab_rt.ofd"

status=0
for c in "eps 1 4 0 1 0" "mu 1 1 0 4 0"; do
	name="${c%% *}"
	d="$3/$name"
	mkdir -p "$d"
	sed "s/^material = .*/material = ${c#* }/" "$SRC" > "$d/total.ofd"
	# 散乱界 : 同じ計算結果を near1dnoinc = 1 で後処理だけやり直す
	sed 's/^near1dnoinc = .*/near1dnoinc = 1/' "$d/total.ofd" > "$d/scat.ofd"
	(cd "$d" && "$1" -n 2 total.ofd > run.txt 2>&1)
	grep -q "normal end" "$d/orcwa.log" || { echo "*** $name : solver failed" >&2; exit 1; }
	for k in total scat; do
		rm -f "$d/near1d.log"
		(cd "$d" && "$2" -n 2 $k.ofd > post.txt 2>&1)
		[ -s "$d/near1d.log" ] || { echo "*** $name $k : near1d.log not written" >&2; exit 1; }
		mv "$d/near1d.log" "$d/$k.log"
	done

	# near1d.log : 2 行のヘッダの後に  No. X Y Z |E| Ex ...
	awk -v name="$name" '
	FNR == 1 { file++ }
	FNR > 2 && NF > 8 {
		if (file == 1 && $4 < -0.005)  { t += $5; nt++ }
		if (file == 2 && $4 >  0.0175) { r += $5; nr++ }
	}
	function near(v, ref, tol) { return (v - ref < tol) && (ref - v < tol) }
	END {
		if (nt < 20 || nr < 40) { printf "*** %s : too few points (T %d, R %d)\n", name, nt, nr; exit 1 }
		t /= nt; r /= nr; p = r * r + t * t
		ok = near(r, 0.6, 0.01) && near(t, 0.8, 0.01) && near(p, 1, 0.003)
		printf "%-3s : |R| = %.4f (0.6 +-0.01)  |T| = %.4f (0.8 +-0.01)  |R|^2+|T|^2 = %.4f (1 +-0.003) -> %s\n", name, r, t, p, ok ? "OK" : "NG"
		exit ok ? 0 : 1
	}' "$d/total.log" "$d/scat.log" || status=1
done
exit $status
