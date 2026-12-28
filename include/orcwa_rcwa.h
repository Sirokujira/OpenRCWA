/*
orcwa_rcwa.h

RCWA モードの共有定義。
.ofd の入力 (sol/input_data.c) とブリッジ (sol/rcwa_bridge.cpp) の橋渡し。
NRcwaLayer >= 2 のとき orcwa は FDTD を実行せず RCWA コアで解く。
*/
#ifndef ORCWA_RCWA_H
#define ORCWA_RCWA_H

#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif

/* 1層 = 1 周期の中に eps1 の矩形が 1 つある格子。
   eps1 : x = 0 .. fill*Λx かつ y = 0 .. fill_y*Λy の比誘電率
   eps2 : それ以外の比誘電率
   fill_y = 1 (既定) なら y 方向に一様な 1D 線格子 (従来の書式と同じ)。
   fill_y < 1 は 2D 格子 (rcwa に Ny Λy を書いたとき) でだけ使える。
   一様層は eps1 = eps2 とする

   誘電率の虚部 (eps1i/eps2i) は損失を表す。時間規約は exp(-iwt) なので
   損失は「正」の虚部。負にすると利得媒質になり T>1 が出るので注意。
   金属など実部が負の材料も指定できる。 */
typedef struct {
	double eps1;
	double eps2;
	double eps1i;      /* eps1 の虚部 (省略時 0)。正 = 損失 */
	double eps2i;      /* eps2 の虚部 (省略時 0)。正 = 損失 */
	double fill;       /* eps1 の x 方向の占有率 [0, 1] (0 / 1 は一様層) */
	double fill_y;     /* eps1 の y 方向の占有率 [0, 1] (省略時 1) */
	double thickness;  /* 層厚 [m] (先頭/末尾の半無限層では無視) */
} rcwalayer_t;

/* 層の材料 (eps1 / eps2) の分散。rcwadispersion キー 1 行 = 1 極。
     eps(ω) = einf + Σ_p ae_p² / (ce_p² − ω² − i·be_p·ω)   [ω, ae, be, ce: rad/s]
   .orcwa の material_dispersion と同じ意味付け:
     - 同じ (layer, side) に複数行書くと極が加算される
     - einf は最後に書いた行の値
     - ae ≠ 0 の極が 1 つでもあれば、rcwalayer の静的な誘電率の代わりに
       この式を使う (静的な値は無視される)
   be > 0 が損失 (exp(-iωt) で正の虚部)。be < 0 は利得なので入力エラー。 */
typedef struct {
	int    layer;      /* 層番号 (0 始まり。入力は 1 始まり) */
	int    side;       /* 1 = eps1, 2 = eps2 */
	double einf;
	double ae;
	double be;
	double ce;
} rcwapole_t;

extern int          NRcwaPole;
extern rcwapole_t   *RcwaPole;

/* 層断面の円・楕円・矩形 (rcwashape キー 1 行 = 1 形状)。
     rcwashape = <layer(1..)> circle  <cx[m]> <cy[m]> <r[m]>
     rcwashape = <layer(1..)> ellipse <cx[m]> <cy[m]> <rx[m]> <ry[m]>
     rcwashape = <layer(1..)> rect    <cx[m]> <cy[m]> <wx[m]> <wy[m]> [<angle[deg]>]
                 (全幅。angle = 中心のまわりの反時計回りの回転、省略時 0)
   形状を 1 つ以上持つ層は、形状の和集合の内側が eps1・外側が eps2 になり、
   rcwalayer の fill / fill_y (矩形) は使わない。2D 格子 (rcwa に Ny Λy) 専用。
   形状は周期で折り返す (中心が端にある円は隣の周期にも現れる)。
   軸に平行な矩形は辺の位置を全層共通の格子に足すので厳密に表せる (十字は矩形 2 つ)。
   90° の倍数の回転も軸に平行な矩形になる。それ以外の角度の矩形は円・楕円と同じ扱い。
   円・楕円・傾いた矩形があるときブリッジは周期を RcwaRaster 等分した格子を全層共通に足し、境界のセルは
   形状が占める面積の割合で誘電率を混ぜる (f·eps1 + (1−f)·eps2)。 */
#define RCWA_SHAPE_ELLIPSE 1   /* 円は rx = ry の楕円として持つ */
#define RCWA_SHAPE_RECT    2   /* 矩形。rx, ry は半幅 (wx/2, wy/2) */
typedef struct {
	int    layer;      /* 層番号 (0 始まり。入力は 1 始まり) */
	int    type;       /* RCWA_SHAPE_ELLIPSE / RCWA_SHAPE_RECT */
	double cx, cy;     /* 中心 [m] (周期内の座標。範囲外は周期で折り返す) */
	double rx, ry;     /* 半径 [m] (0 < rx <= Λx, 0 < ry <= Λy)。矩形は半幅 (全幅 <= 周期) */
	double angle;      /* 矩形の回転 [rad] (0 = 軸に平行、反時計回り)。円・楕円は 0 */
} rcwashape_t;

extern int          NRcwaShape;
extern rcwashape_t  *RcwaShape;
extern int          RcwaRaster;      /* 円・楕円・傾いた矩形の層の格子の 1 軸あたりのセル数 (rcwaraster、既定 64) */

extern int          NRcwaHarmonics;  /* x 方向の空間高調波次数 Nx (計算次数は 2Nx+1) */
extern double       RcwaPeriod;      /* x 方向の格子周期 Λx [m] */
/* y 方向。rcwa = Nx Λx Ny Λy と書いたときだけ 2D 格子になる。
   省略時は NRcwaHarmonicsY = 0 (y 方向は一様) / RcwaPeriodY = RcwaPeriod */
extern int          NRcwaHarmonicsY;
extern double       RcwaPeriodY;
extern int          NRcwaLayer;      /* 層数 (0 = FDTD 経路) */
extern rcwalayer_t  *RcwaLayer;      /* 層スタック (入射側 → 透過側) */
/* 入射方向 [deg]。rcwaincidence = θ φ があればそれを、無ければ planewave の
   θ φ を使う (どちらも無ければ 0 = 法線入射)。planewave の pol は使わない —
   RCWA モードは常に TE/TM 両方を出力する。 */
extern double       RcwaTheta;
extern double       RcwaPhi;
extern int          IRcwaIncidence;  /* rcwaincidence キーがあれば 1 */

/* frequency1 掃引の回折効率を計算し rcwa_efficiency.csv に出力する。
   正常終了で 0 */
int rcwa_run(FILE *fp_log);

#ifdef __cplusplus
}
#endif

#endif /* ORCWA_RCWA_H */
