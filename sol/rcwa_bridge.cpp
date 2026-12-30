/*
rcwa_bridge.cpp

.ofd の rcwa/rcwalayer キーで指定された格子スタック (1D または 2D) を
RCWA コア (rcwa/RCWASolver) で解き、frequency1 掃引の回折効率を
rcwa_efficiency.csv に出力する。

規約 (rcwa/ コアの実装に合わせる):
  - 斜め入射に対応 (planewave = theta phi ... の theta/phi を使う)。
    偏波基底と Bloch 波数の決め方は rcwa/RCWADriver.cpp と同一にすること。
    **正規化 (1/kzinc) と偏波ベクトルは対で決まっており、片方だけ変えると
    斜め入射で R+T≠1 になる。**
  - planewave の pol は使わない。RCWA モードは常に TE/TM 両方を出力する
    (CSV の列構成を固定するため)。
  - Layer::gamma() は k0*neff [rad/m] を返すため、solve() の thickness は
    物理厚 [m] をそのまま渡す
  - scatterPlaneWave() の REF/TRN は入射波数 k0*sqrt(eps_ref) で
    正規化された次数別の効率 (合計が全反射率/全透過率)
  - 誘電率は複素数。時間規約 exp(-iwt) なので損失は「正」の虚部。
  - rcwadispersion を指定した材料は周波数ごとに Lorentz 式で誘電率を求める
    (rcwa/RCWADriver.cpp の epsAt と同じ式・同じ規約)。
  - rcwashape の軸に平行な矩形は辺の位置を全層共通の格子に足し、厳密に表す。
    円・楕円・傾いた矩形を持つ層は、周期を RcwaRaster 等分した格子の各セルで
    形状が占める面積の割合 f を求め (rcwa/ShapeRaster)、誘電率を
    f·eps1 + (1−f)·eps2 にする。形状が無い入力ではこの格子を足さないので、
    従来の入力の結果はビット単位で変わらない。
*/

#include "orcwa_rcwa.h"
#include "rcwa_hdf5.h"

#include "rcwa/RCWASolver.h"
#include "rcwa/Layer.h"
#include "rcwa/ShapeRaster.h"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

extern "C" {
extern int    NFreq1;
extern double *Freq1;
extern char   Title[];
extern void   monitor1(FILE *, const char []);
}

namespace {

const double C0 = 2.99792458e8;  /* 真空中の光速 [m/s] */

/* 全層で共通のセル境界 [0, ..., period]。各層の fill*period を全部含める。
   RCWASolver::addLayer() は全層のセル境界 (先頭/末尾のセル) が一致することを
   要求するため、層ごとに自分の fill だけで境界を作ると、fill の違う層が
   混ざった時点で "The new layer does not match layers before!" で層が捨てられ、
   その後の solve() で落ちていた (fill が全層同じ既存サンプルでは顕在化しない)。
   区分一定の誘電率を同じ値のセルに細分しても Fourier 係数は変わらない。
   rcwashape の円・楕円・傾いた矩形があるときは周期を RcwaRaster 等分した境界も足し、
   軸に平行な矩形は辺の位置 (周期で折り返す) を足す
   (形状の層の fill は使わないので境界に入れない)。 */
bool layerHasShape(int n)
{
	for (int p = 0; p < NRcwaShape; p++)
		if (RcwaShape[p].layer == n) return true;
	return false;
}

/* 等分の格子が要る形状 (円・楕円・傾いた矩形) があるか */
bool hasRasterShape()
{
	for (int p = 0; p < NRcwaShape; p++)
		if ((RcwaShape[p].type == RCWA_SHAPE_ELLIPSE) || (RcwaShape[p].angle != 0)) return true;
	return false;
}

std::vector<double> commonEdges(double period, bool useY)
{
	std::vector<double> e;
	e.push_back(0.0);
	for (int n = 0; n < NRcwaLayer; n++) {
		if (layerHasShape(n)) continue;
		const double f = useY ? RcwaLayer[n].fill_y : RcwaLayer[n].fill;
		if (f < 1.0) e.push_back(f * period);
	}
	for (int p = 0; p < NRcwaShape; p++) {
		const rcwashape_t &q = RcwaShape[p];
		if ((q.type != RCWA_SHAPE_RECT) || (q.angle != 0)) continue;
		const double c = useY ? q.cy : q.cx, h = useY ? q.ry : q.rx;
		for (double v : { c - h, c + h }) {
			v = std::fmod(v, period);
			if (v < 0) v += period;
			/* 周期の端に丸め誤差で並んだ辺は端そのものとみなす
			   (足すと末尾の境界が period でなくなる) */
			if ((v > 1e-12 * period) && (period - v > 1e-12 * period)) e.push_back(v);
		}
	}
	if (hasRasterShape()) {
		for (int i = 1; i < RcwaRaster; i++) e.push_back(period * i / RcwaRaster);
	}
	e.push_back(period);
	std::sort(e.begin(), e.end());
	std::vector<double> u;
	for (double v : e) {
		if (u.empty() || (v - u.back()) > 1e-12 * period) u.push_back(v);
	}
	return u;
}

/* 1層 = 1 周期に eps1 の矩形 [0, fill*Λx] × [0, fill_y*Λy] が 1 つ、残りが eps2。
   fill_y = 1 なら y 方向に一様 (1D 線格子)。xe / ye は commonEdges() の境界。
   cov が空でなければ形状の層: セル (j, i) の eps1 の面積割合 cov[j·nx + i] で
   eps1 と eps2 を混ぜる (fill / fill_y は使わない)。
   eps は (y セル行 × x セル列) */
Layer makeLayer(const rcwalayer_t &l, scalex e1, scalex e2,
                const std::vector<double> &xe, const std::vector<double> &ye,
                const std::vector<double> &cov)
{
	const double px = xe.back(), py = ye.back();
	Eigen::VectorXs cx(xe.size()), cy(ye.size());
	for (size_t i = 0; i < xe.size(); i++) cx[i] = xe[i];
	for (size_t j = 0; j < ye.size(); j++) cy[j] = ye[j];
	Eigen::MatrixXcs eps(ye.size() - 1, xe.size() - 1);
	for (int j = 0; j < eps.rows(); j++) {
		const double yc = 0.5 * (ye[j] + ye[j + 1]);
		for (int i = 0; i < eps.cols(); i++) {
			if (!cov.empty()) {
				const double f = cov[(size_t)j * eps.cols() + i];
				eps(j, i) = (f >= 1.0) ? e1 : (f <= 0.0) ? e2 : f * e1 + (1.0 - f) * e2;
				continue;
			}
			const double xc = 0.5 * (xe[i] + xe[i + 1]);
			const bool in1 = (xc < l.fill * px) && (yc < l.fill_y * py);
			eps(j, i) = in1 ? e1 : e2;
		}
	}
	return Layer(cx, cy, eps);
}

/* (層 n, side) に有効な分散 (ae ≠ 0 の極) があるか */
bool hasDispersion(int n, int side)
{
	for (int p = 0; p < NRcwaPole; p++) {
		const rcwapole_t &q = RcwaPole[p];
		if ((q.layer == n) && (q.side == side) && (q.ae != 0.0)) return true;
	}
	return false;
}

/* 層 n の eps1 (side=1) / eps2 (side=2) の角周波数 omega [rad/s] での値。
   分散が指定されていれば Lorentz 式 (rcwa/RCWADriver.cpp の epsAt と同じ):
     eps = einf + Σ ae² / (ce² − ω² − i·be·ω)   (exp(-iωt) で be > 0 が損失)
   einf は最後に書いた行の値、ae = 0 の行は極として数えない。 */
scalex layerEps(int n, int side, double omega)
{
	const rcwalayer_t &l = RcwaLayer[n];
	if (!hasDispersion(n, side)) {
		return (side == 1) ? scalex(l.eps1, l.eps1i) : scalex(l.eps2, l.eps2i);
	}
	double einf = 0.0;
	for (int p = 0; p < NRcwaPole; p++) {
		const rcwapole_t &q = RcwaPole[p];
		if ((q.layer == n) && (q.side == side)) einf = q.einf;
	}
	scalex e(einf, 0.0);
	for (int p = 0; p < NRcwaPole; p++) {
		const rcwapole_t &q = RcwaPole[p];
		if ((q.layer != n) || (q.side != side) || (q.ae == 0.0)) continue;
		e += scalex(q.ae * q.ae, 0.0) / scalex(q.ce * q.ce - omega * omega, -q.be * omega);
	}
	return e;
}

/* 層が無損失か。静的な値は虚部ゼロ、分散は全極 be = 0 (Drude の衝突なし等) */
bool isLossless(int n)
{
	for (int side = 1; side <= 2; side++) {
		if (hasDispersion(n, side)) {
			for (int p = 0; p < NRcwaPole; p++) {
				const rcwapole_t &q = RcwaPole[p];
				if ((q.layer == n) && (q.side == side) && (q.ae != 0.0) && (q.be != 0.0))
					return false;
			}
		} else {
			const double im = (side == 1) ? RcwaLayer[n].eps1i : RcwaLayer[n].eps2i;
			if (im != 0.0) return false;
		}
	}
	return true;
}

} // namespace

extern "C" int rcwa_run(FILE *fp_log)
{
	char str[BUFSIZ];

	if ((NRcwaLayer < 2) || (RcwaPeriod <= 0) || (NFreq1 < 1)) {
		printf("%s\n", "*** invalid rcwa setup");
		return 1;
	}

	if (NRcwaHarmonicsY > 0) {
		sprintf(str, "RCWA : 2D Nx=%d Ny=%d (orders %dx%d), period=%.4e x %.4e[m],"
			" %d layers, %d frequencies",
			NRcwaHarmonics, NRcwaHarmonicsY, 2 * NRcwaHarmonics + 1,
			2 * NRcwaHarmonicsY + 1, RcwaPeriod, RcwaPeriodY, NRcwaLayer, NFreq1);
	} else {
		sprintf(str, "RCWA : N=%d (order %d), period=%.4e[m], %d layers, %d frequencies",
			NRcwaHarmonics, 2 * NRcwaHarmonics + 1, RcwaPeriod, NRcwaLayer, NFreq1);
	}
	monitor1(fp_log, str);
	sprintf(str, "RCWA : incidence theta=%.4g[deg] phi=%.4g[deg]", RcwaTheta, RcwaPhi);
	monitor1(fp_log, str);

	/* 損失層があると R+T<1 が正常なので、エネルギー保存の警告を切り替える */
	bool lossless = true;
	int ndisp = 0;
	for (int n = 0; n < NRcwaLayer; n++) {
		if (!isLossless(n)) lossless = false;
		ndisp += hasDispersion(n, 1) + hasDispersion(n, 2);
	}
	if (ndisp > 0) {
		sprintf(str, "RCWA : dispersive (Lorentz) materials : %d (layer, eps1/eps2) pairs", ndisp);
		monitor1(fp_log, str);
	}

	const double thetaRad = RcwaTheta * M_PI / 180.0;
	const double phiRad   = RcwaPhi   * M_PI / 180.0;

	/* 入射 E 場の横 (xy) 成分。単位振幅 (|E_inc_3D|²=1) の直交基底:
	     TM (p): 入射面内     → ( cosθ·cosφ,  cosθ·sinφ)
	     TE (s): 入射面に直交 → (−sinφ,       cosφ)
	   法線入射では両者が縮退するので x/y 方向をそのまま使う。
	   ここは rcwa/RCWADriver.cpp と同一でなければならない。 */
	double tmX, tmY, teX, teY;
	if (std::fabs(std::sin(thetaRad)) < 1e-9) {
		tmX = 1.0; tmY = 0.0;
		teX = 0.0; teY = 1.0;
	} else {
		tmX = std::cos(thetaRad) * std::cos(phiRad);
		tmY = std::cos(thetaRad) * std::sin(phiRad);
		teX = -std::sin(phiRad);
		teY =  std::cos(phiRad);
	}


	const std::vector<double> xedges = commonEdges(RcwaPeriod, false);
	const std::vector<double> yedges = commonEdges(RcwaPeriodY, true);

	/* 形状の層の占有率 (周波数によらないので先に 1 回だけ求める) */
	std::vector<std::vector<double>> coverage(NRcwaLayer);
	if (NRcwaShape > 0) {
		int nshaped = 0;
		for (int n = 0; n < NRcwaLayer; n++) {
			std::vector<RcwaEllipse> shapes;
			for (int p = 0; p < NRcwaShape; p++) {
				const rcwashape_t &q = RcwaShape[p];
				if (q.layer != n) continue;
				RcwaEllipse e;
				e.cx = q.cx; e.cy = q.cy; e.rx = q.rx; e.ry = q.ry;
				e.rect = (q.type == RCWA_SHAPE_RECT);
				e.angle = q.angle;
				shapes.push_back(e);
			}
			if (shapes.empty()) continue;
			coverage[n] = ellipseCoverage(shapes, xedges, yedges, RcwaPeriod, RcwaPeriodY);
			nshaped++;
		}
		char raster[64] = "exact edges";   /* 矩形だけなら等分の格子は足さない */
		if (hasRasterShape()) sprintf(raster, "raster %dx%d", RcwaRaster, RcwaRaster);
		sprintf(str, "RCWA : shaped layers : %d (%d shapes, %s, grid %dx%d cells)",
			nshaped, NRcwaShape, raster,
			(int)xedges.size() - 1, (int)yedges.size() - 1);
		monitor1(fp_log, str);
	}

	std::vector<int> stack(NRcwaLayer);
	std::vector<scalar> thickness(NRcwaLayer);
	for (int n = 0; n < NRcwaLayer; n++) {
		stack[n] = n;
		/* 先頭/末尾は半無限層: 厚さは位相に使われない */
		thickness[n] = ((n == 0) || (n == NRcwaLayer - 1))
			? 0.0 : RcwaLayer[n].thickness;
	}

	const char csvname[] = "rcwa_efficiency.csv";
	FILE *csv = fopen(csvname, "w");
	if (csv == NULL) {
		printf("*** file %s open error.\n", csvname);
		return 1;
	}
	fprintf(csv, "frequency[Hz],lambda[m],R_TE,T_TE,R_TM,T_TM\n");

	/* 回折次数ごとの効率。rcwa_efficiency.csv (GUI が読む 6 列) は変えずに
	   別ファイルに出す。入射側か透過側のどちらかで伝搬する次数だけを 1 行ずつ書く
	   (伝搬しない側の効率は 0)。
	   次数 (m, n) は RCWASolver の並び k = (2Ny+1)·(m+Nx) + (n+Ny) */
	const char ordname[] = "rcwa_orders.csv";
	FILE *ord = fopen(ordname, "w");
	if (ord == NULL) {
		printf("*** file %s open error.\n", ordname);
		fclose(csv);
		return 1;
	}
	fprintf(ord, "frequency[Hz],lambda[m],pol,m,n,R,T\n");
	/* 回折次数ごとの複素電場振幅 (位相つき)。入射は 3D 振幅 1、位相の基準は
	   反射が最初の界面・透過が最後の界面での xy 原点。時間規約 exp(-iwt) なので
	   進むほど位相は増える。書く次数は rcwa_orders.csv と同じ */
	const char ampname[] = "rcwa_amplitudes.csv";
	FILE *amp = fopen(ampname, "w");
	if (amp == NULL) {
		printf("*** file %s open error.\n", ampname);
		fclose(csv);
		fclose(ord);
		return 1;
	}
	fprintf(amp, "frequency[Hz],lambda[m],pol,m,n,"
		"rx_re,rx_im,ry_re,ry_im,rz_re,rz_im,"
		"tx_re,tx_im,ty_re,ty_im,tz_re,tz_im\n");
	const int nOrdX = 2 * NRcwaHarmonics + 1;
	const int nOrdY = 2 * NRcwaHarmonicsY + 1;
	const size_t nOrd = (size_t)nOrdX * (size_t)nOrdY;
	/* HDF5 用 [npol][nfreq][nx][ny] */
	std::vector<double> ordR(2 * (size_t)NFreq1 * nOrd, 0.0);
	std::vector<double> ordT(2 * (size_t)NFreq1 * nOrd, 0.0);

	/* HDF5 出力用に全点を溜める (CSV は従来どおり逐次書き出す)。
	   レイアウトは [npol][nfreq] の行優先: 先に TE の全周波数、次に TM。 */
	std::vector<rcwa_spectrum_row_t> spectrum(2 * (size_t)NFreq1);
	int nwritten = 0;

	int ierr = 0;
	for (int ifreq = 0; ifreq < NFreq1; ifreq++) {
		const double freq = Freq1[ifreq];
		if (freq <= 0) {
			printf("%s\n", "*** invalid frequency1 data");
			ierr = 1;
			break;
		}
		const double lambda = C0 / freq;
		const double k0 = 2.0 * M_PI / lambda;
		const double omega = 2.0 * M_PI * freq;

		/* 入射側半無限層の屈折率 (Bloch 波数に使う)。両端は均質前提なので eps1 を見る。
		   複素平方根の実部を取ることで eps<1 (プラズマ等) にも対応する。
		   分散があると周波数ごとに変わるので、ここで求める。 */
		const scalex eps_inc = layerEps(0, 1, omega);
		const double n_inc = std::max(std::sqrt(eps_inc).real(), 1e-6);
		if (ndisp > 0) {
			static bool warned = false;
			const scalex eps_trn = layerEps(NRcwaLayer - 1, 1, omega);
			if (!warned && ((eps_inc.imag() > 1e-6 * std::fabs(eps_inc.real())) ||
			                (eps_trn.imag() > 1e-6 * std::fabs(eps_trn.real())))) {
				sprintf(str, "*** warning : a semi-infinite layer is lossy at f=%.4e[Hz];"
					" R/T normalization assumes lossless outer media", freq);
				monitor1(fp_log, str);
				warned = true;
			}
		}

		/* 層の固有値問題は波長依存のため周波数毎に解き直す */
		RCWASolver solver(NRcwaHarmonics, NRcwaHarmonicsY);
		solver.disablePML();
		for (int n = 0; n < NRcwaLayer; n++) {
			solver.addLayer(makeLayer(RcwaLayer[n], layerEps(n, 1, omega),
			                          layerEps(n, 2, omega), xedges, yedges, coverage[n]));
		}
		/* 斜め入射の Bloch 波数。solve() より前に設定する必要がある */
		const double kx0 = k0 * n_inc * std::sin(thetaRad) * std::cos(phiRad);
		const double ky0 = k0 * n_inc * std::sin(thetaRad) * std::sin(phiRad);
		solver.setBlochWavevector(kx0, ky0);
		/* 鏡像対称なら偶奇の組に分けて解く (数倍〜数十倍速い)。無ければ従来どおり */
		Eigen::Matrix<scalex, 2, Eigen::Dynamic> incident(2, 2);
		incident << teX, tmX, teY, tmY;
		Eigen::MatrixXcs rxy, txy;
		const bool mirrored = solver.solveByMirrorSymmetry(lambda, stack, thickness,
		                                                   incident, rxy, txy);
		if (!mirrored) solver.solve(lambda, stack, thickness);
		if (ifreq == 0) {
			sprintf(str, "RCWA : mirror symmetry : %s", mirrored ? "used" : "none");
			monitor1(fp_log, str);
		}

		/* 次数 (m, n) が入射側 / 透過側の半無限媒質で伝搬するか (格子方程式)。
		   エバネッセント次数の効率は解析的には 0 だが、複素平方根の実装によっては
		   Re(kz) に丸め誤差が残り 1e-33 程度の値になる (macOS の libc++ で実測)。
		   「値が 0 か」では判定できないので、伝搬条件で判定して 0 に揃える。 */
		const double kr2 = k0 * k0 * eps_inc.real();
		const double kt2 = k0 * k0 * layerEps(NRcwaLayer - 1, 1, omega).real();
		std::vector<char> propR(nOrd), propT(nOrd);
		for (size_t k = 0; k < nOrd; k++) {
			const int m = (int)(k / (size_t)nOrdY) - NRcwaHarmonics;
			const int n = (int)(k % (size_t)nOrdY) - NRcwaHarmonicsY;
			const double kx = kx0 + 2.0 * M_PI * m / RcwaPeriod;
			const double ky = ky0 + 2.0 * M_PI * n / RcwaPeriodY;
			const double kt = kx * kx + ky * ky;
			propR[k] = (kt < kr2);
			propT[k] = (kt < kt2);
		}

		/* 法線入射では TE = E//y (格子溝方向)、TM = E//x に退化する */
		double R[2], T[2];
		Eigen::VectorXcs rAmp[2], tAmp[2];
		for (int pol = 0; pol < 2; pol++) {
			const double px = (pol == 0) ? teX : tmX;
			const double py = (pol == 0) ? teY : tmY;
			Eigen::VectorXs REF, TRN;
			if (mirrored) {
				solver.planeWaveEfficiency(rxy.col(pol), txy.col(pol), 0, NRcwaLayer - 1,
				                           k0, REF, TRN, &rAmp[pol], &tAmp[pol]);
			} else {
				Eigen::VectorXcs cInc;
				solver.generateHorizontalPlaneWave(px, py, 0, cInc);
				solver.scatterPlaneWave(cInc, 0, NRcwaLayer - 1, k0, REF, TRN,
				                        &rAmp[pol], &tAmp[pol]);
			}
			R[pol] = REF.sum();
			T[pol] = TRN.sum();
			if (((size_t)REF.size() == nOrd) && ((size_t)TRN.size() == nOrd)) {
				const size_t base = ((size_t)pol * (size_t)NFreq1 + (size_t)ifreq) * nOrd;
				for (size_t k = 0; k < nOrd; k++) {
					ordR[base + k] = propR[k] ? REF((Eigen::Index)k) : 0.0;
					ordT[base + k] = propT[k] ? TRN((Eigen::Index)k) : 0.0;
				}
			}
		}

		for (int pol = 0; pol < 2; pol++) {
			const size_t base = ((size_t)pol * (size_t)NFreq1 + (size_t)ifreq) * nOrd;
			for (size_t k = 0; k < nOrd; k++) {
				if (!propR[k] && !propT[k]) continue;
				const int m = (int)(k / (size_t)nOrdY) - NRcwaHarmonics;
				const int n = (int)(k % (size_t)nOrdY) - NRcwaHarmonicsY;
				fprintf(ord, "%.8e,%.8e,%s,%d,%d,%.8e,%.8e\n", freq, lambda,
					(pol == 0) ? "TE" : "TM", m, n, ordR[base + k], ordT[base + k]);
				if ((rAmp[pol].size() != (Eigen::Index)(3 * nOrd)) ||
				    (tAmp[pol].size() != (Eigen::Index)(3 * nOrd))) continue;
				fprintf(amp, "%.8e,%.8e,%s,%d,%d", freq, lambda,
					(pol == 0) ? "TE" : "TM", m, n);
				/* 伝搬しない側は効率と同じく 0 */
				for (int c = 0; c < 3; c++) {
					const scalex v = propR[k] ? rAmp[pol]((Eigen::Index)(c * nOrd + k)) : scalex(0);
					fprintf(amp, ",%.8e,%.8e", (double)v.real(), (double)v.imag());
				}
				for (int c = 0; c < 3; c++) {
					const scalex v = propT[k] ? tAmp[pol]((Eigen::Index)(c * nOrd + k)) : scalex(0);
					fprintf(amp, ",%.8e,%.8e", (double)v.real(), (double)v.imag());
				}
				fprintf(amp, "\n");
			}
		}

		fprintf(csv, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
			freq, lambda, R[0], T[0], R[1], T[1]);

		for (int pol = 0; pol < 2; pol++) {
			rcwa_spectrum_row_t &row =
				spectrum[(size_t)pol * (size_t)NFreq1 + (size_t)ifreq];
			row.frequency = freq;
			row.lambda    = lambda;
			row.R = R[pol];
			row.T = T[pol];
			row.A = 1.0 - R[pol] - T[pol];
		}
		nwritten++;

		sprintf(str, "  f=%.4e[Hz] lambda=%.4e[m] R/T(TE)=%.5f/%.5f R/T(TM)=%.5f/%.5f",
			freq, lambda, R[0], T[0], R[1], T[1]);
		monitor1(fp_log, str);

		/* 無損失入力に対するエネルギー保存の破れは実装異常。
		   損失層があると R+T<1 が正常なので、その場合は R+T>1 (利得) のみ疑う。 */
		for (int pol = 0; pol < 2; pol++) {
			const double sum = R[pol] + T[pol];
			if (lossless) {
				if (std::fabs(sum - 1.0) > 1e-3) {
					sprintf(str, "*** warning : R+T=%.6f (energy not conserved)", sum);
					monitor1(fp_log, str);
				}
			} else if (sum > 1.0 + 1e-3) {
				sprintf(str, "*** warning : R+T=%.6f > 1 with lossy layers"
					" (check the sign of the eps imaginary part)", sum);
				monitor1(fp_log, str);
			}
		}
	}

	fclose(csv);
	fclose(ord);
	fclose(amp);

	if (!ierr) {
		sprintf(str, "output : %s, %s, %s", csvname, ordname, ampname);
		monitor1(fp_log, str);

		/* GUI 表示用の HDF5。CSV と並行して出力する (既存の流れは変えない)。
		   書けなくても計算結果は CSV にあるので致命的にはしない。 */
		const char h5name[] = "time_series_data.h5";
		rcwa_meta_t meta;
		meta.title      = Title;
		meta.nharmonics   = NRcwaHarmonics;
		meta.period       = RcwaPeriod;
		meta.nharmonics_y = NRcwaHarmonicsY;
		meta.period_y     = (NRcwaHarmonicsY > 0) ? RcwaPeriodY : 0.0;
		meta.nlayer     = NRcwaLayer;
		meta.theta      = RcwaTheta;
		meta.phi        = RcwaPhi;
		const char *pol_labels[2] = { "TE", "TM" };
		/* 途中で break した場合に備え、実際に埋まった点数だけ詰め直す */
		if (nwritten < NFreq1) {
			for (int i = 0; i < nwritten; i++)
				spectrum[(size_t)nwritten + (size_t)i] =
					spectrum[(size_t)NFreq1 + (size_t)i];
		}
		if ((rcwa_write_hdf5(h5name, &meta, spectrum.data(),
		                     2, nwritten, pol_labels) == 0) &&
		    (rcwa_write_hdf5_orders(h5name, 2, nwritten, nOrdX, nOrdY,
		                            ordR.data(), ordT.data()) == 0)) {
			sprintf(str, "output : %s", h5name);
		} else {
			sprintf(str, "*** warning : %s write failed (CSV is still valid)", h5name);
		}
		monitor1(fp_log, str);
	}

	return ierr;
}
