// MirrorSymmetry.cpp — 鏡像対称な構造を偶奇の組に分けて解く。
//
// 全層が共通の鏡像面 y = yc を持ち ky0 = 0 なら、次数 (m, n) と (m, −n) の和と差は
// 混ざらない。電場の Ex が y について偶なら Ey は奇、Hx は奇、Hy は偶 (またはすべて
// 逆) になるので、大きさ N = 2(2Nx+1)(2Ny+1) の問題は N/2 の 2 組に分かれる。
// x についても kx0 = 0 なら同じで、2 軸あれば N/4 の 4 組になり、平面波 (0 次だけの
// 入射) はそのうち 2 組しか励起しない。打ち切った次数の集合は n → −n で変わらないので、
// 分けることによる近似は無い (丸め誤差だけ)。
//
// 組の基底は、鏡像面を原点にした次数の (e_n ± e_−n)/√2。Fourier 行列をこの基底で
// 小さくしてから、Layer::waveEqnCoeff と同じ P, Q を作る。
#include <algorithm>
#include <cmath>
#include <vector>

#include <Eigen/Dense>
#include <Eigen/Sparse>

#include "FourierSolver2D.h"
#include "Layer.h"
#include "RCWASolver.h"
#include "WaveEquationSolver.h"

using namespace Eigen;

namespace {

typedef SparseMatrix<scalex> SparseXcs;

struct Axis
{
	int size = 1;            // 次数の個数 (2N+1)
	bool mirror = false;     // 鏡像対称を使う
	VectorXcs phase;         // 原点を鏡像面へ移す位相
};

// セル境界 x を中心 c で折り返したときのセルの対応。合わなければ空
std::vector<int> mirroredCells(const VectorXs& x, scalar c)
{
	const int n = static_cast<int>(x.size()) - 1;
	const scalar L = x(n) - x(0), tol = 1e-9 * L;
	std::vector<int> cell(n);
	for (int i = 0; i < n; ++i)
	{
		// セル i の両端は、折り返すと順序が逆になる
		scalar a = 2 * c - x(i + 1);
		a -= L * std::floor((a - x(0) + tol) / L);
		const int j = static_cast<int>(std::lower_bound(x.data(), x.data() + n, a - tol) - x.data());
		if (j >= n || std::abs(x(j) - a) > tol
			|| std::abs((x(j + 1) - x(j)) - (x(i + 1) - x(i))) > tol) return {};
		cell[i] = j;
	}
	return cell;
}

// 全層に共通の鏡像面を探す。alongX なら x = c、そうでなければ y = c
bool findMirror(const std::vector<const Layer*>& layers, bool alongX, scalar& center)
{
	auto coord = [alongX](const Layer* l) -> const VectorXs& {
		return alongX ? l->coordX() : l->coordY(); };
	const VectorXs& x = coord(layers[0]);
	for (const Layer* l : layers)
		if (coord(l).size() != x.size() || coord(l) != x) return false;

	const int n = static_cast<int>(x.size()) - 1;
	// 面は境界 x(0) をどれかの境界 x(k) へ写すので、候補は中点だけでよい
	for (int k = 0; k < n; ++k)
	{
		const scalar c = 0.5 * (x(0) + x(k));
		const std::vector<int> cell = mirroredCells(x, c);
		if (cell.empty()) continue;
		bool same = true;
		for (const Layer* l : layers)
		{
			const MatrixXcs& e = l->eps();
			const scalar tol = 1e-11 * e.cwiseAbs().maxCoeff();
			for (int i = 0; i < n && same; ++i)
			{
				if (cell[i] < i) continue;
				same = alongX ? (e.col(i) - e.col(cell[i])).cwiseAbs().maxCoeff() <= tol
				              : (e.row(i) - e.row(cell[i])).cwiseAbs().maxCoeff() <= tol;
			}
			if (!same) break;
		}
		if (same) { center = c; return true; }
	}
	return false;
}

// 1 軸の基底ベクトル (次数の番号と係数)。parity = +1 偶、−1 奇
std::vector<std::vector<std::pair<int, scalex>>> axisBasis(const Axis& a, int parity)
{
	std::vector<std::vector<std::pair<int, scalex>>> out;
	if (!a.mirror)
	{
		for (int i = 0; i < a.size; ++i) out.push_back({ { i, scalex(1) } });
		return out;
	}
	const int zero = (a.size - 1) / 2;
	const scalar s = std::sqrt(scalar(0.5));
	if (parity > 0) out.push_back({ { zero, a.phase(zero) } });
	for (int n = 1; n <= zero; ++n)
		out.push_back({ { zero + n, s * a.phase(zero + n) },
		                { zero - n, scalar(parity) * s * a.phase(zero - n) } });
	return out;
}

// 2 軸の基底 (行 = 次数 ny·i + j)
SparseXcs basis(const Axis& ax, const Axis& ay, int px, int py)
{
	const auto bx = axisBasis(ax, px), by = axisBasis(ay, py);
	std::vector<Triplet<scalex>> t;
	int col = 0;
	for (const auto& u : bx)
		for (const auto& v : by)
		{
			for (const auto& p : u)
				for (const auto& q : v)
					t.emplace_back(ay.size * p.first + q.first, col, p.second * q.second);
			++col;
		}
	SparseXcs V(ax.size * ay.size, static_cast<int>(bx.size() * by.size()));
	V.setFromTriplets(t.begin(), t.end());
	return V;
}

MatrixXcs reduce(const SparseXcs& U, const MatrixXcs& A)
{
	const MatrixXcs AU = A * U;
	return U.adjoint() * AU;
}

SparseXcs reduceDiagonal(const SparseXcs& U, const VectorXcs& d, const SparseXcs& V)
{
	// 空の組 (1 次元格子の奇の側)。大きさ 0 の疎行列の積は Eigen が領域外を触る
	if (U.cols() == 0 || V.cols() == 0) return SparseXcs(U.cols(), V.cols());
	const SparseXcs dV = d.asDiagonal() * V;
	return (SparseXcs(U.adjoint()) * dV).pruned();
}

// [[a, b], [c, d]]
SparseXcs blocks(const SparseXcs& a, const SparseXcs& b, const SparseXcs& c, const SparseXcs& d)
{
	std::vector<Triplet<scalex>> t;
	auto put = [&t](const SparseXcs& m, int row, int col) {
		for (int k = 0; k < m.outerSize(); ++k)
			for (SparseXcs::InnerIterator it(m, k); it; ++it)
				t.emplace_back(row + static_cast<int>(it.row()), col + static_cast<int>(it.col()), it.value());
	};
	put(a, 0, 0);
	put(b, 0, static_cast<int>(a.cols()));
	put(c, static_cast<int>(a.rows()), 0);
	put(d, static_cast<int>(a.rows()), static_cast<int>(a.cols()));
	SparseXcs m(a.rows() + c.rows(), a.cols() + b.cols());
	m.setFromTriplets(t.begin(), t.end());
	return m;
}

// 1 つの組での層の解。一様な層では E は単位行列、H は疎行列
struct Modes
{
	bool uniform = false;
	MatrixXcs E, H;
	SparseXcs sparseH, inverseH;     // inverseH は使えるときだけ (空 = 分解する)
	VectorXcs gamma;

	MatrixXcs solveE(const Modes& o) const
	{
		const Index n = gamma.size();
		const MatrixXcs rhs = o.uniform ? MatrixXcs(MatrixXcs::Identity(n, n)) : o.E;
		return uniform ? rhs : MatrixXcs(CompleteOrthogonalDecomposition<MatrixXcs>(E).solve(rhs));
	}
	MatrixXcs solveH(const Modes& o) const
	{
		const MatrixXcs rhs = o.uniform ? MatrixXcs(o.sparseH) : o.H;
		if (inverseH.size() > 0) return inverseH * rhs;
		return CompleteOrthogonalDecomposition<MatrixXcs>(uniform ? MatrixXcs(sparseH) : H).solve(rhs);
	}
	MatrixXcs harmonics(const MatrixXcs& c) const { return uniform ? c : MatrixXcs(E * c); }
};

// 層の Fourier 行列 (Layer::waveEqnCoeff と同じ規則)。組によらないので 1 回だけ作る
struct FourierBlocks { MatrixXcs e11, e22, e33; };

} // namespace

bool RCWASolver::solveByMirrorSymmetry(
	scalar lambda,
	const std::vector<int>& layerStack,
	const std::vector<scalar>& thickness,
	const Eigen::Matrix<scalex, 2, Eigen::Dynamic>& incident,
	Eigen::MatrixXcs& rxy,
	Eigen::MatrixXcs& txy)
{
	const int nL = static_cast<int>(layerStack.size());
	if (enablePML_ || nL < 2 || layers_.empty()) return false;
	std::vector<const Layer*> layers;
	for (const auto& l : layers_)
	{
		if (l->isMagnetic()) return false;
		layers.push_back(l.get());
	}

	const scalar k0 = 2 * Pi / lambda;
	Axis ax, ay;
	ax.size = nx_;
	ay.size = ny_;
	scalar cx = 0, cy = 0;
	// φ = 180° などで残る丸め誤差 (1e-16·k0) は 0 とみなす
	ax.mirror = std::abs(kx0_) < 1e-12 * k0 && findMirror(layers, true, cx);
	ay.mirror = std::abs(ky0_) < 1e-12 * k0 && findMirror(layers, false, cy);
	if (!ax.mirror && !ay.mirror) return false;

	const int n0 = nx_ * ny_;
	evaluateKMatrices(nx_, ny_);
	VectorXcs kx = Kx_, ky = Ky_;
	auto center = [](Axis& a, scalar L, scalar c) {
		a.phase.resize(a.size);
		for (int i = 0; i < a.size; ++i)
			a.phase(i) = std::exp(scalex(0, -2 * Pi * (i - (a.size - 1) / 2) * c / L));
	};
	center(ax, Lx_, cx);
	center(ay, Ly_, cy);
	// 上で 0 とみなした分を消し、±n の波数をちょうど対称にする
	if (ax.mirror) kx.array() -= kx0_;
	if (ay.mirror) ky.array() -= ky0_;

	std::vector<bool> uniform(layers.size());
	std::vector<FourierBlocks> fourier(layers.size());
	for (size_t i = 0; i < layers.size(); ++i)
	{
		const MatrixXcs& e = layers[i]->eps();
		uniform[i] = (e.array() == e(0, 0)).all();
		if (uniform[i]) continue;
		FourierSolver2D f(layers[i]->coordX(), layers[i]->coordY());
		f.solve(e, nx_, ny_, DiscontinuousX, fourier[i].e11);
		f.solve(e, nx_, ny_, DiscontinuousY, fourier[i].e22);
		f.solve(e, nx_, ny_, ContinuousXY, fourier[i].e33);
	}

	const int nInc = static_cast<int>(incident.cols());
	MatrixXcs source = MatrixXcs::Zero(2 * n0, nInc);
	const int zeroOrder = ny_ * ((nx_ - 1) / 2) + (ny_ - 1) / 2;
	source.row(zeroOrder) = incident.row(0);
	source.row(n0 + zeroOrder) = incident.row(1);
	rxy = MatrixXcs::Zero(2 * n0, nInc);
	txy = MatrixXcs::Zero(2 * n0, nInc);

	const scalex k02 = scalex(k0 * k0);
	WaveEquationSolver wave;

	// px, py = Ex の偶奇。使わない軸は 1 通りだけ
	for (int px = 1; px >= (ax.mirror ? -1 : 1); px -= 2)
	for (int py = 1; py >= (ay.mirror ? -1 : 1); py -= 2)
	{
		// Ey は両軸とも Ex の逆、Hx は Ey、Hy は Ex と同じ。Ez は x だけ逆
		const SparseXcs Vx = basis(ax, ay, px, py), Vy = basis(ax, ay, -px, -py),
			Vz = basis(ax, ay, -px, py);
		const Index a = Vx.cols(), b = Vy.cols(), n = a + b;
		if (n == 0) continue;

		MatrixXcs s(n, nInc);
		s.topRows(a) = Vx.adjoint() * source.topRows(n0);
		s.bottomRows(b) = Vy.adjoint() * source.bottomRows(n0);
		// 励起されない組は解かない (丸め誤差で残る成分も含む)
		if (s.norm() <= 1e-14 * source.norm()) continue;

		const SparseXcs KxZH = reduceDiagonal(Vz, kx, Vx), KyZH = reduceDiagonal(Vz, ky, Vy);
		std::vector<Modes> modes(layers.size());
		for (size_t i = 0; i < layers.size(); ++i)
		{
			Modes& m = modes[i];
			m.uniform = uniform[i];
			if (m.uniform)
			{
				const scalex eps = layers[i]->eps()(0, 0);
				VectorXcs keff, h[4];
				WaveEquationSolver::uniformModes(lambda, eps, scalex(1), kx, ky, keff, h);
				m.sparseH = blocks(reduceDiagonal(Vy, h[0], Vx), reduceDiagonal(Vy, h[1], Vy),
				                   reduceDiagonal(Vx, h[2], Vx), reduceDiagonal(Vx, h[3], Vy));
				// H の 2 乗は −ε (Layer::solve と同じ。0 に近い ε では使えない)
				if (std::abs(eps) > 1e-3)
					m.inverseH = scalex(-1) / eps
						* blocks(reduceDiagonal(Vx, h[0], Vy), reduceDiagonal(Vx, h[1], Vx),
						         reduceDiagonal(Vy, h[2], Vy), reduceDiagonal(Vy, h[3], Vx));
				m.gamma.resize(n);
				m.gamma.head(a) = VectorXcs(MatrixXcs(reduceDiagonal(Vx, keff, Vx)).diagonal()) / k0;
				m.gamma.tail(b) = VectorXcs(MatrixXcs(reduceDiagonal(Vy, keff, Vy)).diagonal()) / k0;
				continue;
			}

			// P: H → E、Q: E → H。並びは E = [Ex; Ey]、H = [Hx; Hy]
			MatrixXcs P = MatrixXcs::Zero(n, n), Q(n, n), PQ;
			if (Vz.cols() > 0)      // 1 次元格子では Ez の無い組がある
			{
				const MatrixXcs e33 = reduce(Vz, fourier[i].e33);
				BDCSVD<MatrixXcs> svd(e33, ComputeThinU | ComputeThinV);
				const MatrixXcs F1h = svd.solve(MatrixXcs(KxZH)), F2h = svd.solve(MatrixXcs(KyZH));
				const SparseXcs KxE = KxZH.adjoint(), KyE = KyZH.adjoint();
				P.topLeftCorner(a, b) = KxE * F2h;
				P.topRightCorner(a, a) = -(KxE * F1h);
				P.bottomLeftCorner(b, b) = KyE * F2h;
				P.bottomRightCorner(b, a) = -(KyE * F1h);
			}
			P.topRightCorner(a, a).diagonal().array() += k02;
			P.bottomLeftCorner(b, b).diagonal().array() -= k02;

			const VectorXcs kxy = kx.cwiseProduct(ky);
			Q.topLeftCorner(b, a) = -MatrixXcs(reduceDiagonal(Vy, kxy, Vx));
			Q.topRightCorner(b, b) = MatrixXcs(reduceDiagonal(Vy, kx.cwiseAbs2().cast<scalex>(), Vy))
				- k02 * reduce(Vy, fourier[i].e22);
			Q.bottomLeftCorner(a, a) = k02 * reduce(Vx, fourier[i].e11)
				- MatrixXcs(reduceDiagonal(Vx, ky.cwiseAbs2().cast<scalex>(), Vx));
			Q.bottomRightCorner(a, b) = MatrixXcs(reduceDiagonal(Vx, kxy, Vy));

			wave.solve(lambda, P, Q, PQ, m.E, m.H, m.gamma);
			m.gamma *= 1. / k0;
		}

		// RCWASolver::evaluateScatterMatrix と同じ漸化式。入射は数本なので、透過は
		// 行列を作らずに、上から下へベクトルのまま進める
		MatrixXcs Rud = MatrixXcs::Zero(n, n);
		std::vector<PartialPivLU<MatrixXcs>> lus(nL - 1);
		MatrixXcs c = modes[layerStack[0]].uniform ? s
			: MatrixXcs(CompleteOrthogonalDecomposition<MatrixXcs>(modes[layerStack[0]].E).solve(s));
		MatrixXcs cref;
		auto phase = [&](int index) {
			return VectorXcs((scalex(0, thickness[index]) * modes[layerStack[index]].gamma)
				.array().exp().matrix());
		};
		for (int index = nL - 1; index > 0; --index)
		{
			const Modes& upper = modes[layerStack[index - 1]];
			const Modes& lower = modes[layerStack[index]];
			MatrixXcs F = upper.solveE(lower), G = upper.solveH(lower);
			if (index < nL - 1)
			{
				const VectorXcs phi = phase(index);
				const MatrixXcs wave = phi.asDiagonal() * Rud * phi.asDiagonal();
				F += MatrixXcs(F * wave);
				G -= MatrixXcs(G * wave);
			}
			PartialPivLU<MatrixXcs>& lu = lus[index - 1];
			lu.compute(F + G);
			if (index > 1)
			{
				// Rud = 1 − 2 G (F+G)⁻¹
				const MatrixXcs Gt = G.transpose();
				const MatrixXcs x = lu.transpose().solve(Gt);
				Rud = -2. * x.transpose();
				Rud.diagonal().array() += scalar(1);
			}
			else
				cref = c - 2. * (G * lu.solve(c));
		}
		for (int index = 1; index < nL; ++index)
		{
			c = 2. * MatrixXcs(lus[index - 1].solve(c));
			if (index < nL - 1) c = phase(index).asDiagonal() * c;
		}

		const MatrixXcs r = modes[layerStack[0]].harmonics(cref);
		const MatrixXcs t = modes[layerStack[nL - 1]].harmonics(c);
		rxy.topRows(n0) += Vx * r.topRows(a);
		rxy.bottomRows(n0) += Vy * r.bottomRows(b);
		txy.topRows(n0) += Vx * t.topRows(a);
		txy.bottomRows(n0) += Vy * t.bottomRows(b);
	}
	return true;
}
