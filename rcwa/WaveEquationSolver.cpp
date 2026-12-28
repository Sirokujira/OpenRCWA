#include <algorithm>
#include <cmath>
#include <iostream>
#include "WaveEquationSolver.h"
#include "MKLEigenSolver.hpp"

using namespace std;
using namespace Eigen;

struct GammaSqrtOp
{
    GammaSqrtOp() {} 

    inline const scalex operator() (const scalex& g) const
    {
        scalex gv = sqrt(g);
        if ( gv.imag() < 0 ) gv *= -1.;
        // now gv is at the upper half of the complex plane

        if (abs(gv.imag()) < abs(gv.real()) && gv.real() < 0)
            gv *= -1.;
        return gv;
    }
};

scalex WaveEquationSolver::nonZeroKz2(scalex kz2, scalar k0, scalex epsMu)
{
    const scalar least = 1e-12 * k0 * k0 * std::max(scalar(1), std::abs(epsMu));
    return std::abs(kz2) < least ? scalex(least) : kz2;
}

bool WaveEquationSolver::solveUniform(
    scalar lambda, scalex eps, scalex mu,
    const Eigen::MatrixXcs& Kx, const Eigen::MatrixXcs& Ky,
    Eigen::MatrixXcs& eigvecE, Eigen::MatrixXcs& eigvecH,
    Eigen::VectorXcs& keff) const
{
    // PML があると Kx, Ky は対角でない (PQ も対角でない)
    if (!Kx.isDiagonal(0) || !Ky.isDiagonal(0)) return false;

    const Eigen::Index n = Kx.rows();
    const scalar k0 = 2 * Pi / lambda, k02 = k0 * k0;
    typedef Eigen::Array<scalex, Eigen::Dynamic, 1> ArrayXcs;
    const ArrayXcs kx = Kx.diagonal().array(), ky = Ky.diagonal().array();

    // 次数ごとに PQ = k0² kz²
    ArrayXcs kz2 = scalex(k02) * eps * mu - kx * kx - ky * ky;
    for (Eigen::Index i = 0; i < n; ++i)
        kz2(i) = nonZeroKz2(kz2(i), k0, eps * mu);

    keff.resize(2*n);
    keff.head(n) = (scalex(k02) * kz2).matrix().unaryExpr(GammaSqrtOp());
    keff.tail(n) = keff.head(n);
    const ArrayXcs inv = (keff.head(n).array() * mu).inverse();

    // E は次数ごとの Ex と Ey、H = Q E / keff (Q は Layer::waveEqnCoeff と同じ)。
    // k0² ε μ は kz² + kx² + ky² で書く。k0² ε μ − kx² を直接引くと、kz² を
    // 置き換えた次数で 0 になり、H が特異になる
    eigvecE.setIdentity(2*n, 2*n);
    eigvecH.setZero(2*n, 2*n);
    eigvecH.topLeftCorner(n, n).diagonal() = (-kx * ky * inv).matrix();
    eigvecH.topRightCorner(n, n).diagonal() = (-(kz2 + ky * ky) * inv).matrix();
    eigvecH.bottomLeftCorner(n, n).diagonal() = ((kz2 + kx * kx) * inv).matrix();
    eigvecH.bottomRightCorner(n, n).diagonal() = (kx * ky * inv).matrix();
    return true;
}

void WaveEquationSolver::solve(
    scalar lambda, const Eigen::MatrixXcs& P, const Eigen::MatrixXcs& Q,
    Eigen::MatrixXcs& PQ,
    Eigen::MatrixXcs& eigvecE, Eigen::MatrixXcs& eigvecH, 
    Eigen::VectorXcs& keff) const
{
    PQ = P*Q;
    MKLEigenSolver<MatrixXcs> ces;
    ces.compute(PQ);

    keff = ces.eigenvalues().unaryExpr(GammaSqrtOp());    // eigenvalue square root
    eigvecE = ces.eigenvectors();
    eigvecH = Q * eigvecE * keff.cwiseInverse().asDiagonal();
}
