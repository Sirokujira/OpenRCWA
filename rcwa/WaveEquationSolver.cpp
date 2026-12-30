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

void WaveEquationSolver::uniformModes(
    scalar lambda, scalex eps, scalex mu,
    const Eigen::VectorXcs& Kx, const Eigen::VectorXcs& Ky,
    Eigen::VectorXcs& keff, Eigen::VectorXcs h[4])
{
    const Eigen::Index n = Kx.size();
    const scalar k0 = 2 * Pi / lambda, k02 = k0 * k0;
    typedef Eigen::Array<scalex, Eigen::Dynamic, 1> ArrayXcs;
    const ArrayXcs kx = Kx.array(), ky = Ky.array();

    // 次数ごとに PQ = k0² kz²
    ArrayXcs kz2 = scalex(k02) * eps * mu - kx * kx - ky * ky;
    for (Eigen::Index i = 0; i < n; ++i)
        kz2(i) = nonZeroKz2(kz2(i), k0, eps * mu);

    keff = (scalex(k02) * kz2).matrix().unaryExpr(GammaSqrtOp());
    const ArrayXcs inv = (keff.array() * mu).inverse();

    // E は次数ごとの Ex と Ey、H = Q E / keff (Q は Layer::waveEqnCoeff と同じ)。
    // k0² ε μ は kz² + kx² + ky² で書く。k0² ε μ − kx² を直接引くと、kz² を
    // 置き換えた次数で 0 になり、H が特異になる
    h[0] = (-kx * ky * inv).matrix();
    h[1] = (-(kz2 + ky * ky) * inv).matrix();
    h[2] = ((kz2 + kx * kx) * inv).matrix();
    h[3] = (kx * ky * inv).matrix();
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
    VectorXcs k, h[4];
    uniformModes(lambda, eps, mu, Kx.diagonal(), Ky.diagonal(), k, h);
    keff.resize(2*n);
    keff << k, k;
    eigvecE.setIdentity(2*n, 2*n);
    eigvecH.setZero(2*n, 2*n);
    eigvecH.topLeftCorner(n, n).diagonal() = h[0];
    eigvecH.topRightCorner(n, n).diagonal() = h[1];
    eigvecH.bottomLeftCorner(n, n).diagonal() = h[2];
    eigvecH.bottomRightCorner(n, n).diagonal() = h[3];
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
