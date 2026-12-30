#pragma once
#include "defns.h"

class WaveEquationSolver
{
public:
        WaveEquationSolver() {}
    
        void solve(
            scalar lambda,
            const Eigen::MatrixXcs& P, 
            const Eigen::MatrixXcs& Q,
            Eigen::MatrixXcs& PQ,
            Eigen::MatrixXcs& eigvecE,
            Eigen::MatrixXcs& eigvecH,
            Eigen::VectorXcs& keff) const;

        // 波が界面すれすれに出る次数では kz² が 0 か丸め誤差になり、kz で割れない。
        // |kz²| が k0² の 1e-12 倍より小さければその値に置き換える (R/T の変化は 1e-5 以下)。
        // H の固有ベクトルの条件数は k0²/kz² に比例するので、これより小さくすると
        // 界面の行列を解く CompleteOrthogonalDecomposition が階数落ちとみなし、答えが飛ぶ
        static scalex nonZeroKz2(scalex kz2, scalar k0, scalex epsMu);

        // 一様な層 (比誘電率 eps、比透磁率 mu) の解。平面波がそのまま固有モードなので、
        // 固有値計算をせずに式で求める。Kx, Ky が対角でなければ何もせず false
        bool solveUniform(
            scalar lambda, scalex eps, scalex mu,
            const Eigen::MatrixXcs& Kx,
            const Eigen::MatrixXcs& Ky,
            Eigen::MatrixXcs& eigvecE,
            Eigen::MatrixXcs& eigvecH,
            Eigen::VectorXcs& keff) const;

        // 上の式の中身。次数ごと (kx, ky) の keff と、H の固有ベクトルの 2×2
        // h = {HxEx, HxEy, HyEx, HyEy}
        static void uniformModes(
            scalar lambda, scalex eps, scalex mu,
            const Eigen::VectorXcs& kx, const Eigen::VectorXcs& ky,
            Eigen::VectorXcs& keff, Eigen::VectorXcs h[4]);
};
