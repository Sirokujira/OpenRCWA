/*
powerloss.c (OpenRCWA)

DFT 後の周波数領域の場から発熱量密度 [W/m^3] を求める。
直列 / MPI / CUDA / CUDA+MPI のどのビルドでも同じ結果になるよう
1 箇所に集約する。
*/

#include "orcwa.h"
#include "orcwa_prototype.h"

/*
時間平均の消費電力密度:

    P = 1/2 * sigma_e * |E|^2 + 1/2 * sigma_m * |H|^2

Yee 格子では E/H の各成分が別の位置にあり、成分ごとに材料 ID
(iEx/iEy/iEz, iHx/iHy/iHz) が異なる。したがって導電率も成分ごとに引く。

以前の実装は material_id = 0 (= 空気) の導電率を全セルに使い、さらに磁気損失を
mu'' = 1e-3 のマジック定数にしていた。そのため PEC + 空気だけの無損失問題
(data/sample/dipole.ofd) でも P_loss が最大 2.5e11 W/m^3 を返していた
(正しくは全セル厳密に 0)。

PEC (材料 ID 1) は C1 = C2 = 0 で E が 0 に固定されるため、導電率は 0 のままで
よい (完全導体は電力を消費しないモデル)。空気 (材料 ID 0) も esgm = msgm = 0。

振幅の規約: 係数 1/2 は cEx_r 等が波高値 (peak) の位相子であることを前提にする
(従来の実装と同じ)。

E と H の扱い:
  - FDTD の H は eta0 (376.73 ohm) 倍した値 (|E| と同じ単位) なので、H の項は
    eta0^2 で割る。割らないと磁気損失が約 14 万倍になる。
  - 平面波入射は散乱界で解くので、DFT 配列には入射界が入っていない。成分の
    定義位置の入射界 (位相の基準は orcwa_post の planewave.c と同じ解析領域の
    中心) を足した全界で数える。
  - 分散材料 (type = 2) は eps(w) = einf + ae/(jw) + be/(ce + jw) の虚部から
    sigma_e = eps0 (ae + be w^2 / (ce^2 + w^2)) とする (esgm は 0 のまま)。

注意: DFT 配列 (cEx_r 等) は float。double * で受けると読み越しになり
Windows ではアクセス違反になる (glibc では偶然動作していた)。
*/
/* |散乱界 + 入射界|^2。(x,y,z) は成分の定義位置、pol は入射界の成分 */
static double totalfield2(float re, float im, double kwave, const double c[3], double pol,
                          double x, double y, double z)
{
    double r = re;
    double i = im;
    if (IPlanewave) {
        const double phase = kwave * ((x - c[0]) * Planewave.ri[0]
                                    + (y - c[1]) * Planewave.ri[1]
                                    + (z - c[2]) * Planewave.ri[2]);
        r += pol * cos(phase);
        i -= pol * sin(phase);
    }
    return (r * r) + (i * i);
}

/* P_loss[NFreq2][NN] : 担当範囲 (両端の節点を含む) の節点に値を入れ、袖は 0 にする。
   端の節点では面の外側の半セルに成分が無い (DFT もしていない) ので数えない。 */
void calculatePowerLoss(double *P_loss)
{
    if (NFreq2 <= 0) return;

    double *esgm = (double *)malloc((size_t)NMaterial * sizeof(double));
    double *msgm = (double *)malloc((size_t)NMaterial * sizeof(double));
    if ((esgm == NULL) || (msgm == NULL)) {
        fprintf(stderr, "*** power loss array malloc error (NMaterial=%zu)\n", (size_t)NMaterial);
        exit(1);
    }
    const double c[3] = {(Xn[0] + Xn[Nx]) / 2, (Yn[0] + Yn[Ny]) / 2, (Zn[0] + Zn[Nz]) / 2};

    memset(P_loss, 0, (size_t)NFreq2 * (size_t)NN * sizeof(double));

    for (int ifreq = 0; ifreq < NFreq2; ifreq++) {
        const int64_t n0 = (int64_t)ifreq * NN;
        const double omega = 2 * PI * Freq2[ifreq];
        const double kwave = omega / C;
        for (int64_t m = 0; m < NMaterial; m++) {
            esgm[m] = Material[m].esgm;
            if (Material[m].type == 2) {
                const double ce = Material[m].ce;
                esgm[m] = EPS0 * (Material[m].ae
                        + (Material[m].be * omega * omega / ((ce * ce) + (omega * omega))));
            }
            msgm[m] = Material[m].msgm / (ETA0 * ETA0);
        }

        int i;
#ifdef _OPENMP
#pragma omp parallel for
#endif
        for (    i = iMin; i <= iMax; i++) {
        for (int j = jMin; j <= jMax; j++) {
        for (int k = kMin; k <= kMax; k++) {
            const int64_t nn = NA(i, j, k);
            const int64_t n = n0 + nn;
            const double x = Xn[i], y = Yn[j], z = Zn[k];
            double sum = 0;
            double s;
            if ((i < iMax) && ((s = esgm[iEx[nn]]) != 0))
                sum += s * totalfield2(cEx_r[n], cEx_i[n], kwave, c, Planewave.ei[0], Xc[i], y, z);
            if ((j < jMax) && ((s = esgm[iEy[nn]]) != 0))
                sum += s * totalfield2(cEy_r[n], cEy_i[n], kwave, c, Planewave.ei[1], x, Yc[j], z);
            if ((k < kMax) && ((s = esgm[iEz[nn]]) != 0))
                sum += s * totalfield2(cEz_r[n], cEz_i[n], kwave, c, Planewave.ei[2], x, y, Zc[k]);
            if ((j < jMax) && (k < kMax) && ((s = msgm[iHx[nn]]) != 0))
                sum += s * totalfield2(cHx_r[n], cHx_i[n], kwave, c, Planewave.hi[0], x, Yc[j], Zc[k]);
            if ((k < kMax) && (i < iMax) && ((s = msgm[iHy[nn]]) != 0))
                sum += s * totalfield2(cHy_r[n], cHy_i[n], kwave, c, Planewave.hi[1], Xc[i], y, Zc[k]);
            if ((i < iMax) && (j < jMax) && ((s = msgm[iHz[nn]]) != 0))
                sum += s * totalfield2(cHz_r[n], cHz_i[n], kwave, c, Planewave.hi[2], Xc[i], Yc[j], z);
            P_loss[n] = 0.5 * sum;
        }
        }
        }
    }

    free(esgm);
    free(msgm);
}
