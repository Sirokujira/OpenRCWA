/*
finc.h

incidence function (gauss derivative)

fi  : 時刻 t の波形
dfi : 1 ステップの増分 fi(t) - fi(t - dt)。区間の中点の微分 dt * f'(t - dt/2) で求める
      (dt の 2 次精度)。更新式 (update*_p_*) は E^n - E^(n-1) に対応する入射波の
      増分を要るので、t で微分すると誘電体・磁性体で dt の 1 次の誤差になる
      (検証 : ci/check_slab_rt.sh)
*/

#include <math.h>

static inline void finc(
	double x, double y, double z, double t,
	const double r0[], const double ri[], double fc, double ai, double dt,
	real_t *fi, real_t *dfi)
{
	const double c = 2.99792458e8;

	t -= ((x - r0[0]) * ri[0]
	    + (y - r0[1]) * ri[1]
	    + (z - r0[2]) * ri[2]) / c;

	const double at = ai * t;
	const double ex = (at * at < 16) ? exp(-at * at) : 0;
	//const double ex = exp(-at * at);
	*fi = (real_t)(at * ex * fc);
	const double am = ai * (t - (0.5 * dt));
	const double em = (am * am < 16) ? exp(-am * am) : 0;
	*dfi = (real_t)(dt * ai * (1 - 2 * am * am) * em * fc);
}
