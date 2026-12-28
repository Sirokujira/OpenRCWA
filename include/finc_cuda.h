/*
finc_cuda.h (CUDA)

incidence function (gauss derivative)

fi  : 時刻 t の波形
dfi : 1 ステップの増分 fi(t) - fi(t - dt)。区間の中点の微分 dt * f'(t - dt/2) で求める
      (dt の 2 次精度)。更新式 (update*_p_*) は E^n - E^(n-1) に対応する入射波の
      増分を要るので、t で微分すると誘電体・磁性体で dt の 1 次の誤差になる
      (検証 : ci/check_slab_rt.sh)
*/

__host__ __device__ __forceinline__
static void finc_cuda(
	real_t x, real_t y, real_t z, real_t t,
	const real_t r0[], const real_t ri[], real_t fc, real_t ai, real_t dt,
	real_t *fi, real_t *dfi)
{
	const real_t c = (real_t)2.99792458e8;

	t -= ((x - r0[0]) * ri[0]
	    + (y - r0[1]) * ri[1]
	    + (z - r0[2]) * ri[2]) / c;

	const real_t at = ai * t;
	const real_t ex = (at * at < 16) ? (real_t)exp(-at * at) : 0;
	//const real_t ex = (real_t)exp(-at * at);
	*fi = at * ex * fc;
	const real_t am = ai * (t - ((real_t)0.5 * dt));
	const real_t em = (am * am < 16) ? (real_t)exp(-am * am) : 0;
	*dfi = dt * ai * (1 - 2 * am * am) * em * fc;
}
