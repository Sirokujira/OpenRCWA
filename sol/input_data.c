/*
input_data.c

input data
*/

#include "orcwa.h"
#include "orcwa_prototype.h"
#include "orcwa_rcwa.h"

#define MAXTOKEN 1000

/* RCWA モードの入力 (orcwa_rcwa.h) */
int          NRcwaHarmonics = 0;
double       RcwaPeriod = 0;
int          NRcwaHarmonicsY = 0;
double       RcwaPeriodY = 0;
int          NRcwaLayer = 0;
rcwalayer_t  *RcwaLayer = NULL;
int          NRcwaPole = 0;
rcwapole_t   *RcwaPole = NULL;
double       RcwaTheta = 0;
double       RcwaPhi = 0;
int          IRcwaIncidence = 0;
int          NRcwaShape = 0;
rcwashape_t  *RcwaShape = NULL;
int          RcwaRaster = 64;


int input_data(FILE *fp)
{
	int    ntoken, ngeom, nline;
	int    version = 0;
	int    nxr = 0, nyr = 0, nzr = 0;
	int    *dxr = NULL, *dyr = NULL, *dzr = NULL;
	double *xr = NULL, *yr = NULL, *zr = NULL;
	double *xfeed = NULL, *yfeed = NULL, *zfeed = NULL;
	double *xpoint = NULL, *ypoint = NULL, *zpoint = NULL;
	int    nload = 0;
	double *xload = NULL, *yload = NULL, *zload = NULL, *pload = NULL;
	char   *dload = NULL, *cload = NULL;
	char   prog[BUFSIZ];
	char   strline[BUFSIZ], strkey[BUFSIZ], strsave[BUFSIZ];
	char   strprop[BUFSIZ];
	char   *token[MAXTOKEN];
	const int array_inc = 10000;		// reduce malloc times
	const char sep[] = " \t";			// separator
	const char errfmt1[] = "*** too many %s data #%d\n";
	const char errfmt2[] = "*** invalid %s data\n";
	const char errfmt3[] = "*** invalid %s data #%d\n";

	// initialize

	NMaterial = 2;  // air + PEC
	Material = (material_t *)malloc(NMaterial * sizeof(material_t));
	for (int64_t m = 0; m < NMaterial; m++) {
		Material[m].type = 1;
		Material[m].epsr = 1;
		Material[m].esgm = 0;
		Material[m].amur = 1;
		Material[m].msgm = 0;
	}

	NGeometry = 0;

	NFeed = 0;
	rFeed = 0;

	IPlanewave = 0;

	NPoint = 0;

	NInductor = 0;

	iABC = 0;  // Mur-1st
	PBCx = PBCy = PBCz = 0;

	Dt = 0;
	Tw = 0;

	Solver.maxiter = 3000;
	Solver.nout = 50;
	Solver.converg = 1e-3;

	NFreq1 =
	NFreq2 = 0;

	Plot3dGeom = 0;

	NRcwaHarmonics = 0;
	RcwaPeriod = 0;
	NRcwaLayer = 0;
	RcwaLayer = NULL;
	RcwaTheta = 0;
	RcwaPhi = 0;
	IRcwaIncidence = 0;
	NRcwaShape = 0;
	RcwaShape = NULL;
	RcwaRaster = 64;
	int iRcwaRaster = 0;

	// read

	nline = 0;
	while (fgets(strline, sizeof(strline), fp) != NULL) {
		// skip a empty line
		if (strlen(strline) <= 1) continue;

		// skip a comment line
		if (strline[0] == '#') continue;

		// delete "\n"
		//printf("%zd\n", strlen(strline));
		if (strstr(strline, "\r\n") != NULL) {
			strline[strlen(strline) - 2] = '\0';
		}
		else if ((strstr(strline, "\r") != NULL) || (strstr(strline, "\n") != NULL)) {
			strline[strlen(strline) - 1] = '\0';
		}
		//printf("%zd\n", strlen(strline));

		// "end" -> break
		if (!strncmp(strline, "end", 3)) break;

		// save "strline"
		strcpy(strsave, strline);

		// token ("strline" is destroyed)
		ntoken = tokenize(strline, sep, token, MAXTOKEN);
		//for (int i = 0; i < ntoken; i++) printf("%d %s\n", i, token[i]);

		// check number of data and "=" (exclude header)
		if ((nline > 0) && ((ntoken < 3) || strcmp(token[1], "="))) continue;

		// keyword
		strcpy(strkey, token[0]);

		// input
		if      (nline == 0) {
			strcpy(prog, strkey);
			if (strcmp(prog, "OpenRCWA") && strcmp(prog, "OpenTHFD")) {
				printf("%s\n", "*** not OpenRCWA/OpenTHFD data");
				return 1;
			}
			if (ntoken < 3) {
				printf("%s\n", "*** no version data");
				return 1;
			}
			version = (10 * atoi(token[1])) + atoi(token[2]);
			nline++;
		}
		else if (!strcmp(strkey, "title")) {
			strcpy(Title, strchr(strsave, '=') + 2);
		}
		else if (!strcmp(strkey, "xmesh")) {
			if ((ntoken < 5) || (ntoken % 2 == 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			nxr = (ntoken - 3) / 2;
			xr = (double *)malloc((nxr + 1) * sizeof(double));
			dxr = (int *)malloc(nxr * sizeof(int));
			sscanf(token[2], "%lf", &xr[0]);
			for (int i = 0; i < nxr; i++) {
				sscanf(token[2 * i + 3], "%d", &dxr[i]);
				sscanf(token[2 * i + 4], "%lf", &xr[i + 1]);
			}
		}
		else if (!strcmp(strkey, "ymesh")) {
			if ((ntoken < 5) || (ntoken % 2 == 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			nyr = (ntoken - 3) / 2;
			yr = (double *)malloc((nyr + 1) * sizeof(double));
			dyr = (int *)malloc(nyr * sizeof(int));
			sscanf(token[2], "%lf", &yr[0]);
			for (int j = 0; j < nyr; j++) {
				sscanf(token[2 * j + 3], "%d", &dyr[j]);
				sscanf(token[2 * j + 4], "%lf", &yr[j + 1]);
			}
		}
		else if (!strcmp(strkey, "zmesh")) {
			if ((ntoken < 5) || (ntoken % 2 == 0)) {
				printf(errfmt2, strkey);
				return 1;
			}
			nzr = (ntoken - 3) / 2;
			zr = (double *)malloc((nzr + 1) * sizeof(double));
			dzr = (int *)malloc(nzr * sizeof(int));
			sscanf(token[2], "%lf", &zr[0]);
			for (int k = 0; k < nzr; k++) {
				sscanf(token[2 * k + 3], "%d", &dzr[k]);
				sscanf(token[2 * k + 4], "%lf", &zr[k + 1]);
			}
		}
		else if (!strcmp(strkey, "material")) {
			if (ntoken < 7) {
				printf(errfmt3, strkey, (int)NMaterial - 1);
				return 1;
			}
			if (NMaterial % array_inc == 2) {   // 2 : initial set (air + PEC)
				Material = (material_t *)realloc(Material, (NMaterial + array_inc) * sizeof(material_t));
			}

			if (NMaterial >= MAXMATERIAL) {
				printf(errfmt1, strkey, (int)NMaterial - 1);
				return 1;
			}

			int type = 1;
			double epsr = 1, esgm = 0, amur = 1, msgm = 0;
			double einf = 0, ae = 0, be = 0, ce = 0;
			if (!strcmp(prog, "OpenRCWA") && (version < 22)) {
				type = 1;
				epsr = atof(token[2]);
				esgm = atof(token[3]);
				amur = atof(token[4]);
				msgm = atof(token[5]);
			}
			else if (!strcmp(token[2], "1")) {
				type = 1;
				epsr = atof(token[3]);
				esgm = atof(token[4]);
				amur = atof(token[5]);
				msgm = atof(token[6]);
			}
			else if (!strcmp(token[2], "2")) {
				type = 2;
				einf = atof(token[3]);
				ae   = atof(token[4]);
				be   = atof(token[5]);
				ce   = atof(token[6]);
				epsr = 1;
				esgm = 0;
				amur = 1;
				msgm = 0;
			}
			if ((type == 1) && ((epsr <= 0) || (esgm < 0) || (amur <= 0) || (msgm < 0))) {
				printf(errfmt3, strkey, (int)NMaterial - 1);
				return 1;
			}
			else if ((type == 2) && (einf <= 0)) {
				printf(errfmt3, strkey, (int)NMaterial - 1);
				return 1;
			}
			Material[NMaterial].type = type;
			Material[NMaterial].epsr = epsr;
			Material[NMaterial].esgm = esgm;
			Material[NMaterial].amur = amur;
			Material[NMaterial].msgm = msgm;
			Material[NMaterial].einf = einf;
			Material[NMaterial].ae   = ae;
			Material[NMaterial].be   = be;
			Material[NMaterial].ce   = ce;
			NMaterial++;
			//printf("%d\n", NMaterial);
		}
		else if (!strcmp(strkey, "geometry")) {
			if (ntoken < 4) {
				printf(errfmt3, strkey, (int)NGeometry + 1);
				return 1;
			}
			if (NGeometry % array_inc == 0) {
				Geometry = (geometry_t *)realloc(Geometry, (NGeometry + array_inc) * sizeof(geometry_t));
			}
			Geometry[NGeometry].m     = (id_t)atoi(token[2]);
			Geometry[NGeometry].shape = atoi(token[3]);
			switch (Geometry[NGeometry].shape) {
				case 1:
				case 2:
				case 11:
				case 12:
				case 13:
					ngeom = 6;
					break;
				case 31:
				case 32:
				case 33:
				case 41:
				case 42:
				case 43:
				case 51:
				case 52:
				case 53:
					ngeom = 8;
					break;
				default:
					ngeom = 0;
					break;
			}
			if (ntoken < 4 + ngeom) {
				printf(errfmt3, strkey, (int)NGeometry + 1);
				return 1;
			}
			for (int n = 0; n < ngeom; n++) {
				Geometry[NGeometry].g[n] = atof(token[4 + n]);
			}
			NGeometry++;
		}
		else if (!strcmp(strkey, "name")) {
			;
		}
		else if (!strcmp(strkey, "feed")) {
			if (ntoken > 8) {
				Feed  = (feed_t *)realloc(Feed,  (NFeed + 1) * sizeof(feed_t));
				xfeed = (double *)realloc(xfeed, (NFeed + 1) * sizeof(double));
				yfeed = (double *)realloc(yfeed, (NFeed + 1) * sizeof(double));
				zfeed = (double *)realloc(zfeed, (NFeed + 1) * sizeof(double));
				Feed[NFeed].dir   = (char)toupper((int)token[2][0]);
				xfeed[NFeed]      = atof(token[3]);
				yfeed[NFeed]      = atof(token[4]);
				zfeed[NFeed]      = atof(token[5]);
				Feed[NFeed].volt  = atof(token[6]);
				Feed[NFeed].delay = atof(token[7]);
				Feed[NFeed].z0    = atof(token[8]);
				NFeed++;
			}
			else {
				printf(errfmt3, strkey, NFeed + 1);
				return 1;
			}
		}
		else if (!strcmp(strkey, "planewave")) {
			if (ntoken < 5) {
				printf(errfmt2, strkey);
				return 1;
			}
			IPlanewave = 1;
			Planewave.theta = atof(token[2]);
			Planewave.phi   = atof(token[3]);
			Planewave.pol   = atoi(token[4]);
		}
		else if (!strcmp(strkey, "point")) {
			//if (((NPoint == 0) && (ntoken < 7)) || (ntoken < 6)) {
			if (ntoken < 6) {
				printf(errfmt3, strkey, NPoint + 1);
				return 1;
			}
			Point  = (point_t *)realloc(Point,  (NPoint + 1) * sizeof(point_t));
			xpoint = (double *) realloc(xpoint, (NPoint + 1) * sizeof(double));
			ypoint = (double *) realloc(ypoint, (NPoint + 1) * sizeof(double));
			zpoint = (double *) realloc(zpoint, (NPoint + 1) * sizeof(double));
			Point[NPoint].dir = (char)toupper((int)token[2][0]);
			xpoint[NPoint]    = atof(token[3]);
			ypoint[NPoint]    = atof(token[4]);
			zpoint[NPoint]    = atof(token[5]);
			if (NPoint == 0) {
				// propagation on port #1
				if (ntoken > 6) {
					strcpy(strprop, token[6]);
				}
				else {
					strcpy(strprop, "+X");
				}
			}
			NPoint++;
		}
		else if (!strcmp(strkey, "load")) {
			if (ntoken < 8) {
				printf(errfmt3, strkey, nload + 1);
				return 1;
			}
			dload = (char   *)realloc(dload, (nload + 1) * sizeof(char));
			xload = (double *)realloc(xload, (nload + 1) * sizeof(double));
			yload = (double *)realloc(yload, (nload + 1) * sizeof(double));
			zload = (double *)realloc(zload, (nload + 1) * sizeof(double));
			cload = (char   *)realloc(cload, (nload + 1) * sizeof(char));
			pload = (double *)realloc(pload, (nload + 1) * sizeof(double));
			dload[nload] = (char)toupper((int)token[2][0]);
			xload[nload] = atof(token[3]);
			yload[nload] = atof(token[4]);
			zload[nload] = atof(token[5]);
			cload[nload] = (char)toupper((int)token[6][0]);
			pload[nload] = atof(token[7]);
			nload++;
		}
		else if (!strcmp(strkey, "rfeed")) {
			rFeed = atof(token[2]);
		}
		else if (!strcmp(strkey, "abc")) {
			if      ((ntoken >= 3) && !strncmp(token[2], "0", 1)) {
				iABC = 0;
			}
			else if ((ntoken >= 6) && !strncmp(token[2], "1", 1)) {
				iABC = 1;
				cPML.l = atoi(token[3]);
				cPML.m = atof(token[4]);
				cPML.r0 = atof(token[5]);
			}
			else {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "pbc")) {
			if      (ntoken >= 5) {
				PBCx = atoi(token[2]);
				PBCy = atoi(token[3]);
				PBCz = atoi(token[4]);
			}
			else {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "frequency1")) {
			if (ntoken > 4) {
				double f0 = atof(token[2]);
				double f1 = atof(token[3]);
				int fdiv = atoi(token[4]);
				if (fdiv < 0) {
					printf(errfmt2, strkey);
					return 1;
				}
				double df = (fdiv > 0) ? (f1 - f0) / fdiv : 0;
				NFreq1 = fdiv + 1;
				Freq1 = (double *)malloc(NFreq1 * sizeof(double));
				for (int n = 0; n < NFreq1; n++) {
					Freq1[n] = f0 + (n * df);
				}
			}
		}
		else if (!strcmp(strkey, "frequency2")) {
			if (ntoken > 4) {
				double f0 = atof(token[2]);
				double f1 = atof(token[3]);
				int fdiv = atoi(token[4]);
				if (fdiv < 0) {
					printf(errfmt2, strkey);
					return 1;
				}
				double df = (fdiv > 0) ? (f1 - f0) / fdiv : 0;
				NFreq2 = fdiv + 1;
				Freq2 = (double *)malloc(NFreq2 * sizeof(double));
				for (int n = 0; n < NFreq2; n++) {
					Freq2[n] = f0 + (n * df);
				}
			}
		}
		else if (!strcmp(prog, "OpenTHFD") && !strcmp(strkey, "frequency")) {
			if (ntoken > 4) {
				double f0 = atof(token[2]);
				double f1 = atof(token[3]);
				int fdiv = atoi(token[4]);
				if (fdiv < 0) {
					printf(errfmt2, strkey);
					return 1;
				}
				double df = (fdiv > 0) ? (f1 - f0) / fdiv : 0;
				NFreq1 = NFreq2 = fdiv + 1;
				Freq1 = (double *)malloc(NFreq1 * sizeof(double));
				Freq2 = (double *)malloc(NFreq2 * sizeof(double));
				for (int n = 0; n < NFreq1; n++) {
					Freq1[n] = Freq2[n] = f0 + (n * df);
				}
			}
		}
		else if (!strcmp(strkey, "solver")) {
			if (ntoken > 4) {
				Solver.maxiter = atoi(token[2]);
				Solver.nout    = atoi(token[3]);
				Solver.converg = atof(token[4]);
				if (Solver.maxiter % Solver.nout != 0) {
					Solver.maxiter = (Solver.maxiter / Solver.nout + 1) * Solver.nout;
				}
			}
		}
		else if (!strcmp(strkey, "timestep")) {
			Dt = atof(token[2]);
		}
		else if (!strcmp(strkey, "pulsewidth")) {
			Tw = atof(token[2]);
		}
		else if (!strcmp(strkey, "plot3dgeom")) {
			Plot3dGeom = atoi(token[2]);
		}
		else if (!strcmp(strkey, "rcwa")) {
			/* rcwa = Nx Λx [Ny Λy]。Ny Λy は 2D 格子のときだけ書く */
			if ((ntoken == 4) || (ntoken == 6)) {
				NRcwaHarmonics = atoi(token[2]);
				RcwaPeriod = atof(token[3]);
				if (ntoken == 6) {
					NRcwaHarmonicsY = atoi(token[4]);
					RcwaPeriodY = atof(token[5]);
				}
			}
			else {
				printf(errfmt2, strkey);
				return 1;
			}
		}
		else if (!strcmp(strkey, "rcwaincidence")) {
			/* rcwaincidence = <theta[deg]> <phi[deg]> (RCWA の入射角)。
			   planewave は FDTD の入射方向 (波が来る向き、GUI の既定 θ = 90°) と
			   共用されるため、RCWA 専用の角度はこちらで書く。planewave より優先 */
			if (ntoken != 4) {
				printf(errfmt2, strkey);
				return 1;
			}
			IRcwaIncidence = 1;
			RcwaTheta = atof(token[2]);
			RcwaPhi   = atof(token[3]);
		}
		else if (!strcmp(strkey, "rcwashape")) {
			/* rcwashape = <layer(1..)> circle  <cx> <cy> <r>
			   rcwashape = <layer(1..)> ellipse <cx> <cy> <rx> <ry>  [m]
			   rcwashape = <layer(1..)> rect    <cx> <cy> <wx> <wy>  [m] (全幅) [<angle> [deg]] */
			const int circle  = (ntoken >= 4) && !strcmp(token[3], "circle");
			const int ellipse = (ntoken >= 4) && !strcmp(token[3], "ellipse");
			const int rect    = (ntoken >= 4) && !strcmp(token[3], "rect");
			if ((!circle && !ellipse && !rect) || (circle && (ntoken != 7)) ||
			    (ellipse && (ntoken != 8)) ||
			    (rect && (ntoken != 8) && (ntoken != 9))) {
				printf("*** invalid rcwashape data #%d"
				       " (layer circle cx cy r | layer ellipse cx cy rx ry |"
				       " layer rect cx cy wx wy [angle])\n",
				       NRcwaShape + 1);
				return 1;
			}
			RcwaShape = (rcwashape_t *)realloc(RcwaShape, (NRcwaShape + 1) * sizeof(rcwashape_t));
			rcwashape_t *s = &RcwaShape[NRcwaShape];
			s->layer = atoi(token[2]) - 1;
			s->type  = rect ? RCWA_SHAPE_RECT : RCWA_SHAPE_ELLIPSE;
			s->cx    = atof(token[4]);
			s->cy    = atof(token[5]);
			s->rx    = atof(token[6]);
			s->ry    = circle ? s->rx : atof(token[7]);
			if (rect) {   /* 全幅 → 半幅 */
				s->rx *= 0.5;
				s->ry *= 0.5;
			}
			s->angle = 0;
			if (ntoken == 9) {
				/* 180° で元に戻る。90° の倍数は軸に平行な矩形へ直し、辺を格子に
				   入れて厳密に表す (角度の無い行と同じ経路) */
				double a = fmod(atof(token[8]), 180.0);
				if (a < 0) a += 180.0;
				if ((a < 1e-9) || (180.0 - a < 1e-9)) {
					a = 0;
				}
				else if (fabs(a - 90.0) < 1e-9) {
					const double w = s->rx;
					s->rx = s->ry;
					s->ry = w;
					a = 0;
				}
				s->angle = a * (4.0 * atan(1.0) / 180.0);
			}
			NRcwaShape++;
		}
		else if (!strcmp(strkey, "rcwaraster")) {
			/* rcwaraster = <n> : 形状層の格子の 1 軸あたりのセル数 */
			if (ntoken != 3) {
				printf(errfmt2, strkey);
				return 1;
			}
			iRcwaRaster = 1;
			RcwaRaster = atoi(token[2]);
		}
		else if (!strcmp(strkey, "rcwadispersion")) {
			/* rcwadispersion = <layer(1..)> <side(1|2)> <einf> <ae> <be> <ce> */
			if (ntoken != 8) {
				printf(errfmt3, strkey, NRcwaPole + 1);
				return 1;
			}
			RcwaPole = (rcwapole_t *)realloc(RcwaPole, (NRcwaPole + 1) * sizeof(rcwapole_t));
			RcwaPole[NRcwaPole].layer = atoi(token[2]) - 1;
			RcwaPole[NRcwaPole].side  = atoi(token[3]);
			RcwaPole[NRcwaPole].einf  = atof(token[4]);
			RcwaPole[NRcwaPole].ae    = atof(token[5]);
			RcwaPole[NRcwaPole].be    = atof(token[6]);
			RcwaPole[NRcwaPole].ce    = atof(token[7]);
			NRcwaPole++;
		}
		else if (!strcmp(strkey, "rcwalayer")) {
			if (ntoken > 5) {
				RcwaLayer = (rcwalayer_t *)realloc(RcwaLayer,
					(NRcwaLayer + 1) * sizeof(rcwalayer_t));
				RcwaLayer[NRcwaLayer].eps1 = atof(token[2]);
				RcwaLayer[NRcwaLayer].eps2 = atof(token[3]);
				RcwaLayer[NRcwaLayer].fill = atof(token[4]);
				RcwaLayer[NRcwaLayer].thickness = atof(token[5]);
				/* 虚部は省略可 (後方互換)。指定時は損失を表す (exp(-iwt) → 正)。
				   片方だけ書かれた場合 (ntoken == 7) は黙って捨てると
				   「損失ゼロの別の構造」を解いてしまうため入力エラーにする。 */
				if (ntoken == 7) {
					printf("*** rcwalayer #%d: eps imaginary parts must be given"
					       " as a pair (eps1i eps2i)\n", NRcwaLayer + 1);
					return 1;
				}
				RcwaLayer[NRcwaLayer].eps1i = (ntoken > 7) ? atof(token[6]) : 0;
				RcwaLayer[NRcwaLayer].eps2i = (ntoken > 7) ? atof(token[7]) : 0;
				/* y 方向の占有率 (2D 格子)。虚部の組の後ろに置く (省略時 1 = y 一様) */
				RcwaLayer[NRcwaLayer].fill_y = (ntoken > 8) ? atof(token[8]) : 1;
				if (ntoken > 9) {
					printf("*** rcwalayer #%d: too many values\n", NRcwaLayer + 1);
					return 1;
				}
				NRcwaLayer++;
			}
			else {
				printf(errfmt3, strkey, NRcwaLayer + 1);
				return 1;
			}
		}
	}
/*
	// debug
	//printf("title = %s\n", Title);
	//printf("xmesh = %e", xr[0]); for (int i = 0; i < nxr; i++) printf(" %d %e", dxr[i], xr[i + 1]); printf("\n");
	//printf("ymesh = %e", yr[0]); for (int j = 0; j < nyr; j++) printf(" %d %e", dyr[j], yr[j + 1]); printf("\n");
	//printf("zmesh = %e", zr[0]); for (int k = 0; k < nzr; k++) printf(" %d %e", dzr[k], zr[k + 1]); printf("\n");
	//for (int n = 0; n < NMaterial; n++) if (Material[n].type == 1) printf("material = %d %.3e %.3e %.3e %.3e\n", Material[n].epsr, Material[n].esgm, Material[n].amur, Material[n].msgm);
	//for (int n = 0; n < NMaterial; n++) if (Material[n].type == 2) printf("material = %.3e %.3e %.3e %.3e\n", Material[n].einf, Material[n].ae, Material[n].be, Material[n].ce);
	//for (int n = 0; n < NGeometry; n++) printf("geometry = %d %.3e %.3e %.3e %.3e %.3e %.3e\n", Geometry[n].m, Geometry[n].g[0], Geometry[n].g[1], Geometry[n].g[2], Geometry[n].g[3], Geometry[n].g[4], Geometry[n].g[5]);
	//for (int n = 0; n < NFeed; n++) printf("feed = %c %e %e %e %e\n", Feed[n].dir, xfeed[n], yfeed[n], zfeed[n], Feed[n].volt);
	//for (int n = 0; n < NFreq1; n++) printf("frequency1 = %e\n", Freq1[n]);
	//for (int n = 0; n < NFreq2; n++) printf("frequency2 = %e\n", Freq2[n]);
	//printf("%d %d %e %e\n", iABC, cPML.l, cPML.m, cPML.r0);
	//printf("solver = %d %d %e\n", Solver.maxiter, Solver.nout, Solver.converg);
*/
	// RCWA モード: 層スタックの検証のみ行い、FDTD 用のメッシュ/給電の
	// チェックとセットアップはスキップする (sol_Main.c が rcwa_run() へ分岐)
	if ((NRcwaPole > 0) && (NRcwaLayer == 0)) {
		printf("%s\n", "*** rcwadispersion needs rcwalayer data");
		return 1;
	}
	if (IRcwaIncidence && (NRcwaLayer == 0)) {
		printf("%s\n", "*** rcwaincidence needs rcwalayer data");
		return 1;
	}
	if ((NRcwaShape > 0 || iRcwaRaster) && (NRcwaLayer == 0)) {
		printf("%s\n", "*** rcwashape/rcwaraster needs rcwalayer data");
		return 1;
	}
	if (NRcwaLayer > 0) {
		if (NRcwaLayer < 2) {
			printf("%s\n", "*** rcwa needs at least 2 rcwalayer (incident/exit)");
			return 1;
		}
		if ((NRcwaHarmonics < 0) || (RcwaPeriod <= 0) ||
		    (NRcwaHarmonicsY < 0) || ((NRcwaHarmonicsY > 0) && (RcwaPeriodY <= 0))) {
			printf("%s\n", "*** invalid rcwa data");
			return 1;
		}
		/* 1D (Ny 省略) では y 周期は意味を持たないので x と同じにしておく */
		const int rcwa2d = (NRcwaHarmonicsY > 0);
		if (!rcwa2d) {
			RcwaPeriodY = RcwaPeriod;
		}
		if (NFreq1 <= 0) {
			printf("%s\n", "*** rcwa needs frequency1 data");
			return 1;
		}
		/* 入射方向は rcwaincidence キー、無ければ planewave キーから取る
		   (どちらも無ければ法線入射)。planewave の pol は使わない —
		   RCWA モードは常に TE/TM 両方を計算する。 */
		if (!IRcwaIncidence && IPlanewave) {
			RcwaTheta = Planewave.theta;
			RcwaPhi   = Planewave.phi;
		}
		if ((RcwaTheta <= -90.0) || (RcwaTheta >= 90.0)) {
			printf("%s\n", IRcwaIncidence
			       ? "*** rcwaincidence theta must be within (-90, 90) deg"
			       : "*** rcwa planewave theta must be within (-90, 90) deg");
			return 1;
		}
		for (int n = 0; n < NRcwaLayer; n++) {
			/* 金属は誘電率の実部が負になるため eps>0 は要求できない。
			   禁止するのは「誘電率が完全にゼロ」と「利得媒質」のみ。
			   時間規約 exp(-iwt) では損失が正の虚部なので、負の虚部は
			   利得になり R+T>1 が出る (物理的な入力ミス)。 */
			/* fill / fill_y は [0, 1]。端の値は一様層になる (fill = 0 → eps2 だけ、
			   fill = 1 → eps1 だけ)。GUI (OpenFDTD-X) は一様層を fill 0 / 1 で
			   書くことがあり、以前は 1D で fill = 0 / 1 を入力エラーにしていたため
			   GUI の正しい入力がカーネルで止まっていた。ブリッジの共通セル格子は
			   幅 0 のセルを作らないので数値的にも問題ない。 */
			if (((RcwaLayer[n].eps1 == 0) && (RcwaLayer[n].eps1i == 0)) ||
			    ((RcwaLayer[n].eps2 == 0) && (RcwaLayer[n].eps2i == 0)) ||
			    !(RcwaLayer[n].fill >= 0) || (RcwaLayer[n].fill > 1) ||
			    !(RcwaLayer[n].fill_y >= 0) || (RcwaLayer[n].fill_y > 1)) {
				printf("*** invalid rcwalayer data #%d\n", n + 1);
				return 1;
			}
			if (!rcwa2d && (RcwaLayer[n].fill_y < 1)) {
				printf("*** rcwalayer #%d: fill_y < 1 needs a 2D grating"
				       " (rcwa = Nx period_x Ny period_y)\n", n + 1);
				return 1;
			}
			if ((RcwaLayer[n].eps1i < 0) || (RcwaLayer[n].eps2i < 0)) {
				printf("*** rcwalayer #%d has negative eps imaginary part"
				       " (gain medium; loss must be positive for exp(-iwt))\n", n + 1);
				return 1;
			}
			/* 両端は半無限媒質。R/T の規格化が実 kz を前提にしているため、
			   ここに損失があると効率の意味が壊れる。 */
			if (((n == 0) || (n == NRcwaLayer - 1)) &&
			    ((RcwaLayer[n].eps1i > 0) || (RcwaLayer[n].eps2i > 0))) {
				printf("*** warning : rcwalayer #%d (semi-infinite) is lossy;"
				       " R/T normalization assumes lossless outer media\n", n + 1);
			}
			if ((n > 0) && (n < NRcwaLayer - 1) && (RcwaLayer[n].thickness <= 0)) {
				printf("*** invalid rcwalayer thickness #%d\n", n + 1);
				return 1;
			}
		}
		for (int p = 0; p < NRcwaPole; p++) {
			const rcwapole_t *q = &RcwaPole[p];
			if ((q->layer < 0) || (q->layer >= NRcwaLayer) ||
			    ((q->side != 1) && (q->side != 2)) || (q->ce < 0)) {
				printf("*** invalid rcwadispersion data #%d"
				       " (layer 1..%d, side 1|2, ce >= 0)\n", p + 1, NRcwaLayer);
				return 1;
			}
			/* exp(-iwt) では be > 0 が損失。負は利得になり R+T>1 が出る */
			if (q->be < 0) {
				printf("*** rcwadispersion #%d has negative be"
				       " (gain medium; loss must be positive for exp(-iwt))\n", p + 1);
				return 1;
			}
		}
		/* 上限は共通格子のセル数 (層の Fourier 変換のコストは nx·ny × 次数) */
		if ((RcwaRaster < 4) || (RcwaRaster > 1024)) {
			printf("%s\n", "*** rcwaraster must be within 4..1024");
			return 1;
		}
		for (int p = 0; p < NRcwaShape; p++) {
			const rcwashape_t *q = &RcwaShape[p];
			if (!rcwa2d) {
				printf("*** rcwashape #%d needs a 2D grating"
				       " (rcwa = Nx period_x Ny period_y)\n", p + 1);
				return 1;
			}
			/* 両端は半無限媒質で、均質でなければならない (R/T の規格化の前提) */
			if ((q->layer <= 0) || (q->layer >= NRcwaLayer - 1)) {
				printf("*** invalid rcwashape layer #%d (must be 2..%d;"
				       " the first and last layers are semi-infinite)\n",
				       p + 1, NRcwaLayer - 1);
				return 1;
			}
			if ((q->type == RCWA_SHAPE_RECT) && (q->angle == 0) &&
			    (!isfinite(q->cx) || !isfinite(q->cy) ||
			     !(q->rx > 0) || !(q->ry > 0) ||
			     (2 * q->rx > RcwaPeriod) || (2 * q->ry > RcwaPeriodY))) {
				printf("*** invalid rcwashape data #%d"
				       " (0 < wx <= period_x, 0 < wy <= period_y)\n", p + 1);
				return 1;
			}
			if (q->angle != 0) {
				/* 傾いた矩形: 外接する長方形の半幅が周期以下 (円の半径と同じ制限。
				   NaN の角度もここで弾く) */
				const double c = fabs(cos(q->angle)), s = fabs(sin(q->angle));
				if (!isfinite(q->cx) || !isfinite(q->cy) ||
				    !(q->rx > 0) || !(q->ry > 0) ||
				    !(q->rx * c + q->ry * s <= RcwaPeriod) ||
				    !(q->rx * s + q->ry * c <= RcwaPeriodY)) {
					printf("*** invalid rcwashape data #%d"
					       " (0 < wx, 0 < wy, and the turned rect must fit"
					       " twice the period)\n", p + 1);
					return 1;
				}
				continue;   /* rx, ry は傾いた軸の半幅なので周期と直接は比べない */
			}
			if (!isfinite(q->cx) || !isfinite(q->cy) ||
			    !(q->rx > 0) || !(q->ry > 0) ||
			    (q->rx > RcwaPeriod) || (q->ry > RcwaPeriodY)) {
				printf("*** invalid rcwashape data #%d"
				       " (0 < rx <= period_x, 0 < ry <= period_y)\n", p + 1);
				return 1;
			}
		}
		return 0;
	}

	// error check

	if (nxr <= 0) {
		printf("%s\n", "*** no xmesh data");
		return 1;
	}
	if (nyr <= 0) {
		printf("%s\n", "*** no ymesh data");
		return 1;
	}
	if (nzr <= 0) {
		printf("%s\n", "*** no zmesh data");
		return 1;
	}
	for (int i = 0; i < nxr; i++) {
		if ((xr[i] >= xr[i + 1]) || (dxr[i] <= 0)) {
			printf("%s\n", "*** invalid xmesh data");
			return 1;
		}
	}
	for (int j = 0; j < nyr; j++) {
		if ((yr[j] >= yr[j + 1]) || (dyr[j] <= 0)) {
			printf("%s\n", "*** invalid ymesh data");
			return 1;
		}
	}
	for (int k = 0; k < nzr; k++) {
		if ((zr[k] >= zr[k + 1]) || (dzr[k] <= 0)) {
			printf("%s\n", "*** invalid zmesh data");
			return 1;
		}
	}
	if (!NFeed && !IPlanewave) {
		printf("%s\n", "*** no source");
		return 1;
	}
	if (NFeed && IPlanewave) {
		printf("%s\n", "*** feed and planewave");
		return 1;
	}
	if ((Solver.maxiter <= 0) || (Solver.nout <= 0)) {
		printf("%s\n", "*** invalid solver data");
		return 1;
	}

	for (int64_t n = 0; n < NGeometry; n++) {
		if (Geometry[n].m >= NMaterial) {
			printf("*** invalid material id of geometry data #%zd\n", n + 1);
			return 1;
		}
	}
	for (int n = 0; n < NFeed; n++) {
		if ((Feed[n].dir != 'X') && (Feed[n].dir != 'Y') && (Feed[n].dir != 'Z')) {
			printf("%s #%d\n", "*** invalid feed direction", n + 1);
			return 1;
		}
	}
	for (int n = 0; n < NPoint; n++) {
		if ((Point[n].dir != 'X') && (Point[n].dir != 'Y') && (Point[n].dir != 'Z')) {
			printf("%s #%d\n", "*** invalid point direction", n + 1);
			return 1;
		}
	}
	for (int n = 0; n < nload; n++) {
		if (((dload[n] != 'X') && (dload[n] != 'Y') && (dload[n] != 'Z')) ||
		    ((cload[n] != 'R') && (cload[n] != 'C') && (cload[n] != 'L'))) {
			printf("*** invalid load parameter #%d\n", n + 1);
			return 1;
		}
	}

	// warnings
/*
	if ((NFreq1 <= 0) && (NFreq2 <= 0)) {
		printf("%s\n", "*** no frequency data");
	}
*/
	// PBC -> Mur-1st
	if ((iABC == 1) && (PBCx || PBCy || PBCz)) {
		printf("%s\n", "*** warning : PBC -> Mur-1st");
		iABC = 0;
	}

	// number of cells
	setup_cells(nxr, nyr, nzr, dxr, dyr, dzr);

	// node
	setup_node(nxr, nyr, nzr, xr, yr, zr, dxr, dyr, dzr);

	// cell center
	setup_center();

	// feed
	if (NFeed) {
		setup_feed(xfeed, yfeed, zfeed);
	}

	// plane wave
	if (IPlanewave) {
		setup_planewave();
	}

	// point
	if (NPoint) {
		setup_point(xpoint, ypoint, zpoint, strprop);
	}

	// load
	if (nload) {
		setup_load(nload, dload, xload, yload, zload, cload, pload, array_inc);
	}

	// fit geometry without thickness
	if (NGeometry) {
		fitgeometry();
	}

	// setup geometry lines (plot)
	if (NGeometry) {
		setup_geomline3d();
	}

	// free
	free(xr);
	free(yr);
	free(zr);
	free(dxr);
	free(dyr);
	free(dzr);
	if (NFeed) {
		free(xfeed);
		free(yfeed);
		free(zfeed);
	}
	if (NPoint) {
		free(xpoint);
		free(ypoint);
		free(zpoint);
	}

	return 0;
}
