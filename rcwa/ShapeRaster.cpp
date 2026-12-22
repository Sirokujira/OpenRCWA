// ShapeRaster.cpp — 円・楕円・矩形の占有率 (ShapeRaster.h を参照)
#include "rcwa/ShapeRaster.h"

#include <algorithm>
#include <cmath>
#include <utility>

namespace {

// [0, p) へ折り返す
double wrap(double v, double p)
{
    double r = std::fmod(v, p);
    if (r < 0) r += p;
    return r;
}

// x 方向に中点則・y 方向に厳密積分 (ellipseCoverage の片側)
std::vector<double> scanColumns(const std::vector<RcwaEllipse>& shapes,
                                const std::vector<double>& xe,
                                const std::vector<double>& ye,
                                double px, double py, int sub)
{
    const int nx = static_cast<int>(xe.size()) - 1;
    const int ny = static_cast<int>(ye.size()) - 1;
    std::vector<double> cov(static_cast<size_t>(nx) * ny, 0.0);
    if (nx <= 0 || ny <= 0 || shapes.empty()) return cov;
    if (sub < 1) sub = 1;

    // 周期で折り返した像 (中心を [0, p) に寄せれば ±1 周期の像で足りる:
    // 半径は周期以下なので、形状は (−p, 2p) の範囲に収まる)
    std::vector<RcwaEllipse> img;
    for (const RcwaEllipse& s : shapes) {
        const double cx = wrap(s.cx, px), cy = wrap(s.cy, py);
        for (int a = -1; a <= 1; ++a)
            for (int b = -1; b <= 1; ++b) {
                RcwaEllipse e = s;
                e.cx = cx + a * px;
                e.cy = cy + b * py;
                if (e.cx + e.rx <= 0 || e.cx - e.rx >= px) continue;
                if (e.cy + e.ry <= 0 || e.cy - e.ry >= py) continue;
                img.push_back(e);
            }
    }

    std::vector<std::pair<double, double>> iv;
    for (int i = 0; i < nx; ++i) {
        const double x0 = xe[i], x1 = xe[i + 1], dx = x1 - x0;
        if (dx <= 0) continue;
        for (int c = 0; c < sub; ++c) {
            const double x = x0 + (c + 0.5) * dx / sub;   // 列の中点
            // この列で各形状が占める y 区間 (楕円の弦、矩形は全高)
            iv.clear();
            for (const RcwaEllipse& e : img) {
                const double u = (x - e.cx) / e.rx;
                if (u <= -1.0 || u >= 1.0) continue;
                const double h = e.rect ? e.ry : e.ry * std::sqrt(1.0 - u * u);
                iv.emplace_back(e.cy - h, e.cy + h);
            }
            if (iv.empty()) continue;
            std::sort(iv.begin(), iv.end());
            // 和集合を作りながら各セル行 [y0, y1] との重なりを足す
            double lo = iv[0].first, hi = iv[0].second;
            auto flush = [&](double a, double b) {
                for (int j = 0; j < ny; ++j) {
                    const double y0 = ye[j], y1 = ye[j + 1];
                    const double o = std::min(b, y1) - std::max(a, y0);
                    if (o > 0 && y1 > y0)
                        cov[static_cast<size_t>(j) * nx + i] += o / ((y1 - y0) * sub);
                }
            };
            for (size_t k = 1; k < iv.size(); ++k) {
                if (iv[k].first <= hi) {
                    hi = std::max(hi, iv[k].second);
                } else {
                    flush(lo, hi);
                    lo = iv[k].first;
                    hi = iv[k].second;
                }
            }
            flush(lo, hi);
        }
    }
    return cov;
}

}  // namespace

std::vector<double> ellipseCoverage(const std::vector<RcwaEllipse>& shapes,
                                    const std::vector<double>& xe,
                                    const std::vector<double>& ye,
                                    double px, double py, int sub)
{
    // 列方向に走査した結果と、x と y を入れ替えて走査した結果の平均を取る。
    // 片側だけだと x (中点則) と y (厳密) で誤差の出方が違い、正方格子の円で
    // x ↔ y の対称性が O(1/sub²) で破れる (法線入射で TE ≠ TM になる)。
    std::vector<double> a = scanColumns(shapes, xe, ye, px, py, sub);
    std::vector<RcwaEllipse> sw(shapes);
    for (RcwaEllipse& e : sw) {
        std::swap(e.cx, e.cy);
        std::swap(e.rx, e.ry);
    }
    const std::vector<double> b = scanColumns(sw, ye, xe, py, px, sub);
    const size_t nx = xe.size() - 1, ny = ye.size() - 1;
    for (size_t j = 0; j < ny; ++j)
        for (size_t i = 0; i < nx; ++i) {
            double& v = a[j * nx + i];
            v = 0.5 * (v + b[i * ny + j]);
            v = std::min(1.0, std::max(0.0, v));
        }
    return a;
}
