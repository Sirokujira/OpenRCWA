#pragma once
// ShapeRaster.h — 円・楕円・矩形の層断面をセル格子の占有率へ変換する。
//
// .ofd 経路 (sol/rcwa_bridge.cpp) の rcwashape で使う。RCWA コア (Layer) は
// 区分一定のセル格子しか受け取らないので、曲線の境界はセルの占有率 f で表し、
// セルの誘電率を f·eps1 + (1−f)·eps2 にする (面積加重)。中心で判定する階段近似
// (.orcwa 経路の RCWADriver) より Fourier 係数の収束が速い。
//
// 形状は周期的に折り返す: 中心が周期の端にある円は隣の周期にも現れる
// (六方格子を長方形セル + 中心と角の円で書ける)。重なった形状は和集合。
// 矩形は辺の位置をセル境界に入れれば占有率が 0 / 1 になり厳密に表せる
// (sol/rcwa_bridge.cpp の commonEdges がそうしている)。十字は矩形 2 つの和集合。
//
// 占有率の求め方: セルを x 方向に sub 本の細い列に分け (中点則)、各列では
// 形状の y 方向の区間 (楕円の弦、矩形の高さ、傾いた矩形の切り口) を解析的に求めて [y0, y1] に切り詰め、
// 区間の和集合の長さを足す。誤差は O(1/sub²)。x と y を入れ替えた走査との
// 平均を取るので、x ↔ y を入れ替えた形状の占有率は転置と厳密に一致する。

#include <vector>

struct RcwaEllipse {
    double cx = 0, cy = 0;   // 中心 (周期内の座標。範囲外は周期で折り返す)
    double rx = 0, ry = 0;   // 半径 (円は rx = ry)。0 < rx <= Λx, 0 < ry <= Λy
    bool rect = false;       // true = 矩形。rx, ry は半幅 (全幅 <= 周期)
    double angle = 0;        // 矩形の回転 [rad] (反時計回り、0 = 軸に平行)。円・楕円は使わない。
                             // 傾いた矩形は外接する長方形の半幅が周期以下であること
};

// 境界 xe (0 .. px) / ye (0 .. py) のセル (j 行 = y, i 列 = x) ごとに、
// shapes の和集合が占める面積の割合 [0, 1] を返す。戻り値は ye.size()-1 行 ×
// xe.size()-1 列を行優先で並べたもの (cov[j * nx + i])。
std::vector<double> ellipseCoverage(const std::vector<RcwaEllipse>& shapes,
                                    const std::vector<double>& xe,
                                    const std::vector<double>& ye,
                                    double px, double py, int sub = 16);
