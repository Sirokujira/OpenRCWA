# CLAUDE.md — OpenRCWA

RCWA (厳密結合波解析) + FDTD 互換入力の光学ソルバー (C++/C)。
OpenFDTD-X (GUI) から QProcess で起動される処理カーネル。

実行ファイルは 2 系統ある:

- **`orcwa`** — FDTD ソルバ。`.ofd` 入力。`rcwa` / `rcwalayer` キーがあれば
  `sol/rcwa_bridge.cpp` 経由で RCWA コアに分岐し `rcwa_efficiency.csv` を出す。
- **`orcwa_rcwa`** — RCWA 専用ドライバ。`.orcwa` 入力 (`rcwa/RCWAInput` /
  `rcwa/RCWADriver`)。斜め入射・2D 格子・任意偏波・場出力に対応。

`orcwa` は CUDA / MPI の有無によらず**常にビルドされる**。CUDA / MPI 版
(`orcwa_cuda` / `orcwa_mpi` / `orcwa_cuda_mpi`) は FDTD 専用で、RCWA 入力は
「orcwa を使え」と案内して止まる (案内先は同じビルドの `bin/orcwa`)。

## ビルド / テスト

```bash
cmake -B build -DCMAKE_BUILD_TYPE=Release -DWITH_CUDA=OFF -DWITH_MPI=OFF
cmake --build build -j"$(nproc)"

# dipole スモーク (FDTD)
mkdir -p /tmp/smoke && cp data/sample/dipole.ofd /tmp/smoke/ && cd /tmp/smoke
$OLDPWD/bin/orcwa -n 2 dipole.ofd && grep "normal end" orcwa.log

# RCWA コア (grating): 全周波数・両偏波で |R+T-1| <= 3e-3 (エネルギー保存)
cp data/sample/grating.ofd /tmp/smoke/ && cd /tmp/smoke
$OLDPWD/bin/orcwa -n 2 grating.ofd && cat rcwa_efficiency.csv

# RCWA 単体テスト (パーサ/ドライバ/場出力)
./bin/tests/test_rcwa_input

# core/ の積分器 (解析解・2 次収束・積分器どうしの一致)
./bin/tests/test_core_integrators

# RCWA の回帰テスト一式 (上の 2 本 + .ofd 経路の 2D / 分散 / 次数別効率)
ctest --test-dir build
```

- `test_rcwa_input` の終了コード = 失敗数。`All tests PASSED` が成功の目印。
  テストは `CHECK` マクロで失敗を数え、`main` の戻り値 = 失敗数。
- ソルバの進捗ログが大量に出るため、確認時は
  `grep -v "compute interface\|begin to solve\|scatter matrices\|layer state"` で除去する。
- **物理変更をしたら必ずエネルギー保存 (無損失で R+T≈1) のテストを通すこと。**
  解析解 (Fresnel / Brewster / エネルギー保存) との比較を
  `tests/test_rcwa_input.cpp` に追加する。
- 新キーワードはパース単体テスト + solve までの結合テストの両方を書く。

## 実行 (orcwa_rcwa)

```bash
./bin/orcwa_rcwa [-o out.csv] [-v] \
    [-field Ez -slice xz -scoord 0 -sopt mod] [-device] input.orcwa
```

## ディレクトリ構成

| パス | 内容 |
|---|---|
| `rcwa/` | RCWA エンジン本体 (`RCWASolver`, `Layer`, Fourier ソルバ, `MKLEigenSolver.hpp`) と `.orcwa` パーサ (`RCWAInput`) / ドライバ (`RCWADriver`) |
| `sol/` | FDTD 処理本体 (C) + `rcwa_bridge.cpp` (`.ofd` → RCWA コア) |
| `src/` | 実行ファイルの main (`sol_Main.c` = orcwa, `rcwa_Main.cpp` = orcwa_rcwa) |
| `core/` | 積分器・レイヤサンプラ (導波モード基底の別系統。テストからのみ到達) |
| `include/` | FDTD 共通ヘッダ |
| `python/` | FDTD ソルバ (Python + Numba)・入力生成スクリプト |
| `cuda/`, `cuda_mpi/`, `gpu/` | GPU 実装 |
| `gdstk/` | GDSII 読み込みライブラリ (ベンダリング) |
| `post/` | ポスト処理 (`orcwa_post`) |
| `tests/` | 単体テスト (`test_rcwa_input.cpp` が RCWA 系の主テスト) |
| `ci/`, `data/sample/` | CI 用スモークテスト入力 |

## RCWA コアの規則 (数値安定性 — 実際に踏んだもの)

- `.ofd` 入力キー: `rcwa = <Nx> <period_x[m]> [<Ny> <period_y[m]>]` /
  `rcwalayer = <eps1r> <eps2r> <fill> <thickness[m]> [<eps1i> <eps2i> [<fill_y>]]` /
  `rcwaincidence = <θ> <φ>` (無ければ `planewave = <θ> <φ> <pol>` の θ φ。
  `planewave` は FDTD の入射方向と共用で意味が違うため GUI は `rcwaincidence` を
  書く。検証 `ci/check_rcwa_ofd_incidence.py`)。`Ny period_y` を書くと 2D 格子 (層は eps1 の矩形
  `[0, fill·Λx]×[0, fill_y·Λy]`、`fill_y` 既定 1 = y 一様)。層ごとに fill が違って
  よい (ブリッジが全層共通のセル格子を作る。以前は fill 混在で落ちていた)。
  **厚みは物理長** (γ = k0·neff スケーリング前提)。誘電率の虚部は省略可
  (正 = 損失、実部が負の金属も可)。`planewave` の pol は無視され、TE/TM 両方を
  常に出力する。分散材料は `rcwadispersion = <layer> <side(1|2)> <einf> <ae> <be> <ce>`
  (`.orcwa` の `material_dispersion` と同じ式・意味付け)。円・楕円・矩形の層は
  `rcwashape = <layer> circle <cx> <cy> <r>` / `... ellipse <cx> <cy> <rx> <ry>` /
  `... rect <cx> <cy> <wx> <wy> [<角度 deg>]` (全幅。辺を格子に足すので厳密。十字は 2 つ。
  角度は反時計回りで省略時 0、90° の倍数以外は円と同じ面積加重)
  (2D 格子のみ、内側 eps1・外側 eps2、周期で折り返し、複数で和集合。境界セルは
  面積加重 `rcwa/ShapeRaster`、格子は `rcwaraster` 等分 = 既定 64。形状が無ければ
  格子を足さず従来とビット一致。検証 `ci/check_rcwa_ofd_shapes.py`)。多角形など
  その他の形は `.orcwa` + `orcwa_rcwa`。2D / 分散の検証は `ci/check_rcwa_ofd2d.py` / `ci/check_rcwa_ofd_dispersion.py`。
  回折次数ごとの効率は `rcwa_orders.csv` と HDF5 の `/rcwa/R_orders`・`T_orders`
  (検証 `ci/check_rcwa_ofd_orders.py`)。位相つきの複素振幅は `rcwa_amplitudes.csv`
  (基準は反射 = 最初・透過 = 最後の界面。検証 `ci/check_rcwa_ofd_amplitudes.py`)。
  GUI が読む `rcwa_efficiency.csv` の 6 列は変えない。
- 固有値ソルバーは `rcwa/MKLEigenSolver.hpp` の 3 分岐
  (MKL / LAPACKE / Eigen フォールバック)。**±m 次数の縮退固有値**で
  固有ベクトル基底が不良条件になり回折効率が発散する事象があるため、
  Eigen 経路には対角への非一様微小摂動 (~1e-11·‖A‖)、LAPACKE 経路には
  残差検算 ‖A·V−V·D‖ + Eigen 解き直しが入っている。**外さない**。
- 鏡像対称な構造は `rcwa/MirrorSymmetry.cpp` が偶奇に分けて解く (`solve()` と同じ答え)。
  層の扱いや漸化式を変えるときは `solve()` と両方を直す。詳細は `AGENTS.md`。
- `EIGEN_DONT_PARALLELIZE` は OpenMP との競合回避。外さない。
- エネルギー保存 (R+T=1) チェックを新機能でも維持する。
- LAPACKE 経路は相対残差 ≤ 1e-8 を毎回検算し、外れたら Eigen で解き直す。
  macOS/arm64 では相対残差 O(1) で検算に落ちる事象を CI で実測
  (結果は Eigen 解き直しで正しい)。geev は col-major で呼び、一度落ちたら
  プロセス内は Eigen に粘着する。
  詳細と切り分け手順は `AGENTS.md` の「数値安定性」節。

## 重要な物理・実装規約

詳細は `.claude/rules/rcwa-conventions.md` を参照 (rcwa/ 配下を触ると自動ロード)。
エージェント向けの同内容は `AGENTS.md` にもある。要点:

- **時間規約は exp(−iωt)**: 損失媒質は誘電率の**正**の虚部。負の虚部は利得になる。
- **内部単位は μm**: `.orcwa` はメートル指定で、パース時に μm へ変換される。
- **エネルギー正規化は `1/kzinc`**: 偏波ベクトルと対で決まっており、片方だけ
  変えると斜め入射で R+T≠1 になる。
- **材料インデックス**: 0=空気, 1=PEC, 2以降がユーザ定義 (`material` 行の順)。
  複素誘電率は `material_eps = m epsr epsi` / `material_index = m n k` で直接指定できる。
- **RCWA は周期境界のみ**: `pbc=0` は警告の上で無視される。
- **偏波指定**: `planewave = θ φ pol [psi]` — pol は 1=TM(p), 2=TE(s),
  3=psi[deg] の直線偏波 (0=TM, 90=TE), 4=右円偏波, 5=左円偏波。
- **磁性材料**: `material = type epsr esgm amur msgm` の amur/msgm が効く。
  `material_mu = m mur [mui]` でも直接指定できる。μ=1 の問題は高速経路を通る。
- **多極分散**: `material_dispersion` を同じ材料に複数行書くと極が**加算**される
  (`eps = einf + Σ_p ae_p²/(ce_p²−ω²−i·be_p·ω)`)。導電率項とも加算される。
- **RCWA 入力に `orcwa_post` は使えない**。`rcwalayer` を含む `.ofd` では
  `orcwa` が RCWA コアに分岐し `rcwa_efficiency.csv` のみを出力する
  (時間領域の `orcwa.out` は作らない)。`orcwa_post` は `rcwalayer` を検出して
  「ポスト処理なし」と表示し**正常終了 (exit 0)** する。ソルバ後に必ず post を
  呼ぶ GUI の流れを壊さないための仕様なので、エラーに戻さないこと。
- サンプル入力は `data/sample/` (解析解つき)。一覧は `AGENTS.md` を参照。
- **HDF5 (`time_series_data.h5`) は FDTD と RCWA で中身が違う**。GUI は
  `/metadata/solver_mode` の有無で判別する (RCWA のみ存在)。RCWA は
  `/rcwa/spectrum` に compound `[npol][NFreq]` = `{frequency, lambda, R, T, A}`
  を書く。CSV も従来どおり並行出力する。詳細は `AGENTS.md`。

## 発熱量密度 `P_loss` (FDTD)

- `P = 1/2 sigma_e |E|^2 + 1/2 sigma_m |H|^2`。**導電率はセルごとの材料から引く**
  (`iEx`/`iEy`/`iEz`, `iHx`/`iHy`/`iHz` で成分ごとに `Material[id].esgm` / `.msgm`)。
  実装は `sol/powerloss.c` に 1 本化。
- 無損失入力 (`dipole.ofd` = PEC+空気) では**全セル厳密に 0** になること。
  旧実装は材料 0 固定 + `mu''=1e-3` のマジック定数で 2.5e11 W/m^3 を返していた。
- 検証は `ci/check_ploss.py lossless|lossy`。損失材ありのサンプルは
  `data/sample/lossy_block.ofd`。
- `P_loss` は直列 / MPI / CUDA / CUDA+MPI の 4 ビルドすべてが出す。
- **HDF5 のデータセットは 4 ビルドで揃える**。`/data%06d` = `E`/`H`/`P`/`P_loss`、
  `/metadata` に `Reflection` (セルごとの屈折率)。GUI は同じファイルを
  読むので、片方にしか無いと機能が黙って落ちる。新規追加は 4 本すべてに入れる。
- 遠方界用の `Surface` は HDF5 に**出さない** (`solve()` の時点では `NSurface = 0`
  で常に全要素 0 だった。設定は後段の `outputChars()`)。遠方界は `orcwa.out` 経由。

## 移植性

- C99 VLA 禁止 (MSVC)。libm は `MATH_LIB` 変数経由 (MSVC では空)。C++ ランタイムは
  CMake が自動でリンクするので `stdc++` を明示しない。MSVC は `/bigobj` 必須
  (Eigen 多用の翻訳単位が C1128 になる)。
- orcwa 本体の RCWA コア (`rcwa/*.cpp`) は常にビルドされる。テスト側は 2 段階:
  - `WITH_RCWA` (既定 ON) — `orcwa_rcwa` + `test_rcwa_input`。
    `rcwa/*.cpp` にしか依存しないので **Windows でもビルド・実行できる**。
  - `WITH_RCWA_LEGACY_TESTS` (既定 ON、MSVC は OFF) — gdstk/core 依存の旧テスト
    (`test_gds_cpu` など)。`gdstk/utils.cpp` が LAPACK の `dgesv_` を直接呼び、
    Windows に標準 LAPACK が無いため OFF。有効化には vcpkg で LAPACK が要る。
- **テストのテンポラリファイルは `tmpPath()` 経由** (Windows に `/tmp` は無い)。
- **libc++ でしか出ないコンパイルエラーがある** (Eigen の 1×1 `Product` →
  `std::complex` 暗黙変換など)。Linux CI で
  `clang++ -stdlib=libc++ -fsyntax-only` の先行チェックを実行している。
- Windows の固有値計算は Eigen フォールバック経路 (縮退対策の対角摂動あり)。
  **vcpkg での LAPACKE 導入は 2 回試行してどちらも不成立** (2026-07 実測):
  `lapack` ポートは lapacke.h を提供せず、`lapack-reference` ポートは
  VS 同梱 flang が LAPACK 3.12.1 の sgedmd.f90 をコンパイルできない
  (flang のバグ)。vcpkg/LLVM 側の修正が入るまで再挑戦しないこと。
- macOS は Homebrew lapack (keg-only) の LAPACKE を明示指定しているが、
  **macOS/arm64 の Homebrew LAPACKE は壊れた固有ベクトルを返す** (残差 O(1)、
  col-major でも同値で再現 = ラッパ層は無関係と CI で確定)。検算 + 粘着
  フォールバックにより実効的には Eigen 経路で動く。Homebrew lapack の
  更新時に build-macos ログの `unreliable` で再評価する。

## MPI (`orcwa_mpi`)

- `WITH_MPI=ON` には**並列 HDF5** が要る (`libhdf5-openmpi-dev` +
  `-DHDF5_PREFER_PARALLEL=ON`)。直列 HDF5 だと configure が FATAL_ERROR にする。
- 並列 HDF5 では `H5Gcreate` / `H5Dcreate` は**集団操作**で、**データ空間の
  次元が全 rank で一致していなければならない**。rank ローカルな値
  (`NN`, `NGline` など) を次元に使うと、**均等分割では通り不均等分割
  (n=4, n=7 など) でだけ `H5Fclose` がデッドロックする**。データセットを
  足すときは次元に使う変数が全 rank で同じか必ず確認する。
- 給電点・観測点の波形は担当 rank にしか溜まらないので、出力前に
  `comm_feed()` / `comm_point()` で rank 0 に集める。
- **`_MPI` は MPI 版のターゲットにだけ付ける** (全体定義にしない)。同じビルドで
  直列の `orcwa` を並べて作るため。
- 並列 HDF5 の `hdf5.h` は `mpi.h` を取り込むので、`HDF5::HDF5` に `MPI::MPI_C`
  を INTERFACE で足している。外すと `WITH_MPI=ON` の全ターゲットビルドが
  `orcwa_post` / `orcwa` の `mpi.h: No such file or directory` で落ちる。
- 検証は `ci/compare_h5.py <serial.h5> <mpi.h5>`。詳細は `AGENTS.md`。

## CI

`.github/workflows/ci.yml`: Linux / macOS / Windows / MPI。
3 ジョブとも FDTD スモーク・RCWA grating スモークに加えて
`test_rcwa_input` (単体) と `orcwa_rcwa` の Fresnel スモークを実行する
(固有値の経路が Linux/macOS = LAPACKE、Windows = Eigen フォールバックと
異なるため、3 プラットフォームで解析解との一致を確認する意味がある)。
Linux ジョブはさらに libc++ 構文チェック (macOS 互換性の先行検出) と、
FDTD 平面波入射の検証 (`pec_sphere_rcs.ofd` の後方散乱 RCS を Mie 級数と比較、
`ci/check_mie.py`) を行う。MPI ジョブも斜め入射・H 偏波で同じ比較をする。
`build-mpi` ジョブは MPI 構成で**全ターゲット**をビルドし (`orcwa` /
`orcwa_mpi` / `orcwa_post` が揃い、`_MPI` が `orcwa_mpi` にだけ付くこと)、
MPI 構成の `orcwa` で RCWA を解く。さらに MPI ビルドを不均等分割 (n=4, 7) を
含め、無損失 (`dipole.ofd`) と損失材あり (`lossy_block.ofd`) の両方で実行し、
`ci/compare_h5.py` で直列版と HDF5 出力が一致することを確認する。
タグ `v*` push で Release にバイナリ添付。

## Git 運用

- 指定された作業ブランチで開発し `git push -u origin <branch>` でプッシュする。
- 明示的に依頼されない限り Pull Request は作成しない。
- コミットメッセージは変更内容を具体的に (物理的な修正は理由も書く)。
