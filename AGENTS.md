# AGENTS.md

このファイルは、AI コーディングエージェントがこのリポジトリで開発・最適化・機能追加を行う際の手引きです。

## 1. プロジェクト概要

`BHraytracer` は、Schwarzschild ブラックホール周囲の光の測地線を 4 次 Runge-Kutta 法（RK4）で数値積分し、降着円盤との交差で色付けを行う C++20 レイトレーサーです。
今後は CPU 側の最適化に加え、OpenGL / GLSL 等を用いたリアルタイム描画への展開を想定しています。

## 2. 物理モデルと単位系・前提

- **計量**: Schwarzschild 計量（球面座標 $(t, r, \theta, \phi)$）
- **単位系**: シュバルツシルト半径 $r_{\text{BH}} = 2M = 1$（したがって $M = 0.5$）
- **主要パラメータ**（[`src/common.h`](src/common.h)）:
  - `rBH = 1`: 事象の地平線半径
  - `worldSize = 30`: 逃散判定半径
  - `dLambda = 0.01`: RK4 アフィンパラメータのステップ幅
  - `rAccretionIn = 3.0 * rBH`, `rAccretionOut = 8.0`, `thicknessTheta = 0.05`: 簡易降着円盤の形状パラメータ
- **回帰基準**: [`tests/test_geodesic.cpp`](tests/test_geodesic.cpp) は物理的な正しさの「物差し」であり、将来の GLSL 移植時にも比較基準として使います。

## 3. ディレクトリ・ターゲット構成

- `src/Vec3.{h,cpp}` / `src/Ray.{h,cpp}`: コア計算ライブラリ（CMake ターゲット `bh_core`）
- `src/main.cpp`: OpenMP 並列レンダラ（CMake ターゲット `BHraytracer`、標準出力に P3 形式の PPM を出力、進捗は `std::cerr`）
- `tests/test_geodesic.cpp`: 測地線積分器の物理回帰テスト（CMake ターゲット `test_geodesic`、CTest 名 `geodesic`）
- `CMakeLists.txt` / `CMakePresets.json`: ビルド・テスト定義（`debug` / `release` プリセット）

## 4. 標準コマンド

```bash
# Release ビルドとテスト（推奨）
cmake --preset release
cmake --build --preset release --parallel
ctest --preset release

# Debug ビルドとテスト
cmake --preset debug
cmake --build --preset debug --parallel
ctest --preset debug

# 画像生成（進捗は stderr に出るため、stdout のみリダイレクトする）
./build/release/BHraytracer > out.ppm
```

## 5. 開発・変更時の注意事項

1. **物理計算の回帰確認を必須とする**
   - `Ray::update()`、`Ray::calcdd2()`、座標変換、定数などを変更した場合は、必ず `ctest --preset release`（および必要に応じ `debug`）を実行し、全項目 PASS を確認してください。
2. **浮動小数点精度を破壊する最適化を安易に入れない**
   - `-ffast-math` のような精度・NaN 挙動を変える最適化フラグはデフォルトで有効にしないでください（ヌル条件・角運動量保存や `std::isnan(r)` 判定に影響します）。
3. **標準出力の汚染を避ける**
   - `BHraytracer` は PPM 画像データを `std::cout` に出力します。ログやデバッグ出力は必ず `std::cerr` に出してください。
4. **コードフォーマット**
   - 新規コード・変更箇所は `.clang-format`（2スペースインデント）に合わせてください。無関係な既存行への一括フォーマットは差分が大きくなるため避けてください。
5. **非標準拡張を避ける**
   - `CMAKE_CXX_EXTENSIONS OFF`（C++20 標準準拠）を維持し、`M_PI` などの非標準マクロではなく `<numbers>` の `std::numbers::pi` 等を使用してください。
