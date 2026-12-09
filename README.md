# BHraytracer

Schwarzschild ブラックホール周りの光の測地線を 4 次 Runge-Kutta 法（RK4）で積分する
C++20 CPU レイトレーサー。降着円盤との衝突で色を付ける簡易版。

## 必要環境

- C++20 対応コンパイラ（GCC / Clang）
- CMake 3.21 以上
- Make（`Unix Makefiles` ジェネレータ用）
- OpenMP

## ビルドと実行

CMake プリセット（`release` / `debug`）を使用してビルドします。

```bash
# Release ビルド
cmake --preset release
cmake --build --preset release --parallel

# 1000x1000 の PPM (P3) を標準出力へ生成（進捗は標準エラー出力）
./build/release/BHraytracer > out.ppm
```

Debug ビルドを行う場合は `release` を `debug` に置き換えてください。

## 検証テスト

```bash
ctest --preset release
```

[`tests/test_geodesic.cpp`](tests/test_geodesic.cpp) で、積分器が解析的に知られた結果と
一致するかを確認します:

- 光の曲がり角 (弱場展開 $\delta = 4M/b + (15\pi/4)(M/b)^2$ との比較)
- 影の大きさ (臨界インパクトパラメータ $b = 3\sqrt{3} M$)
- フォトン球 ($r = 3M$) の円軌道の維持と保存量ドリフト
- 近接通過時のヌル条件と角運動量のドリフト

単位系は Schwarzschild 半径 $r_{\text{BH}} = 1$ ($M = 0.5$)。

このテストは、相対論レンダラーを OpenGL / GLSL へ移植する際の
回帰テストとしての利用を想定しています。
