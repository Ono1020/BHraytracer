// 測地線積分器の物理検証テスト
//
// このリポジトリの Ray クラス (Schwarzschild 測地線の RK4 積分) が
// 解析的に知られた結果および衝突判定仕様と一致するかを確認する回帰テスト。
// OpenGL/GLSL への移植時には、移植先の出力とこのテストの期待値を比べる
// 「物差し」として使うことを想定している。
//
// 単位系: このコードでは Schwarzschild 半径 rBH = 1 なので M = 0.5。
// 測地線単体のテストでは judgeCollision() を使わず (円盤との衝突を含むため)、
// テスト側で r の範囲だけを見て終端判定を行う。
//
// ビルドと実行: リポジトリのルートで
// `cmake --preset release && cmake --build --preset release --parallel && ctest --preset release`

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <numbers>

#include "Ray.h"
#include "Vec3.h"

namespace {

int failures = 0;

void check(const char *name, bool ok, const char *detail) {
  std::printf("[%s] %s: %s\n", ok ? "PASS" : "FAIL", name, detail);
  if (!ok) failures++;
}

const double M = 0.5; // rBH = 2M = 1

// 球面座標の微分から直交座標の進行方向を復元する (大きさは不問)
Vec3 cartDir(const Ray &ray) {
  double st = sin(ray.theta), ct = cos(ray.theta);
  double sp = sin(ray.phi), cp = cos(ray.phi);
  Vec3 er(st * cp, st * sp, ct);
  Vec3 et(ct * cp, ct * sp, -st);
  Vec3 ep(-sp, cp, 0.0);
  return ray.dr * er + (ray.r * ray.dtheta) * et +
         (ray.r * st * ray.dphi) * ep;
}

// Schwarzschild 計量に対するヌル条件 g_μν (dx^μ/dλ)(dx^ν/dλ) の残差を返す (理想値 0)
double nullNorm(const Ray &ray) {
  double f = 1 - rBH / ray.r;
  double cdt = ray.E / f;
  return -f * cdt * cdt + ray.dr * ray.dr / f +
         ray.r * ray.r * (ray.dtheta * ray.dtheta +
                          sin(ray.theta) * sin(ray.theta) * ray.dphi * ray.dphi);
}

// 方位角方向の保存角運動量 L_z = r^2 sin^2(θ) (dφ/dλ) を返す
double angMomentum(const Ray &ray) {
  return ray.r * ray.r * sin(ray.theta) * sin(ray.theta) * ray.dphi;
}

// 全角運動量の 2 乗 L^2 = r^4 ((dθ/dλ)^2 + sin^2(θ) (dφ/dλ)^2) を返す
// 球対称時空では軌道面が傾いていても L^2 と L_z の双方が保存される
double totalAngMomentumSq(const Ray &ray) {
  double st = sin(ray.theta);
  double angularSq = ray.dtheta * ray.dtheta + st * st * ray.dphi * ray.dphi;
  double r2 = ray.r * ray.r;
  return r2 * r2 * angularSq;
}

// 任意の初期位置・方向から光線を積分する汎用ヘルパー
// 戻り値: true = 逃散 (r > 250), false = 捕獲 (r < rBH) またはステップ上限到達
bool shootRay(const Vec3 &startPos, const Vec3 &startDir, Ray &rayOut, long &stepsOut) {
  Ray ray(startPos, startDir);
  long steps = 0;
  while (ray.r >= rBH && ray.r <= 250.0 && steps < 3000000) {
    ray.update();
    steps++;
  }
  rayOut = ray;
  stepsOut = steps;
  return ray.r > 250.0;
}

// 赤道面 (z = 0) 内で x = -100 から +x 方向に y = b のオフセットで光線を発射する
bool shoot(double b, Ray &rayOut, long &stepsOut) {
  return shootRay(Vec3(-100.0, b, 0.0), Vec3(1.0, 0.0, 0.0), rayOut, stepsOut);
}

} // namespace

int main() {
  char buf[256];
  double equatorialB10Measured = 0.0;

  // ---- 1. 光の曲がり角 ----
  // 弱場の展開: δ = 4M/b + (15π/4)(M/b)^2 + O((M/b)^3)
  for (double b : {10.0, 20.0, 40.0}) {
    Ray ray;
    long steps;
    bool escaped = shoot(b, ray, steps);
    Vec3 out = unitVector(cartDir(ray));
    double measured = acos(std::max(-1.0, std::min(1.0, out.e[0])));
    if (b == 10.0) equatorialB10Measured = measured;
    double expected = 4.0 * M / b + (15.0 * std::numbers::pi / 4.0) * (M / b) * (M / b);
    double rel = std::abs(measured - expected) / expected;
    std::snprintf(buf, sizeof(buf),
                  "b=%.0f measured=%.5f rad expected=%.5f rad rel=%.4f",
                  b, measured, expected, rel);
    check("bending angle", escaped && rel < 0.05, buf);
  }

  // ---- 2. 影の大きさ (捕獲される最大のインパクトパラメータ) ----
  // 理論値 (無限遠発射): b_crit = 3√3 M ≈ 2.5981
  // 二分探索 (14 反復で探索幅 < 1e-4) で境界を特定する。
  // ただし shoot() は有限距離 x = -100 から発射しているため、理論値に対して
  // O(M/100) 程度の系統差が生じる。この系統差を考慮し許容誤差は 0.05 とする。
  {
    double lo = 2.0; // 捕獲側
    double hi = 3.2; // 逃散側
    Ray tmpRay;
    long tmpSteps = 0;
    bool loCaptured = !shoot(lo, tmpRay, tmpSteps);
    bool hiEscaped = shoot(hi, tmpRay, tmpSteps);
    for (int iter = 0; iter < 14; iter++) {
      double mid = 0.5 * (lo + hi);
      if (shoot(mid, tmpRay, tmpSteps)) {
        hi = mid;
      } else {
        lo = mid;
      }
    }
    double expected = 3.0 * sqrt(3.0) * M;
    std::snprintf(buf, sizeof(buf),
                  "captured boundary lo=%.5f hi=%.5f expected=%.4f",
                  lo, hi, expected);
    check("shadow size",
          loCaptured && hiEscaped && std::abs(lo - expected) < 0.05,
          buf);
  }

  // ---- 3. フォトン球の円軌道と保存量 ----
  // r = 3M = 1.5 に接線方向の光子を置くと、周回し続ける (不安定平衡)。
  {
    Ray ray(Vec3(1.5, 0.0, 0.0), Vec3(0.0, 1.0, 0.0));
    double L0 = angMomentum(ray);
    double rmin = ray.r, rmax = ray.r;
    double maxNull = 0.0, maxL = 0.0;
    const long steps = 200000;
    for (long i = 0; i < steps; i++) {
      ray.update();
      rmin = std::min(rmin, ray.r);
      rmax = std::max(rmax, ray.r);
      maxNull = std::max(maxNull, std::abs(nullNorm(ray)));
      maxL = std::max(maxL, std::abs((angMomentum(ray) - L0) / L0));
    }
    std::snprintf(buf, sizeof(buf),
                  "r in [%.6f, %.6f], max|null|=%.3e, max|L drift|=%.3e",
                  rmin, rmax, maxNull, maxL);
    check("photon sphere", rmin > 1.499 && rmax < 1.501 && maxNull < 1e-9 &&
                               maxL < 1e-9,
          buf);
  }

  // ---- 4. 近接通過 (b=5) での保存量ドリフト ----
  // calcdd2 が RK4 の中間ステージで f と dt/dλ を再計算しない実装では、
  // このテストの |null| が 1e-4 程度まで悪化して FAIL する (回帰検出用)。
  {
    Ray ray(Vec3(-100.0, 5.0, 0.0), Vec3(1.0, 0.0, 0.0));
    double L0 = angMomentum(ray);
    double maxNull = 0.0, maxL = 0.0;
    long steps = 0;
    while (ray.r >= rBH && ray.r <= 250.0 && steps < 3000000) {
      ray.update();
      steps++;
      maxNull = std::max(maxNull, std::abs(nullNorm(ray)));
      maxL = std::max(maxL, std::abs((angMomentum(ray) - L0) / L0));
    }
    std::snprintf(buf, sizeof(buf),
                  "steps=%ld, max|null|=%.3e, max|L drift|=%.3e", steps,
                  maxNull, maxL);
    check("invariants (close pass)", maxNull < 1e-9 && maxL < 1e-9, buf);
  }

  // ---- 5. 3D 傾斜面テスト (dtheta != 0, 1/tan(theta) 項の検証) ----
  // 赤道面テストでは theta = π/2, dtheta = 0 に固定されるため、
  // x 軸周りに 45° 傾けた軌道面 (極軸 θ = 0, π を通過しない) で発射し、
  // 球対称性 (曲がり角の一致) および全角運動量 L^2・L_z・ヌル条件の保存を検証する。
  {
    const double tilt = std::numbers::pi / 4.0;
    const double cosTilt = cos(tilt);
    const double sinTilt = sin(tilt);

    // 5a. b = 10.0: 赤道面 b=10.0 との曲がり角一致・弱場展開・保存量確認
    {
      const double b = 10.0;
      Ray ray(Vec3(-100.0, b * cosTilt, b * sinTilt), Vec3(1.0, 0.0, 0.0));
      double Lz0 = angMomentum(ray);
      double L20 = totalAngMomentumSq(ray);
      double maxNull = 0.0, maxLzDrift = 0.0, maxL2Drift = 0.0, maxAbsDtheta = 0.0;
      long steps = 0;
      while (ray.r >= rBH && ray.r <= 250.0 && steps < 3000000) {
        ray.update();
        steps++;
        maxNull = std::max(maxNull, std::abs(nullNorm(ray)));
        maxLzDrift = std::max(maxLzDrift, std::abs((angMomentum(ray) - Lz0) / Lz0));
        maxL2Drift = std::max(maxL2Drift, std::abs((totalAngMomentumSq(ray) - L20) / L20));
        maxAbsDtheta = std::max(maxAbsDtheta, std::abs(ray.dtheta));
      }
      bool escaped = (ray.r > 250.0);
      Vec3 out = unitVector(cartDir(ray));
      double measured = acos(std::max(-1.0, std::min(1.0, out.e[0])));
      double expected = 4.0 * M / b + (15.0 * std::numbers::pi / 4.0) * (M / b) * (M / b);
      double rel = std::abs(measured - expected) / expected;
      double eqDiff = std::abs(measured - equatorialB10Measured);
      std::snprintf(buf, sizeof(buf),
                    "b=10 eqDiff=%.3e max|dtheta|=%.3e max|null|=%.3e max|Lz|=%.3e max|L2|=%.3e",
                    eqDiff, maxAbsDtheta, maxNull, maxLzDrift, maxL2Drift);
      check("inclined plane (b=10)",
            escaped && rel < 0.05 && eqDiff < 1e-6 && maxAbsDtheta > 1e-4 &&
                maxNull < 1e-9 && maxLzDrift < 1e-9 && maxL2Drift < 1e-9,
            buf);
    }

    // 5b. b = 5.0: 近接通過での 3D 保存量ドリフト確認
    {
      const double b = 5.0;
      Ray ray(Vec3(-100.0, b * cosTilt, b * sinTilt), Vec3(1.0, 0.0, 0.0));
      double Lz0 = angMomentum(ray);
      double L20 = totalAngMomentumSq(ray);
      double maxNull = 0.0, maxLzDrift = 0.0, maxL2Drift = 0.0, maxAbsDtheta = 0.0;
      long steps = 0;
      while (ray.r >= rBH && ray.r <= 250.0 && steps < 3000000) {
        ray.update();
        steps++;
        maxNull = std::max(maxNull, std::abs(nullNorm(ray)));
        maxLzDrift = std::max(maxLzDrift, std::abs((angMomentum(ray) - Lz0) / Lz0));
        maxL2Drift = std::max(maxL2Drift, std::abs((totalAngMomentumSq(ray) - L20) / L20));
        maxAbsDtheta = std::max(maxAbsDtheta, std::abs(ray.dtheta));
      }
      bool escaped = (ray.r > 250.0);
      std::snprintf(buf, sizeof(buf),
                    "b=5 steps=%ld max|dtheta|=%.3e max|null|=%.3e max|Lz|=%.3e max|L2|=%.3e",
                    steps, maxAbsDtheta, maxNull, maxLzDrift, maxL2Drift);
      check("inclined plane (close pass b=5)",
            escaped && maxAbsDtheta > 1e-4 && maxNull < 1e-9 &&
                maxLzDrift < 1e-9 && maxL2Drift < 1e-9,
            buf);
    }
  }

  // ---- 6. 衝突判定・降着円盤テスト (judgeCollision / mainLoop) ----
  // 逃散と捕獲はどちらも描画色が黒 (0, 0, 0) になるため、色に加えて終了時の r の範囲も確認する。
  {
    // 6a. 降着円盤ヒット: 円盤の真上から垂直に入射
    Ray diskRay(Vec3(0.0, 5.0, 2.0), Vec3(0.0, 0.0, -1.0));
    diskRay.mainLoop();
    bool isOrange = (diskRay.color.e[0] == 255.0 &&
                     diskRay.color.e[1] == 100.0 &&
                     diskRay.color.e[2] == 0.0);
    bool inDisk = (diskRay.r >= rAccretionIn && diskRay.r <= rAccretionOut &&
                   std::abs(diskRay.pos.e[2]) < thicknessTheta);
    std::snprintf(buf, sizeof(buf),
                  "r=%.3f z=%.4f color=(%.0f,%.0f,%.0f)",
                  diskRay.r, diskRay.pos.e[2],
                  diskRay.color.e[0], diskRay.color.e[1], diskRay.color.e[2]);
    check("collision (accretion disk hit)", isOrange && inDisk, buf);

    // 6b. 事象の地平線捕獲: 円盤の内側を通って原点方向へ向かう光線
    Vec3 captureStart(-10.0, 0.5, 2.0);
    Ray captureRay(captureStart, unitVector(-captureStart));
    captureRay.mainLoop();
    bool isCaptureBlack = (captureRay.color.e[0] == 0.0 &&
                           captureRay.color.e[1] == 0.0 &&
                           captureRay.color.e[2] == 0.0);
    bool isCaptured = (captureRay.r < rBH || std::isnan(captureRay.r));
    std::snprintf(buf, sizeof(buf),
                  "r=%.4f color=(%.0f,%.0f,%.0f)",
                  captureRay.r,
                  captureRay.color.e[0], captureRay.color.e[1], captureRay.color.e[2]);
    check("collision (event horizon capture)", isCaptureBlack && isCaptured, buf);

    // 6c. 遠方逃散: 円盤から十分に離れた上空を通過する光線
    Ray escapeRay(Vec3(-10.0, 0.0, 15.0), Vec3(1.0, 0.0, 0.0));
    escapeRay.mainLoop();
    bool isEscapeBlack = (escapeRay.color.e[0] == 0.0 &&
                          escapeRay.color.e[1] == 0.0 &&
                          escapeRay.color.e[2] == 0.0);
    bool isEscaped = (escapeRay.r > worldSize);
    std::snprintf(buf, sizeof(buf),
                  "r=%.4f color=(%.0f,%.0f,%.0f)",
                  escapeRay.r,
                  escapeRay.color.e[0], escapeRay.color.e[1], escapeRay.color.e[2]);
    check("collision (escape)", isEscapeBlack && isEscaped, buf);
  }

  std::printf("%s (%d failure(s))\n",
              failures == 0 ? "ALL TESTS PASSED" : "TESTS FAILED", failures);
  return failures == 0 ? 0 : 1;
}
