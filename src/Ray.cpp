#include "Ray.h"

Ray::Ray()
{
}

Ray::Ray(Vec3 argPos, Vec3 dir)
{
  this->pos = argPos;
  this->posDir = dir;

  // 直交座標の初期位置を球面座標 (r, θ, φ) へ変換
  polarCoordinateTransformer();

  // 直交座標の方向ベクトルを球面座標の正規直交基底 (e_r, e_θ, e_φ) へ射影し、
  // 座標微分 (dr/dλ, dθ/dλ, dφ/dλ) を求める
  dr = sin(theta) * cos(phi) * posDir.e[0] + sin(theta) * sin(phi) * posDir.e[1] + cos(theta) * posDir.e[2];
  dtheta = (cos(theta) * cos(phi) * posDir.e[0] + cos(theta) * sin(phi) * posDir.e[1] - sin(theta) * posDir.e[2]) / r;
  dphi = (-sin(phi) * posDir.e[0] + cos(phi) * posDir.e[1]) / (r * sin(theta));

  // ヌル測地線条件 g_μν (dx^μ/dλ)(dx^ν/dλ) = 0 から時間成分 c dt/dλ と保存エネルギー E を算出
  double f = 1 - rBH / r;
  double cdt = sqrt((dr * dr) / (f * f) + (r * r) / f * (dtheta * dtheta + sin(theta) * sin(theta) * dphi * dphi));
  E = f * cdt;
}

void Ray::mainLoop()
{
  while (!this->judgeCollision())
  {
    this->update();
  }
  return;
}

void Ray::update()
{
  f = 1 - rBH / r;
  cdt = E / f;

  // 4 次 Runge-Kutta 法（RK4）の各ステージを評価
  dd2 k1 = calcdd2(r, theta, phi, dr, dtheta, dphi);
  dd2 k2 = calcdd2(r + 0.5 * dLambda * k1.dr,
                   theta + 0.5 * dLambda * k1.dtheta,
                   phi + 0.5 * dLambda * k1.dphi,
                   dr + 0.5 * dLambda * k1.d2r,
                   dtheta + 0.5 * dLambda * k1.d2theta,
                   dphi + 0.5 * dLambda * k1.d2phi);
  dd2 k3 = calcdd2(r + 0.5 * dLambda * k2.dr,
                   theta + 0.5 * dLambda * k2.dtheta,
                   phi + 0.5 * dLambda * k2.dphi,
                   dr + 0.5 * dLambda * k2.d2r,
                   dtheta + 0.5 * dLambda * k2.d2theta,
                   dphi + 0.5 * dLambda * k2.d2phi);
  dd2 k4 = calcdd2(r + dLambda * k3.dr,
                   theta + dLambda * k3.dtheta,
                   phi + dLambda * k3.dphi,
                   dr + dLambda * k3.d2r,
                   dtheta + dLambda * k3.d2theta,
                   dphi + dLambda * k3.d2phi);

  // 重み付き平均で球面座標と 1 階微分を更新
  r += (dLambda / 6.0) * (k1.dr + 2.0 * k2.dr + 2.0 * k3.dr + k4.dr);
  theta += (dLambda / 6.0) * (k1.dtheta + 2.0 * k2.dtheta + 2.0 * k3.dtheta + k4.dtheta);
  phi += (dLambda / 6.0) * (k1.dphi + 2.0 * k2.dphi + 2.0 * k3.dphi + k4.dphi);
  dr += (dLambda / 6.0) * (k1.d2r + 2.0 * k2.d2r + 2.0 * k3.d2r + k4.d2r);
  dtheta += (dLambda / 6.0) * (k1.d2theta + 2.0 * k2.d2theta + 2.0 * k3.d2theta + k4.d2theta);
  dphi += (dLambda / 6.0) * (k1.d2phi + 2.0 * k2.d2phi + 2.0 * k3.d2phi + k4.d2phi);

  // 衝突判定や位置参照のため、更新後の球面座標を直交座標へ変換
  pos.e[0] = r * sin(theta) * cos(phi);
  pos.e[1] = r * sin(theta) * sin(phi);
  pos.e[2] = r * cos(theta);
}

bool Ray::judgeCollision()
{
  // 1. 簡易降着円盤（動径が [rAccretionIn, rAccretionOut] かつ |z| < thicknessTheta）との交差判定
  bool isRInRange = (r >= rAccretionIn && r <= rAccretionOut);
  bool isHeightInRange = (std::abs(pos.e[2]) < thicknessTheta);
  if (isRInRange && isHeightInRange)
  {
    color = Vec3(255.0, 100.0, 0.0); // 降着円盤はオレンジ色で描画
    return true;
  }

  // 2. 遠方への逃散判定（背景は黒）
  if (r > worldSize)
  {
    color = Vec3(0, 0, 0);
    return true;
  }

  // 3. 事象の地平線への捕獲または数値発散（NaN）判定
  if (r < rBH || std::isnan(r))
  {
    color = Vec3(0.0, 0.0, 0.0);
    return true;
  }

  return false;
}

void Ray::polarCoordinateTransformer()
{
  r = pos.length();
  if (r == 0)
  {
    std::cerr << "Error: r=0\n";
    return;
  }

  theta = acos(pos.e[2] / r);
  phi = atan2(pos.e[1], pos.e[0]);

  return;
}

dd2 Ray::calcdd2(
    double cr, double ctheta, double cphi,
    double cdr, double cdtheta, double cdphi)
{
  dd2 D;

  D.dr = cdr;
  D.dtheta = cdtheta;
  D.dphi = cdphi;

  // RK4 の各ステージでは、そのステージの位置 cr で f と dt/dλ を計算し直す。
  // ステップ開始時のメンバー変数 f / cdt を使い回すと、近接通過時に
  // ヌル条件 (g_μν dx^μ dx^ν = 0) のドリフトが最大で 1e-4 程度まで悪化した。
  // 再計算により同条件で 1e-12 程度まで改善することをテストで確認済み。
  double cf = 1 - rBH / cr;
  double ccdt = E / cf;

  // Schwarzschild 計量の測地線方程式 d^2 x^μ / dλ^2 = -Γ^μ_αβ (dx^α/dλ)(dx^β/dλ)
  D.d2r = -(rBH / (2.0 * cr * cr)) * cf * ccdt * ccdt + (rBH / (2.0 * cr * cr * cf)) * cdr * cdr + cr * cf * (cdtheta * cdtheta + sin(ctheta) * sin(ctheta) * cdphi * cdphi);
  D.d2theta = -2.0 * cdr * cdtheta / cr + sin(ctheta) * cos(ctheta) * cdphi * cdphi;
  D.d2phi = -2.0 * cdr * cdphi / cr - 2.0 / tan(ctheta) * cdtheta * cdphi;

  return D;
}
