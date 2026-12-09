#pragma once

#include <cmath>
#include <iostream>

#include "Vec3.h"
#include "common.h"

// RK4 の各ステージで評価する 1 階・2 階微分（球面座標系）
struct dd2
{
  double dr, dtheta, dphi;       // アフィンパラメータ λ による 1 階微分
  double d2r, d2theta, d2phi;    // アフィンパラメータ λ による 2 階微分
};

// Schwarzschild 時空上のヌル測地線（光線）1 本の状態と積分を管理するクラス
class Ray
{
public:
  double R, G, B;
  Vec3 pos;      // 現在の直交座標 (x, y, z)
  Vec3 posDir;   // 初期の進行方向（直交座標単位ベクトル）
  Vec3 color;    // 終端時の描画色 (R, G, B)
  double r, theta, phi;       // 球面座標 (r, θ, φ)
  double dr, dtheta, dphi;    // 球面座標の λ による 1 階微分
  double lambda;              // アフィンパラメータ λ
  double E;                   // 時間並進対称性に伴う保存エネルギー E = f * (c dt/dλ)
  double f;                   // Schwarzschild 計量係数 f = 1 - rBH / r
  double cdt;                 // c * dt/dλ

  Ray();
  // 初期位置 pos と進行方向 dir（直交座標）から球面座標と保存量 E を初期化する
  Ray(Vec3 pos, Vec3 dir);

  // 指定状態における測地線方程式の右辺（1階・2階微分）を計算する
  dd2 calcdd2(
      double cr, double ctheta, double cphi,
      double cdr, double cdtheta, double cdphi);

  // 衝突または逃散・捕獲に至るまで測地線積分を進める
  void mainLoop();

  // 直交座標 pos から球面座標 (r, θ, φ) を計算する
  void polarCoordinateTransformer();

  // 降着円盤・逃散境界・事象の地平線との終端判定を行い、終端時は color を設定する
  bool judgeCollision();

  // 4 次 Runge-Kutta 法（RK4）でアフィンパラメータを dLambda だけ進める
  void update();
};
