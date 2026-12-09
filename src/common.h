#pragma once

#include <cmath>

// 物理単位系: 光速 c = 1、Schwarzschild 半径 rBH = 2M = 1（よって質量 M = 0.5）
const int rBH = 1;            // 事象の地平線半径
const double worldSize = 30;  // 遠方へ逃散したとみなす判定半径
const double dLambda = 0.01;  // RK4 アフィンパラメータ λ の積分ステップ幅

// 簡易降着円盤の形状パラメータ（赤道面 z = 0 付近の薄い円盤）
const double rAccretionIn = 3.0 * rBH; // 降着円盤の内径（ISCO: 3 * rBH）
const double rAccretionOut = 8.0;      // 降着円盤の外径
// 名前に Theta を含むが、実装（Ray::judgeCollision）では直交座標 |z| の半厚として使用
const double thicknessTheta = 0.05;
