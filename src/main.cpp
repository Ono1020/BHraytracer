#include <iostream>
#include <numbers>
#include <vector>
#include <omp.h>

#include "common.h"
#include "Vec3.h"
#include "Ray.h"

int main()
{
  // 出力画像解像度とピクセルバッファ（PPM P3 形式を標準出力へ書き出す）
  const int imageWidth = 1000;
  const int imageHeight = 1000;
  std::vector<Vec3> colors(imageHeight * imageWidth);

  std::cout << "P3\n"
            << imageWidth << ' ' << imageHeight << "\n255\n";

  // カメラ配置と視線ベクトル・画角設定
  Vec3 cameraPos(0.0, -10.0, 1.0);
  Vec3 lookat(0.0, 0.0, 0.0);
  Vec3 cameraDir = unitVector(lookat - cameraPos);
  Vec3 vup(0.0, 0.0, 1.0); // カメラの上方向参照ベクトル
  const double focalLength = 2.0;
  const double pov = 60.0 * std::numbers::pi / 180.0;
  const double aspectRatio = 1.0;

  // カメラ座標系の正規直交基底（水平方向 h、垂直方向 v）とスクリーン寸法
  double cameraW = focalLength * tan(pov / 2.0) * 2;
  double cameraH = cameraW * aspectRatio;
  Vec3 h = unitVector(cross(cameraDir, vup));
  Vec3 v = unitVector(cross(cameraDir, h));

  Vec3 pos;
  Vec3 dir;
  Ray ray;

  // スクリーン左下隅の基準点と 1 ピクセルあたりの増分ベクトル
  Vec3 basePoint = cameraPos - (cameraW * h) - (cameraH * v);
  Vec3 unitH = cameraW * h / imageWidth * 2;
  Vec3 unitV = cameraH * v / imageHeight * 2;

  int completedPixels = 0;
  int totalPixels = imageWidth * imageHeight;

  // 各ピクセルの光線追跡を OpenMP で並列実行
#pragma omp parallel for private(pos, dir, ray)
  for (int i = 0; i < imageHeight; i++)
  {
    for (int j = 0; j < imageWidth; j++)
    {
      pos = basePoint + j * unitH + i * unitV;
      dir = unitVector(pos - (cameraPos - focalLength * cameraDir));

      ray = Ray(cameraPos - focalLength * cameraDir, dir);
      ray.mainLoop();

      colors[i * imageWidth + j] = ray.color;

#pragma omp atomic
      completedPixels++;
    }

    // 標準出力は PPM データ専用のため、進捗率は必ず標準エラー出力へ出す
    if (omp_get_thread_num() == 0)
    {
#pragma omp critical(progress_output)
      {
        double progress = (double)completedPixels / totalPixels * 100.0;
        std::cerr << "\rProgress: " << progress << "% " << std::flush;
      }
    }
  }

  for (auto &y : colors)
  {
    std::cout << y.e[0] << " " << y.e[1] << " " << y.e[2] << "\n";
  }

  std::cerr << "\nDone.\n";

  return 0;
}
