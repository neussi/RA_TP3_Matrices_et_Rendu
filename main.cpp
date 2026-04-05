#include <iostream>
#include <vector>
#include <string>
#include <fstream>
#include <cstdint>
#include "Mat.h"

namespace NkMath {
    class NkImage {
        int w, h; std::vector<uint8_t> data;
    public:
        NkImage(int w, int h) : w(w), h(h), data(w*h*3, 0) {}
        void Clear() { std::fill(data.begin(), data.end(), 0); }
        void SetPixel(int x, int y, uint8_t r, uint8_t g, uint8_t b) {
            if(x>=0 && x<w && y>=0 && y<h) {
                int idx = (y*w+x)*3; data[idx]=r; data[idx+1]=g; data[idx+2]=b;
            }
        }
        void SavePPM(const std::string& path) {
            std::ofstream f(path, std::ios::binary);
            f << "P6\n" << w << " " << h << "\n255\n";
            f.write((char*)data.data(), data.size());
        }
    };
}

void DrawLine(NkMath::NkImage& img, int x0, int y0, int x1, int y1) {
    int dx = std::abs(x1-x0), sx = x0<x1 ? 1 : -1;
    int dy = -std::abs(y1-y0), sy = y0<y1 ? 1 : -1;
    int err = dx+dy, e2;
    while(true){
        img.SetPixel(x0, y0, 255, 0, 0);
        if(x0==x1 && y0==y1) break;
        e2 = 2*err;
        if(e2>=dy) { err+=dy; x0+=sx; }
        if(e2<=dx) { err+=dx; y0+=sy; }
    }
}

int main() {
    using namespace NkMath;
    printf("=== TP3: Matrices & Rasteriseur ===\n\n");

    Mat4d M = Translate({1, 2, 3}) * RotateAxis({0, 1, 0}, 0.5);
    Mat4d Minv;
    if(Inverse(M, Minv)) {
        Mat4d I = M * Minv;
        printf("1. Test Inverse : I(0,0)=%.2f, I(1,1)=%.2f, I(3,3)=%.2f\n", I(0,0), I(1,1), I(3,3));
    }

    NkImage img(512, 512);
    std::vector<Vec3d> cube = {
        {-0.5,-0.5,-0.5}, {0.5,-0.5,-0.5}, {0.5,0.5,-0.5}, {-0.5,0.5,-0.5},
        {-0.5,-0.5,0.5}, {0.5,-0.5,0.5}, {0.5,0.5,0.5}, {-0.5,0.5,0.5}
    };
    int edges[12][2] = {{0,1},{1,2},{2,3},{3,0},{4,5},{5,6},{6,7},{7,4},{0,4},{1,5},{2,6},{3,7}};

    Mat4d view = LookAt({0, 1, 3}, {0, 0, 0}, {0, 1, 0});
    Mat4d proj = Perspective(60, 1.0, 0.1, 100.0);
    Mat4d vp = proj * view;

    for(int f=0; f<4; f++) { // Reduced to 4 frames for speed
        img.Clear();
        Mat4d model = RotateAxis({0, 1, 0}, f * 0.2);
        Mat4d mvp = vp * model;
        std::vector<std::pair<int, int>> pts;
        for(auto& p : cube) {
            Vec4d pclip = mvp * Vec4d(p, 1.0);
            Vec3d pndc = pclip.ToVec3();
            pts.push_back({ (int)((pndc.x + 1.0) * 256), (int)((1.0 - pndc.y) * 256) });
        }
        for(int i=0; i<12; i++) DrawLine(img, pts[edges[i][0]].first, pts[edges[i][0]].second, pts[edges[i][1]].first, pts[edges[i][1]].second);
        img.SavePPM("frame_" + std::to_string(f) + ".ppm");
    }
    printf("2. Frames de rendu generees.\n");
    return 0;
}
