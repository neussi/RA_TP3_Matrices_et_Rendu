#include <iostream>
#include <vector>
#include <cmath>
#include <cassert>
#include <string>
#include <fstream>
#include <algorithm>
#include <cstdint>

namespace NkMath {

    struct Vec3d {
        double x, y, z;
        Vec3d(double x=0, double y=0, double z=0) : x(x), y(y), z(z) {}
        Vec3d operator+(const Vec3d& o) const { return {x+o.x, y+o.y, z+o.z}; }
        Vec3d operator-(const Vec3d& o) const { return {x-o.x, y-o.y, z-o.z}; }
        Vec3d operator*(double s) const { return {x*s, y*s, z*s}; }
        double Norm2() const { return x*x + y*y + z*z; }
        double Norm() const { return std::sqrt(Norm2()); }
        Vec3d Normalized() const { double n = Norm(); return n > 1e-12 ? (*this)*(1.0/n) : Vec3d(0,0,0); }
    };

    inline double Dot(const Vec3d& a, const Vec3d& b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
    inline Vec3d Cross(const Vec3d& a, const Vec3d& b) {
        return {a.y*b.z - a.z*b.y, a.z*b.x - a.x*b.z, a.x*b.y - a.y*b.x};
    }

    struct Vec4d {
        double x, y, z, w;
        Vec4d(double x=0, double y=0, double z=0, double w=0) : x(x), y(y), z(z), w(w) {}
        Vec4d(const Vec3d& v, double w) : x(v.x), y(v.y), z(v.z), w(w) {}
        Vec3d ToVec3() const { return std::abs(w) > 1e-12 ? Vec3d(x/w, y/w, z/w) : Vec3d(x,y,z); }
    };

    struct Mat4d {
        double data[16]; // column-major
        Mat4d() { std::fill(data, data+16, 0.0); }
        double& operator()(int r, int c) { return data[c*4 + r]; }
        const double& operator()(int r, int c) const { return data[c*4 + r]; }

        static Mat4d Identity() {
            Mat4d m;
            for(int i=0; i<4; i++) m(i,i) = 1.0;
            return m;
        }

        Mat4d operator*(const Mat4d& o) const {
            Mat4d res;
            for(int r=0; r<4; r++)
                for(int c=0; c<4; c++)
                    for(int k=0; k<4; k++)
                        res(r,c) += (*this)(r,k) * o(k,c);
            return res;
        }

        Vec4d operator*(const Vec4d& v) const {
            return {
                (*this)(0,0)*v.x + (*this)(0,1)*v.y + (*this)(0,2)*v.z + (*this)(0,3)*v.w,
                (*this)(1,0)*v.x + (*this)(1,1)*v.y + (*this)(1,2)*v.z + (*this)(1,3)*v.w,
                (*this)(2,0)*v.x + (*this)(2,1)*v.y + (*this)(2,2)*v.z + (*this)(2,3)*v.w,
                (*this)(3,0)*v.x + (*this)(3,1)*v.y + (*this)(3,2)*v.z + (*this)(3,3)*v.w
            };
        }
    };

    bool Inverse(const Mat4d& m, Mat4d& out) {
        double aug[4][8];
        for(int r=0; r<4; r++) {
            for(int c=0; c<4; c++) aug[r][c] = m(r,c);
            for(int c=0; c<4; c++) aug[r][c+4] = (r==c ? 1.0 : 0.0);
        }
        for(int i=0; i<4; i++) {
            int pivot = i;
            for(int j=i+1; j<4; j++)
                if(std::abs(aug[j][i]) > std::abs(aug[pivot][i])) pivot = j;
            for(int k=0; k<8; k++) std::swap(aug[i][k], aug[pivot][k]);
            if(std::abs(aug[i][i]) < 1e-12) return false;
            double div = aug[i][i];
            for(int k=i; k<8; k++) aug[i][k] /= div;
            for(int j=0; j<4; j++) {
                if(i != j) {
                    double mul = aug[j][i];
                    for(int k=i; k<8; k++) aug[j][k] -= mul * aug[i][k];
                }
            }
        }
        for(int r=0; r<4; r++)
            for(int c=0; c<4; c++) out(r,c) = aug[r][c+4];
        return true;
    }

    Mat4d Translate(const Vec3d& t) {
        Mat4d m = Mat4d::Identity();
        m(0,3) = t.x; m(1,3) = t.y; m(2,3) = t.z;
        return m;
    }

    Mat4d Scale(const Vec3d& s) {
        Mat4d m = Mat4d::Identity();
        m(0,0) = s.x; m(1,1) = s.y; m(2,2) = s.z;
        return m;
    }

    Mat4d RotateAxis(Vec3d axis, double angle) {
        axis = axis.Normalized();
        double c = std::cos(angle), s = std::sin(angle), t = 1.0 - c;
        Mat4d m = Mat4d::Identity();
        m(0,0) = t*axis.x*axis.x + c;        m(0,1) = t*axis.x*axis.y - s*axis.z; m(0,2) = t*axis.x*axis.z + s*axis.y;
        m(1,0) = t*axis.x*axis.y + s*axis.z; m(1,1) = t*axis.y*axis.y + c;        m(1,2) = t*axis.y*axis.z - s*axis.x;
        m(2,0) = t*axis.x*axis.z - s*axis.y; m(2,1) = t*axis.y*axis.z + s*axis.x; m(2,2) = t*axis.z*axis.z + c;
        return m;
    }

    Mat4d LookAt(const Vec3d& eye, const Vec3d& target, const Vec3d& up) {
        Vec3d f = (target - eye).Normalized();
        Vec3d r = Cross(f, up).Normalized();
        Vec3d u = Cross(r, f);
        Mat4d v = Mat4d::Identity();
        v(0,0)=r.x; v(0,1)=r.y; v(0,2)=r.z;
        v(1,0)=u.x; v(1,1)=u.y; v(1,2)=u.z;
        v(2,0)=-f.x; v(2,1)=-f.y; v(2,2)=-f.z;
        v(0,3)=-Dot(r, eye); v(1,3)=-Dot(u, eye); v(2,3)=Dot(f, eye);
        return v;
    }

    Mat4d Perspective(double fovDeg, double aspect, double near, double far) {
        double f = 1.0 / std::tan(fovDeg * M_PI / 360.0);
        Mat4d m;
        m(0,0) = f / aspect;
        m(1,1) = f;
        m(2,2) = (far + near) / (near - far);
        m(2,3) = (2 * far * near) / (near - far);
        m(3,2) = -1.0;
        return m;
    }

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

    // 1. Inverse test
    Mat4d M = Translate({1, 2, 3}) * RotateAxis({0, 1, 0}, 0.5);
    Mat4d Minv;
    if(Inverse(M, Minv)) {
        Mat4d I = M * Minv;
        printf("1. Test Inverse : I(0,0)=%.2f, I(1,1)=%.2f, I(3,3)=%.2f\n", I(0,0), I(1,1), I(3,3));
    }

    // 2. Rasteriseur
    NkImage img(512, 512);
    std::vector<Vec3d> cube = {
        {-0.5,-0.5,-0.5}, {0.5,-0.5,-0.5}, {0.5,0.5,-0.5}, {-0.5,0.5,-0.5},
        {-0.5,-0.5,0.5}, {0.5,-0.5,0.5}, {0.5,0.5,0.5}, {-0.5,0.5,0.5}
    };
    int edges[12][2] = {{0,1},{1,2},{2,3},{3,0},{4,5},{5,6},{6,7},{7,4},{0,4},{1,5},{2,6},{3,7}};

    Mat4d view = LookAt({0, 1, 3}, {0, 0, 0}, {0, 1, 0});
    Mat4d proj = Perspective(60, 1.0, 0.1, 100.0);
    Mat4d vp = proj * view;

    for(int f=0; f<10; f++) {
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
        std::string name = "frame_" + std::to_string(f) + ".ppm";
        img.SavePPM(name);
    }
    printf("2. 10 frames de rendu generees (frame_0.ppm a frame_9.ppm).\n");

    return 0;
}
