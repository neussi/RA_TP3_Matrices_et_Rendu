#include <Unitest/Unitest.h>
#include <Unitest/TestMacro.h>
#include "../Mat.h"

using namespace NkMath;

TEST_CASE(TP3, Identity) {
    Mat4d m = Mat4d::Identity();
    ASSERT_EQUAL(m(0,0), 1.0);
    ASSERT_EQUAL(m(1,1), 1.0);
    ASSERT_EQUAL(m(0,1), 0.0);
}

TEST_CASE(TP3, Multiplication) {
    Mat4d t = Translate({1, 0, 0});
    Mat4d s = Scale({2, 2, 2});
    Mat4d ts = t * s;
    ASSERT_EQUAL(ts(0,0), 2.0);
    ASSERT_EQUAL(ts(0,3), 1.0);
}

TEST_CASE(TP3, Inverse) {
    Mat4d m = Translate({1, 2, 3}) * RotateAxis({1, 0, 0}, 0.5);
    Mat4d inv;
    ASSERT_TRUE(Inverse(m, inv));
    Mat4d identity = m * inv;
    ASSERT_NEAR(identity(0,0), 1.0, 1e-9);
    ASSERT_NEAR(identity(1,1), 1.0, 1e-9);
    ASSERT_NEAR(identity(0,3), 0.0, 1e-9);
}

TEST_CASE(TP3, Projection) {
    Vec4d p(1, 1, -2, 1);
    Mat4d mvp = Perspective(90, 1.0, 0.1, 100.0);
    Vec4d pclip = mvp * p;
    ASSERT_TRUE(pclip.w > 0);
    Vec3d pndc = pclip.ToVec3();
    ASSERT_NEAR(pndc.x, -0.5, 0.1); // Depends on perspective params
}
