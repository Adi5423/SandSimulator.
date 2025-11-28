#pragma once
#include <cmath>

struct Mat2 {
    float m00, m01;
    float m10, m11;

    Mat2(float a = 1.0f, float b = 0.0f, float c = 0.0f, float d = 1.0f)
        : m00(a), m01(b), m10(c), m11(d) {}

    static Mat2 identity() { return Mat2(1,0,0,1); }

    Mat2 operator+(const Mat2& o) const {
        return Mat2(m00 + o.m00, m01 + o.m01,
                    m10 + o.m10, m11 + o.m11);
    }

    Mat2 operator-(const Mat2& o) const {
        return Mat2(m00 - o.m00, m01 - o.m01,
                    m10 - o.m10, m11 - o.m11);
    }

    Mat2 operator*(float s) const {
        return Mat2(m00 * s, m01 * s,
                    m10 * s, m11 * s);
    }
};
