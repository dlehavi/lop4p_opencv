// The object shapes of the calibration programs. Every shape is about 2 units across, centred near
// the origin of the object frame.
//   kind 0  "cube"        points uniform in the cube [-1, 1]^3
//   kind 1  "square"      points uniform in the square [-1, 1]^2, z = 0 (one plane)
//   kind 2  "two lines"   points uniform on two skew segments of length 2:
//                         (t, 0, -1/2) and (t cos a, t sin a, 1/2), t in [-1, 1],
//                         a uniform in [30, 150] degrees, drawn once per object
//   kind 3  "two planes"  points uniform on two squares of side 2 that share an edge (a box corner
//                         with an open angle): (x, s, 0) and (x, s cos b, s sin b), x in [-1, 1],
//                         s in [0, 2], b uniform in [45, 135] degrees, drawn once per object, then
//                         moved so that the centre of the two squares is the origin
// Points on two lines or two planes lie exactly on them; the image noise is the only perturbation.
// For four points drawn at random from two lines, 1/8 of the samples have all four on one line (no
// pose exists), 1/2 have three on one line (the four points are then coplanar) and 3/8 have two on
// each (not coplanar, as the lines are skew).
//
// The random numbers for kinds 0 and 1 are drawn by the same expressions, in the same order, as in
// the programs before kinds 2 and 3 were added, so that those scenes are unchanged.
#ifndef LOP4P_CALIBRATION_SCENES_HPP
#define LOP4P_CALIBRATION_SCENES_HPP

#include <opencv2/core.hpp>
#include <cmath>

static const int NUM_KINDS = 4;
static const char* const KIND_NAMES[NUM_KINDS] = { "cube", "square", "two lines", "two planes" };

struct Shape
{
    int kind = 0;
    double angle = 0;   // a for two lines, b for two planes, in radians

    // Draws the parameters of one object; uses the generator only for kinds 2 and 3.
    void draw(int kind_, cv::RNG& rng)
    {
        kind = kind_;
        if (kind == 2)
            angle = rng.uniform(30.0, 150.0) * CV_PI / 180;
        else if (kind == 3)
            angle = rng.uniform(45.0, 135.0) * CV_PI / 180;
    }

    // One point of the object. `part` (0 or 1) selects the line or plane for kinds 2 and 3.
    // T is float or double, the precision in which the original programs drew their points.
    template <typename T>
    cv::Point3_<T> point(int part, cv::RNG& rng) const
    {
        if (kind < 2)
            return cv::Point3_<T>(rng.uniform(T(-1), T(1)), rng.uniform(T(-1), T(1)), kind == 0 ? rng.uniform(T(-1), T(1)) : T(0));
        const double u = rng.uniform(-1.0, 1.0);
        if (kind == 2)
            return part == 0 ? cv::Point3_<T>(T(u), 0, T(-0.5))
                             : cv::Point3_<T>(T(u * std::cos(angle)), T(u * std::sin(angle)), T(0.5));
        const double s = rng.uniform(0.0, 2.0);
        const double cy = (1 + std::cos(angle)) / 2, cz = std::sin(angle) / 2;   // centre of the two squares
        return part == 0 ? cv::Point3_<T>(T(u), T(s - cy), T(-cz))
                         : cv::Point3_<T>(T(u), T(s * std::cos(angle) - cy), T(s * std::sin(angle) - cz));
    }
};

#endif
