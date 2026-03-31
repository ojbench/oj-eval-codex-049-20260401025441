#ifndef PPCA_SRC_HPP
#define PPCA_SRC_HPP
#include "math.h"
#include "monitor.h"

class Controller {

public:
    Controller(const Vec &_pos_tar, double _v_max, double _r, int _id, Monitor *_monitor) {
        pos_tar = _pos_tar;
        v_max = _v_max;
        r = _r;
        id = _id;
        monitor = _monitor;
    }

    void set_pos_cur(const Vec &_pos_cur) {
        pos_cur = _pos_cur;
    }

    void set_v_cur(const Vec &_v_cur) {
        v_cur = _v_cur;
    }

private:
    int id;
    Vec pos_tar;
    Vec pos_cur;
    Vec v_cur;
    double v_max, r;
    Monitor *monitor;

    // Helper: clamp vector magnitude to limit
    Vec clamp_speed(const Vec &v, double lim) const {
        double n = v.norm();
        if (n <= lim) return v;
        if (n <= 1e-9) return Vec();
        return v * (lim / n);
    }

    // Predict minimum squared distance within next TIME_INTERVAL
    // using our candidate velocity v_i and neighbor's current velocity v_j
    double min_dist_sqr_next(const Vec &p_i, const Vec &v_i,
                              const Vec &p_j, const Vec &v_j) const {
        Vec dp = p_i - p_j;
        Vec dv = v_i - v_j;
        double proj = dp.dot(dv);
        if (proj >= 0) {
            return (dp + dv * TIME_INTERVAL).norm_sqr();
        }
        double dvn = dv.norm();
        if (dvn <= 1e-9) {
            return dp.norm_sqr();
        }
        double t_star = (-proj) / dvn; // distance along dv
        if (t_star < dvn * TIME_INTERVAL) {
            // within interval
            double dp2 = dp.norm_sqr();
            double val = dp2 - t_star * t_star;
            return val;
        } else {
            return (dp + dv * TIME_INTERVAL).norm_sqr();
        }
    }

public:

    Vec get_v_next() {
        // If already at target, stop.
        Vec to_tar = pos_tar - pos_cur;
        double dist = to_tar.norm();
        if (dist <= EPSILON * 0.9) {
            return Vec();
        }

        // Base desired velocity towards target
        double max_step_speed = v_max * 0.98; // leave margin to avoid speeding due to precision
        Vec v_des = to_tar.normalize() * max_step_speed;

        // Iteratively adjust to avoid predicted close approaches
        Vec v_candidate = v_des;
        int n_robot = monitor ? monitor->get_robot_number() : 0;
        // Safety margin slightly larger than EPSILON to be conservative
        const double safety_eps = EPSILON * 4.0;
        // Up to a few adjustment iterations
        for (int iter = 0; iter < 3; ++iter) {
            bool adjusted = false;
            for (int j = 0; j < n_robot; ++j) {
                if (j == id) continue;
                Vec pj = monitor->get_pos_cur(j);
                Vec vj = monitor->get_v_cur(j);
                double r_sum = r + monitor->get_r(j) + safety_eps;
                double md2 = min_dist_sqr_next(pos_cur, v_candidate, pj, vj);
                if (md2 <= r_sum * r_sum) {
                    // Adjust: steer tangentially away from neighbor
                    Vec n = (pos_cur - pj).normalize();
                    Vec t1 = Vec(-n.y, n.x);
                    Vec t2 = Vec(n.y, -n.x);
                    // Choose tangent closer to desired direction
                    double c1 = t1.dot(v_des);
                    double c2 = t2.dot(v_des);
                    Vec t = (c1 >= c2 ? t1 : t2);
                    // Blend away from normal and towards tangent
                    Vec avoid = t * max_step_speed * 0.9 + n * max_step_speed * 0.1;
                    // Bias towards progress: mix with desired
                    v_candidate = clamp_speed(avoid * 0.6 + v_des * 0.4, max_step_speed);
                    adjusted = true;
                }
            }
            if (!adjusted) break;
        }

        // Final safety check: if still risky with any neighbor, slow down or stop
        for (int j = 0; j < n_robot; ++j) {
            if (j == id) continue;
            Vec pj = monitor->get_pos_cur(j);
            Vec vj = monitor->get_v_cur(j);
            double r_sum = r + monitor->get_r(j) + safety_eps;
            double md2 = min_dist_sqr_next(pos_cur, v_candidate, pj, vj);
            if (md2 <= r_sum * r_sum) {
                // Try reduce speed along current direction
                Vec dir = (v_candidate.norm() > 1e-9 ? v_candidate.normalize() : to_tar.normalize());
                double sp = std::max(0.0, v_candidate.norm() * 0.4); // slow down drastically
                Vec v_try = dir * sp;
                double md2_try = min_dist_sqr_next(pos_cur, v_try, pj, vj);
                if (md2_try <= r_sum * r_sum) {
                    return Vec();
                } else {
                    v_candidate = v_try;
                }
            }
        }

        // Do not overshoot target within one interval: cap by distance/time
        double cap = dist / TIME_INTERVAL;
        if (v_candidate.norm() > cap) {
            v_candidate = clamp_speed(v_candidate, cap);
        }
        // Final clamp to speed limit margin
        v_candidate = clamp_speed(v_candidate, max_step_speed);
        return v_candidate;
    }
};


#endif //PPCA_SRC_HPP

