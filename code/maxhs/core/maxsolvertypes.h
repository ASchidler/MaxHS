/***********[maxsolvertypes.h]
Copyright (c) 2012-2013 Jessica Davies, Fahiem Bacchus

Permission is hereby granted, free of charge, to any person obtaining a
copy of this software and associated documentation files (the
"Software"), to deal in the Software without restriction, including
without limitation the rights to use, copy, modify, merge, publish,
distribute, sublicense, and/or sell copies of the Software, and to
permit persons to whom the Software is furnished to do so, subject to
the following conditions:

The above copyright notice and this permission notice shall be included
in all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS
OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.

***********/

#ifndef MaxSolverTypes_h
#define MaxSolverTypes_h
#include <float.h>
#include <cmath>

struct WeightEstimate {
    bool sign = false;
    uint64_t int_part;
    double fractional_part;

    explicit WeightEstimate(uint64_t ip, long double fp) : int_part(ip), fractional_part(fp) {
        assert(fp >= 0);
        assert(fp < 1 || fp == DBL_MAX);
    }
    explicit WeightEstimate(bool sign, uint64_t ip, long double fp) : sign(sign), int_part(ip), fractional_part(fp) {
        assert(fp >= 0);
        if (fractional_part > 1) {
            int_part += static_cast<uint64_t>(fp);
            fractional_part = fmod(fp, 1);
        }
    }
    explicit WeightEstimate(uint64_t ip) : int_part(ip), fractional_part(0) {}
    explicit WeightEstimate(long double fp) {
        if (fp < 0) {
            sign = true;
            fp = -fp;
        }
	double outp;
	int_part = static_cast<uint64_t>(fp);
	fractional_part = modf(fp, &outp);
    }
    explicit WeightEstimate(double fp) {
        if (fp < 0) {
            sign = true;
            fp = -fp;
        }
	double outp;
	int_part = static_cast<uint64_t>(fp);
	fractional_part = modf(fp, &outp);
    }

    bool operator<(const WeightEstimate& o) const {
        if (!sign && !o.sign)
            return int_part < o.int_part || (int_part == o.int_part && fractional_part < o.fractional_part);
        if (sign && o.sign)
            return int_part > o.int_part || (int_part == o.int_part && fractional_part > o.fractional_part);
        if (sign)
            return true;
        return false;
    }

    bool operator<=(const WeightEstimate& o) const {
        if (!sign && !o.sign)
            return int_part < o.int_part || (int_part == o.int_part && fractional_part <= o.fractional_part);
        if (sign && o.sign)
            return int_part > o.int_part || (int_part == o.int_part && fractional_part >= o.fractional_part);
        if (sign)
            return true;
        return false;
    }

    bool operator>(const WeightEstimate& o) const {
        if (sign && o.sign)
            return int_part < o.int_part || (int_part == o.int_part && fractional_part < o.fractional_part);
        if (!sign && !o.sign)
            return int_part > o.int_part || (int_part == o.int_part && fractional_part > o.fractional_part);
        if (sign)
            return false;
        return true;
    }

    bool operator>=(const WeightEstimate& o) const {
        if (sign && o.sign)
            return int_part < o.int_part || (int_part == o.int_part && fractional_part <= o.fractional_part);
        if (!sign && !o.sign)
            return int_part > o.int_part || (int_part == o.int_part && fractional_part >= o.fractional_part);
        if (sign)
            return false;
        return true;
    }

    bool operator==(const WeightEstimate& o) const {
        return int_part == o.int_part && fractional_part == o.fractional_part;
    }

    bool operator!=(const WeightEstimate& o) const {
        return int_part != o.int_part || fractional_part != o.fractional_part;
    }

    WeightEstimate operator+(const WeightEstimate& o) const {
        assert(o.fractional_part >= 0 && fractional_part >= 0);
        assert(o.fractional_part < 1 && fractional_part < 1);

        if (sign == o.sign) {
            WeightEstimate ret(sign, int_part + o.int_part, fractional_part + o.fractional_part);
            if (ret.fractional_part >= 1.0) {
                assert(ret.fractional_part < 2);
                ++ret.int_part;
                ret.fractional_part -= 1;
            }
            return ret;
        }

        auto& pos = !sign ? *this : o;
        auto& neg = !sign ? o : *this;

        auto frac = pos.fractional_part - neg.fractional_part;
        assert(frac < 1 && frac > -1);
        auto neg_int = neg.int_part;
        if (frac < 0) {
            ++neg_int;
            frac += 1;
        }

        if (neg_int > pos.int_part) {
            if (frac > 0) {
                --neg_int;
                frac = 1.0 - frac;
            }
            return WeightEstimate(true, neg_int - pos.int_part, frac);
        }
        return WeightEstimate(false, pos.int_part - neg_int, frac);
    }

    WeightEstimate operator+(const long double o) const {
        return *this + WeightEstimate(o);
    }

    WeightEstimate operator-() const {
        return WeightEstimate(!sign, int_part, fractional_part);
    }

    WeightEstimate operator-(const WeightEstimate& o) const {
        return *this + -o;
    }

    WeightEstimate abs_diff(const WeightEstimate& o) const {
        auto ret = *this - o;
        ret.sign = false;
        return ret;
    }

    WeightEstimate abs_diff(uint64_t ip) const {
        return abs_diff(WeightEstimate(ip));
    }

    [[nodiscard]] long double as_double() const {
        return (static_cast<long double>(int_part) + fractional_part) * (sign ? -1 : 1);
    }
};

static WeightEstimate InvalidEstimate{UINT64_MAX, DBL_MAX};

enum class CoreType { cores, nonCores, mixed };
enum class CoreRelaxFn { rand, maxoccur, frac, dsjn };

enum { _ERROR_ = 50 };
enum { _INCREMENTAL_NONE_ = 0 };
enum { _CARD_TOTALIZER_ = 0 };
#endif
