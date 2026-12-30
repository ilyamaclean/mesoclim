#include <Rcpp.h>
#include <algorithm>
#include <vector>
#include <cmath>
#include <string>
#include <queue>
#include <unordered_map>
#include <functional>
using namespace Rcpp;
// ============================================================================================ = #
// ~~~~~~~~~~~~~~~~~~~ Functions used for converting between R and C++ matrices ~~~~~~~~~~~~~~~~~ #
// ============================================================================================== #
// ** Convert R matrix to C++ matrix ** //
std::vector<std::vector<double>> convertoCppmatrix(NumericMatrix mat) {
    std::vector<std::vector<double>> result(mat.nrow(), std::vector<double>(mat.ncol()));
    for (int i = 0; i < mat.nrow(); ++i) {
        for (int j = 0; j < mat.ncol(); ++j) {
            result[i][j] = mat(i, j);
        }
    }
    return result;
}
// ** Convert C++ matrix to R matrix ** //
NumericMatrix convertoRmatrix(std::vector<std::vector<double>>& mat) {
    int nrow = mat.size();
    int ncol = mat[0].size(); // Assuming all inner vectors have the same size
    NumericMatrix mat2(nrow, ncol);
    for (int i = 0; i < nrow; ++i) {
        for (int j = 0; j < ncol; ++j) {
            mat2(i, j) = mat[i][j];
        }
    }
    return mat2;
}
// ** Applies a specified function to an hourly 3D array to return daily data ** //
// 'hourtodayCpp
// @export
// [[Rcpp::export]]
NumericVector hourtodayCpp(NumericVector a, std::string fun) {
    IntegerVector dims = a.attr("dim");
    int dim1 = dims[0];
    int dim2 = dims[1];
    int dim3 = dims[2];
    int ndays = dim3 / 24; // Number of days
    NumericVector daily(dim1 * dim2 * ndays, NA_REAL);
    // Calculate daily mean, max, or min
    for (int i = 0; i < dim1; ++i) {
        for (int j = 0; j < dim2; ++j) {
            double x = a[j * dim1 + i];
            if (!std::isnan(x)) {
                for (int day = 0; day < ndays; ++day) {
                    double out = 0;
                    if (fun == "mean" || fun == "sum") {
                        for (int hr = 0; hr < 24; ++hr) {
                            double v = a[hr * dim1 * dim2 + day * dim1 * dim2 * 24 + j * dim1 + i];
                            out = out + v;
                        }
                    }
                    else if (fun == "max") {
                        out = a[day * dim1 * dim2 * 24 + j * dim1 + i];
                        for (int hr = 1; hr < 24; ++hr) {
                            double v = a[hr * dim1 * dim2 + day * dim1 * dim2 * 24 + j * dim1 + i];
                            if (v > out) out = v;
                        }
                    }
                    else if (fun == "min") {
                        out = a[day * dim1 * dim2 * 24 + j * dim1 + i];
                        for (int hr = 1; hr < 24; ++hr) {
                            double v = a[hr * dim1 * dim2 + day * dim1 * dim2 * 24 + j * dim1 + i];
                            if (v < out) out = v;
                        }
                    }
                    if (fun == "mean") out = out / 24;
                    daily[day * dim1 * dim2 + j * dim1 + i] = out;
                }
            }
        }
    }
    // Reshape the 1D vector to a 3D array
    daily.attr("dim") = IntegerVector::create(dim1, dim2, ndays);
    return daily;
}
// ** Populate a matrix with i or j ** //
// 'populatematrix
// @export
// [[Rcpp::export]]
IntegerMatrix populatematrix(IntegerMatrix m, std::string ij = "i") {
    int rows = m.nrow();
    int cols = m.ncol();
    for (int i = 0; i < rows; ++i) {
        for (int j = 0; j < cols; ++j) { 
            if (ij == "i") { 
                m(i, j) = i + 1;
            }
            else {
                m(i, j) = j + 1;
            }
        }
    }
    return m;
}
// ============================================================================================ = #
// ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ Functions for calculating solar variables  ~~~~~~~~~~~~~~~~~ #
// ============================================================================================== #
int juldayCpp(int year, int month, int day)
{
    double dd = day + 0.5;
    int madj = month + (month < 3) * 12;
    int yadj = year + (month < 3) * -1;
    double j = std::trunc(365.25 * (yadj + 4716)) + std::trunc(30.6001 * (madj + 1)) + dd - 1524.5;
    int b = 2 - std::trunc(yadj / 100) + std::trunc(std::trunc(yadj / 100) / 4);
    int jd = static_cast<int>(j + (j > 2299160) * b);
    return jd;
}
// 'juldayvCpp
// @export
// [[Rcpp::export]]
IntegerVector juldayvCpp(IntegerVector year, IntegerVector month, IntegerVector day)
{
    IntegerVector jd = clone(day);
    for (int i = 0; i < jd.size(); ++i) {
        jd[i] = juldayCpp(year[i], month[i], day[i]);
    }
    return jd;
}
// ** Calculates solar time ** //
double soltimeCpp(int jd, double lt, double lon)
{
    double m = 6.24004077 + 0.01720197 * (jd - 2451545);
    double eot = -7.659 * sin(m) + 9.863 * sin(2 * m + 3.5932);
    double st = lt + (4 * lon + eot) / 60;
    return st;
}
// ** Calculates day length ** //
double daylengthCpp(int jd, double lat) 
{
    double declin = (M_PI * 23.5 / 180) * cos(2 * M_PI * ((jd - 159.5) / 365.25));
    double latr = lat * M_PI / 180;
    double hc = -0.01453808 / (cos(latr) * cos(declin)) - tan(latr) * tan(declin);
    double dl = 0;
    if (hc < -1) {
        dl = 24;
    }
    else if (hc < 1) {
        double ha = (acos(hc)) * 180 / M_PI;
        double m = 6.24004077 + 0.01720197 * (jd - 2451545);
        double eot = -7.659 * sin(m) + 9.863 * sin(2 * m + 3.5932);
        double sr = (720 - 4 * ha - eot) / 60;
        double ss = (720 + 4 * ha - eot) / 60;
        dl = ss - sr;
    }
    return(dl);
}
// ** Calculates solar zenith in radians ** //
double solzenCpp(double jd, double st, double lat, double lon)
{
    double latr = lat * M_PI / 180;
    double tt = 0.261799 * (st - 12);
    double dec = (M_PI * 23.5 / 180) * cos(2 * M_PI * ((jd - 159.5) / 365.25));
    double coh = sin(dec) * sin(latr) + cos(dec) * cos(latr) * cos(tt);
    double z = acos(coh);
    return z;
}
// ** Calculates solar azimuth in radians ** //
double solaziCpp(double jd, double st, double lat, double lon)
{
    double latr = lat * M_PI / 180;
    double tt = 0.261799 * (st - 12);
    double dec = (M_PI * 23.5 / 180) * cos(2 * M_PI * ((jd - 159.5) / 365.25));
    double sh = sin(dec) * sin(latr) + cos(dec) * cos(latr) * cos(tt);
    double hh = atan(sh / sqrt(1 - sh * sh));
    double sazi = cos(dec) * sin(tt) / cos(hh);
    double cazi = (sin(latr) * cos(dec) * cos(tt) - cos(latr) * sin(dec)) /
        sqrt(pow(cos(dec) * sin(tt), 2) + pow(sin(latr) * cos(dec) * cos(tt) - cos(latr) * sin(dec), 2));
    double sqt = 1 - sazi * sazi;
    if (sqt < 0) sqt = 0;
    double azi = M_PI + atan(sazi / sqrt(sqt));
    if (cazi < 0) {
        if (sazi < 0) {
            azi = M_PI - azi;
        }
        else {
            azi = 3 * M_PI - azi;
        }
    }
    return azi;
}
// ** Calculates clear sky radiation ** //
double clearskyradCpp(int jd, double lt, double lat, double lon, double tc = 15.0, double rh = 80.0, double pk = 101.3)
{
    double st = soltimeCpp(jd, lt, lon);
    double z = solzenCpp(jd, st, lat, lon);
    double Ic = 0.0;
    if (z <= M_PI / 2) {
        double m = 35 * pow(1224 * cos(z) * cos(z) + 1, -0.5);
        double TrTpg = 1.021 - 0.084 * sqrt(m * 0.00949 * pk + 0.051);
        double xx = log(rh / 100) + ((17.27 * tc) / (237.3 + tc));
        double Td = (237.3 * xx) / (17.27 - xx);
        double u = exp(0.1133 - log(3.78) + 0.0393 * (Td * 1.8 + 32)); // requires dew point in deg F
        double Tw = 1 - 0.077 * pow(u * m, 0.3);
        double Ta = pow(0.935, m);
        double od = TrTpg * Tw * Ta;
        Ic = 1352.778 * cos(z) * od;
    }
    return Ic;
}
// ** Calculates diffuse fraction ** //
double difpropCpp(double swrad, int jd, double lt, double lat, double lon)
{
    double d = 1.0;
    if (swrad > 0) {
        double st = soltimeCpp(jd, lt, lon);
        double z = solzenCpp(jd, st, lat, lon);
        if (z < M_PI / 2) {
            double zd = z * 180 / M_PI;
            double k1 = 0.83 - 0.56 * exp(-0.06 * (90 - zd));
            double si = 0.0;
            if (z <= M_PI / 2) si = cos(z);
            double k = 0.0;
            if (si > 0) k = swrad / (1352 * si);
            if (k > k1) k = k1;
            if (k < 0) k = 0;
            double rho = k / k1;
            double sigma3 = 0;
            if (rho > 1.04) {
                sigma3 = 0.12 + 0.65 * (rho - 1.04);
            }
            else {
                sigma3 = 0.021 + 0.397 * rho - 0.231 * pow(rho, 2) - 0.13 * exp(-1 * pow((rho - 0.931) / 0.134, 2) * 0.834);
            }
            double k2 = 0.95 * k1;
            double d1 = 1.0;
            if (zd < 88.6) d1 = 0.07 + 0.046 * zd / (93 - zd);
            double K = 0.5 * (1 + sin(M_PI * (k - 0.22) / (k1 - 0.22) - M_PI / 2));
            double d2 = 1 - ((1 - d1) * (0.11 * sqrt(K) + 0.15 * K + 0.74 * K * K));
            double d3 = (d2 * k2) * (1 - k) / (k * (1 - k2));
            double alpha = pow(1 / cos(z), 0.6);
            double kbmax = pow(0.81, alpha);
            double kmax = (kbmax + d2 * k2 / (1 - k2)) / (1 + d2 * k2 / (1 - k2));
            double dmax = (d2 * k2) * (1 - kmax) / (kmax * (1 - k2));
            d = 1 - kmax * (1 - dmax) / k;
            if (k <= kmax) d = d3;
            if (k <= k2) d = d2;
            if (k <= 0.22) d = 1;
            double kX = 0.56 - 0.32 * exp(-0.06 * (90 - zd));
            double kL = (k - 0.14) / (kX - 0.14);
            double kR = (k - kX) / 0.71;
            double delta = (k >= 0.14 && k < kX) ? (-3 * pow(kL, 2) * (1 - kL) * pow(sigma3, 1.3)) : 0;
            if (k >= kX && k < (kX + 0.71)) delta = 3 * kR * pow((1 - kR), 2) * pow(sigma3, 0.6);
            if (sigma3 > 0.01) d = d + delta;
        }
    }
    return d;
}
// ** Calculates diffuse fraction on a vector of data ** //
std::vector<double> difpropvCpp(std::vector<double> swrad, std::vector<int> jd, std::vector<double> lt, double lat, double lon)
{
    std::vector<double> d(lt.size());
    for (size_t i = 0; i < d.size(); ++i) {
        d[i] = difpropCpp(swrad[i], jd[i], lt[i], lat, lon);
    }
    return d;
}
// ** Calculates clear sky radiation for an hourly vector ** //
std::vector<double> clearskyradhCpp(std::vector<int>& jd, std::vector<double>& lt, double lat, double lon)
{
    std::vector<double> Ic(lt.size());
    for (size_t i = 0; i < Ic.size(); ++i) {
        Ic[i] = clearskyradCpp(jd[i], lt[i], lat, lon, 15.0, 80.0, 101.3);
    }
    return Ic;
}
// ** Calculates clear sky radiation for a daily vector ** //
std::vector<double> clearskyraddCpp(std::vector<int>& jd, double lat)
{
    std::vector<double> Ic(jd.size());
    for (size_t i = 0; i < Ic.size(); ++i) {
        Ic[i] = 0;
        for (int j = 0; j < 1440; ++j) {
            double lt = j / 60.0;
            Ic[i] = Ic[i] + clearskyradCpp(jd[i], lt, lat, 0.0, 15.0, 80.0, 101.3);
        }
        Ic[i] = Ic[i] / 1440;
    }
    return Ic;
}
// Calculate clear sky radiation with matrices ** //
// 'clearskyradmCpp
// @export
// [[Rcpp::export]]
NumericMatrix clearskyradmCpp(std::vector<int> jd, std::vector<double> lt, std::vector<double> lat, std::vector<double> lon,
    bool hourly = true) {
    int rows = lat.size();
    int cols = jd.size();
    std::vector<std::vector<double>> Ic(rows, std::vector<double>(cols, std::nan("")));
    for (size_t i = 0; i < lat.size(); ++i) {
        if (!std::isnan(lat[i])) {
            if (hourly) {
                Ic[i] = clearskyradhCpp(jd, lt, lat[i], lon[i]);
            }
            else {
                Ic[i] = clearskyraddCpp(jd, lat[i]);
            }
        }
    }
    NumericMatrix ICm = convertoRmatrix(Ic);
    return ICm;
}
// ** Calculates diffuse fraction with matrices ** //
// 'difpropmCpp
// @export
// [[Rcpp::export]]
NumericMatrix difpropmCpp(NumericMatrix swrad, std::vector<int> jd, std::vector<double> lt, std::vector<double> lat, std::vector<double> lon)
{
    std::vector<std::vector<double>> swradc = convertoCppmatrix(swrad);
    int rows = lat.size();
    int cols = jd.size();
    std::vector<std::vector<double>> d(rows, std::vector<double>(cols, std::nan("")));
    for (size_t i = 0; i < lat.size(); ++i) {
        if (!std::isnan(swradc[i][1])) {
            d[i] = difpropvCpp(swradc[i], jd, lt, lat[i], lon[i]);
        }
    }
    NumericMatrix dr = convertoRmatrix(d);
    return dr;
}
// ** Calculates solar zenith for vector ** //
std::vector<double> solzenvCpp(std::vector<int> jd, std::vector<double> lt, double lat, double lon)
{
    std::vector<double> z(lt.size());
    for (size_t i = 0; i < z.size(); ++i) {
        double st = soltimeCpp(jd[i], lt[i], lon);
        z[i] = solzenCpp(jd[i], st, lat, lon);
        z[i] = z[i] * 180 / M_PI;
    }
    return z;
}
// ** Calculates solar zenith for matrices ** //
// 'solzenmCpp
// @export
// [[Rcpp::export]]
NumericMatrix solzenmCpp(std::vector<int> jd, std::vector<double> lt, std::vector<double> lat, std::vector<double> lon)
{
    int nrow = lat.size();
    int ncol = jd.size();
    std::vector<std::vector<double>> z(nrow, std::vector<double>(ncol, std::nan("")));
    for (size_t i = 0; i < lat.size(); ++i) {
        if (!std::isnan(lat[i])) {
            z[i] = solzenvCpp(jd, lt, lat[i], lon[i]);
        }
    }
    NumericMatrix zd = convertoRmatrix(z);
    return(zd);
}
// ** Timing of daily temperature cycle, in hours relative to 00 UTC of each day ** //
struct DayCycle {
    double dawn;   // hour of minimum temperature
    double peak;   // hour of maximum temperature
    double sunset; // equals peak if there is no sunset
    double ngtp;   // sunset temperature as a fraction of daily range
};
DayCycle daycycleCpp(double tmn, double tmx, int jd, double lat, double lon)
{
    DayCycle c;
    double dl = daylengthCpp(jd, lat);
    double stt = soltimeCpp(jd, 0, lon);
    c.ngtp = 0.04187957 * ((tmx - tmn) * (1 - dl / 24)) + 0.4372056;
    c.ngtp = std::min(std::max(c.ngtp, 0.01), 0.99);
    if (dl == 0) { // polar night: minimum at solar midnight and maximum at solar noon
        c.dawn = std::round(-stt);
        c.peak = c.dawn + 12;
        c.sunset = c.peak;
        return c;
    }
    c.dawn = std::round(12 - dl / 2 - stt);
    c.sunset = 12 + dl / 2 - stt;
    double rho = M_PI * (c.sunset - c.dawn) / (M_PI - asin(c.ngtp));
    c.peak = std::round(c.dawn + rho / 2);
    c.dawn = std::min(c.dawn, c.peak - 3); // at least three hours of warming on very short days
    c.sunset = std::max(c.sunset, c.peak);
    return c;
}
// Daily minimum or maximum placed on a continuous hourly axis
struct TempPoint {
    double t;
    double temp;
    bool ismax;
    double sunset; // for maxima only
    double tsunset;
    double ngtp;
};
// ** Hourly temperatures between consecutive daily extremes ** //
double tempbetweenCpp(double t, const TempPoint& a, const TempPoint& b, double srte)
{
    double u = (t - a.t) / (b.t - a.t);
    if (a.ismax == b.ismax) return a.temp + (b.temp - a.temp) * u;
    if (b.ismax) return a.temp + (b.temp - a.temp) * sin(M_PI / 2 * u);
    // No sunset, or night too short for a separate decay
    if (a.sunset <= a.t || b.t - a.sunset < 3) return b.temp + (a.temp - b.temp) * (1 + cos(M_PI * u)) / 2;
    if (t <= a.sunset) {
        double base = (a.tsunset - a.ngtp * a.temp) / (1 - a.ngtp);
        double phase = (M_PI / 2 - asin(a.ngtp)) * (t - a.t) / (a.sunset - a.t);
        return base + (a.temp - base) * cos(phase);
    }
    double un = (t - a.sunset) / (b.t - a.sunset);
    double c = log(a.ngtp / std::max(srte, 1e-6));
    double f = 1 - un;
    if (std::abs(c) > 1e-6) f = (exp(-c * un) - exp(-c)) / (1 - exp(-c));
    return b.temp + (a.tsunset - b.temp) * f;
}
// ** Hourly temperatures for a run of days without missing values ** //
void temprunCpp(const std::vector<double>& tmn, const std::vector<double>& tmx, const std::vector<int>& jd,
    double lat, double lon, double srte, int first, int last, std::vector<double>& out)
{
    // Place extremes at hours within their own UTC day, repeating the first and last days at either end
    std::vector<TempPoint> pts;
    for (int d = first - 1; d <= last + 1; ++d) {
        int i = std::min(std::max(d, first), last);
        DayCycle c = daycycleCpp(tmn[i], tmx[i], jd[i], lat, lon);
        double day = 24.0 * (d - first);
        double dawn = c.dawn - 24 * std::floor(c.dawn / 24);
        double shift = 24 * std::floor(c.peak / 24);
        TempPoint mn = { day + dawn, tmn[i], false, 0, 0, 0 };
        TempPoint mx = { day + c.peak - shift, tmx[i], true, day + c.sunset - shift,
            tmn[i] + (tmx[i] - tmn[i]) * c.ngtp, c.ngtp };
        if (mn.t < mx.t) { pts.push_back(mn); pts.push_back(mx); }
        else { pts.push_back(mx); pts.push_back(mn); }
    }
    int nh = 24 * (last - first + 1);
    std::vector<double> h(nh);
    size_t k = 0;
    for (int t = 0; t < nh; ++t) {
        while (pts[k + 1].t <= t) ++k;
        h[t] = tempbetweenCpp(t, pts[k], pts[k + 1], srte);
    }
    // Adjust temperatures at midnight to lie within the range of both days
    k = 0;
    for (int d = first + 1; d <= last; ++d) {
        double m = 24.0 * (d - first);
        while (pts[k + 1].t <= m) ++k;
        if (pts[k].t == m) continue;
        double start = pts[k].t;
        double end = pts[k + 1].t;
        if (pts[k].ismax && !pts[k + 1].ismax && end - pts[k].sunset >= 3) {
            if (pts[k].sunset < m) start = pts[k].sunset;
            else if (pts[k].sunset > m) end = pts[k].sunset;
        }
        double lo = std::max(tmn[d - 1], tmn[d]);
        double hi = std::min(tmx[d - 1], tmx[d]);
        double v = h[24 * (d - first)];
        double target = (lo <= hi) ? std::min(std::max(v, lo), hi) : (lo + hi) / 2;
        for (int t = std::max(0, (int)std::ceil(start)); t < nh && t < end; ++t) {
            double w = (t <= m) ? (t - start) / (m - start) : (end - t) / (end - m);
            h[t] += (target - v) * w;
        }
    }
    // Limit to each day's range
    for (int t = 0; t < nh; ++t) {
        int i = first + t / 24;
        double lo = std::min(tmn[i], tmx[i]);
        double hi = std::max(tmn[i], tmx[i]);
        out[24 * first + t] = std::min(std::max(h[t], lo), hi);
    }
}
// ** Interpolates hourly temperature (vector) ** //
// 'hourlytemp
// @export
// [[Rcpp::export]]
std::vector<double> hourlytempv(std::vector<double> tmn, std::vector<double> tmx,
    std::vector<int> year, std::vector<int> month, std::vector<int> day,
    double lat, double lon, double srte = 0.09)
{
    int n = tmn.size();
    std::vector<int> jd(n);
    for (int i = 0; i < n; ++i) jd[i] = juldayCpp(year[i], month[i], day[i]);
    std::vector<double> out(n * 24, NA_REAL);
    // Process each run of days without missing values separately
    int i = 0;
    while (i < n) {
        if (std::isnan(tmn[i]) || std::isnan(tmx[i])) { ++i; continue; }
        int last = i;
        while (last + 1 < n && !std::isnan(tmn[last + 1]) && !std::isnan(tmx[last + 1])) ++last;
        temprunCpp(tmn, tmx, jd, lat, lon, srte, i, last, out);
        i = last + 1;
    }
    return out;
}
// ** Interpolates hourly temperature (matrix) ** //
// 'hourlytemp
// @export
// [[Rcpp::export]]
NumericMatrix hourlytempm(NumericMatrix tmn, NumericMatrix tmx, std::vector<int> year, std::vector<int> month, std::vector<int> day,
    std::vector<double> lat, std::vector<double> lon, double srte = 0.09)
{
    int nrow = lat.size();
    int ncol = year.size() * 24;
    // Convert tmn and tmx to c++ type matrices
    std::vector<std::vector<double>> tmnc = convertoCppmatrix(tmn);
    std::vector<std::vector<double>> tmxc = convertoCppmatrix(tmx);
    // Initalise output
    std::vector<std::vector<double>> thour(nrow, std::vector<double>(ncol, std::nan("")));
    for (int i = 0; i < nrow; ++i) {
        if (!std::isnan(lat[i])) {
            thour[i] = hourlytempv(tmnc[i], tmxc[i], year, month, day, lat[i], lon[i], srte);
        }
    }
    NumericMatrix thourm = convertoRmatrix(thour);
    return(thourm);
}
// ============================================================================================= #
// ~~~~~~~~~~~~~~~~~~~~~~~~~ Functions used for delineating basins ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
// ============================================================================================= #
// Basin delineation via min-heap priority queue (O(N log N)), replacing the
// original O(N^2) linear-scan approach. Each cell is pushed onto a global
// seed-heap once; a new basin is seeded at the lowest unclaimed cell and
// grown to exhaustion via its own local heap before the next seed is picked.
// Two methods are supported:
//   "any"      (default) -- original behaviour: a strictly higher neighbour
//              joins a basin as soon as any claimed cell is adjacent to it.
//   "steepest" -- a strictly higher neighbour only joins via its own single
//              steepest downhill direction; ties (equal-elevation neighbours)
//              always merge regardless of method.
// Output is cell-for-cell identical to the old version under "any".
struct BasinHeapCell {
    double elev;
    int row;
    int col;
};
struct BasinHeapCompare {
    bool operator()(const BasinHeapCell& a, const BasinHeapCell& b) const {
        if (a.elev != b.elev) return a.elev > b.elev;
        if (a.row  != b.row)  return a.row  > b.row;
        return a.col > b.col;
    }
};
// [[Rcpp::export]]
IntegerMatrix basinCpp(NumericMatrix& dm2, IntegerMatrix& bsn, std::string method = "any") {
    int rows = dm2.nrow();
    int cols = dm2.ncol();
    int bn = 1;
    bool steepest = (method == "steepest");

    // Precompute steepest-downhill neighbour for each interior cell (only
    // needed for "steepest"). Distance-normalised so diagonals are not
    // unfairly preferred over orthogonal neighbours.
    IntegerMatrix sdrow(rows, cols), sdcol(rows, cols);
    if (steepest) {
        std::fill(sdrow.begin(), sdrow.end(), -1);
        std::fill(sdcol.begin(), sdcol.end(), -1);
        for (int i = 1; i < rows - 1; ++i) {
            for (int j = 1; j < cols - 1; ++j) {
                if (dm2(i, j) == 9999) continue;
                double best_slope = -1.0;
                int best_ni = -1, best_nj = -1;
                for (int di = -1; di <= 1; ++di) {
                    for (int dj = -1; dj <= 1; ++dj) {
                        if (di == 0 && dj == 0) continue;
                        int ni = i + di, nj = j + dj;
                        if (dm2(ni, nj) == 9999 || dm2(ni, nj) >= dm2(i, j)) continue;
                        double dist = (di != 0 && dj != 0) ? std::sqrt(2.0) : 1.0;
                        double slope = (dm2(i, j) - dm2(ni, nj)) / dist;
                        if (slope > best_slope) {
                            best_slope = slope;
                            best_ni = ni; best_nj = nj;
                        }
                    }
                }
                sdrow(i, j) = best_ni;
                sdcol(i, j) = best_nj;
            }
        }
    }

    // Seed-heap: every real interior cell pushed once. Lazily discards cells
    // already claimed when popped.
    std::priority_queue<BasinHeapCell, std::vector<BasinHeapCell>, BasinHeapCompare> seedheap;
    for (int i = 1; i < rows - 1; ++i)
        for (int j = 1; j < cols - 1; ++j)
            if (dm2(i, j) != 9999)
                seedheap.push(BasinHeapCell{dm2(i, j), i, j});

    while (!seedheap.empty()) {
        BasinHeapCell seed = seedheap.top(); seedheap.pop();
        if (!IntegerMatrix::is_na(bsn(seed.row, seed.col))) continue; // already claimed

        bsn(seed.row, seed.col) = bn;
        std::priority_queue<BasinHeapCell, std::vector<BasinHeapCell>, BasinHeapCompare> localheap;
        localheap.push(seed);

        while (!localheap.empty()) {
            BasinHeapCell c = localheap.top(); localheap.pop();
            int i = c.row, j = c.col;
            double d = dm2(i, j);
            for (int di = -1; di <= 1; ++di) {
                for (int dj = -1; dj <= 1; ++dj) {
                    if (di == 0 && dj == 0) continue;
                    int ni = i + di, nj = j + dj;
                    if (dm2(ni, nj) == 9999 || !IntegerMatrix::is_na(bsn(ni, nj))) continue;
                    bool claim = (dm2(ni, nj) == d) ||
                        (dm2(ni, nj) > d &&
                         (!steepest || (sdrow(ni, nj) == i && sdcol(ni, nj) == j)));
                    if (claim) {
                        bsn(ni, nj) = bn;
                        localheap.push(BasinHeapCell{dm2(ni, nj), ni, nj});
                    }
                }
            }
        }
        bn++;
    }
    return bsn;
}
// ============================================================================================= #
// ~~~~~~~~~~~~~~~~~~~~~~~~~ Functions used for merging basins ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
// ============================================================================================= #
// Pour-point basin merging: for every pair of adjacent basins, find the lowest
// possible crossing point (pour point). Merge transitively via union-find
// wherever the pour point is within `boundary` metres of the lower basin's
// floor elevation. Replaces the R-side .basinmerge() / .edge() / .edgec() /
// .asign3() stack with a single O(N) C++ pass.
//
// dm2/bm2 carry a 1-cell border (elevation 9999, basin id NA) added by the
// R wrapper so every real cell has 8 well-defined neighbours; the returned
// matrix keeps that border for the wrapper to strip.
// [[Rcpp::export]]
IntegerMatrix basinmerge_cpp(NumericMatrix& dm2, IntegerMatrix& bm2, double boundary) {
    int rows = dm2.nrow();
    int cols = dm2.ncol();

    // Map distinct basin ids to a compact 0-based index
    std::unordered_map<int,int> id_index;
    std::vector<int> ids;
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j) {
            if (IntegerMatrix::is_na(bm2(i, j))) continue;
            int v = bm2(i, j);
            if (id_index.find(v) == id_index.end()) {
                id_index[v] = (int)ids.size();
                ids.push_back(v);
            }
        }
    int n_ids = (int)ids.size();
    IntegerMatrix out(rows, cols);
    if (n_ids == 0) { std::fill(out.begin(), out.end(), NA_INTEGER); return out; }

    // Basin floor: minimum dtm elevation within each basin
    std::vector<double> floor_by_id(n_ids, 9999.0);
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j) {
            if (IntegerMatrix::is_na(bm2(i, j))) continue;
            int k = id_index[bm2(i, j)];
            if (dm2(i, j) < floor_by_id[k]) floor_by_id[k] = dm2(i, j);
        }

    // Scan boundary crossings (forward neighbours only: E, SE, S, SW) to
    // find each basin-pair's pour point (minimum crossing toll)
    std::unordered_map<long long, double> pour;
    static const int dOff[4][2] = {{0,1},{1,-1},{1,0},{1,1}};
    for (int i = 1; i < rows - 1; ++i)
        for (int j = 1; j < cols - 1; ++j) {
            if (IntegerMatrix::is_na(bm2(i, j))) continue;
            int v = bm2(i, j), kself = id_index[v];
            double dself = dm2(i, j);
            for (auto& off : dOff) {
                int ni = i + off[0], nj = j + off[1];
                if (IntegerMatrix::is_na(bm2(ni, nj))) continue;
                int vn = bm2(ni, nj);
                if (vn == v) continue;
                int knbr = id_index[vn];
                double toll = std::max(dself, dm2(ni, nj));
                int lo = std::min(kself, knbr), hi = std::max(kself, knbr);
                long long key = (long long)lo * n_ids + hi;
                auto it = pour.find(key);
                if (it == pour.end() || toll < it->second) pour[key] = toll;
            }
        }

    // Union-find: merge basins whose pour point is shallow relative to
    // the lower of their two floor elevations
    std::vector<int> parent(n_ids);
    for (int k = 0; k < n_ids; ++k) parent[k] = k;
    std::function<int(int)> find_root = [&](int k) {
        int root = k;
        while (parent[root] != root) root = parent[root];
        while (parent[k] != root) { int nxt = parent[k]; parent[k] = root; k = nxt; }
        return root;
    };
    for (auto& kv : pour) {
        int lo = (int)(kv.first / n_ids), hi = (int)(kv.first % n_ids);
        double barrier = kv.second - std::min(floor_by_id[lo], floor_by_id[hi]);
        if (barrier < boundary) {
            int ra = find_root(lo), rb = find_root(hi);
            if (ra != rb) parent[std::max(ra,rb)] = std::min(ra,rb);
        }
    }

    // Relabel every cell by its merged group's root
    std::vector<int> roots(n_ids);
    for (int k = 0; k < n_ids; ++k) roots[k] = find_root(k);
    for (int i = 0; i < rows; ++i)
        for (int j = 0; j < cols; ++j) {
            if (IntegerMatrix::is_na(bm2(i, j))) { out(i, j) = NA_INTEGER; continue; }
            out(i, j) = roots[id_index[bm2(i, j)]] + 1;
        }
    return out;
}
// ============================================================================================= #
// ~~~~~~~~~~~~~~~~~~~~~~~~~ Function used for calculating coastal exposure ~~~~~~~~~~~~~~~~~~~~ #
// ============================================================================================= #
// Based on code written by James P Duffy
// ' invls_calc
//'
//' This function returns a numeric matrix identifying
//' matching values from a raster that intersect with
//' a set of points
//' @export
// [[Rcpp::export]]
NumericMatrix invls_calc(NumericMatrix lsm, double resolution,
    double xmin, double ymax, NumericVector s,
    int direction, NumericMatrix slr,
    double slr_xmin, double slr_xmax,
    double slr_ymin, double slr_ymax) {

    double pi = 3.141593;
    int lsm_row = lsm.nrow();
    int lsm_col = lsm.ncol();

    //set up collection matrix
    NumericMatrix lsw(lsm_row, lsm_col);

    //for each cell in the land/sea mask
    for (int yy = 0; yy < lsm_row; ++yy) {
        for (int xx = 0; xx < lsm_col; ++xx) {

            //if it is not a sea pixel...
            if (lsm(yy, xx) != 0) {

                double x = (xx + 1) * resolution + xmin - resolution / 2;
                double y = ymax + resolution / 2 - (yy + 1) * resolution;

                NumericVector xdist = round(s * sin(direction * pi / 180), 0);
                NumericVector ydist = round(s * cos(direction * pi / 180), 0);

                //update existing
                xdist = xdist + x;
                ydist = ydist + y;

                //create matrix of xy coords (points)
                NumericMatrix xy(xdist.size(), 2);
                xy(_, 0) = xdist;
                xy(_, 1) = ydist;

                //collector
                NumericVector lsc(xy.nrow());

                //for every point (in steps away from focal cell)
                for (int point = 0; point < xy.nrow(); point++) {
                    double x2 = xy(point, 0);
                    double y2 = xy(point, 1);

                    //check position of point falls within raster
                    if (x2 > slr_xmin && slr_xmax > x2 && y2 > slr_ymin && slr_ymax > y2) {

                        //work out index of position
                        double rdist = slr_ymax - y2;
                        int row = floor(rdist / resolution);
                        double cdist = x2 - slr_xmin;
                        int col = floor(cdist / resolution);

                        //pull value from slr that matches the point
                        lsc(point) = slr(row, col);
                    }
                    else {
                        //if no point matches add NA to collector
                        lsc(point) = NA_REAL;
                    }
                }

                lsc(0) = 1;
                lsc = na_omit(lsc);

                if (lsc.size() > 0) {

                    lsw(yy, xx) = sum(lsc) / lsc.size();

                }
                else {

                    lsw(yy, xx) = 1;

                }

            }
            else {
                lsw(yy, xx) = NA_REAL;
            }
        }
    }
    return lsw;
}
// ============================================================================================= #
// ~~~~~~~~~~~~~~~~~~~~~~~~~ Functions used for adjusting rainfall ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~ #
// ============================================================================================= #
// [[Rcpp::export]]
std::vector<double> rainadjustv(std::vector<double> rain, std::vector<double> rrain, double rfrac, double rtot)
{
    // Calculate expected rianfall days/hours
    if (!std::isnan(rain[0])) {
        double pr = rfrac * rain.size();
        int prd = std::round(pr);
        int ard = 0;
        // Calculate actual rainfall days/hours
        for (size_t i = 0; i < rain.size(); ++i) if (rain[i] > 0) ard++;
        // if actual rain days/hours < predicted rain days/hours give some random no rain days a small amount of rain
        if (ard < prd) {
            // Calculate number of zero days/hours to assign rain to
            int rta = prd - ard;
            // Calculate minimum none-zero in rain
            double nz = 5001;
            for (size_t i = 0; i < rain.size(); ++i) if (rain[i] > 0 && rain[i] < nz) nz = rain[i];
            // Create a vector of indices corresponding to zeros in rain
            std::vector<int> zeroIndices;
            for (int i = 0; i < rain.size(); ++i) {
                if (rain[i] == 0) {
                    zeroIndices.push_back(i);
                }
            }
            // Sort zeroIndices based on corresponding values in rrain
            std::sort(zeroIndices.begin(), zeroIndices.end(), [&rrain](int i, int j) { return rrain[i] < rrain[j]; });
            // Assign the lowest rta indices a value nz
            for (int i = 0; i < rta && i < zeroIndices.size(); ++i) {
                rain[zeroIndices[i]] = nz; // or any desired non-zero value
            }
        }
        // if actual rain days > predicted rain days give lowest rainfall days zero rain
        if (ard > prd) {
            // Find number of days/hours that should be zero
            int nrd = rain.size() - prd;
            // Create a vector of indices ordered by the values in rain
            std::vector<size_t> indices(rain.size());
            std::iota(indices.begin(), indices.end(), 0);
            std::sort(indices.begin(), indices.end(), [&rain](size_t i, size_t j) { return rain[i] < rain[j]; });
            // Assign 0 to the lowest nrd elements
            for (int i = 0; i < nrd && i < rain.size(); ++i) {
                rain[indices[i]] = 0;
            }
        }
        // adjust rainfall to match total
        double rsum = rain[0];
        for (size_t i = 1; i < rain.size(); ++i) rsum = rsum + rain[i];
        double mu = rtot / rsum;
        for (size_t i = 0; i < rain.size(); ++i) rain[i] = rain[i] * mu;
    }
    return rain;
}
// [[Rcpp::export]]
NumericMatrix rainadjustm(NumericMatrix rainm, std::vector<double> rrain, std::vector<double> rfrac, std::vector<double> rtot)
{
    std::vector<std::vector<double>> rainc = convertoCppmatrix(rainm);
    for (size_t i = 0; i < rainc.size(); ++i) {
        rainc[i] = rainadjustv(rainc[i], rrain, rfrac[i], rtot[i]);
    }
    rainm = convertoRmatrix(rainc);
    return rainm;
}
// [[Rcpp::export]]
NumericVector fill_land_na_idw(NumericVector temp, NumericMatrix landMask) {
    // temp: 3D array with dim = c(nrow, ncol, ntime)
    // landMask: 2D matrix with 1 for land, NA for sea

    // Get dimensions
    IntegerVector dims = temp.attr("dim");
    if (dims.size() != 3) {
        stop("temp must be a 3D array with dim = c(nrow, ncol, ntime).");
    }
    int nrow = dims[0];
    int ncol = dims[1];
    int ntime = dims[2];

    if (landMask.nrow() != nrow || landMask.ncol() != ncol) {
        stop("Dimensions of landMask must match the first two dimensions of temp.");
    }
    // Precompute which cells are land and NA (to be filled), based on time slice 0.
    // Assumes NA pattern in temp is identical across time.
    std::vector<int> fill_cells;   // 2D indices flattened: idx2d = i + nrow * j
    fill_cells.reserve(nrow * ncol / 4);

    for (int j = 0; j < ncol; ++j) {
        for (int i = 0; i < nrow; ++i) {
            double mask_val = landMask(i, j);
            // landMask: non-NA = land; NA = sea
            if (!Rcpp::NumericVector::is_na(mask_val)) {
                // Land cell
                // Index in 3D array at time 0
                int idx3d_t0 = i + nrow * j; // + nrow*ncol*0
                double tv = temp[idx3d_t0];
                if (Rcpp::NumericVector::is_na(tv)) {
                    int idx2d = i + nrow * j;
                    fill_cells.push_back(idx2d);
                }
            }
        }
    }

    if (fill_cells.empty()) {
        // Nothing to fill; return as is
        return temp;
    }
    // Precompute neighbour structure (2D indices and weights) for each fill cell.
    // We'll store them in CSR-like format:
    //  - neigh_starts[k] ... neigh_starts[k+1]-1 = neighbours of fill_cells[k]
    //  - neigh_index[...] = 2D index (i + nrow*j) of neighbour
    //  - neigh_weight[...] = corresponding weight
    const double inv_sqrt2 = 1.0 / std::sqrt(2.0);
    int n_fill = fill_cells.size();
    std::vector<int> neigh_starts(n_fill + 1);
    std::vector<int> neigh_index;
    std::vector<double> neigh_weight;
    neigh_index.reserve(n_fill * 8);
    neigh_weight.reserve(n_fill * 8);
    for (int k = 0; k < n_fill; ++k) {
        int idx2d = fill_cells[k];
        int i = idx2d % nrow;
        int j = idx2d / nrow;
        neigh_starts[k] = (int)neigh_index.size();
        for (int dj = -1; dj <= 1; ++dj) {
            int jj = j + dj;
            if (jj < 0 || jj >= ncol) continue;
            for (int di = -1; di <= 1; ++di) {
                int ii = i + di;
                if (ii < 0 || ii >= nrow) continue;
                if (di == 0 && dj == 0) continue; // skip self

                int ni2d = ii + nrow * jj;

                double w;
                if (di == 0 || dj == 0) {
                    // N, S, E, W
                    w = 1.0;
                }
                else {
                    // Diagonal
                    w = inv_sqrt2;
                }

                neigh_index.push_back(ni2d);
                neigh_weight.push_back(w);
            }
        }
    }
    neigh_starts[n_fill] = (int)neigh_index.size();
    // Main loop over time steps
    int plane_size = nrow * ncol;
    for (int t = 0; t < ntime; ++t) {
        bool changed = true;
        int iter = 0;

        while (changed) {
            changed = false;
            ++iter;

            int base = plane_size * t;

            for (int k = 0; k < n_fill; ++k) {
                int cell2d = fill_cells[k];
                int idx3d = base + cell2d;

                double val = temp[idx3d];
                if (!Rcpp::NumericVector::is_na(val)) {
                    // Already filled in this time slice
                    continue;
                }

                // Compute IDW from non-NA neighbours
                int start = neigh_starts[k];
                int end = neigh_starts[k + 1];

                double wsum = 0.0;
                double vsum = 0.0;
                for (int m = start; m < end; ++m) {
                    int n2d = neigh_index[m];
                    double w = neigh_weight[m];
                    double nv = temp[base + n2d];

                    if (!Rcpp::NumericVector::is_na(nv)) {
                        wsum += w;
                        vsum += w * nv;
                    }
                }

                if (wsum > 0.0) {
                    temp[idx3d] = vsum / wsum;
                    changed = true;
                }
            }

            // If no values were filled in this iteration, we are done for this time slice
        }
    }
    return temp;
}