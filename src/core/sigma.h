#pragma once
// The uncertainty of an at.%: docs/uncertainty.md. All relative errors are 1 sigma, as fractions.
#include <QMap>
#include <QStringList>
#include <QVector>
#include <cmath>

namespace xps {

struct Sample;
struct Assessment;

constexpr double FactorSpread = 0.10;    // of one sensitivity factor: scatter between measured and calculated ones, docs/uncertainty.md [1]
// the rest are assumptions
constexpr double EnergySpread = 0.05;    // per factor of 2 in kinetic energy: transmission and escape depth, common to all lines
constexpr int EndPoints = 3;            // averaged at each end of a background that starts at none of the points
constexpr double BackgroundFloor = 0.02; // of an area: type and end points of the background, at least

struct AmountPart {                      // what is known about the amount (area / factor) of one line
    QString line;
    double amount = 0;
    double noise = NAN;                  // counting noise; NaN: not known
    double area = NAN;                   // background, shape, misfit; NaN: not known
    double factor = FactorSpread;
    double kinetic = NAN;                // eV
};
struct AtSigma {
    QStringList lines;
    QVector<double> at;
    QVector<QVector<double>> statistical, systematic;   // covariances (at.% squared); every row adds to 0, because the at.% add to 100
    double sigma(int i, int part = 0) const;            // 0: both, 1: statistical, 2: systematic
};
struct SharedError { int i, j; double noise, area; };   // covariance of the relative errors of two lines in one scan
AtSigma atSigma(const QVector<AmountPart> &parts, const QVector<SharedError> &shared = {});
QString plusMinus(double value, double sigma);          // "12.3 ± 0.9": decimals after the uncertainty
void addSigma(Assessment *a, const Sample &s);          // sigma of every line in the 100 at.%

}  // namespace xps
