/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "Marks12SEDFamily.hpp"
#include "Constants.hpp"

////////////////////////////////////////////////////////////////////

Marks12SEDFamily::Marks12SEDFamily(SimulationItem* parent)
{
    parent->addChild(this);
    setup();
}

////////////////////////////////////////////////////////////////////

void Marks12SEDFamily::setupSelfBefore()
{
    SEDFamily::setupSelfBefore();

    _table.open(this, "Marks12SEDFamily", "lambda(m),Z(1),t(yr),slope(1)", "Llambda(W/m)", false);

    // the age axis starts at zero but is interpolated logarithmically, which yields NaN in the first bin;
    // the smallest age used is just above the first nonzero node, so that StoredTable (which places a value
    // equal to a node in the bin below it) interpolates in the second bin and returns the value at that node
    const double* ages = _table.axisData<2>();
    size_t numAges = _table.axisSize<2>();
    _minAge = (ages[0] > 0. || numAges < 2) ? ages[0] : std::nextafter(ages[1], ages[2]);
}

////////////////////////////////////////////////////////////////////

vector<SnapshotParameter> Marks12SEDFamily::parameterInfo() const
{
    return {SnapshotParameter::initialMass(), SnapshotParameter::metallicity(), SnapshotParameter::age(),
            SnapshotParameter::custom("IMF slope", "dimensionless", "1")};
}

////////////////////////////////////////////////////////////////////

Range Marks12SEDFamily::intrinsicWavelengthRange() const
{
    return _table.axisRange<0>();
}

////////////////////////////////////////////////////////////////////

double Marks12SEDFamily::specificLuminosity(double wavelength, const Array& parameters) const
{
    double M = parameters[0] / Constants::Msun();
    double Z = parameters[1];
    double t = max(parameters[2] / Constants::year(), _minAge);
    double slope = parameters[3];

    return M * _table(wavelength, Z, t, slope);
}

////////////////////////////////////////////////////////////////////

double Marks12SEDFamily::cdf(Array& lambdav, Array& pv, Array& Pv, const Range& wavelengthRange,
                                 const Array& parameters) const
{
    double M = parameters[0] / Constants::Msun();
    double Z = parameters[1];
    double t = max(parameters[2] / Constants::year(), _minAge);
    double slope = parameters[3];

    return M * _table.cdf(lambdav, pv, Pv, wavelengthRange, Z, t, slope);
}

////////////////////////////////////////////////////////////////////
