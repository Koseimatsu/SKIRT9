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
    double t = parameters[2] / Constants::year();
    double slope = parameters[3];

    return M * _table(wavelength, Z, t, slope);
}

////////////////////////////////////////////////////////////////////

double Marks12SEDFamily::cdf(Array& lambdav, Array& pv, Array& Pv, const Range& wavelengthRange,
                                 const Array& parameters) const
{
    double M = parameters[0] / Constants::Msun();
    double Z = parameters[1];
    double t = parameters[2] / Constants::year();
    double slope = parameters[3];

    return M * _table.cdf(lambdav, pv, Pv, wavelengthRange, Z, t, slope);
}

////////////////////////////////////////////////////////////////////
