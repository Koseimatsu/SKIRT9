/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef MARKS12SEDFAMILY_HPP
#define MARKS12SEDFAMILY_HPP

#include "SEDFamily.hpp"
#include "StoredTable.hpp"

//////////////////////////////////////////////////////////////////////

/** An instance of the Marks12SEDFamily class represents a family of Starburst99 SEDs for
    single stellar populations (Leitherer et al. 1999, ApJS, 123, 3). The initial mass function
    (Marks et al. 2012, MNRAS, 422, 2246) with the maximum mass of 120 \f$\mathrm{M}_\odot\f$
    is used. The high-mass slope of the IMF varies according to the local gas density and
    metallicity when stars form.
    This library data was prepared by Harley Katz for use in cosmological hydrodynamics simulations,
    the MEGATRON suite.

    The SED templates are parametrized on metallicity (4e-4 - 0.05), age (0.02 Myr - 100 Gyr),
    and the high-mass slope of the IMF (\f[\alpha  \f] = 0.5 - 2.6), and they scale with the initial
    mass of the SSP. The age axis of the table also has a node at zero age; because the age is
    interpolated logarithmically, ages below the first nonzero node (0.02 Myr) are evaluated at
    that node instead of producing an undefined (NaN) luminosity.

    When imported from a text column file, the parameters for this %SED family must appear in the
    following order in the specified default units (unless these units are overridden by column
    header info): \f[ M_\mathrm{init}\,(\mathrm{M}_\odot) \quad Z\,(\mathrm{dimensionless}) \quad
    t\,(\mathrm{yr}) \quad \alpha\,(\mathrm{dimensionless}) \f]

    <b>IMPORTANT NOTE TO THE USER</b>

    Because of their substantial size, the resource files required by this class are
    contained in a separate, <b>optional</b> resource pack, which can be installed by running the
    \c downloadResources.sh shell script in the SKIRT \c git directory or can be obtained from the
    download page on the SKIRT web site. */
class Marks12SEDFamily : public SEDFamily
{
    ITEM_CONCRETE(Marks12SEDFamily, SEDFamily, "a Starburst99 SED family for single stellar populations with variable IMFs (Marks et al. 2012)")
    ITEM_END()

    //============= Construction - Setup - Destruction =============

public:
    /** This constructor can be invoked programmatically by classes that use a hard-coded SED
        family (as opposed to selected through the ski file). Before the constructor returns, the
        newly created object is hooked up as a child to the specified parent in the simulation
        hierarchy (so it will automatically be deleted), and its setup() function has been called.
        */
    explicit Marks12SEDFamily(SimulationItem* parent);

protected:
    /** This function opens the appropriate resource file (in SKIRT stored table format). */
    void setupSelfBefore() override;

    //====================== Other functions =====================

public:
    /** This function returns the number and type of parameters used by this particular %SED family
        as a list of SnapshotParameter objects. Each of these objects specifies unit information
        and a human-readable descripton for the parameter. */
    vector<SnapshotParameter> parameterInfo() const override;

    /** This function returns the intrinsic wavelength range of the %SED family. It retrieves this
        range from the underlying stored table. */
    Range intrinsicWavelengthRange() const override;

    /** This function returns the specific luminosity \f$L_\lambda\f$ (i.e. radiative power per
        unit of wavelength) for the %SED with the specified parameters at the specified wavelength,
        or zero if the wavelength is outside of the %SED's intrinsic wavelength range. The number
        and type of parameters must match the information returned by the parameterInfo() function;
        if not the behavior is undefined. */
    double specificLuminosity(double wavelength, const Array& parameters) const override;

    /** This function constructs both the normalized probability density function (pdf) and the
        corresponding normalized cumulative distribution function (cdf) for the %SED with the
        specified parameters over the specified wavelength range. The function returns the
        normalization factor. The number and type of parameters must match the information returned
        by the parameterInfo() function; if not the behavior is undefined. */
    double cdf(Array& lambdav, Array& pv, Array& Pv, const Range& wavelengthRange,
               const Array& parameters) const override;

    //====================== Data members =====================

private:
    StoredTable<4> _table;
    double _minAge{0.};  // smallest nonzero age node of the table (yr)
};

////////////////////////////////////////////////////////////////////

#endif
