/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef RECOMBINATIONSEDFAMILY_HPP
#define RECOMBINATIONSEDFAMILY_HPP

#include "SEDFamily.hpp"
#include "StoredTable.hpp"

//////////////////////////////////////////////////////////////////////

/** An instance of the RecombinationSEDFamily class represents the hydrogen and helium
    recombination emission (lines plus the associated nebular continuum) of ionized gas whose state
    is provided directly, rather than solved for.

    Photoionization calculations compute the electron density, temperature and ion densities of the
    ionized gas from a radiation field, and then emit the recombination lines from Case B
    emissivity tables together with the nebular continuum. This SED family performs only that final
    emission step: it takes the per-cell state as imported parameters and returns the corresponding
    recombination spectrum. It is intended for a user who already has the ionized-gas state from
    their own calculation and needs a way to turn it into emission.

    The line emission reads the same aggregated Case B emissivity cubes that DiffuseIonizedGasMix
    uses (one cube per species, sliced by line index), and the continuum (free-bound, two-photon and,
    optionally, free-free) is computed by the same GasContinuumEmission code, so the two produce identical
    spectra for identical input state.

    <b>Parameters</b>

    The parameters, in order, are the gas temperature \f$T\f$, the electron number density
    \f$n_\mathrm{e}\f$, and the number densities of the recombining ions \f$n(\mathrm{H^+})\f$,
    \f$n(\mathrm{He^+})\f$ and \f$n(\mathrm{He^{2+}})\f$, followed by the emitting volume \f$V\f$:

    \f[ T\,(\mathrm{K}) \quad n_\mathrm{e}\,(\mathrm{cm^{-3}}) \quad n(\mathrm{H^+})\,(\mathrm{cm^{-3}})
    \quad n(\mathrm{He^+})\,(\mathrm{cm^{-3}}) \quad n(\mathrm{He^{2+}})\,(\mathrm{cm^{-3}}) \quad
    V\,(\mathrm{cm^3}) \f]

    Each line contributes a luminosity \f$\varepsilon(T, n_\mathrm{e})\, n_\mathrm{e}\,
    n_\mathrm{ion}\, V\f$ placed at its rest wavelength as a Gaussian with the thermal Doppler width
    of the emitting atom. The recombining ion is \f$\mathrm{H^+}\f$ for hydrogen lines,
    \f$\mathrm{He^+}\f$ for He I lines and \f$\mathrm{He^{2+}}\f$ for He II lines. The Case B tables
    exclude the Lyman series, so Lyman alpha is not emitted (its escape is set by transport rather
    than by the emissivity in any case).

    <b>Free-free emission</b>

    By default, the nebular continuum includes free-free emission from H+, He+ and He2+. When the
    \em includeFreeFree flag is turned off, only the free-bound and two-photon continua are
    included together with the recombination lines. This is intended for simulations in which the
    free-free emission is treated as secondary emission by a FreeFreeGasMix medium component
    (which also includes metal ions and free-free self-absorption), so that the free-free
    emission is not counted twice. The same imported snapshot file can then be used for both the
    primary source and the medium; see the FreeFreeGasMix class documentation.

    <b>Selecting species and lines</b>

    The free-bound and two-photon continua can be switched on or off separately for each of the
    three species H I, He I and He II. The He I two-photon continuum (2 1S -> 1 1S) follows NEBULAR
    (Schirmer 2016); see GasContinuumEmission.

    By default (\em lineSelection = Standard), the line spectrum is restricted to the well-known
    lines and to the series members that shape the nebular spectrum near the series limits:

    - H I: Balmer and Paschen series up to upper level 15, Brackett up to 12, Pfund and Humphreys
      up to 8;
    - He I: 24 strong lines (2945, 3188, 3614, 3889, 3965, 4026, 4388, 4471, 4713, 4922, 5016,
      5048, 5876, 6678, 7065, 7281, 9464, 10830, 12527, 12785, 12968, 17003, 18685, 20581 Å; these
      are the conventional air-wavelength labels, the lines are emitted at their NIST vacuum
      wavelengths, and other He I lines at their label converted to vacuum);
    - He II: lower level 2 up to upper level 6 (incl. 1640 Å), lower level 3 up to 8 (incl.
      4686 Å), lower level 4 up to 12 (incl. 5411 Å and the Pickering series), lower level 5 up to
      8.

    The lines of each species can be switched off with the \em includeLinesHI, \em includeLinesHeI
    and \em includeLinesHeII flags. With \em lineSelection = All, all lines in the Case B tables are
    used. With \em lineSelection = Custom, the \em customLines string lists the lines explicitly,
    separated by commas. Each entry consists of the species (HI, HeI or HeII) followed either by
    the upper and lower levels (e.g. "HI 3-2" for H-alpha; only for HI and HeII), or by a
    wavelength in Ångström (e.g. "HeI 5876"), in which case the line of that species nearest to
    the given wavelength (within 0.2 per cent) is selected.

    <b>Resource pack</b>

    The Case B emissivity cubes are the same ones used by DiffuseIonizedGasMix; they are provided
    in a SKIRT resource pack that needs to be downloaded separately. */
class RecombinationSEDFamily : public SEDFamily
{
    /** The enumeration type indicating which recombination lines are emitted. */
    ENUM_DEF(LineSelection, Standard, All, Custom)
        ENUM_VAL(LineSelection, Standard, "well-known lines and the series members that shape the nebular spectrum")
        ENUM_VAL(LineSelection, All, "all lines in the Case B tables")
        ENUM_VAL(LineSelection, Custom, "a user-specified list of lines")
    ENUM_END()

    ITEM_CONCRETE(RecombinationSEDFamily, SEDFamily,
                  "a family of hydrogen and helium recombination spectra for ionized gas of given state")

        PROPERTY_BOOL(includeFreeBoundHI, "include H I free-bound emission (recombination of H+)")
        ATTRIBUTE_DEFAULT_VALUE(includeFreeBoundHI, "true")

        PROPERTY_BOOL(includeFreeBoundHeI, "include He I free-bound emission (recombination of He+)")
        ATTRIBUTE_DEFAULT_VALUE(includeFreeBoundHeI, "true")

        PROPERTY_BOOL(includeFreeBoundHeII, "include He II free-bound emission (recombination of He2+)")
        ATTRIBUTE_DEFAULT_VALUE(includeFreeBoundHeII, "true")

        PROPERTY_BOOL(includeTwoPhotonHI, "include H I two-photon emission (2s -> 1s)")
        ATTRIBUTE_DEFAULT_VALUE(includeTwoPhotonHI, "true")

        PROPERTY_BOOL(includeTwoPhotonHeI, "include He I two-photon emission (2 1S -> 1 1S)")
        ATTRIBUTE_DEFAULT_VALUE(includeTwoPhotonHeI, "true")

        PROPERTY_BOOL(includeTwoPhotonHeII, "include He II two-photon emission (2s -> 1s)")
        ATTRIBUTE_DEFAULT_VALUE(includeTwoPhotonHeII, "true")

        PROPERTY_BOOL(includeFreeFree, "include free-free emission from H+, He+ and He2+ in the nebular continuum")
        ATTRIBUTE_DEFAULT_VALUE(includeFreeFree, "true")

        PROPERTY_ENUM(lineSelection, LineSelection, "the recombination lines to be emitted")
        ATTRIBUTE_DEFAULT_VALUE(lineSelection, "Standard")

        PROPERTY_BOOL(includeLinesHI, "include H I recombination lines")
        ATTRIBUTE_DEFAULT_VALUE(includeLinesHI, "true")
        ATTRIBUTE_RELEVANT_IF(includeLinesHI, "!lineSelectionCustom")

        PROPERTY_BOOL(includeLinesHeI, "include He I recombination lines")
        ATTRIBUTE_DEFAULT_VALUE(includeLinesHeI, "true")
        ATTRIBUTE_RELEVANT_IF(includeLinesHeI, "!lineSelectionCustom")

        PROPERTY_BOOL(includeLinesHeII, "include He II recombination lines")
        ATTRIBUTE_DEFAULT_VALUE(includeLinesHeII, "true")
        ATTRIBUTE_RELEVANT_IF(includeLinesHeII, "!lineSelectionCustom")

        PROPERTY_STRING(customLines, "the lines to be emitted, e.g. 'HI 3-2, HI 4-2, HeI 5876, HeII 4-3'")
        ATTRIBUTE_RELEVANT_IF(customLines, "lineSelectionCustom")
        ATTRIBUTE_REQUIRED_IF(customLines, "false")

    ITEM_END()

public:
    /** This constructor can be invoked programmatically by classes that use a hard-coded SED
        family. The newly created object is hooked up as a child to the specified parent in the
        simulation hierarchy, and its setup() function has been called. */
    explicit RecombinationSEDFamily(SimulationItem* parent, bool includeFreeFree = true);

protected:
    /** This function opens the Case B emissivity cubes and reads the per-species line index maps,
        caching each line's rest wavelength, emitting-atom mass and recombining-ion family. */
    void setupSelfBefore() override;

public:
    /** This function returns the number and type of parameters used by this SED family as a list
        of SnapshotParameter objects. */
    vector<SnapshotParameter> parameterInfo() const override;

    /** This function returns the intrinsic wavelength range of the SED family. */
    Range intrinsicWavelengthRange() const override;

    /** This function returns the specific luminosity \f$L_\lambda\f$ for the recombination line
        spectrum (thermally broadened lines) with the specified parameters at the specified
        wavelength. */
    double specificLuminosity(double wavelength, const Array& parameters) const override;

    /** This function constructs the normalized probability density function (pdf) and cumulative
        distribution function (cdf) for the recombination spectrum with the specified parameters,
        over a wavelength grid that resolves the lines. */
    double cdf(Array& lambdav, Array& pv, Array& Pv, const Range& wavelengthRange,
               const Array& parameters) const override;

    //======================== Data Members =======================

private:
    // aggregated Case B emissivity cube Emis(line, T, ne) per species: [0] H I, [1] He I, [2] He II
    StoredTable<3> _cube[3];

    // one cached entry per recombination line
    struct RecombLine
    {
        int cubeId;         // 0 = H I, 1 = He I, 2 = He II
        int lineIndex;      // 1-based line index into the cube
        double wavelength;  // rest-frame wavelength [m]
        double mass;        // emitting-atom mass for thermal broadening [kg]
        int ionFamily;      // 0 = H+, 1 = He+, 2 = He2+
    };
    vector<RecombLine> _lines;
};

//////////////////////////////////////////////////////////////////////

#endif
