/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef RECOMBINATIONSEDFAMILY_HPP
#define RECOMBINATIONSEDFAMILY_HPP

#include "SEDFamily.hpp"
#include <array>

////////////////////////////////////////////////////////////////////

/** An instance of the RecombinationSEDFamily class represents the hydrogen and helium
    recombination emission (Case B lines plus the associated nebular continuum) of ionized gas
    whose state is provided directly, rather than solved for.

    Photoionization calculations compute the electron density, temperature and ion densities of the
    ionized gas from a radiation field, and then emit the recombination lines from Case B
    emissivity tables together with the nebular continuum. This %SED family performs only that
    final emission step: it takes the per-entity state as imported parameters and returns the
    corresponding recombination spectrum over an intrinsic wavelength range of \f$1\,\mathrm{nm}\f$
    to \f$10\,\mathrm{m}\f$. It is intended for users who already have the ionized-gas state from a
    hydrodynamical or photoionization calculation and want to turn it into primary emission.

    The line emission reads the same aggregated Case B emissivity cubes that DiffuseIonizedGasMix
    uses (one cube per species, sliced by line index), and the continuum (free-bound, two-photon
    and, optionally, free-free) is computed by the same GasContinuumEmission routines, with two
    refinements relative to DiffuseIonizedGasMix: (1) the He I (\f$2\,^1\mathrm{S}_0 \to
    1\,^1\mathrm{S}_0\f$) two-photon continuum is included by default, and (2) all He I lines are
    emitted at vacuum wavelengths (matching H I and He II).

    <b>Parameters</b>

    When imported from a text column file, the parameters must appear in the following order in the
    specified default units (unless overridden by column headers):

    \f[ T\,(\mathrm{K}) \quad n_\mathrm{e}\,(\mathrm{cm^{-3}}) \quad n(\mathrm{H^+})\,(\mathrm{cm^{-3}})
    \quad n(\mathrm{He^+})\,(\mathrm{cm^{-3}}) \quad n(\mathrm{He^{2+}})\,(\mathrm{cm^{-3}}) \quad
    V\,(\mathrm{cm^3}) \f]

    Each selected line contributes an integrated luminosity \f$L_\mathrm{line} =
    \varepsilon(T, n_\mathrm{e})\, n_\mathrm{e}\, n_\mathrm{ion}\, V\f$ placed at its vacuum rest
    wavelength \f$\lambda_0\f$ as a normalized Gaussian profile with thermal Doppler dispersion
    \f$\sigma_\lambda = \lambda_0 \sqrt{k_\mathrm{B} T / (m c^2)}\f$ (evaluated out to
    \f$\pm 8\sigma_\lambda\f$), where \f$m\f$ is the hydrogen or helium atomic mass. The
    recombining ion density \f$n_\mathrm{ion}\f$ is \f$n(\mathrm{H^+})\f$ for H I lines,
    \f$n(\mathrm{He^+})\f$ for He I lines and \f$n(\mathrm{He^{2+}})\f$ for He II lines.

    <b>Case B line tables and grid ranges</b>

    The Case B emissivity cubes exclude the Lyman series, so Lyman-\f$\alpha\f$ is not emitted (its
    escape is governed by resonant radiative transfer rather than optically thin emissivity).
    Log-linear interpolation in \f$(T, n_\mathrm{e})\f$ is performed on the stored tables, clamping
    out-of-range values to the nearest grid boundary:
    - H I (658 lines, \f$n_\mathrm{u} \le 99\f$, \f$2 \le n_\mathrm{l} \le 8\f$; Storey & Hummer
      1995): \f$T \in [10^2, 2.51\times 10^4]\,\mathrm{K}\f$, \f$n_\mathrm{e} \in [10^2,
      10^6]\,\mathrm{cm^{-3}}\f$;
    - He I (44 lines; Porter et al. 2012, 2013): \f$T \in [5000, 2.5\times 10^4]\,\mathrm{K}\f$,
      \f$n_\mathrm{e} \in [10, 10^{14}]\,\mathrm{cm^{-3}}\f$;
    - He II (221 lines, \f$n_\mathrm{u} \le 25\f$, \f$2 \le n_\mathrm{l} \le 14\f$; Storey & Hummer
      1995): \f$T \in [398, 10^5]\,\mathrm{K}\f$, \f$n_\mathrm{e} \in [1, 10^8]\,\mathrm{cm^{-3}}\f$.

    <b>Free-free emission</b>

    By default, the nebular continuum includes free-free emission from \f$\mathrm{H^+}\f$,
    \f$\mathrm{He^+}\f$ and \f$\mathrm{He^{2+}}\f$. When the \em includeFreeFree flag is turned off,
    only the free-bound and two-photon continua are included together with the recombination lines.
    This is intended for simulations in which the free-free emission is treated as secondary
    emission by a FreeFreeGasMix medium component (which also supports metal ions and free-free
    self-absorption), so that the free-free emission is not counted twice. The same imported
    snapshot file can then be shared between the primary source and the medium; see the
    FreeFreeGasMix class documentation.

    <b>Selecting species and lines</b>

    The free-bound and two-photon continua can be switched on or off separately for each of the
    three species H I, He I and He II; see GasContinuumEmission for the underlying models and
    wavelength limits.

    By default (\em lineSelection = Standard), the line spectrum is restricted to 82 lines (38 H I,
    24 He I, and 20 He II) comprising the principal diagnostic lines and the series members that
    shape the spectrum near the series limits:

    - H I (38 lines): Balmer and Paschen series up to upper level 15, Brackett up to 12, Pfund and
      Humphreys up to 8;
    - He I (24 lines): 2945, 3188, 3614, 3889, 3965, 4026, 4388, 4471, 4713, 4922, 5016, 5048,
      5876, 6678, 7065, 7281, 9464, 10830, 12527, 12785, 12968, 17003, 18685, 20581 Å (these are
      the conventional rounded air-wavelength labels in the line index map; the 24 standard lines
      are emitted at the \f$g_k A_{ki}\f$-weighted NIST Ritz vacuum wavelengths of their multiplet
      components, and the remaining 20 He I lines in \em All / \em Custom mode at their map label
      converted from air to vacuum following Morton 2000);
    - He II (20 lines): lower level 2 up to upper level 6 (incl. 1640 Å), lower level 3 up to 8
      (incl. 4686 Å), lower level 4 up to 12 (incl. 5411 Å and the Pickering series), lower level 5
      up to 8.

    In \em Standard and \em All modes, the lines of each species can be switched off with the \em
    includeLinesHI, \em includeLinesHeI and \em includeLinesHeII flags. With \em lineSelection =
    All, all 923 lines in the Case B tables (658 H I, 44 He I, 221 He II) are available. With \em
    lineSelection = Custom, the \em customLines string lists the lines explicitly, separated by
    commas. Each entry consists of the species (HI, HeI or HeII, case-insensitive) followed either
    by the upper and lower principal quantum numbers (e.g. "HI 3-2" for H\f$\alpha\f$; supported
    for HI and HeII only, since the He I map carries no level numbers), or by a wavelength in
    Ångström (e.g. "HeI 5876"), in which case the line of that species whose map wavelength (vacuum
    for H I and He II, conventional air label for He I) is nearest to the given value within 0.2
    percent is selected.

    <b>Resource pack</b>

    The Case B emissivity cubes and line index maps are part of the \c SKIRT9_Resources_AtomsMolecules
    resource pack (version 9 or later), which is shared with DiffuseIonizedGasMix. */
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
    /** This constructor can be invoked programmatically by classes that use a hard-coded %SED
        family. The newly created object is hooked up as a child to the specified parent in the
        simulation hierarchy, and its setup() function has been called. */
    explicit RecombinationSEDFamily(SimulationItem* parent, bool includeFreeFree = true);

protected:
    /** This function opens the Case B emissivity cubes and reads the per-species line index maps,
        caching each selected line's vacuum rest wavelength, emitting-atom mass and recombining-ion
        family. */
    void setupSelfBefore() override;

public:
    /** This function returns the number and type of parameters used by this %SED family as a list
        of SnapshotParameter objects. */
    vector<SnapshotParameter> parameterInfo() const override;

    /** This function returns the intrinsic wavelength range of the %SED family (1 nm to 10 m). */
    Range intrinsicWavelengthRange() const override;

    /** This function returns the specific luminosity \f$L_\lambda\f$ [W/m] for the recombination
        spectrum (enabled nebular continuum components plus thermally broadened recombination lines)
        with the specified parameters at the specified wavelength, or zero outside the intrinsic
        wavelength range. */
    double specificLuminosity(double wavelength, const Array& parameters) const override;

    /** This function constructs the normalized probability density function (pdf) and cumulative
        distribution function (cdf) for the recombination spectrum with the specified parameters,
        over a wavelength grid that resolves both the nebular continuum edges and the emission
        lines, and returns the integrated luminosity [W] over the specified wavelength range. */
    double cdf(Array& lambdav, Array& pv, Array& Pv, const Range& wavelengthRange,
               const Array& parameters) const override;

    //======================== Data Members =======================

private:
    // precomputed Case B log-emissivity table for the selected lines of one species: [0] H I, [1] He I, [2] He II
    struct SpeciesCube
    {
        size_t numLines{0};
        size_t numT{0};
        size_t numNe{0};
        bool allPositive{true};
        vector<double> tAxis;
        vector<double> logTAxis;
        vector<double> neAxis;
        vector<double> logNeAxis;
        vector<double> logEmis;  // layout: ((iT * numNe + iNe) * numLines) + localIndex
    };
    std::array<SpeciesCube, 3> _speciesCubes;

    // one cached entry per selected recombination line, sorted by ascending wavelength
    struct RecombLine
    {
        size_t cubeId{0};       // 0 = H I, 1 = He I, 2 = He II
        int lineIndex{0};       // 1-based line index into the resource cube
        size_t localIndex{0};   // 0-based index within _speciesCubes[cubeId]
        double wavelength{0.};  // vacuum rest-frame wavelength [m]
        size_t ionFamily{0};    // 0 = H+, 1 = He+, 2 = He2+
    };
    vector<RecombLine> _lines;
};

////////////////////////////////////////////////////////////////////

#endif
