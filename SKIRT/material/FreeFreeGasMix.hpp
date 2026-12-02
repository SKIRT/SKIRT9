/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef FREEFREEGASMIX_HPP
#define FREEFREEGASMIX_HPP

#include "EmittingGasMix.hpp"
#include <array>

////////////////////////////////////////////////////////////////////

/** The FreeFreeGasMix class describes the free-free (thermal bremsstrahlung) emission and
    absorption of an ionized gas whose state (electron density, temperature and ion densities) is
    provided directly. The free-free emission is launched as secondary continuum emission, and
    the corresponding free-free absorption (including self-absorption of the free-free emission
    itself) is included in the medium opacity.

    <b>Configuring the simulation</b>
    Launching the secondary free-free emission requires a simulation mode that includes gas
    emission (\em GasEmission or \em DustAndGasEmission); because the medium state does not depend
    on the radiation field, \em iteratePrimaryEmission and \em iterateSecondaryEmission can be
    disabled unless another medium component requires iteration.
    Additionally, FreeFreeGasMix class is designed to be combined with a primary source using the
    RecombinationSEDFamily with its \em includeFreeFree flag turned off. The primary source then
    emits the hydrogen and helium recombination lines and the free-bound and two-photon continua,
    while this medium emits the free-free continuum, including the contribution of metal ions, as
    secondary emission and absorbs both the primary and secondary radiation through free-free
    absorption. Both can be configured to read the same snapshot file, using the \em useColumns
    property of the imported source and medium to select the relevant columns by name.

    <b>Medium state</b>
    The number density of the medium component is interpreted as the electron number density
    \f$n_\mathrm{e}\f$; the mass of a material entity is taken to be the proton mass. An imported
    medium component should therefore be configured to import number density (\em massType =
    NumberDensity, default unit \f$\mathrm{cm^{-3}}\f$) rather than mass or mass density, supplying
    \f$n_\mathrm{e}\f$ in its density column. The gas temperature \f$T\f$ is obtained from the
    temperature column of an imported medium component if the \em importTemperature flag is
    enabled.Ootherwise the default value configured for this material mix is used. In addition, an
    imported medium component must always provide the following custom parameters (in this order
    and with these default units, unless overridden by column headers):

    \f[ n(\mathrm{H^+})\,(\mathrm{cm^{-3}}) \quad n(\mathrm{He^+})\,(\mathrm{cm^{-3}}) \quad
    n(\mathrm{He^{2+}})\,(\mathrm{cm^{-3}}) \quad [\,n(X_1^{q_1+})\,(\mathrm{cm^{-3}}) \quad \dots\,] \f]

    The three hydrogen and helium ion columns are always required for an imported medium even when
    \em includeHelium is false (unused helium columns may be set to zero), followed by one number
    density column for each metal ion listed in the \em metalIons property, in that order. If these
    parameters are not imported (i.e. for a geometric medium component), the gas is assumed to have
    \f$n(\mathrm{H^+}) = n_\mathrm{e}\f$, \f$n(\mathrm{He^+}) = n(\mathrm{He^{2+}}) = 0\f$, and
    \f$n(X_k^{q_k+}) = r_k\,n(\mathrm{H^+})\f$ where \f$r_k\f$ are the number density ratios
    configured through \em defaultMetalIonRatios.

    <b>Free-free emissivity</b>

    The free-free luminosity per unit wavelength of a cell with volume \f$V\f$ is

    \f[ L_\lambda = V\, n_\mathrm{e} \sum_i n_i\, \gamma_\lambda^\mathrm{ff}(T, Z_i), \f]

    where the sum runs over the ion species with charge \f$Z_i\f$ and number density \f$n_i\f$,
    and the emission coefficient (in Gaussian cgs units) is

    \f[ \gamma_\lambda^\mathrm{ff}(T, Z_i) = \frac{32\pi e^6 Z_i^2}{3 m_\mathrm{e} c^2}
    \left(\frac{2\pi}{3 k_\mathrm{B} m_\mathrm{e} T}\right)^{1/2} \frac{1}{\lambda^2}\,
    g_\mathrm{ff}(Z_i, T, \lambda)\, \mathrm{e}^{-hc/(\lambda k_\mathrm{B} T)}. \f]

    The non-relativistic thermally averaged Gaunt factor \f$g_\mathrm{ff}(Z_i, T, \lambda)\f$ of
    van Hoof et al. (2014) is evaluated by centered bicubic Lagrange interpolation for the charge
    of each species over \f$\log_{10}\gamma^2 \in [-6, 10]\f$ (with \f$\gamma^2 = Z_i^2\,
    \mathrm{Ry}/(k_\mathrm{B} T)\f$) and \f$\log_{10} u \in [-16, 13]\f$ (with \f$u =
    hc/(\lambda k_\mathrm{B} T)\f$), clamping outside that grid; see the GasContinuumEmission
    class.

    <b>Free-free absorption</b>

    Assuming local thermodynamic equilibrium for the thermal electrons, the net free-free
    absorption coefficient (including the \f$1 - \mathrm{e}^{-hc/(\lambda k_\mathrm{B} T)}\f$
    correction for stimulated emission) follows from Kirchhoff's law,

    \f[ \kappa_\lambda^\mathrm{ff} = \frac{j_\lambda^\mathrm{ff}}{B_\lambda(T)} = \frac{L_\lambda}{4\pi
    V B_\lambda(T)}, \f]

    where \f$B_\lambda(T)\f$ is the Planck function (evaluated using \c expm1 for accuracy in the
    Rayleigh-Jeans regime, and returning zero in the far Wien tail \f$hc/(\lambda k_\mathrm{B} T) >
    600\f$). This opacity is evaluated directly at each photon packet's wavelength and applied to
    both primary and secondary packets, reproducing free-free self-absorption (such as the
    optically thick \f$I_\lambda \to B_\lambda(T)\f$ turnover at long radio wavelengths).
    Scattering is not included; electron scattering can be added through a separate medium
    component with an ElectronMix if needed.

    <b>Selecting the ion species</b>

    By default, only H\f$^+\f$ (\f$Z_i=1\f$, density \f$n(\mathrm{H^+})\f$) is included. When
    the \em includeHelium flag is turned on, He\f$^+\f$ (\f$Z_i=1\f$) and He\f$^{2+}\f$
    (\f$Z_i=2\f$) are added using the imported ion densities. Metal ions are added through the
    \em metalIons string, a comma-separated list of distinct ion names of the form
    "element charge", for example "O2+, O+, N+, Ne2+, S+, S2+". The charge is written as an
    optional integer followed by a plus sign ("O2+", "N+") or as a series of plus signs ("O++"),
    up to the atomic number of the element (all elements from Li to Zn, \f$3 \le Z \le 30\f$, are
    supported). For an imported medium, each listed metal ion adds a corresponding number density
    column \f$n(X^{q+})\f$ (with column description e.g. "O2+ number density"). For a geometric
    medium, the number density of each listed metal ion is obtained by multiplying
    \f$n(\mathrm{H^+})\f$ by the corresponding entry in \em defaultMetalIonRatios. The electrons
    released by helium and the metals are assumed to be included in the imported electron density.

    <b>Emission wavelength grid</b>

    Whereas the free-free absorption opacity is evaluated analytically at arbitrary wavelengths,
    the secondary free-free emission spectrum is discretized on a logarithmic wavelength grid
    configured by the \em minEmissionWavelength, \em maxEmissionWavelength and \em
    numEmissionWavelengths properties (default \f$0.0912\,\mu\mathrm{m}\f$ to \f$1\,\mathrm{m}\f$
    with 300 points configurable from \f$1\,\mathrm{nm}\f$ to \f$10\,\mathrm{m}\f$). */
class FreeFreeGasMix : public EmittingGasMix
{
    ITEM_CONCRETE(FreeFreeGasMix, EmittingGasMix,
                  "a gas mix for free-free emission and absorption by ionized gas of given state")
        ATTRIBUTE_TYPE_INSERT(FreeFreeGasMix, "CustomMediumState")

        PROPERTY_DOUBLE(defaultTemperature, "the default temperature of the gas")
        ATTRIBUTE_QUANTITY(defaultTemperature, "temperature")
        ATTRIBUTE_MIN_VALUE(defaultTemperature, "[100")
        ATTRIBUTE_MAX_VALUE(defaultTemperature, "1e9]")
        ATTRIBUTE_DEFAULT_VALUE(defaultTemperature, "1e4")
        ATTRIBUTE_DISPLAYED_IF(defaultTemperature, "Level2")

        PROPERTY_BOOL(includeHelium, "include free-free emission from He+ and He2+")
        ATTRIBUTE_DEFAULT_VALUE(includeHelium, "false")

        PROPERTY_STRING(metalIons, "the metal ions to be included, e.g. 'O2+, O+, N+' (empty for none)")
        ATTRIBUTE_REQUIRED_IF(metalIons, "false")

        PROPERTY_DOUBLE_LIST(defaultMetalIonRatios,
                             "the default number density ratios of the metal ions relative to H+")
        ATTRIBUTE_MIN_VALUE(defaultMetalIonRatios, "[0")
        ATTRIBUTE_MAX_VALUE(defaultMetalIonRatios, "1e10]")
        ATTRIBUTE_REQUIRED_IF(defaultMetalIonRatios, "false")
        ATTRIBUTE_DISPLAYED_IF(defaultMetalIonRatios, "Level2")

        PROPERTY_DOUBLE(minEmissionWavelength, "the shortest wavelength of the free-free emission grid")
        ATTRIBUTE_QUANTITY(minEmissionWavelength, "wavelength")
        ATTRIBUTE_MIN_VALUE(minEmissionWavelength, "1 nm")
        ATTRIBUTE_MAX_VALUE(minEmissionWavelength, "1 m")
        ATTRIBUTE_DEFAULT_VALUE(minEmissionWavelength, "0.0912 micron")
        ATTRIBUTE_DISPLAYED_IF(minEmissionWavelength, "Level2")

        PROPERTY_DOUBLE(maxEmissionWavelength, "the longest wavelength of the free-free emission grid")
        ATTRIBUTE_QUANTITY(maxEmissionWavelength, "wavelength")
        ATTRIBUTE_MIN_VALUE(maxEmissionWavelength, "1 nm")
        ATTRIBUTE_MAX_VALUE(maxEmissionWavelength, "10 m")
        ATTRIBUTE_DEFAULT_VALUE(maxEmissionWavelength, "1 m")
        ATTRIBUTE_DISPLAYED_IF(maxEmissionWavelength, "Level2")

        PROPERTY_INT(numEmissionWavelengths, "the number of points in the free-free emission grid")
        ATTRIBUTE_MIN_VALUE(numEmissionWavelengths, "10")
        ATTRIBUTE_MAX_VALUE(numEmissionWavelengths, "100000")
        ATTRIBUTE_DEFAULT_VALUE(numEmissionWavelengths, "300")
        ATTRIBUTE_DISPLAYED_IF(numEmissionWavelengths, "Level2")

    ITEM_END()

    //============= Construction - Setup - Destruction =============

protected:
    /** This function verifies the configuration and constructs the emission wavelength grid. */
    void setupSelfBefore() override;

    //======== Capabilities =======

public:
    /** This function returns true, indicating that the cross sections returned by this material
        mix depend on the values of specific state variables other than the number density. */
    bool hasExtraSpecificState() const override;

    /** This function returns true, indicating that this material mix supports secondary
        continuum emission. */
    bool hasContinuumEmission() const override;

    //======== Medium state setup =======

public:
    /** This function returns the number and type of import parameters required by this material
        mix: the number densities of H+, He+ and He2+, followed by the number density of each
        configured metal ion. */
    vector<SnapshotParameter> parameterInfo() const override;

    /** This function returns a list of StateVariable objects describing the specific state
        variables used by this material mix: the number density (interpreted as the electron
        density), the temperature, and custom variables holding the number densities of H+, He+,
        He2+ and any configured metal ions. */
    vector<StateVariable> specificStateVariableInfo() const override;

    /** This function initializes the specific state variables from the imported values, or from
        the default values if no value was imported. */
    void initializeSpecificState(MaterialState* state, double metallicity, double temperature,
                                 const Array& params) const override;

    //======== Low-level material properties =======

public:
    /** This function returns the mass of a material entity, which is taken to be the proton mass
        (one electron per hydrogen nucleus in fully ionized hydrogen gas). */
    double mass() const override;

    /** This function returns the free-free absorption cross section per electron at the given
        wavelength for the default temperature, fully ionized hydrogen gas (including any
        configured default metal ion ratios), and a reference electron density of 1
        cm\f$^{-3}\f$. Because the free-free opacity scales with the square of the density, this
        value is indicative only. */
    double sectionAbs(double lambda) const override;

    /** This function returns zero; scattering is not supported. */
    double sectionSca(double lambda) const override;

    /** This function returns the same value as sectionAbs(). */
    double sectionExt(double lambda) const override;

    //======== High-level photon life cycle =======

public:
    /** This function returns the free-free absorption opacity \f$\kappa_\lambda^\mathrm{ff}\f$
        for the given wavelength and material state, obtained from the free-free emissivity
        through Kirchhoff's law. */
    double opacityAbs(double lambda, const MaterialState* state, const PhotonPacket* pp) const override;

    /** This function returns zero; scattering is not supported. */
    double opacitySca(double lambda, const MaterialState* state, const PhotonPacket* pp) const override;

    /** This function returns the same value as opacityAbs(). */
    double opacityExt(double lambda, const MaterialState* state, const PhotonPacket* pp) const override;

    //======== Secondary continuum emission =======

public:
    /** This function returns the wavelength grid on which the free-free emission spectrum is
        discretized. */
    DisjointWavelengthGrid* emissionWavelengthGrid() const override;

    /** This function returns the free-free emission spectrum (luminosity per unit wavelength) of
        the cell represented by the given material state. The spectrum does not depend on the
        radiation field. */
    Array emissionSpectrum(const MaterialState* state, const Array& Jv) const override;

    /** This function returns the gas temperature of the cell. */
    double indicativeTemperature(const MaterialState* state, const Array& Jv) const override;

    //======================== Private functions =======================

private:
    // maximum ionic charge supported (covering H to Zn)
    static constexpr size_t maxIonCharge = 30;

    /** This function sums the active ion number densities by integer charge Z into \em nByCharge
        in cgs units [cm\f$^{-3}\f$] and returns the highest active charge (or 0 if none). */
    int collectIonDensitiesByCharge(double nHII, double nHeII, double nHeIII, const MaterialState* state,
                                    std::array<double, maxIonCharge + 1>& nByCharge) const;

    /** This function returns the free-free luminosity per unit wavelength [W/m] at wavelength
        \f$\lambda\f$ [m] for the given temperature [K], electron and H/He ion number densities
        [m\f$^{-3}\f$], volume [m\f$^3\f$], and metal ion number densities [m\f$^{-3}\f$] (either
        from \em state if non-null, or from \em defaultMetalIonRatios scaled by \em nHII). */
    double freeFreeLuminosity(double lambda, double T, double ne, double nHII, double nHeII, double nHeIII,
                              const MaterialState* state, double V) const;

    /** This function returns the free-free absorption opacity [1/m] at wavelength \f$\lambda\f$ [m]
        for the given temperature [K] and number densities [m\f$^{-3}\f$]. */
    double freeFreeOpacity(double lambda, double T, double ne, double nHII, double nHeII, double nHeIII,
                           const MaterialState* state) const;

    //======================== Data Members ========================

private:
    // the emission wavelength grid, constructed during setup
    DisjointWavelengthGrid* _emissionWLG{nullptr};

    // the configured metal ions: canonical label (e.g. "O2+") and ionic charge
    struct MetalIon
    {
        string name;
        int charge{0};
    };
    vector<MetalIon> _metalIonList;

    // highest ionic charge that may be active in this configuration
    int _maxCharge{1};
};

////////////////////////////////////////////////////////////////////

#endif
