/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "FreeFreeGasMix.hpp"
#include "Constants.hpp"
#include "DisjointWavelengthGrid.hpp"
#include "FatalError.hpp"
#include "GasContinuumEmission.hpp"
#include "MaterialState.hpp"
#include "SnapshotParameter.hpp"
#include "StringUtils.hpp"

////////////////////////////////////////////////////////////////////

namespace
{
    // indices for custom state variables
    constexpr int NUMBER_HII = 0;
    constexpr int NUMBER_HEII = 1;
    constexpr int NUMBER_HEIII = 2;

    // solar composition of Asplund et al. (2009): metallicity, and atomic number and log number
    // abundance (12 + log n_X/n_H) of the supported metals
    constexpr double solarMetallicity = 0.0134;
    struct Element
    {
        const char* symbol;
        int atomicNumber;
        double logEps;
    };
    const Element solarElements[] = {{"C", 6, 8.43},   {"N", 7, 7.83},   {"O", 8, 8.69},   {"Ne", 10, 7.93},
                                     {"Na", 11, 6.24}, {"Mg", 12, 7.60}, {"Al", 13, 6.45}, {"Si", 14, 7.51},
                                     {"S", 16, 7.12},  {"Cl", 17, 5.50}, {"Ar", 18, 6.40}, {"K", 19, 5.03},
                                     {"Ca", 20, 6.34}, {"Fe", 26, 7.50}, {"Ni", 28, 6.22}};

    // unit conversions between SI and the cgs units used by GasContinuumEmission
    constexpr double perCm3 = 1e-6;  // number density [1/m3] -> [1/cm3]
    constexpr double cm3 = 1e6;      // volume [m3] -> [cm3]

    // reference electron density for the default cross section [1/m3]
    constexpr double referenceDensity = 1e6;

    // an emission wavelength grid with given characteristic wavelengths
    class FreeFreeWavelengthGrid : public DisjointWavelengthGrid
    {
    public:
        explicit FreeFreeWavelengthGrid(const Array& wavelengths) : _wavelengths(wavelengths) {}

    protected:
        void setupSelfBefore() override
        {
            DisjointWavelengthGrid::setupSelfBefore();
            setWavelengthRange(_wavelengths, true);
        }

    private:
        Array _wavelengths;
    };
}

////////////////////////////////////////////////////////////////////

void FreeFreeGasMix::setupSelfBefore()
{
    EmittingGasMix::setupSelfBefore();

    if (minEmissionWavelength() >= maxEmissionWavelength())
        throw FATALERROR("The minimum emission wavelength should be smaller than the maximum emission wavelength");

    // parse the metal ion specification
    for (string entry : StringUtils::split(metalIons(), ","))
    {
        entry = StringUtils::squeeze(entry);
        if (entry.empty()) continue;

        // split off the optional fraction
        double fraction = 1.;
        auto parts = StringUtils::split(entry, ":");
        if (parts.size() > 2) throw FATALERROR("Invalid metal ion specification: '" + entry + "'");
        if (parts.size() == 2)
        {
            bool ok;
            fraction = StringUtils::toDouble(StringUtils::squeeze(parts[1]), &ok);
            if (!ok || fraction < 0. || fraction > 1.)
                throw FATALERROR("Invalid ionization fraction in metal ion specification: '" + entry + "'");
        }
        string ion = StringUtils::squeeze(parts[0]);

        // split the ion into element symbol and charge
        size_t n = 0;
        while (n < ion.size() && std::isalpha(static_cast<unsigned char>(ion[n]))) ++n;
        string symbol = ion.substr(0, n);
        string charge = ion.substr(n);
        int q = 0;
        if (!charge.empty() && charge.find_first_not_of('+') == string::npos)
            q = charge.size();
        else if (charge.size() >= 2 && charge.back() == '+'
                 && charge.find_first_not_of("0123456789") == charge.size() - 1)
            q = std::stoi(charge.substr(0, charge.size() - 1));
        else
            throw FATALERROR("Invalid ion charge in metal ion specification: '" + entry + "'");

        const Element* element = nullptr;
        for (const auto& el : solarElements)
            if (symbol == el.symbol) element = &el;
        if (!element) throw FATALERROR("Unsupported element in metal ion specification: '" + entry + "'");
        if (q < 1 || q > element->atomicNumber)
            throw FATALERROR("Invalid ion charge in metal ion specification: '" + entry + "'");

        _metalIonList.push_back({q, fraction * std::pow(10., element->logEps - 12.) / solarMetallicity});
    }

    // construct the logarithmic emission wavelength grid
    int n = numEmissionWavelengths();
    double logMin = std::log10(minEmissionWavelength());
    double logMax = std::log10(maxEmissionWavelength());
    Array lambdav(n);
    for (int i = 0; i != n; ++i) lambdav[i] = std::pow(10., logMin + (logMax - logMin) * i / (n - 1));
    _emissionWLG = new FreeFreeWavelengthGrid(lambdav);
    addChild(_emissionWLG);
    _emissionWLG->setup();  // set up now, because the wavelength bias distribution may need it during its setup
}

////////////////////////////////////////////////////////////////////

bool FreeFreeGasMix::hasExtraSpecificState() const
{
    return true;
}

////////////////////////////////////////////////////////////////////

bool FreeFreeGasMix::hasContinuumEmission() const
{
    return true;
}

////////////////////////////////////////////////////////////////////

vector<SnapshotParameter> FreeFreeGasMix::parameterInfo() const
{
    return {
        SnapshotParameter::custom("ionized hydrogen number density", "numbervolumedensity", "1/cm3"),
        SnapshotParameter::custom("singly ionized helium number density", "numbervolumedensity", "1/cm3"),
        SnapshotParameter::custom("doubly ionized helium number density", "numbervolumedensity", "1/cm3"),
    };
}

////////////////////////////////////////////////////////////////////

vector<StateVariable> FreeFreeGasMix::specificStateVariableInfo() const
{
    return vector<StateVariable>{
        StateVariable::numberDensity(),
        StateVariable::metallicity(),
        StateVariable::temperature(),
        StateVariable::custom(NUMBER_HII, "ionized hydrogen number density", "numbervolumedensity"),
        StateVariable::custom(NUMBER_HEII, "singly ionized helium number density", "numbervolumedensity"),
        StateVariable::custom(NUMBER_HEIII, "doubly ionized helium number density", "numbervolumedensity")};
}

////////////////////////////////////////////////////////////////////

void FreeFreeGasMix::initializeSpecificState(MaterialState* state, double metallicity, double temperature,
                                             const Array& params) const
{
    // leave the properties at zero if the cell does not contain any material for this component
    if (state->numberDensity() > 0.)
    {
        // if no value was imported, use the default value
        state->setMetallicity(metallicity >= 0. ? metallicity : defaultMetallicity());
        state->setTemperature(temperature > 0. ? temperature : defaultTemperature());

        // if no ion densities were imported, assume fully ionized hydrogen
        if (params.size() >= 3)
        {
            state->setCustom(NUMBER_HII, max(0., params[0]));
            state->setCustom(NUMBER_HEII, max(0., params[1]));
            state->setCustom(NUMBER_HEIII, max(0., params[2]));
        }
        else
        {
            state->setCustom(NUMBER_HII, state->numberDensity());
        }
    }
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::mass() const
{
    return Constants::Mproton();
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::freeFreeLuminosity(double lambda, double T, double Z, double ne, double nHII, double nHeII,
                                          double nHeIII, double V) const
{
    if (T <= 0. || ne <= 0. || V <= 0.) return 0.;

    // convert to the cgs units used by GasContinuumEmission
    double ne_cgs = ne * perCm3;
    double V_cgs = V * cm3;

    // ionized hydrogen
    double L = GasContinuumEmission::freeFreeLuminosity(lambda, T, ne_cgs, 1, nHII * perCm3, V_cgs);

    // ionized helium
    if (includeHelium())
        L += GasContinuumEmission::freeFreeLuminosity(lambda, T, ne_cgs, 1, nHeII * perCm3, V_cgs)
             + GasContinuumEmission::freeFreeLuminosity(lambda, T, ne_cgs, 2, nHeIII * perCm3, V_cgs);

    // metal ions, assumed to be co-spatial with the ionized hydrogen
    if (Z > 0.)
        for (const auto& mi : _metalIonList)
            L += GasContinuumEmission::freeFreeLuminosity(lambda, T, ne_cgs, mi.charge,
                                                          Z * mi.abundance * nHII * perCm3, V_cgs);
    return L;
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::freeFreeOpacity(double lambda, double T, double Z, double ne, double nHII, double nHeII,
                                       double nHeIII) const
{
    if (T <= 0. || ne <= 0.) return 0.;

    // the emissivity and the Planck function both underflow far in the Wien tail, where the opacity is negligible
    double u = Constants::h() * Constants::c() / (lambda * Constants::k() * T);
    if (u > 600.) return 0.;

    // free-free emissivity per unit volume, wavelength and solid angle [W/m3/m/sr]
    double j = freeFreeLuminosity(lambda, T, Z, ne, nHII, nHeII, nHeIII, 1.) / (4. * M_PI);
    if (j <= 0.) return 0.;

    // Planck function [W/m2/m/sr]; use expm1 for accuracy in the Rayleigh-Jeans regime
    double lambda5 = lambda * lambda * lambda * lambda * lambda;
    double B = 2. * Constants::h() * Constants::c() * Constants::c() / lambda5 / std::expm1(u);
    if (!(B > 0.)) return 0.;

    // Kirchhoff's law (includes the correction for stimulated emission)
    return j / B;
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::sectionAbs(double lambda) const
{
    // fully ionized hydrogen at the reference density and the default temperature and metallicity
    double n = referenceDensity;
    return freeFreeOpacity(lambda, defaultTemperature(), defaultMetallicity(), n, n, 0., 0.) / n;
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::sectionSca(double /*lambda*/) const
{
    return 0.;
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::sectionExt(double lambda) const
{
    return sectionAbs(lambda);
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::opacityAbs(double lambda, const MaterialState* state, const PhotonPacket* /*pp*/) const
{
    double ne = state->numberDensity();
    if (ne <= 0.) return 0.;
    return freeFreeOpacity(lambda, state->temperature(), state->metallicity(), ne, state->custom(NUMBER_HII),
                           state->custom(NUMBER_HEII), state->custom(NUMBER_HEIII));
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::opacitySca(double /*lambda*/, const MaterialState* /*state*/, const PhotonPacket* /*pp*/) const
{
    return 0.;
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::opacityExt(double lambda, const MaterialState* state, const PhotonPacket* pp) const
{
    return opacityAbs(lambda, state, pp);
}

////////////////////////////////////////////////////////////////////

DisjointWavelengthGrid* FreeFreeGasMix::emissionWavelengthGrid() const
{
    return _emissionWLG;
}

////////////////////////////////////////////////////////////////////

Array FreeFreeGasMix::emissionSpectrum(const MaterialState* state, const Array& /*Jv*/) const
{
    const Array& lambdav = _emissionWLG->lambdav();
    int n = lambdav.size();
    Array Lv(n);

    double ne = state->numberDensity();
    if (ne <= 0.) return Lv;

    double T = state->temperature();
    double Z = state->metallicity();
    double nHII = state->custom(NUMBER_HII);
    double nHeII = state->custom(NUMBER_HEII);
    double nHeIII = state->custom(NUMBER_HEIII);
    double V = state->volume();

    for (int i = 0; i != n; ++i) Lv[i] = freeFreeLuminosity(lambdav[i], T, Z, ne, nHII, nHeII, nHeIII, V);
    return Lv;
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::indicativeTemperature(const MaterialState* state, const Array& /*Jv*/) const
{
    return state->temperature();
}

////////////////////////////////////////////////////////////////////
