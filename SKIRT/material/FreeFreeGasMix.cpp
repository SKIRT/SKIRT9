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
#include <array>

////////////////////////////////////////////////////////////////////

namespace
{
    // indices for custom state variables
    constexpr int indexHII = 0;
    constexpr int indexHeII = 1;
    constexpr int indexHeIII = 2;
    constexpr int indexFirstMetalIon = 3;

    // supported metal elements (Li to Zn, 3 <= Z <= 30)
    struct Element
    {
        const char* symbol{nullptr};
        int atomicNumber{0};
    };
    constexpr std::array<Element, 28> supportedElements = {
        {{"Li", 3},  {"Be", 4},  {"B", 5},   {"C", 6},   {"N", 7},   {"O", 8},   {"F", 9},
         {"Ne", 10}, {"Na", 11}, {"Mg", 12}, {"Al", 13}, {"Si", 14}, {"P", 15},  {"S", 16},
         {"Cl", 17}, {"Ar", 18}, {"K", 19},  {"Ca", 20}, {"Sc", 21}, {"Ti", 22}, {"V", 23},
         {"Cr", 24}, {"Mn", 25}, {"Fe", 26}, {"Co", 27}, {"Ni", 28}, {"Cu", 29}, {"Zn", 30}}};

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
    static_assert(maxIonCharge == GasContinuumEmission::maxCharge, "maxIonCharge must match GasContinuumEmission");

    EmittingGasMix::setupSelfBefore();

    if (minEmissionWavelength() >= maxEmissionWavelength())
        throw FATALERROR("The minimum emission wavelength should be smaller than the maximum emission wavelength");

    _maxCharge = includeHelium() ? 2 : 1;

    // parse the metal ion specification
    for (string entry : StringUtils::split(metalIons(), ","))
    {
        entry = StringUtils::squeeze(entry);
        if (entry.empty()) continue;

        // split the ion into element symbol and charge
        size_t n = 0;
        while (n < entry.size() && std::isalpha(static_cast<unsigned char>(entry[n]))) ++n;
        string symbol = entry.substr(0, n);
        string charge = entry.substr(n);
        int q = 0;
        if (!charge.empty() && charge.find_first_not_of('+') == string::npos)
            q = static_cast<int>(charge.size());
        else if (charge.size() >= 2 && charge.back() == '+'
                 && charge.find_first_not_of("0123456789") == charge.size() - 1)
            q = std::stoi(charge.substr(0, charge.size() - 1));
        else
            throw FATALERROR("Invalid ion charge in metal ion specification: '" + entry + "'");

        const Element* element = nullptr;
        for (const auto& el : supportedElements)
            if (symbol == el.symbol) element = &el;
        if (!element) throw FATALERROR("Unsupported element in metal ion specification: '" + entry + "'");
        if (q < 1 || q > element->atomicNumber)
            throw FATALERROR("Invalid ion charge in metal ion specification: '" + entry + "'");

        string canonicalName = symbol + (q == 1 ? "+" : std::to_string(q) + "+");
        for (const auto& existing : _metalIonList)
            if (existing.name == canonicalName)
                throw FATALERROR("Duplicate metal ion in specification: '" + canonicalName + "'");

        _metalIonList.push_back({canonicalName, q});
        _maxCharge = max(_maxCharge, q);
    }

    if (!defaultMetalIonRatios().empty() && defaultMetalIonRatios().size() != _metalIonList.size())
        throw FATALERROR("The number of default metal ion ratios must match the number of configured metal ions");

    // construct the logarithmic emission wavelength grid
    size_t n = static_cast<size_t>(numEmissionWavelengths());
    double logMin = std::log10(minEmissionWavelength());
    double logMax = std::log10(maxEmissionWavelength());
    Array lambdav(n);
    for (size_t i = 0; i != n; ++i)
        lambdav[i] = std::pow(10., logMin + (logMax - logMin) * static_cast<double>(i) / static_cast<double>(n - 1));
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
    vector<SnapshotParameter> result{
        SnapshotParameter::custom("ionized hydrogen number density", "numbervolumedensity", "1/cm3"),
        SnapshotParameter::custom("singly ionized helium number density", "numbervolumedensity", "1/cm3"),
        SnapshotParameter::custom("doubly ionized helium number density", "numbervolumedensity", "1/cm3"),
    };
    for (const auto& mi : _metalIonList)
        result.push_back(SnapshotParameter::custom(mi.name + " number density", "numbervolumedensity", "1/cm3"));
    return result;
}

////////////////////////////////////////////////////////////////////

vector<StateVariable> FreeFreeGasMix::specificStateVariableInfo() const
{
    vector<StateVariable> result{
        StateVariable::numberDensity(), StateVariable::temperature(),
        StateVariable::custom(indexHII, "ionized hydrogen number density", "numbervolumedensity"),
        StateVariable::custom(indexHeII, "singly ionized helium number density", "numbervolumedensity"),
        StateVariable::custom(indexHeIII, "doubly ionized helium number density", "numbervolumedensity")};
    int numMetalIons = static_cast<int>(_metalIonList.size());
    for (int k = 0; k != numMetalIons; ++k)
        result.push_back(StateVariable::custom(indexFirstMetalIon + k, _metalIonList[k].name + " number density",
                                               "numbervolumedensity"));
    return result;
}

////////////////////////////////////////////////////////////////////

void FreeFreeGasMix::initializeSpecificState(MaterialState* state, double /*metallicity*/, double temperature,
                                             const Array& params) const
{
    // leave the properties at zero if the cell does not contain any material for this component
    if (state->numberDensity() > 0.)
    {
        // if no temperature was imported, use the default value
        state->setTemperature(temperature > 0. ? temperature : defaultTemperature());

        int numMetalIons = static_cast<int>(_metalIonList.size());

        // if ion densities were imported, copy them; otherwise assume a geometric medium with n(H+) = n_e
        if (params.size())
        {
            state->setCustom(indexHII, max(0., params[0]));
            state->setCustom(indexHeII, max(0., params[1]));
            state->setCustom(indexHeIII, max(0., params[2]));
            for (int k = 0; k != numMetalIons; ++k) state->setCustom(indexFirstMetalIon + k, max(0., params[3 + k]));
        }
        else
        {
            double nHII = state->numberDensity();
            state->setCustom(indexHII, nHII);
            if (numMetalIons)
            {
                const auto& ratios = defaultMetalIonRatios();
                if (static_cast<int>(ratios.size()) != numMetalIons)
                    throw FATALERROR("A geometric medium with metal ions requires defaultMetalIonRatios matching "
                                     "metalIons");
                for (int k = 0; k != numMetalIons; ++k)
                    state->setCustom(indexFirstMetalIon + k, max(0., nHII * ratios[k]));
            }
        }
    }
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::mass() const
{
    return Constants::Mproton();
}

////////////////////////////////////////////////////////////////////

int FreeFreeGasMix::collectIonDensitiesByCharge(double nHII, double nHeII, double nHeIII, const MaterialState* state,
                                                std::array<double, maxIonCharge + 1>& nByCharge) const
{
    for (int z = 1; z <= _maxCharge; ++z) nByCharge[static_cast<size_t>(z)] = 0.;
    int maxActiveZ = 0;

    if (nHII > 0.)
    {
        nByCharge[1] += nHII;
        maxActiveZ = 1;
    }
    if (includeHelium())
    {
        if (nHeII > 0.)
        {
            nByCharge[1] += nHeII;
            if (maxActiveZ < 1) maxActiveZ = 1;
        }
        if (nHeIII > 0.)
        {
            nByCharge[2] += nHeIII;
            if (maxActiveZ < 2) maxActiveZ = 2;
        }
    }

    int numMetalIons = static_cast<int>(_metalIonList.size());
    if (state)
    {
        for (int k = 0; k != numMetalIons; ++k)
        {
            double nIon = state->custom(indexFirstMetalIon + k);
            if (nIon > 0.)
            {
                int z = _metalIonList[k].charge;
                nByCharge[static_cast<size_t>(z)] += nIon;
                if (z > maxActiveZ) maxActiveZ = z;
            }
        }
    }
    else if (nHII > 0.)
    {
        const auto& ratios = defaultMetalIonRatios();
        int numRatios = min(numMetalIons, static_cast<int>(ratios.size()));
        for (int k = 0; k != numRatios; ++k)
        {
            double nIon = nHII * ratios[k];
            if (nIon > 0.)
            {
                int z = _metalIonList[k].charge;
                nByCharge[static_cast<size_t>(z)] += nIon;
                if (z > maxActiveZ) maxActiveZ = z;
            }
        }
    }

    for (int z = 1; z <= maxActiveZ; ++z) nByCharge[static_cast<size_t>(z)] *= perCm3;
    return maxActiveZ;
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::freeFreeLuminosity(double lambda, double T, double ne, double nHII, double nHeII, double nHeIII,
                                          const MaterialState* state, double V) const
{
    if (T <= 0. || ne <= 0. || V <= 0.) return 0.;

    std::array<double, maxIonCharge + 1> nByCharge;
    int maxActiveZ = collectIonDensitiesByCharge(nHII, nHeII, nHeIII, state, nByCharge);
    if (maxActiveZ == 0) return 0.;

    return GasContinuumEmission::freeFreeLuminosityMultiZ(lambda, T, ne * perCm3, nByCharge, maxActiveZ, V * cm3);
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::freeFreeOpacity(double lambda, double T, double ne, double nHII, double nHeII, double nHeIII,
                                       const MaterialState* state) const
{
    if (T <= 0. || ne <= 0.) return 0.;

    // the emissivity and the Planck function both underflow far in the Wien tail, where the opacity is negligible
    double u = Constants::h() * Constants::c() / (lambda * Constants::k() * T);
    if (u > 600.) return 0.;

    // free-free emissivity per unit volume, wavelength and solid angle [W/m3/m/sr]
    double j = freeFreeLuminosity(lambda, T, ne, nHII, nHeII, nHeIII, state, 1.) / (4. * M_PI);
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
    // fully ionized hydrogen at the reference density and the default temperature (plus any default metal ion ratios)
    double n = referenceDensity;
    return freeFreeOpacity(lambda, defaultTemperature(), n, n, 0., 0., nullptr) / n;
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
    return freeFreeOpacity(lambda, state->temperature(), ne, state->custom(indexHII), state->custom(indexHeII),
                           state->custom(indexHeIII), state);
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
    double ne = state->numberDensity();
    double T = state->temperature();
    double V = state->volume();
    if (ne <= 0. || T <= 0. || V <= 0.) return Array(lambdav.size());

    std::array<double, maxIonCharge + 1> nByCharge;
    int maxActiveZ = collectIonDensitiesByCharge(state->custom(indexHII), state->custom(indexHeII),
                                                 state->custom(indexHeIII), state, nByCharge);
    if (maxActiveZ == 0) return Array(lambdav.size());

    return GasContinuumEmission::freeFreeLuminositySpectrumMultiZ(lambdav, T, ne * perCm3, nByCharge, maxActiveZ,
                                                                  V * cm3);
}

////////////////////////////////////////////////////////////////////

double FreeFreeGasMix::indicativeTemperature(const MaterialState* state, const Array& /*Jv*/) const
{
    return state->temperature();
}

////////////////////////////////////////////////////////////////////
