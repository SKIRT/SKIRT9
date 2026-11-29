/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "RecombinationSEDFamily.hpp"
#include "Constants.hpp"
#include "FatalError.hpp"
#include "GasContinuumEmission.hpp"
#include "Log.hpp"
#include "NR.hpp"
#include "StringUtils.hpp"
#include "TextInFile.hpp"

//////////////////////////////////////////////////////////////////////

namespace
{
    // intrinsic wavelength range of the recombination and nebular continuum spectrum: 1 nm to 10 m
    constexpr double minWavelength = 1e-9;  // [m]
    constexpr double maxWavelength = 10.0;  // [m]

    // principal H I, He I and He II free-bound and two-photon continuum edges [m] resolved in cdf()
    const double continuumEdges[] = {227.86e-10, 303.78e-10,  504.26e-10,  601.40e-10,  911.75e-10,
                                     2051.5e-10, 2601.0e-10,  3422.0e-10,  3646.0e-10,  5696.0e-10,
                                     8204.0e-10, 14584.0e-10, 22788.0e-10, 32814.0e-10, 36470.0e-10};

    // emitting-atom masses for thermal broadening [kg]
    constexpr double massH = 1.67262192e-27;
    constexpr double massHe = 6.6464764e-27;

    // cgs conversions for the Case B emissivity formula
    constexpr double perCm3 = 1e-6;  // SI number density [1/m3] -> [1/cm3]
    constexpr double cm3 = 1e6;      // SI volume [m3] -> [cm3]

    // the three species cubes and their line index maps, in cube-id order (0 H I, 1 He I, 2 He II)
    const char* cubeFiles[3] = {"HI_CaseB_all_lines.stab", "HeI_CaseB_all_lines.stab", "HeII_CaseB_all_lines.stab"};
    const char* mapFiles[3] = {"HI_line_index_map.txt", "HeI_line_index_map.txt", "HeII_line_index_map.txt"};

    // a Gaussian line profile normalized to unit area, in units of 1/m
    inline double gaussian(double lambda, double center, double sigma)
    {
        double x = (lambda - center) / sigma;
        return std::exp(-0.5 * x * x) / (sigma * std::sqrt(2. * M_PI));
    }

    // species names in cube-id order
    const char* speciesNames[3] = {"HI", "HeI", "HeII"};

    // the standard line set for H I and He II: maximum upper level for each lower level (0 = none)
    int standardMaxUpper(int cubeId, int lower)
    {
        if (cubeId == 0)
        {
            switch (lower)
            {
                case 2: return 15;  // Balmer
                case 3: return 15;  // Paschen
                case 4: return 12;  // Brackett
                case 5: return 8;   // Pfund
                case 6: return 8;   // Humphreys
            }
        }
        if (cubeId == 2)
        {
            switch (lower)
            {
                case 2: return 6;   // incl. 1640 A
                case 3: return 8;   // incl. 4686 A
                case 4: return 12;  // incl. 5411 A and the Pickering series
                case 5: return 8;
            }
        }
        return 0;
    }

    // the standard line set for He I: rest wavelengths in Angstrom as labelled in the line index map
    const double standardHeI[] = {2945., 3188.,  3614.,  3889.,  3965.,  4026.,  4388.,  4471.,
                                  4713., 4922.,  5016.,  5048.,  5876.,  6678.,  7065.,  7281.,
                                  9464., 10830., 12527., 12785., 12968., 17003., 18685., 20581.};

    // vacuum wavelengths in Angstrom of the standard He I lines (same order as standardHeI): the
    // g_k A_ki weighted mean of the Ritz wavelengths of the multiplet components in the NIST Atomic
    // Spectra Database; the line index map only carries the conventional (air, rounded) labels
    const double standardHeIVacuum[] = {2945.964,  3188.665,  3614.673,  3889.745,  3965.851,  4027.347,
                                        4389.162,  4472.757,  4714.490,  4923.305,  5017.077,  5049.146,
                                        5877.289,  6679.996,  7067.197,  7283.357,  9466.179,  10833.138,
                                        12530.911, 12788.436, 12971.977, 17007.140, 18690.456, 20586.905};

    // converts an air wavelength to vacuum (Morton 2000, ApJS 130, 403); wavelengths in Angstrom
    double airToVacuum(double air)
    {
        double vac = air;
        for (int i = 0; i != 3; ++i)
        {
            double s2 = 1e8 / (vac * vac);
            vac = air * (1. + 8.34254e-5 + 2.406147e-2 / (130. - s2) + 1.5998e-4 / (38.9 - s2));
        }
        return vac;
    }

    // relative wavelength tolerances for matching custom lines given by wavelength (nearest line) and
    // for identifying the standard He I lines (whose map wavelengths equal the labels above)
    constexpr double wavelengthTolerance = 2e-3;
    constexpr double standardTolerance = 1e-4;
}

//////////////////////////////////////////////////////////////////////

RecombinationSEDFamily::RecombinationSEDFamily(SimulationItem* parent, bool includeFreeFree)
{
    parent->addChild(this);
    _includeFreeBoundHI = true;
    _includeFreeBoundHeI = true;
    _includeFreeBoundHeII = true;
    _includeTwoPhotonHI = true;
    _includeTwoPhotonHeI = true;
    _includeTwoPhotonHeII = true;
    _includeFreeFree = includeFreeFree;
    _lineSelection = LineSelection::Standard;
    _includeLinesHI = true;
    _includeLinesHeI = true;
    _includeLinesHeII = true;
    setup();
}

//////////////////////////////////////////////////////////////////////

void RecombinationSEDFamily::setupSelfBefore()
{
    SEDFamily::setupSelfBefore();

    // read all lines from the line index maps
    struct MapLine
    {
        int cubeId, index, upper, lower;
        double wavelength;  // [m]
    };
    vector<MapLine> all;
    for (int c = 0; c != 3; ++c)
    {
        TextInFile in(this, mapFiles[c], "recombination line index map", true);
        in.addColumn("line index");
        in.addColumn("upper level");
        in.addColumn("lower level");
        in.addColumn("wavelength", "wavelength", "micron");
        double index, upper, lower, wav_m;
        while (in.readRow(index, upper, lower, wav_m))
            all.push_back({c, static_cast<int>(index), static_cast<int>(upper), static_cast<int>(lower), wav_m});
    }

    // select the lines
    vector<bool> selected(all.size(), false);
    if (lineSelection() == LineSelection::Custom)
    {
        for (string entry : StringUtils::split(customLines(), ","))
        {
            entry = StringUtils::squeeze(entry);
            if (entry.empty()) continue;
            auto tokens = StringUtils::split(entry, " ");
            if (tokens.size() != 2)
                throw FATALERROR("Invalid custom recombination line specification: '" + entry + "'");

            int cubeId = -1;
            for (int c = 0; c != 3; ++c)
                if (StringUtils::toLower(tokens[0]) == StringUtils::toLower(speciesNames[c])) cubeId = c;
            if (cubeId < 0) throw FATALERROR("Unknown species in custom recombination line: '" + entry + "'");

            int match = -1;
            auto levels = StringUtils::split(tokens[1], "-");
            if (levels.size() == 2)
            {
                bool ok1, ok2;
                int upper = static_cast<int>(StringUtils::toDouble(levels[0], &ok1));
                int lower = static_cast<int>(StringUtils::toDouble(levels[1], &ok2));
                if (!ok1 || !ok2) throw FATALERROR("Invalid levels in custom recombination line: '" + entry + "'");
                for (size_t i = 0; i != all.size(); ++i)
                    if (all[i].cubeId == cubeId && all[i].upper == upper && all[i].lower == lower) match = i;
            }
            else
            {
                bool ok;
                double wav = StringUtils::toDouble(tokens[1], &ok) * 1e-10;
                if (!ok || wav <= 0.)
                    throw FATALERROR("Invalid wavelength in custom recombination line: '" + entry + "'");
                double best = wavelengthTolerance;
                for (size_t i = 0; i != all.size(); ++i)
                {
                    double rel = std::abs(all[i].wavelength - wav) / wav;
                    if (all[i].cubeId == cubeId && rel <= best)
                    {
                        best = rel;
                        match = i;
                    }
                }
            }
            if (match < 0) throw FATALERROR("No recombination line in the Case B tables matches '" + entry + "'");
            selected[match] = true;
        }
    }
    else
    {
        bool includeSpecies[3] = {includeLinesHI(), includeLinesHeI(), includeLinesHeII()};
        for (size_t i = 0; i != all.size(); ++i)
        {
            const auto& ml = all[i];
            if (!includeSpecies[ml.cubeId]) continue;
            if (lineSelection() == LineSelection::All)
                selected[i] = true;
            else if (ml.cubeId == 1)
            {
                for (double w : standardHeI)
                    if (std::abs(ml.wavelength - w * 1e-10) <= standardTolerance * w * 1e-10) selected[i] = true;
            }
            else
                selected[i] = ml.upper <= standardMaxUpper(ml.cubeId, ml.lower);
        }
    }

    // cache the selected lines and open the cubes that are needed
    bool needCube[3] = {false, false, false};
    for (size_t i = 0; i != all.size(); ++i)
    {
        if (!selected[i]) continue;
        const auto& ml = all[i];
        // He I map wavelengths are air labels: emit at the NIST vacuum wavelength for the standard
        // lines, and at the label converted to vacuum for the others
        double wavelength = ml.wavelength;
        if (ml.cubeId == 1)
        {
            double label = ml.wavelength * 1e10;
            wavelength = airToVacuum(label) * 1e-10;
            for (size_t k = 0; k != sizeof(standardHeI) / sizeof(standardHeI[0]); ++k)
                if (std::abs(label - standardHeI[k]) <= standardTolerance * standardHeI[k])
                    wavelength = standardHeIVacuum[k] * 1e-10;
        }
        _lines.push_back({ml.cubeId, ml.index, wavelength, ml.cubeId == 0 ? massH : massHe, ml.cubeId});
        needCube[ml.cubeId] = true;
    }
    for (int c = 0; c != 3; ++c)
        if (needCube[c]) _cube[c].open(this, cubeFiles[c], "line(1),T(K),n(1/cm3)", "Emis(1)");

    // log the number of lines per species
    int count[3] = {0, 0, 0};
    for (const auto& rl : _lines) count[rl.cubeId]++;
    find<Log>()->info(type() + " emits " + std::to_string(count[0]) + " H I, " + std::to_string(count[1]) + " He I and "
                      + std::to_string(count[2]) + " He II recombination lines");
}

//////////////////////////////////////////////////////////////////////

vector<SnapshotParameter> RecombinationSEDFamily::parameterInfo() const
{
    return {
        SnapshotParameter::custom("temperature", "temperature", "K"),
        SnapshotParameter::custom("electron number density", "numbervolumedensity", "1/cm3"),
        SnapshotParameter::custom("ionized hydrogen number density", "numbervolumedensity", "1/cm3"),
        SnapshotParameter::custom("singly ionized helium number density", "numbervolumedensity", "1/cm3"),
        SnapshotParameter::custom("doubly ionized helium number density", "numbervolumedensity", "1/cm3"),
        SnapshotParameter::custom("volume", "volume", "cm3"),
    };
}

//////////////////////////////////////////////////////////////////////

Range RecombinationSEDFamily::intrinsicWavelengthRange() const
{
    return Range(minWavelength, maxWavelength);
}

//////////////////////////////////////////////////////////////////////

double RecombinationSEDFamily::specificLuminosity(double wavelength, const Array& parameters) const
{
    if (wavelength < minWavelength || wavelength > maxWavelength) return 0.;

    double T = parameters[0];
    double ne = parameters[1] * perCm3;
    double nHII = parameters[2] * perCm3;
    double nHeII = parameters[3] * perCm3;
    double nHeIII = parameters[4] * perCm3;
    double V_cm3 = parameters[5] * cm3;

    if (T <= 0. || ne <= 0.) return 0.;

    double kT_over_mc2 = Constants::k() * T / (Constants::c() * Constants::c());

    // nebular continuum (free-bound, two-photon and optionally free-free) [W/m]
    using GCE = GasContinuumEmission;
    using Sp = GasContinuumEmission::Species;
    double L = 0.;
    if (includeFreeBoundHI()) L += GCE::freeBoundLuminosity(wavelength, T, ne, Sp::HI, nHII, V_cm3);
    if (includeFreeBoundHeI()) L += GCE::freeBoundLuminosity(wavelength, T, ne, Sp::HeI, nHeII, V_cm3);
    if (includeFreeBoundHeII()) L += GCE::freeBoundLuminosity(wavelength, T, ne, Sp::HeII, nHeIII, V_cm3);
    if (includeTwoPhotonHI()) L += GCE::twoPhotonLuminosity(wavelength, T, ne, Sp::HI, nHII, nHeII, nHeIII, V_cm3);
    if (includeTwoPhotonHeI()) L += GCE::twoPhotonLuminosity(wavelength, T, ne, Sp::HeI, nHII, nHeII, nHeIII, V_cm3);
    if (includeTwoPhotonHeII()) L += GCE::twoPhotonLuminosity(wavelength, T, ne, Sp::HeII, nHII, nHeII, nHeIII, V_cm3);
    if (includeFreeFree())
        L += GCE::freeFreeLuminosity(wavelength, T, ne, 1, nHII + nHeII, V_cm3)
             + GCE::freeFreeLuminosity(wavelength, T, ne, 2, nHeIII, V_cm3);

    for (const auto& rl : _lines)
    {
        double sigma = rl.wavelength * std::sqrt(kT_over_mc2 / rl.mass);
        if (std::abs(wavelength - rl.wavelength) > 8. * sigma) continue;

        double nIon = rl.ionFamily == 2 ? nHeIII : (rl.ionFamily == 1 ? nHeII : nHII);
        // eps [W m3]; L [W] = eps * ne * nIon * V_cm3 * 1e6 (cgs densities and volume)
        double eps = _cube[rl.cubeId](static_cast<double>(rl.lineIndex), T, ne);
        double Lline = eps * ne * nIon * V_cm3 * 1e6;
        if (Lline > 0.) L += Lline * gaussian(wavelength, rl.wavelength, sigma);
    }
    return L;
}

//////////////////////////////////////////////////////////////////////

double RecombinationSEDFamily::cdf(Array& lambdav, Array& pv, Array& Pv, const Range& wavelengthRange,
                                   const Array& parameters) const
{
    double T = parameters[0];

    // build a wavelength grid that resolves the lines: a log grid over the range plus a cluster of
    // points across a few thermal widths around every line inside the range
    vector<double> grid;
    double logSpan = std::log10(wavelengthRange.max() / wavelengthRange.min());
    int numCont = std::max(500, static_cast<int>(std::ceil(250. * logSpan)));
    for (int i = 0; i <= numCont; ++i)
        grid.push_back(wavelengthRange.min()
                       * std::pow(wavelengthRange.max() / wavelengthRange.min(), double(i) / numCont));

    for (double edge : continuumEdges)
    {
        double left = edge * (1. - 1e-6);
        double right = edge * (1. + 1e-6);
        if (wavelengthRange.contains(left)) grid.push_back(left);
        if (wavelengthRange.contains(right)) grid.push_back(right);
    }

    double kT_over_mc2 = Constants::k() * std::max(T, 1.) / (Constants::c() * Constants::c());
    for (const auto& rl : _lines)
    {
        if (!wavelengthRange.contains(rl.wavelength)) continue;
        double sigma = rl.wavelength * std::sqrt(kT_over_mc2 / rl.mass);
        int numLine = 15;
        for (int j = -numLine; j <= numLine; ++j)
        {
            double lam = rl.wavelength + j * (6. * sigma / numLine);
            if (wavelengthRange.contains(lam)) grid.push_back(lam);
        }
    }

    std::sort(grid.begin(), grid.end());
    grid.erase(std::unique(grid.begin(), grid.end()), grid.end());

    lambdav = NR::array(grid);
    pv.resize(lambdav.size());
    for (size_t i = 0; i != lambdav.size(); ++i) pv[i] = specificLuminosity(lambdav[i], parameters);

    return NR::cdf2(false, lambdav, pv, Pv);
}

//////////////////////////////////////////////////////////////////////
