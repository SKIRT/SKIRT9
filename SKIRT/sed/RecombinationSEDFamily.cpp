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
#include "StoredTable.hpp"
#include "StringUtils.hpp"
#include "TextInFile.hpp"

////////////////////////////////////////////////////////////////////

namespace
{
    // intrinsic wavelength range of the recombination and nebular continuum spectrum: 1 nm to 10 m
    constexpr double minWavelength = 1e-9;  // [m]
    constexpr double maxWavelength = 10.0;  // [m]

    // principal H I, He I and He II free-bound and two-photon continuum edges [m] resolved in cdf()
    constexpr std::array<double, 15> continuumEdges = {
        {227.86e-10, 303.78e-10, 504.26e-10, 601.40e-10, 911.75e-10, 2051.5e-10, 2601.0e-10, 3422.0e-10, 3646.0e-10,
         5696.0e-10, 8204.0e-10, 14584.0e-10, 22788.0e-10, 32814.0e-10, 36470.0e-10}};

    // emitting-atom masses for thermal broadening [kg]
    constexpr double massH = 1.67262192e-27;
    constexpr double massHe = 6.6464764e-27;

    // cgs conversions for the Case B emissivity formula
    constexpr double perCm3 = 1e-6;  // SI number density [1/m3] -> [1/cm3]
    constexpr double cm3 = 1e6;      // SI volume [m3] -> [cm3]

    // the three species cubes and their line index maps, in cube-id order (0 H I, 1 He I, 2 He II)
    constexpr std::array<const char*, 3> cubeFiles = {
        {"HI_CaseB_all_lines.stab", "HeI_CaseB_all_lines.stab", "HeII_CaseB_all_lines.stab"}};
    constexpr std::array<const char*, 3> mapFiles = {
        {"HI_line_index_map.txt", "HeI_line_index_map.txt", "HeII_line_index_map.txt"}};

    // a Gaussian line profile normalized to unit area, in units of 1/m
    constexpr double invSqrt2Pi = 0.39894228040143267794;

    inline double gaussian(double lambda, double center, double sigma)
    {
        double x = (lambda - center) / sigma;
        return std::exp(-0.5 * x * x) * (invSqrt2Pi / sigma);
    }

    // log-axis bracket and precomputed 4-corner bilinear state matching StoredTable<3>
    struct AxisBracket
    {
        size_t right{1};
        double f{0.};
    };

    inline AxisBracket bracketLogAxis(const vector<double>& ax, const vector<double>& logAx, double val)
    {
        size_t len = ax.size();
        if (len <= 1) return {0, 0.};
        size_t right = static_cast<size_t>(std::lower_bound(ax.begin(), ax.end(), val) - ax.begin());
        double logVal = 0.;
        if (right == 0)
        {
            right = 1;
            logVal = logAx[0];
        }
        else if (right == len)
        {
            right = len - 1;
            logVal = logAx[right];
        }
        else
        {
            logVal = std::log(val);
        }
        double x1 = logAx[right - 1];
        double x2 = logAx[right];
        return {right, x2 > x1 ? (logVal - x1) / (x2 - x1) : 0.};
    }

    struct CubeInterpState
    {
        const double* r11{nullptr};
        const double* r01{nullptr};
        const double* r10{nullptr};
        const double* r00{nullptr};
        double w11{0.};
        double w01{0.};
        double w10{0.};
        double w00{0.};
        bool allPositive{true};

        inline double eval(size_t localIndex) const
        {
            if (allPositive)
                return std::exp(w11 * r11[localIndex] + w01 * r01[localIndex] + w10 * r10[localIndex]
                                + w00 * r00[localIndex]);
            double sum = 0.;
            if (w11 > 0.)
            {
                if (r11[localIndex] <= -1e299) return 0.;
                sum += w11 * r11[localIndex];
            }
            if (w01 > 0.)
            {
                if (r01[localIndex] <= -1e299) return 0.;
                sum += w01 * r01[localIndex];
            }
            if (w10 > 0.)
            {
                if (r10[localIndex] <= -1e299) return 0.;
                sum += w10 * r10[localIndex];
            }
            if (w00 > 0.)
            {
                if (r00[localIndex] <= -1e299) return 0.;
                sum += w00 * r00[localIndex];
            }
            return std::exp(sum);
        }
    };

    template<typename Cube> inline CubeInterpState makeCubeInterpState(const Cube& sc, double T, double ne)
    {
        AxisBracket bT = bracketLogAxis(sc.tAxis, sc.logTAxis, T);
        AxisBracket bNe = bracketLogAxis(sc.neAxis, sc.logNeAxis, ne);
        size_t iT1 = bT.right;
        size_t iT0 = iT1 > 0 ? iT1 - 1 : 0;
        size_t iNe1 = bNe.right;
        size_t iNe0 = iNe1 > 0 ? iNe1 - 1 : 0;
        const double* base = sc.logEmis.data();
        return {base + (iT1 * sc.numNe + iNe1) * sc.numLines,
                base + (iT0 * sc.numNe + iNe1) * sc.numLines,
                base + (iT1 * sc.numNe + iNe0) * sc.numLines,
                base + (iT0 * sc.numNe + iNe0) * sc.numLines,
                bT.f * bNe.f,
                (1. - bT.f) * bNe.f,
                bT.f * (1. - bNe.f),
                (1. - bT.f) * (1. - bNe.f),
                sc.allPositive};
    }

    // species names in cube-id order
    constexpr std::array<const char*, 3> speciesNames = {{"HI", "HeI", "HeII"}};

    // the standard line set for H I and He II: maximum upper level for each lower level (0 = none)
    int standardMaxUpper(size_t cubeId, int lower)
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

    // the standard line set for He I: rest wavelengths in Angstrom as labeled in the line index map
    constexpr std::array<double, 24> standardHeI = {{2945., 3188.,  3614.,  3889.,  3965.,  4026.,  4388.,  4471.,
                                                     4713., 4922.,  5016.,  5048.,  5876.,  6678.,  7065.,  7281.,
                                                     9464., 10830., 12527., 12785., 12968., 17003., 18685., 20581.}};

    // vacuum wavelengths in Angstrom of the standard He I lines (same order as standardHeI): the
    // g_k A_ki weighted mean of the Ritz wavelengths of the multiplet components in the NIST Atomic
    // Spectra Database; the line index map only carries the conventional (air, rounded) labels
    constexpr std::array<double, 24> standardHeIVacuum = {
        {2945.964, 3188.665,  3614.673,  3889.745,  3965.851,  4027.347,  4389.162,  4472.757,
         4714.490, 4923.305,  5017.077,  5049.146,  5877.289,  6679.996,  7067.197,  7283.357,
         9466.179, 10833.138, 12530.911, 12788.436, 12971.977, 17007.140, 18690.456, 20586.905}};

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

////////////////////////////////////////////////////////////////////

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

////////////////////////////////////////////////////////////////////

void RecombinationSEDFamily::setupSelfBefore()
{
    SEDFamily::setupSelfBefore();

    // read all lines from the line index maps
    struct MapLine
    {
        size_t cubeId{0};
        int index{0};
        int upper{0};
        int lower{0};
        double wavelength{0.};  // [m]
    };
    vector<MapLine> all;
    for (size_t c = 0; c != 3; ++c)
    {
        TextInFile in(this, mapFiles[c], "recombination line index map", true);
        in.addColumn("line index");
        in.addColumn("upper level");
        in.addColumn("lower level");
        in.addColumn("wavelength", "wavelength", "micron");
        double index, upper, lower, wav;
        while (in.readRow(index, upper, lower, wav))
            all.push_back({c, static_cast<int>(index), static_cast<int>(upper), static_cast<int>(lower), wav});
    }

    // select the lines (avoid std::vector<bool>)
    vector<char> selected(all.size(), 0);
    if (lineSelection() == LineSelection::Custom)
    {
        for (string entry : StringUtils::split(customLines(), ","))
        {
            entry = StringUtils::squeeze(entry);
            if (entry.empty()) continue;
            auto tokens = StringUtils::split(entry, " ");
            if (tokens.size() != 2)
                throw FATALERROR("Invalid custom recombination line specification: '" + entry + "'");

            size_t cubeId = 3;
            for (size_t c = 0; c != 3; ++c)
                if (StringUtils::toLower(tokens[0]) == StringUtils::toLower(speciesNames[c])) cubeId = c;
            if (cubeId == 3) throw FATALERROR("Unknown species in custom recombination line: '" + entry + "'");

            size_t match = all.size();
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
                    double rel = abs(all[i].wavelength - wav) / wav;
                    if (all[i].cubeId == cubeId && rel <= best)
                    {
                        best = rel;
                        match = i;
                    }
                }
            }
            if (match == all.size())
                throw FATALERROR("No recombination line in the Case B tables matches '" + entry + "'");
            selected[match] = 1;
        }
    }
    else
    {
        std::array<bool, 3> includeSpecies = {{includeLinesHI(), includeLinesHeI(), includeLinesHeII()}};
        for (size_t i = 0; i != all.size(); ++i)
        {
            const auto& ml = all[i];
            if (!includeSpecies[ml.cubeId]) continue;
            if (lineSelection() == LineSelection::All)
                selected[i] = 1;
            else if (ml.cubeId == 1)
            {
                for (double w : standardHeI)
                    if (abs(ml.wavelength - w * 1e-10) <= standardTolerance * w * 1e-10) selected[i] = 1;
            }
            else
                selected[i] = ml.upper <= standardMaxUpper(ml.cubeId, ml.lower) ? 1 : 0;
        }
    }

    // cache the selected lines, sort by ascending wavelength, and precompute log-emissivity cubes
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
            for (size_t k = 0; k != standardHeI.size(); ++k)
                if (abs(label - standardHeI[k]) <= standardTolerance * standardHeI[k])
                    wavelength = standardHeIVacuum[k] * 1e-10;
        }
        _lines.push_back({ml.cubeId, ml.index, 0, wavelength, ml.cubeId});
    }

    std::sort(_lines.begin(), _lines.end(),
              [](const RecombLine& a, const RecombLine& b) { return a.wavelength < b.wavelength; });

    std::array<vector<size_t>, 3> srcIndices;
    for (auto& rl : _lines)
    {
        rl.localIndex = srcIndices[rl.cubeId].size();
        srcIndices[rl.cubeId].push_back(static_cast<size_t>(rl.lineIndex - 1));
    }

    for (size_t c = 0; c != 3; ++c)
    {
        if (srcIndices[c].empty()) continue;
        StoredTable<3> cube(this, cubeFiles[c], "line(1),T(K),n(1/cm3)", "Emis(1)");
        auto& sc = _speciesCubes[c];
        sc.numLines = srcIndices[c].size();
        sc.numT = cube.axisSize<1>();
        sc.numNe = cube.axisSize<2>();
        sc.tAxis.assign(cube.axisData<1>(), cube.axisData<1>() + sc.numT);
        sc.neAxis.assign(cube.axisData<2>(), cube.axisData<2>() + sc.numNe);
        sc.logTAxis.resize(sc.numT);
        for (size_t iT = 0; iT != sc.numT; ++iT) sc.logTAxis[iT] = std::log(sc.tAxis[iT]);
        sc.logNeAxis.resize(sc.numNe);
        for (size_t iNe = 0; iNe != sc.numNe; ++iNe) sc.logNeAxis[iNe] = std::log(sc.neAxis[iNe]);

        sc.logEmis.resize(sc.numT * sc.numNe * sc.numLines);
        for (size_t iT = 0; iT != sc.numT; ++iT)
        {
            for (size_t iNe = 0; iNe != sc.numNe; ++iNe)
            {
                size_t base = (iT * sc.numNe + iNe) * sc.numLines;
                for (size_t l = 0; l != sc.numLines; ++l)
                {
                    double val = cube.valueAtIndices(srcIndices[c][l], iT, iNe);
                    if (val > 0.)
                        sc.logEmis[base + l] = std::log(val);
                    else
                    {
                        sc.logEmis[base + l] = -1e300;
                        sc.allPositive = false;
                    }
                }
            }
        }
    }

    // log the number of lines per species
    std::array<int, 3> count = {{static_cast<int>(srcIndices[0].size()), static_cast<int>(srcIndices[1].size()),
                                 static_cast<int>(srcIndices[2].size())}};
    find<Log>()->info(type() + " emits " + std::to_string(count[0]) + " H I, " + std::to_string(count[1]) + " He I and "
                      + std::to_string(count[2]) + " He II recombination lines");
}

////////////////////////////////////////////////////////////////////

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

////////////////////////////////////////////////////////////////////

Range RecombinationSEDFamily::intrinsicWavelengthRange() const
{
    return Range(minWavelength, maxWavelength);
}

////////////////////////////////////////////////////////////////////

double RecombinationSEDFamily::specificLuminosity(double wavelength, const Array& parameters) const
{
    if (wavelength < minWavelength || wavelength > maxWavelength) return 0.;

    double T = parameters[0];
    double ne = parameters[1] * perCm3;
    double nHII = parameters[2] * perCm3;
    double nHeII = parameters[3] * perCm3;
    double nHeIII = parameters[4] * perCm3;
    double volumeCgs = parameters[5] * cm3;

    if (T <= 0. || ne <= 0. || volumeCgs <= 0.) return 0.;
    if (nHII <= 0. && nHeII <= 0. && nHeIII <= 0.) return 0.;

    // nebular continuum (free-bound, two-photon and optionally free-free) [W/m]
    using Species = GasContinuumEmission::Species;
    double L = 0.;
    if (includeFreeBoundHI() && nHII > 0.)
        L += GasContinuumEmission::freeBoundLuminosity(wavelength, T, ne, Species::HI, nHII, volumeCgs);
    if (includeFreeBoundHeI() && nHeII > 0.)
        L += GasContinuumEmission::freeBoundLuminosity(wavelength, T, ne, Species::HeI, nHeII, volumeCgs);
    if (includeFreeBoundHeII() && nHeIII > 0.)
        L += GasContinuumEmission::freeBoundLuminosity(wavelength, T, ne, Species::HeII, nHeIII, volumeCgs);
    if (includeTwoPhotonHI() && nHII > 0.)
        L += GasContinuumEmission::twoPhotonLuminosity(wavelength, T, ne, Species::HI, nHII, nHeII, nHeIII, volumeCgs);
    if (includeTwoPhotonHeI() && nHeII > 0.)
        L += GasContinuumEmission::twoPhotonLuminosity(wavelength, T, ne, Species::HeI, nHII, nHeII, nHeIII, volumeCgs);
    if (includeTwoPhotonHeII() && nHeIII > 0.)
        L +=
            GasContinuumEmission::twoPhotonLuminosity(wavelength, T, ne, Species::HeII, nHII, nHeII, nHeIII, volumeCgs);
    if (includeFreeFree())
    {
        std::array<double, GasContinuumEmission::maxCharge + 1> nByCharge = {};
        nByCharge[1] = max(0., nHII) + max(0., nHeII);
        nByCharge[2] = max(0., nHeIII);
        int maxZ = nByCharge[2] > 0. ? 2 : (nByCharge[1] > 0. ? 1 : 0);
        if (maxZ > 0)
            L += GasContinuumEmission::freeFreeLuminosityMultiZ(wavelength, T, ne, nByCharge, maxZ, volumeCgs);
    }

    if (!_lines.empty())
    {
        double kTOverMc2 = Constants::k() * T / (Constants::c() * Constants::c());
        double sH = std::sqrt(kTOverMc2 / massH);
        double sHe = std::sqrt(kTOverMc2 / massHe);
        std::array<double, 3> relSigma = {{sH, sHe, sHe}};
        std::array<double, 3> ionDensities = {{nHII, nHeII, nHeIII}};

        double loWav = wavelength / (1. + 8.000001 * sH);
        double hiWav = (8.000001 * sH < 1.) ? wavelength / (1. - 8.000001 * sH) : maxWavelength;

        auto it = std::lower_bound(_lines.begin(), _lines.end(), loWav,
                                   [](const RecombLine& rl, double w) { return rl.wavelength < w; });
        std::array<bool, 3> stateReady = {{false, false, false}};
        std::array<CubeInterpState, 3> cubeStates;

        for (; it != _lines.end() && it->wavelength <= hiWav; ++it)
        {
            const auto& rl = *it;
            double nIon = ionDensities[rl.ionFamily];
            if (nIon <= 0.) continue;

            double sigma = rl.wavelength * relSigma[rl.cubeId];
            if (abs(wavelength - rl.wavelength) > 8. * sigma) continue;

            if (!stateReady[rl.cubeId])
            {
                cubeStates[rl.cubeId] = makeCubeInterpState(_speciesCubes[rl.cubeId], T, ne);
                stateReady[rl.cubeId] = true;
            }
            // eps [W m3]; L [W] = eps * ne * nIon * volumeCgs * 1e6 (cgs densities and volume)
            double eps = cubeStates[rl.cubeId].eval(rl.localIndex);
            double Lline = eps * ne * nIon * volumeCgs * 1e6;
            if (Lline > 0.) L += Lline * gaussian(wavelength, rl.wavelength, sigma);
        }
    }
    return L;
}

////////////////////////////////////////////////////////////////////

double RecombinationSEDFamily::cdf(Array& lambdav, Array& pv, Array& Pv, const Range& wavelengthRange,
                                   const Array& parameters) const
{
    double T = parameters[0];
    double ne = parameters[1] * perCm3;
    double nHII = parameters[2] * perCm3;
    double nHeII = parameters[3] * perCm3;
    double nHeIII = parameters[4] * perCm3;
    double volumeCgs = parameters[5] * cm3;

    if (T <= 0. || ne <= 0. || volumeCgs <= 0. || (nHII <= 0. && nHeII <= 0. && nHeIII <= 0.))
    {
        lambdav.resize(2);
        lambdav[0] = wavelengthRange.min();
        lambdav[1] = wavelengthRange.max();
        pv.resize(2);
        Pv.resize(2);
        return 0.;
    }

    // build a wavelength grid that resolves the lines: a log grid over the range plus a cluster of
    // points across a few thermal widths around every line inside the range
    double logSpan = std::log10(wavelengthRange.max() / wavelengthRange.min());
    size_t numCont = max(static_cast<size_t>(500), static_cast<size_t>(std::ceil(250. * logSpan)));
    vector<double> grid;
    grid.reserve(numCont + 33 + 31 * _lines.size());
    for (size_t i = 0; i <= numCont; ++i)
        grid.push_back(wavelengthRange.min()
                       * std::pow(wavelengthRange.max() / wavelengthRange.min(),
                                  static_cast<double>(i) / static_cast<double>(numCont)));

    for (double edge : continuumEdges)
    {
        double left = edge * (1. - 1e-6);
        double right = edge * (1. + 1e-6);
        if (wavelengthRange.contains(left)) grid.push_back(left);
        if (wavelengthRange.contains(right)) grid.push_back(right);
    }

    double kTOverMc2 = Constants::k() * T / (Constants::c() * Constants::c());
    double sH = std::sqrt(kTOverMc2 / massH);
    double sHe = std::sqrt(kTOverMc2 / massHe);
    std::array<double, 3> relSigma = {{sH, sHe, sHe}};

    for (const auto& rl : _lines)
    {
        if (!wavelengthRange.contains(rl.wavelength)) continue;
        double sigma = rl.wavelength * relSigma[rl.cubeId];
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
    size_t nGrid = lambdav.size();

    // evaluate enabled continuum components across the wavelength grid in a single batch
    if (includeFreeBoundHI() || includeFreeBoundHeI() || includeFreeBoundHeII() || includeTwoPhotonHI()
        || includeTwoPhotonHeI() || includeTwoPhotonHeII() || includeFreeFree())
    {
        pv = GasContinuumEmission::continuumLuminositySpectrum(
            lambdav, T, ne, nHII, nHeII, nHeIII, volumeCgs, includeFreeBoundHI(), includeFreeBoundHeI(),
            includeFreeBoundHeII(), includeTwoPhotonHI(), includeTwoPhotonHeI(), includeTwoPhotonHeII(),
            includeFreeFree());
    }
    else
    {
        pv.resize(nGrid);
    }

    // evaluate active line emissivities once per cell and accumulate each Gaussian only over its +-8 sigma support
    if (!_lines.empty())
    {
        std::array<double, 3> ionDensities = {{nHII, nHeII, nHeIII}};
        std::array<CubeInterpState, 3> cubeStates;
        for (size_t c = 0; c != 3; ++c)
            if (_speciesCubes[c].numLines > 0 && ionDensities[c] > 0.)
                cubeStates[c] = makeCubeInterpState(_speciesCubes[c], T, ne);

        bool monotonicLeft = (8.000001 * sH < 1.);
        std::array<size_t, 3> iStart = {{0, 0, 0}};
        double gridMin = lambdav[0];
        double gridMax = lambdav[nGrid - 1];

        for (const auto& rl : _lines)
        {
            double nIon = ionDensities[rl.ionFamily];
            if (nIon <= 0.) continue;

            double sigma = rl.wavelength * relSigma[rl.cubeId];
            double tol = 8. * sigma;
            double left = rl.wavelength - 8.000001 * sigma;
            double right = rl.wavelength + 8.000001 * sigma;
            if (right < gridMin || left > gridMax) continue;

            double eps = cubeStates[rl.cubeId].eval(rl.localIndex);
            double Lline = eps * ne * nIon * volumeCgs * 1e6;
            if (Lline <= 0.) continue;

            size_t idx = monotonicLeft ? iStart[rl.cubeId] : 0;
            if (idx + 16 < nGrid && lambdav[idx + 16] < left)
                idx = static_cast<size_t>(std::lower_bound(begin(lambdav) + idx, end(lambdav), left) - begin(lambdav));
            else
                while (idx < nGrid && lambdav[idx] < left) ++idx;
            if (monotonicLeft) iStart[rl.cubeId] = idx;

            double invSigma = 1. / sigma;
            double norm = Lline * invSigma * invSqrt2Pi;
            for (size_t i = idx; i != nGrid && lambdav[i] <= right; ++i)
            {
                if (abs(lambdav[i] - rl.wavelength) <= tol)
                {
                    double x = (lambdav[i] - rl.wavelength) * invSigma;
                    pv[i] += norm * std::exp(-0.5 * x * x);
                }
            }
        }
    }

    // zero out any points outside the intrinsic wavelength range
    if (lambdav[0] < minWavelength || lambdav[nGrid - 1] > maxWavelength)
    {
        for (size_t i = 0; i != nGrid; ++i)
            if (lambdav[i] < minWavelength || lambdav[i] > maxWavelength) pv[i] = 0.;
    }

    return NR::cdf2(false, lambdav, pv, Pv);
}

////////////////////////////////////////////////////////////////////
