/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef GASCONTINUUMEMISSION_HPP
#define GASCONTINUUMEMISSION_HPP

#include "Basics.hpp"

//////////////////////////////////////////////////////////////////////

/** The GasContinuumEmission class provides functions for computing the nebular continuum
    emission spectrum (free-bound, free-free, and two-photon) from ionized hydrogen and helium.

    The implementation follows McClymont, Smith & Tacchella (2025), which is based on
    NEBULAR (Schirmer 2016):
    - Free-bound: Ercolano & Storey (2006) recombination coefficients for HI, HeI, HeII
    - Free-free: van Hoof et al. (2014) thermally averaged Gaunt factors with 3rd-order
      Lagrange interpolation on an 81x146 grid in log(gamma^2) x log(u)
    - Two-photon: Nussbaumer & Schmutz (1984) spectral shape with Hummer & Storey (1987)
      effective recombination rates and Pengelly & Seaton (1964) collisional de-excitation

    All internal component functions and coefficient tables are file-local to the
    implementation translation unit. The public entry points return the full continuum, the
    recombination continuum only (free-bound plus two-photon), or the free-free emission for a
    single ion species of arbitrary charge (so that, e.g., metal ions can be included). */
class GasContinuumEmission final
{
public:
    /** Compute the full nebular continuum emissivity at wavelength lambda [m] for a cell with:
        T [K], ne [cm^-3], nHII [cm^-3], nHeII [cm^-3], nHeIII [cm^-3], V [cm^3].
        Returns luminosity per unit wavelength [W/m] at this wavelength.
        This is what SKIRT's emissionSpectrum() should return for each wavelength bin. */
    static double continuumLuminosity(double lambda_m, double T, double ne, double nHII, double nHeII, double nHeIII,
                                      double V_cm3);

    /** Compute the recombination part of the nebular continuum only, i.e. the free-bound and
        two-photon emission, excluding free-free emission. The arguments and units are the same as
        for continuumLuminosity(). The sum of this function and the free-free contributions of H+,
        He+ (charge 1) and He2+ (charge 2) as returned by freeFreeLuminosity() equals the value
        returned by continuumLuminosity(). Returns luminosity per unit wavelength [W/m]. */
    static double recombinationContinuumLuminosity(double lambda_m, double T, double ne, double nHII, double nHeII,
                                                   double nHeIII, double V_cm3);

    /** Compute the free-free (thermal bremsstrahlung) emission at wavelength lambda [m] from
        electrons with number density ne [cm^-3] scattering off a single ion species with charge
        Z (integer, >= 1) and number density nIon [cm^-3], in a volume V [cm^3] at temperature T
        [K]. The thermally averaged Gaunt factor of van Hoof et al. (2014) is evaluated for the
        given charge, so the function can be used for metal ions as well as for H and He ions.
        Returns luminosity per unit wavelength [W/m]. */
    static double freeFreeLuminosity(double lambda_m, double T, double ne, int Z, double nIon, double V_cm3);

    /** Recombining species: H I (recombination of H+), He I (He+) and He II (He2+). */
    enum class Species { HI, HeI, HeII };

    /** Compute the free-bound emission at wavelength lambda [m] for the given species, with nIon
        [cm^-3] the density of the recombining ion (H+, He+ or He2+). Arguments and return units
        as for continuumLuminosity(). */
    static double freeBoundLuminosity(double lambda_m, double T, double ne, Species species, double nIon, double V_cm3);

    /** Compute the two-photon emission at wavelength lambda [m] for the given species. All three
        ion densities are passed because they act as colliders for the collisional de-excitation
        of the 2s level. For H I and He II, the result equals the corresponding term in
        continuumLuminosity(). The He I (2 1S -> 1 1S) two-photon continuum, which is not included
        in continuumLuminosity(), follows NEBULAR (Schirmer 2016): effective recombination
        coefficients of Ilmas & Nugis (1982), the spectral shape of Drake, Victor & Dalgarno
        (1969), and collisional de-excitation following Pengelly & Seaton (1964). */
    static double twoPhotonLuminosity(double lambda_m, double T, double ne, Species species, double nHII, double nHeII,
                                      double nHeIII, double V_cm3);
};

//////////////////////////////////////////////////////////////////////

#endif
