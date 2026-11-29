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

    The implementation builds on NEBULAR (Schirmer 2016) and McClymont, Smith & Tacchella (2025),
    with several bug fixes and numerical refinements:
    - Free-bound: Ercolano & Storey (2006) Case B (n >= 2) recombination coefficients for H I,
      He I, and He II using binary-searched continuous energy blocks, centered 3rd-order Lagrange
      interpolation in log10(T), linear interpolation in photon energy within each series block,
      and strict zeroing beyond the tabulated energy range (eliminating spurious ionizing jumps
      and block-end threshold spikes).
    - Free-free: van Hoof et al. (2014) thermally averaged Gaunt factors evaluated via centered
      uniform-grid 3rd-order Lagrange interpolation on the 81x146 log10(gamma^2) x log10(u) grid.
    - Two-photon (H I and He II): Nussbaumer & Schmutz (1984) energy-normalized spectral shape,
      centered bicubic Lagrange interpolation of the Hummer & Storey (1987) Case B effective 2s
      recombination coefficients, and exact Maxwell-averaged Pengelly & Seaton (1964) 2s_{1/2} ->
      2p_{1/2,3/2} collisional l-mixing over e-, H+, He+, and He2+ using NIST Lamb-shift and
      fine-structure splittings (fixing the NEBULAR 1.2 dE = 0.75 Ry and negative-q1 -> Debye
      fallback bugs as well as the (Z_coll/Z_nuc)^2 scaling for He II).
    - Two-photon (He I 2 1S -> 1 1S): Ilmas & Nugis (1982) effective recombination rate,
      energy-normalized Drake, Victor & Dalgarno (1969) spectral shape, and CHIANTI 11 (Bray et
      al. 2000) Case B electron-impact spin-exchange depopulation rates (replacing the invalid
      hydrogenic degenerate l-mixing approximation in NEBULAR 1.2).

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
        ion densities are passed because they set the recombining ion density and act as colliders
        for the collisional de-excitation of the hydrogenic 2s level (H I and He II). For H I and He II, the result equals the corresponding term in
        continuumLuminosity(). The He I (2 1S -> 1 1S) two-photon continuum, which is not included
        in continuumLuminosity(), uses the effective recombination coefficients of Ilmas & Nugis
        (1982), the spectral shape of Drake, Victor & Dalgarno (1969), and Case B electron-impact
        depopulation rates from CHIANTI 11 (Bray et al. 2000; Osterbrock & Ferland 2006). */
    static double twoPhotonLuminosity(double lambda_m, double T, double ne, Species species, double nHII, double nHeII,
                                      double nHeIII, double V_cm3);
};

//////////////////////////////////////////////////////////////////////

#endif
