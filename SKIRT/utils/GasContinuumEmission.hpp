/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef GASCONTINUUMEMISSION_HPP
#define GASCONTINUUMEMISSION_HPP

#include "Array.hpp"
#include <array>

////////////////////////////////////////////////////////////////////

/** The GasContinuumEmission class provides static functions for computing the nebular continuum
    emission spectrum (free-bound, free-free, and two-photon) from ionized hydrogen and helium.

    <b>Physical models, wavelength domains, and tabulated ranges</b>

    The implementation builds on NEBULAR (Schirmer 2016) and McClymont, Smith & Tacchella (2025),
    with corrected atomic physics and higher-order interpolation:

    - <b>Free-bound</b>: Case B (\f$n \ge 2\f$) continuous recombination coefficients of Ercolano &
      Storey (2006) for H I (\f$911.75\,\mathrm{\AA} \le \lambda \le 36.47\,\mu\mathrm{m}\f$),
      He I (\f$504.26\,\mathrm{\AA} \le \lambda \le 36.50\,\mu\mathrm{m}\f$), and He II
      (\f$227.86\,\mathrm{\AA} \le \lambda \le 36.46\,\mu\mathrm{m}\f$), returning zero outside
      each species' tabulated photon-energy interval. Note that the swapped He I / He II table
      labels present in earlier ports are corrected here. Scaled coefficients are evaluated via
      binary-searched continuous series blocks, centered 3rd-order Lagrange interpolation in
      \f$\log_{10} T\f$ over \f$T \in [10^2, 10^5]\,\mathrm{K}\f$ (clamped outside), and linear
      interpolation in photon energy between series limits.

    - <b>Free-free</b>: Thermal bremsstrahlung for arbitrary ionic charge \f$Z \ge 1\f$ using the
      non-relativistic thermally averaged Gaunt factors of van Hoof et al. (2014), evaluated by
      centered bicubic Lagrange interpolation on the uniform \f$81 \times 146\f$ grid covering
      \f$\log_{10}\gamma^2 \in [-6, 10]\f$ (with \f$\gamma^2 = Z^2\,\mathrm{Ry}/(k_\mathrm{B} T)\f$)
      and \f$\log_{10} u \in [-16, 13]\f$ (with \f$u = hc/(\lambda k_\mathrm{B} T)\f$; clamped
      outside).

    - <b>Two-photon (H I and He II)</b>: \f$2\,^2\mathrm{S}_{1/2} \to 1\,^2\mathrm{S}_{1/2}\f$
      emission at \f$\lambda > 1215.67\,\mathrm{\AA}\f$ (H I) and \f$\lambda >
      303.78\,\mathrm{\AA}\f$ (He II), combining the energy-normalized spectral profile of
      Nussbaumer & Schmutz (1984), centered bicubic Lagrange interpolation of the Hummer & Storey
      (1987) Case B effective \f$2\mathrm{s}\f$ recombination coefficients (\f$T \in [316,
      10^5]\,\mathrm{K}\f$, \f$n_\mathrm{e} \in [1, 10^{10}]\,\mathrm{cm^{-3}}\f$ for H I;
      \f$T \in [10^3, 10^5]\,\mathrm{K}\f$, \f$n_\mathrm{e} \in [1, 10^{13}]\,\mathrm{cm^{-3}}\f$
      for He II; clamped outside), and exact Maxwell-averaged Pengelly & Seaton (1964)
      \f$2\mathrm{s}_{1/2} \to 2\mathrm{p}_{1/2,3/2}\f$ collisional \f$l\f$-mixing summed over
      \f$\mathrm{e^-}\f$, \f$\mathrm{H^+}\f$, \f$\mathrm{He^+}\f$, and \f$\mathrm{He^{2+}}\f$ using
      NIST Lamb-shift and fine-structure splittings (\f$n_\mathrm{crit} \approx
      1.57\times 10^4\,\mathrm{cm^{-3}}\f$ for H I at \f$10^4\,\mathrm{K}\f$).

    - <b>Two-photon (He I)</b>: \f$2\,^1\mathrm{S}_0 \to 1\,^1\mathrm{S}_0\f$ emission at
      \f$\lambda > 601.40\,\mathrm{\AA}\f$ (NIST \f$2\,^1\mathrm{S}_0\f$ energy), combining the
      Ilmas & Nugis (1982) effective recombination rate, the energy-normalized spectral shape of
      Drake, Victor & Dalgarno (1969), and Case B electron-impact spin-exchange depopulation rates
      from CHIANTI 11 (Bray et al. 2000; \f$n_\mathrm{crit} \approx
      1.62\times 10^8\,\mathrm{cm^{-3}}\f$ at \f$10^4\,\mathrm{K}\f$).

    All internal component functions and coefficient tables are file-local to the implementation
    translation unit. Note that all public functions take wavelength \f$\lambda\f$ in SI units
    [m], temperature \f$T\f$ in [K], number densities in cgs units [\f$\mathrm{cm^{-3}}\f$], and
    volume \f$V\f$ in cgs units [\f$\mathrm{cm^3}\f$], and return specific luminosity
    \f$L_\lambda\f$ in SI units [W/m]. */
class GasContinuumEmission final
{
public:
    /** Maximum ionic charge supported by the multi-charge free-free routines (covering H to Zn). */
    static constexpr size_t maxCharge = 30;

    /** Compute the nebular continuum luminosity per unit wavelength [W/m] at wavelength
        \f$\lambda\f$ [m] for a cell with temperature \f$T\f$ [K], electron density
        \f$n_\mathrm{e}\f$ [\f$\mathrm{cm^{-3}}\f$], ion densities \f$n(\mathrm{H^+})\f$,
        \f$n(\mathrm{He^+})\f$, and \f$n(\mathrm{He^{2+}})\f$ [\f$\mathrm{cm^{-3}}\f$], and volume
        \f$V\f$ [\f$\mathrm{cm^3}\f$]. Includes free-bound (H I, He I, He II), free-free
        (\f$\mathrm{H^+}\f$, \f$\mathrm{He^+}\f$, \f$\mathrm{He^{2+}}\f$), and hydrogenic
        two-photon (H I, He II) emission. The He I (\f$2\,^1\mathrm{S}_0 \to 1\,^1\mathrm{S}_0\f$)
        two-photon continuum is omitted here for compatibility with DiffuseIonizedGasMix (which
        handles He singlet reemission in its ionizing-radiation transport) and can be obtained
        separately via twoPhotonLuminosity(). */
    static double continuumLuminosity(double lambda, double T, double ne, double nHII, double nHeII, double nHeIII,
                                      double V);

    /** Compute the recombination part of continuumLuminosity() only, i.e. free-bound (H I, He I,
        He II) plus hydrogenic two-photon (H I, He II) emission, excluding free-free emission (and
        excluding He I two-photon, which is available via twoPhotonLuminosity()). The arguments and
        units are the same as for continuumLuminosity(). The sum of this function and the free-free
        contributions of \f$\mathrm{H^+}\f$, \f$\mathrm{He^+}\f$ (charge 1) and
        \f$\mathrm{He^{2+}}\f$ (charge 2) returned by freeFreeLuminosity() equals
        continuumLuminosity(). Returns luminosity per unit wavelength [W/m]. */
    static double recombinationContinuumLuminosity(double lambda, double T, double ne, double nHII, double nHeII,
                                                   double nHeIII, double V);

    /** Compute the free-free (thermal bremsstrahlung) luminosity per unit wavelength [W/m] at
        wavelength \f$\lambda\f$ [m] from electrons with number density \f$n_\mathrm{e}\f$
        [\f$\mathrm{cm^{-3}}\f$] scattering off a single ion species with integer charge
        \f$Z \ge 1\f$ and number density \f$n_\mathrm{ion}\f$ [\f$\mathrm{cm^{-3}}\f$] in volume
        \f$V\f$ [\f$\mathrm{cm^3}\f$] at temperature \f$T\f$ [K]. Because the van Hoof et al.
        (2014) Gaunt factor is evaluated for arbitrary \f$Z\f$, this function applies to metal ions
        as well as to hydrogen and helium ions. */
    static double freeFreeLuminosity(double lambda, double T, double ne, int Z, double nIon, double V);

    /** Recombining species: H I (recombination of \f$\mathrm{H^+}\f$), He I (\f$\mathrm{He^+}\f$),
        and He II (\f$\mathrm{He^{2+}}\f$). */
    enum class Species { HI, HeI, HeII };

    /** Compute the Case B free-bound luminosity per unit wavelength [W/m] at wavelength
        \f$\lambda\f$ [m] for the given species, with \f$n_\mathrm{ion}\f$ [\f$\mathrm{cm^{-3}}\f$]
        the number density of the recombining ion (\f$\mathrm{H^+}\f$, \f$\mathrm{He^+}\f$, or
        \f$\mathrm{He^{2+}}\f$). Other arguments and units are as for continuumLuminosity(). */
    static double freeBoundLuminosity(double lambda, double T, double ne, Species species, double nIon, double V);

    /** Compute the two-photon luminosity per unit wavelength [W/m] at wavelength \f$\lambda\f$ [m]
        for the given species. All three ion densities [\f$\mathrm{cm^{-3}}\f$] are passed because
        they determine both the recombining ion density and the proton/helium-ion collider
        densities for \f$2\mathrm{s} \to 2\mathrm{p}\f$ \f$l\f$-mixing in H I and He II. For H I
        and He II, the result equals the corresponding term in continuumLuminosity(). For He I,
        this function evaluates the \f$2\,^1\mathrm{S}_0 \to 1\,^1\mathrm{S}_0\f$ continuum (not
        included in continuumLuminosity()). */
    static double twoPhotonLuminosity(double lambda, double T, double ne, Species species, double nHII, double nHeII,
                                      double nHeIII, double V);

    /** Evaluate the nebular continuum luminosity spectrum [W/m] on an array of wavelengths [m] for
        a single cell state, precomputing all wavelength-independent temperature interpolation
        weights, Gaunt-factor rows, and two-photon effective rates once outside the wavelength loop.
        With the default component flags, each element equals continuumLuminosity() at the
        corresponding wavelength. */
    static Array continuumLuminositySpectrum(const Array& lambdav, double T, double ne, double nHII, double nHeII,
                                             double nHeIII, double V, bool includeFreeBoundHI = true,
                                             bool includeFreeBoundHeI = true, bool includeFreeBoundHeII = true,
                                             bool includeTwoPhotonHI = true, bool includeTwoPhotonHeI = false,
                                             bool includeTwoPhotonHeII = true, bool includeFreeFree = true);

    /** Compute the summed free-free luminosity per unit wavelength [W/m] at wavelength \f$\lambda\f$
        [m] across ionic charges \f$1 \le Z \le Z_\mathrm{max}\f$ (with \f$Z_\mathrm{max} \le\f$
        maxCharge), where \em nByCharge[Z] holds the total number density [\f$\mathrm{cm^{-3}}\f$] of
        all ions of charge \f$Z\f$, sharing the wavelength-dependent Gaunt-factor stencil across all
        active charges. */
    static double freeFreeLuminosityMultiZ(double lambda, double T, double ne,
                                           const std::array<double, maxCharge + 1>& nByCharge, int maxActiveZ,
                                           double V);

    /** Compute the summed free-free luminosity spectrum [W/m] on an array of wavelengths [m] across
        ionic charges \f$1 \le Z \le Z_\mathrm{max}\f$, pre-contracting the temperature- and
        charge-dependent Gaunt-factor weights once per cell. */
    static Array freeFreeLuminositySpectrumMultiZ(const Array& lambdav, double T, double ne,
                                                  const std::array<double, maxCharge + 1>& nByCharge, int maxActiveZ,
                                                  double V);
};

////////////////////////////////////////////////////////////////////

#endif
