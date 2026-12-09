/**
 * @file binary_syst.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief System-of-equations building blocks shared by the binary solvers
 * (BBH, BNS, BHNS): coordinate fields, metric definitions and integrands,
 * spin frequencies, matter definitions, orbital shift, the constraint, Euler
 * and velocity-potential equations in matter and vacuum domains, the
 * apparent-horizon conditions and the excised domains.
 *
 * Equations: arXiv:2103.09911 (FUKA), equation numbers next to each; inside
 * the stars the constraint equations and their sources are multiplied by
 * delta = p / rho (Sec. II E).
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <cmath>
#include <iostream>
#include <string>
#include <vector>

#include "Configurator/config_binary.hpp"
#include "bco_utilities.hpp"
#include "coord_fields.hpp"
#include "kadath.hpp"

/** \addtogroup Solver_utils
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers::binary_syst {

/**
 * @brief Coordinate vector fields of a binary as constants: rotation fields,
 * Cartesian basis, surface normals of both companions and at infinity.
 * @tparam cfary_t array of the coordinate vector fields
 * @param syst system of equations
 * @param coord_vectors the fields (default_binary_vector_ary)
 */
template <class cfary_t>
void add_coordinate_fields(System_of_eqs& syst, cfary_t& coord_vectors) {
    syst.add_cst("mg", *coord_vectors[GLOBAL_ROT]);
    syst.add_cst("mm", *coord_vectors[BCO1_ROT]);
    syst.add_cst("mp", *coord_vectors[BCO2_ROT]);

    syst.add_cst("ex", *coord_vectors[EX]);
    syst.add_cst("ey", *coord_vectors[EY]);
    syst.add_cst("ez", *coord_vectors[EZ]);

    syst.add_cst("sm", *coord_vectors[S_BCO1]);
    syst.add_cst("sp", *coord_vectors[S_BCO2]);
    syst.add_cst("einf", *coord_vectors[S_INF]);
}

/**
 * @brief Spin frequency of one companion: a constant if FIXED_BCOMEGA is set
 * (OMEGA takes its value), otherwise a variable starting from OMEGA.
 * @tparam config_t binary Configurator type
 * @param syst system of equations
 * @param bconfig binary configuration; OMEGA of the companion may be set
 * @param bco companion node
 * @param name name of the frequency in the system
 */
template <class config_t>
void add_spin_frequency(System_of_eqs& syst,
                        config_t& bconfig,
                        FUKA_Config::NODES const bco,
                        char const* name) {
    if (!std::isnan(bconfig.set(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA, bco))) {
        syst.add_cst(name,
                     bconfig(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA, bco));
        bconfig.set(FUKA_Config::BCO_PARAMS::OMEGA, bco) =
            bconfig(FUKA_Config::BCO_PARAMS::FIXED_BCOMEGA, bco);
    } else {
        syst.add_var(name, bconfig(FUKA_Config::BCO_PARAMS::OMEGA, bco));
    }
}

/**
 * @brief Stellar rotation: zero for corotation, otherwise the velocity
 * potential phi plus a rigid spin omes1 / omes2 per companion
 * (add_spin_frequency).
 * @tparam config_t binary Configurator type
 * @param syst system of equations
 * @param bconfig binary configuration; OMEGA of both companions may be set
 * @param phi velocity potential, a variable unless corotating
 * @return true for corotation
 */
template <class config_t>
bool add_spin_parameters(System_of_eqs& syst, config_t& bconfig, Scalar& phi) {
    if (bconfig.control(FUKA_Config::CONTROLS::COROT_BIN)) {
        bconfig.set(FUKA_Config::BCO_PARAMS::OMEGA, FUKA_Config::NODES::BCO1) =
            0.;
        syst.add_cst("omes1",
                     bconfig(FUKA_Config::BCO_PARAMS::OMEGA,
                             FUKA_Config::NODES::BCO1));
        bconfig.set(FUKA_Config::BCO_PARAMS::OMEGA, FUKA_Config::NODES::BCO2) =
            0.;
        syst.add_cst("omes2",
                     bconfig(FUKA_Config::BCO_PARAMS::OMEGA,
                             FUKA_Config::NODES::BCO2));
        return true;
    }
    syst.add_var("phi", phi);
    add_spin_frequency(syst, bconfig, FUKA_Config::NODES::BCO1, "omes1");
    add_spin_frequency(syst, bconfig, FUKA_Config::NODES::BCO2, "omes2");
    return false;
}

/**
 * @brief Spin velocity field s^i = omes * m^i and eta_i in a star's domains.
 * @param syst system of equations
 * @param dmin, dmax first and last domain of the star
 * @param omes name of the star's spin frequency
 * @param m name of the star's rotation field
 */
inline void add_star_spin_defs(System_of_eqs& syst,
                               int const dmin,
                               int const dmax,
                               std::string const& omes,
                               std::string const& m) {
    std::string const s{"s^i  = " + omes + " * " + m + "^i"};
    for (int d = dmin; d <= dmax; ++d) {
        syst.add_def(d, s.c_str());                       // eq. (49)
        syst.add_def(d, "eta_i  = D_i phi + P^4 * s_i");  // eq. (48)
    }
}

/// Enthalpy, EOS quantities and delta = p / rho from the log enthalpy H.
inline void add_matter_defs(System_of_eqs& syst) {
    syst.add_def("h = exp(H)");
    syst.add_def("rho = rho(h)");
    syst.add_def("eps = eps(h)");
    syst.add_def("press = press(h)");
    syst.add_def("dHdlnrho = dHdlnrho(h)");
    syst.add_def("delta = h - eps - 1.");
}

/**
 * @brief Metric definitions: NP = N P, Ntilde = N / P^6 and the conformal
 * extrinsic curvature A^ij = (L beta)^ij / (2 Ntilde) (arXiv:2103.09911).
 * @param syst system of equations (P, N, bet and the flat metric f defined)
 */
inline void add_metric_defs(System_of_eqs& syst) {
    syst.add_def("NP = P*N");
    syst.add_def("Ntilde = N / P^6");
    // arXiv:2103.09911 eq. (11)
    syst.add_def(
        "A^ij = (D^i bet^j + D^j bet^i - 2. / 3.* D_k bet^k * f^ij) / 2. / "
        "Ntilde");
}

/**
 * @brief ADM and Komar mass integrands at infinity.
 * @param syst system of equations (4piG and einf defined)
 * @param ndom number of domains (the last one is compactified)
 */
inline void add_mass_integrands(System_of_eqs& syst, int const ndom) {
    // arXiv:2103.09911 eqs. (21), (23)
    syst.add_def(ndom - 1, "intMadm = - einf^i * D_i P / 4piG * 2");
    syst.add_def(ndom - 1, "intMk = einf^i * D_i N / 4piG");
}

/**
 * @brief ADM linear momentum integrands at infinity,
 * A_i^j e_j einf^i / (8 pi G).
 * @param syst system of equations (A^ij, 4piG and the coordinate fields
 * defined)
 * @param ndom number of domains (the last one is compactified)
 */
inline void add_momentum_integrands(System_of_eqs& syst, int const ndom) {
    // arXiv:2103.09911 eq. (26)
    syst.add_def(ndom - 1, "intPx = A_i^j * ex_j * einf^i / 2. / 4piG");
    syst.add_def(ndom - 1, "intPy = A_i^j * ey_j * einf^i / 2. / 4piG");
    syst.add_def(ndom - 1, "intPz = A_i^j * ez_j * einf^i / 2. / 4piG");
}

/**
 * @brief Orbital frequency and radial velocity of the eccentricity reduction:
 * 3.5PN estimates when ADOT or ECC_OMEGA is unset or USE_PN is on, otherwise
 * the configured ECC_OMEGA.
 *
 * @tparam config_t binary Configurator type
 * @param bconfig binary configuration; GOMEGA and ECC_OMEGA (and ADOT from
 * the PN estimate) are set
 * @param rank MPI rank (rank 0 reports the PN estimate)
 * @param M1, M2 companion masses for the PN estimate
 */
template <class config_t>
void set_ecc_red_orbit(config_t& bconfig,
                       int const rank,
                       double const M1,
                       double const M2) {
    if (std::isnan(bconfig.set(FUKA_Config::BIN_PARAMS::ADOT)) ||
        std::isnan(bconfig.set(FUKA_Config::BIN_PARAMS::ECC_OMEGA)) ||
        bconfig.control(FUKA_Config::CONTROLS::USE_PN)) {
        ::Kadath::bco_utils::KadathPNOrbitalParams(bconfig, M1, M2);
        if (rank == 0)
            std::cout << "### Using PN estimate for adot and omega! ###"
                      << std::endl;
        bconfig.set(FUKA_Config::BIN_PARAMS::ECC_OMEGA) =
            bconfig(FUKA_Config::BIN_PARAMS::GOMEGA);
    } else {
        bconfig.set(FUKA_Config::BIN_PARAMS::GOMEGA) =
            bconfig(FUKA_Config::BIN_PARAMS::ECC_OMEGA);
    }
}

/**
 * @brief Orbital shift B^i = beta^i + ome * Morb^i (+ adot * comr^i for the
 * eccentricity reduction). Morb rotates about the center of mass
 * (-xaxis, yaxis) (yaxis = 0 without with_yaxis); comr is the position
 * relative to it, so the radial expansion has the same center.
 *
 * @param syst system of equations (bet, ome, xaxis and, with_yaxis, yaxis
 * defined)
 * @param with_yaxis include the y shift of the center of mass
 * @param adot radial velocity (eccentricity reduction) or nullptr
 * @param cart position vector field, required with adot
 */
inline void add_orbital_shift(System_of_eqs& syst,
                              bool const with_yaxis,
                              double const* adot = nullptr,
                              Vector const* cart = nullptr) {
    // arXiv:2103.09911 eqs. (17), (60)
    syst.add_def(with_yaxis ? "Morb^i = mg^i + xaxis * ey^i + yaxis * ex^i"
                            : "Morb^i = mg^i + xaxis * ey^i");
    std::string bigB{"B^i = bet^i + ome * Morb^i"};
    if (adot != nullptr) {
        syst.add_cst("adot", *adot);
        syst.add_cst("r", *cart);
        syst.add_def(with_yaxis ? "comr^i = r^i + xaxis * ex^i - yaxis * ey^i"
                                : "comr^i = r^i + xaxis * ex^i");
        bigB += " + adot * comr^i";
    }
    syst.add_def(bigB.c_str());
}

/**
 * @brief Source-free constraint equations (eqP, eqNP, eqbet) in a domain.
 * @param syst system of equations (add_metric_defs done)
 * @param d the domain
 */
inline void add_vacuum_constraint_defs(System_of_eqs& syst, int const d) {
    // arXiv:2103.09911 eqs. (8), (9), (10)
    syst.add_def(d, "eqP = D^i D_i P + A_ij * A^ij / P^7 / 8");
    syst.add_def(d, "eqNP = D^i D_i NP - 7. / 8. * NP / P^8 * A_ij * A^ij");
    syst.add_def(d,
                 "eqbet^i = D_j D^j bet^i + D^i D_j bet^j / 3. - 2. * A^ij * "
                 "D_j Ntilde");
}

/**
 * @brief Vacuum domain of a binary with a star: source-free constraint
 * equations; no velocity potential (unless corotating) and, if requested,
 * no matter.
 * @param syst system of equations
 * @param d the domain
 * @param corot corotating binary (no velocity potential)
 * @param zero_enthalpy hold the log-enthalpy H at zero
 */
inline void add_vacuum_eqdefs(System_of_eqs& syst,
                              int const d,
                              bool const corot,
                              bool const zero_enthalpy) {
    if (!corot)
        syst.add_eq_full(d, "phi= 0");
    if (zero_enthalpy)
        syst.add_eq_full(d, "H  = 0");
    add_vacuum_constraint_defs(syst, d);
}

/**
 * @brief Matter domain: fluid velocity and first integral of the Euler
 * equation (corotating or irrotational + spin with velocity potential),
 * sources, constraint equations multiplied by delta, mass integrands.
 * @param syst system of equations (add_matter_defs done)
 * @param d the domain
 * @param corot corotating binary
 */
inline void add_matter_eqdefs(System_of_eqs& syst,
                              int const d,
                              bool const corot) {
    // arXiv:2103.09911 Sec. II E: corotation V^i = 0 in eq. (45), first
    // integrals from eqs. (44), (52); W, U^i, V^i eqs. (50), (51), (45);
    // eqphi eq. (47)
    if (corot) {
        syst.add_def(d, "U^i    = B^i / N");
        syst.add_def(d, "Usquare= P^4 * U_i * U^i");
        syst.add_def(d, "Wsquare= 1 / (1 - Usquare)");
        syst.add_def(d, "W      = sqrt(Wsquare)");
        syst.add_def(d, "firstint = log(h * N / W)");
    } else {
        syst.add_def(d, "Wsquare= eta^i * eta_i / h^2 / P^4 + 1.");
        syst.add_def(d, "W      = sqrt(Wsquare)");
        syst.add_def(d, "U^i    = eta^i / P^4 / h / W");
        syst.add_def(d, "Usquare= P^4 * U_i * U^i");
        syst.add_def(d, "V^i    = N * U^i - B^i");
        syst.add_def(d, "firstint = log(h * N / W + D_i phi * V^i)");
        syst.add_def(d,
                     "eqphi  = P^6 * W * V^i * D_i H + dHdlnrho * D_i "
                     "(P^6 * W * V^i)");
    }
    // sources eqs. (37)-(39) times delta = p / rho (Sec. II E)
    syst.add_def(d, "Etilde = press * h * Wsquare - press * delta");
    syst.add_def(d,
                 "Stilde = 3 * press * delta + (Etilde + press * "
                 "delta) * Usquare");
    syst.add_def(d, "ptilde^i = press * h * Wsquare * U^i");

    // eqs. (8), (9), (10) times delta
    syst.add_def(d,
                 "eqP = delta * D^i D_i P + A_ij * A^ij / P^7 / 8 * delta "
                 "+ 4piG / 2. * P^5 * Etilde");
    syst.add_def(d,
                 "eqNP = delta * D^i D_i NP - 7. / 8. * NP / P^8 * delta * "
                 "A_ij *A^ij "
                 "- 4piG / 2. * N * P^5 * (Etilde + 2. * Stilde)");
    syst.add_def(d,
                 "eqbet^i= delta * D_j D^j bet^i + delta * D^i D_j bet^j / 3. "
                 "- 2. * delta * A^ij * D_j Ntilde - 4. * 4piG * N * P^4 * "
                 "ptilde^i");

    syst.add_def(d, "intMb  = P^6 * rho * W");            // eq. (33)
    syst.add_def(d, "intM   = - D_i D^i P * 2. / 4piG");  // eq. (34)
}

/**
 * @brief Velocity-potential equation in a star's domains, matched across the
 * inner domain boundaries (by import where the angular orders differ).
 * @param syst system of equations
 * @param nucleus the star's nucleus
 * @param adapted the domain whose outer boundary is the stellar surface
 */
inline void add_velocity_potential_eqs(System_of_eqs& syst,
                                       int const nucleus,
                                       int const adapted) {
    // arXiv:2103.09911 eq. (47)
    for (int i = nucleus; i < adapted; ++i) {
        syst.add_eq_vel_pot(i, 2, "eqphi = 0", "phi=0");
        syst.add_eq_matching_interface(i, "phi", "dn(phi)");
    }
    syst.add_eq_vel_pot(adapted, 2, "eqphi = 0", "phi=0");
}

/**
 * @brief Apparent-horizon conditions of one excised hole: lapse condition,
 * vanishing expansion for the conformal factor, and the
 * horizon area fixed by the irreducible mass.
 *
 * @param add_bc adds a boundary condition on the hole's excision surface
 * @param add_int adds an integral condition on that surface
 * @param s name of the surface normal (sm, sp)
 * @param lapse_bc lapse condition
 * @param mirr_eq irreducible-mass integral condition
 */
template <class add_bc_f, class add_int_f>
void add_apparent_horizon(add_bc_f&& add_bc,
                          add_int_f&& add_int,
                          std::string const& s,
                          std::string const& lapse_bc,
                          std::string const& mirr_eq) {
    // arXiv:2103.09911 eqs. (54) or (61), (55), (29)
    add_bc(lapse_bc.c_str());
    std::string const expansion{s + "^j * D_j P + P / 4 * D^j " + s +
                                "_j + A_ij * " + s + "^i * " + s +
                                "^j / P^3 / 4 = 0"};
    add_bc(expansion.c_str());
    add_int(mirr_eq.c_str());
}

/**
 * @brief Excised domains (inside a horizon): the metric fields are held at
 * zero.
 * @param syst system of equations
 * @param domains the excised domains (refinement::excised_domains)
 */
inline void add_excision_equations(System_of_eqs& syst,
                                   std::vector<int> const& domains) {
    for (int const d : domains) {
        syst.add_eq_full(d, "N = 0");
        syst.add_eq_full(d, "P = 0");
        syst.add_eq_full(d, "bet^i = 0");
    }
}

/**
 * @brief Metric equations with continuity of their normal derivatives, and
 * asymptotic flatness at infinity.
 * @tparam space_t binary space type
 * @param syst system of equations
 * @param space the space
 * @param ndom number of domains
 */
template <class space_t>
void add_metric_equations(System_of_eqs& syst, space_t& space, int const ndom) {
    space.add_eq(syst, "eqNP= 0", "N", "dn(N)");
    space.add_eq(syst, "eqP= 0", "P", "dn(P)");
    space.add_eq(syst, "eqbet^i= 0", "bet^i", "dn(bet^i)");

    // arXiv:2103.09911 eqs. (14), (15), (19)
    syst.add_eq_bc(ndom - 1, OUTER_BC, "N=1");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "P=1");
    syst.add_eq_bc(ndom - 1, OUTER_BC, "bet^i=0");
}

}  // namespace Kadath::FUKA_Solvers::binary_syst

/** @}*/
