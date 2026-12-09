/**
 * @file Boosted_NS_XCTS.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Isolated NS boosted by the orbital rotation of a binary
 * (irrotational velocity potential plus spin), used as the initial guess of
 * binary initial data.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include "FUKA_Solvers/NS_XCTS/NS_XCTS.hpp"
#include "codes_utilities.hpp"

/**
 * \addtogroup NS_XCTS
 * \ingroup FUKA
 * @{*/
namespace Kadath::FUKA_Solvers {

/**
 * @brief BIN_BOOST stage: the uniformly rotating star in the frame
 * co-rotating with the binary (orbital frequency GOMEGA of the binary
 * config), with the velocity potential phi; MB, MADM and CHI fixed.
 * @tparam eos_t EOS type
 */
template <class eos_t>
struct Boosted_NS_XCTS : public NS_XCTS_UNIFORM_ROT<eos_t> {
    using binary_config_t =
        Kadath::FUKA_Config::kadath_config_boost<Kadath::FUKA_Config::BIN_INFO>;

    using typename NS_XCTS_UNIFORM_ROT<eos_t>::base_config_t;
    using typename NS_XCTS_UNIFORM_ROT<eos_t>::base_space_t;
    using NS_XCTS_UNIFORM_ROT<eos_t>::syst;
    using NS_XCTS_UNIFORM_ROT<eos_t>::bconfig;
    using NS_XCTS_UNIFORM_ROT<eos_t>::syst_init;
    using NS_XCTS_UNIFORM_ROT<eos_t>::seq;
    using NS_XCTS_UNIFORM_ROT<eos_t>::ndom;
    using NS_XCTS_UNIFORM_ROT<eos_t>::space;
    using NS_XCTS_UNIFORM_ROT<eos_t>::stagename;
    using NS_XCTS_UNIFORM_ROT<eos_t>::coord_vectors;
    using NS_XCTS_UNIFORM_ROT<eos_t>::cfields;
    using NS_XCTS_UNIFORM_ROT<eos_t>::rank;
    using NS_XCTS_UNIFORM_ROT<eos_t>::reload;

    /// Velocity potential.
    ptr_data_member(Kadath::Scalar, phi, unique);
    /// Rescaling of the log-enthalpy inside the star.
    internal_variable(double, H_scale);

   protected:
    void load_solution_from_file() override;
    void save_solution_to_file() const override;

   public:
    /// Members a revert needs (Solution_snapshot).
    static constexpr auto snapshot_members() {
        return std::tuple_cat(NS_XCTS_base::snapshot_members(),
                              std::make_tuple(&Boosted_NS_XCTS::phi));
    }

    /**
     * @param config_ config of the stationary solution to boost (owned by the
     * caller)
     * @param seq_ mass and spin sequence
     * @param res_ resolution sequence
     * @param outputdir_ output directory
     * @param binary_config_ binary config providing DIST and GOMEGA (owned by
     * the caller)
     * @param rank_ MPI rank
     * @throws std::runtime_error if the solution file cannot be opened
     */
    Boosted_NS_XCTS(base_config_t* config_,
                    ns_sequence const& seq_,
                    typename NS_XCTS_base::res_t const& res_,
                    std::string const& outputdir_,
                    binary_config_t* binary_config_,
                    int const rank_);

    void setup_syst() override;
    void reset_all_ptrs() override;

   private:
    /// Non-owning: the binary config (DIST, GOMEGA) of the caller.
    binary_config_t* binary_config;
};
}  // namespace Kadath::FUKA_Solvers

#include "Boosted_NS_XCTS_imp.cpp"
