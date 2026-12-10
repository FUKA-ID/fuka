/**
 * @file bco_sequence.hpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Parameter sequence of a compact object (BH or NS) together with the
 * values that fix its mass and spin, for isolated objects and for the
 * companions of a binary.
 * @date 2026-12-10
 *
 * Restored from v2.4.5 (include/Solvers/sequences/bco_sequence.hpp) as the
 * common sequence type of all compact objects. It is meant to replace
 * ns_sequence (ns_sequence.hpp), which handles neutron stars only; until the
 * solvers are ported, the isolated NS solvers still use ns_sequence.
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
#pragma once
#include <array>
#include <cmath>
#include <iomanip>
#include <ostream>
#include <string>
#include <tuple>
#include <utility>

#include "Configurator/config_enums.hpp"
#include "Configurator/config_utils_boost.hpp"
#include "FUKA_Solvers/utilities/solver/collective_error.hpp"
#include "codes_utilities.hpp"
#include "name_tools.hpp"
#include "parameter_sequence.hpp"
#include "sequence_utilities.hpp"

/**
 * \addtogroup Sequences
 * \ingroup FUKA
 * @{*/

namespace Kadath::FUKA_Solvers {

/**
 * @brief Configuration key of a compact-object parameter.
 *
 * @param param_idx Parameter index
 * @param BCOidx Object indices that may follow the parameter (unused: the key
 * does not depend on the object)
 * @return Key of param_idx in MBCO_PARAMS (e.g. "madm")
 */
template <class... Ts>
std::string get_param_str__idx(FUKA_Config::BCO_PARAMS param_idx,
                               Ts... BCOidx) {
    auto [param_key, paired_param_idx] =
        FUKA_Config_Utils::get_key_val_pair_from_val(FUKA_Config::MBCO_PARAMS,
                                                     param_idx);
    return param_key;
}

/// Calls func with the elements of _tup (see call_F_using_tuple).
template <typename U, typename F, class TupType, size_t... I>
U call_F_using_tuple__helper(F&& func,
                             const TupType& _tup,
                             std::index_sequence<I...>) {
    return func(std::get<I>(_tup)...);
}

/**
 * @brief Calls func with the elements of a tuple as its arguments.
 *
 * @tparam U Return type of func
 * @param func Callable taking the tuple's elements
 * @param _tup Arguments of func
 * @return func(std::get<0>(_tup), std::get<1>(_tup), ...)
 */
template <typename U, typename F, class... t>
U call_F_using_tuple(F&& func, const std::tuple<t...>& _tup) {
    return call_F_using_tuple__helper<U>(
        std::forward<F>(func),
        _tup,
        std::make_index_sequence<sizeof...(t)>());
}

template <class... Ts>
class bco_sequence;

template <class... Us>
std::ostream& operator<<(std::ostream&, const bco_sequence<Us...>&);

/**
 * @brief Parameter sequence of a compact object together with the parameters
 * and values fixing its mass and spin.
 *
 * The indices are those of the config entry: (BCO_PARAMS) for an isolated
 * object, (BCO_PARAMS, NODES) for a companion of a binary. A fixing value
 * that is not set is NaN.
 *
 * @tparam Ts Config index types of the parameter
 */
template <class... Ts>
class bco_sequence : public Parameter_sequence<Ts...> {
   protected:
    /// Config indices of the parameter fixing the mass.
    internal_variable_simple(std::tuple<Ts...>, mass_fixing_idx);
    /// Value of the mass fixing parameter (NaN if not set).
    internal_variable(double, mass_fixing_val);

    /// Config indices of the parameter fixing the spin.
    internal_variable_simple(std::tuple<Ts...>, spin_fixing_idx);
    /// Value of the spin fixing parameter (NaN if not set).
    internal_variable(double, spin_fixing_val);

   public:
    /// Empty sequence without fixing values.
    bco_sequence()
        : Parameter_sequence<Ts...>(),
          mass_fixing_val(std::nan("1")),
          spin_fixing_val(std::nan("1")) {}

    /**
     * @brief Sequence of a parameter, without fixing values.
     *
     * @param _str Key of the parameter
     * @param _t Config indices of the parameter
     */
    bco_sequence(std::string _str, std::tuple<Ts...> _t)
        : Parameter_sequence<Ts...>(_str, _t),
          mass_fixing_val(std::nan("1")),
          spin_fixing_val(std::nan("1")) {}

    /**
     * @brief Sequence of a parameter, without fixing values.
     *
     * @param _str Key of the parameter
     * @param _ts Config indices of the parameter
     */
    bco_sequence(std::string _str, Ts... _ts)
        : Parameter_sequence<Ts...>(_str, _ts...),
          mass_fixing_val(std::nan("1")),
          spin_fixing_val(std::nan("1")) {}

    /// Sequence seq, without fixing values.
    bco_sequence(Parameter_sequence<Ts...> const& seq)
        : Parameter_sequence<Ts...>(seq),
          mass_fixing_val(std::nan("1")),
          spin_fixing_val(std::nan("1")) {}

    /// Whether a mass fixing value is set.
    bool is_mass_set() const { return !std::isnan(mass_fixing_val); }

    /// Whether a spin fixing value is set.
    bool is_spin_set() const { return !std::isnan(spin_fixing_val); }

    /// Key of the mass fixing parameter (e.g. "madm").
    std::string mass_str() const {
        return call_F_using_tuple<std::string>(
            [](auto first, auto... args) {
                return get_param_str__idx(first, args...);
            },
            this->mass_fixing_idx);
    }

    /// Key of the spin fixing parameter (e.g. "chi").
    std::string spin_str() const {
        return call_F_using_tuple<std::string>(
            [](auto first, auto... args) {
                return get_param_str__idx(first, args...);
            },
            this->spin_fixing_idx);
    }

    template <class... Us>
    friend std::ostream& operator<<(std::ostream&, const bco_sequence<Us...>&);
};

/**
 * @brief Whether a parameter fixes the mass of a compact object: mch or mirr
 * of a BH, hc, nc, madm or mb of an NS.
 *
 * @param idx Parameter index
 * @param BCOidx Object indices that may follow the parameter (unused)
 */
template <class... idx_t>
inline bool param_idx_is_mass_fixing(FUKA_Config::BCO_PARAMS const& idx,
                                     idx_t... BCOidx) {
    bool is_mass_fixing{false};
    switch (idx) {
        // BH
        case FUKA_Config::BCO_PARAMS::MCH:
        case FUKA_Config::BCO_PARAMS::MIRR:
        // NS
        case FUKA_Config::BCO_PARAMS::HC:
        case FUKA_Config::BCO_PARAMS::NC:
        case FUKA_Config::BCO_PARAMS::MADM:
        case FUKA_Config::BCO_PARAMS::MB:
            is_mass_fixing = true;
            break;
        default:
            break;
    }
    return is_mass_fixing;
}

/**
 * @brief Whether a parameter fixes the spin of a compact object: omega, chi
 * or jadm.
 *
 * @param idx Parameter index
 * @param BCOidx Object indices that may follow the parameter (unused)
 */
template <class... idx_t>
inline bool param_idx_is_spin_fixing(FUKA_Config::BCO_PARAMS const& idx,
                                     idx_t... BCOidx) {
    bool is_spin_fixing{false};
    switch (idx) {
        case FUKA_Config::BCO_PARAMS::OMEGA:
        case FUKA_Config::BCO_PARAMS::CHI:
        case FUKA_Config::BCO_PARAMS::JADM:
            is_spin_fixing = true;
            break;
        default:
            break;
    }
    return is_spin_fixing;
}

/**
 * @brief Reads one parameter of a branch as a fixing value.
 *
 * @param branch Branch of the object (e.g. the "ns" or "bh1" branch)
 * @param parameter_str Key to read (e.g. "madm" or "mb_fixed")
 * @param idx Config indices of the parameter
 * @return Sequence whose mass (or spin) fixing value is the value read, if
 * the parameter fixes the mass (or spin) and the key is present
 */
template <class... idx_t>
bco_sequence<idx_t...> parse_fixed_tree(Tree const& branch,
                                        std::string const parameter_str,
                                        idx_t... idx) {
    double _fixed = std::nan("1");

    extract_seq(branch, parameter_str, _fixed);

    bco_sequence<idx_t...> seq(parameter_str, std::make_tuple(idx...));

    if (param_idx_is_mass_fixing(idx...)) {
        seq.set_mass_fixing_idx() = std::make_tuple(idx...);
        seq.set_mass_fixing_val() = _fixed;
    } else if (param_idx_is_spin_fixing(idx...)) {
        seq.set_spin_fixing_idx() = std::make_tuple(idx...);
        seq.set_spin_fixing_val() = _fixed;
    }

    return seq;
}

/**
 * @brief Mass and spin fixing values of a compact object.
 *
 * A `<key>_fixed <value>` entry (e.g. `mb_fixed`) fixes the mass or spin with
 * that parameter; otherwise default_mass_param and default_spin_param do.
 *
 * @param branch Branch of the object
 * @param map Keys and indices of the object's parameters (MBCO_PARAMS)
 * @param default_mass_param Key fixing the mass without a `_fixed` entry
 * (mch for a BH, madm for an NS)
 * @param default_spin_param Key fixing the spin without a `_fixed` entry
 * @param idx Object indices following the parameter index (e.g. BCO1)
 * @return Sequence holding both fixing values
 * @throws Collective_error if the mass or the spin is fixed twice, or no
 * value fixes it
 */
template <class map_t, class... idx_t>
decltype(auto) find_fixing_values(Tree const& branch,
                                  map_t const& map,
                                  std::string const default_mass_param,
                                  std::string const default_spin_param,
                                  idx_t... idx) {
    auto res = parse_fixed_tree(branch, "", (*map.begin()).second, idx...);

    for (const auto& [key, index] : map) {
        auto tmp_res = parse_fixed_tree(branch, key + "_fixed", index, idx...);
        if (tmp_res.is_mass_set()) {
            if (res.is_mass_set())
                throw Collective_error(
                    "Mass can only be fixed by one value. Check your config!");
            res.set_mass_fixing_idx() = tmp_res.get_mass_fixing_idx();
            res.set_mass_fixing_val() = tmp_res.get_mass_fixing_val();
        } else if (tmp_res.is_spin_set()) {
            if (res.is_spin_set())
                throw Collective_error(
                    "Spin can only be fixed by one value. Check your config!");
            res.set_spin_fixing_idx() = tmp_res.get_spin_fixing_idx();
            res.set_spin_fixing_val() = tmp_res.get_spin_fixing_val();
        }
    }
    if (!res.is_mass_set()) {
        auto tmp_res = parse_fixed_tree(branch,
                                        default_mass_param,
                                        (*map.find(default_mass_param)).second,
                                        idx...);
        if (!tmp_res.is_mass_set())
            throw Collective_error(
                "No mass fixing value found. Check your config!");
        res.set_mass_fixing_idx() = tmp_res.get_mass_fixing_idx();
        res.set_mass_fixing_val() = tmp_res.get_mass_fixing_val();
    }
    if (!res.is_spin_set()) {
        auto tmp_res = parse_fixed_tree(branch,
                                        default_spin_param,
                                        (*map.find(default_spin_param)).second,
                                        idx...);
        if (!tmp_res.is_spin_set())
            throw Collective_error(
                "No spin fixing value found. Check your config!");
        res.set_spin_fixing_idx() = tmp_res.get_spin_fixing_idx();
        res.set_spin_fixing_val() = tmp_res.get_spin_fixing_val();
    }

    return res;
}

/**
 * @brief Mass and spin fixing values of one companion of a binary
 * (find_fixing_values on its bh<n> or ns<n> branch; defaults mch or madm,
 * and chi).
 *
 * @param tree Config tree holding the "binary" branch
 * @param bco Companion (BCO1 or BCO2)
 * @return Sequence with the companion's fixing values, indexed by
 * (BCO_PARAMS, NODES); an empty sequence if the binary has no such companion
 */
inline decltype(auto) find_fixing_values_binary(Tree const& tree,
                                                FUKA_Config::NODES bco) {
    std::string const branch_name{"binary"};

    auto const& bco_param_map{FUKA_Config::MBCO_PARAMS};

    Tree branch = FUKA_Config_Utils::read_branch(tree, branch_name);

    auto const& node_map{FUKA_Config::MBCO};

    for (const auto& node : branch) {
        if (!node.second.empty()) {
            std::string const node_str = node.first;
            int const tstr_suffix = std::atoi(&node_str.back());

            if (tstr_suffix != bco + 1)
                continue;

            // remove suffix (e,g, bh1 -> bh, ns1 -> ns)
            auto const tstr = node_str.substr(0, 2);

            const auto& it = node_map.find(tstr);

            auto const default_mass_param = (tstr == "bh") ? "mch" : "madm";
            auto const default_spin_param = "chi";

            Tree const child_branch =
                FUKA_Config_Utils::read_branch(branch, node_str);

            if (it != node_map.end())
                return find_fixing_values(child_branch,
                                          FUKA_Config::MBCO_PARAMS,
                                          default_mass_param,
                                          default_spin_param,
                                          bco);
        }
    }
    return parse_fixed_tree(branch,
                            "",
                            (*bco_param_map.begin()).second,
                            FUKA_Config::BCO1);
}

/// Prints the fixing values and the sequence of params.
template <class... Ts>
std::ostream& operator<<(std::ostream& out, const bco_sequence<Ts...>& params) {
    auto indices = params.get_indices();
    std::string s = params.str() + " fixing parameters";
    std::string title = stdio_header(s);
    out << title << std::endl;
    if (params.is_mass_set()) {
        out << std::setw(20) << "mass parameter" << ": " << params.mass_str()
            << '\n'
            << std::setw(20) << "mass value" << ": "
            << params.get_mass_fixing_val() << '\n'
            << std::setw(20) << "mass indices" << ": "
            << params.get_mass_fixing_idx() << '\n';
    } else {
        out << "No Mass fixing parameters set\n";
    }

    if (params.is_spin_set()) {
        out << std::setw(20) << "spin parameter" << ": " << params.spin_str()
            << '\n'
            << std::setw(20) << "spin value" << ": "
            << params.get_spin_fixing_val() << '\n'
            << std::setw(20) << "spin indices" << ": "
            << params.get_spin_fixing_idx() << '\n';
    } else {
        out << "No Spin fixing parameters set\n";
    }
    out << std::endl;

    s = params.str() + " sequence";
    title = stdio_header(s);
    out << title << std::endl;
    if (params.is_set() || params.is_default_set()) {
        if (params.is_set()) {
            out << std::setw(20) << "initial" << ": " << params.init() << '\n'
                << std::setw(20) << "final" << ": " << params.final() << '\n'
                << std::setw(20) << "step" << ": " << params.step_size()
                << '\n';
            if (params.str() != "res")
                out << std::setw(20) << "# Sequences" << ": "
                    << params.iterations() << '\n';
        } else if (params.is_default_set()) {
            out << std::setw(20) << "Value" << ": " << params.default_val()
                << '\n';
        }
        out << std::setw(20) << "indices" << ": " << indices << '\n';
    } else {
        out << "Empty Sequence\n";
    }
    return out;
}

/** @}*/
}  // namespace Kadath::FUKA_Solvers
