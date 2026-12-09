/**
 * @file sequence_utilities.cpp
 * @author Samuel Tootle (sdtootle@gmail.com)
 * @brief Sequence parsing and printing: implementation.
 * @date 2026-12-08
 *
 * @copyright Copyright (c) 2026, GNU General Public Licensev3
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 */
/**
 * \addtogroup Sequences
 * \ingroup FUKA
 * @{*/

namespace Kadath {
namespace FUKA_Solvers {

template <class src_config_t, class dst_config_t, class... bco_t>
void update_eos_parameters(src_config_t& seqconfig,
                           dst_config_t& bconfig,
                           bco_t... bco) {
    for (auto idx : FUKA_Config::EOS_PARAMS_ARY)
        bconfig.set_eos(idx, bco...) = seqconfig.set_eos(idx, bco...);
}

template <class src_config_t, class dst_config_t, class... bco_t>
void update_diffrot_parameters(src_config_t& seqconfig,
                               dst_config_t& bconfig,
                               bco_t... bco) {
    for (int idx = 0; idx < FUKA_Config::DIFFROT_PARAMS::NUM_DIFFROT_PARAMS;
         ++idx)
        bconfig.set_diffrot(idx, bco...) = seqconfig.set_diffrot(idx, bco...);
}

inline bool extract_seq(Tree const& branch,
                        std::string seqkey,
                        double& storage) {
    auto [branch_name, key, val] = FUKA_Config_Utils::find_leaf(branch, seqkey);
    if (!key.empty()) {
        storage = std::stod(val);
        return true;
    }
    return false;
}

template <class... idx_t>
Parameter_sequence<idx_t...> parse_seq_tree(Tree const& tree,
                                            std::string const branch_name,
                                            std::string const parameter_str,
                                            idx_t... idx) {
    Tree branch = FUKA_Config_Utils::read_branch(tree, branch_name);
    double _val = std::nan("1"), _init = std::nan("1"), _final = std::nan("1");

    extract_seq(branch, parameter_str, _val);
    extract_seq(branch, parameter_str + "_init", _init);
    extract_seq(branch, parameter_str + "_final", _final);

    Parameter_sequence<idx_t...> seq(parameter_str, std::make_tuple(idx...));
    seq.set(_val, _init, _final);
    return seq;
}

template <class map_t>
unsigned int number_of_sequences(Tree const& tree,
                                 map_t const& map,
                                 std::string const branch_name) {
    unsigned int cnt{0};
    for (const auto& [key, index] : map) {
        // Ignore resolution since this is treated separately
        if (key == "res")
            continue;
        auto res = parse_seq_tree(tree, branch_name, key, index);
        if (res.is_set())
            cnt += 1;
    }
    return cnt;
}

inline unsigned int number_of_sequences_binary(Tree const& tree) {
    unsigned int cnt{0};
    std::string const branch_name{"binary"};
    cnt += number_of_sequences(tree, FUKA_Config::MBIN_PARAMS, branch_name);

    auto const& bco_param_map{FUKA_Config::MBCO_PARAMS};

    Tree branch = FUKA_Config_Utils::read_branch(tree, branch_name);

    auto const& node_map{FUKA_Config::MBCO};
    for (const auto& node : branch) {
        if (!node.second.empty()) {
            std::string const node_str = node.first;

            // remove suffix (e,g, bh1 -> bh, ns1 -> ns)
            auto const tstr = node_str.substr(0, 2);
            const auto& it = node_map.find(tstr);

            if (it != node_map.end())
                cnt += number_of_sequences(branch, bco_param_map, node_str);
        }
    }
    return cnt;
}

template <class map_t, class... idx_t>
decltype(auto) find_sequence(Tree const& tree,
                             map_t const& map,
                             std::string const branch_name,
                             idx_t... idx) {
    for (const auto& [key, index] : map) {
        // Ignore resolution since this is treated separately
        if (key == "res")
            continue;
        auto res = parse_seq_tree(tree, branch_name, key, index, idx...);
        if (res.is_set())
            return res;
    }
    return parse_seq_tree(tree, branch_name, "", (*map.begin()).second, idx...);
}

inline decltype(auto) find_sequence_binary(Tree const& tree) {
    std::string const branch_name{"binary"};

    auto const& bco_param_map{FUKA_Config::MBCO_PARAMS};

    Tree branch = FUKA_Config_Utils::read_branch(tree, branch_name);

    auto const& node_map{FUKA_Config::MBCO};

    std::array<FUKA_Config::NODES, 2> bcos{FUKA_Config::NODES::BCO1,
                                           FUKA_Config::NODES::BCO2};
    for (const auto& node : branch) {
        if (!node.second.empty()) {
            std::string const node_str = node.first;

            // remove suffix (e,g, bh1 -> bh, ns1 -> ns)
            auto const tstr = node_str.substr(0, 2);

            const auto& it = node_map.find(tstr);

            if (it != node_map.end()) {
                // save suffix {1, 2}
                int const tstr_suffix = std::atoi(&node_str.back());
                if (tstr_suffix > 2 || tstr_suffix < 1) {
                    throw Collective_error(node_str +
                                           " not recognized in the config");
                }
                int const idx = tstr_suffix - 1;
                auto res = find_sequence(branch,
                                         FUKA_Config::MBCO_PARAMS,
                                         node_str,
                                         bcos[idx]);
                return res;
            }
        }
    }
    return parse_seq_tree(tree,
                          branch_name,
                          "",
                          (*bco_param_map.begin()).second,
                          FUKA_Config::BCO1);
}

template <class TupType, size_t... I>
std::ostream& tuple_print(std::ostream& os,
                          const TupType& _tup,
                          std::index_sequence<I...>) {
    os << "(";
    (..., (os << (I == 0 ? "" : ", ") << std::get<I>(_tup)));
    os << ")";
    return os;
}

template <class... Ts>
std::ostream& operator<<(std::ostream& out,
                         const Parameter_sequence<Ts...>& Seq) {
    auto indices = Seq.get_indices();
    std::string s = Seq.str() + " sequence";
    std::string title = stdio_header(s);
    out << title << std::endl;
    if (Seq.is_set() || Seq.is_default_set()) {
        if (Seq.is_set()) {
            out << std::setw(20) << "initial" << ": " << Seq.init() << '\n'
                << std::setw(20) << "final" << ": " << Seq.final() << '\n'
                << std::setw(20) << "step" << ": " << Seq.step_size() << '\n';
            if (Seq.str() != "res")
                out << std::setw(20) << "# Sequences" << ": "
                    << Seq.iterations() << '\n';
        } else if (Seq.is_default_set()) {
            out << std::setw(20) << "Value" << ": " << Seq.default_val()
                << '\n';
        }
        out << std::setw(20) << "indices" << ": " << indices << '\n';
    } else {
        out << "Empty Sequence\n";
    }
    return out;
}

template <class... T>
std::ostream& operator<<(std::ostream& os, const std::tuple<T...>& _tup) {
    return tuple_print(os, _tup, std::make_index_sequence<sizeof...(T)>());
}

template <class config_t, class Res_t>
void verify_resolution_sequence(config_t& bconfig, Res_t& resolution) {
    auto const require_odd = [&] {
        require_odd_resolution(int(resolution.init()), "initial resolution");
        require_odd_resolution(int(resolution.final()), "final resolution");
    };
    if (resolution.is_set()) {
        require_odd();
        return;
    }

    // Determine lowest resolution
    auto init_res =
        (std::isnan(bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::INIT_RES)))
            ? 9
            : bconfig.seq_setting(FUKA_Config::SEQ_SETTINGS::INIT_RES);
    // Determine highest resolution
    auto final_res = (resolution.is_default_set()) ? resolution.default_val()
                                                   : init_res;
    if (final_res < init_res)
        std::swap(init_res, final_res);

    if (!bconfig.control(FUKA_Config::CONTROLS::SEQUENCES)) {
        resolution.set(final_res, final_res, final_res);
    } else {
        resolution.set(final_res, init_res, final_res);
    }
    require_odd();
}

template <class config_t, class seq_t>
void update_filename_from_mass_fixing(config_t& bconfig,
                                      seq_t& seq,
                                      std::stringstream& ss) {
    auto idx{seq->get_mass_fixing_idx()};
    auto [seq_key, tidx] =
        FUKA_Config_Utils::get_key_val_pair_from_val(FUKA_Config::MBCO_PARAMS,
                                                     std::get<0>(idx));

    switch (tidx) {
        case FUKA_Config::BCO_PARAMS::HC:
        case FUKA_Config::BCO_PARAMS::NC:
        case FUKA_Config::BCO_PARAMS::MADM:
        case FUKA_Config::BCO_PARAMS::MB:
            ss << seq_key << "." << bconfig(idx) << ".";
            break;
        default:
            std::string msg{
                "Sequence initialized, but not implemented for Mass index = " +
                std::to_string(int(tidx))};
            throw std::runtime_error(msg.c_str());
            break;
    }
}

template <class config_t, class seq_t>
void update_filename_from_spin_fixing(config_t& bconfig,
                                      seq_t& seq,
                                      std::stringstream& ss) {
    auto idx{seq->spin_idx()};
    auto [seq_key, tidx] =
        FUKA_Config_Utils::get_key_val_pair_from_val(FUKA_Config::MBCO_PARAMS,
                                                     idx);

    switch (idx) {
        case FUKA_Config::BCO_PARAMS::OMEGA:
        case FUKA_Config::BCO_PARAMS::JADM:
        case FUKA_Config::BCO_PARAMS::CHI:
            ss << seq_key << "." << bconfig(idx) << ".";
            break;
        default:
            std::string msg{
                "Sequence initialized, but not implemented for Mass index = " +
                std::to_string(int(idx))};
            throw std::runtime_error(msg.c_str());
            break;
            break;
    }
}

/** @}*/
}  // namespace FUKA_Solvers
}  // namespace Kadath
