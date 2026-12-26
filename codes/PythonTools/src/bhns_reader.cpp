/*
 * Copyright 2022
 * This file is part of the KADATH library and published under
 * https://arxiv.org/abs/2103.09911
 *
 * Author:
 * Konrad Topolski <topolski@itp.uni-frankfurt.de>
 * Samuel D. Tootle <tootle@itp.uni-frankfurt.de>
 * L. Jens Papenfort <papenfort@th.physik.uni-frankfurt.de>
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */
#include "Configurator/pyconfigurator.hpp"
#include "EOS/EOS.hh"
#include "EOS/FUKA_EOS_Utilities.hh"
#include "FUKA_Solvers/BHNS_XCTS/utilities/BHNS_XCTS_exporter.hpp"
#include "bco_utilities.hpp"
#include "include/fuka_py.hpp"
#include "kadath_bhns.hpp"
#include "python_reader.hpp"

using namespace Kadath;
using namespace Kadath::FUKA_Config;
using namespace Kadath::FUKA_pyTools;
using namespace Kadath::Margherita;

// the space type
typedef Kadath::Space_bhns space_t;

// specialized quantities for a BHNS system
struct bhns_vars_t : public Kadath::vars_base_t<bhns_vars_t> {};

// define the actual quantities and their order in the file!
template <>
Kadath::var_vector Kadath::vars_base_t<bhns_vars_t>::vars = {
    {"conf", SCALAR},
    {"lapse", SCALAR},
    {"shift", VECTOR},
    {"logh", SCALAR},
    {"phi", SCALAR},
};

class bhns_reader_t : public Kadath::python_reader_t<space_t, bhns_vars_t> {
    std::string config_filename;
    kadath_config_boost<BIN_INFO> bconfig;
    using exporter_t = Kadath::FUKA_Solvers::CFMS_BHNS_Exporter;
    exporter_t exporter;

    template <typename eos_t>
    struct compute_defs {
        template <typename T>
        void operator()(kadath_config_boost<BIN_INFO> bconfig,
                        T* this_reader,
                        space_t const& space) {
            Kadath::Scalar const& conf =
                this_reader->template extractField<Kadath::Scalar>("conf");
            Kadath::Scalar const& lapse =
                this_reader->template extractField<Kadath::Scalar>("lapse");
            Kadath::Vector const& shift =
                this_reader->template extractField<Kadath::Vector>("shift");
            Kadath::Scalar const& logh =
                this_reader->template extractField<Kadath::Scalar>("logh");
            Kadath::Scalar const& phi =
                this_reader->template extractField<Kadath::Scalar>("phi");

            Base_tensor basis(shift.get_basis());
            Metric_flat fmet(space, basis);
            int ndom = space.get_nbr_domains();

            double xc1 = bco_utils::get_center(space, space.NS);
            double xc2 = bco_utils::get_center(space, space.BH);
            double xo = bco_utils::get_center(space, ndom - 1);

            // setup coordinate vector fields for System_of_eqs
            CoordFields<Space_bhns> cfields(space);
            vec_ary_t coord_vectors = default_binary_vector_ary(space);
            update_fields(cfields, coord_vectors, {}, xo, xc1, xc2);

            Vector CART(space, CON, basis);
            CART = cfields.cart();
            // end coordinate field setup

            std::vector<int> NS_int_Domains{
                FUKA_Syst_tools::vector_of_domains(space.NS,
                                                   space.ADAPTEDNS + 1)};
            std::vector<int> NS_ext_Domains{
                FUKA_Syst_tools::vector_of_domains(space.ADAPTEDNS + 1,
                                                   space.BH)};
            std::vector<int> BH_Domains{
                FUKA_Syst_tools::vector_of_domains(space.BH + 2, space.OUTER)};
            std::vector<int> vac_Domains{
                FUKA_Syst_tools::vector_of_domains(space.ADAPTEDNS + 1, ndom)};

            // Setup system of equations and definitions
            System_of_eqs syst(space, 0, ndom - 1);
            fmet.set_system(syst, "f");

            syst.add_cst("P", conf);
            syst.add_cst("N", lapse);
            syst.add_cst("bet", shift);
            syst.add_cst("H", logh);
            syst.add_cst("phi", phi);

            // Binary Quantities
            syst.add_cst("ome", bconfig(GOMEGA));
            syst.add_cst("xaxis", bconfig(COM));
            syst.add_cst("yaxis", bconfig(COMY));

            // Component quantities
            syst.add_cst("omesm", bconfig(OMEGA, BCO1));
            syst.add_cst("omesp", bconfig(OMEGA, BCO2));

            for (auto d = 0; d < ndom; ++d) {
                if (d != space.BH && d != space.BH + 1 && d < space.OUTER) {
                    syst.add_def(d, "drP = dr(P)");
                    syst.add_def(d, "ddrP = dr(drP)");
                }
            }
            // Setup constants and constant fields
            FUKA_Syst_tools::syst_init_binary(syst, coord_vectors, bconfig);
            FUKA_Syst_tools::syst_init_inspiral(syst, bconfig, CART);

            // Define QL equations in relevant domains
            FUKA_Syst_tools::syst_init_quasi_local_defs(syst,
                                                        NS_ext_Domains,
                                                        "mm",
                                                        "sm");
            FUKA_Syst_tools::syst_init_quasi_local_defs(syst,
                                                        BH_Domains,
                                                        "mp",
                                                        "sp");

            // Setup hydro operators and definitions
            FUKA_Syst_tools::syst_init_defs_hydro<eos_t>(syst);
            // Set hydro contraction definitions
            FUKA_Syst_tools::syst_init_contraction_defs_hydro(syst);
            // Set hydro constraint definitions in relevant domains
            FUKA_Syst_tools::syst_init_eqdefs_hydro(syst,
                                                    NS_int_Domains,
                                                    "s^i  = omesm * mm^i");
            // Set hydro QL definitions in relevant domains
            FUKA_Syst_tools::syst_init_quasi_local_defs_hydro(syst,
                                                              NS_int_Domains);

            // Set vacuum constraints definitions in relevant domains
            FUKA_Syst_tools::syst_init_eqdefs_vac(syst, vac_Domains);
            // Set vacuum constraction definitions
            FUKA_Syst_tools::syst_init_contraction_defs_vac(syst);

            // Fill vars dictionary
            FUKA_Syst_tools::syst_vars(this_reader->vars, syst);
            // spectral orders per domain (refined layouts differ per domain)
            FUKA_Syst_tools::syst_add_resolution_list(space, this_reader->vars);
            FUKA_Syst_tools::syst_vars_hydro(this_reader->vars, syst);
            FUKA_Syst_tools::syst_vars_BH(this_reader->vars,
                                          syst,
                                          space.ADAPTEDBH + 1,
                                          "BH_");
            FUKA_Syst_tools::syst_vars_NS(this_reader->vars,
                                          syst,
                                          space.ADAPTEDNS + 1,
                                          bconfig(MADM, BCO1),
                                          NS_int_Domains,
                                          "NS_");

            this_reader->vars["xc1"] = xc1;
            this_reader->vars["xc2"] = xc2;
            this_reader->vars["xo"] = xo;

            FUKA_Syst_tools::dict_add_vector_cmp(syst,
                                                 this_reader->vars,
                                                 "shift",
                                                 Tensor(shift));

            FUKA_Syst_tools::export_radii(space,
                                          this_reader->vars,
                                          space.ADAPTEDNS,
                                          space.BH,
                                          "NS_R");
            FUKA_Syst_tools::export_radii(space,
                                          this_reader->vars,
                                          space.ADAPTEDBH,
                                          space.OUTER,
                                          "BH_R");

            Scalar space_radius(space);
            space_radius.annule_hard();
            for (int d = 0; d < ndom; ++d) {
                space_radius.set_domain(d) = space.get_domain(d)->get_radius();
            }
            space_radius.std_base();
            this_reader->vars["rfield"] = space_radius;

            // this was used to do a colored plot of the domains
            // like kids coloring books - color the numbered areas.
            Scalar dom_colors(conf);
            dom_colors.annule_hard();
            int c = 1;
            for (int d = 0; d < ndom; ++d) {
                //set BH interiors to the same color
                if (d == space.NS || d == space.NS + 1 || d == space.BH ||
                    d == space.BH + 1) {
                    dom_colors.set_domain(d) = 0;
                }
                //set inner_adapted domains to the same color
                //else if( d < space.BH || d < space.OUTER){
                else if (d == space.ADAPTEDBH + 1 || d == space.ADAPTEDNS + 1) {
                    dom_colors.set_domain(d) = 1;
                }
                //set chi_first domains to the same color
                else if (d == space.OUTER || d == space.OUTER + 4) {
                    dom_colors.set_domain(d) = 2;
                }
                //rect domains
                else if (d == space.OUTER + 1 || d == space.OUTER + 3) {
                    dom_colors.set_domain(d) = 3;
                }
                //eta + shells + compactified domains
                else {
                    dom_colors.set_domain(d) = 3 + c;
                    c++;
                }
            }
            dom_colors.std_base();
            this_reader->vars["dom_color_chart"] = dom_colors;
        }
    };

   public:
    bhns_reader_t(std::string const filename)
        : Kadath::python_reader_t<space_t, bhns_vars_t>(filename),
          config_filename(filename.substr(0, filename.size() - 3) + "info"),
          bconfig(config_filename),
          exporter(config_filename) {
        // setup eos to before calling solver
        Kadath::FUKA_EOS::EOS_initialize::init(bconfig, BCO1);
        const std::string eos_type = bconfig.eos<std::string>(EOSTYPE, BCO1);

        Kadath::FUKA_EOS::EOS_Function_Dispatcher::dispatch<compute_defs>(
            bconfig,
            eos_type,
            bconfig,
            this,
            space);

        // end eos setup and solver
        bin_Configurator_reader_t pybconfig(config_filename);
        config = pybconfig.config;
    }

    boost::python::list getExporterFieldValues__cartesian(
        std::string const& fieldname,
        boost::python::list const& coord_list) {
        // list of values to return
        boost::python::list values;

        // From CPPReference
        auto str_tolower = [](std::string s) {
            std::transform(s.begin(),
                           s.end(),
                           s.begin(),
                           [](unsigned char c) {
                               return std::tolower(c);
                           }  // correct
            );
            return s;
        };
        auto key{str_tolower(fieldname)};
        size_t idx;
        if (auto search = exporter.output_var_map.find(key);
            search == exporter.output_var_map.end()) {
            std::string msg{"Invalid output fieldname pass: " + fieldname};
            throw std::invalid_argument(msg.c_str());
        } else {
            idx = exporter.output_var_map[key];
            cout << key << ": " << idx << endl;
        }

        // loop through all given coords
        for (int i = 0; i < boost::python::len(coord_list); ++i) {
            // extract coords
            boost::python::list coords =
                boost::python::extract<boost::python::list>(coord_list[i]);
            auto output_vars = exporter.export_pointwise(
                boost::python::extract<double>(coords[0]),
                boost::python::extract<double>(coords[1]),
                boost::python::extract<double>(coords[2]));
            values.append(output_vars[idx]);
        }
        return values;
    }

    boost::python::list getExporterKeys() {
        boost::python::list values;
        for (auto t : exporter.output_var_map) {
            values.append(t.first);
        }
        return values;
    }

    boost::python::dict getallExporterFieldValues__cartesian_pointwise(
        boost::python::list const& coord) {
        // list of values to return
        boost::python::dict values;

        if (boost::python::len(coord) > 3) {
            std::string msg{
                "getallExporterFieldValues_pointwise accepts a single "
                "coordinate "
                "only!"};
            throw std::invalid_argument(msg.c_str());
        }

        auto output_vars =
            exporter.export_pointwise(boost::python::extract<double>(coord[0]),
                                      boost::python::extract<double>(coord[1]),
                                      boost::python::extract<double>(coord[2]));

        // loop through all given coords
        for (auto& kvp : exporter.output_var_map) {
            auto k = kvp.first;
            auto idx = kvp.second;

            // Create dictionary
            values[k] = output_vars[idx];
        }
        return values;
    }

    boost::python::list getEOSValues(boost::python::list const& coord_list) {
        const std::string eos_type = bconfig.eos<std::string>(EOSTYPE, BCO1);
        return Kadath::FUKA_EOS::EOS_Function_Dispatcher::dispatch<
            PygetEOSValues>(bconfig, eos_type, coord_list, this);
    }
};

// dummy constructor function, defining readers through boost python
template <typename reader_t>
void constructPythonReader_here(std::string reader_name) {
    using namespace boost::python;

    auto reader = class_<reader_t>(reader_name.c_str(), init<std::string>());
    reader.def("getFieldValues", &reader_t::getFieldValues);
    reader.def("getEOSValues", &reader_t::getEOSValues);
    reader.def("getExporterFieldValues__cartesian",
               &reader_t::getExporterFieldValues__cartesian);
    reader.def("getExporterKeys", &reader_t::getExporterKeys);
    reader.def("getallExporterFieldValues__cartesian_pointwise",
               &reader_t::getallExporterFieldValues__cartesian_pointwise);
    reader.def_readonly("vars", &reader_t::vars);
    reader.def_readonly("config", &reader_t::config);
}

BOOST_PYTHON_MODULE(_bhns_reader) {
    // initialize python types
    Kadath::initPythonBinding<space_t>();
    constructPythonReader_here<bhns_reader_t>("bhns_reader");
}
