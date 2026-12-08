#include "./collect.hpp"

#include "../nrg/output.hpp"
#include "../nrg/spectrum.hpp"

#include <filesystem>
#include <stdexcept>

namespace nrgljubljana_interface {

  std::map<std::string, std::string> selected_spectra(options_t const &r, correlator_table_t const &t) {
    std::map<std::string, std::string> result;
    for (auto const &name : selected_correlators(r, t))
      for (auto const &entry : t.correlators.at(name))
        result[entry.nrg_name] = nrg::spectrum_file(entry.op1, entry.op2, entry.suffix, entry.type.at(0));
    return result;
  }

  twist_result_t read_twist(std::string const &dir, double z, std::map<std::string, std::string> const &spectra, bool fdm, bool energy_flow) {
    auto const path   = [&](std::string const &file) { return (std::filesystem::path(dir) / file).string(); };
    auto const exists = [&](std::string const &file) { return std::filesystem::exists(path(file)); };

    twist_result_t t;
    t.z     = z;
    t.param = nrg::read_text_file(path("param"));
    t.td    = nrg::parse_step_table(nrg::read_text_file(path("td")), path("td"));
    if (exists("custom")) t.custom = nrg::parse_step_table(nrg::read_text_file(path("custom")), path("custom"));
    if (fdm) {
      t.customfdm = nrg::parse_final_values(nrg::read_text_file(path("customfdm")), path("customfdm"));
      t.tdfdm     = nrg::parse_final_values(nrg::read_text_file(path("tdfdm")), path("tdfdm"));
    }
    for (auto const &[corr, name] : spectra) {
      auto const file = path(name);
      if (not std::filesystem::exists(file)) throw std::runtime_error(file + ": missing; NRG Ljubljana did not compute " + corr);
      t.spectra[corr] = nrg::load_spectrum(file, false);
    }
    if (energy_flow) t.energy_flow = nrg::parse_energy_flow(nrg::read_text_file(path("annotated.dat")), path("annotated.dat"));
    return t;
  }

} // namespace nrgljubljana_interface
