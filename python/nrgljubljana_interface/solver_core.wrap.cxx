
// C.f. https://numpy.org/doc/1.21/reference/c-api/array.html#importing-the-api
#define PY_ARRAY_UNIQUE_SYMBOL _cpp2py_ARRAY_API
#ifndef CLAIR_C2PY_WRAP_GEN
#ifdef __clang__
// #pragma clang diagnostic ignored "-W#warnings"
#endif
#ifdef __GNUC__
#pragma GCC diagnostic ignored "-Wmissing-field-initializers"
#pragma GCC diagnostic ignored "-Wcast-function-type"
#pragma GCC diagnostic ignored "-Wcpp"
#endif

#define C2PY_VERSION_MAJOR 0
#define C2PY_VERSION_MINOR 1

#include <c2py/c2py.hpp>
#include <c2py/serialization/h5.hpp>

using c2py::operator""_a;

// ==================== enums =====================

// ==================== module classes =====================

// --------- class _c2py_cls_0 -----------
using _c2py_cls_0                                            = nrgljubljana_interface::constr_params_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_0>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_0> = "nrgljubljana_interface.solver_core.ConstrParamsT";

static int synth_constructor_0(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::constr_params_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_0> *)self)->_c = new _c2py_cls_0{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::constr_params_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_0> *)self)->_c);
  de("model", self_c.model, true);
  de("modeldir", self_c.modeldir, true);
  de("symtype", self_c.symtype, true);
  de("block_names", self_c.block_names, true);
  de("mesh_max", self_c.mesh_max, true);
  de("mesh_min", self_c.mesh_min, true);
  de("mesh_ratio", self_c.mesh_ratio, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_0> = synth_constructor_0;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_0> =
   c2py::replace_tags(R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
model : {par_0}, default="SIAM"

modeldir : {par_1}, default=""

symtype : {par_2}, default="QS"

block_names : {par_3}, default={}

mesh_max : {par_4}, default=10

mesh_min : {par_5}, default=1e-4

mesh_ratio : {par_6}, default=1.05

)DOC",
                      "par",
                      {c2py::python_typename<std::string>(), c2py::python_typename<std::string>(), c2py::python_typename<std::string>(),
                       c2py::python_typename<std::map<std::string, std::string>>(), c2py::python_typename<double>(), c2py::python_typename<double>(),
                       c2py::python_typename<double>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_0>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_0 = R"DOC(Impurity model: a name looked up in modeldir, the path of a model directory, or the path of a model file
(ending in .m))DOC";
constexpr auto _c2py_doc_member_1 = R"DOC(Directory of the named models; empty for $NRGIF_MODEL_DIR if set, else the installed models)DOC";
constexpr auto _c2py_doc_member_2 = R"DOC(Symmetry type (NRGLjubljana symmetry code: QS, QSZ, ISO, U1 (spin mixing), SPSU2 or SPU1 (pairing, without
and with a field)).)DOC";
constexpr auto _c2py_doc_member_3 = R"DOC(New names of blocks, from their default names (QS, ISO: imp; QSZ: up, dn; U1: ud; SPSU2, SPU1: nambu))DOC";
constexpr auto _c2py_doc_member_4 = R"DOC(Maximum frequency of the logarithmic mesh.)DOC";
constexpr auto _c2py_doc_member_5 = R"DOC(Minimum frequency of the logarithmic mesh. Choose it well below gamma T (mesh_min << T), or above
100 gamma T: in between, the final step of the broadening overweights the points nearest to ω = 0 (a solve
that broadens warns).)DOC";
constexpr auto _c2py_doc_member_6 = R"DOC(Common ratio of the geometric (logarithmic) frequency mesh.)DOC";
static PyObject *prop_get_dict_0(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_0> *)self)->_c);
  c2py::pydict dic;
  dic["model"]       = self_c.model;
  dic["modeldir"]    = self_c.modeldir;
  dic["symtype"]     = self_c.symtype;
  dic["block_names"] = self_c.block_names;
  dic["mesh_max"]    = self_c.mesh_max;
  dic["mesh_min"]    = self_c.mesh_min;
  dic["mesh_ratio"]  = self_c.mesh_ratio;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_0>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_0::model, _c2py_cls_0>("model", _c2py_doc_member_0),
   c2py::getsetdef_from_member<&_c2py_cls_0::modeldir, _c2py_cls_0>("modeldir", _c2py_doc_member_1),
   c2py::getsetdef_from_member<&_c2py_cls_0::symtype, _c2py_cls_0>("symtype", _c2py_doc_member_2),
   c2py::getsetdef_from_member<&_c2py_cls_0::block_names, _c2py_cls_0>("block_names", _c2py_doc_member_3),
   c2py::getsetdef_from_member<&_c2py_cls_0::mesh_max, _c2py_cls_0>("mesh_max", _c2py_doc_member_4),
   c2py::getsetdef_from_member<&_c2py_cls_0::mesh_min, _c2py_cls_0>("mesh_min", _c2py_doc_member_5),
   c2py::getsetdef_from_member<&_c2py_cls_0::mesh_ratio, _c2py_cls_0>("mesh_ratio", _c2py_doc_member_6),
   {"__dict__", (getter)prop_get_dict_0, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_0> =
   R"DOC(Construction parameters for the NRGLjubljana solver.)DOC" + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_0>;
// --------- class _c2py_cls_1 -----------
using _c2py_cls_1                                            = nrgljubljana_interface::solve_params_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_1>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_1> = "nrgljubljana_interface.solver_core.SolveParamsT";

static int synth_constructor_1(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::solve_params_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_1> *)self)->_c = new _c2py_cls_1{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::solve_params_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_1> *)self)->_c);
  de("Lambda", self_c.Lambda, true);
  de("Nz", self_c.Nz, true);
  de("Tmin", self_c.Tmin, true);
  de("keep", self_c.keep, true);
  de("keepenergy", self_c.keepenergy, true);
  de("keepmin", self_c.keepmin, true);
  de("T", self_c.T, true);
  de("alpha", self_c.alpha, true);
  de("gamma", self_c.gamma, true);
  de("method", self_c.method, true);
  de("bandrescale", self_c.bandrescale, true);
  de("Gamma_floor", self_c.Gamma_floor, true);
  de("symmetry_tolerance", self_c.symmetry_tolerance, true);
  de("spectral_hermiticity_tolerance", self_c.spectral_hermiticity_tolerance, true);
  de("model_parameters", self_c.model_parameters, false);
  de("h_loc", self_c.h_loc, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_1> = synth_constructor_1;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_1> = c2py::replace_tags(
   R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
model_parameters : {par_0}

Lambda : {par_1}, default=2.0

Nz : {par_2}, default=1

Tmin : {par_3}, default=1e-4

keep : {par_4}, default=100

keepenergy : {par_5}, default=-1.0

keepmin : {par_6}, default=0

T : {par_7}, default=0.001

alpha : {par_8}, default=0.3

gamma : {par_9}, default=0.2

method : {par_10}, default=""

bandrescale : {par_11}, default=-1.0

Gamma_floor : {par_12}, default=1e-8

symmetry_tolerance : {par_13}, default=1e-10

spectral_hermiticity_tolerance : {par_14}, default=1e-4

h_loc : {par_15}, default={}

)DOC",
   "par",
   {c2py::python_typename<std::map<std::string, double>>(), c2py::python_typename<double>(), c2py::python_typename<int>(),
    c2py::python_typename<double>(), c2py::python_typename<size_t>(), c2py::python_typename<double>(), c2py::python_typename<size_t>(),
    c2py::python_typename<double>(), c2py::python_typename<double>(), c2py::python_typename<double>(), c2py::python_typename<std::string>(),
    c2py::python_typename<double>(), c2py::python_typename<double>(), c2py::python_typename<double>(), c2py::python_typename<double>(),
    c2py::python_typename<std::map<
       std::string,
       nda::basic_array<std::complex<double>, 2, nda::C_layout, 'M', nda::heap_basic<nda::mem::mallocator<nda::mem::AddressSpace::Host>>>>>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_1>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_7 = R"DOC(Logarithmic discretization parameter.)DOC";
constexpr auto _c2py_doc_member_8 = R"DOC(Number of discretization meshes (interleaved twist parameters z).)DOC";
constexpr auto _c2py_doc_member_9 = R"DOC(Lowest energy scale on the Wilson chain.)DOC";
constexpr auto _c2py_doc_member_10 = R"DOC(Maximum number of states to keep at each NRG step. The number needed grows with the ratio of bandrescale to
the half-width of the support of Γ.)DOC";
constexpr auto _c2py_doc_member_11 = R"DOC(Cut-off energy for truncation.)DOC";
constexpr auto _c2py_doc_member_12 = R"DOC(Minimum number of states to keep at each NRG step.)DOC";
constexpr auto _c2py_doc_member_13 = R"DOC(Temperature, :math:`k_B T / D`.)DOC";
constexpr auto _c2py_doc_member_14 = R"DOC(Width of the logarithmic gaussian used for broadening.)DOC";
constexpr auto _c2py_doc_member_15 =
   R"DOC(Width of the final convolution step of the broadening (with the derivative of the Fermi function), in units of T.)DOC";
constexpr auto _c2py_doc_member_16 = R"DOC(Deprecated: FDM is the only method. Accepted values are "" (not set) and "fdm".)DOC";
constexpr auto _c2py_doc_member_17 =
   R"DOC(Half-width of the NRG energy window [−bandrescale, bandrescale]; set to mesh_max if negative. The window must
contain the support of the hybridisation function Γ. A window much wider than the support of Γ needs a larger
keep (or keepenergy) for the same accuracy, since the Wilson chain then does not decay at the assumed rate.)DOC";
constexpr auto _c2py_doc_member_18 =
   R"DOC(Floor of the hybridisation spectrum Γ = (Δ† − Δ)/2i: eigenvalues below it are raised to it (in-process route;
the script route raises each element of −Im Δ below it).)DOC";
constexpr auto _c2py_doc_member_19 =
   R"DOC(How far h_loc may depart from Hermiticity, and h_loc and Γ = (Δ† − Δ)/2i from the symmetry the symmetry type
implies (SPSU2: spin symmetry in the Nambu block), relative to the largest element of the block; beyond it the
solve is refused, naming the element. Below it the chain is made of the symmetric part of Γ, and the
Hamiltonian of the symmetric part of h_loc; the result records both deviations (Gamma_symmetry_deviation,
h_loc_symmetry_deviation).)DOC";
constexpr auto _c2py_doc_member_20 =
   R"DOC(How far the spectral matrices of G and I may depart from Hermiticity, ρ_ij(ω) = conj ρ_ji(ω), relative to their
largest element, before the solve warns. The departure is an artifact of FDM in NRG Ljubljana, not of the model:
a truncated solve gives each term of an off-diagonal element of the reduced density matrix, between two kept
states, the energy of one of them, so in a block with off-diagonal elements the spectral matrix is Hermitian only
summed over ω (complex runs: imaginary weights on the diagonal; real runs: ρ_ij ≠ ρ_ji). With every state kept
it vanishes. The solve option symmetrize_spectra takes the Hermitian part.)DOC";
constexpr auto _c2py_doc_member_21 = R"DOC(Model parameters (name to value map, e.g. U1, eps1).)DOC";
constexpr auto _c2py_doc_member_22 =
   R"DOC(A local one-body term added to the model's Hamiltonian: block name to a Hermitian matrix of the block's size
(levels, hopping between orbitals); a block not given is zero. The DMFT loop sets it to the on-site energy minus μ.)DOC";
static PyObject *prop_get_dict_1(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_1> *)self)->_c);
  c2py::pydict dic;
  dic["Lambda"]                         = self_c.Lambda;
  dic["Nz"]                             = self_c.Nz;
  dic["Tmin"]                           = self_c.Tmin;
  dic["keep"]                           = self_c.keep;
  dic["keepenergy"]                     = self_c.keepenergy;
  dic["keepmin"]                        = self_c.keepmin;
  dic["T"]                              = self_c.T;
  dic["alpha"]                          = self_c.alpha;
  dic["gamma"]                          = self_c.gamma;
  dic["method"]                         = self_c.method;
  dic["bandrescale"]                    = self_c.bandrescale;
  dic["Gamma_floor"]                    = self_c.Gamma_floor;
  dic["symmetry_tolerance"]             = self_c.symmetry_tolerance;
  dic["spectral_hermiticity_tolerance"] = self_c.spectral_hermiticity_tolerance;
  dic["model_parameters"]               = self_c.model_parameters;
  dic["h_loc"]                          = self_c.h_loc;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_1>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_1::Lambda, _c2py_cls_1>("Lambda", _c2py_doc_member_7),
   c2py::getsetdef_from_member<&_c2py_cls_1::Nz, _c2py_cls_1>("Nz", _c2py_doc_member_8),
   c2py::getsetdef_from_member<&_c2py_cls_1::Tmin, _c2py_cls_1>("Tmin", _c2py_doc_member_9),
   c2py::getsetdef_from_member<&_c2py_cls_1::keep, _c2py_cls_1>("keep", _c2py_doc_member_10),
   c2py::getsetdef_from_member<&_c2py_cls_1::keepenergy, _c2py_cls_1>("keepenergy", _c2py_doc_member_11),
   c2py::getsetdef_from_member<&_c2py_cls_1::keepmin, _c2py_cls_1>("keepmin", _c2py_doc_member_12),
   c2py::getsetdef_from_member<&_c2py_cls_1::T, _c2py_cls_1>("T", _c2py_doc_member_13),
   c2py::getsetdef_from_member<&_c2py_cls_1::alpha, _c2py_cls_1>("alpha", _c2py_doc_member_14),
   c2py::getsetdef_from_member<&_c2py_cls_1::gamma, _c2py_cls_1>("gamma", _c2py_doc_member_15),
   c2py::getsetdef_from_member<&_c2py_cls_1::method, _c2py_cls_1>("method", _c2py_doc_member_16),
   c2py::getsetdef_from_member<&_c2py_cls_1::bandrescale, _c2py_cls_1>("bandrescale", _c2py_doc_member_17),
   c2py::getsetdef_from_member<&_c2py_cls_1::Gamma_floor, _c2py_cls_1>("Gamma_floor", _c2py_doc_member_18),
   c2py::getsetdef_from_member<&_c2py_cls_1::symmetry_tolerance, _c2py_cls_1>("symmetry_tolerance", _c2py_doc_member_19),
   c2py::getsetdef_from_member<&_c2py_cls_1::spectral_hermiticity_tolerance, _c2py_cls_1>("spectral_hermiticity_tolerance", _c2py_doc_member_20),
   c2py::getsetdef_from_member<&_c2py_cls_1::model_parameters, _c2py_cls_1>("model_parameters", _c2py_doc_member_21),
   c2py::getsetdef_from_member<&_c2py_cls_1::h_loc, _c2py_cls_1>("h_loc", _c2py_doc_member_22),
   {"__dict__", (getter)prop_get_dict_1, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_1> =
   R"DOC(Parameters for the solve() method.)DOC" + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_1>;
// --------- class _c2py_cls_2 -----------
using _c2py_cls_2                                            = nrgljubljana_interface::nrg_params_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_2>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_2> = "nrgljubljana_interface.solver_core.NrgParamsT";

static int synth_constructor_2(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::nrg_params_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_2> *)self)->_c = new _c2py_cls_2{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError, ("Error in constructing nrgljubljana_interface::nrg_params_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_2> *)self)->_c);
  de("dmnrg", self_c.dmnrg, true);
  de("cfs", self_c.cfs, true);
  de("fdm", self_c.fdm, true);
  de("fdmexpv", self_c.fdmexpv, true);
  de("dmnrgmats", self_c.dmnrgmats, true);
  de("fdmmats", self_c.fdmmats, true);
  de("mats", self_c.mats, true);
  de("specgt", self_c.specgt, true);
  de("speci1t", self_c.speci1t, true);
  de("speci2t", self_c.speci2t, true);
  de("v3mm", self_c.v3mm, true);
  de("mMAX", self_c.mMAX, true);
  de("Nmax", self_c.Nmax, true);
  de("xmax", self_c.xmax, true);
  de("discretization", self_c.discretization, true);
  de("density_interpolation", self_c.density_interpolation, true);
  de("z", self_c.z, true);
  de("tri", self_c.tri, true);
  de("preccpp", self_c.preccpp, true);
  de("diag", self_c.diag, true);
  de("diagratio", self_c.diagratio, true);
  de("dsyevrlimit", self_c.dsyevrlimit, true);
  de("zheevrlimit", self_c.zheevrlimit, true);
  de("restart", self_c.restart, true);
  de("restartfactor", self_c.restartfactor, true);
  de("safeguard", self_c.safeguard, true);
  de("safeguardmax", self_c.safeguardmax, true);
  de("fixeps", self_c.fixeps, true);
  de("betabar", self_c.betabar, true);
  de("gtp", self_c.gtp, true);
  de("chitp", self_c.chitp, true);
  de("finite", self_c.finite, true);
  de("cfsgt", self_c.cfsgt, true);
  de("cfsls", self_c.cfsls, true);
  de("fdmgt", self_c.fdmgt, true);
  de("fdmls", self_c.fdmls, true);
  de("fdmexpvn", self_c.fdmexpvn, true);
  de("finitemats", self_c.finitemats, true);
  de("dm", self_c.dm, true);
  de("broaden_min_ratio", self_c.broaden_min_ratio, true);
  de("omega0", self_c.omega0, true);
  de("omega0_ratio", self_c.omega0_ratio, true);
  de("diagth", self_c.diagth, true);
  de("substeps", self_c.substeps, true);
  de("strategy", self_c.strategy, true);
  de("Ninit", self_c.Ninit, true);
  de("reim", self_c.reim, true);
  de("dumpannotated", self_c.dumpannotated, true);
  de("dumpabs", self_c.dumpabs, true);
  de("dumpscaled", self_c.dumpscaled, true);
  de("dumpprecision", self_c.dumpprecision, true);
  de("dumpgroups", self_c.dumpgroups, true);
  de("grouptol", self_c.grouptol, true);
  de("dumpdiagonal", self_c.dumpdiagonal, true);
  de("savebins", self_c.savebins, true);
  de("broaden", self_c.broaden, true);
  de("emin", self_c.emin, true);
  de("emax", self_c.emax, true);
  de("bins", self_c.bins, true);
  de("accumulation", self_c.accumulation, true);
  de("linstep", self_c.linstep, true);
  de("discard_trim", self_c.discard_trim, true);
  de("discard_immediately", self_c.discard_immediately, true);
  de("goodE", self_c.goodE, true);
  de("NN1", self_c.NN1, true);
  de("NN2even", self_c.NN2even, true);
  de("NN2avg", self_c.NN2avg, true);
  de("NNtanh", self_c.NNtanh, true);
  de("width_td", self_c.width_td, true);
  de("width_custom", self_c.width_custom, true);
  de("prec_td", self_c.prec_td, true);
  de("prec_custom", self_c.prec_custom, true);
  de("prec_xy", self_c.prec_xy, true);
  de("resume", self_c.resume, true);
  de("log", self_c.log, true);
  de("logall", self_c.logall, true);
  de("done", self_c.done, true);
  de("calc0", self_c.calc0, true);
  de("lastall", self_c.lastall, true);
  de("lastalloverride", self_c.lastalloverride, true);
  de("dumpsubspaces", self_c.dumpsubspaces, true);
  de("dump_f", self_c.dump_f, true);
  de("dumpenergies", self_c.dumpenergies, true);
  de("logenumber", self_c.logenumber, true);
  de("stopafter", self_c.stopafter, true);
  de("forcestop", self_c.forcestop, true);
  de("removefiles", self_c.removefiles, true);
  de("noimag", self_c.noimag, true);
  de("checksumrules", self_c.checksumrules, true);
  de("checkdiag", self_c.checkdiag, true);
  de("checkrho", self_c.checkrho, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_2> = synth_constructor_2;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_2> =
   c2py::replace_tags(R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
dmnrg : {par_0}, default=false

cfs : {par_1}, default=false

fdm : {par_2}, default=true

fdmexpv : {par_3}, default=true

dmnrgmats : {par_4}, default=false

fdmmats : {par_5}, default=false

mats : {par_6}, default=100

specgt : {par_7}, default=""

speci1t : {par_8}, default=""

speci2t : {par_9}, default=""

v3mm : {par_10}, default=false

mMAX : {par_11}, default=-1

Nmax : {par_12}, default=-1

xmax : {par_13}, default=-1.0

discretization : {par_14}, default="Z"

density_interpolation : {par_15}, default="steffen"

z : {par_16}, default=1.0

tri : {par_17}, default="old"

preccpp : {par_18}, default=2000

diag : {par_19}, default="default"

diagratio : {par_20}, default=1.0

dsyevrlimit : {par_21}, default=100

zheevrlimit : {par_22}, default=100

restart : {par_23}, default=true

restartfactor : {par_24}, default=2.0

safeguard : {par_25}, default=1e-5

safeguardmax : {par_26}, default=200

fixeps : {par_27}, default=1e-15

betabar : {par_28}, default=1.0

gtp : {par_29}, default=0.7

chitp : {par_30}, default=1.0

finite : {par_31}, default=false

cfsgt : {par_32}, default=false

cfsls : {par_33}, default=false

fdmgt : {par_34}, default=false

fdmls : {par_35}, default=false

fdmexpvn : {par_36}, default=0

finitemats : {par_37}, default=false

dm : {par_38}, default=false

broaden_min_ratio : {par_39}, default=3.0

omega0 : {par_40}, default=-1.0

omega0_ratio : {par_41}, default=1.0

diagth : {par_42}, default=1

substeps : {par_43}, default=false

strategy : {par_44}, default="kept"

Ninit : {par_45}, default=0

reim : {par_46}, default=false

dumpannotated : {par_47}, default=0

dumpabs : {par_48}, default=false

dumpscaled : {par_49}, default=true

dumpprecision : {par_50}, default=8

dumpgroups : {par_51}, default=true

grouptol : {par_52}, default=1e-6

dumpdiagonal : {par_53}, default=0

savebins : {par_54}, default=true

broaden : {par_55}, default=false

emin : {par_56}, default=-1.0

emax : {par_57}, default=-1.0

bins : {par_58}, default=1000

accumulation : {par_59}, default=0.0

linstep : {par_60}, default=0

discard_trim : {par_61}, default=1e-16

discard_immediately : {par_62}, default=1e-16

goodE : {par_63}, default=2.0

NN1 : {par_64}, default=false

NN2even : {par_65}, default=true

NN2avg : {par_66}, default=false

NNtanh : {par_67}, default=0.0

width_td : {par_68}, default=16

width_custom : {par_69}, default=16

prec_td : {par_70}, default=10

prec_custom : {par_71}, default=10

prec_xy : {par_72}, default=10

resume : {par_73}, default=false

log : {par_74}, default=""

logall : {par_75}, default=false

done : {par_76}, default=true

calc0 : {par_77}, default=true

lastall : {par_78}, default=false

lastalloverride : {par_79}, default=false

dumpsubspaces : {par_80}, default=false

dump_f : {par_81}, default=false

dumpenergies : {par_82}, default=false

logenumber : {par_83}, default=10

stopafter : {par_84}, default=""

forcestop : {par_85}, default=-1

removefiles : {par_86}, default=true

noimag : {par_87}, default=true

checksumrules : {par_88}, default=false

checkdiag : {par_89}, default=false

checkrho : {par_90}, default=false

)DOC",
                      "par", {c2py::python_typename<bool>(),        c2py::python_typename<bool>(),        c2py::python_typename<bool>(),
                              c2py::python_typename<bool>(),        c2py::python_typename<bool>(),        c2py::python_typename<bool>(),
                              c2py::python_typename<size_t>(),      c2py::python_typename<std::string>(), c2py::python_typename<std::string>(),
                              c2py::python_typename<std::string>(), c2py::python_typename<bool>(),        c2py::python_typename<int>(),
                              c2py::python_typename<int>(),         c2py::python_typename<double>(),      c2py::python_typename<std::string>(),
                              c2py::python_typename<std::string>(), c2py::python_typename<double>(),      c2py::python_typename<std::string>(),
                              c2py::python_typename<size_t>(),      c2py::python_typename<std::string>(), c2py::python_typename<double>(),
                              c2py::python_typename<size_t>(),      c2py::python_typename<size_t>(),      c2py::python_typename<bool>(),
                              c2py::python_typename<double>(),      c2py::python_typename<double>(),      c2py::python_typename<size_t>(),
                              c2py::python_typename<double>(),      c2py::python_typename<double>(),      c2py::python_typename<double>(),
                              c2py::python_typename<double>(),      c2py::python_typename<bool>(),        c2py::python_typename<bool>(),
                              c2py::python_typename<bool>(),        c2py::python_typename<bool>(),        c2py::python_typename<bool>(),
                              c2py::python_typename<size_t>(),      c2py::python_typename<bool>(),        c2py::python_typename<bool>(),
                              c2py::python_typename<double>(),      c2py::python_typename<double>(),      c2py::python_typename<double>(),
                              c2py::python_typename<int>(),         c2py::python_typename<bool>(),        c2py::python_typename<std::string>(),
                              c2py::python_typename<size_t>(),      c2py::python_typename<bool>(),        c2py::python_typename<size_t>(),
                              c2py::python_typename<bool>(),        c2py::python_typename<bool>(),        c2py::python_typename<size_t>(),
                              c2py::python_typename<bool>(),        c2py::python_typename<double>(),      c2py::python_typename<size_t>(),
                              c2py::python_typename<bool>(),        c2py::python_typename<bool>(),        c2py::python_typename<double>(),
                              c2py::python_typename<double>(),      c2py::python_typename<size_t>(),      c2py::python_typename<double>(),
                              c2py::python_typename<double>(),      c2py::python_typename<double>(),      c2py::python_typename<double>(),
                              c2py::python_typename<double>(),      c2py::python_typename<bool>(),        c2py::python_typename<bool>(),
                              c2py::python_typename<bool>(),        c2py::python_typename<double>(),      c2py::python_typename<size_t>(),
                              c2py::python_typename<size_t>(),      c2py::python_typename<size_t>(),      c2py::python_typename<size_t>(),
                              c2py::python_typename<size_t>(),      c2py::python_typename<bool>(),        c2py::python_typename<std::string>(),
                              c2py::python_typename<bool>(),        c2py::python_typename<bool>(),        c2py::python_typename<bool>(),
                              c2py::python_typename<bool>(),        c2py::python_typename<bool>(),        c2py::python_typename<bool>(),
                              c2py::python_typename<bool>(),        c2py::python_typename<bool>(),        c2py::python_typename<size_t>(),
                              c2py::python_typename<std::string>(), c2py::python_typename<int>(),         c2py::python_typename<bool>(),
                              c2py::python_typename<bool>(),        c2py::python_typename<bool>(),        c2py::python_typename<bool>(),
                              c2py::python_typename<bool>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_2>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_23 = R"DOC(Perform a DMNRG (density-matrix NRG) calculation.)DOC";
constexpr auto _c2py_doc_member_24 = R"DOC(Perform a CFS (complete Fock space) calculation.)DOC";
constexpr auto _c2py_doc_member_25 = R"DOC(Perform an FDM (full-density-matrix) calculation.)DOC";
constexpr auto _c2py_doc_member_26 = R"DOC(Calculate expectation values using the FDM algorithm.)DOC";
constexpr auto _c2py_doc_member_27 = R"DOC(Perform the DMNRG calculation on the Matsubara axis.)DOC";
constexpr auto _c2py_doc_member_28 = R"DOC(Perform the FDM calculation on the Matsubara axis.)DOC";
constexpr auto _c2py_doc_member_29 = R"DOC(Number of Matsubara points to collect.)DOC";
constexpr auto _c2py_doc_member_30 = R"DOC(Conductance curves to compute.)DOC";
constexpr auto _c2py_doc_member_31 = R"DOC(:math:`I_1` curves to compute.)DOC";
constexpr auto _c2py_doc_member_32 = R"DOC(:math:`I_2` curves to compute.)DOC";
constexpr auto _c2py_doc_member_33 = R"DOC(Compute the 3-leg vertex on the Matsubara/Matsubara axis.)DOC";
constexpr auto _c2py_doc_member_34 = R"DOC(Number of sites in the star representation (:math:`-1`: automatically determined).)DOC";
constexpr auto _c2py_doc_member_35 = R"DOC(Number of sites in the Wilson chain (:math:`-1`: automatically determined).)DOC";
constexpr auto _c2py_doc_member_36 = R"DOC(Largest :math:`x` in the discretization ODE solver (:math:`-1`: automatically determined).)DOC";
constexpr auto _c2py_doc_member_37 = R"DOC(Discretization scheme.)DOC";
constexpr auto _c2py_doc_member_38 =
   R"DOC(Interpolation of Γ between its mesh points in the discretization (mixchain): steffen (monotone cubic), linear,
or auto: linear for SPSU2, steffen for the other symmetry types.)DOC";
constexpr auto _c2py_doc_member_39  = R"DOC(Parameter :math:`z` (twist) in the logarithmic discretization.)DOC";
constexpr auto _c2py_doc_member_40  = R"DOC(Tridiagonalisation approach.)DOC";
constexpr auto _c2py_doc_member_41  = R"DOC(Precision for tridiagonalisation.)DOC";
constexpr auto _c2py_doc_member_42  = R"DOC(Eigensolver routine (dsyev|dsyevr|zheev|zheevr|default).)DOC";
constexpr auto _c2py_doc_member_43  = R"DOC(Ratio of eigenstates computed in partial diagonalisation.)DOC";
constexpr auto _c2py_doc_member_44  = R"DOC(Minimal matrix size for dsyevr.)DOC";
constexpr auto _c2py_doc_member_45  = R"DOC(Minimal matrix size for zheevr.)DOC";
constexpr auto _c2py_doc_member_46  = R"DOC(Restart the calculation to achieve the truncation goal.)DOC";
constexpr auto _c2py_doc_member_47  = R"DOC(Rescale factor used when restart is true.)DOC";
constexpr auto _c2py_doc_member_48  = R"DOC(Additional states to keep in case of a near degeneracy.)DOC";
constexpr auto _c2py_doc_member_49  = R"DOC(Maximal number of additional states to keep.)DOC";
constexpr auto _c2py_doc_member_50  = R"DOC(Threshold value for eigenvalue splitting corrections.)DOC";
constexpr auto _c2py_doc_member_51  = R"DOC(Parameter :math:`\bar{\beta}` for thermodynamics.)DOC";
constexpr auto _c2py_doc_member_52  = R"DOC(Parameter :math:`p` for :math:`G(T)` calculations.)DOC";
constexpr auto _c2py_doc_member_53  = R"DOC(Parameter :math:`p` for :math:`\chi(T)` calculations.)DOC";
constexpr auto _c2py_doc_member_54  = R"DOC(Perform a Costi-Hewson-Zlatic finite-T calculation.)DOC";
constexpr auto _c2py_doc_member_55  = R"DOC(Compute the CFS greater correlation function.)DOC";
constexpr auto _c2py_doc_member_56  = R"DOC(Compute the CFS lesser correlation function.)DOC";
constexpr auto _c2py_doc_member_57  = R"DOC(Compute the FDM greater correlation function.)DOC";
constexpr auto _c2py_doc_member_58  = R"DOC(Compute the FDM lesser correlation function.)DOC";
constexpr auto _c2py_doc_member_59  = R"DOC(Iteration at which the expectation values are evaluated.)DOC";
constexpr auto _c2py_doc_member_60  = R"DOC(Perform a :math:`T > 0` calculation on the Matsubara axis.)DOC";
constexpr auto _c2py_doc_member_61  = R"DOC(Compute density matrices.)DOC";
constexpr auto _c2py_doc_member_62  = R"DOC(Auto-tune the `broaden_min` parameter.)DOC";
constexpr auto _c2py_doc_member_63  = R"DOC(Smallest energy scale in the problem, :math:`\omega_0`.)DOC";
constexpr auto _c2py_doc_member_64  = R"DOC(Sets :math:`\omega_0 = \mathtt{omega0\_ratio} \times T`.)DOC";
constexpr auto _c2py_doc_member_65  = R"DOC(Number of diagonalisation threads.)DOC";
constexpr auto _c2py_doc_member_66  = R"DOC(Use the interleaved diagonalization scheme.)DOC";
constexpr auto _c2py_doc_member_67  = R"DOC(Recalculation strategy.)DOC";
constexpr auto _c2py_doc_member_68  = R"DOC(Number of initial Wilson chain operators.)DOC";
constexpr auto _c2py_doc_member_69  = R"DOC(Output the imaginary parts of the correlators.)DOC";
constexpr auto _c2py_doc_member_70  = R"DOC(Number of eigenvalues to dump.)DOC";
constexpr auto _c2py_doc_member_71  = R"DOC(Dump in terms of absolute energies.)DOC";
constexpr auto _c2py_doc_member_72  = R"DOC(Dump using omega_N energy units.)DOC";
constexpr auto _c2py_doc_member_73  = R"DOC(Number of digits of precision used when dumping.)DOC";
constexpr auto _c2py_doc_member_74  = R"DOC(Dump by grouping degenerate states.)DOC";
constexpr auto _c2py_doc_member_75  = R"DOC(Energy tolerance for considering two states as degenerate.)DOC";
constexpr auto _c2py_doc_member_76  = R"DOC(Dump diagonal matrix elements.)DOC";
constexpr auto _c2py_doc_member_77  = R"DOC(Save binned (unbroadened) data.)DOC";
constexpr auto _c2py_doc_member_78  = R"DOC(Enable broadening of spectra.)DOC";
constexpr auto _c2py_doc_member_79  = R"DOC(Lower binning limit.)DOC";
constexpr auto _c2py_doc_member_80  = R"DOC(Upper binning limit.)DOC";
constexpr auto _c2py_doc_member_81  = R"DOC(Number of bins per decade for spectral data.)DOC";
constexpr auto _c2py_doc_member_82  = R"DOC(Shift of the accumulation points for binning.)DOC";
constexpr auto _c2py_doc_member_83  = R"DOC(Bin width for the linear mesh.)DOC";
constexpr auto _c2py_doc_member_84  = R"DOC(Peak clipping at the end of the run.)DOC";
constexpr auto _c2py_doc_member_85  = R"DOC(Peak clipping on the fly.)DOC";
constexpr auto _c2py_doc_member_86  = R"DOC(Energy window parameter for patching.)DOC";
constexpr auto _c2py_doc_member_87  = R"DOC(Perform N/N+1 patching.)DOC";
constexpr auto _c2py_doc_member_88  = R"DOC(Use even iterations in N/N+2 patching.)DOC";
constexpr auto _c2py_doc_member_89  = R"DOC(Average over even and odd N/N+2 spectra.)DOC";
constexpr auto _c2py_doc_member_90  = R"DOC(Parameter :math:`a` in the :math:`\tanh[a(x-0.5)]` window function.)DOC";
constexpr auto _c2py_doc_member_91  = R"DOC(Width of columns in the 'td' output file.)DOC";
constexpr auto _c2py_doc_member_92  = R"DOC(Width of columns in the 'custom' output file.)DOC";
constexpr auto _c2py_doc_member_93  = R"DOC(Precision of columns in the 'td' output file.)DOC";
constexpr auto _c2py_doc_member_94  = R"DOC(Precision of columns in the 'custom' output file.)DOC";
constexpr auto _c2py_doc_member_95  = R"DOC(Precision of the spectral function output.)DOC";
constexpr auto _c2py_doc_member_96  = R"DOC(Attempt to restart the calculation.)DOC";
constexpr auto _c2py_doc_member_97  = R"DOC(List of tokens defining what to log.)DOC";
constexpr auto _c2py_doc_member_98  = R"DOC(Log everything.)DOC";
constexpr auto _c2py_doc_member_99  = R"DOC(Create a DONE file.)DOC";
constexpr auto _c2py_doc_member_100 = R"DOC(Perform calculations at the 0-th iteration.)DOC";
constexpr auto _c2py_doc_member_101 = R"DOC(Keep all states in the last iteration for DMNRG.)DOC";
constexpr auto _c2py_doc_member_102 = R"DOC(Override the automatic lastall setting.)DOC";
constexpr auto _c2py_doc_member_103 = R"DOC(Save detailed subspace info.)DOC";
constexpr auto _c2py_doc_member_104 = R"DOC(Dump :math:`\langle f \rangle` matrix elements.)DOC";
constexpr auto _c2py_doc_member_105 = R"DOC(Dump all energies to a file.)DOC";
constexpr auto _c2py_doc_member_106 = R"DOC(Number of eigenvalues to show for log=e.)DOC";
constexpr auto _c2py_doc_member_107 = R"DOC(Stop the calculation at a given point.)DOC";
constexpr auto _c2py_doc_member_108 = R"DOC(Force stop at the given iteration (-1: disabled).)DOC";
constexpr auto _c2py_doc_member_109 = R"DOC(Remove temporary data files.)DOC";
constexpr auto _c2py_doc_member_110 = R"DOC(Do not output the imaginary parts of expectation values.)DOC";
constexpr auto _c2py_doc_member_111 = R"DOC(Check operator sum rules.)DOC";
constexpr auto _c2py_doc_member_112 = R"DOC(Test the diagonalisation results.)DOC";
constexpr auto _c2py_doc_member_113 = R"DOC(Test that :math:`\mathrm{tr}(\rho) = 1`.)DOC";
static PyObject *prop_get_dict_2(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_2> *)self)->_c);
  c2py::pydict dic;
  dic["dmnrg"]                 = self_c.dmnrg;
  dic["cfs"]                   = self_c.cfs;
  dic["fdm"]                   = self_c.fdm;
  dic["fdmexpv"]               = self_c.fdmexpv;
  dic["dmnrgmats"]             = self_c.dmnrgmats;
  dic["fdmmats"]               = self_c.fdmmats;
  dic["mats"]                  = self_c.mats;
  dic["specgt"]                = self_c.specgt;
  dic["speci1t"]               = self_c.speci1t;
  dic["speci2t"]               = self_c.speci2t;
  dic["v3mm"]                  = self_c.v3mm;
  dic["mMAX"]                  = self_c.mMAX;
  dic["Nmax"]                  = self_c.Nmax;
  dic["xmax"]                  = self_c.xmax;
  dic["discretization"]        = self_c.discretization;
  dic["density_interpolation"] = self_c.density_interpolation;
  dic["z"]                     = self_c.z;
  dic["tri"]                   = self_c.tri;
  dic["preccpp"]               = self_c.preccpp;
  dic["diag"]                  = self_c.diag;
  dic["diagratio"]             = self_c.diagratio;
  dic["dsyevrlimit"]           = self_c.dsyevrlimit;
  dic["zheevrlimit"]           = self_c.zheevrlimit;
  dic["restart"]               = self_c.restart;
  dic["restartfactor"]         = self_c.restartfactor;
  dic["safeguard"]             = self_c.safeguard;
  dic["safeguardmax"]          = self_c.safeguardmax;
  dic["fixeps"]                = self_c.fixeps;
  dic["betabar"]               = self_c.betabar;
  dic["gtp"]                   = self_c.gtp;
  dic["chitp"]                 = self_c.chitp;
  dic["finite"]                = self_c.finite;
  dic["cfsgt"]                 = self_c.cfsgt;
  dic["cfsls"]                 = self_c.cfsls;
  dic["fdmgt"]                 = self_c.fdmgt;
  dic["fdmls"]                 = self_c.fdmls;
  dic["fdmexpvn"]              = self_c.fdmexpvn;
  dic["finitemats"]            = self_c.finitemats;
  dic["dm"]                    = self_c.dm;
  dic["broaden_min_ratio"]     = self_c.broaden_min_ratio;
  dic["omega0"]                = self_c.omega0;
  dic["omega0_ratio"]          = self_c.omega0_ratio;
  dic["diagth"]                = self_c.diagth;
  dic["substeps"]              = self_c.substeps;
  dic["strategy"]              = self_c.strategy;
  dic["Ninit"]                 = self_c.Ninit;
  dic["reim"]                  = self_c.reim;
  dic["dumpannotated"]         = self_c.dumpannotated;
  dic["dumpabs"]               = self_c.dumpabs;
  dic["dumpscaled"]            = self_c.dumpscaled;
  dic["dumpprecision"]         = self_c.dumpprecision;
  dic["dumpgroups"]            = self_c.dumpgroups;
  dic["grouptol"]              = self_c.grouptol;
  dic["dumpdiagonal"]          = self_c.dumpdiagonal;
  dic["savebins"]              = self_c.savebins;
  dic["broaden"]               = self_c.broaden;
  dic["emin"]                  = self_c.emin;
  dic["emax"]                  = self_c.emax;
  dic["bins"]                  = self_c.bins;
  dic["accumulation"]          = self_c.accumulation;
  dic["linstep"]               = self_c.linstep;
  dic["discard_trim"]          = self_c.discard_trim;
  dic["discard_immediately"]   = self_c.discard_immediately;
  dic["goodE"]                 = self_c.goodE;
  dic["NN1"]                   = self_c.NN1;
  dic["NN2even"]               = self_c.NN2even;
  dic["NN2avg"]                = self_c.NN2avg;
  dic["NNtanh"]                = self_c.NNtanh;
  dic["width_td"]              = self_c.width_td;
  dic["width_custom"]          = self_c.width_custom;
  dic["prec_td"]               = self_c.prec_td;
  dic["prec_custom"]           = self_c.prec_custom;
  dic["prec_xy"]               = self_c.prec_xy;
  dic["resume"]                = self_c.resume;
  dic["log"]                   = self_c.log;
  dic["logall"]                = self_c.logall;
  dic["done"]                  = self_c.done;
  dic["calc0"]                 = self_c.calc0;
  dic["lastall"]               = self_c.lastall;
  dic["lastalloverride"]       = self_c.lastalloverride;
  dic["dumpsubspaces"]         = self_c.dumpsubspaces;
  dic["dump_f"]                = self_c.dump_f;
  dic["dumpenergies"]          = self_c.dumpenergies;
  dic["logenumber"]            = self_c.logenumber;
  dic["stopafter"]             = self_c.stopafter;
  dic["forcestop"]             = self_c.forcestop;
  dic["removefiles"]           = self_c.removefiles;
  dic["noimag"]                = self_c.noimag;
  dic["checksumrules"]         = self_c.checksumrules;
  dic["checkdiag"]             = self_c.checkdiag;
  dic["checkrho"]              = self_c.checkrho;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_2>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_2::dmnrg, _c2py_cls_2>("dmnrg", _c2py_doc_member_23),
   c2py::getsetdef_from_member<&_c2py_cls_2::cfs, _c2py_cls_2>("cfs", _c2py_doc_member_24),
   c2py::getsetdef_from_member<&_c2py_cls_2::fdm, _c2py_cls_2>("fdm", _c2py_doc_member_25),
   c2py::getsetdef_from_member<&_c2py_cls_2::fdmexpv, _c2py_cls_2>("fdmexpv", _c2py_doc_member_26),
   c2py::getsetdef_from_member<&_c2py_cls_2::dmnrgmats, _c2py_cls_2>("dmnrgmats", _c2py_doc_member_27),
   c2py::getsetdef_from_member<&_c2py_cls_2::fdmmats, _c2py_cls_2>("fdmmats", _c2py_doc_member_28),
   c2py::getsetdef_from_member<&_c2py_cls_2::mats, _c2py_cls_2>("mats", _c2py_doc_member_29),
   c2py::getsetdef_from_member<&_c2py_cls_2::specgt, _c2py_cls_2>("specgt", _c2py_doc_member_30),
   c2py::getsetdef_from_member<&_c2py_cls_2::speci1t, _c2py_cls_2>("speci1t", _c2py_doc_member_31),
   c2py::getsetdef_from_member<&_c2py_cls_2::speci2t, _c2py_cls_2>("speci2t", _c2py_doc_member_32),
   c2py::getsetdef_from_member<&_c2py_cls_2::v3mm, _c2py_cls_2>("v3mm", _c2py_doc_member_33),
   c2py::getsetdef_from_member<&_c2py_cls_2::mMAX, _c2py_cls_2>("mMAX", _c2py_doc_member_34),
   c2py::getsetdef_from_member<&_c2py_cls_2::Nmax, _c2py_cls_2>("Nmax", _c2py_doc_member_35),
   c2py::getsetdef_from_member<&_c2py_cls_2::xmax, _c2py_cls_2>("xmax", _c2py_doc_member_36),
   c2py::getsetdef_from_member<&_c2py_cls_2::discretization, _c2py_cls_2>("discretization", _c2py_doc_member_37),
   c2py::getsetdef_from_member<&_c2py_cls_2::density_interpolation, _c2py_cls_2>("density_interpolation", _c2py_doc_member_38),
   c2py::getsetdef_from_member<&_c2py_cls_2::z, _c2py_cls_2>("z", _c2py_doc_member_39),
   c2py::getsetdef_from_member<&_c2py_cls_2::tri, _c2py_cls_2>("tri", _c2py_doc_member_40),
   c2py::getsetdef_from_member<&_c2py_cls_2::preccpp, _c2py_cls_2>("preccpp", _c2py_doc_member_41),
   c2py::getsetdef_from_member<&_c2py_cls_2::diag, _c2py_cls_2>("diag", _c2py_doc_member_42),
   c2py::getsetdef_from_member<&_c2py_cls_2::diagratio, _c2py_cls_2>("diagratio", _c2py_doc_member_43),
   c2py::getsetdef_from_member<&_c2py_cls_2::dsyevrlimit, _c2py_cls_2>("dsyevrlimit", _c2py_doc_member_44),
   c2py::getsetdef_from_member<&_c2py_cls_2::zheevrlimit, _c2py_cls_2>("zheevrlimit", _c2py_doc_member_45),
   c2py::getsetdef_from_member<&_c2py_cls_2::restart, _c2py_cls_2>("restart", _c2py_doc_member_46),
   c2py::getsetdef_from_member<&_c2py_cls_2::restartfactor, _c2py_cls_2>("restartfactor", _c2py_doc_member_47),
   c2py::getsetdef_from_member<&_c2py_cls_2::safeguard, _c2py_cls_2>("safeguard", _c2py_doc_member_48),
   c2py::getsetdef_from_member<&_c2py_cls_2::safeguardmax, _c2py_cls_2>("safeguardmax", _c2py_doc_member_49),
   c2py::getsetdef_from_member<&_c2py_cls_2::fixeps, _c2py_cls_2>("fixeps", _c2py_doc_member_50),
   c2py::getsetdef_from_member<&_c2py_cls_2::betabar, _c2py_cls_2>("betabar", _c2py_doc_member_51),
   c2py::getsetdef_from_member<&_c2py_cls_2::gtp, _c2py_cls_2>("gtp", _c2py_doc_member_52),
   c2py::getsetdef_from_member<&_c2py_cls_2::chitp, _c2py_cls_2>("chitp", _c2py_doc_member_53),
   c2py::getsetdef_from_member<&_c2py_cls_2::finite, _c2py_cls_2>("finite", _c2py_doc_member_54),
   c2py::getsetdef_from_member<&_c2py_cls_2::cfsgt, _c2py_cls_2>("cfsgt", _c2py_doc_member_55),
   c2py::getsetdef_from_member<&_c2py_cls_2::cfsls, _c2py_cls_2>("cfsls", _c2py_doc_member_56),
   c2py::getsetdef_from_member<&_c2py_cls_2::fdmgt, _c2py_cls_2>("fdmgt", _c2py_doc_member_57),
   c2py::getsetdef_from_member<&_c2py_cls_2::fdmls, _c2py_cls_2>("fdmls", _c2py_doc_member_58),
   c2py::getsetdef_from_member<&_c2py_cls_2::fdmexpvn, _c2py_cls_2>("fdmexpvn", _c2py_doc_member_59),
   c2py::getsetdef_from_member<&_c2py_cls_2::finitemats, _c2py_cls_2>("finitemats", _c2py_doc_member_60),
   c2py::getsetdef_from_member<&_c2py_cls_2::dm, _c2py_cls_2>("dm", _c2py_doc_member_61),
   c2py::getsetdef_from_member<&_c2py_cls_2::broaden_min_ratio, _c2py_cls_2>("broaden_min_ratio", _c2py_doc_member_62),
   c2py::getsetdef_from_member<&_c2py_cls_2::omega0, _c2py_cls_2>("omega0", _c2py_doc_member_63),
   c2py::getsetdef_from_member<&_c2py_cls_2::omega0_ratio, _c2py_cls_2>("omega0_ratio", _c2py_doc_member_64),
   c2py::getsetdef_from_member<&_c2py_cls_2::diagth, _c2py_cls_2>("diagth", _c2py_doc_member_65),
   c2py::getsetdef_from_member<&_c2py_cls_2::substeps, _c2py_cls_2>("substeps", _c2py_doc_member_66),
   c2py::getsetdef_from_member<&_c2py_cls_2::strategy, _c2py_cls_2>("strategy", _c2py_doc_member_67),
   c2py::getsetdef_from_member<&_c2py_cls_2::Ninit, _c2py_cls_2>("Ninit", _c2py_doc_member_68),
   c2py::getsetdef_from_member<&_c2py_cls_2::reim, _c2py_cls_2>("reim", _c2py_doc_member_69),
   c2py::getsetdef_from_member<&_c2py_cls_2::dumpannotated, _c2py_cls_2>("dumpannotated", _c2py_doc_member_70),
   c2py::getsetdef_from_member<&_c2py_cls_2::dumpabs, _c2py_cls_2>("dumpabs", _c2py_doc_member_71),
   c2py::getsetdef_from_member<&_c2py_cls_2::dumpscaled, _c2py_cls_2>("dumpscaled", _c2py_doc_member_72),
   c2py::getsetdef_from_member<&_c2py_cls_2::dumpprecision, _c2py_cls_2>("dumpprecision", _c2py_doc_member_73),
   c2py::getsetdef_from_member<&_c2py_cls_2::dumpgroups, _c2py_cls_2>("dumpgroups", _c2py_doc_member_74),
   c2py::getsetdef_from_member<&_c2py_cls_2::grouptol, _c2py_cls_2>("grouptol", _c2py_doc_member_75),
   c2py::getsetdef_from_member<&_c2py_cls_2::dumpdiagonal, _c2py_cls_2>("dumpdiagonal", _c2py_doc_member_76),
   c2py::getsetdef_from_member<&_c2py_cls_2::savebins, _c2py_cls_2>("savebins", _c2py_doc_member_77),
   c2py::getsetdef_from_member<&_c2py_cls_2::broaden, _c2py_cls_2>("broaden", _c2py_doc_member_78),
   c2py::getsetdef_from_member<&_c2py_cls_2::emin, _c2py_cls_2>("emin", _c2py_doc_member_79),
   c2py::getsetdef_from_member<&_c2py_cls_2::emax, _c2py_cls_2>("emax", _c2py_doc_member_80),
   c2py::getsetdef_from_member<&_c2py_cls_2::bins, _c2py_cls_2>("bins", _c2py_doc_member_81),
   c2py::getsetdef_from_member<&_c2py_cls_2::accumulation, _c2py_cls_2>("accumulation", _c2py_doc_member_82),
   c2py::getsetdef_from_member<&_c2py_cls_2::linstep, _c2py_cls_2>("linstep", _c2py_doc_member_83),
   c2py::getsetdef_from_member<&_c2py_cls_2::discard_trim, _c2py_cls_2>("discard_trim", _c2py_doc_member_84),
   c2py::getsetdef_from_member<&_c2py_cls_2::discard_immediately, _c2py_cls_2>("discard_immediately", _c2py_doc_member_85),
   c2py::getsetdef_from_member<&_c2py_cls_2::goodE, _c2py_cls_2>("goodE", _c2py_doc_member_86),
   c2py::getsetdef_from_member<&_c2py_cls_2::NN1, _c2py_cls_2>("NN1", _c2py_doc_member_87),
   c2py::getsetdef_from_member<&_c2py_cls_2::NN2even, _c2py_cls_2>("NN2even", _c2py_doc_member_88),
   c2py::getsetdef_from_member<&_c2py_cls_2::NN2avg, _c2py_cls_2>("NN2avg", _c2py_doc_member_89),
   c2py::getsetdef_from_member<&_c2py_cls_2::NNtanh, _c2py_cls_2>("NNtanh", _c2py_doc_member_90),
   c2py::getsetdef_from_member<&_c2py_cls_2::width_td, _c2py_cls_2>("width_td", _c2py_doc_member_91),
   c2py::getsetdef_from_member<&_c2py_cls_2::width_custom, _c2py_cls_2>("width_custom", _c2py_doc_member_92),
   c2py::getsetdef_from_member<&_c2py_cls_2::prec_td, _c2py_cls_2>("prec_td", _c2py_doc_member_93),
   c2py::getsetdef_from_member<&_c2py_cls_2::prec_custom, _c2py_cls_2>("prec_custom", _c2py_doc_member_94),
   c2py::getsetdef_from_member<&_c2py_cls_2::prec_xy, _c2py_cls_2>("prec_xy", _c2py_doc_member_95),
   c2py::getsetdef_from_member<&_c2py_cls_2::resume, _c2py_cls_2>("resume", _c2py_doc_member_96),
   c2py::getsetdef_from_member<&_c2py_cls_2::log, _c2py_cls_2>("log", _c2py_doc_member_97),
   c2py::getsetdef_from_member<&_c2py_cls_2::logall, _c2py_cls_2>("logall", _c2py_doc_member_98),
   c2py::getsetdef_from_member<&_c2py_cls_2::done, _c2py_cls_2>("done", _c2py_doc_member_99),
   c2py::getsetdef_from_member<&_c2py_cls_2::calc0, _c2py_cls_2>("calc0", _c2py_doc_member_100),
   c2py::getsetdef_from_member<&_c2py_cls_2::lastall, _c2py_cls_2>("lastall", _c2py_doc_member_101),
   c2py::getsetdef_from_member<&_c2py_cls_2::lastalloverride, _c2py_cls_2>("lastalloverride", _c2py_doc_member_102),
   c2py::getsetdef_from_member<&_c2py_cls_2::dumpsubspaces, _c2py_cls_2>("dumpsubspaces", _c2py_doc_member_103),
   c2py::getsetdef_from_member<&_c2py_cls_2::dump_f, _c2py_cls_2>("dump_f", _c2py_doc_member_104),
   c2py::getsetdef_from_member<&_c2py_cls_2::dumpenergies, _c2py_cls_2>("dumpenergies", _c2py_doc_member_105),
   c2py::getsetdef_from_member<&_c2py_cls_2::logenumber, _c2py_cls_2>("logenumber", _c2py_doc_member_106),
   c2py::getsetdef_from_member<&_c2py_cls_2::stopafter, _c2py_cls_2>("stopafter", _c2py_doc_member_107),
   c2py::getsetdef_from_member<&_c2py_cls_2::forcestop, _c2py_cls_2>("forcestop", _c2py_doc_member_108),
   c2py::getsetdef_from_member<&_c2py_cls_2::removefiles, _c2py_cls_2>("removefiles", _c2py_doc_member_109),
   c2py::getsetdef_from_member<&_c2py_cls_2::noimag, _c2py_cls_2>("noimag", _c2py_doc_member_110),
   c2py::getsetdef_from_member<&_c2py_cls_2::checksumrules, _c2py_cls_2>("checksumrules", _c2py_doc_member_111),
   c2py::getsetdef_from_member<&_c2py_cls_2::checkdiag, _c2py_cls_2>("checkdiag", _c2py_doc_member_112),
   c2py::getsetdef_from_member<&_c2py_cls_2::checkrho, _c2py_cls_2>("checkrho", _c2py_doc_member_113),
   {"__dict__", (getter)prop_get_dict_2, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_2> =
   R"DOC(Low-level NRG parameters.)DOC" + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_2>;
// --------- class _c2py_cls_3 -----------
using _c2py_cls_3                                            = nrgljubljana_interface::models::chain_mode_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_3>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_3> = "nrgljubljana_interface.solver_core.ChainModeT";

static int synth_constructor_3(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::models::chain_mode_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_3> *)self)->_c = new _c2py_cls_3{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::models::chain_mode_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_3> *)self)->_c);
  de("block", self_c.block, false);
  de("index", self_c.index, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_3> = synth_constructor_3;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_3> = c2py::replace_tags(R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
block : {par_0}

index : {par_1}, default=0

)DOC",
                                                                      "par", {c2py::python_typename<std::string>(), c2py::python_typename<long>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_3>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_114 = R"DOC()DOC";
constexpr auto _c2py_doc_member_115 = R"DOC()DOC";
static PyObject *prop_get_dict_3(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_3> *)self)->_c);
  c2py::pydict dic;
  dic["block"] = self_c.block;
  dic["index"] = self_c.index;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_3>[] = {c2py::getsetdef_from_member<&_c2py_cls_3::block, _c2py_cls_3>("block", _c2py_doc_member_114),
                                                        c2py::getsetdef_from_member<&_c2py_cls_3::index, _c2py_cls_3>("index", _c2py_doc_member_115),
                                                        {"__dict__", (getter)prop_get_dict_3, nullptr, "", nullptr},
                                                        {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_3> =
   R"DOC(A mode of the Wilson chain: the block component of G it couples to)DOC" + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_3>;
// --------- class _c2py_cls_4 -----------
using _c2py_cls_4                                            = nrgljubljana_interface::nrg::wilson_chain_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_4>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_4> = "nrgljubljana_interface.solver_core.WilsonChainT";

static int synth_constructor_4(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::nrg::wilson_chain_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_4> *)self)->_c = new _c2py_cls_4{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::nrg::wilson_chain_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_4> *)self)->_c);
  de("z", self_c.z, true);
  de("Lambda", self_c.Lambda, true);
  de("bandrescale", self_c.bandrescale, true);
  de("modes", self_c.modes, true);
  de("nmax", self_c.nmax, true);
  de("gauge", self_c.gauge, true);
  de("complex", self_c.complex, true);
  de("anomalous_coupling", self_c.anomalous_coupling, true);
  de("V", self_c.V, true);
  de("E", self_c.E, true);
  de("T", self_c.T, true);
  de("blocks", self_c.blocks, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_4> = synth_constructor_4;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_4> = c2py::replace_tags(
   R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
z : {par_0}, default=0

Lambda : {par_1}, default=0

bandrescale : {par_2}, default=1

modes : {par_3}, default=0

nmax : {par_4}, default=0

gauge : {par_5}, default={}

complex : {par_6}, default=false

anomalous_coupling : {par_7}, default=0

V : {par_8}, default={}

E : {par_9}, default={}

T : {par_10}, default={}

blocks : {par_11}, default={}

)DOC",
   "par",
   {c2py::python_typename<double>(), c2py::python_typename<double>(), c2py::python_typename<double>(), c2py::python_typename<long>(),
    c2py::python_typename<long>(), c2py::python_typename<std::string>(), c2py::python_typename<bool>(), c2py::python_typename<double>(),
    c2py::python_typename<
       nda::basic_array<std::complex<double>, 2, nda::C_layout, 'M', nda::heap_basic<nda::mem::mallocator<nda::mem::AddressSpace::Host>>>>(),
    c2py::python_typename<std::vector<
       nda::basic_array<std::complex<double>, 2, nda::C_layout, 'M', nda::heap_basic<nda::mem::mallocator<nda::mem::AddressSpace::Host>>>>>(),
    c2py::python_typename<std::vector<
       nda::basic_array<std::complex<double>, 2, nda::C_layout, 'M', nda::heap_basic<nda::mem::mallocator<nda::mem::AddressSpace::Host>>>>>(),
    c2py::python_typename<std::vector<std::vector<long>>>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_4>[] = {
   {"__write_hdf5__", c2py::tpxx_write_h5<_c2py_cls_4>, METH_VARARGS, "  "},
   {"__getstate__", c2py::getstate_h5<_c2py_cls_4>, METH_NOARGS, ""},
   {"__setstate__", c2py::setstate_h5<_c2py_cls_4>, METH_O, ""},
   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_116 = R"DOC()DOC";
constexpr auto _c2py_doc_member_117 = R"DOC()DOC";
constexpr auto _c2py_doc_member_118 = R"DOC()DOC";
constexpr auto _c2py_doc_member_119 = R"DOC()DOC";
constexpr auto _c2py_doc_member_120 = R"DOC()DOC";
constexpr auto _c2py_doc_member_121 = R"DOC()DOC";
constexpr auto _c2py_doc_member_122 = R"DOC(Whether the chain has imaginary parts (a complex Γ))DOC";
constexpr auto _c2py_doc_member_123 =
   R"DOC(In the nambu gauge: the largest particle-hole element of V, relative to its largest element, left out of V (the
error of the star; an anomalous hybridization of Γ is refused by mixchain))DOC";
constexpr auto _c2py_doc_member_124 = R"DOC()DOC";
constexpr auto _c2py_doc_member_125 = R"DOC()DOC";
constexpr auto _c2py_doc_member_126 = R"DOC()DOC";
constexpr auto _c2py_doc_member_127 = R"DOC()DOC";
static PyObject *prop_get_dict_4(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_4> *)self)->_c);
  c2py::pydict dic;
  dic["z"]                  = self_c.z;
  dic["Lambda"]             = self_c.Lambda;
  dic["bandrescale"]        = self_c.bandrescale;
  dic["modes"]              = self_c.modes;
  dic["nmax"]               = self_c.nmax;
  dic["gauge"]              = self_c.gauge;
  dic["complex"]            = self_c.complex;
  dic["anomalous_coupling"] = self_c.anomalous_coupling;
  dic["V"]                  = self_c.V;
  dic["E"]                  = self_c.E;
  dic["T"]                  = self_c.T;
  dic["blocks"]             = self_c.blocks;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_4>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_4::z, _c2py_cls_4>("z", _c2py_doc_member_116),
   c2py::getsetdef_from_member<&_c2py_cls_4::Lambda, _c2py_cls_4>("Lambda", _c2py_doc_member_117),
   c2py::getsetdef_from_member<&_c2py_cls_4::bandrescale, _c2py_cls_4>("bandrescale", _c2py_doc_member_118),
   c2py::getsetdef_from_member<&_c2py_cls_4::modes, _c2py_cls_4>("modes", _c2py_doc_member_119),
   c2py::getsetdef_from_member<&_c2py_cls_4::nmax, _c2py_cls_4>("nmax", _c2py_doc_member_120),
   c2py::getsetdef_from_member<&_c2py_cls_4::gauge, _c2py_cls_4>("gauge", _c2py_doc_member_121),
   c2py::getsetdef_from_member<&_c2py_cls_4::complex, _c2py_cls_4>("complex", _c2py_doc_member_122),
   c2py::getsetdef_from_member<&_c2py_cls_4::anomalous_coupling, _c2py_cls_4>("anomalous_coupling", _c2py_doc_member_123),
   c2py::getsetdef_from_member<&_c2py_cls_4::V, _c2py_cls_4>("V", _c2py_doc_member_124),
   c2py::getsetdef_from_member<&_c2py_cls_4::E, _c2py_cls_4>("E", _c2py_doc_member_125),
   c2py::getsetdef_from_member<&_c2py_cls_4::T, _c2py_cls_4>("T", _c2py_doc_member_126),
   c2py::getsetdef_from_member<&_c2py_cls_4::blocks, _c2py_cls_4>("blocks", _c2py_doc_member_127),
   {"__dict__", (getter)prop_get_dict_4, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_4> =
   R"DOC(The Wilson chain of one twist, as mixchain builds it: the coupling V of the impurity modes to site 0, the
on-site matrices E_0..E_nmax and the hoppings T_0..T_nmax (the last one out of the chain), in the units of the
input (bandrescale included); blocks are the modes discretized together)DOC"
   + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_4>;
// --------- class _c2py_cls_5 -----------
using _c2py_cls_5                                            = nrgljubljana_interface::block_element_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_5>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_5> = "nrgljubljana_interface.solver_core.BlockElementT";

static int synth_constructor_5(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::block_element_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_5> *)self)->_c = new _c2py_cls_5{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::block_element_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_5> *)self)->_c);
  de("block", self_c.block, false);
  de("i", self_c.i, true);
  de("j", self_c.j, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_5> = synth_constructor_5;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_5> =
   c2py::replace_tags(R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
block : {par_0}

i : {par_1}, default=0

j : {par_2}, default=0

)DOC",
                      "par", {c2py::python_typename<std::string>(), c2py::python_typename<long>(), c2py::python_typename<long>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_5>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_128 = R"DOC()DOC";
constexpr auto _c2py_doc_member_129 = R"DOC()DOC";
constexpr auto _c2py_doc_member_130 = R"DOC()DOC";
static PyObject *prop_get_dict_5(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_5> *)self)->_c);
  c2py::pydict dic;
  dic["block"] = self_c.block;
  dic["i"]     = self_c.i;
  dic["j"]     = self_c.j;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_5>[] = {c2py::getsetdef_from_member<&_c2py_cls_5::block, _c2py_cls_5>("block", _c2py_doc_member_128),
                                                        c2py::getsetdef_from_member<&_c2py_cls_5::i, _c2py_cls_5>("i", _c2py_doc_member_129),
                                                        c2py::getsetdef_from_member<&_c2py_cls_5::j, _c2py_cls_5>("j", _c2py_doc_member_130),
                                                        {"__dict__", (getter)prop_get_dict_5, nullptr, "", nullptr},
                                                        {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_5> =
   R"DOC(A block element "name[i,j]", zero-based)DOC" + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_5>;
// --------- class _c2py_cls_6 -----------
using _c2py_cls_6                                            = nrgljubljana_interface::correlator_entry_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_6>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_6> = "nrgljubljana_interface.solver_core.CorrelatorEntryT";

static int synth_constructor_6(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::correlator_entry_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_6> *)self)->_c = new _c2py_cls_6{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::correlator_entry_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_6> *)self)->_c);
  de("element", self_c.element, false);
  de("nrg_name", self_c.nrg_name, false);
  de("op1", self_c.op1, false);
  de("op2", self_c.op2, false);
  de("suffix", self_c.suffix, false);
  de("type", self_c.type, false);
  de("sign", self_c.sign, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_6> = synth_constructor_6;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_6> = c2py::replace_tags(
   R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
element : {par_0}

nrg_name : {par_1}

op1 : {par_2}

op2 : {par_3}

suffix : {par_4}

type : {par_5}

sign : {par_6}, default=1

)DOC",
   "par",
   {c2py::python_typename<nrgljubljana_interface::block_element_t>(), c2py::python_typename<std::string>(), c2py::python_typename<std::string>(),
    c2py::python_typename<std::string>(), c2py::python_typename<std::string>(), c2py::python_typename<std::string>(), c2py::python_typename<int>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_6>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_131 = R"DOC()DOC";
constexpr auto _c2py_doc_member_132 = R"DOC()DOC";
constexpr auto _c2py_doc_member_133 = R"DOC()DOC";
constexpr auto _c2py_doc_member_134 = R"DOC()DOC";
constexpr auto _c2py_doc_member_135 = R"DOC()DOC";
constexpr auto _c2py_doc_member_136 = R"DOC()DOC";
constexpr auto _c2py_doc_member_137 = R"DOC()DOC";
static PyObject *prop_get_dict_6(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_6> *)self)->_c);
  c2py::pydict dic;
  dic["element"]  = self_c.element;
  dic["nrg_name"] = self_c.nrg_name;
  dic["op1"]      = self_c.op1;
  dic["op2"]      = self_c.op2;
  dic["suffix"]   = self_c.suffix;
  dic["type"]     = self_c.type;
  dic["sign"]     = self_c.sign;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_6>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_6::element, _c2py_cls_6>("element", _c2py_doc_member_131),
   c2py::getsetdef_from_member<&_c2py_cls_6::nrg_name, _c2py_cls_6>("nrg_name", _c2py_doc_member_132),
   c2py::getsetdef_from_member<&_c2py_cls_6::op1, _c2py_cls_6>("op1", _c2py_doc_member_133),
   c2py::getsetdef_from_member<&_c2py_cls_6::op2, _c2py_cls_6>("op2", _c2py_doc_member_134),
   c2py::getsetdef_from_member<&_c2py_cls_6::suffix, _c2py_cls_6>("suffix", _c2py_doc_member_135),
   c2py::getsetdef_from_member<&_c2py_cls_6::type, _c2py_cls_6>("type", _c2py_doc_member_136),
   c2py::getsetdef_from_member<&_c2py_cls_6::sign, _c2py_cls_6>("sign", _c2py_doc_member_137),
   {"__dict__", (getter)prop_get_dict_6, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_6> =
   R"DOC(One block element of a correlator and the NRG correlator that gives it: the element is sign times the NRG
correlator. The sign is -1 between a particle and a hole of a Nambu block, +1 otherwise: NRG Ljubljana gives the
correlators of spin doublets, and the hole ψ = o↓† enters through the doublet Ac_o (its anomalousDoublet), whose
components -o↓ and o↑ correspond to o↑† and o↓† of A_o. Its up component is -ψ†: the minus makes it a doublet.)DOC"
   + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_6>;
// --------- class _c2py_cls_7 -----------
using _c2py_cls_7                                            = nrgljubljana_interface::hartree_term_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_7>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_7> = "nrgljubljana_interface.solver_core.HartreeTermT";

static int synth_constructor_7(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::hartree_term_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_7> *)self)->_c = new _c2py_cls_7{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::hartree_term_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_7> *)self)->_c);
  de("element", self_c.element, false);
  de("op", self_c.op, false);
  de("op_imag", self_c.op_imag, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_7> = synth_constructor_7;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_7> = c2py::replace_tags(
   R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
element : {par_0}

op : {par_1}

op_imag : {par_2}, default={}

)DOC",
   "par",
   {c2py::python_typename<nrgljubljana_interface::block_element_t>(), c2py::python_typename<std::string>(), c2py::python_typename<std::string>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_7>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_138 = R"DOC()DOC";
constexpr auto _c2py_doc_member_139 = R"DOC()DOC";
constexpr auto _c2py_doc_member_140 = R"DOC()DOC";
static PyObject *prop_get_dict_7(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_7> *)self)->_c);
  c2py::pydict dic;
  dic["element"] = self_c.element;
  dic["op"]      = self_c.op;
  dic["op_imag"] = self_c.op_imag;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_7>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_7::element, _c2py_cls_7>("element", _c2py_doc_member_138),
   c2py::getsetdef_from_member<&_c2py_cls_7::op, _c2py_cls_7>("op", _c2py_doc_member_139),
   c2py::getsetdef_from_member<&_c2py_cls_7::op_imag, _c2py_cls_7>("op_imag", _c2py_doc_member_140),
   {"__dict__", (getter)prop_get_dict_7, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_7> =
   R"DOC(The Hartree term of an element (i, j) of G, i <= j: the Hermitian operators whose expectation values are its real
and imaginary parts (op_imag empty on the diagonal); the element (j, i) is the complex conjugate)DOC"
   + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_7>;
// --------- class _c2py_cls_8 -----------
using _c2py_cls_8                                            = nrgljubljana_interface::correlator_table_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_8>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_8> = "nrgljubljana_interface.solver_core.CorrelatorTableT";

static int synth_constructor_8(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::correlator_table_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_8> *)self)->_c = new _c2py_cls_8{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::correlator_table_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_8> *)self)->_c);
  de("gf", self_c.gf, false);
  de("ops", self_c.ops, false);
  de("correlators", self_c.correlators, false);
  de("hartree", self_c.hartree, false);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_8> = synth_constructor_8;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_8> =
   c2py::replace_tags(R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
gf : {par_0}

ops : {par_1}

correlators : {par_2}

hartree : {par_3}

)DOC",
                      "par",
                      {c2py::python_typename<nrgljubljana_interface::block_sizes_t>(), c2py::python_typename<std::vector<std::string>>(),
                       c2py::python_typename<std::map<std::string, std::vector<nrgljubljana_interface::correlator_entry_t>>>(),
                       c2py::python_typename<std::vector<nrgljubljana_interface::hartree_term_t>>()});
// correlator_structure
static auto const _c2py_fun_0 = c2py::dispatcher_f_kw_t{
   c2py::cmethod([](_c2py_cls_8 const &self, const std::string &name) -> decltype(auto) { return self.correlator_structure(name); }, "self", "name")};

// has_self_energy
static auto const _c2py_fun_1 =
   c2py::dispatcher_f_kw_t{c2py::cmethod([](_c2py_cls_8 const &self) -> decltype(auto) { return self.has_self_energy(); }, "self")};

static const auto _c2py_doc_0 = _c2py_fun_0.doc(R"DOC(
The block structure of a correlator: gf for G, F_l, F_r and I; otherwise the blocks its entries name, in
alphabetical order, each sized by the largest index used in it
)DOC");
static const auto _c2py_doc_1 = _c2py_fun_1.doc(R"DOC(
Whether the table gives G, F_l, F_r and I, and so the self-energy
)DOC");

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_8>[] = {
   {"correlator_structure", (PyCFunction)c2py::pyfkw<_c2py_fun_0>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_0.c_str()},
   {"has_self_energy", (PyCFunction)c2py::pyfkw<_c2py_fun_1>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_1.c_str()},
   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_141 = R"DOC(The block structure of G (and of F_l, F_r, I, Σ))DOC";
constexpr auto _c2py_doc_member_142 = R"DOC(Operators whose expectation values are computed)DOC";
constexpr auto _c2py_doc_member_143 = R"DOC(Correlator -> its entries, ordered by element)DOC";
constexpr auto _c2py_doc_member_144 = R"DOC(The Hartree terms of the elements (i, j), i <= j, of G)DOC";
static PyObject *prop_get_dict_8(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_8> *)self)->_c);
  c2py::pydict dic;
  dic["gf"]          = self_c.gf;
  dic["ops"]         = self_c.ops;
  dic["correlators"] = self_c.correlators;
  dic["hartree"]     = self_c.hartree;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_8>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_8::gf, _c2py_cls_8>("gf", _c2py_doc_member_141),
   c2py::getsetdef_from_member<&_c2py_cls_8::ops, _c2py_cls_8>("ops", _c2py_doc_member_142),
   c2py::getsetdef_from_member<&_c2py_cls_8::correlators, _c2py_cls_8>("correlators", _c2py_doc_member_143),
   c2py::getsetdef_from_member<&_c2py_cls_8::hartree, _c2py_cls_8>("hartree", _c2py_doc_member_144),
   {"__dict__", (getter)prop_get_dict_8, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_8> =
   R"DOC(The correlators and expectation values a solve can compute)DOC" + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_8>;
// --------- class _c2py_cls_9 -----------
using _c2py_cls_9                                            = nrgljubljana_interface::twist_chain_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_9>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_9> = "nrgljubljana_interface.solver_core.TwistChainT";

static int synth_constructor_9(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::twist_chain_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_9> *)self)->_c = new _c2py_cls_9{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError, ("Error in constructing nrgljubljana_interface::twist_chain_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_9> *)self)->_c);
  de("chain", self_c.chain, true);
  de("modes", self_c.modes, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_9> = synth_constructor_9;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_9> =
   c2py::replace_tags(R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
chain : {par_0}, default={}

modes : {par_1}, default={}

)DOC",
                      "par",
                      {c2py::python_typename<nrgljubljana_interface::nrg::wilson_chain_t>(),
                       c2py::python_typename<std::vector<nrgljubljana_interface::models::chain_mode_t>>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_9>[] = {
   {"__write_hdf5__", c2py::tpxx_write_h5<_c2py_cls_9>, METH_VARARGS, "  "},
   {"__getstate__", c2py::getstate_h5<_c2py_cls_9>, METH_NOARGS, ""},
   {"__setstate__", c2py::setstate_h5<_c2py_cls_9>, METH_O, ""},
   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_145 = R"DOC()DOC";
constexpr auto _c2py_doc_member_146 = R"DOC()DOC";
static PyObject *prop_get_dict_9(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_9> *)self)->_c);
  c2py::pydict dic;
  dic["chain"] = self_c.chain;
  dic["modes"] = self_c.modes;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_9>[] = {c2py::getsetdef_from_member<&_c2py_cls_9::chain, _c2py_cls_9>("chain", _c2py_doc_member_145),
                                                        c2py::getsetdef_from_member<&_c2py_cls_9::modes, _c2py_cls_9>("modes", _c2py_doc_member_146),
                                                        {"__dict__", (getter)prop_get_dict_9, nullptr, "", nullptr},
                                                        {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_9> = R"DOC(The Wilson chain of one twist, and the block component of G each of its modes couples to)DOC"
   + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_9>;
// --------- class _c2py_cls_10 -----------
using _c2py_cls_10                                            = nrgljubljana_interface::options_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_10>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_10> = "nrgljubljana_interface.solver_core.OptionsT";

static int synth_constructor_10(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::options_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_10> *)self)->_c = new _c2py_cls_10{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError, ("Error in constructing nrgljubljana_interface::options_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_10> *)self)->_c);
  de("fdm", self_c.fdm, true);
  de("correlators", self_c.correlators, true);
  de("broaden", self_c.broaden, true);
  de("keep_bins", self_c.keep_bins, true);
  de("energies", self_c.energies, true);
  de("z", self_c.z, true);
  de("keep_workdir", self_c.keep_workdir, true);
  de("symmetrize_spectra", self_c.symmetrize_spectra, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_10> = synth_constructor_10;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_10> =
   c2py::replace_tags(R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
fdm : {par_0}, default=true

correlators : {par_1}, default={}

broaden : {par_2}, default=true

keep_bins : {par_3}, default=true

energies : {par_4}, default=0

z : {par_5}, default={}

keep_workdir : {par_6}, default=false

symmetrize_spectra : {par_7}, default=false

)DOC",
                      "par",
                      {c2py::python_typename<bool>(), c2py::python_typename<std::optional<std::vector<std::string>>>(), c2py::python_typename<bool>(),
                       c2py::python_typename<bool>(), c2py::python_typename<long>(), c2py::python_typename<std::vector<double>>(),
                       c2py::python_typename<bool>(), c2py::python_typename<bool>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_10>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_147 = R"DOC(Run the FDM sweep after the forward sweep (FDM expectation values, thermodynamics and spectra))DOC";
constexpr auto _c2py_doc_member_148 = R"DOC(Correlators to compute (G, F_l, F_r, I, chi_SS, ...: names from the correlator table).
Unset: all the model provides if fdm, none otherwise. Empty: none.)DOC";
constexpr auto _c2py_doc_member_149 = R"DOC(Broaden the selected spectra in the solve; without it the result holds only the bins)DOC";
constexpr auto _c2py_doc_member_150 = R"DOC(Keep the raw spectral bins in the result; required if not broaden)DOC";
constexpr auto _c2py_doc_member_151 = R"DOC(Lowest levels per NRG step returned in the energy flow; 0 for none)DOC";
constexpr auto _c2py_doc_member_152 = R"DOC(Twist values in (0, 1] to solve; empty for i/Nz, i = 1..Nz)DOC";
constexpr auto _c2py_doc_member_153 = R"DOC(Keep the working directory after the solve)DOC";
constexpr auto _c2py_doc_member_154 =
   R"DOC(Take the Hermitian part (ρ + ρ†)/2 of the spectral matrices of G and I before the Kramers-Kronig transform. It
removes the departure from Hermiticity that FDM leaves in a truncated solve (see
solve_params_t::spectral_hermiticity_tolerance): each such term then counts half at the energy of either kept
state, an assignment no more exact than FDM's own, but with the symmetry of the exact spectral matrix. The
deviation the result records is the one before it.)DOC";
static PyObject *prop_get_dict_10(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_10> *)self)->_c);
  c2py::pydict dic;
  dic["fdm"]                = self_c.fdm;
  dic["correlators"]        = self_c.correlators;
  dic["broaden"]            = self_c.broaden;
  dic["keep_bins"]          = self_c.keep_bins;
  dic["energies"]           = self_c.energies;
  dic["z"]                  = self_c.z;
  dic["keep_workdir"]       = self_c.keep_workdir;
  dic["symmetrize_spectra"] = self_c.symmetrize_spectra;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_10>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_10::fdm, _c2py_cls_10>("fdm", _c2py_doc_member_147),
   c2py::getsetdef_from_member<&_c2py_cls_10::correlators, _c2py_cls_10>("correlators", _c2py_doc_member_148),
   c2py::getsetdef_from_member<&_c2py_cls_10::broaden, _c2py_cls_10>("broaden", _c2py_doc_member_149),
   c2py::getsetdef_from_member<&_c2py_cls_10::keep_bins, _c2py_cls_10>("keep_bins", _c2py_doc_member_150),
   c2py::getsetdef_from_member<&_c2py_cls_10::energies, _c2py_cls_10>("energies", _c2py_doc_member_151),
   c2py::getsetdef_from_member<&_c2py_cls_10::z, _c2py_cls_10>("z", _c2py_doc_member_152),
   c2py::getsetdef_from_member<&_c2py_cls_10::keep_workdir, _c2py_cls_10>("keep_workdir", _c2py_doc_member_153),
   c2py::getsetdef_from_member<&_c2py_cls_10::symmetrize_spectra, _c2py_cls_10>("symmetrize_spectra", _c2py_doc_member_154),
   {"__dict__", (getter)prop_get_dict_10, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_10> = R"DOC(Options of a solve: what NRG Ljubljana computes and what the solver returns)DOC"
   + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_10>;
// --------- class _c2py_cls_11 -----------
using _c2py_cls_11                                            = nrgljubljana_interface::nrg::step_table_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_11>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_11> = "nrgljubljana_interface.solver_core.StepTableT";

static int synth_constructor_11(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::nrg::step_table_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_11> *)self)->_c = new _c2py_cls_11{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::nrg::step_table_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_11> *)self)->_c);
  de("columns", self_c.columns, false);
  de("values", self_c.values, false);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_11> = synth_constructor_11;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_11> = c2py::replace_tags(
   R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
columns : {par_0}

values : {par_1}

)DOC",
   "par",
   {c2py::python_typename<std::vector<std::string>>(),
    c2py::python_typename<nda::basic_array<double, 2, nda::C_layout, 'A', nda::heap_basic<nda::mem::mallocator<nda::mem::AddressSpace::Host>>>>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_11>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_155 = R"DOC(Column names)DOC";
constexpr auto _c2py_doc_member_156 = R"DOC(Values, indexed (step, column))DOC";
static PyObject *prop_get_dict_11(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_11> *)self)->_c);
  c2py::pydict dic;
  dic["columns"] = self_c.columns;
  dic["values"]  = self_c.values;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_11>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_11::columns, _c2py_cls_11>("columns", _c2py_doc_member_155),
   c2py::getsetdef_from_member<&_c2py_cls_11::values, _c2py_cls_11>("values", _c2py_doc_member_156),
   {"__dict__", (getter)prop_get_dict_11, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_11> = R"DOC(A table with one row per NRG step (custom, td): column names and values)DOC"
   + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_11>;
// --------- class _c2py_cls_12 -----------
using _c2py_cls_12                                            = nrgljubljana_interface::nrg::energy_level_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_12>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_12> = "nrgljubljana_interface.solver_core.EnergyLevelT";

static int synth_constructor_12(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::nrg::energy_level_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_12> *)self)->_c = new _c2py_cls_12{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::nrg::energy_level_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_12> *)self)->_c);
  de("energy", self_c.energy, true);
  de("subspaces", self_c.subspaces, false);
  de("degeneracy", self_c.degeneracy, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_12> = synth_constructor_12;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_12> =
   c2py::replace_tags(R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
subspaces : {par_0}

energy : {par_1}, default=0

degeneracy : {par_2}, default=0

)DOC",
                      "par",
                      {c2py::python_typename<std::vector<std::vector<int>>>(), c2py::python_typename<double>(), c2py::python_typename<long>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_12>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_157 = R"DOC(Energy of the group)DOC";
constexpr auto _c2py_doc_member_158 = R"DOC(Quantum numbers of each invariant subspace in the group)DOC";
constexpr auto _c2py_doc_member_159 = R"DOC(Total number of states, including multiplicity)DOC";
static PyObject *prop_get_dict_12(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_12> *)self)->_c);
  c2py::pydict dic;
  dic["energy"]     = self_c.energy;
  dic["subspaces"]  = self_c.subspaces;
  dic["degeneracy"] = self_c.degeneracy;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_12>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_12::energy, _c2py_cls_12>("energy", _c2py_doc_member_157),
   c2py::getsetdef_from_member<&_c2py_cls_12::subspaces, _c2py_cls_12>("subspaces", _c2py_doc_member_158),
   c2py::getsetdef_from_member<&_c2py_cls_12::degeneracy, _c2py_cls_12>("degeneracy", _c2py_doc_member_159),
   {"__dict__", (getter)prop_get_dict_12, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_12> =
   R"DOC(A group of degenerate levels of one NRG step, as in annotated.dat)DOC" + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_12>;
// --------- class _c2py_cls_13 -----------
using _c2py_cls_13                                            = nrgljubljana_interface::nrg::spectrum_bins_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_13>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_13> = "nrgljubljana_interface.solver_core.SpectrumBinsT";

static int synth_constructor_13(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::nrg::spectrum_bins_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_13> *)self)->_c = new _c2py_cls_13{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::nrg::spectrum_bins_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_13> *)self)->_c);
  de("frequency", self_c.frequency, false);
  de("weight", self_c.weight, false);
  de("weight_imag", self_c.weight_imag, false);
  de("is_complex", self_c.is_complex, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_13> = synth_constructor_13;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_13> =
   c2py::replace_tags(R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
frequency : {par_0}

weight : {par_1}

weight_imag : {par_2}

is_complex : {par_3}, default=false

)DOC",
                      "par",
                      {c2py::python_typename<std::vector<double>>(), c2py::python_typename<std::vector<double>>(),
                       c2py::python_typename<std::vector<double>>(), c2py::python_typename<bool>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_13>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_160 = R"DOC(Frequency of each bin)DOC";
constexpr auto _c2py_doc_member_161 = R"DOC(Weight of each bin (its real part for a complex spectrum))DOC";
constexpr auto _c2py_doc_member_162 = R"DOC(Imaginary part of each weight; empty unless is_complex)DOC";
constexpr auto _c2py_doc_member_163 = R"DOC(Whether the spectrum is complex)DOC";
static PyObject *prop_get_dict_13(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_13> *)self)->_c);
  c2py::pydict dic;
  dic["frequency"]   = self_c.frequency;
  dic["weight"]      = self_c.weight;
  dic["weight_imag"] = self_c.weight_imag;
  dic["is_complex"]  = self_c.is_complex;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_13>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_13::frequency, _c2py_cls_13>("frequency", _c2py_doc_member_160),
   c2py::getsetdef_from_member<&_c2py_cls_13::weight, _c2py_cls_13>("weight", _c2py_doc_member_161),
   c2py::getsetdef_from_member<&_c2py_cls_13::weight_imag, _c2py_cls_13>("weight_imag", _c2py_doc_member_162),
   c2py::getsetdef_from_member<&_c2py_cls_13::is_complex, _c2py_cls_13>("is_complex", _c2py_doc_member_163),
   {"__dict__", (getter)prop_get_dict_13, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_13> = R"DOC(Spectral bins (frequency, weight) of one correlator, in file order.
For a complex spectrum, weight holds the real part and weight_imag the imaginary part of each weight.)DOC"
   + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_13>;
// --------- class _c2py_cls_14 -----------
using _c2py_cls_14                                            = nrgljubljana_interface::twist_result_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_14>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_14> = "nrgljubljana_interface.solver_core.TwistResultT";

static int synth_constructor_14(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::twist_result_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_14> *)self)->_c = new _c2py_cls_14{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::twist_result_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_14> *)self)->_c);
  de("z", self_c.z, true);
  de("param", self_c.param, false);
  de("spectra", self_c.spectra, false);
  de("custom", self_c.custom, false);
  de("td", self_c.td, false);
  de("customfdm", self_c.customfdm, false);
  de("tdfdm", self_c.tdfdm, false);
  de("energy_flow", self_c.energy_flow, false);
  de("anomalous_coupling", self_c.anomalous_coupling, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_14> = synth_constructor_14;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_14> = c2py::replace_tags(
   R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
param : {par_0}

spectra : {par_1}

custom : {par_2}

td : {par_3}

customfdm : {par_4}

tdfdm : {par_5}

energy_flow : {par_6}

z : {par_7}, default=1

anomalous_coupling : {par_8}, default=0

)DOC",
   "par",
   {c2py::python_typename<std::string>(), c2py::python_typename<std::map<std::string, nrgljubljana_interface::nrg::spectrum_bins_t>>(),
    c2py::python_typename<nrgljubljana_interface::nrg::step_table_t>(), c2py::python_typename<nrgljubljana_interface::nrg::step_table_t>(),
    c2py::python_typename<std::map<std::string, double>>(), c2py::python_typename<std::map<std::string, double>>(),
    c2py::python_typename<nrgljubljana_interface::nrg::energy_flow_t>(), c2py::python_typename<double>(), c2py::python_typename<double>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_14>[] = {
   {"__write_hdf5__", c2py::tpxx_write_h5<_c2py_cls_14>, METH_VARARGS, "  "},
   {"__getstate__", c2py::getstate_h5<_c2py_cls_14>, METH_NOARGS, ""},
   {"__setstate__", c2py::setstate_h5<_c2py_cls_14>, METH_O, ""},
   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_164 = R"DOC(Twist value)DOC";
constexpr auto _c2py_doc_member_165 = R"DOC(The rendered NRG Ljubljana parameter file)DOC";
constexpr auto _c2py_doc_member_166 = R"DOC(Spectral bins of each NRG correlator)DOC";
constexpr auto _c2py_doc_member_167 = R"DOC(Expectation values per NRG step (custom))DOC";
constexpr auto _c2py_doc_member_168 = R"DOC(Thermodynamics per NRG step (td))DOC";
constexpr auto _c2py_doc_member_169 = R"DOC(FDM expectation values (customfdm))DOC";
constexpr auto _c2py_doc_member_170 = R"DOC(FDM thermodynamics (tdfdm))DOC";
constexpr auto _c2py_doc_member_171 = R"DOC(Lowest levels of each NRG step (empty unless options.energies > 0))DOC";
constexpr auto _c2py_doc_member_172 =
   R"DOC(The particle-hole part of the chain's impurity coupling V that the chain leaves out, relative to the largest
element of V (a chain in the nambu gauge; 0 for the others))DOC";
static PyObject *prop_get_dict_14(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_14> *)self)->_c);
  c2py::pydict dic;
  dic["z"]                  = self_c.z;
  dic["param"]              = self_c.param;
  dic["spectra"]            = self_c.spectra;
  dic["custom"]             = self_c.custom;
  dic["td"]                 = self_c.td;
  dic["customfdm"]          = self_c.customfdm;
  dic["tdfdm"]              = self_c.tdfdm;
  dic["energy_flow"]        = self_c.energy_flow;
  dic["anomalous_coupling"] = self_c.anomalous_coupling;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_14>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_14::z, _c2py_cls_14>("z", _c2py_doc_member_164),
   c2py::getsetdef_from_member<&_c2py_cls_14::param, _c2py_cls_14>("param", _c2py_doc_member_165),
   c2py::getsetdef_from_member<&_c2py_cls_14::spectra, _c2py_cls_14>("spectra", _c2py_doc_member_166),
   c2py::getsetdef_from_member<&_c2py_cls_14::custom, _c2py_cls_14>("custom", _c2py_doc_member_167),
   c2py::getsetdef_from_member<&_c2py_cls_14::td, _c2py_cls_14>("td", _c2py_doc_member_168),
   c2py::getsetdef_from_member<&_c2py_cls_14::customfdm, _c2py_cls_14>("customfdm", _c2py_doc_member_169),
   c2py::getsetdef_from_member<&_c2py_cls_14::tdfdm, _c2py_cls_14>("tdfdm", _c2py_doc_member_170),
   c2py::getsetdef_from_member<&_c2py_cls_14::energy_flow, _c2py_cls_14>("energy_flow", _c2py_doc_member_171),
   c2py::getsetdef_from_member<&_c2py_cls_14::anomalous_coupling, _c2py_cls_14>("anomalous_coupling", _c2py_doc_member_172),
   {"__dict__", (getter)prop_get_dict_14, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_14> = R"DOC(Raw data of one twist)DOC" + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_14>;
// --------- class _c2py_cls_15 -----------
using _c2py_cls_15                                            = nrgljubljana_interface::result_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_15>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_15> = "nrgljubljana_interface.solver_core.ResultT";

static int synth_constructor_15(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::result_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_15> *)self)->_c = new _c2py_cls_15{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError, ("Error in constructing nrgljubljana_interface::result_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_15> *)self)->_c);
  de("options", self_c.options, false);
  de("solve_params", self_c.solve_params, false);
  de("nrg_params", self_c.nrg_params, false);
  de("model", self_c.model, false);
  de("symtype", self_c.symtype, false);
  de("correlator_table", self_c.correlator_table, false);
  de("nrg_revision", self_c.nrg_revision, false);
  de("mesh", self_c.mesh, false);
  de("z", self_c.z, false);
  de("complete_z_average", self_c.complete_z_average, true);
  de("twists", self_c.twists, false);
  de("Gamma_projected_points", self_c.Gamma_projected_points, true);
  de("Gamma_largest_violation", self_c.Gamma_largest_violation, true);
  de("Gamma_symmetry_deviation", self_c.Gamma_symmetry_deviation, true);
  de("h_loc_symmetry_deviation", self_c.h_loc_symmetry_deviation, true);
  de("spectral_hermiticity_deviation", self_c.spectral_hermiticity_deviation, true);
  de("expv", self_c.expv, false);
  de("tdfdm", self_c.tdfdm, false);
  de("processed", self_c.processed, false);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_15> = synth_constructor_15;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_15> = c2py::replace_tags(
   R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
options : {par_0}

solve_params : {par_1}

nrg_params : {par_2}

model : {par_3}

symtype : {par_4}

correlator_table : {par_5}

nrg_revision : {par_6}

mesh : {par_7}

z : {par_8}

twists : {par_9}

expv : {par_10}

tdfdm : {par_11}

processed : {par_12}

complete_z_average : {par_13}, default=false

Gamma_projected_points : {par_14}, default=0

Gamma_largest_violation : {par_15}, default=0

Gamma_symmetry_deviation : {par_16}, default=0

h_loc_symmetry_deviation : {par_17}, default=0

spectral_hermiticity_deviation : {par_18}, default=0

)DOC",
   "par",
   {c2py::python_typename<nrgljubljana_interface::options_t>(), c2py::python_typename<nrgljubljana_interface::solve_params_t>(),
    c2py::python_typename<nrgljubljana_interface::nrg_params_t>(), c2py::python_typename<std::string>(), c2py::python_typename<std::string>(),
    c2py::python_typename<nrgljubljana_interface::correlator_table_t>(), c2py::python_typename<std::string>(),
    c2py::python_typename<triqs::mesh::refreq_log>(), c2py::python_typename<std::vector<double>>(),
    c2py::python_typename<std::vector<nrgljubljana_interface::twist_result_t>>(), c2py::python_typename<std::map<std::string, double>>(),
    c2py::python_typename<std::map<std::string, double>>(), c2py::python_typename<std::map<std::string, nrgljubljana_interface::g_w_t>>(),
    c2py::python_typename<bool>(), c2py::python_typename<long>(), c2py::python_typename<double>(), c2py::python_typename<double>(),
    c2py::python_typename<double>(), c2py::python_typename<double>()});
// without_bins
static auto const _c2py_fun_2 =
   c2py::dispatcher_f_kw_t{c2py::cmethod([](_c2py_cls_15 const &self) -> decltype(auto) { return self.without_bins(); }, "self")};

static const auto _c2py_doc_2 = _c2py_fun_2.doc(R"DOC(
A copy without the raw spectral bins: smaller in HDF5, but cannot be broadened again
)DOC");

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_15>[] = {
   {"without_bins", (PyCFunction)c2py::pyfkw<_c2py_fun_2>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_2.c_str()},
   {"__write_hdf5__", c2py::tpxx_write_h5<_c2py_cls_15>, METH_VARARGS, "  "},
   {"__getstate__", c2py::getstate_h5<_c2py_cls_15>, METH_NOARGS, ""},
   {"__setstate__", c2py::setstate_h5<_c2py_cls_15>, METH_O, ""},
   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_173 = R"DOC(Options of the solve)DOC";
constexpr auto _c2py_doc_member_174 = R"DOC(Solve parameters, as given)DOC";
constexpr auto _c2py_doc_member_175 = R"DOC(NRG parameters, as given (the values used for each twist are in its parameter file))DOC";
constexpr auto _c2py_doc_member_176 = R"DOC(Model, as given at construction)DOC";
constexpr auto _c2py_doc_member_177 = R"DOC(Symmetry type)DOC";
constexpr auto _c2py_doc_member_178 = R"DOC(The correlators the model provides: of the processed Green's functions, and of broaden)DOC";
constexpr auto _c2py_doc_member_179 = R"DOC(NRG Ljubljana source revision)DOC";
constexpr auto _c2py_doc_member_180 = R"DOC(The solver mesh: of processed, and the default of broaden)DOC";
constexpr auto _c2py_doc_member_181 = R"DOC(Twist values solved)DOC";
constexpr auto _c2py_doc_member_182 = R"DOC(Whether z is the full set i/Nz)DOC";
constexpr auto _c2py_doc_member_183 = R"DOC(Raw data of each twist)DOC";
constexpr auto _c2py_doc_member_184 =
   R"DOC(The points (block, frequency) at which an eigenvalue of Γ was raised to the floor, and the largest amount)DOC";
constexpr auto _c2py_doc_member_185 = R"DOC()DOC";
constexpr auto _c2py_doc_member_186 =
   R"DOC(The largest deviation of Γ from the symmetry of the symmetry type, relative to the largest element of Γ in its
block; below symmetry_tolerance the chains are made of the symmetric part)DOC";
constexpr auto _c2py_doc_member_187 =
   R"DOC(The largest deviation of h_loc from Hermiticity and the symmetry of the symmetry type, relative to the largest
element of its block; below symmetry_tolerance the Hamiltonian has the symmetric part)DOC";
constexpr auto _c2py_doc_member_188 =
   R"DOC(The largest departure of the spectral matrices of G and I from Hermiticity, max |ρ_ij(ω) - conj ρ_ji(ω)| / 2
over the blocks, elements and frequencies, relative to the largest |ρ_ij(ω)| (an artifact of FDM, see
solve_params_t::spectral_hermiticity_tolerance); measured before symmetrize_spectra, 0 for blocks of one element)DOC";
constexpr auto _c2py_doc_member_189 = R"DOC(FDM expectation values, averaged over the twists)DOC";
constexpr auto _c2py_doc_member_190 = R"DOC(FDM thermodynamics, averaged over the twists)DOC";
constexpr auto _c2py_doc_member_191 = R"DOC(Green's function of each broadened correlator (and Sigma, SigmaHartree) on the solver mesh)DOC";
static PyObject *prop_get_dict_15(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_15> *)self)->_c);
  c2py::pydict dic;
  dic["options"]                        = self_c.options;
  dic["solve_params"]                   = self_c.solve_params;
  dic["nrg_params"]                     = self_c.nrg_params;
  dic["model"]                          = self_c.model;
  dic["symtype"]                        = self_c.symtype;
  dic["correlator_table"]               = self_c.correlator_table;
  dic["nrg_revision"]                   = self_c.nrg_revision;
  dic["mesh"]                           = self_c.mesh;
  dic["z"]                              = self_c.z;
  dic["complete_z_average"]             = self_c.complete_z_average;
  dic["twists"]                         = self_c.twists;
  dic["Gamma_projected_points"]         = self_c.Gamma_projected_points;
  dic["Gamma_largest_violation"]        = self_c.Gamma_largest_violation;
  dic["Gamma_symmetry_deviation"]       = self_c.Gamma_symmetry_deviation;
  dic["h_loc_symmetry_deviation"]       = self_c.h_loc_symmetry_deviation;
  dic["spectral_hermiticity_deviation"] = self_c.spectral_hermiticity_deviation;
  dic["expv"]                           = self_c.expv;
  dic["tdfdm"]                          = self_c.tdfdm;
  dic["processed"]                      = self_c.processed;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_15>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_15::options, _c2py_cls_15>("options", _c2py_doc_member_173),
   c2py::getsetdef_from_member<&_c2py_cls_15::solve_params, _c2py_cls_15>("solve_params", _c2py_doc_member_174),
   c2py::getsetdef_from_member<&_c2py_cls_15::nrg_params, _c2py_cls_15>("nrg_params", _c2py_doc_member_175),
   c2py::getsetdef_from_member<&_c2py_cls_15::model, _c2py_cls_15>("model", _c2py_doc_member_176),
   c2py::getsetdef_from_member<&_c2py_cls_15::symtype, _c2py_cls_15>("symtype", _c2py_doc_member_177),
   c2py::getsetdef_from_member<&_c2py_cls_15::correlator_table, _c2py_cls_15>("correlator_table", _c2py_doc_member_178),
   c2py::getsetdef_from_member<&_c2py_cls_15::nrg_revision, _c2py_cls_15>("nrg_revision", _c2py_doc_member_179),
   c2py::getsetdef_from_member<&_c2py_cls_15::mesh, _c2py_cls_15>("mesh", _c2py_doc_member_180),
   c2py::getsetdef_from_member<&_c2py_cls_15::z, _c2py_cls_15>("z", _c2py_doc_member_181),
   c2py::getsetdef_from_member<&_c2py_cls_15::complete_z_average, _c2py_cls_15>("complete_z_average", _c2py_doc_member_182),
   c2py::getsetdef_from_member<&_c2py_cls_15::twists, _c2py_cls_15>("twists", _c2py_doc_member_183),
   c2py::getsetdef_from_member<&_c2py_cls_15::Gamma_projected_points, _c2py_cls_15>("Gamma_projected_points", _c2py_doc_member_184),
   c2py::getsetdef_from_member<&_c2py_cls_15::Gamma_largest_violation, _c2py_cls_15>("Gamma_largest_violation", _c2py_doc_member_185),
   c2py::getsetdef_from_member<&_c2py_cls_15::Gamma_symmetry_deviation, _c2py_cls_15>("Gamma_symmetry_deviation", _c2py_doc_member_186),
   c2py::getsetdef_from_member<&_c2py_cls_15::h_loc_symmetry_deviation, _c2py_cls_15>("h_loc_symmetry_deviation", _c2py_doc_member_187),
   c2py::getsetdef_from_member<&_c2py_cls_15::spectral_hermiticity_deviation, _c2py_cls_15>("spectral_hermiticity_deviation", _c2py_doc_member_188),
   c2py::getsetdef_from_member<&_c2py_cls_15::expv, _c2py_cls_15>("expv", _c2py_doc_member_189),
   c2py::getsetdef_from_member<&_c2py_cls_15::tdfdm, _c2py_cls_15>("tdfdm", _c2py_doc_member_190),
   c2py::getsetdef_from_member<&_c2py_cls_15::processed, _c2py_cls_15>("processed", _c2py_doc_member_191),
   {"__dict__", (getter)prop_get_dict_15, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_15> =
   R"DOC(The result of a solve: what was solved, the raw data of each twist, their averages and the Green's functions)DOC"
   + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_15>;
// --------- class _c2py_cls_16 -----------
using _c2py_cls_16                                            = nrgljubljana_interface::broadening_params_t;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_16>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_16> = "nrgljubljana_interface.solver_core.BroadeningParamsT";

static int synth_constructor_16(PyObject *self, PyObject *args, PyObject *kwargs) {
  if (args and PyTuple_Check(args) and (PyTuple_Size(args) > 0)) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::broadening_params_t.\nNo positional arguments allowed. Use keywords arguments"));
    return -1;
  }
  c2py::pydict_extractor de{kwargs};
  try {
    ((c2py::wrap<_c2py_cls_16> *)self)->_c = new _c2py_cls_16{};
  } catch (std::exception const &e) {
    PyErr_SetString(PyExc_RuntimeError,
                    ("Error in constructing nrgljubljana_interface::broadening_params_t from a Python dict.\n   "s + e.what()).c_str());
    return -1;
  }
  auto &self_c = *(((c2py::wrap<_c2py_cls_16> *)self)->_c);
  de("alpha", self_c.alpha, true);
  de("gamma", self_c.gamma, true);
  de("omega0_ratio", self_c.omega0_ratio, true);
  return de.check();
}

template <> constexpr initproc c2py::tp_init<_c2py_cls_16> = synth_constructor_16;

template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_16> = c2py::replace_tags(
   R"DOC(Synthesized constructor with the following keyword arguments:

Parameters
----------
alpha : {par_0}, default={}

gamma : {par_1}, default={}

omega0_ratio : {par_2}, default=1e-9

)DOC",
   "par", {c2py::python_typename<std::optional<double>>(), c2py::python_typename<std::optional<double>>(), c2py::python_typename<double>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_16>[] = {

   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_192 = R"DOC(Width of the log-Gaussian kernel; unset: alpha of the solve)DOC";
constexpr auto _c2py_doc_member_193 = R"DOC(Width of the final derivative-of-Fermi pass, in units of T; unset: gamma of the solve)DOC";
constexpr auto _c2py_doc_member_194 = R"DOC(omega0 = omega0_ratio * T)DOC";
static PyObject *prop_get_dict_16(PyObject *self, void *) {
  auto &self_c = *(((c2py::wrap<_c2py_cls_16> *)self)->_c);
  c2py::pydict dic;
  dic["alpha"]        = self_c.alpha;
  dic["gamma"]        = self_c.gamma;
  dic["omega0_ratio"] = self_c.omega0_ratio;
  return dic.new_ref();
}

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_16>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_16::alpha, _c2py_cls_16>("alpha", _c2py_doc_member_192),
   c2py::getsetdef_from_member<&_c2py_cls_16::gamma, _c2py_cls_16>("gamma", _c2py_doc_member_193),
   c2py::getsetdef_from_member<&_c2py_cls_16::omega0_ratio, _c2py_cls_16>("omega0_ratio", _c2py_doc_member_194),
   {"__dict__", (getter)prop_get_dict_16, nullptr, "", nullptr},
   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_16> =
   R"DOC(Parameters of a broadening of stored bins; T is that of the solve)DOC" + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_16>;
// --------- class _c2py_cls_17 -----------
using _c2py_cls_17                                            = nrgljubljana_interface::solver_core;
template <> constexpr bool c2py::is_wrapped<_c2py_cls_17>     = true;
template <> inline constexpr auto c2py::tp_name<_c2py_cls_17> = "nrgljubljana_interface.solver_core.SolverCore";
static const auto _c2py_init_0 =
   c2py::dispatcher_c_kw_t{c2py::c_constructor<_c2py_cls_17, nrgljubljana_interface::constr_params_t, bool>("cp", "mpi"_a = true)};
template <> constexpr initproc c2py::tp_init<_c2py_cls_17> = c2py::pyfkw_constructor<_c2py_init_0>;
template <>
const std::string c2py::tp_ctor_doc<_c2py_cls_17> =
   _c2py_init_0.doc(R"DOC(
Construct an NRGLjubljana_interface solver.

The model is found as constr_params_t::model says, and NRG Ljubljana describes it (on rank 0, which
broadcasts the result): its impurity orbitals and the symmetry type give the block structure.

Parameters
----------
cp : {par_0}
   Construction parameters.
mpi : {par_1}
   Solve on MPI_COMM_WORLD, splitting the twists over its ranks. If false, the solver makes no MPI
   calls and solves all twists itself, so that independent solvers can run on different ranks.
)DOC",
                    {{c2py::python_typename<nrgljubljana_interface::constr_params_t>()}, {c2py::python_typename<bool>()}});
// be_quiet
static auto const _c2py_fun_3 = c2py::dispatcher_f_kw_t{c2py::cmethod([](_c2py_cls_17 &self) -> decltype(auto) { return self.be_quiet(); }, "self")};

// broaden
static auto const _c2py_fun_4 = c2py::dispatcher_f_kw_t{
   c2py::cmethod([](_c2py_cls_17 &self, const std::string &correlator,
                    const nrgljubljana_interface::broadening_params_t &b) -> decltype(auto) { return self.broaden(correlator, b); },
                 "self", "correlator", "b"_a = nrgljubljana_interface::broadening_params_t{})};

// chain_modes
static auto const _c2py_fun_5 =
   c2py::dispatcher_f_kw_t{c2py::cmethod([](_c2py_cls_17 const &self) -> decltype(auto) { return self.chain_modes(); }, "self")};

// components
static auto const _c2py_fun_6 =
   c2py::dispatcher_f_kw_t{c2py::cmethod([](_c2py_cls_17 const &self) -> decltype(auto) { return self.components(); }, "self")};

// create_tempdir
static auto const _c2py_fun_7 = c2py::dispatcher_f_kw_t{c2py::cmethod(
   [](_c2py_cls_17 &self, const std::string &tempdir_) -> decltype(auto) { return self.create_tempdir(tempdir_); }, "self", "tempdir_")};

// degeneracy
static auto const _c2py_fun_8 =
   c2py::dispatcher_f_kw_t{c2py::cmethod([](_c2py_cls_17 const &self) -> decltype(auto) { return self.degeneracy(); }, "self")};

// discretize
static auto const _c2py_fun_9 = c2py::dispatcher_f_kw_t{
   c2py::cmethod([](_c2py_cls_17 &self, const nrgljubljana_interface::solve_params_t &solve_params,
                    const nrgljubljana_interface::options_t &options) -> decltype(auto) { return self.discretize(solve_params, options); },
                 "self", "solve_params", "options"_a = nrgljubljana_interface::options_t{})};

// holes
static auto const _c2py_fun_10 =
   c2py::dispatcher_f_kw_t{c2py::cmethod([](_c2py_cls_17 const &self) -> decltype(auto) { return self.holes(); }, "self")};

// last_result
static auto const _c2py_fun_11 =
   c2py::dispatcher_f_kw_t{c2py::cmethod([](_c2py_cls_17 const &self) -> decltype(auto) { return self.last_result_copy(); }, "self")};

// process
static auto const _c2py_fun_12 = c2py::dispatcher_f_kw_t{
   c2py::cmethod([](_c2py_cls_17 &self, const std::vector<nrgljubljana_interface::twist_result_t> &results,
                    const nrgljubljana_interface::solve_params_t &solve_params,
                    const nrgljubljana_interface::options_t &options) -> decltype(auto) { return self.process(results, solve_params, options); },
                 "self", "results", "solve_params", "options"_a = nrgljubljana_interface::options_t{})};

// set_nrg_params
static auto const _c2py_fun_13 = c2py::dispatcher_f_kw_t{c2py::cmethod(
   [](_c2py_cls_17 &self, const nrgljubljana_interface::nrg_params_t &nrg_params) -> decltype(auto) { return self.set_nrg_params(nrg_params); },
   "self", "nrg_params")};

// set_params
static auto const _c2py_fun_14 =
   c2py::dispatcher_f_kw_t{c2py::cmethod([](_c2py_cls_17 &self) -> decltype(auto) { return self.set_params(); }, "self")};

// set_verbosity
static auto const _c2py_fun_15 =
   c2py::dispatcher_f_kw_t{c2py::cmethod([](_c2py_cls_17 &self, bool v) -> decltype(auto) { return self.set_verbosity(v); }, "self", "v")};

// solve
static auto const _c2py_fun_16 = c2py::dispatcher_f_kw_t{
   c2py::cmethod(
      [](_c2py_cls_17 &self, const nrgljubljana_interface::solve_params_t &solve_params) -> decltype(auto) { return self.solve(solve_params); },
      "self", "solve_params"),
   c2py::cmethod([](_c2py_cls_17 &self, const nrgljubljana_interface::solve_params_t &solve_params,
                    const nrgljubljana_interface::options_t &options) -> decltype(auto) { return self.solve(solve_params, options); },
                 "self", "solve_params", "options")};

// solve_chain
static auto const _c2py_fun_17 = c2py::dispatcher_f_kw_t{c2py::cmethod(
   [](_c2py_cls_17 &self, const nrgljubljana_interface::twist_chain_t &chain, const nrgljubljana_interface::solve_params_t &solve_params,
      const nrgljubljana_interface::options_t &options) -> decltype(auto) { return self.solve_chain(chain, solve_params, options); },
   "self", "chain", "solve_params", "options"_a = nrgljubljana_interface::options_t{})};

static const auto _c2py_doc_3 = _c2py_fun_3.doc(R"DOC(
Suppress verbose output from the NRG solver.
)DOC");
static const auto _c2py_doc_4 =
   _c2py_fun_4.doc(R"DOC(
Broaden the bins of a correlator of the last result again, on the solver mesh, and update the solver.

As broaden(last_result(), correlator, b), and the new Green's function is stored in the solver: it
replaces the correlator in last_result().processed and in its container (G_w for "G", F_l_w for "F_l", ...),
and the spectral density of that container is recomputed (A_w from G_w, B_l_w from F_l_w, ...). All other
containers are unchanged; in particular Sigma_w still comes from the broadening of the solve.

Parameters
----------
correlator : {par_0}
   A correlator of the model.
b : {par_1}
   Broadening parameters; unset ones are those of the solve.

Returns
-------
{ret_0}
   The Green's function of the correlator.
)DOC",
                   {{c2py::python_typename<const std::string &>()}, {c2py::python_typename<const nrgljubljana_interface::broadening_params_t &>()}},
                   {c2py::python_typename<nrgljubljana_interface::g_w_t>()});
static const auto _c2py_doc_5 = _c2py_fun_5.doc(R"DOC(
The block component of G each mode of the chain couples to
)DOC");
static const auto _c2py_doc_6 = _c2py_fun_6.doc(R"DOC(
The components of each block, in the order of its rows and columns.

Each as (orbital, spin, kind): the orbital as the operator names label it (d, a, d1, ...), the spin up,
dn, or both for a block that stands for both spins (degeneracy 2), and the kind particle, or hole for the
creation-operator part of a Nambu spinor (d↓†). For example SIAM in SPSU2: {'nambu': [('d', 'up', 'particle'),
('d', 'dn', 'hole')]}.
)DOC");
static const auto _c2py_doc_7 = _c2py_fun_7.doc(R"DOC(
Create a temporary working directory.

Parameters
----------
tempdir_ : {par_0}
   Base directory in which to create the temporary directory; empty for $NRG_TEMPDIR if set,
   else the current directory.

Returns
-------
{ret_0}
   Path to the created temporary directory.
)DOC",
                                                {{c2py::python_typename<const std::string &>()}}, {c2py::python_typename<std::string>()});
static const auto _c2py_doc_8 = _c2py_fun_8.doc(R"DOC(
The degeneracy of each block of G: the number of equivalent copies it stands for (2 for both spins in one block)
)DOC");
static const auto _c2py_doc_9 = _c2py_fun_9.doc(
   R"DOC(
The Wilson chain of each twist, from Delta_w.

Γ of the bath-coupled components of Delta_w (rows and columns of side-coupled orbitals must be zero),
of its part with the symmetry of the symmetry type (SPSU2: spin symmetric; a deviation beyond
symmetry_tolerance is refused), made causal with Gamma_floor, over the modes of the chain (QS, ISO: imp[k];
QSZ: up[k], dn[k]; U1: ud[k], ud[n + k], orbital k spin up and down; SPSU2, SPU1: nambu[k], nambu[n + k], the
particle and the hole of orbital k, discretized in the nambu gauge, the chain in spin modes), discretized for
each z of the options (i/Nz if none are given). Collective over the solver's ranks: rank 0 discretizes and
broadcasts the chains.

Parameters
----------
solve_params : {par_0}
   Parameters of the solve (Lambda, Nz, Tmin, bandrescale, Gamma_floor, ...).
options : {par_1}
   Options of the solve (z).

Returns
-------
{ret_0}
   The chain of each twist, with its modes.
)DOC",
   {{c2py::python_typename<const nrgljubljana_interface::solve_params_t &>()}, {c2py::python_typename<const nrgljubljana_interface::options_t &>()}},
   {c2py::python_typename<std::vector<nrgljubljana_interface::twist_chain_t>>()});
static const auto _c2py_doc_10 = _c2py_fun_10.doc(R"DOC(
The indices of the hole components of each block that has any (the components d↓† of a Nambu block)
)DOC");
static const auto _c2py_doc_11 = _c2py_fun_11.doc(R"DOC(
The result of the last solve (a copy); None before the first solve
)DOC");
static const auto _c2py_doc_12 = _c2py_fun_12.doc(R"DOC(
Process twist results into a result, as solve() does, and fill the result containers.

The twists are those of the results, in their order; the parameters and options decide the
broadening and what is returned. No MPI calls.
)DOC");
static const auto _c2py_doc_13 = _c2py_fun_13.doc(R"DOC(
Adjust the advanced (low-level) NRG parameters.

Parameters
----------
nrg_params : {par_0}
   Low-level NRG parameters.
)DOC",
                                                  {{c2py::python_typename<const nrgljubljana_interface::nrg_params_t &>()}});
static const auto _c2py_doc_14 = _c2py_fun_14.doc(R"DOC(
Establish good defaults for the low-level NRG parameters.
)DOC");
static const auto _c2py_doc_15 = _c2py_fun_15.doc(R"DOC(
Set the verbosity (see also ``be_quiet()``).

Parameters
----------
v : {par_0}
   If true, enable verbose output.
)DOC",
                                                  {{c2py::python_typename<bool>()}});
static const auto _c2py_doc_16 = _c2py_fun_16.doc(
   R"DOC(
[1] Solve the impurity problem.

------

[2] Solve the impurity problem with the given options.

Discretizes Delta_w into the chains of the twists on rank 0 (discretize), solves the twists on the ranks
in a run directory they share (solve_chain), then every rank reads all twists and processes them.

------

Parameters
----------
solve_params : {par_0}
   Parameters specific to the NRGLjubljana run.
options : {par_1}
   What to compute and return.
)DOC",
   {{c2py::python_typename<const nrgljubljana_interface::solve_params_t &>()}, {c2py::python_typename<const nrgljubljana_interface::options_t &>()}});
static const auto _c2py_doc_17 = _c2py_fun_17.doc(R"DOC(
Solve the chain of one twist on the calling rank.

In a new temporary directory: model.m (the model, Hloc from solve_params.h_loc, H assembled),
modeloperators.m, param and chain.dat; then the seed, NRG Ljubljana and the raw results. The parameters and
options are those of solve(); the chain is one of discretize() of this solver. No MPI calls.

Parameters
----------
chain : {par_0}
   The chain of the twist, with its modes.
solve_params : {par_1}
   Parameters of the solve; Lambda and bandrescale must be those of the chain.
options : {par_2}
   Options of the solve.

Returns
-------
{ret_0}
   The raw results of the twist.
)DOC",
                                                  {{c2py::python_typename<const nrgljubljana_interface::twist_chain_t &>()},
                                                   {c2py::python_typename<const nrgljubljana_interface::solve_params_t &>()},
                                                   {c2py::python_typename<const nrgljubljana_interface::options_t &>()}},
                                                  {c2py::python_typename<nrgljubljana_interface::twist_result_t>()});

// ----- Method table ----
template <>
PyMethodDef c2py::tp_methods<_c2py_cls_17>[] = {
   {"be_quiet", (PyCFunction)c2py::pyfkw<_c2py_fun_3>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_3.c_str()},
   {"broaden", (PyCFunction)c2py::pyfkw<_c2py_fun_4>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_4.c_str()},
   {"chain_modes", (PyCFunction)c2py::pyfkw<_c2py_fun_5>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_5.c_str()},
   {"components", (PyCFunction)c2py::pyfkw<_c2py_fun_6>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_6.c_str()},
   {"create_tempdir", (PyCFunction)c2py::pyfkw<_c2py_fun_7>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_7.c_str()},
   {"degeneracy", (PyCFunction)c2py::pyfkw<_c2py_fun_8>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_8.c_str()},
   {"discretize", (PyCFunction)c2py::pyfkw<_c2py_fun_9>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_9.c_str()},
   {"holes", (PyCFunction)c2py::pyfkw<_c2py_fun_10>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_10.c_str()},
   {"last_result", (PyCFunction)c2py::pyfkw<_c2py_fun_11>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_11.c_str()},
   {"process", (PyCFunction)c2py::pyfkw<_c2py_fun_12>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_12.c_str()},
   {"set_nrg_params", (PyCFunction)c2py::pyfkw<_c2py_fun_13>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_13.c_str()},
   {"set_params", (PyCFunction)c2py::pyfkw<_c2py_fun_14>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_14.c_str()},
   {"set_verbosity", (PyCFunction)c2py::pyfkw<_c2py_fun_15>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_15.c_str()},
   {"solve", (PyCFunction)c2py::pyfkw<_c2py_fun_16>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_16.c_str()},
   {"solve_chain", (PyCFunction)c2py::pyfkw<_c2py_fun_17>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_17.c_str()},
   {"__write_hdf5__", c2py::tpxx_write_h5<_c2py_cls_17>, METH_VARARGS, "  "},
   {"__getstate__", c2py::getstate_h5<_c2py_cls_17>, METH_NOARGS, ""},
   {"__setstate__", c2py::setstate_h5<_c2py_cls_17>, METH_O, ""},
   {nullptr, nullptr, 0, nullptr} // Sentinel
};

constexpr auto _c2py_doc_member_195 = R"DOC(Parameters used for the solver construction.)DOC";
constexpr auto _c2py_doc_member_196 = R"DOC(Low-level NRG parameters.)DOC";
constexpr auto _c2py_doc_member_197 = R"DOC(Parameters used for the most recent solve process.)DOC";
constexpr auto _c2py_doc_member_198 = R"DOC(If true, detailed output from NRGLjubljana and its tools is sent to stdout.)DOC";
constexpr auto _c2py_doc_member_199 = R"DOC(Keep the temporary directories after the calculation.)DOC";
constexpr auto _c2py_doc_member_200 = R"DOC(The Green's function structure object.)DOC";
constexpr auto _c2py_doc_member_201 = R"DOC(The hybridization function structure object.)DOC";
constexpr auto _c2py_doc_member_202 = R"DOC(The susceptibility structure object.)DOC";
constexpr auto _c2py_doc_member_203 = R"DOC(Logarithmic real-frequency mesh.)DOC";
constexpr auto _c2py_doc_member_204 = R"DOC(The hybridization function on the real-frequency axis.)DOC";
constexpr auto _c2py_doc_member_205 =
   R"DOC(The spectral function :math:`A(\omega) = -(G(\omega) - G(\omega)^\dagger)/(2\pi i)`, Hermitian; on the diagonal
and for a real symmetric G it is :math:`-\mathrm{Im}\, G / \pi`.)DOC";
constexpr auto _c2py_doc_member_206 = R"DOC(The spectral function :math:`B_l(\omega) = -\mathrm{Im}\, F_l(\omega) / \pi` of the auxiliary correlator
:math:`F_l`, per element.)DOC";
constexpr auto _c2py_doc_member_207 = R"DOC(The spectral function :math:`B_r(\omega) = -\mathrm{Im}\, F_r(\omega) / \pi` of the auxiliary correlator
:math:`F_r`, per element.)DOC";
constexpr auto _c2py_doc_member_208 = R"DOC(The spectral function :math:`C(\omega) = -(I(\omega) - I(\omega)^\dagger)/(2\pi i)` of the auxiliary
correlator :math:`I`, Hermitian as A.)DOC";
constexpr auto _c2py_doc_member_209 = R"DOC(The retarded Green's function :math:`G(\omega)`.)DOC";
constexpr auto _c2py_doc_member_210 = R"DOC(The auxiliary Green's function :math:`F_l(\omega) = \Sigma(\omega)\, G(\omega)`.)DOC";
constexpr auto _c2py_doc_member_211 = R"DOC(The auxiliary Green's function :math:`F_r(\omega) = G(\omega)\, \Sigma(\omega)`.)DOC";
constexpr auto _c2py_doc_member_212 = R"DOC(The auxiliary Green's function :math:`I(\omega)`.)DOC";
constexpr auto _c2py_doc_member_213 = R"DOC(Constant Hartree shift to the self-energy, stored as a Green's function.)DOC";
constexpr auto _c2py_doc_member_214 =
   R"DOC(The retarded self-energy :math:`\Sigma(\omega)` (computed from :math:`F_l`, :math:`F_r`, :math:`G` and :math:`I`).)DOC";
constexpr auto _c2py_doc_member_215 = R"DOC(Expectation values of local impurity operators.)DOC";
constexpr auto _c2py_doc_member_216 = R"DOC(Thermodynamic variables (FDM algorithm).)DOC";
constexpr auto _c2py_doc_member_217 = R"DOC(Charge susceptibility :math:`\chi_{NN}(\omega)`.)DOC";
constexpr auto _c2py_doc_member_218 = R"DOC(Spin susceptibility :math:`\chi_{SS}(\omega)`.)DOC";

// ----- Member and property table ----

template <>
constinit PyGetSetDef c2py::tp_getset<_c2py_cls_17>[] = {
   c2py::getsetdef_from_member<&_c2py_cls_17::constr_params, _c2py_cls_17>("constr_params", _c2py_doc_member_195),
   c2py::getsetdef_from_member<&_c2py_cls_17::nrg_params, _c2py_cls_17>("nrg_params", _c2py_doc_member_196),
   c2py::getsetdef_from_member<&_c2py_cls_17::last_solve_params, _c2py_cls_17>("last_solve_params", _c2py_doc_member_197),
   c2py::getsetdef_from_member<&_c2py_cls_17::verbose, _c2py_cls_17>("verbose", _c2py_doc_member_198),
   c2py::getsetdef_from_member<&_c2py_cls_17::keep_temp_dir, _c2py_cls_17>("keep_temp_dir", _c2py_doc_member_199),
   c2py::getsetdef_from_member<&_c2py_cls_17::gf_struct, _c2py_cls_17>("gf_struct", _c2py_doc_member_200),
   c2py::getsetdef_from_member<&_c2py_cls_17::Delta_struct, _c2py_cls_17>("Delta_struct", _c2py_doc_member_201),
   c2py::getsetdef_from_member<&_c2py_cls_17::chi_struct, _c2py_cls_17>("chi_struct", _c2py_doc_member_202),
   c2py::getsetdef_from_member<&_c2py_cls_17::log_mesh, _c2py_cls_17>("log_mesh", _c2py_doc_member_203),
   c2py::getsetdef_from_member<&_c2py_cls_17::Delta_w, _c2py_cls_17>("Delta_w", _c2py_doc_member_204),
   c2py::getsetdef_from_member<&_c2py_cls_17::A_w, _c2py_cls_17>("A_w", _c2py_doc_member_205),
   c2py::getsetdef_from_member<&_c2py_cls_17::B_l_w, _c2py_cls_17>("B_l_w", _c2py_doc_member_206),
   c2py::getsetdef_from_member<&_c2py_cls_17::B_r_w, _c2py_cls_17>("B_r_w", _c2py_doc_member_207),
   c2py::getsetdef_from_member<&_c2py_cls_17::C_w, _c2py_cls_17>("C_w", _c2py_doc_member_208),
   c2py::getsetdef_from_member<&_c2py_cls_17::G_w, _c2py_cls_17>("G_w", _c2py_doc_member_209),
   c2py::getsetdef_from_member<&_c2py_cls_17::F_l_w, _c2py_cls_17>("F_l_w", _c2py_doc_member_210),
   c2py::getsetdef_from_member<&_c2py_cls_17::F_r_w, _c2py_cls_17>("F_r_w", _c2py_doc_member_211),
   c2py::getsetdef_from_member<&_c2py_cls_17::I_w, _c2py_cls_17>("I_w", _c2py_doc_member_212),
   c2py::getsetdef_from_member<&_c2py_cls_17::SigmaHartree_w, _c2py_cls_17>("SigmaHartree_w", _c2py_doc_member_213),
   c2py::getsetdef_from_member<&_c2py_cls_17::Sigma_w, _c2py_cls_17>("Sigma_w", _c2py_doc_member_214),
   c2py::getsetdef_from_member<&_c2py_cls_17::expv, _c2py_cls_17>("expv", _c2py_doc_member_215),
   c2py::getsetdef_from_member<&_c2py_cls_17::tdfdm, _c2py_cls_17>("tdfdm", _c2py_doc_member_216),
   c2py::getsetdef_from_member<&_c2py_cls_17::chi_NN_w, _c2py_cls_17>("chi_NN_w", _c2py_doc_member_217),
   c2py::getsetdef_from_member<&_c2py_cls_17::chi_SS_w, _c2py_cls_17>("chi_SS_w", _c2py_doc_member_218),

   {nullptr, nullptr, nullptr, nullptr, nullptr}};

template <>
const std::string c2py::tp_doc<_c2py_cls_17> = R"DOC(TRIQS interface to the NRGLjubljana numerical renormalization group impurity solver.

Built from a model in the language of nrginit++ and a symmetry type, which give the block structure of
the Green's functions. Given a hybridization function, it computes spectral functions, Green's functions, the
self-energy, susceptibilities and thermodynamic/expectation values.)DOC"
   + std::string{"\n\n----------\n\n"} + c2py::tp_ctor_doc<_c2py_cls_17>;

// ==================== module functions ====================

// broaden
static auto const _c2py_fun_18 = c2py::dispatcher_f_kw_t{
   c2py::cfun([](const nrgljubljana_interface::result_t &r, const std::string &correlator, const nrgljubljana_interface::broadening_params_t &b,
                 const std::optional<triqs::mesh::refreq_log> &mesh) { return nrgljubljana_interface::broaden(r, correlator, b, mesh); },
              "r", "correlator", "b"_a = nrgljubljana_interface::broadening_params_t{}, "mesh"_a = std::optional<triqs::mesh::refreq_log>{})};

// broadening_mesh_warning
static auto const _c2py_fun_19 = c2py::dispatcher_f_kw_t{c2py::cfun(
   [](const triqs::mesh::refreq_log &mesh, double T, double gamma) { return nrgljubljana_interface::broadening_mesh_warning(mesh, T, gamma); },
   "mesh", "T", "gamma")};

// hilbert_transform_elementwise
static auto const _c2py_fun_20 = c2py::dispatcher_f_kw_t{c2py::cfun(
   [](const nrgljubljana_interface::m_w_cvt &gf, std::complex<double> z) { return nrgljubljana_interface::hilbert_transform_elementwise(gf, z); },
   "gf", "z")};

// hilbert_transform_refreq
static auto const _c2py_fun_21 = c2py::dispatcher_f_kw_t{c2py::cfun(
   [](const nrgljubljana_interface::c_w_cvt &gf, std::complex<double> z) { return nrgljubljana_interface::hilbert_transform_refreq(gf, z); }, "gf",
   "z")};

static const auto _c2py_doc_18 = _c2py_fun_18.doc(R"DOC(
Broaden the stored bins of a correlator of a result into a Green's function, without running NRG
Ljubljana.

The Green's function has the structure from the correlator table of the result. Each listed element is the broadened spectral density
A of its NRG correlator, averaged over the twists of the result, as Im = -pi A for fermionic types (d, q) and
Im = A for bosonic types (s, t, o), with the real part by Kramers-Kronig; unlisted elements are zero. Complex bins
A' + i A'' give the sum of the function of A' and i times the function of A''.

The mesh defaults to the mesh of the result. Throws std::invalid_argument for a name not in the table (Sigma
and SigmaHartree are not correlators) and std::runtime_error if the result holds no bins of the correlator.
)DOC");
static const auto _c2py_doc_19 = _c2py_fun_19.doc(R"DOC(
Whether broadening onto the mesh distorts the spectrum near ω = 0: the final convolution of the broadening (with
the derivative of the Fermi function, of width σ = gamma T) weights each mesh point by its cell, and on a
logarithmic mesh the cell of the innermost points spans the gap across ω = 0, of the size of the smallest
frequency. For σ/2 < mesh_min < 100 σ (beyond 100 σ the convolution leaves those points) the innermost points
are overweighted, by up to an order of magnitude, and the integral of the spectrum grows. Returns the warning, or
an empty string if the mesh is safe.
)DOC");
static const auto _c2py_doc_20 = _c2py_fun_20.doc(
   R"DOC(
Hilbert transform for refreq objects (matrix, elementwise).

Parameters
----------
gf : {par_0}
   Matrix-valued real-frequency Green's function.
z : {par_1}
   Complex frequency at which to evaluate the transform.

Returns
-------
{ret_0}
   Value of the elementwise Hilbert transform at :math:`z`.
)DOC",
   {{c2py::python_typename<const nrgljubljana_interface::m_w_cvt &>()}, {c2py::python_typename<std::complex<double>>()}},
   {c2py::python_typename<
      nda::basic_array<std::complex<double>, 2, nda::C_layout, 'M', nda::heap_basic<nda::mem::mallocator<nda::mem::AddressSpace::Host>>>>()});
static const auto _c2py_doc_21 =
   _c2py_fun_21.doc(R"DOC(
Hilbert transform for refreq objects (scalar).

Parameters
----------
gf : {par_0}
   Scalar real-frequency Green's function.
z : {par_1}
   Complex frequency at which to evaluate the transform.

Returns
-------
{ret_0}
   Value of the Hilbert transform at :math:`z`.
)DOC",
                    {{c2py::python_typename<const nrgljubljana_interface::c_w_cvt &>()}, {c2py::python_typename<std::complex<double>>()}},
                    {c2py::python_typename<std::complex<double>>()});
//--------------------- module function table  -----------------------------

static PyMethodDef module_methods[] = {
   {"broaden", (PyCFunction)c2py::pyfkw<_c2py_fun_18>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_18.c_str()},
   {"broadening_mesh_warning", (PyCFunction)c2py::pyfkw<_c2py_fun_19>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_19.c_str()},
   {"hilbert_transform_elementwise", (PyCFunction)c2py::pyfkw<_c2py_fun_20>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_20.c_str()},
   {"hilbert_transform_refreq", (PyCFunction)c2py::pyfkw<_c2py_fun_21>, METH_VARARGS | METH_KEYWORDS, _c2py_doc_21.c_str()},
   {nullptr, nullptr, 0, nullptr} // Sentinel
};

//--------------------- module struct & init error definition ------------

//// module doc directly in the code or "" if not present...
/// Or mandatory ?
static struct PyModuleDef module_def = {
   PyModuleDef_HEAD_INIT,
   "solver_core",                                                                                         /* name of module */
   R"RAWDOC(TRIQS interface to the NRGLjubljana numerical renormalization group impurity solver.)RAWDOC", /* module documentation, may be NULL */
   -1, /* size of per-interpreter state of the module, or -1 if the module keeps state in global variables. */
   module_methods,
   NULL,
   NULL,
   NULL,
   NULL};

//--------------------- module init function -----------------------------

extern "C" __attribute__((visibility("default"))) PyObject *PyInit_solver_core() {

  if (not c2py::check_python_version("solver_core")) return NULL;

  // import numpy iff 'numpy/arrayobject.h' included
#ifdef Py_ARRAYOBJECT_H
  import_array();
#endif

  PyObject *m;

  if (PyType_Ready(&c2py::wrap_pytype<c2py::py_range>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_0>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_1>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_2>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_3>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_4>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_5>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_6>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_7>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_8>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_9>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_10>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_11>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_12>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_13>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_14>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_15>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_16>) < 0) return NULL;
  if (PyType_Ready(&c2py::wrap_pytype<_c2py_cls_17>) < 0) return NULL;

  m = PyModule_Create(&module_def);
  if (m == NULL) return NULL;

  auto &conv_table = *c2py::conv_table_sptr.get();

  conv_table[std::type_index(typeid(c2py::py_range)).name()] = &c2py::wrap_pytype<c2py::py_range>;
#define _add_type(T, N) c2py::add_type_object_to_main<T>(N, m, conv_table)
  _add_type(_c2py_cls_0, "ConstrParamsT");
  _add_type(_c2py_cls_1, "SolveParamsT");
  _add_type(_c2py_cls_2, "NrgParamsT");
  _add_type(_c2py_cls_3, "ChainModeT");
  _add_type(_c2py_cls_4, "WilsonChainT");
  _add_type(_c2py_cls_5, "BlockElementT");
  _add_type(_c2py_cls_6, "CorrelatorEntryT");
  _add_type(_c2py_cls_7, "HartreeTermT");
  _add_type(_c2py_cls_8, "CorrelatorTableT");
  _add_type(_c2py_cls_9, "TwistChainT");
  _add_type(_c2py_cls_10, "OptionsT");
  _add_type(_c2py_cls_11, "StepTableT");
  _add_type(_c2py_cls_12, "EnergyLevelT");
  _add_type(_c2py_cls_13, "SpectrumBinsT");
  _add_type(_c2py_cls_14, "TwistResultT");
  _add_type(_c2py_cls_15, "ResultT");
  _add_type(_c2py_cls_16, "BroadeningParamsT");
  _add_type(_c2py_cls_17, "SolverCore");
#undef _add_type

  c2py::pyref module = c2py::pyref::module("h5.formats");
  if (not module) return nullptr;
  c2py::pyref register_class = module.attr("register_class");

  register_h5_type<_c2py_cls_4>(register_class);
  register_h5_type<_c2py_cls_9>(register_class);
  register_h5_type<_c2py_cls_14>(register_class);
  register_h5_type<_c2py_cls_15>(register_class);
  register_h5_type<_c2py_cls_17>(register_class);

  return m;
}
#endif
// CLAIR_WRAP_GEN
