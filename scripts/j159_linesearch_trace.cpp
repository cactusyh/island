// Read-only LD_PRELOAD diagnostics for the bound LAMMPS 29Aug2024 OpenMPI ABI.
// Uses exported functions and the stable C API; no object layout is assumed.
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <dlfcn.h>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

extern "C" double lammps_get_natoms(void *);
extern "C" int lammps_extract_setting(void *, const char *);
extern "C" void lammps_gather_atoms(void *, const char *, int, int, void *);
extern "C" void lammps_extract_box(void *, double *, double *, double *, double *, double *, int *, int *);

namespace {
void *engine = nullptr;
bool active = false;
long calls = 0;
std::vector<double> origin, force0;
double box[3];
struct Evaluation {
  double alpha, energy;
  int reset;
  std::vector<double> xyz, force;
};
std::vector<Evaluation> evaluations;

void *symbol(const char *name) {
  void *address = dlsym(RTLD_NEXT, name);
  if (!address) { std::fprintf(stderr, "ISLAND trace: missing symbol %s\n", name); std::abort(); }
  return address;
}

std::vector<double> gather(const char *name) {
  const int n = static_cast<int>(lammps_get_natoms(engine));
  std::vector<double> values(3 * n);
  lammps_gather_atoms(engine, name, 1, 3, values.data());
  return values;
}

double periodic(double delta, int dim) { return delta - box[dim] * std::round(delta / box[dim]); }

void table(const std::string &name, const std::vector<double> &x, const std::vector<double> &f) {
  std::ofstream out(name);
  out << std::setprecision(17);
  for (size_t j = 0; j < x.size(); j += 3)
    out << j / 3 + 1 << ' ' << x[j] << ' ' << x[j+1] << ' ' << x[j+2]
        << ' ' << f[j] << ' ' << f[j+1] << ' ' << f[j+2] << '\n';
}

void save(int failure, double energy, double final_alpha) {
  std::ofstream out("linesearch-trace.json");
  out << std::setprecision(17);
  std::vector<double> direction(origin.size(), 0.0);
  const auto first = std::find_if(evaluations.begin(), evaluations.end(), [](const Evaluation &e) { return e.alpha > 0.0; });
  if (first == evaluations.end()) { out << "{\"valid\":false}\n"; return; }
  double norm2 = 0.0, fdot = 0.0;
  for (size_t j = 0; j < origin.size(); ++j) {
    direction[j] = periodic(first->xyz[j] - origin[j], j % 3) / first->alpha;
    norm2 += direction[j] * direction[j];
    fdot += force0[j] * direction[j];
  }
  table("trace-origin.tsv", origin, force0);
  std::ofstream dirs("trace-direction.tsv"); dirs << std::setprecision(17);
  for (size_t j = 0; j < origin.size(); j += 3)
    dirs << j / 3 + 1 << ' ' << direction[j] << ' ' << direction[j+1] << ' ' << direction[j+2] << '\n';
  out << "{\"valid\":true,\"line_calls\":" << calls << ",\"failure_code\":" << failure
      << ",\"original_energy\":" << energy << ",\"returned_alpha\":" << final_alpha
      << ",\"direction_norm\":" << std::sqrt(norm2) << ",\"initial_force_dot_direction\":" << fdot
      << ",\"evaluations\":[";
  for (size_t k = 0; k < evaluations.size(); ++k) {
    const auto &e = evaluations[k];
    double projection = 0.0, discrepancy = 0.0;
    for (size_t j = 0; j < origin.size(); ++j) {
      projection += e.force[j] * direction[j];
      discrepancy = std::max(discrepancy, std::abs(periodic(e.xyz[j] - origin[j] - e.alpha * direction[j], j % 3)));
    }
    const std::string name = "trace-evaluation-" + std::to_string(k) + ".tsv";
    table(name, e.xyz, e.force);
    if (k) out << ',';
    out << "{\"alpha\":" << e.alpha << ",\"energy\":" << e.energy << ",\"reset\":" << e.reset
        << ",\"force_dot_direction\":" << projection << ",\"max_linear_discrepancy\":" << discrepancy
        << ",\"atoms_file\":\"" << name << "\"}";
  }
  out << "]}\n";
}
} // namespace

extern "C" void capture_constructor(void *, int, char **, void *)
  asm("_ZN9LAMMPS_NS6LAMMPSC1EiPPcP19ompi_communicator_t");
extern "C" void capture_constructor(void *self, int argc, char **argv, void *comm) {
  using Function = void (*)(void *, int, char **, void *);
  static auto original = reinterpret_cast<Function>(symbol("_ZN9LAMMPS_NS6LAMMPSC1EiPPcP19ompi_communicator_t"));
  original(self, argc, argv, comm);
  engine = self;
}

extern "C" double capture_alpha(void *, double, int)
  asm("_ZN9LAMMPS_NS13MinLineSearch10alpha_stepEdi");
extern "C" double capture_alpha(void *self, double alpha, int reset) {
  using Function = double (*)(void *, double, int);
  static auto original = reinterpret_cast<Function>(symbol("_ZN9LAMMPS_NS13MinLineSearch10alpha_stepEdi"));
  const double result = original(self, alpha, reset);
  if (active) evaluations.push_back({alpha, result, reset, gather("x"), gather("f")});
  return result;
}

extern "C" int capture_line(void *, double, double *)
  asm("_ZN9LAMMPS_NS13MinLineSearch17linemin_quadraticEdRd");
extern "C" int capture_line(void *self, double energy, double *alpha) {
  using Function = int (*)(void *, double, double *);
  static auto original = reinterpret_cast<Function>(symbol("_ZN9LAMMPS_NS13MinLineSearch17linemin_quadraticEdRd"));
  if (!engine || lammps_extract_setting(engine, "world_size") != 1) {
    std::fprintf(stderr, "ISLAND trace requires one captured serial MPI engine\n"); std::abort();
  }
  double lo[3], hi[3], xy, yz, xz; int periodicity[3], changed;
  lammps_extract_box(engine, lo, hi, &xy, &yz, &xz, periodicity, &changed);
  if (xy != 0.0 || yz != 0.0 || xz != 0.0) std::abort();
  for (int j = 0; j < 3; ++j) { if (!periodicity[j]) std::abort(); box[j] = hi[j] - lo[j]; }
  origin = gather("x"); force0 = gather("f"); evaluations.clear(); ++calls;
  active = true;
  const int result = original(self, energy, alpha);
  active = false;
  if (result) save(result, energy, *alpha);
  return result;
}
