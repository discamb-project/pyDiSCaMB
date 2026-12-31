#include "DiscambStructureFactorCalculator.hpp"

#include "assert.hpp"
#include "atom_assignment.hpp"
#include "discamb/CrystalStructure/StructuralParametersConverter.h"

#ifndef _WIN32
#include <dlfcn.h>
#include <unistd.h>
#if defined(_OPENMP) && !defined(__NVCOMPILER)
// The function that starts a parallel region depends on the compiler
#if defined(__clang__) || defined(__INTEL_COMPILER)
extern "C" void __kmpc_fork_call(void *, int, void *, ...);
#define START_PARALLEL_REGION __kmpc_fork_call
#elif defined(__GNUC__)
extern "C" void GOMP_parallel(void (*)(void *), void *, unsigned, unsigned);
#define START_PARALLEL_REGION GOMP_parallel
#endif
#endif
#endif

using namespace discamb;
using namespace std;

#ifndef _WIN32
// Process that loaded this module; a different pid means we were forked.
static const pid_t module_pid = getpid();

// Can a forked process use several OpenMP threads? The LLVM and Intel runtimes
// start new threads there. The GNU and NVIDIA runtimes hang if the parent
// process has already used several threads. Other runtimes were not tested, so
// the answer for them is no.
static bool threads_work_after_fork() {
#ifdef START_PARALLEL_REGION
    // The compiler does not decide which runtime is used: Conda, for example,
    // can replace the GNU runtime with the LLVM one. kmp_set_blocktime exists
    // only in the LLVM and Intel runtimes. __kmpc_fork_call would not be
    // enough, because the NVIDIA runtime has it too.
    Dl_info info;
    if (!dladdr(reinterpret_cast<void *>(&START_PARALLEL_REGION), &info))
        return false;
    void *runtime = dlopen(info.dli_fname, RTLD_LAZY | RTLD_NOLOAD);
    if (!runtime) return false;
    const bool known = dlsym(runtime, "kmp_set_blocktime") != nullptr;
    dlclose(runtime);
    return known;
#else
    return false;
#endif
}
#endif

DiscambStructureFactorCalculator::DiscambStructureFactorCalculator(
    nlohmann::json calculator_parameters, Crystal crystal,
    vector<complex<double>> anomalous)
    : mParams(calculator_parameters),
      mCalculator(),
      crystal(crystal),
      anomalous(anomalous),
      mConverter(crystal.unitCell),
      mStale(true),
      mFcalc({{0.0, 0.0}}) {
    init();
}

void DiscambStructureFactorCalculator::init() {
    mCalculator = init_calc(crystal, mParams);
    assert(crystal.atoms.size() > 0);
    assert(anomalous.size() > 0);
    assert(crystal.atoms.size() == anomalous.size());
    update_calculator();
}
DiscambStructureFactorCalculator::~DiscambStructureFactorCalculator() {
    delete mCalculator;
}

vector<complex<double>> DiscambStructureFactorCalculator::f_calc() {
    if (mStale) {
        limit_threads_after_fork();
        mFcalc.resize(hkl.size());
        vector<bool> count_atom_contribution(crystal.atoms.size(), true);
        mCalculator->calculateStructureFactors(
            crystal.atoms, hkl, mFcalc, count_atom_contribution);
        mStale = false;
    }
    return mFcalc;
}

void DiscambStructureFactorCalculator::limit_threads_after_fork() {
#ifndef _WIN32
    if (getpid() == module_pid) return;
    static const bool several_threads = threads_work_after_fork();
    if (!several_threads) mCalculator->setN_threads(1);
#endif
}

vector<FCalcDerivatives> DiscambStructureFactorCalculator::d_f_calc_d_params() {
    vector<FCalcDerivatives> out;
    out.resize(hkl.size());

    for (int i = 0; i < hkl.size(); i++) {
        out[i] = d_f_calc_hkl_d_params(hkl[i].x, hkl[i].y, hkl[i].z);
    }
    return out;
}

FCalcDerivatives DiscambStructureFactorCalculator::d_f_calc_hkl_d_params(
    int h, int k, int l) {
    limit_threads_after_fork();
    FCalcDerivatives out;
    out.hkl = {h, k, l};
    vector<bool> count_atom_contribution(crystal.atoms.size(), true);
    mCalculator->calculateStructureFactorsAndDerivatives(
        out.hkl, out.structure_factor, out, count_atom_contribution);
    return out;
}

vector<TargetFunctionAtomicParamDerivatives>
DiscambStructureFactorCalculator::d_target_d_params(
    vector<complex<double>> d_target_d_f_calc) {
    return selected_d_target_d_params(
        d_target_d_f_calc, true, true, true, true);
}

vector<TargetFunctionAtomicParamDerivatives>
DiscambStructureFactorCalculator::selected_d_target_d_params(
    vector<complex<double>> d_target_d_f_calc, bool site, bool adp,
    bool occupancy, bool fp) {
    assert(hkl.size() == d_target_d_f_calc.size());
    limit_threads_after_fork();
    mFcalc.resize(hkl.size());
    vector<TargetFunctionAtomicParamDerivatives> out;
    out.resize(crystal.atoms.size());
    vector<bool> count_atom_contribution(crystal.atoms.size(), true);

    DerivativesSelector ds{site, adp, occupancy, fp};
    mCalculator->calculateStructureFactorsAndDerivatives(
        crystal.atoms,
        hkl,
        mFcalc,
        out,
        d_target_d_f_calc,
        count_atom_contribution,
        ds);

    mStale = false;

    // Ensure correct convention (U_cart and Cartesian)
    structural_parameters_convention::AdpConvention ac = crystal.adpConvention;
    structural_parameters_convention::XyzCoordinateSystem xyzc =
        crystal.xyzCoordinateSystem;

    int idx, nAtoms = out.size();
    vector<complex<double>> adpIn(6), adpOut(6);
    Vector3<complex<double>> xyzIn, xyzOut;
    int i;
    // ADPs
    for (idx = 0; idx < nAtoms; idx++) {
        if (out[idx].adp_derivatives.size() == 6) {
            for (i = 0; i < 6; i++) adpIn[i] = out[idx].adp_derivatives[i];
            mConverter.convertDerivativesADP(
                adpIn,
                adpOut,
                ac,
                structural_parameters_convention::AdpConvention::U_cart);
            for (i = 0; i < 6; i++)
                out[idx].adp_derivatives[i] = adpOut[i].real();
        }
    }
    // Coordinates
    for (idx = 0; idx < nAtoms; idx++) {
        for (i = 0; i < 3; i++)
            xyzIn[i] = out[idx].atomic_position_derivatives[i];
        mConverter.convertDerivativesXyz(
            xyzIn,
            xyzOut,
            xyzc,
            structural_parameters_convention::XyzCoordinateSystem::cartesian);
        for (i = 0; i < 3; i++)
            out[idx].atomic_position_derivatives[i] = xyzOut[i].real();
    }

    return out;
}

void DiscambStructureFactorCalculator::update_calculator() {
    // mCalculator->update(crystal.atoms); // Already handled since we pass
    // atoms to calculations
    assert(anomalous.size() == crystal.atoms.size());
    mCalculator->setAnomalous(anomalous);
    mConverter.set(crystal.unitCell);
    mStale = true;
}

discamb::SfCalculator *DiscambStructureFactorCalculator::init_calc(
    discamb::Crystal crystal, nlohmann::json calculator_parameters) {
    return SfCalculator::create(crystal, calculator_parameters);
}

vector<vector<complex<double>>> FCalcDerivatives::siteDerivatives() const {
    vector<vector<complex<double>>> out;
    for (int i = 0; i < atomicPostionDerivatives.size(); i++) {
        out.push_back({atomicPostionDerivatives[i].x,
                       atomicPostionDerivatives[i].y,
                       atomicPostionDerivatives[i].z});
    }
    return out;
}
