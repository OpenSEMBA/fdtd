#ifndef SEMBA_INTEROP_REAL_HPP
#define SEMBA_INTEROP_REAL_HPP

namespace semba {

// Matches RKIND in FDETYPES_m: SEMBA_FDTD_ENABLE_DOUBLE_PRECISION defines
// CompileWithReal8 for every language.
#if defined(CompileWithReal8)
using real_t = double;
#else
using real_t = float;
#endif

} // namespace semba

#endif // SEMBA_INTEROP_REAL_HPP
