// clang-format off
/*
    Copyright 2018 Ludwig Jens Papenfort

    This file is part of Kadath.

    Kadath is free software: you can redistribute it and/or modify
    it under the terms of the GNU General Public License as published by
    the Free Software Foundation, either version 3 of the License, or
    (at your option) any later version.

    Kadath is distributed in the hope that it will be useful,
    but WITHOUT ANY WARRANTY; without even the implied warranty of
    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
    GNU General Public License for more details.

    You should have received a copy of the GNU General Public License
    along with Kadath.  If not, see <http://www.gnu.org/licenses/>.
*/

#ifndef __BASE_FFTW_HPP_
#define __BASE_FFTW_HPP_

#include <fftw3.h>
#include <stdexcept>
#include <string>
#include <unordered_map>

namespace Kadath {
// buffer and plan, keep them to save time.
// FFTW_ESTIMATE: the plan depends only on the size and on the CPU features (SIMD) FFTW detects, so the ranks of a job
// on nodes of one CPU type compute bit-identical transforms. FFTW_MEASURE times candidate plans on each process and
// can pick different ones per rank; the residuals then differ at round-off level between ranks and the
// rank-consistency check of do_newton stops a healthy solve. A job spread over nodes of different CPU types can
// still get different codelets per rank: run it on a homogeneous partition.
struct fftw_precomp_t {
  double* buffer;
  fftw_plan plan;

  fftw_precomp_t(int const n, fftw_r2r_kind FFTW_TRANSFORM) : buffer(fftw_alloc_real(n)),
                                                              plan(fftw_plan_r2r_1d(n, buffer, buffer, FFTW_TRANSFORM, FFTW_ESTIMATE)) {
    // A NULL plan means the linked fftw_* symbols do not implement this r2r kind (e.g. the FFTW3 wrappers inside MKL
    // for R2HC/HC2R); executing it leaves garbage in the coefficients and the solve starts from NaN.
    if (plan == nullptr) {
      // the destructor does not run when the constructor throws
      fftw_free(buffer);
      throw std::runtime_error("FFTW: fftw_plan_r2r_1d(n = " + std::to_string(n) + ", kind = " +
                               std::to_string(int(FFTW_TRANSFORM)) +
                               ") returned no plan. The fftw_* symbols probably come from a library other than FFTW3 "
                               "(e.g. MKL's FFTW3 interface); link libfftw3 before the BLAS/LAPACK/ScaLAPACK "
                               "libraries.");
    }
  }
  ~fftw_precomp_t() {
    fftw_destroy_plan(plan);
    fftw_free(buffer);
  }
};



}
#endif
