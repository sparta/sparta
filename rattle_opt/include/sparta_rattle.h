// SPDX-License-Identifier: GPL-2.0-only
/*
 * LOCAL-PRIVATE-ORACLE-ONLY C ABI header for libsparta_rattle.so.
 *
 * Effective license: GPL-2.0-only (local-private-oracle-only).
 * Do NOT push rattle-opt or distribute combined with Apache-2.0 @rattle.
 * Do NOT copy code, specs, constants, or test vectors into $RATTLE_DSP or Zokkos.
 */

#ifndef SPARTA_RATTLE_H
#define SPARTA_RATTLE_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Kernel 1: Equal-mass elastic VHS binary collision scattering (alpha = 1.0,
 * m1 = m2 = 1.0, mr = 0.5, divisor = 0.5, IEEE-754 f64, SoA).
 *
 * Preconditions:
 *   - All 14 slice lengths equal.
 *   - rf1, rf2 entries lie in (0, 1).
 *   - Input and output buffers are non-aliasing (non-NULL when len > 0).
 */
void sparta_rattle_vhs_scatter_f64_base(
    const double* v1x_in_ptr, size_t v1x_in_len,
    const double* v1y_in_ptr, size_t v1y_in_len,
    const double* v1z_in_ptr, size_t v1z_in_len,
    const double* v2x_in_ptr, size_t v2x_in_len,
    const double* v2y_in_ptr, size_t v2y_in_len,
    const double* v2z_in_ptr, size_t v2z_in_len,
    const double* rf1_ptr, size_t rf1_len,
    const double* rf2_ptr, size_t rf2_len,
    double* v1x_out_ptr, size_t v1x_out_len,
    double* v1y_out_ptr, size_t v1y_out_len,
    double* v1z_out_ptr, size_t v1z_out_len,
    double* v2x_out_ptr, size_t v2x_out_len,
    double* v2y_out_ptr, size_t v2y_out_len,
    double* v2z_out_ptr, size_t v2z_out_len);

void sparta_rattle_vhs_scatter_f64_opt(
    const double* v1x_in_ptr, size_t v1x_in_len,
    const double* v1y_in_ptr, size_t v1y_in_len,
    const double* v1z_in_ptr, size_t v1z_in_len,
    const double* v2x_in_ptr, size_t v2x_in_len,
    const double* v2y_in_ptr, size_t v2y_in_len,
    const double* v2z_in_ptr, size_t v2z_in_len,
    const double* rf1_ptr, size_t rf1_len,
    const double* rf2_ptr, size_t rf2_len,
    double* v1x_out_ptr, size_t v1x_out_len,
    double* v1y_out_ptr, size_t v1y_out_len,
    double* v1z_out_ptr, size_t v1z_out_len,
    double* v2x_out_ptr, size_t v2x_out_len,
    double* v2y_out_ptr, size_t v2y_out_len,
    double* v2z_out_ptr, size_t v2z_out_len);

/*
 * Kernel 2: DSMC ballistic particle push with single-reflection specular box
 * walls on [0, box_len]^3 (IEEE-754 f64, SoA).
 *
 * Preconditions:
 *   - All 12 slice lengths equal.
 *   - Input and output buffers are non-aliasing (non-NULL when len > 0).
 *   - For single-reflection invariance into [0, box_len), dt * |v| < box_len.
 */
void sparta_rattle_ballistic_push_f64_base(
    const double* x_in_ptr, size_t x_in_len,
    const double* y_in_ptr, size_t y_in_len,
    const double* z_in_ptr, size_t z_in_len,
    const double* vx_in_ptr, size_t vx_in_len,
    const double* vy_in_ptr, size_t vy_in_len,
    const double* vz_in_ptr, size_t vz_in_len,
    double* x_out_ptr, size_t x_out_len,
    double* y_out_ptr, size_t y_out_len,
    double* z_out_ptr, size_t z_out_len,
    double* vx_out_ptr, size_t vx_out_len,
    double* vy_out_ptr, size_t vy_out_len,
    double* vz_out_ptr, size_t vz_out_len,
    double box_len,
    double dt);

void sparta_rattle_ballistic_push_f64_opt(
    const double* x_in_ptr, size_t x_in_len,
    const double* y_in_ptr, size_t y_in_len,
    const double* z_in_ptr, size_t z_in_len,
    const double* vx_in_ptr, size_t vx_in_len,
    const double* vy_in_ptr, size_t vy_in_len,
    const double* vz_in_ptr, size_t vz_in_len,
    double* x_out_ptr, size_t x_out_len,
    double* y_out_ptr, size_t y_out_len,
    double* z_out_ptr, size_t z_out_len,
    double* vx_out_ptr, size_t vx_out_len,
    double* vy_out_ptr, size_t vy_out_len,
    double* vz_out_ptr, size_t vz_out_len,
    double box_len,
    double dt);

#ifdef __cplusplus
}
#endif

#endif /* SPARTA_RATTLE_H */
