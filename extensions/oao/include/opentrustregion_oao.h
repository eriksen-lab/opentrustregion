// Copyright (C) 2025- Jonas Greiner
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#ifndef OPENTRUSTREGION_OAO_H
#define OPENTRUSTREGION_OAO_H

#include "opentrustregion.h"
#include "opentrustregion_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------
 * Struct corresponding to Fortran type(oao_settings_type_c)
 * ------------------------------------------------------------------ */
typedef struct {
  logger_fp logger;
  c_bool initialized;
  c_int verbose;
  char static_hess_eigen[OTR_KW_LEN + 1];
  void *context;
} oao_settings_type;

// Fortran-callable init routine for OAO settings
void init_oao_settings(oao_settings_type *settings);

/* ------------------------------------------------------------------
 * Fortran wrappers
 * ------------------------------------------------------------------ */

/**
 * Fortran-callable OAO factory interface.
 *
 * @param dm_ao_c                                 Flattened AO density matrix (size
 *                                                n_ao^2 * n_particle); updated in place
 * @param ao_overlap_c                            Flattened AO overlap matrix (size
 *                                                n_ao^2)
 * @param n_particle_c                            Number of particles
 * @param n_ao_c                                  Number of AO basis functions
 * @param evaluate_dm_c_funptr                    C pointer to evaluate_dm callback,
 *                                                may be NULL for an object only
 *                                                density QN builds on, whose returned
 *                                                functions then return an error
 * @param update_orbs_oao_c_funptr                Output: wrapped update_orbs function
 *                                                pointer
 * @param obj_func_oao_c_funptr                   Output: wrapped objective function
 *                                                pointer
 * @param extension_c                             Output: OAO extension, released with
 *                                                release_extension
 * @param solver_settings_c                       Input/output: solver settings, whose
 *                                                context the returned functions have
 *                                                to be called with
 * @param solver_state_c                          Solver state the host also passes to
 *                                                the solver, which has to outlive the
 *                                                extension
 * @param settings_c                              OAO settings, may be NULL to use the
 *                                                default settings
 *
 * @return                                        Integer error code from Fortran
 */
c_int oao_factory(c_real *dm_ao_c, const c_real *ao_overlap_c, c_int n_particle_c,
                  c_int n_ao_c, evaluate_dm_fp evaluate_dm_c_funptr,
                  update_orbs_fp *update_orbs_oao_c_funptr,
                  obj_func_fp *obj_func_oao_c_funptr, void **extension_c,
                  solver_settings_type *solver_settings_c,
                  solver_state_type *solver_state_c,
                  const oao_settings_type *settings_c);

#ifdef __cplusplus
}
#endif

/* ------------------------------------------------------------------
 * Small C helper functions returning the default settings, which a declared Fortran
 * settings object holds
 * ------------------------------------------------------------------ */

static inline oao_settings_type oao_settings_init(void) {
  oao_settings_type s;
  init_oao_settings(&s);
  return s;
}

#endif
