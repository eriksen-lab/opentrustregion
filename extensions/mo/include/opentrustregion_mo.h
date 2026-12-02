// Copyright (C) 2025- Jonas Greiner
//
// This Source Code Form is subject to the terms of the Mozilla Public
// License, v. 2.0. If a copy of the MPL was not distributed with this
// file, You can obtain one at http://mozilla.org/MPL/2.0/.

#ifndef OPENTRUSTREGION_MO_H
#define OPENTRUSTREGION_MO_H

#include "opentrustregion.h"
#include "opentrustregion_common.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ------------------------------------------------------------------
 * Struct corresponding to Fortran type(mo_settings_type_c)
 * ------------------------------------------------------------------ */
typedef struct {
  logger_fp logger;
  c_bool initialized;
  c_int verbose;
  char static_hess_eigen[OTR_KW_LEN + 1];
  void *context;
} mo_settings_type;

// Fortran-callable init routine for MO settings
void init_mo_settings(mo_settings_type *settings);

/* ------------------------------------------------------------------
 * Fortran wrappers
 * ------------------------------------------------------------------ */

/**
 * Fortran-callable MO factory interface, whose parameters are the occupied-virtual
 * rotations of every particle channel.
 *
 * @param mo_coeff_c                              Flattened MO coefficients, occupied
 *                                                first, column-major per particle
 *                                                channel (size n_ao * n_mo *
 *                                                n_particle); rotated in place, so
 *                                                that it has to outlive the object
 * @param ao_overlap_c                            Flattened AO overlap matrix (size
 *                                                n_ao^2), in either memory layout;
 *                                                referred to, so that it has to
 *                                                outlive the object
 * @param n_occ_c                                 Number of occupied orbitals of every
 *                                                particle channel (size n_particle)
 * @param n_particle_c                            Number of particles
 * @param n_ao_c                                  Number of AO basis functions
 * @param n_mo_c                                  Number of MOs
 * @param evaluate_dm_c_funptr                    C pointer to evaluate_dm callback,
 *                                                may be NULL for an object only
 *                                                density QN builds on, whose returned
 *                                                functions then return an error
 * @param update_orbs_mo_c_funptr                 Output: wrapped update_orbs function
 *                                                pointer
 * @param obj_func_mo_c_funptr                    Output: wrapped objective function
 *                                                pointer
 * @param extension_c                             Output: MO extension, released with
 *                                                release_extension
 * @param solver_settings_c                       Input/output: solver settings, whose
 *                                                context the returned functions have
 *                                                to be called with
 * @param solver_state_c                          Solver state the host also passes to
 *                                                the solver, which has to outlive the
 *                                                extension
 * @param settings_c                              MO settings, may be NULL to use the
 *                                                default settings
 * @param orbsym_c                                Irreps of the MOs of every particle
 *                                                channel (size n_mo * n_particle),
 *                                                or NULL if all MOs belong to the same
 *                                                irrep
 *
 * @return                                        Integer error code from Fortran
 */
c_int mo_factory(c_real *mo_coeff_c, const c_real *ao_overlap_c, const c_int *n_occ_c,
                 c_int n_particle_c, c_int n_ao_c, c_int n_mo_c,
                 evaluate_dm_fp evaluate_dm_c_funptr,
                 update_orbs_fp *update_orbs_mo_c_funptr,
                 obj_func_fp *obj_func_mo_c_funptr, void **extension_c,
                 solver_settings_type *solver_settings_c,
                 solver_state_type *solver_state_c, const mo_settings_type *settings_c,
                 const c_int *orbsym_c);

#ifdef __cplusplus
}
#endif

/* ------------------------------------------------------------------
 * Small C helper functions returning the default settings, which a declared Fortran
 * settings object holds
 * ------------------------------------------------------------------ */

static inline mo_settings_type mo_settings_init(void) {
  mo_settings_type s;
  init_mo_settings(&s);
  return s;
}

#endif
