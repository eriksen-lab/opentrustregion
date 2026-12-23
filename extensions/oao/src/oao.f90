! Copyright (C) 2025- Jonas Greiner
!
! This Source Code Form is subject to the terms of the Mozilla Public
! License, v. 2.0. If a copy of the MPL was not distributed with this
! file, You can obtain one at http://mozilla.org/MPL/2.0/.

module otr_oao

    use opentrustregion_core, only: rp, ip
    use otr_common, only: orbital_basis_settings_type, orbital_basis_type

    implicit none

    type, extends(orbital_basis_settings_type) :: oao_settings_type
    end type

    type(oao_settings_type), parameter :: default_oao_settings = oao_settings_type()

    ! warning for settings that were not initialized
    character(len=*), parameter :: oao_settings_uninitialized_warning_msg = &
        "OAO settings were not initialized. All OAO settings are set to default values"

    ! error origin of the OAO extension, with which its factory and object tag the
    ! errors they detect themselves
    integer(ip), parameter :: error_oao = 5200

    ! width of the square tiles in which matrices are combined with their transpose,
    ! whose 64 x 64 elements (32 KB) stay in the first-level cache of current
    ! processors while the elements across columns are accessed
    integer(ip), parameter :: transpose_tile = 64

    ! orbitals parameterized in the OAO basis, which points to the density matrix of
    ! the caller, which it updates in place
    type, extends(orbital_basis_type) :: oao_type
        real(rp), allocatable :: s_inv_sqrt(:, :), dm_oao(:, :, :), fock_oo(:, :, :), &
                                 fock_vv(:, :, :), hess_eigvecs(:, :, :), &
                                 hess_eigvals(:, :)
    contains
        procedure :: update_orbs => update_orbs_oao
        procedure :: obj_func => obj_func_oao
        procedure :: hess_x => hess_x_oao
        procedure :: project => project_oao
        procedure :: get_extra_trial_vectors => get_extra_trial_vectors_oao
        procedure :: rotate_orbitals => rotate_orbitals_oao
        procedure :: calculate_grad_h_diag => calculate_grad_h_diag_oao
        procedure :: refresh_hess_eigen => refresh_hess_eigen_oao
        procedure :: rotate_to_hess_eigenbasis => rotate_to_hess_eigenbasis_oao
        procedure :: rotate_from_hess_eigenbasis => rotate_from_hess_eigenbasis_oao
        procedure :: get_hess_eigval_pairs => get_hess_eigval_pairs_oao
    end type

    ! define module procedures for different spin cases
    interface oao_factory
        module procedure oao_factory_cs, oao_factory_os
    end interface

contains

    subroutine oao_factory_cs(dm_ao, ao_overlap, n_particle, n_ao, evaluate_dm_cs, &
                              update_orbs_oao_funptr, obj_func_oao_funptr, &
                              solver_settings, solver_state, error, settings)
        !
        ! this function returns the OAO orbital updating function and objective
        ! function for the closed-shell case and wires the solver settings with a new
        ! OAO object, which they own, whose preconditioners, projection and extra trial
        ! vectors the solver then uses and which reads the state of the solver from the
        ! record the host also passes to the solver; the density matrix is updated in
        ! place, so it has to outlive the calculation; without a density matrix
        ! evaluating function, the orbital updating function, objective function and
        ! Hessian linear transformation of the object return an error when called, so
        ! that only the density QN factory can build on it
        !
        use opentrustregion_core, only: obj_func_type, update_orbs_type, &
                                        solver_state_type
        use otr_common, only: evaluate_dm_cs_type, evaluate_dm_os_type, &
                              extension_solver_settings_type

        real(rp), intent(inout), target, contiguous :: dm_ao(:, :)
        real(rp), intent(in) :: ao_overlap(:, :)
        integer(ip), intent(in) :: n_particle, n_ao
        procedure(evaluate_dm_cs_type), intent(in), pointer :: evaluate_dm_cs
        procedure(update_orbs_type), intent(out), pointer :: update_orbs_oao_funptr
        procedure(obj_func_type), intent(out), pointer :: obj_func_oao_funptr
        type(extension_solver_settings_type), intent(inout), target :: solver_settings
        type(solver_state_type), intent(inout), target :: solver_state
        integer(ip), intent(out) :: error
        type(oao_settings_type), intent(in), optional :: settings

        real(rp), pointer, contiguous :: dm_ao_3d(:, :, :)
        procedure(evaluate_dm_os_type), pointer :: evaluate_dm_os

        ! call common setup with the density matrix of the caller as the only particle
        ! channel, keeping its shape for the sanity check, and the closed-shell density
        ! matrix evaluating function
        dm_ao_3d(1:size(dm_ao, 1), 1:size(dm_ao, 2), 1:1) => dm_ao
        evaluate_dm_os => null()
        call oao_factory_common(dm_ao_3d, ao_overlap, n_particle, n_ao, &
                                evaluate_dm_cs, evaluate_dm_os, &
                                update_orbs_oao_funptr, obj_func_oao_funptr, &
                                solver_settings, solver_state, error, settings)

    end subroutine oao_factory_cs

    subroutine oao_factory_os(dm_ao, ao_overlap, n_particle, n_ao, evaluate_dm_os, &
                              update_orbs_oao_funptr, obj_func_oao_funptr, &
                              solver_settings, solver_state, error, settings)
        !
        ! this function returns the OAO orbital updating function and objective
        ! function for the open-shell case and wires the solver settings with a new OAO
        ! object, which they own, whose preconditioners, projection and extra trial
        ! vectors the solver then uses and which reads the state of the solver from the
        ! record the host also passes to the solver; the density matrix is updated in
        ! place, so it has to outlive the calculation; without a density matrix
        ! evaluating function, the orbital updating function, objective function and
        ! Hessian linear transformation of the object return an error when called, so
        ! that only the density QN factory can build on it
        !
        use opentrustregion_core, only: obj_func_type, update_orbs_type, &
                                        solver_state_type
        use otr_common, only: evaluate_dm_cs_type, evaluate_dm_os_type, &
                              extension_solver_settings_type

        real(rp), intent(inout), target, contiguous :: dm_ao(:, :, :)
        real(rp), intent(in) :: ao_overlap(:, :)
        integer(ip), intent(in) :: n_particle, n_ao
        procedure(evaluate_dm_os_type), intent(in), pointer :: evaluate_dm_os
        procedure(update_orbs_type), intent(out), pointer :: update_orbs_oao_funptr
        procedure(obj_func_type), intent(out), pointer :: obj_func_oao_funptr
        type(extension_solver_settings_type), intent(inout), target :: solver_settings
        type(solver_state_type), intent(inout), target :: solver_state
        integer(ip), intent(out) :: error
        type(oao_settings_type), intent(in), optional :: settings

        procedure(evaluate_dm_cs_type), pointer :: evaluate_dm_cs

        ! call common setup with the open-shell density matrix evaluating function
        evaluate_dm_cs => null()
        call oao_factory_common(dm_ao, ao_overlap, n_particle, n_ao, evaluate_dm_cs, &
                                evaluate_dm_os, update_orbs_oao_funptr, &
                                obj_func_oao_funptr, solver_settings, solver_state, &
                                error, settings)

    end subroutine oao_factory_os

    subroutine oao_factory_common(dm_ao, ao_overlap, n_particle, n_ao, evaluate_dm_cs, &
                                  evaluate_dm_os, update_orbs_oao_funptr, &
                                  obj_func_oao_funptr, solver_settings, solver_state, &
                                  error, settings)
        !
        ! this subroutine sets up a new OAO object with the density matrix evaluating
        ! function of either shell, if one is given, wires the solver settings with it
        ! and returns its orbital updating function and objective function
        !
        use opentrustregion_core, only: verbosity_warning, obj_func_type, &
                                        update_orbs_type, solver_state_type, &
                                        add_error_origin
        use otr_common, only: &
            extension_type, provided_roles_type, compute_sqrt_and_inv_sqrt, &
            update_orbs_callback, obj_func_callback, evaluate_dm_missing_warning_msg, &
            evaluate_dm_cs_type, evaluate_dm_os_type, extension_solver_settings_type

        real(rp), intent(inout), target, contiguous :: dm_ao(:, :, :)
        real(rp), intent(in) :: ao_overlap(:, :)
        integer(ip), intent(in) :: n_particle, n_ao
        procedure(evaluate_dm_cs_type), intent(in), pointer :: evaluate_dm_cs
        procedure(evaluate_dm_os_type), intent(in), pointer :: evaluate_dm_os
        procedure(update_orbs_type), intent(out), pointer :: update_orbs_oao_funptr
        procedure(obj_func_type), intent(out), pointer :: obj_func_oao_funptr
        type(extension_solver_settings_type), intent(inout), target :: solver_settings
        type(solver_state_type), intent(inout), target :: solver_state
        integer(ip), intent(out) :: error
        type(oao_settings_type), intent(in), optional :: settings

        type(oao_settings_type) :: local_settings
        class(extension_type), allocatable, target :: object
        real(rp), allocatable :: s_sqrt(:, :)

        ! initialize error flag and the returned functions
        error = 0
        update_orbs_oao_funptr => null()
        obj_func_oao_funptr => null()

        ! work on a copy of the given settings or, without any, of the default settings
        if (present(settings)) then
            local_settings = settings
        else
            local_settings = default_oao_settings
        end if

        ! perform sanity check
        call oao_sanity_check(local_settings, solver_settings, shape(dm_ao, kind=ip), &
                              shape(ao_overlap, kind=ip), n_particle, n_ao, error)
        call add_error_origin(error, error_oao, local_settings)
        if (error /= 0) return

        ! without a density matrix evaluating function, the roles which need one are
        ! not available
        if (.not. (associated(evaluate_dm_cs) .or. associated(evaluate_dm_os))) &
            call local_settings%log(evaluate_dm_missing_warning_msg, verbosity_warning)

        ! set up the object, which performs every role itself, in place, for the
        ! density matrix of the caller, which it points to
        allocate(oao_type :: object)
        select type (object)
        type is (oao_type)
            object%provides = provided_roles_type(project=.true.)
            object%error_origin = error_oao
            object%settings = local_settings%orbital_basis_settings_type
            object%evaluate_dm_cs => evaluate_dm_cs
            object%evaluate_dm_os => evaluate_dm_os

            ! number of particles, atomic orbitals and non-redundant parameters
            object%n_particle = n_particle
            object%n_ao = n_ao
            object%n_param = n_particle * n_ao * (n_ao - 1) / 2

            ! get square root and inverse square root of AO overlap matrix, of which
            ! the object keeps only the latter
            call compute_sqrt_and_inv_sqrt(ao_overlap, s_sqrt, object%s_inv_sqrt, &
                                           object%settings, error)
            call add_error_origin(error, error_oao, local_settings)
            if (error /= 0) return

            ! starting density matrix, also in the orthogonalized AO basis
            object%dm_ao => dm_ao
            object%dm_oao = symmetric_transformation(s_sqrt, dm_ao)
            deallocate(s_sqrt)

            ! allocate the occupied-occupied and virtual-virtual blocks of the Fock
            ! matrix, the gradient and the Hessian diagonal
            allocate(object%fock_oo(n_ao, n_ao, n_particle), &
                     object%fock_vv(n_ao, n_ao, n_particle), &
                     object%grad(object%n_param), object%h_diag(object%n_param))
        end select

        ! wire the solver settings with the object, which reads the record of the state
        ! and saves the host's callback functions and host contexts, and let the
        ! settings own it
        call solver_settings%wire(object, solver_state)

        ! get the orbital updating function and the objective function of the object
        update_orbs_oao_funptr => update_orbs_callback
        obj_func_oao_funptr => obj_func_callback

    end subroutine oao_factory_common

    subroutine oao_sanity_check(settings, solver_settings, dm_ao_shape, &
                                ao_overlap_shape, n_particle, n_ao, error)
        !
        ! this subroutine performs a sanity check for OAO input parameters and the
        ! solver settings
        !
        use opentrustregion_core, only: verbosity_error, solver_settings_type
        use otr_common, only: check_subsystem_solver, check_static_hess_eigen

        type(oao_settings_type), intent(inout) :: settings
        class(solver_settings_type), intent(in) :: solver_settings
        integer(ip), intent(in) :: dm_ao_shape(3), ao_overlap_shape(2), n_particle, n_ao
        integer(ip), intent(out) :: error

        ! initialize error flag
        error = 0

        ! check that there are at least two AOs, since a single AO leaves no orbital
        ! rotation
        if (n_ao < 2) then
            call settings%log("Number of AOs should be larger than 1, since a "// &
                              "single AO leaves no orbital rotation.", &
                              verbosity_error, .true.)
            error = 1
            return
        end if

        ! check that there is one particle channel for the closed-shell and two for the
        ! open-shell case
        if (n_particle < 1 .or. n_particle > 2) then
            call settings%log("Number of particles should be 1 or 2.", &
                              verbosity_error, .true.)
            error = 1
            return
        end if

        ! check that the arrays have the given dimensions
        if (any(dm_ao_shape /= [n_ao, n_ao, n_particle]) .or. &
            any(ao_overlap_shape /= [n_ao, n_ao])) then
            call settings%log("Shapes of density matrix and AO overlap matrix "// &
                              "should match the given dimensions.", verbosity_error, &
                              .true.)
            error = 1
            return
        end if

        ! convert the option of the eigendecomposition of the static part of the
        ! Hessian to lowercase and check it
        call check_static_hess_eigen(settings, error)
        if (error /= 0) return

        ! check that the solver settings do not select a subsystem solver which the
        ! extensions do not support yet
        call check_subsystem_solver(solver_settings, settings, error)

    end subroutine oao_sanity_check

    function obj_func_oao(self, kappa, error, context) result(energy)
        !
        ! this function defines the energy evaluation in the OAO basis
        !
        use opentrustregion_core, only: add_error_origin
        use otr_common, only: invoke_evaluate_dm_cs, invoke_evaluate_dm_os, &
                              max_orbital_rotation
        use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_positive_inf

        class(oao_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context
        real(rp) :: energy

        real(rp), allocatable :: rot_dm_ao(:, :, :)

        ! initialize energy in case of error
        energy = 0.0_rp

        ! the energy needs the density matrix evaluating function
        call self%check_evaluate_dm(error)
        if (error /= 0) return

        ! a step which rotates a pair of orbitals by more than pi / 4 is rejected by an
        ! infinite energy without evaluating it
        if (any(abs(kappa) > max_orbital_rotation)) then
            energy = ieee_value(energy, ieee_positive_inf)
            return
        end if

        ! get rotated density matrix in AO basis
        allocate(rot_dm_ao(self%n_ao, self%n_ao, self%n_particle))
        call rotate_dm_ao(kappa, self%dm_oao, self%s_inv_sqrt, rot_dm_ao, &
                          self%settings, error)
        call add_error_origin(error, self%error_origin, self%settings)
        if (error /= 0) return

        ! calculate the mean-field energy
        if (associated(self%evaluate_dm_cs)) then
            call invoke_evaluate_dm_cs(self%evaluate_dm_cs, rot_dm_ao(:, :, 1), &
                                       energy, self%settings, self%error_origin, error)
        else
            call invoke_evaluate_dm_os(self%evaluate_dm_os, rot_dm_ao, energy, &
                                       self%settings, self%error_origin, error)
        end if
        if (error /= 0) return

    end function obj_func_oao

    subroutine update_orbs_oao(self, kappa, func, grad, h_diag, hess_x_funptr, error, &
                               context)
        !
        ! this function defines the energy, gradient, and Hessian diagonal evaluation
        ! and the Hessian linear transformation in the OAO basis
        !
        use opentrustregion_core, only: hess_x_type
        use otr_common, only: hess_x_callback, invoke_evaluate_dm_cs, &
                              invoke_evaluate_dm_os

        class(oao_type), intent(inout) :: self
        real(rp), intent(in), target :: kappa(:)
        real(rp), intent(out) :: func
        real(rp), intent(out), target :: grad(:), h_diag(:)
        procedure(hess_x_type), intent(inout), pointer :: hess_x_funptr
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        integer(ip) :: n_ao, n_particle
        real(rp), allocatable :: fock_ao(:, :, :)

        ! initialize error flag
        error = 0

        ! the evaluation needs the density matrix evaluating function
        call self%check_evaluate_dm(error)
        if (error /= 0) return

        ! evaluate at the rotated orbitals, or at the current ones if these have not
        ! been evaluated yet or their response is stale
        if ((sum(abs(kappa)) > 0.0_rp) .or. self%evaluation_stale .or. &
            self%response_stale) then
            ! number of AOs
            n_ao = self%n_ao

            ! number of particles
            n_particle = self%n_particle

            ! rotate orbitals, which have not been evaluated until this succeeds
            self%evaluation_stale = .true.
            call self%rotate_orbitals(kappa, error)
            if (error /= 0) return

            ! get energy, Fock matrix, and response function
            allocate(fock_ao(n_ao, n_ao, n_particle))
            if (associated(self%evaluate_dm_cs)) then
                call invoke_evaluate_dm_cs(self%evaluate_dm_cs, self%dm_ao(:, :, 1), &
                                           self%energy, self%settings, &
                                           self%error_origin, error, fock_ao(:, :, 1), &
                                           self%get_response_cs)
            else
                call invoke_evaluate_dm_os( &
                    self%evaluate_dm_os, self%dm_ao, self%energy, self%settings, &
                    self%error_origin, error, fock_ao, self%get_response_os)
            end if
            if (error /= 0) then
                deallocate(fock_ao)
                return
            end if

            ! calculate gradient, Hessian diagonal and static part of the Hessian from
            ! the Fock matrix in the OAO basis
            call self%calculate_grad_h_diag( &
                symmetric_transformation(self%s_inv_sqrt, fock_ao))
            deallocate(fock_ao)

            ! the rotated density matrix and its response have been evaluated
            self%evaluation_stale = .false.
            self%response_stale = .false.
        end if

        ! set outputs
        func = self%energy
        grad = self%grad
        h_diag = self%h_diag
        hess_x_funptr => hess_x_callback

    end subroutine update_orbs_oao

    subroutine hess_x_oao(self, x, hess_x, error, context)
        !
        ! this function defines the Hessian linear transformation in the OAO basis, the
        ! static part from the occupied-occupied and virtual-virtual parts of the Fock
        ! matrix together with the response of the Fock matrix to the density matrix
        ! response to the trial vector, projected onto the occupied-virtual and
        ! virtual-occupied subspace
        !
        use otr_common, only: invoke_get_response_cs, invoke_get_response_os

        class(oao_type), intent(inout) :: self
        real(rp), intent(in), target :: x(:)
        real(rp), intent(out), target :: hess_x(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        integer(ip) :: n_ao, n_particle, n_param
        real(rp) :: scale
        real(rp), allocatable :: x_full(:, :, :), dm_response(:, :, :), &
                                 fock_response(:, :, :), hess_x_full(:, :, :)

        ! initialize error flag
        error = 0

        ! the response part needs the density matrix evaluating function
        call self%check_evaluate_dm(error)
        if (error /= 0) return

        ! number of AOs
        n_ao = self%n_ao

        ! number of particles
        n_particle = self%n_particle

        ! number of parameters
        n_param = self%n_param

        ! rebuild the response if the density was moved without it being updated, since
        ! the static and response parts would otherwise refer to different points
        if (self%response_stale) then
            call self%refresh_response(error)
            if (error /= 0) return
        end if

        ! unpack trial vector
        x_full = unpack_asymm(x, n_particle, n_ao)

        ! get static part
        hess_x_full = hess_x_static_oao(x_full, self%fock_oo, self%fock_vv)

        ! get density matrix response to trial vector
        dm_response = project_symm(x_full, self%dm_oao)
        deallocate(x_full)

        ! transform density matrix from OAO basis to AO basis
        dm_response = symmetric_transformation(self%s_inv_sqrt, dm_response)

        ! get response of Fock matrix to density matrix response
        allocate(fock_response(n_ao, n_ao, n_particle))
        if (associated(self%get_response_os)) then
            call invoke_get_response_os(self%get_response_os, dm_response, &
                                        fock_response, self%settings, &
                                        self%error_origin, error)
        else
            call invoke_get_response_cs(self%get_response_cs, dm_response(:, :, 1), &
                                        fock_response(:, :, 1), self%settings, &
                                        self%error_origin, error)
        end if
        if (error /= 0) return

        ! transform Fock response to OAO basis
        fock_response = symmetric_transformation(self%s_inv_sqrt, fock_response)

        ! project the combined static and response contributions onto the
        ! occupied-virtual and virtual-occupied subspace; the static part is already
        ! confined to that subspace in exact arithmetic, but the projection on the full
        ! Hessian linear transformation is free since the Fock response has to be
        ! projected anyways and the full projection can prevent some numerical leakage
        ! into the redundant subspace, and pack and scale the Hessian linear
        ! transformation
        scale = merge(4.0_rp, 2.0_rp, self%n_particle == 1)
        hess_x = pack_add_transpose(project_ov( &
            hess_x_full + fock_response, self%dm_oao), scale, -scale, self%n_param)
        deallocate(fock_response, hess_x_full)

    end subroutine hess_x_oao

    subroutine project_oao(self, vector, error, context)
        !
        ! this subroutine discards the redundant occupied-occupied and virtual-virtual
        ! rotations from a vector describing an orbital rotation in-place, retaining
        ! only its occupied-virtual and virtual-occupied contributions, and then
        ! applies the host's projection saved in the level of the object it receives as
        ! context, if the host set one
        !
        use otr_common, only: extension_level_type, extension_level

        class(oao_type), intent(inout) :: self
        real(rp), intent(inout), target :: vector(:)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        type(extension_level_type), pointer :: level
        real(rp), allocatable :: vector_full(:, :, :)

        ! initialize error flag
        error = 0

        ! unpack vector
        vector_full = unpack_asymm(vector, self%n_particle, self%n_ao)

        ! project vector onto occupied-virtual and virtual-occupied subspace and pack it
        vector = pack_add_transpose(project_ov(vector_full, self%dm_oao), 1.0_rp, &
                                    -1.0_rp, size(vector, kind=ip))
        deallocate(vector_full)

        ! apply the host's projection (e.g. onto the rotations a symmetry allows) last,
        ! so that its constraints hold exactly; the result lies in both subspaces where
        ! the two projections commute, as a symmetry projection does with this one for
        ! a density matrix of that symmetry
        level => extension_level(context)
        if (associated(level%host%project)) &
            call level%host%project(vector, error, level%host%context)

    end subroutine project_oao

    subroutine rotate_orbitals_oao(self, kappa, error)
        !
        ! this subroutine moves the current orbitals by the orbital rotation kappa,
        ! updating the density matrix in the AO and in the OAO basis
        !
        use opentrustregion_core, only: add_error_origin

        class(oao_type), intent(inout) :: self
        real(rp), intent(in) :: kappa(:)
        integer(ip), intent(out) :: error

        real(rp), allocatable :: rot_dm_ao(:, :, :), rot_dm_oao(:, :, :)

        ! rotate density matrix
        allocate(rot_dm_ao, mold=self%dm_ao)
        allocate(rot_dm_oao, mold=self%dm_oao)
        call rotate_dm_ao(kappa, self%dm_oao, self%s_inv_sqrt, rot_dm_ao, &
                          self%settings, error, rot_dm_oao)
        call add_error_origin(error, self%error_origin, self%settings)
        if (error /= 0) return
        self%dm_ao = rot_dm_ao
        self%dm_oao = rot_dm_oao

        ! the density was moved but the response was not rebuilt
        self%response_stale = .true.

    end subroutine rotate_orbitals_oao

    subroutine calculate_grad_h_diag_oao(self, fock)
        !
        ! this subroutine calculates the gradient, Hessian diagonal and static part of
        ! the Hessian at the current density from its Fock matrix in the OAO basis,
        ! storing the static part as the occupied-occupied and virtual-virtual parts of
        ! the Fock matrix
        !
        class(oao_type), intent(inout) :: self
        real(rp), intent(in) :: fock(:, :, :)

        integer(ip) :: n_ao, n_particle, i, j, k, idx
        real(rp), allocatable :: dm_fock_oao(:, :), fock_dm_oao(:, :), &
                                 fock_ov(:, :, :), fock_vo(:, :, :), grad_full(:, :, :)
        external :: dgemm

        ! number of AOs and particles
        n_ao = self%n_ao
        n_particle = self%n_particle

        ! get contributions to Fock matrix based on occupancies
        allocate(dm_fock_oao(n_ao, n_ao), fock_dm_oao(n_ao, n_ao), &
                 fock_ov(n_ao, n_ao, n_particle), fock_vo(n_ao, n_ao, n_particle))
        do i = 1, n_particle
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, self%dm_oao(:, :, i), n_ao, &
                       fock(:, :, i), n_ao, 0.0_rp, dm_fock_oao, n_ao)
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, dm_fock_oao, n_ao, &
                       self%dm_oao(:, :, i), n_ao, 0.0_rp, self%fock_oo(:, :, i), &
                       n_ao)  ! DFD
            fock_ov(:, :, i) = dm_fock_oao - self%fock_oo(:, :, i)  ! DF(I-D)
            fock_vo(:, :, i) = transpose(fock_ov(:, :, i))  ! (I_D)FD
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, fock(:, :, i), n_ao, &
                       self%dm_oao(:, :, i), n_ao, 0.0_rp, fock_dm_oao, n_ao)
            self%fock_vv(:, :, i) = fock(:, :, i) - dm_fock_oao - fock_dm_oao + &
                                    self%fock_oo(:, :, i)  ! (I_D)F(I_D)
        end do
        deallocate(dm_fock_oao, fock_dm_oao)

        ! construct gradient
        if (n_particle == 1) then
            grad_full = 4.0_rp * (fock_ov - fock_vo)
        else
            grad_full = 2.0_rp * (fock_ov - fock_vo)
        end if
        deallocate(fock_ov, fock_vo)

        ! pack gradient
        self%grad = pack_asymm(grad_full, self%n_param)

        ! construct Hessian diagonal
        idx = 1
        do k = 1, n_particle
            do j = 1, n_ao
                do i = 1, j - 1
                    self%h_diag(idx) = self%fock_vv(i, i, k) + self%fock_vv(j, j, k) - &
                                       self%fock_oo(i, i, k) - self%fock_oo(j, j, k)
                    idx = idx + 1
                end do
            end do
        end do
        if (n_particle == 1) then
            self%h_diag = 4.0_rp * self%h_diag
        else
            self%h_diag = 2.0_rp * self%h_diag
        end if

        ! the static Hessian part was just rebuilt, so any cached eigendecomposition of
        ! it is now stale
        self%hess_eigen_stale = .true.

    end subroutine calculate_grad_h_diag_oao

    subroutine refresh_hess_eigen_oao(self, error)
        !
        ! this subroutine diagonalizes the static part of the Hessian for each particle
        ! channel and caches the result if the static part has changed since it was
        ! last diagonalized; this operator is symmetric and, since the
        ! occupied-occupied/virtual-virtual blocks of the Fock matrix are sandwiched
        ! between the (idempotent) density matrix and its complement, its eigenspaces
        ! coincide with the occupied and virtual subspaces even though
        ! occupied-occupied and virtual-virtual parts of the Fock matrix are not
        ! individually diagonal in the OAO basis; the diagonal approximation of the
        ! static part needs no eigendecomposition, since its eigenbasis is the OAO basis
        !
        use opentrustregion_core, only: verbosity_error, add_error_origin

        class(oao_type), intent(inout) :: self
        integer(ip), intent(out) :: error

        integer(ip) :: n_ao, n_particle, i, lwork, liwork, info, iwork_query(1)
        real(rp) :: work_query(1)
        real(rp), allocatable :: a(:, :), work(:)
        integer(ip), allocatable :: iwork(:)
        character(len=300) :: msg
        external :: dsyevd

        ! initialize error flag
        error = 0

        ! nothing to do for the diagonal approximation or if the cached
        ! eigendecomposition is up to date
        if (self%settings%static_hess_eigen == "diagonal" .or. &
            .not. self%hess_eigen_stale) return

        ! number of AOs and particles
        n_ao = self%n_ao
        n_particle = self%n_particle

        ! allocate cache arrays if necessary
        if (.not. allocated(self%hess_eigvecs)) allocate(self%hess_eigvecs( &
            n_ao, n_ao, n_particle), self%hess_eigvals(n_ao, n_particle))

        allocate(a(n_ao, n_ao))
        do i = 1, n_particle
            ! form the static part for this particle channel, dsyevd overwrites it
            a = self%fock_vv(:, :, i) - self%fock_oo(:, :, i)

            ! query optimal workspace sizes of LAPACK's divide-and-conquer solver,
            ! whose eigenvector computation, unlike that of the QR algorithm, is built
            ! on threaded level 3 BLAS
            call dsyevd("V", "U", n_ao, a, n_ao, self%hess_eigvals(:, i), work_query, &
                        -1_ip, iwork_query, -1_ip, info)
            lwork = int(work_query(1), kind=ip)
            liwork = iwork_query(1)
            allocate(work(lwork), iwork(liwork))

            ! perform eigendecomposition
            call dsyevd("V", "U", n_ao, a, n_ao, self%hess_eigvals(:, i), work, lwork, &
                        iwork, liwork, info)
            deallocate(work, iwork)

            ! check for successful execution
            if (info /= 0) then
                write(msg, '(A, I0)') "Eigendecomposition of static Hessian part "// &
                    "failed: Error in DSYEVD, info = ", info
                call self%settings%log(msg, verbosity_error, .true.)
                error = 1
                call add_error_origin(error, self%error_origin, self%settings)
                deallocate(a)
                return
            end if

            self%hess_eigvecs(:, :, i) = a
        end do
        deallocate(a)

        ! the cached eigendecomposition now matches the current static Hessian part
        self%hess_eigen_stale = .false.

    end subroutine refresh_hess_eigen_oao

    function rotate_to_hess_eigenbasis_oao(self, vector) result(rotated)
        !
        ! this function rotates a packed antisymmetric orbital-rotation vector into the
        ! eigenbasis of the cached static Hessian part, one particle channel at a time,
        ! and returns it unchanged for the diagonal approximation of the static part,
        ! whose eigenbasis is the OAO basis
        !
        class(oao_type), intent(in) :: self
        real(rp), intent(in) :: vector(:)
        real(rp), allocatable :: rotated(:)

        integer(ip) :: n_ao, n_particle, i
        real(rp), allocatable :: full(:, :, :), rotated_full(:, :, :), temp(:, :)
        external :: dgemm

        ! the diagonal approximation is diagonal in the OAO basis
        if (self%settings%static_hess_eigen == "diagonal") then
            rotated = vector
            return
        end if

        ! number of AOs and particles
        n_ao = self%n_ao
        n_particle = self%n_particle

        ! unpack vector
        full = unpack_asymm(vector, n_particle, n_ao)

        ! rotate each particle channel by the cached eigenvectors
        allocate(rotated_full(n_ao, n_ao, n_particle), temp(n_ao, n_ao))
        do i = 1, n_particle
            call dgemm("T", "N", n_ao, n_ao, n_ao, 1.0_rp, self%hess_eigvecs(:, :, i), &
                       n_ao, full(:, :, i), n_ao, 0.0_rp, temp, n_ao)
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, temp, n_ao, &
                       self%hess_eigvecs(:, :, i), n_ao, 0.0_rp, &
                       rotated_full(:, :, i), n_ao)
        end do
        deallocate(full, temp)

        ! pack vector
        rotated = pack_asymm(rotated_full, self%n_param)
        deallocate(rotated_full)

    end function rotate_to_hess_eigenbasis_oao

    function rotate_from_hess_eigenbasis_oao(self, vector) result(rotated)
        !
        ! this function rotates a packed antisymmetric orbital-rotation vector out of
        ! the eigenbasis of the cached static Hessian part, one particle channel at a
        ! time, and returns it unchanged for the diagonal approximation of the static
        ! part, whose eigenbasis is the OAO basis
        !
        class(oao_type), intent(in) :: self
        real(rp), intent(in) :: vector(:)
        real(rp), allocatable :: rotated(:)

        integer(ip) :: n_ao, n_particle, i
        real(rp), allocatable :: full(:, :, :), rotated_full(:, :, :), temp(:, :)
        external :: dgemm

        ! the diagonal approximation is diagonal in the OAO basis
        if (self%settings%static_hess_eigen == "diagonal") then
            rotated = vector
            return
        end if

        ! number of AOs and particles
        n_ao = self%n_ao
        n_particle = self%n_particle

        ! unpack vector
        full = unpack_asymm(vector, n_particle, n_ao)

        ! rotate each particle channel by the cached eigenvectors
        allocate(rotated_full(n_ao, n_ao, n_particle), temp(n_ao, n_ao))
        do i = 1, n_particle
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, self%hess_eigvecs(:, :, i), &
                       n_ao, full(:, :, i), n_ao, 0.0_rp, temp, n_ao)
            call dgemm("N", "T", n_ao, n_ao, n_ao, 1.0_rp, temp, n_ao, &
                       self%hess_eigvecs(:, :, i), n_ao, 0.0_rp, &
                       rotated_full(:, :, i), n_ao)
        end do
        deallocate(full, temp)

        ! pack vector
        rotated = pack_asymm(rotated_full, self%n_param)
        deallocate(rotated_full)

    end function rotate_from_hess_eigenbasis_oao

    function get_hess_eigval_pairs_oao(self) result(eigval_pairs)
        !
        ! this function returns the pairwise sums of the cached static-Hessian-part
        ! eigenvalues, packed in the same order as h_diag, or h_diag itself for the
        ! diagonal approximation of the static part
        !
        class(oao_type), intent(in) :: self
        real(rp), allocatable :: eigval_pairs(:)

        integer(ip) :: n_ao, n_particle, i, j, k, idx

        ! the diagonal approximation is its own eigenvalues
        if (self%settings%static_hess_eigen == "diagonal") then
            eigval_pairs = self%h_diag
            return
        end if

        ! number of AOs and particles
        n_ao = self%n_ao
        n_particle = self%n_particle

        ! construct pairwise sums of eigenvalues
        allocate(eigval_pairs(self%n_param))
        idx = 1
        do k = 1, n_particle
            do j = 1, n_ao
                do i = 1, j - 1
                    eigval_pairs(idx) = self%hess_eigvals(i, k) + &
                                        self%hess_eigvals(j, k)
                    idx = idx + 1
                end do
            end do
        end do
        if (n_particle == 1) then
            eigval_pairs = 4.0_rp * eigval_pairs
        else
            eigval_pairs = 2.0_rp * eigval_pairs
        end if

    end function get_hess_eigval_pairs_oao

    subroutine get_extra_trial_vectors_oao(self, trial_vectors, error, context)
        !
        ! this subroutine returns curvature-informed extra trial vectors for the
        ! solver's initial trial space: the orbital rotations between those
        ! occupied-virtual eigenvector pairs of the static Hessian part whose
        ! eigenvalue sums are most negative
        !
        class(oao_type), intent(inout) :: self
        real(rp), intent(out), target :: trial_vectors(:, :)
        integer(ip), intent(out) :: error
        class(*), intent(in), pointer :: context

        integer(ip) :: n_ao, n_particle, i, j, k, idx
        real(rp), allocatable :: eigval_pairs(:), dm_eigvecs(:, :)
        logical, allocatable :: is_occupied(:, :)
        real(rp), external :: ddot
        external :: dgemm

        ! initialize error flag
        error = 0

        ! number of AOs and particles
        n_ao = self%n_ao
        n_particle = self%n_particle

        ! refresh the eigendecomposition if the static Hessian part has changed
        call self%refresh_hess_eigen(error)
        if (error /= 0) return

        ! determine which eigenvectors span the occupied space; the eigenspaces of the
        ! static Hessian part coincide with the occupied and virtual subspaces, so the
        ! density matrix expectation value of each eigenvector is either one or zero,
        ! while the eigenvectors of the diagonal approximation, the OAOs, are assigned
        ! to the subspace their density matrix expectation value is closer to
        allocate(is_occupied(n_ao, n_particle))
        if (self%settings%static_hess_eigen == "diagonal") then
            do k = 1, n_particle
                do i = 1, n_ao
                    is_occupied(i, k) = self%dm_oao(i, i, k) > 0.5_rp
                end do
            end do
        else
            allocate(dm_eigvecs(n_ao, n_ao))
            do k = 1, n_particle
                call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, self%dm_oao(:, :, k), &
                           n_ao, self%hess_eigvecs(:, :, k), n_ao, 0.0_rp, dm_eigvecs, &
                           n_ao)
                do i = 1, n_ao
                    is_occupied(i, k) = ddot(n_ao, self%hess_eigvecs(:, i, k), 1_ip, &
                                             dm_eigvecs(:, i), 1_ip) > 0.5_rp
                end do
            end do
            deallocate(dm_eigvecs)
        end if

        ! get pairwise sums of eigenvalues and exclude the redundant pairs, which are
        ! the ones whose two eigenvectors lie in the same subspace
        eigval_pairs = self%get_hess_eigval_pairs()
        idx = 1
        do k = 1, n_particle
            do j = 1, n_ao
                do i = 1, j - 1
                    if (is_occupied(i, k) .eqv. is_occupied(j, k)) &
                        eigval_pairs(idx) = huge(1.0_rp)
                    idx = idx + 1
                end do
            end do
        end do
        deallocate(is_occupied)

        ! fill the requested slots with the rotations belonging to the most negative
        ! remaining eigenvalue pairs
        call self%fill_extra_trial_vectors(eigval_pairs, trial_vectors)

    end subroutine get_extra_trial_vectors_oao

    subroutine rotate_dm_ao(kappa, dm_oao, s_inv_sqrt, rot_dm_ao, settings, error, &
                            rot_dm_oao)
        !
        ! this subroutine returns the density matrix in the OAO basis rotated by the
        ! orbital rotation kappa, transformed to the AO basis by the inverse square
        ! root of the AO overlap matrix
        !
        use opentrustregion_core, only: settings_type
        use otr_common, only: matrix_exponential

        real(rp), intent(in) :: kappa(:), dm_oao(:, :, :), s_inv_sqrt(:, :)
        class(settings_type), intent(in) :: settings
        integer(ip), intent(out) :: error
        real(rp), intent(out) :: rot_dm_ao(:, :, :)
        real(rp), intent(out), target, optional :: rot_dm_oao(:, :, :)

        real(rp), allocatable :: kappa_full(:, :, :), u(:, :), temp(:, :)
        real(rp), pointer :: rot_dm_oao_ptr(:, :, :)
        real(rp), allocatable, target :: rot_dm_oao_local(:, :, :)
        integer(ip) :: n_ao, n_particle, i
        external :: dgemm

        ! initialize error flag
        error = 0

        ! number of AOs and particles
        n_ao = size(dm_oao, 1, kind=ip)
        n_particle = size(dm_oao, 3, kind=ip)

        ! prepare rotated density matrix array
        if (present(rot_dm_oao)) then
            rot_dm_oao_ptr => rot_dm_oao
        else
            allocate(rot_dm_oao_local(n_ao, n_ao, n_particle))
            rot_dm_oao_ptr => rot_dm_oao_local
        end if

        ! rotate the density matrix of every particle channel by the exponential of its
        ! rotation, which is formed and used in turn, with a work array only allocated
        ! once the exponential is formed, so that besides the rotations only the
        ! workspace of the exponential exists while it is formed, and the rotations are
        ! freed before the purification and the transformation to the AO basis
        kappa_full = unpack_asymm(kappa, n_particle, n_ao)
        do i = 1, n_particle
            u = matrix_exponential(kappa_full(:, :, i), settings, error)
            if (error /= 0) return
            allocate(temp(n_ao, n_ao))
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, dm_oao(:, :, i), n_ao, u, &
                       n_ao, 0.0_rp, temp, n_ao)
            call dgemm("T", "N", n_ao, n_ao, n_ao, 1.0_rp, u, n_ao, temp, n_ao, &
                       0.0_rp, rot_dm_oao_ptr(:, :, i), n_ao)
            deallocate(u, temp)
        end do
        deallocate(kappa_full)

        ! purify density matrix
        call purify(rot_dm_oao_ptr)

        ! transform density matrix from OAO basis to AO basis
        rot_dm_ao = symmetric_transformation(s_inv_sqrt, rot_dm_oao_ptr)

        ! deallocate local memory if needed
        if (.not. present(rot_dm_oao)) deallocate(rot_dm_oao_local)

    end subroutine rotate_dm_ao

    function hess_x_static_oao(x_full, fock_oo, fock_vv) result(hess_x_full)
        !
        ! this function applies the static part of the Hessian in the OAO basis (which
        ! is built from the occupied-occupied and virtual-virtual parts of the Fock
        ! matrix) to the unpacked trial vector of every particle channel, leaving the
        ! projection onto the occupied-virtual and virtual-occupied subspace, the
        ! scaling and the packing to the caller, so that the exact Hessian linear
        ! transformation can project the static and response parts together
        !
        real(rp), intent(in) :: x_full(:, :, :), fock_oo(:, :, :), fock_vv(:, :, :)
        real(rp), allocatable :: hess_x_full(:, :, :)

        integer(ip) :: n_ao, i
        external :: dgemm

        ! number of AOs
        n_ao = size(x_full, 1, kind=ip)

        ! apply the static part (F_vv - F_oo) X - h.c. to every particle channel
        allocate(hess_x_full, mold=x_full)
        do i = 1, size(x_full, 3, kind=ip)
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, &
                       fock_vv(:, :, i) - fock_oo(:, :, i), n_ao, x_full(:, :, i), &
                       n_ao, 0.0_rp, hess_x_full(:, :, i), n_ao)
            call add_transpose(hess_x_full(:, :, i), 1.0_rp, -1.0_rp)
        end do

    end function hess_x_static_oao

    function project_ov(matrix, dm_oao) result(projected_matrix)
        !
        ! this function projects a matrix onto the occupied-virtual block of the
        ! provided density matrix D as D M (I - D), whose difference with its
        ! transpose, which pack_add_transpose packs, is the projection onto the
        ! occupied-virtual and virtual-occupied subspace in antisymmetric form,
        ! discarding the redundant occupied-occupied and virtual-virtual contributions;
        ! for a symmetric matrix (e.g. a Fock response) this antisymmetrizes the
        ! retained occupied-virtual block, while for an already antisymmetric matrix
        ! (e.g. an orbital rotation) it reproduces its occupied-virtual and
        ! virtual-occupied contributions unchanged
        !
        real(rp), intent(in) :: matrix(:, :, :), dm_oao(:, :, :)
        real(rp), allocatable :: projected_matrix(:, :, :)

        integer(ip) :: n_ao, i, j
        real(rp), allocatable :: proj_v(:, :), temp(:, :)
        external :: dgemm

        ! number of AOs
        n_ao = size(matrix, 1)

        allocate(projected_matrix(n_ao, n_ao, size(matrix, 3)), proj_v(n_ao, n_ao), &
                 temp(n_ao, n_ao))
        do i = 1, size(matrix, 3)
            ! construct projection matrix on virtual space (I-D)
            proj_v = 0.0_rp
            do j = 1, n_ao
                proj_v(j, j) = 1.0_rp
            end do
            proj_v = proj_v - dm_oao(:, :, i)

            ! construct occupied-virtual contributions DM(I-D)
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, matrix(:, :, i), n_ao, &
                       proj_v, n_ao, 0.0_rp, temp, n_ao)
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, dm_oao(:, :, i), n_ao, &
                       temp, n_ao, 0.0_rp, projected_matrix(:, :, i), n_ao)
        end do
        deallocate(proj_v, temp)

    end function project_ov

    function project_symm(x_full, dm_oao) result(projected_matrix)
        !
        ! this function projects an antisymmetric orbital-rotation matrix onto the
        ! occupied-virtual and virtual-occupied subspace of the provided density matrix
        ! and returns the result in symmetric form, i.e. the density matrix response to
        ! the rotation, discarding the redundant occupied-occupied and virtual-virtual
        ! contributions
        !
        real(rp), intent(in) :: x_full(:, :, :), dm_oao(:, :, :)
        real(rp), allocatable :: projected_matrix(:, :, :)

        integer(ip) :: n_ao, i
        real(rp), allocatable :: temp(:, :)
        external :: dgemm

        ! number of AOs
        n_ao = size(x_full, 1)

        allocate(projected_matrix(n_ao, n_ao, size(x_full, 3)), temp(n_ao, n_ao))
        do i = 1, size(x_full, 3)
            ! construct product of density matrix and trial vector D*X
            call dgemm("N", "N", n_ao, n_ao, n_ao, 1.0_rp, dm_oao(:, :, i), n_ao, &
                       x_full(:, :, i), n_ao, 0.0_rp, temp, n_ao)

            ! symmetrize to get density matrix response
            projected_matrix(:, :, i) = temp
            call add_transpose(projected_matrix(:, :, i), 1.0_rp, 1.0_rp)
        end do
        deallocate(temp)

    end function project_symm

    subroutine purify(dm)
        !
        ! this subroutine purifies the density matrix of every particle channel
        ! (dm_purified = 3*dm^2 - 2*dm^3)
        !
        real(rp), intent(inout) :: dm(:, :, :)

        real(rp), allocatable :: dm_squared(:, :), dm_cubed(:, :)
        integer(ip) :: n, i
        external :: dgemm

        ! size
        n = size(dm, 1)

        ! allocate arrays
        allocate(dm_squared(n, n), dm_cubed(n, n))

        do i = 1, size(dm, 3)
            ! square density matrix
            call dgemm("N", "N", n, n, n, 1.0_rp, dm(:, :, i), n, dm(:, :, i), n, &
                       0.0_rp, dm_squared, n)

            ! cube density matrix
            call dgemm("N", "N", n, n, n, 1.0_rp, dm_squared, n, dm(:, :, i), n, &
                       0.0_rp, dm_cubed, n)

            ! purify density matrix
            dm(:, :, i) = 3.0_rp * dm_squared - 2.0_rp * dm_cubed
        end do
        deallocate(dm_squared, dm_cubed)

    end subroutine purify

    function symmetric_transformation(trans_matrix, matrix) result(matrix_transformed)
        !
        ! this function performs a symmetric transformation (X' = U * X * U)
        !
        real(rp), intent(in) :: trans_matrix(:, :), matrix(:, :, :)
        real(rp), allocatable :: matrix_transformed(:, :, :)

        real(rp), allocatable :: temp(:, :)
        integer(ip) :: n, i
        external :: dgemm

        n = size(matrix, 1)

        allocate(temp(n, n), matrix_transformed(n, n, size(matrix, 3)))
        do i = 1, size(matrix, 3)
            call dgemm("N", "N", n, n, n, 1.0_rp, trans_matrix, n, matrix(:, :, i), n, &
                       0.0_rp, temp, n)
            call dgemm("N", "N", n, n, n, 1.0_rp, temp, n, trans_matrix, n, 0.0_rp, &
                       matrix_transformed(:, :, i), n)
        end do
        deallocate(temp)

    end function symmetric_transformation

    function unpack_asymm(matrix_nonred, n_particle, n_ao) result(matrix)
        !
        ! this function unpacks an antisymmetric matrix and returns the resulting
        ! unpacked matrix, every element of the strictly upper triangle and its negated
        ! mirror element in one pass, in square tiles, so that the elements of the
        ! lower triangle, which lie across columns, stay in cache
        !
        real(rp), intent(in) :: matrix_nonred(:)
        integer(ip), intent(in) :: n_particle, n_ao
        real(rp), allocatable :: matrix(:, :, :)

        integer(ip) :: i, j, k, i_tile, j_tile, offset

        ! unpack the parameters of every particle channel, of which column j holds the
        ! j - 1 above the diagonal, after the (j - 1) (j - 2) / 2 of the columns before
        allocate(matrix(n_ao, n_ao, n_particle))
        do k = 1, n_particle
            offset = (k - 1) * n_ao * (n_ao - 1) / 2
            do j_tile = 1, n_ao, transpose_tile
                do i_tile = 1, j_tile, transpose_tile
                    do j = j_tile, min(j_tile + transpose_tile - 1, n_ao)
                        do i = i_tile, min(i_tile + transpose_tile - 1, j - 1)
                            matrix(i, j, k) = &
                                matrix_nonred(offset + (j - 1) * (j - 2) / 2 + i)
                            matrix(j, i, k) = -matrix(i, j, k)
                        end do
                    end do
                end do
            end do
            do j = 1, n_ao
                matrix(j, j, k) = 0.0_rp
            end do
        end do

    end function unpack_asymm

    function pack_asymm(matrix, n_param) result(matrix_nonred)
        !
        ! this function packs the upper triangles of the antisymmetric matrices of every
        ! particle channel into a parameter vector
        !
        real(rp), intent(in) :: matrix(:, :, :)
        integer(ip), intent(in) :: n_param
        real(rp), allocatable :: matrix_nonred(:)

        integer(ip) :: idx, j, k

        ! allocate non-redundant parameter vector
        allocate(matrix_nonred(n_param))

        ! pack the strictly upper triangle of every particle channel, one contiguous
        ! column at a time
        idx = 0
        do k = 1, size(matrix, 3, kind=ip)
            do j = 1, size(matrix, 2, kind=ip)
                matrix_nonred(idx + 1:idx + j - 1) = matrix(:j - 1, j, k)
                idx = idx + j - 1
            end do
        end do

    end function pack_asymm

    subroutine add_transpose(matrix, alpha, beta)
        !
        ! this subroutine replaces a square matrix M in place by alpha M + beta M^T,
        ! pair by pair of the elements mirrored across the diagonal, in square tiles,
        ! so that the elements of the lower triangle, which lie across columns, stay in
        ! cache, unlike in an element-wise transposition
        !
        real(rp), intent(inout) :: matrix(:, :)
        real(rp), intent(in) :: alpha, beta

        integer(ip) :: n, i, j, i_tile, j_tile
        real(rp) :: upper, lower

        ! size of the matrix
        n = size(matrix, 1, kind=ip)

        ! combine every pair of off-diagonal elements, tile by tile
        do j_tile = 1, n, transpose_tile
            do i_tile = 1, j_tile, transpose_tile
                do j = j_tile, min(j_tile + transpose_tile - 1, n)
                    do i = i_tile, min(i_tile + transpose_tile - 1, j - 1)
                        upper = matrix(i, j)
                        lower = matrix(j, i)
                        matrix(i, j) = alpha * upper + beta * lower
                        matrix(j, i) = alpha * lower + beta * upper
                    end do
                end do
            end do
        end do

        ! scale the diagonal, which is its own transpose
        do j = 1, n
            matrix(j, j) = (alpha + beta) * matrix(j, j)
        end do

    end subroutine add_transpose

    function pack_add_transpose(matrix, alpha, beta, n_param) result(matrix_nonred)
        !
        ! this function packs the strictly upper triangles of alpha M + beta M^T of the
        ! matrices M of every particle channel into a parameter vector, which is that
        ! of an antisymmetric matrix for alpha = -beta, without forming them, in square
        ! tiles, so that the elements of the lower triangle, which lie across columns,
        ! stay in cache
        !
        real(rp), intent(in) :: matrix(:, :, :)
        real(rp), intent(in) :: alpha, beta
        integer(ip), intent(in) :: n_param
        real(rp), allocatable :: matrix_nonred(:)

        integer(ip) :: n, i, j, k, i_tile, j_tile, offset

        ! size of the matrices
        n = size(matrix, 1, kind=ip)

        ! pack the combined elements of every particle channel, of which column j holds
        ! the j - 1 above the diagonal, after the (j - 1) (j - 2) / 2 of the columns
        ! before
        allocate(matrix_nonred(n_param))
        do k = 1, size(matrix, 3, kind=ip)
            offset = (k - 1) * n * (n - 1) / 2
            do j_tile = 1, n, transpose_tile
                do i_tile = 1, j_tile, transpose_tile
                    do j = j_tile, min(j_tile + transpose_tile - 1, n)
                        do i = i_tile, min(i_tile + transpose_tile - 1, j - 1)
                            matrix_nonred(offset + (j - 1) * (j - 2) / 2 + i) = &
                                alpha * matrix(i, j, k) + beta * matrix(j, i, k)
                        end do
                    end do
                end do
            end do
        end do

    end function pack_add_transpose

end module otr_oao
