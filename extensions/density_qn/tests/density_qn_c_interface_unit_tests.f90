! Copyright (C) 2025- Jonas Greiner
!
! This Source Code Form is subject to the terms of the Mozilla Public
! License, v. 2.0. If a copy of the MPL was not distributed with this
! file, You can obtain one at http://mozilla.org/MPL/2.0/.

module otr_density_qn_c_interface_unit_tests

    use opentrustregion_core, only: rp, ip, stderr
    use c_interface, only: c_rp, c_ip
    use otr_density_qn_c_interface, only: density_qn_evaluate_dm_c_type
    use, intrinsic :: iso_c_binding, only: c_associated, c_bool, c_ptr, c_funptr, &
                                           c_funloc, c_loc, c_f_pointer, c_null_ptr, &
                                           c_null_funptr

    implicit none

    ! create function pointers to ensure that routines comply with interface
    procedure(density_qn_evaluate_dm_c_type), pointer :: &
        mock_density_qn_evaluate_dm_cs_ptr => mock_density_qn_evaluate_dm_cs
    procedure(density_qn_evaluate_dm_c_type), pointer :: &
        mock_density_qn_evaluate_dm_os_ptr => mock_density_qn_evaluate_dm_os

contains

    function mock_density_qn_evaluate_dm_cs(dm_ao, energy, fock, v_coulomb, &
                                            v_exchange, v_nonlinear, context_c) &
        result(error) bind(C)
        !
        ! this subroutine is a test subroutine for the density matrix evaluating C
        ! function with separate Coulomb, exact-exchange and non-linear potential
        ! contributions for the closed-shell case
        !
        use otr_common_test_reference, only: n_ao
        use otr_density_qn_test_reference, only: density_qn_evaluate_dm_factors
        use otr_common_unit_tests, only: record_mock_call
        use test_reference, only: check_host_context_c, host_context_error

        real(c_rp), intent(in), target :: dm_ao(*)
        real(c_rp), intent(out) :: energy
        real(c_rp), intent(out), optional :: fock(*), v_coulomb(*), v_exchange(*), &
                                             v_nonlinear(*)
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        integer(c_ip) :: flat_len = n_ao**2

        ! check host context
        call check_host_context_c(context_c)

        call record_mock_call(merge(1_ip, 0_ip, present(fock)) + merge( &
            2_ip, 0_ip, present(v_coulomb)) + merge(4_ip, 0_ip, present(v_exchange)) + &
                              merge(8_ip, 0_ip, present(v_nonlinear)))
        energy = sum(dm_ao(:flat_len))
        if (present(fock)) &
            fock(:flat_len) = density_qn_evaluate_dm_factors(1) * dm_ao(:flat_len)
        if (present(v_coulomb)) &
            v_coulomb(:flat_len) = density_qn_evaluate_dm_factors(2) * dm_ao(:flat_len)
        if (present(v_exchange)) &
            v_exchange(:flat_len) = density_qn_evaluate_dm_factors(3) * dm_ao(:flat_len)
        if (present(v_nonlinear)) v_nonlinear(:flat_len) = &
            density_qn_evaluate_dm_factors(4) * dm_ao(:flat_len)

        error = host_context_error(context_c)

    end function mock_density_qn_evaluate_dm_cs

    function mock_density_qn_evaluate_dm_os(dm_ao, energy, fock, v_coulomb, &
                                            v_exchange, v_nonlinear, context_c) &
        result(error) bind(C)
        !
        ! this subroutine is a test subroutine for the density matrix evaluating C
        ! function with separate Coulomb, exact-exchange and non-linear potential
        ! contributions for the open-shell case
        !
        use otr_common_test_reference, only: n_ao, n_particle
        use otr_density_qn_test_reference, only: density_qn_evaluate_dm_factors
        use otr_common_unit_tests, only: record_mock_call
        use test_reference, only: check_host_context_c, host_context_error

        real(c_rp), intent(in), target :: dm_ao(*)
        real(c_rp), intent(out) :: energy
        real(c_rp), intent(out), optional :: fock(*), v_coulomb(*), v_exchange(*), &
                                             v_nonlinear(*)
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        integer(c_ip) :: flat_len = n_ao**2 * n_particle

        ! check host context
        call check_host_context_c(context_c)

        call record_mock_call(merge(1_ip, 0_ip, present(fock)) + merge( &
            2_ip, 0_ip, present(v_coulomb)) + merge(4_ip, 0_ip, present(v_exchange)) + &
                              merge(8_ip, 0_ip, present(v_nonlinear)))
        energy = sum(dm_ao(:flat_len))
        if (present(fock)) &
            fock(:flat_len) = density_qn_evaluate_dm_factors(1) * dm_ao(:flat_len)
        if (present(v_coulomb)) &
            v_coulomb(:flat_len) = density_qn_evaluate_dm_factors(2) * dm_ao(:flat_len)
        if (present(v_exchange)) &
            v_exchange(:flat_len) = density_qn_evaluate_dm_factors(3) * dm_ao(:flat_len)
        if (present(v_nonlinear)) v_nonlinear(:flat_len) = &
            density_qn_evaluate_dm_factors(4) * dm_ao(:flat_len)

        error = host_context_error(context_c)

    end function mock_density_qn_evaluate_dm_os

    logical(c_bool) function test_density_qn_factory_c_wrapper() bind(C)
        !
        ! this function tests the C wrapper for the density QN factory on a
        ! closed-shell MO object and an open-shell OAO object, held by holders whose
        ! level of the solver is the context of the C solver settings
        !
        use opentrustregion_core, only: verbosity_error
        use c_interface, only: solver_settings_type_c, solver_state_type_c
        use otr_common, only: extension_type, orbital_basis_type
        use otr_common_c_interface, only: extension_holder_type
        use otr_mo, only: mo_type
        use otr_oao, only: oao_type
        use otr_density_qn, only: &
            standard_density_qn_factory_common => density_qn_factory_common, &
            error_density_qn
        use otr_density_qn_c_interface, only: &
            density_qn_settings_type_c, density_qn_c_callbacks_type, &
            density_qn_factory_common, density_qn_factory_c_wrapper
        use otr_density_qn_mock, only: &
            mock_density_qn_factory_common, mock_density_qn_factory_error, &
            mock_density_qn_factory_defaults, received_density_qn_level, test_passed
        use otr_density_qn_test_reference, only: get_reference_density_qn_values
        use otr_common_c_interface_unit_tests, only: check_c_factory_wiring, &
                                                     setup_unwired_solver_settings_c
        use c_interface_unit_tests, only: mock_logger, mock_update_orbs, mock_obj_func
        use test_reference, only: arm_host_context_c, host_context, host_context_reached

        type(extension_holder_type), target :: orbitals_holder
        class(extension_type), allocatable, target :: orbitals
        type(c_funptr) :: evaluate_dm_c_funptr, update_orbs_c_funptr, obj_func_c_funptr
        type(density_qn_settings_type_c) :: settings_c
        type(solver_settings_type_c) :: solver_settings_c
        type(solver_state_type_c), target :: state_c
        type(c_ptr) :: extension_c
        type(extension_holder_type), pointer :: holder
        integer(ip) :: n_particle, i_case
        integer(c_ip) :: error_c, verbose
        character(len=:), allocatable :: case_name
        character(len=34), parameter :: default_cases(2) = &
            [character(len=34) :: "settings that were not initialized", "no settings"]
        character(len=*), parameter :: missing_input_names(2) = &
            [character(len=38) :: "a record of the state", &
             "a density matrix evaluating function"]
        character(len=*), parameter :: unwired_cases(2) = &
            [character(len=42) :: "no factory wired", &
             "with the preconditioner but no context"]

        ! assume tests pass
        test_density_qn_factory_c_wrapper = .true.

        ! inject mock function
        density_qn_factory_common => mock_density_qn_factory_common

        ! associate optional settings with the reference values
        call get_reference_density_qn_values(settings_c)
        settings_c%logger = c_funloc(mock_logger)

        ! the factory builds on a closed-shell MO object and on an open-shell OAO
        ! object
        do n_particle = 1, 2
            if (allocated(orbitals)) deallocate(orbitals)
            if (n_particle == 1) then
                case_name = "closed-shell MO"
                allocate(mo_type :: orbitals)
                evaluate_dm_c_funptr = c_funloc(mock_density_qn_evaluate_dm_cs)
            else
                case_name = "open-shell OAO"
                allocate(oao_type :: orbitals)
                evaluate_dm_c_funptr = c_funloc(mock_density_qn_evaluate_dm_os)
            end if
            select type (orbitals)
            class is (orbital_basis_type)
                orbitals%n_particle = n_particle
            end select
            orbitals%solver_level%extension => orbitals
            orbitals_holder%solver_level%level => orbitals%solver_level

            ! arm the host context of the density QN settings, which the logging and
            ! density matrix evaluating functions receive
            call arm_host_context_c(settings_c%context)
            call setup_orbitals_settings_c()

            ! call density QN factory C wrapper
            test_passed = .false.
            error_c = density_qn_factory_c_wrapper( &
                evaluate_dm_c_funptr, update_orbs_c_funptr, obj_func_c_funptr, &
                extension_c, solver_settings_c, c_loc(state_c), settings_c)

            ! check if the mock factory received the correct input, which includes the
            ! level of the orbital basis object, and called the logging function
            if (.not. test_passed .or. &
                .not. associated(received_density_qn_level, orbitals%solver_level)) then
                test_density_qn_factory_c_wrapper = .false.
                write(stderr, *) "test_density_qn_factory_c_wrapper failed: Mock "// &
                    "factory received wrong input for the "//case_name//" case."
            end if
            if (.not. host_context%logger_called) then
                test_density_qn_factory_c_wrapper = .false.
                write(stderr, *) "test_density_qn_factory_c_wrapper failed: Called "// &
                    "logging subroutine wrong for the "//case_name//" case."
            end if

            ! check that the host context reached the callback functions unchanged
            if (.not. host_context_reached("density_qn_factory_c_wrapper")) &
                test_density_qn_factory_c_wrapper = .false.

            ! check if output variables are as expected, the returned extension being
            ! the holder, whose inspection would crash without one
            if (error_c /= 0 .or. .not. c_associated(extension_c)) then
                write(stderr, *) "test_density_qn_factory_c_wrapper failed: Error "// &
                    "returned or no extension returned for the "//case_name//" case."
                test_density_qn_factory_c_wrapper = .false.
                cycle
            end if
            call c_f_pointer(extension_c, holder)

            ! check that the holder holds the bundle of the density matrix evaluating
            ! function
            select type (callbacks => holder%extension_callbacks)
            type is (density_qn_c_callbacks_type)
                if (.not. (associated(callbacks%evaluate_dm, &
                                      mock_density_qn_evaluate_dm_cs) .or. &
                           associated(callbacks%evaluate_dm, &
                                      mock_density_qn_evaluate_dm_os))) then
                    write(stderr, *) "test_density_qn_factory_c_wrapper failed: "// &
                        "Density matrix evaluating function not held for the "// &
                        case_name//" case."
                    test_density_qn_factory_c_wrapper = .false.
                end if
            class default
                write(stderr, *) "test_density_qn_factory_c_wrapper failed: Bundle "// &
                    "of the callback functions not held for the "//case_name//" case."
                test_density_qn_factory_c_wrapper = .false.
            end select

            ! check that the factory wired the settings of the holder with an object,
            ! which reads the state of the holder, that the holder holds the host's
            ! record of the state, and that the factory returned the C wrappers of the
            ! object and wired the solver settings with its holder
            if (.not. check_c_factory_wiring( &
                "density_qn_factory_c_wrapper", holder, state_c, update_orbs_c_funptr, &
                obj_func_c_funptr, solver_settings_c, case_name)) &
                test_density_qn_factory_c_wrapper = .false.
            if (c_associated(extension_c)) then
                call c_f_pointer(extension_c, holder)
                deallocate(holder)
            end if

            ! call the factory with a mock factory which produces an error, which has
            ! to be returned without functions, an extension or writing back the solver
            ! settings
            call setup_orbitals_settings_c()
            update_orbs_c_funptr = c_funloc(mock_update_orbs)
            obj_func_c_funptr = c_funloc(mock_obj_func)
            extension_c = c_loc(state_c)
            mock_density_qn_factory_error = 1
            error_c = density_qn_factory_c_wrapper( &
                evaluate_dm_c_funptr, update_orbs_c_funptr, obj_func_c_funptr, &
                extension_c, solver_settings_c, c_loc(state_c), settings_c)
            mock_density_qn_factory_error = 0
            if (error_c /= 1 .or. c_associated(update_orbs_c_funptr) .or. &
                c_associated(obj_func_c_funptr) .or. c_associated(extension_c) .or. &
                .not. c_associated(solver_settings_c%context, &
                                   c_loc(orbitals_holder%solver_level))) then
                test_density_qn_factory_c_wrapper = .false.
                write(stderr, *) "test_density_qn_factory_c_wrapper failed: Error "// &
                    "of the factory not passed on for the "//case_name//" case."
            end if
        end do

        ! call the factory with settings that were not initialized and without any, for
        ! which the factory is handed the default settings with the context through
        ! which the density matrix evaluating function is found, which the mock checks,
        ! and the bundle keeps no logging function or host context
        do i_case = 1, size(default_cases)
            call setup_orbitals_settings_c()
            mock_density_qn_factory_defaults = .true.
            test_passed = .false.
            if (i_case == 1) then
                settings_c%initialized = .false.
                error_c = density_qn_factory_c_wrapper( &
                    evaluate_dm_c_funptr, update_orbs_c_funptr, obj_func_c_funptr, &
                    extension_c, solver_settings_c, c_loc(state_c), settings_c)
                settings_c%initialized = .true.
            else
                error_c = density_qn_factory_c_wrapper( &
                    evaluate_dm_c_funptr, update_orbs_c_funptr, obj_func_c_funptr, &
                    extension_c, solver_settings_c, c_loc(state_c))
            end if
            mock_density_qn_factory_defaults = .false.
            if (error_c /= 0 .or. .not. test_passed) then
                write(stderr, *) "test_density_qn_factory_c_wrapper failed: "// &
                    "Default settings not handed to the factory for "// &
                    trim(default_cases(i_case))//"."
                test_density_qn_factory_c_wrapper = .false.
            else
                call c_f_pointer(extension_c, holder)
                select type (callbacks => holder%extension_callbacks)
                type is (density_qn_c_callbacks_type)
                    if (associated(callbacks%logger) .or. &
                        c_associated(callbacks%host_context)) then
                        write(stderr, *) "test_density_qn_factory_c_wrapper "// &
                            "failed: Logging function or host context kept for "// &
                            trim(default_cases(i_case))//"."
                        test_density_qn_factory_c_wrapper = .false.
                    end if
                end select
            end if
            if (c_associated(extension_c)) then
                call c_f_pointer(extension_c, holder)
                deallocate(holder)
            end if
        end do

        ! call the factory for C solver settings no factory wired, whose context, which
        ! here is the address of a level of a holder, belongs to the host and must not
        ! be read, and for C solver settings with the wrapper of the preconditioner but
        ! without a context, for both of which the factory has to be handed no level
        do i_case = 1, size(unwired_cases)
            call setup_orbitals_settings_c()
            if (i_case == 1) then
                solver_settings_c%precond = c_null_funptr
            else
                solver_settings_c%context = c_null_ptr
            end if
            error_c = density_qn_factory_c_wrapper( &
                evaluate_dm_c_funptr, update_orbs_c_funptr, obj_func_c_funptr, &
                extension_c, solver_settings_c, c_loc(state_c), settings_c)
            if (associated(received_density_qn_level)) then
                write(stderr, *) "test_density_qn_factory_c_wrapper failed: Level "// &
                    "handed to the factory for C solver settings "// &
                    trim(unwired_cases(i_case))//"."
                test_density_qn_factory_c_wrapper = .false.
            end if
            if (c_associated(extension_c)) then
                call c_f_pointer(extension_c, holder)
                deallocate(holder)
            end if
        end do

        ! call the factory without a record of the state and without the density matrix
        ! evaluating function in turn, with only error messages passed to the logging
        ! function, which has to produce an error with an error message without calling
        ! the factory or returning functions or an extension, which are set beforehand
        verbose = settings_c%verbose
        settings_c%verbose = int(verbosity_error, kind=c_ip)
        do i_case = 1, size(missing_input_names)
            call arm_host_context_c(settings_c%context)
            call setup_orbitals_settings_c()
            update_orbs_c_funptr = c_funloc(mock_update_orbs)
            obj_func_c_funptr = c_funloc(mock_obj_func)
            extension_c = c_loc(state_c)
            test_passed = .false.
            error_c = density_qn_factory_c_wrapper( &
                merge(c_null_funptr, evaluate_dm_c_funptr, i_case == 2), &
                update_orbs_c_funptr, obj_func_c_funptr, extension_c, &
                solver_settings_c, merge(c_null_ptr, c_loc(state_c), i_case == 1), &
                settings_c)
            if (error_c /= error_density_qn + 1 .or. test_passed .or. &
                c_associated(update_orbs_c_funptr) .or. &
                c_associated(obj_func_c_funptr) .or. c_associated(extension_c)) then
                write(stderr, *) "test_density_qn_factory_c_wrapper failed: No "// &
                    "error produced without "//trim(missing_input_names(i_case))//"."
                test_density_qn_factory_c_wrapper = .false.
            end if
            if (host_context%n_messages == 0) then
                write(stderr, *) "test_density_qn_factory_c_wrapper failed: No "// &
                    "error message printed without "// &
                    trim(missing_input_names(i_case))//"."
                test_density_qn_factory_c_wrapper = .false.
            end if
        end do
        settings_c%verbose = verbose
        deallocate(orbitals)

        ! restore the procedure pointer so later tests do not inherit the mock
        density_qn_factory_common => standard_density_qn_factory_common

    contains

        subroutine setup_orbitals_settings_c()
            !
            ! this subroutine sets up C solver settings as the MO or OAO factory wired
            ! them, with the wrapper of the preconditioner, which every factory wires,
            ! and the address of the level of the solver of the holder of the orbital
            ! basis object as context
            !
            use otr_common_c_interface, only: precond_c_wrapper

            call setup_unwired_solver_settings_c(solver_settings_c)
            solver_settings_c%precond = c_funloc(precond_c_wrapper)
            solver_settings_c%context = c_loc(orbitals_holder%solver_level)

        end subroutine setup_orbitals_settings_c

    end function test_density_qn_factory_c_wrapper

    logical(c_bool) function test_density_qn_evaluate_dm_cs_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the density matrix evaluating C
        ! function with Coulomb, exact-exchange and non-linear potential contributions
        ! for the closed-shell case
        !
        use otr_density_qn, only: density_qn_evaluate_dm_cs_type
        use otr_density_qn_c_interface, only: density_qn_c_callbacks_type, &
                                              density_qn_evaluate_dm_cs_f_wrapper
        use otr_density_qn_test_reference, only: check_density_qn_evaluate_dm_cs_funptr
        use otr_common_unit_tests, only: mock_requests
        use otr_common_test_reference, only: n_ao
        use test_reference, only: arm_host_context_c, host_context_reached, host_context

        type(density_qn_c_callbacks_type), target :: callbacks
        procedure(density_qn_evaluate_dm_cs_type), pointer :: evaluate_dm_cs_funptr
        class(*), pointer :: context
        real(rp) :: dm(n_ao, n_ao), energy
        integer(ip) :: request, error

        ! assume tests pass
        test_density_qn_evaluate_dm_cs_f_wrapper = .true.

        ! inject mock C function and hand the bundle to the wrapper as its context
        callbacks%evaluate_dm => mock_density_qn_evaluate_dm_cs
        call arm_host_context_c(callbacks%host_context)
        context => callbacks

        ! get pointer to subroutine
        evaluate_dm_cs_funptr => density_qn_evaluate_dm_cs_f_wrapper

        ! test density matrix evaluating wrapper, which is called once for every
        ! combination of requested outputs and has to pass each on to the C function
        ! unchanged
        mock_requests = [integer(ip) :: ]
        if (.not. check_density_qn_evaluate_dm_cs_funptr( &
            evaluate_dm_cs_funptr, "density_qn_evaluate_dm_cs_f_wrapper", "", &
            context)) test_density_qn_evaluate_dm_cs_f_wrapper = .false.
        if (size(mock_requests) /= 16 .or. &
            .not. all([(any(mock_requests == request), request=0, 15)])) then
            write(stderr, *) "test_density_qn_evaluate_dm_cs_f_wrapper failed: "// &
                "Outputs passed on to density matrix evaluating C function for "// &
                "closed-shell case wrong."
            test_density_qn_evaluate_dm_cs_f_wrapper = .false.
        end if

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("density_qn_evaluate_dm_cs_f_wrapper")) &
            test_density_qn_evaluate_dm_cs_f_wrapper = .false.

        ! a C function that fails has to have its error returned
        call arm_host_context_c(callbacks%host_context)
        host_context%mock_error = 3
        dm = 0.0_rp
        call density_qn_evaluate_dm_cs_f_wrapper(dm, energy, error=error, &
                                                 context=context)
        if (error /= 3) then
            write(stderr, *) "test_density_qn_evaluate_dm_cs_f_wrapper failed: "// &
                "Error of the C function not returned."
            test_density_qn_evaluate_dm_cs_f_wrapper = .false.
        end if

    end function test_density_qn_evaluate_dm_cs_f_wrapper

    logical(c_bool) function test_density_qn_evaluate_dm_os_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the density matrix evaluating C
        ! function with Coulomb, exact-exchange and non-linear potential contributions
        ! for the open-shell case
        !
        use otr_density_qn, only: density_qn_evaluate_dm_os_type
        use otr_density_qn_c_interface, only: density_qn_c_callbacks_type, &
                                              density_qn_evaluate_dm_os_f_wrapper
        use otr_density_qn_test_reference, only: check_density_qn_evaluate_dm_os_funptr
        use otr_common_unit_tests, only: mock_requests
        use otr_common_test_reference, only: n_ao, n_particle
        use test_reference, only: arm_host_context_c, host_context_reached, host_context

        type(density_qn_c_callbacks_type), target :: callbacks
        procedure(density_qn_evaluate_dm_os_type), pointer :: evaluate_dm_os_funptr
        class(*), pointer :: context
        real(rp) :: dm(n_ao, n_ao, n_particle), energy
        integer(ip) :: request, error

        ! assume tests pass
        test_density_qn_evaluate_dm_os_f_wrapper = .true.

        ! inject mock C function and hand the bundle to the wrapper as its context
        callbacks%evaluate_dm => mock_density_qn_evaluate_dm_os
        call arm_host_context_c(callbacks%host_context)
        context => callbacks

        ! get pointer to subroutine
        evaluate_dm_os_funptr => density_qn_evaluate_dm_os_f_wrapper

        ! test density matrix evaluating wrapper, which is called once for every
        ! combination of requested outputs and has to pass each on to the C function
        ! unchanged
        mock_requests = [integer(ip) :: ]
        if (.not. check_density_qn_evaluate_dm_os_funptr( &
            evaluate_dm_os_funptr, "density_qn_evaluate_dm_os_f_wrapper", "", &
            context)) test_density_qn_evaluate_dm_os_f_wrapper = .false.
        if (size(mock_requests) /= 16 .or. &
            .not. all([(any(mock_requests == request), request=0, 15)])) then
            write(stderr, *) "test_density_qn_evaluate_dm_os_f_wrapper failed: "// &
                "Outputs passed on to density matrix evaluating C function for "// &
                "open-shell case wrong."
            test_density_qn_evaluate_dm_os_f_wrapper = .false.
        end if

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("density_qn_evaluate_dm_os_f_wrapper")) &
            test_density_qn_evaluate_dm_os_f_wrapper = .false.

        ! a C function that fails has to have its error returned
        call arm_host_context_c(callbacks%host_context)
        host_context%mock_error = 3
        dm = 0.0_rp
        call density_qn_evaluate_dm_os_f_wrapper(dm, energy, error=error, &
                                                 context=context)
        if (error /= 3) then
            write(stderr, *) "test_density_qn_evaluate_dm_os_f_wrapper failed: "// &
                "Error of the C function not returned."
            test_density_qn_evaluate_dm_os_f_wrapper = .false.
        end if

        ! a context that is no bundle has to produce an error
        context => null()
        call density_qn_evaluate_dm_os_f_wrapper(dm, energy, error=error, &
                                                 context=context)
        if (error == 0) then
            write(stderr, *) "test_density_qn_evaluate_dm_os_f_wrapper failed: No "// &
                "error produced without a bundle."
            test_density_qn_evaluate_dm_os_f_wrapper = .false.
        end if

    end function test_density_qn_evaluate_dm_os_f_wrapper

    logical(c_bool) function test_init_density_qn_settings_c() bind(C)
        !
        ! this function tests that the density QN settings initialization routine
        ! correctly initializes all settings to their default values
        !
        use otr_density_qn_c_interface, only: density_qn_settings_type_c, &
                                              init_density_qn_settings_c
        use otr_density_qn, only: default_density_qn_settings
        use otr_density_qn_test_reference, only: operator(/=)

        type(density_qn_settings_type_c) :: settings

        ! assume test passes
        test_init_density_qn_settings_c = .true.

        ! initialize settings
        call init_density_qn_settings_c(settings)

        ! check settings
        if (settings /= default_density_qn_settings) then
            write(stderr, *) "test_init_density_qn_settings_c failed: Settings not "// &
                "initialized correctly."
            test_init_density_qn_settings_c = .false.
        end if

    end function test_init_density_qn_settings_c

    logical(c_bool) function test_assign_density_qn_f_c() bind(C)
        !
        ! this function tests that the function that converts density QN settings from
        ! C to Fortran correctly perform this conversion
        !
        use otr_density_qn_c_interface, only: density_qn_settings_type_c, assignment(=)
        use otr_density_qn, only: density_qn_settings_type, default_density_qn_settings
        use otr_density_qn_test_reference, only: get_reference_density_qn_values, &
                                                 ref_density_qn_settings, operator(/=)
        use c_interface, only: c_callbacks_type
        use c_interface_unit_tests, only: mock_logger
        use test_reference, only: arm_host_context_c, host_context, host_context_reached

        type(density_qn_settings_type_c) :: settings_c
        type(density_qn_settings_type) :: settings
        type(c_callbacks_type), target :: callbacks

        ! assume test passes
        test_assign_density_qn_f_c = .true.

        ! initialize the C settings with the reference values
        call get_reference_density_qn_values(settings_c)
        settings_c%logger = c_funloc(mock_logger)

        ! convert to Fortran settings and hand them the C logging function in a bundle
        ! through context, as the factory does
        settings = settings_c
        callbacks%logger => mock_logger
        settings%context => callbacks

        ! check logging function
        if (.not. associated(settings%logger)) then
            test_assign_density_qn_f_c = .false.
            write(stderr, *) "test_assign_density_qn_f_c failed: Logging function "// &
                "not associated with value."
        else
            call arm_host_context_c(callbacks%host_context)
            call settings%logger("test", settings%context)
            if (.not. host_context%logger_called) then
                test_assign_density_qn_f_c = .false.
                write(stderr, *) "test_assign_density_qn_f_c failed: Called "// &
                    "logging subroutine wrong."
            end if
            if (.not. host_context_reached("assign_density_qn_f_c")) &
                test_assign_density_qn_f_c = .false.
        end if

        ! check against reference values
        if (settings /= ref_density_qn_settings) then
            write(stderr, *) "test_assign_density_qn_f_c failed: Settings not "// &
                "converted correctly."
            test_assign_density_qn_f_c = .false.
        end if

        ! convert C settings with a logging function that were not initialized, the
        ! custom values and logging function they still carry have to be replaced by the
        ! default settings
        settings_c%initialized = .false.
        settings = settings_c
        if (associated(settings%logger) .or. settings /= default_density_qn_settings) &
            then
            write(stderr, *) "test_assign_density_qn_f_c failed: Settings that "// &
                "were not initialized not converted to default values."
            test_assign_density_qn_f_c = .false.
        end if

    end function test_assign_density_qn_f_c

    logical(c_bool) function test_assign_density_qn_c_f() bind(C)
        !
        ! this function tests that the function that converts density QN settings from
        ! Fortran to C correctly performs this conversion
        !
        use otr_density_qn, only: density_qn_settings_type, default_density_qn_settings
        use otr_density_qn_c_interface, only: density_qn_settings_type_c, assignment(=)
        use otr_density_qn_test_reference, only: &
            operator(/=), ref_density_qn_settings, get_reference_density_qn_values

        type(density_qn_settings_type) :: settings
        type(density_qn_settings_type_c) :: settings_c

        ! assume test passes
        test_assign_density_qn_c_f = .true.

        ! convert Fortran settings with the reference values to C settings which hold a
        ! logging function and a host context that the conversion has to discard
        settings = ref_density_qn_settings
        call get_reference_density_qn_values(settings_c)
        settings_c = settings

        ! check that no callback function pointers and host contexts are associated
        if (c_associated(settings_c%logger)) then
            test_assign_density_qn_c_f = .false.
            write(stderr, *) "test_assign_density_qn_c_f failed: Logger function "// &
                "associated."
        end if
        if (c_associated(settings_c%context)) then
            write(stderr, *) "test_assign_density_qn_c_f failed: Host context "// &
                "associated."
            test_assign_density_qn_c_f = .false.
        end if

        ! check against reference values
        if (settings_c /= ref_density_qn_settings) then
            write(stderr, *) "test_assign_density_qn_c_f failed: Settings not "// &
                "converted correctly."
            test_assign_density_qn_c_f = .false.
        end if

        ! check initialization flag
        if (.not. settings_c%initialized) then
            test_assign_density_qn_c_f = .false.
            write(stderr, *) "test_assign_density_qn_c_f failed: Settings not "// &
                "marked as initialized."
        end if

        ! convert the default settings into C settings which hold the reference values
        ! and are marked as not initialized, so that a field which is not converted,
        ! including the initialized flag, keeps a value that differs from the expected
        ! one
        call get_reference_density_qn_values(settings_c)
        settings_c%initialized = .false.
        settings = default_density_qn_settings
        settings_c = settings
        if (settings_c /= default_density_qn_settings) then
            write(stderr, *) "test_assign_density_qn_c_f failed: Default settings "// &
                "not converted correctly."
            test_assign_density_qn_c_f = .false.
        end if

    end function test_assign_density_qn_c_f

end module otr_density_qn_c_interface_unit_tests
