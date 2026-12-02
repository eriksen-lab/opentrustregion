! Copyright (C) 2025- Jonas Greiner
!
! This Source Code Form is subject to the terms of the Mozilla Public
! License, v. 2.0. If a copy of the MPL was not distributed with this
! file, You can obtain one at http://mozilla.org/MPL/2.0/.

module c_interface_unit_tests

    use opentrustregion_core, only: rp, ip, stderr
    use c_interface, only: c_rp, c_ip, update_orbs_c_type, hess_x_c_type, &
                           obj_func_c_type, precond_c_type, project_c_type, &
                           get_extra_trial_vectors_c_type, conv_check_c_type, &
                           logger_c_type
    use test_reference, only: is_close, n_param, n_param_c
    use, intrinsic :: iso_c_binding, only: &
        c_bool, c_ptr, c_loc, c_funptr, c_funloc, c_char, c_associated, c_null_ptr, &
        c_null_char, c_null_funptr, c_f_pointer, c_sizeof

    implicit none

    ! create function pointers to ensure that routines comply with interface
    procedure(update_orbs_c_type), pointer :: mock_update_orbs_ptr => mock_update_orbs
    procedure(update_orbs_c_type), pointer :: mock_update_orbs_no_hess_x_ptr => &
        mock_update_orbs_no_hess_x
    procedure(hess_x_c_type), pointer :: mock_hess_x_ptr => mock_hess_x
    procedure(obj_func_c_type), pointer :: mock_obj_func_ptr => mock_obj_func
    procedure(precond_c_type), pointer :: mock_precond_ptr => mock_precond
    procedure(project_c_type), pointer :: mock_project_ptr => mock_project
    procedure(conv_check_c_type), pointer :: mock_conv_check_ptr => mock_conv_check
    procedure(conv_check_c_type), pointer :: mock_conv_check_not_converged_ptr => &
        mock_conv_check_not_converged
    procedure(logger_c_type), pointer :: mock_logger_ptr => mock_logger
    procedure(precond_c_type), pointer :: mock_stability_precond_ptr => &
        mock_stability_precond
    procedure(project_c_type), pointer :: mock_stability_project_ptr => &
        mock_stability_project
    procedure(logger_c_type), pointer :: mock_stability_logger_ptr => &
        mock_stability_logger
    procedure(get_extra_trial_vectors_c_type), pointer :: &
        mock_get_extra_trial_vectors_ptr => mock_get_extra_trial_vectors
    procedure(conv_check_c_type), pointer :: mock_stability_conv_check_ptr => &
        mock_stability_conv_check
    procedure(hess_x_c_type), pointer :: mock_stability_hess_x_ptr => &
        mock_stability_hess_x
    procedure(hess_x_c_type), pointer :: mock_approx_hess_x_ptr => mock_approx_hess_x
    procedure(get_extra_trial_vectors_c_type), pointer :: &
        mock_stability_get_extra_trial_vectors_ptr => &
        mock_stability_get_extra_trial_vectors

contains

    function mock_update_orbs(kappa, func, grad, h_diag, hess_x_c_funptr, context_c) &
        result(error) bind(C)
        !
        ! this function is a test function for the orbital update C function
        !
        use test_reference, only: check_host_context_c, host_context_error

        real(c_rp), intent(in), target :: kappa(*)
        real(c_rp), intent(out) :: func
        real(c_rp), intent(out), target :: grad(*), h_diag(*)
        type(c_funptr), intent(inout) :: hess_x_c_funptr
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        ! check host context
        call check_host_context_c(context_c)

        func = sum(kappa(:n_param))

        grad(:n_param) = 2 * kappa(:n_param)

        h_diag(:n_param) = 3 * kappa(:n_param)

        hess_x_c_funptr = c_funloc(mock_hess_x)

        error = host_context_error(context_c)

    end function mock_update_orbs

    function mock_update_orbs_no_hess_x(kappa, func, grad, h_diag, hess_x_c_funptr, &
                                        context_c) result(error) bind(C)
        !
        ! this function is a test function for an orbital update C function which
        ! reports success but does not provide a Hessian linear transformation, so it
        ! leaves the function pointer as it received it, which the wrapper has to
        ! have cleared
        !
        real(c_rp), intent(in), target :: kappa(*)
        real(c_rp), intent(out) :: func
        real(c_rp), intent(out), target :: grad(*), h_diag(*)
        type(c_funptr), intent(inout) :: hess_x_c_funptr
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        type(c_funptr) :: received_hess_x_c_funptr

        received_hess_x_c_funptr = hess_x_c_funptr
        error = mock_update_orbs(kappa, func, grad, h_diag, hess_x_c_funptr, context_c)
        hess_x_c_funptr = received_hess_x_c_funptr
        if (c_associated(received_hess_x_c_funptr)) then
            write(stderr, *) "test_update_orbs_f_wrapper failed: Hessian linear "// &
                "transformation not cleared before the orbital update."
            error = 3
        end if

    end function mock_update_orbs_no_hess_x

    function mock_hess_x(x, hess_x, context_c) result(error) bind(C)
        !
        ! this function is a test function for the Hessian linear transformation C
        ! function
        !
        use test_reference, only: check_host_context_c, host_context_error

        real(c_rp), intent(in), target :: x(*)
        real(c_rp), intent(out), target :: hess_x(*)
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        ! check host context
        call check_host_context_c(context_c)

        hess_x(:n_param) = 4 * x(:n_param)

        error = host_context_error(context_c)

    end function mock_hess_x

    function mock_obj_func(kappa, func, context_c) result(error) bind(C)
        !
        ! this function is a test function for the C objective function
        !
        use test_reference, only: check_host_context_c, host_context_error

        real(c_rp), intent(in), target :: kappa(*)
        real(c_rp), intent(out) :: func
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        ! check host context
        call check_host_context_c(context_c)

        func = sum(kappa(:n_param))

        error = host_context_error(context_c)

    end function mock_obj_func

    function mock_precond(residual, mu, precond_residual, context_c) result(error) &
        bind(C)
        !
        ! this function is a test function for the C preconditioner function
        !
        use test_reference, only: check_host_context_c, host_context_error

        real(c_rp), intent(in), target :: residual(*)
        real(c_rp), intent(in) :: mu
        real(c_rp), intent(out), target :: precond_residual(*)
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        ! check host context
        call check_host_context_c(context_c)

        precond_residual(:n_param) = mu * residual(:n_param)

        error = host_context_error(context_c)

    end function mock_precond

    function mock_project(vector, context_c) result(error) bind(C)
        !
        ! this function is a test function for the C projection function
        !
        use test_reference, only: check_host_context_c, host_context_error

        real(c_rp), intent(inout), target :: vector(*)
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        ! check host context
        call check_host_context_c(context_c)

        vector(:n_param) = 2 * vector(:n_param)

        error = host_context_error(context_c)

    end function mock_project

    function mock_conv_check(converged, context_c) result(error) bind(C)
        !
        ! this function is a test function for the convergence check function
        !
        use test_reference, only: check_host_context_c, host_context_error

        logical(c_bool), intent(out) :: converged
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        ! check host context
        call check_host_context_c(context_c)

        converged = .true.

        error = host_context_error(context_c)

    end function mock_conv_check

    function mock_conv_check_not_converged(converged, context_c) result(error) bind(C)
        !
        ! this function is a test function for a convergence check function which
        ! reports that the optimization has not converged
        !
        use test_reference, only: check_host_context_c

        logical(c_bool), intent(out) :: converged
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        ! check host context
        call check_host_context_c(context_c)

        converged = .false.

        error = 0

    end function mock_conv_check_not_converged

    function mock_stability_hess_x(x, hess_x, context_c) result(error) bind(C)
        !
        ! this function is a test function for the C Hessian linear transformation of
        ! the stability check, which scales by a different factor than the one the
        ! orbital update returns, so that the two cannot be confused
        !
        use test_reference, only: check_host_context_c, host_context_error

        real(c_rp), intent(in), target :: x(*)
        real(c_rp), intent(out), target :: hess_x(*)
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        ! check host context
        call check_host_context_c(context_c)

        hess_x(:n_param) = 5 * x(:n_param)

        error = host_context_error(context_c)

    end function mock_stability_hess_x

    function mock_approx_hess_x(x, hess_x, context_c) result(error) bind(C)
        !
        ! this function is a test function for the C approximate Hessian linear
        ! transformation, which scales by a different factor than the other Hessian
        ! linear transformations, so that they cannot be confused
        !
        use test_reference, only: check_host_context_c, host_context_error

        real(c_rp), intent(in), target :: x(*)
        real(c_rp), intent(out), target :: hess_x(*)
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        ! check host context
        call check_host_context_c(context_c)

        hess_x(:n_param) = 6 * x(:n_param)

        error = host_context_error(context_c)

    end function mock_approx_hess_x

    function mock_get_extra_trial_vectors(trial_vectors, n_extra_trial_vectors_c, &
                                          context_c) result(error) bind(C)
        !
        ! this function is a test function for the C extra trial vector function
        !
        use test_reference, only: check_host_context_c, host_context_error, &
                                  n_extra_trial_vectors_c_ref => n_extra_trial_vectors_c

        real(c_rp), intent(out), target :: trial_vectors(*)
        integer(c_ip), intent(in), value :: n_extra_trial_vectors_c
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        integer(c_ip) :: i

        ! check host context
        call check_host_context_c(context_c)

        ! check the number of extra trial vectors, which is all the function knows of
        ! the size of the array, before writing them
        if (n_extra_trial_vectors_c /= n_extra_trial_vectors_c_ref) then
            write(stderr, *) "test_get_extra_trial_vectors_f_wrapper failed: "// &
                "Passed number of extra trial vectors wrong."
            error = 1
            return
        end if

        do i = 1, n_extra_trial_vectors_c
            trial_vectors((i - 1) * n_param + 1:i * n_param) = real(i, kind=c_rp)
        end do

        error = host_context_error(context_c)

    end function mock_get_extra_trial_vectors

    function mock_stability_conv_check(converged, context_c) result(error) bind(C)
        !
        ! this function is a test function for the C convergence check function of the
        ! stability check, which has to be a function distinct from the solver's
        !
        use test_reference, only: check_host_context_c, host_context_error

        logical(c_bool), intent(out) :: converged
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        ! check host context
        call check_host_context_c(context_c)

        converged = .true.

        error = host_context_error(context_c)

    end function mock_stability_conv_check

    subroutine mock_logger(message_c, context_c) bind(C)
        !
        ! this subroutine is a test subroutine for the C logging function
        !
        use opentrustregion_core, only: stability_settings_uninitialized_warning_msg
        use test_reference, only: host_context_type, check_host_context_c, &
                                  ref_character_from_c

        character(kind=c_char), intent(in) :: message_c(*)
        type(c_ptr), intent(in), value :: context_c

        character(len=4) :: message
        type(host_context_type), pointer :: context

        ! check host context
        call check_host_context_c(context_c)

        ! count every message in host context
        if (c_associated(context_c)) then
            call c_f_pointer(context_c, context)
            context%n_messages = context%n_messages + 1
        end if

        ! record call with null-terminated test message in host context
        message = transfer(message_c(1:4), message)
        if (message == "test" .and. message_c(5) == c_null_char .and. &
            c_associated(context_c)) then
            call c_f_pointer(context_c, context)
            context%logger_called = .true.
        end if

        ! record the warning about nested stability check settings that were not
        ! initialized in host context
        if (c_associated(context_c)) then
            if (ref_character_from_c(message_c) == &
                " "//stability_settings_uninitialized_warning_msg) then
                call c_f_pointer(context_c, context)
                context%stability_warning_logged = .true.
            end if
        end if

    end subroutine mock_logger

    function mock_stability_precond(residual, mu, precond_residual, context_c) &
        result(error) bind(C)
        !
        ! this function is a test function for a C preconditioner function the nested
        ! stability check settings provide of their own, which behaves like the
        ! solver's but is a different function
        !
        real(c_rp), intent(in), target :: residual(*)
        real(c_rp), intent(in) :: mu
        real(c_rp), intent(out), target :: precond_residual(*)
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        error = mock_precond(residual, mu, precond_residual, context_c)

    end function mock_stability_precond

    function mock_stability_project(vector, context_c) result(error) bind(C)
        !
        ! this function is a test function for a C projection function the nested
        ! stability check settings provide of their own, which behaves like the
        ! solver's but is a different function
        !
        real(c_rp), intent(inout), target :: vector(*)
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        error = mock_project(vector, context_c)

    end function mock_stability_project

    function mock_stability_get_extra_trial_vectors( &
        trial_vectors, n_extra_trial_vectors_c, context_c) result(error) bind(C)
        !
        ! this function is a test function for a C extra trial vector function the
        ! nested stability check settings provide of their own, which behaves like the
        ! solver's but is a different function
        !
        real(c_rp), intent(out), target :: trial_vectors(*)
        integer(c_ip), intent(in), value :: n_extra_trial_vectors_c
        type(c_ptr), intent(in), value :: context_c
        integer(c_ip) :: error

        error = mock_get_extra_trial_vectors(trial_vectors, n_extra_trial_vectors_c, &
                                             context_c)

    end function mock_stability_get_extra_trial_vectors

    subroutine mock_stability_logger(message_c, context_c) bind(C)
        !
        ! this subroutine is a test subroutine for a C logging function the nested
        ! stability check settings provide of their own, which behaves like the
        ! solver's but is a different function
        !
        character(kind=c_char), intent(in) :: message_c(*)
        type(c_ptr), intent(in), value :: context_c

        call mock_logger(message_c, context_c)

    end subroutine mock_stability_logger

    logical(c_bool) function test_solver_c_wrapper() bind(C)
        !
        ! this function tests the C wrapper for the solver
        !
        use opentrustregion_core, only: standard_solver => solver, &
                                        default_solver_settings, solver_state_type, &
                                        error_solver, verbosity_error
        use c_interface, only: solver_settings_type_c, solver_state_type_c, solver, &
                               solver_c_wrapper
        use opentrustregion_mock, only: &
            mock_solver, test_passed, mock_error, mock_solver_state, &
            received_solver_settings, received_callbacks, &
            received_stability_callbacks, solver_state_bundled
        use test_reference, only: host_context_type, get_reference_solver_values, &
                                  get_reference_solver_state_values, host_context, &
                                  arm_host_context_c, host_context_reached, &
                                  same_callbacks, unset_callbacks, &
                                  ref_solver_settings, operator(/=), operator(==)

        type(c_funptr) :: update_orbs_c_funptr, obj_func_c_funptr
        type(solver_settings_type_c) :: settings
        type(solver_state_type_c), target :: state
        type(host_context_type), target :: nested_host_context
        integer(c_ip) :: error
        integer(ip) :: i_case

        ! assume tests pass
        test_solver_c_wrapper = .true.

        ! inject mock function
        solver => mock_solver

        ! get C function pointers to Fortran functions
        update_orbs_c_funptr = c_funloc(mock_update_orbs)
        obj_func_c_funptr = c_funloc(mock_obj_func)

        ! associate optional settings with the reference values and with the callback
        ! functions and host contexts of the solver and of the nested stability check
        ! settings, which callback bundles these join is covered by the test of the
        ! conversion routine
        call get_reference_solver_values(settings)
        settings%precond = c_funloc(mock_precond)
        settings%project = c_funloc(mock_project)
        settings%get_extra_trial_vectors = c_funloc(mock_get_extra_trial_vectors)
        settings%conv_check = c_funloc(mock_conv_check)
        settings%stability_hess_x = c_funloc(mock_stability_hess_x)
        settings%logger = c_funloc(mock_logger)
        call arm_host_context_c(settings%context)
        settings%stability_settings%precond = c_funloc(mock_stability_precond)
        settings%stability_settings%project = c_funloc(mock_stability_project)
        settings%stability_settings%approx_hess_x = c_funloc(mock_approx_hess_x)
        settings%stability_settings%get_extra_trial_vectors = &
            c_funloc(mock_stability_get_extra_trial_vectors)
        settings%stability_settings%conv_check = c_funloc(mock_stability_conv_check)
        settings%stability_settings%logger = c_funloc(mock_stability_logger)
        settings%stability_settings%context = c_loc(nested_host_context)

        ! clear the result of the mock so that a missing call is detected, and start
        ! the state from the reference values so that a state that is not copied is
        ! detected
        test_passed = .false.
        call get_reference_solver_state_values(state)

        ! call solver
        error = solver_c_wrapper(update_orbs_c_funptr, obj_func_c_funptr, n_param_c, &
                                 settings, c_loc(state))

        ! check if logging subroutine was correctly called
        if (.not. host_context%logger_called) then
            write(stderr, *) "test_solver_c_wrapper failed: Called logging "// &
                "subroutine wrong."
            test_solver_c_wrapper = .false.
        end if

        ! check if optional settings are correctly passed
        if (received_solver_settings /= ref_solver_settings) then
            write(stderr, *) "test_solver_c_wrapper failed: Passed optional "// &
                "settings associated with wrong values."
            test_solver_c_wrapper = .false.
        end if

        ! check that the solver received the callback bundles of the converted
        ! settings, of which the nested one holds the nested settings' own callback
        ! functions and context and the Hessian linear transformation the orbital
        ! update returned
        if (.not. associated(received_callbacks%precond, mock_precond) .or. &
            .not. associated(received_stability_callbacks%precond, &
                             mock_stability_precond) .or. &
            .not. c_associated(received_stability_callbacks%host_context, &
                               c_loc(nested_host_context))) then
            write(stderr, *) "test_solver_c_wrapper failed: Callback bundles of "// &
                "the converted settings not passed."
            test_solver_c_wrapper = .false.
        end if
        if (.not. associated(received_stability_callbacks%hess_x, mock_hess_x)) then
            write(stderr, *) "test_solver_c_wrapper failed: Hessian linear "// &
                "transformation returned by orbital update not handed to internal "// &
                "stability check."
            test_solver_c_wrapper = .false.
        end if

        ! check if output variables are as expected
        if (error /= int(mock_error, kind=c_ip)) then
            write(stderr, *) "test_solver_c_wrapper failed: Produced error code wrong."
            test_solver_c_wrapper = .false.
        end if

        ! check that the state the mock solver set is copied into the given one, also
        ! after the error the mock solver returns
        if (state /= mock_solver_state) then
            write(stderr, *) "test_solver_c_wrapper failed: Returned state wrong."
            test_solver_c_wrapper = .false.
        end if

        ! check that the callback bundles of the settings and the nested settings both
        ! refer to the state record and the host's record, so that the state is copied
        ! before every callback function, the internal stability check's included
        if (.not. solver_state_bundled .or. &
            .not. associated(received_callbacks%solver_state_c, state) .or. &
            .not. associated(received_stability_callbacks%solver_state_c, state)) then
            write(stderr, *) "test_solver_c_wrapper failed: State not handed to "// &
                "the callback bundles."
            test_solver_c_wrapper = .false.
        end if

        ! check that the host context reached the callback functions unchanged
        if (.not. host_context_reached("solver_c_wrapper")) &
            test_solver_c_wrapper = .false.

        ! check if test has passed
        if (.not. test_passed) test_solver_c_wrapper = .false.

        ! call the solver without a state, the callback bundles may not refer to one
        test_passed = .false.
        error = solver_c_wrapper(update_orbs_c_funptr, obj_func_c_funptr, n_param_c, &
                                 settings, c_null_ptr)
        if (solver_state_bundled .or. &
            associated(received_callbacks%solver_state_c) .or. &
            associated(received_stability_callbacks%solver_state_c)) then
            write(stderr, *) "test_solver_c_wrapper failed: State handed to the "// &
                "callback bundles without a host's record."
            test_solver_c_wrapper = .false.
        end if
        if (.not. test_passed) test_solver_c_wrapper = .false.

        ! call the solver without settings, the solver has to receive the default
        ! settings and callback bundles that hold the given callback functions but
        ! neither optional callback functions nor a host context
        test_passed = .false.
        error = solver_c_wrapper(update_orbs_c_funptr, obj_func_c_funptr, n_param_c, &
                                 state_c_ptr=c_null_ptr)
        if (received_solver_settings /= default_solver_settings) then
            write(stderr, *) "test_solver_c_wrapper failed: Default settings not "// &
                "passed without settings."
            test_solver_c_wrapper = .false.
        end if
        if (.not. same_callbacks(received_solver_settings, default_solver_settings)) &
            then
            write(stderr, *) "test_solver_c_wrapper failed: Callback functions "// &
                "passed without settings."
            test_solver_c_wrapper = .false.
        end if
        if (c_associated(received_callbacks%host_context) .or. &
            c_associated(received_stability_callbacks%host_context)) then
            write(stderr, *) "test_solver_c_wrapper failed: Host context passed "// &
                "without settings."
            test_solver_c_wrapper = .false.
        end if
        if (.not. test_passed) test_solver_c_wrapper = .false.

        ! call the solver without an orbital update and without an objective function,
        ! the wrapper has to return an error with an error message, which is the only
        ! message passed to the logging function, without calling the solver
        do i_case = 1, 2
            call get_reference_solver_values(settings)
            call unset_callbacks(settings)
            settings%logger = c_funloc(mock_logger)
            call arm_host_context_c(settings%context)
            settings%verbose = int(verbosity_error, kind=c_ip)
            settings%initialized = .true.
            settings%stability_settings%initialized = .true.
            test_passed = .false.
            if (i_case == 1) then
                error = solver_c_wrapper(c_null_funptr, obj_func_c_funptr, n_param_c, &
                                         settings, c_null_ptr)
            else
                error = solver_c_wrapper(update_orbs_c_funptr, c_null_funptr, &
                                         n_param_c, settings, c_null_ptr)
            end if
            if (error /= error_solver + 1) then
                write(stderr, *) "test_solver_c_wrapper failed: No error returned "// &
                    "without "//trim(merge("orbital update    ", "objective function", &
                                           i_case == 1))//"."
                test_solver_c_wrapper = .false.
            end if
            if (host_context%n_messages == 0) then
                write(stderr, *) "test_solver_c_wrapper failed: No error message "// &
                    "printed without "//trim(merge( &
                        "orbital update    ", "objective function", i_case == 1))//"."
                test_solver_c_wrapper = .false.
            end if
            if (test_passed) then
                write(stderr, *) "test_solver_c_wrapper failed: Solver called "// &
                    "without "//trim(merge("orbital update    ", "objective function", &
                                           i_case == 1))//"."
                test_solver_c_wrapper = .false.
            end if
        end do

        ! call the solver without an orbital update and without settings, whose
        ! logging function would copy the state into the host's record, the wrapper
        ! has to leave the default state there itself
        call get_reference_solver_state_values(state)
        error = solver_c_wrapper(c_null_funptr, obj_func_c_funptr, n_param_c, &
                                 state_c_ptr=c_loc(state))
        if (.not. (state == solver_state_type())) then
            write(stderr, *) "test_solver_c_wrapper failed: Default state not left "// &
                "in the host's record without orbital update."
            test_solver_c_wrapper = .false.
        end if

        ! restore the procedure pointer so later tests do not inherit the mock
        solver => standard_solver

    end function test_solver_c_wrapper

    logical(c_bool) function test_stability_check_c_wrapper() bind(C)
        !
        ! this function tests the C wrapper for the stability check
        !
        use opentrustregion_core, only: &
            standard_stability_check => stability_check, default_stability_settings, &
            stability_state_type, error_stability_check, verbosity_error
        use c_interface, only: stability_settings_type_c, stability_state_type_c, &
                               stability_check, stability_check_c_wrapper
        use opentrustregion_mock, only: &
            mock_stability_check, test_passed, mock_error, mock_stability_state, &
            mock_stable, received_stability_settings, received_callbacks, &
            kappa_received, stability_state_bundled
        use test_reference, only: &
            get_reference_stability_values, get_reference_stability_state_values, &
            host_context, arm_host_context_c, host_context_reached, same_callbacks, &
            unset_callbacks, ref_stability_settings, operator(/=), operator(==)

        type(c_funptr) :: hess_x_c_funptr
        real(c_rp) :: h_diag(n_param)
        real(c_rp), target :: kappa(n_param)
        type(stability_settings_type_c) :: settings
        type(stability_state_type_c), target :: state
        logical(c_bool) :: stable
        type(c_ptr) :: kappa_c_ptr
        integer(c_ip) :: error
        integer(ip) :: i_case
        character(len=26), parameter :: case_names(2) = &
            [character(len=26) :: "without returned direction", &
             "with returned direction"]

        ! assume tests pass
        test_stability_check_c_wrapper = .true.

        ! inject mock function
        stability_check => mock_stability_check

        ! get C function pointers to Fortran functions
        hess_x_c_funptr = c_funloc(mock_hess_x)

        ! initialize Hessian diagonal
        h_diag = 3.0_c_rp

        ! run once without and once with a returned direction, the mock returns a
        ! different stability in either case
        do i_case = 1, size(case_names)
            ! associate optional settings with the reference values and callback
            ! functions
            call get_reference_stability_values(settings)
            settings%precond = c_funloc(mock_precond)
            settings%project = c_funloc(mock_project)
            settings%approx_hess_x = c_funloc(mock_approx_hess_x)
            settings%get_extra_trial_vectors = c_funloc(mock_get_extra_trial_vectors)
            settings%conv_check = c_funloc(mock_conv_check)
            settings%logger = c_funloc(mock_logger)

            ! set host context
            call arm_host_context_c(settings%context)

            ! associate returned direction pointer
            kappa = 0.0_c_rp
            if (i_case == 1) then
                kappa_c_ptr = c_null_ptr
            else
                kappa_c_ptr = c_loc(kappa)
            end if

            ! clear the result of the mock so that a missing call is detected, and
            ! start the state from the reference values so that a state that is not
            ! copied is detected
            test_passed = .false.
            call get_reference_stability_state_values(state)

            ! call stability check, the stability flag starts opposite to the one the
            ! mock returns
            mock_stable = i_case == 1
            stable = .not. mock_stable
            error = stability_check_c_wrapper(h_diag, hess_x_c_funptr, n_param_c, &
                                              stable, settings, c_loc(state), &
                                              kappa_c_ptr)

            ! check if logging subroutine was correctly called
            if (.not. host_context%logger_called) then
                write(stderr, *) "test_stability_check_c_wrapper failed: Called "// &
                    "logging subroutine wrong "//trim(case_names(i_case))//"."
                test_stability_check_c_wrapper = .false.
            end if

            ! check if optional settings are correctly passed in the first case, the
            ! cases do not differ in them
            if (i_case == 1 .and. &
                received_stability_settings /= ref_stability_settings) then
                write(stderr, *) "test_stability_check_c_wrapper failed: Passed "// &
                    "optional settings associated with wrong values."
                test_stability_check_c_wrapper = .false.
            end if

            ! check if output variables are as expected
            if (stable .neqv. mock_stable) then
                write(stderr, *) "test_stability_check_c_wrapper failed: Returned "// &
                    "stability boolean wrong "//trim(case_names(i_case))//"."
                test_stability_check_c_wrapper = .false.
            end if
            if (error /= int(mock_error, kind=c_ip)) then
                write(stderr, *) "test_stability_check_c_wrapper failed: Returned "// &
                    "error code wrong "//trim(case_names(i_case))//"."
                test_stability_check_c_wrapper = .false.
            end if
            if (i_case == 2 .and. .not. all(is_close(kappa, 1.0_c_rp))) then
                write(stderr, *) "test_stability_check_c_wrapper failed: Returned "// &
                    "direction wrong "//trim(case_names(i_case))//"."
                test_stability_check_c_wrapper = .false.
            end if

            ! check that the direction is only requested from the stability check where
            ! the caller provides memory for it
            if (kappa_received .neqv. c_associated(kappa_c_ptr)) then
                write(stderr, *) "test_stability_check_c_wrapper failed: Direction "// &
                    "requested wrongly "//trim(case_names(i_case))//"."
                test_stability_check_c_wrapper = .false.
            end if

            ! check that the state the mock stability check set is copied into the
            ! given one, also after the error the mock stability check returns
            if (state /= mock_stability_state) then
                write(stderr, *) "test_stability_check_c_wrapper failed: Returned "// &
                    "state wrong "//trim(case_names(i_case))//"."
                test_stability_check_c_wrapper = .false.
            end if

            ! check that the callback bundle refers to the state record and the host's
            ! record, so that the state is copied before every callback function
            if (.not. stability_state_bundled .or. &
                .not. associated(received_callbacks%stability_state_c, state)) then
                write(stderr, *) "test_stability_check_c_wrapper failed: State not "// &
                    "handed to the callback bundle "//trim(case_names(i_case))//"."
                test_stability_check_c_wrapper = .false.
            end if

            ! check that the host context reached the callback functions unchanged
            if (.not. host_context_reached("stability_check_c_wrapper")) &
                test_stability_check_c_wrapper = .false.

            ! check if test has passed
            if (.not. test_passed) test_stability_check_c_wrapper = .false.
        end do

        ! call the stability check without a state and with settings that were not
        ! initialized but carry callback functions and a host context, none of which
        ! may reach the callback bundle since the conversion replaces these settings by
        ! the default settings
        call get_reference_stability_values(settings)
        settings%precond = c_funloc(mock_precond)
        settings%project = c_funloc(mock_project)
        settings%logger = c_funloc(mock_logger)
        settings%context = c_loc(host_context)
        settings%initialized = .false.
        test_passed = .false.
        error = stability_check_c_wrapper(h_diag, hess_x_c_funptr, n_param_c, stable, &
                                          settings, c_null_ptr, c_null_ptr)
        if (c_associated(received_callbacks%host_context)) then
            write(stderr, *) "test_stability_check_c_wrapper failed: Host context "// &
                "passed for settings that were not initialized."
            test_stability_check_c_wrapper = .false.
        end if
        if (stability_state_bundled .or. &
            associated(received_callbacks%stability_state_c)) then
            write(stderr, *) "test_stability_check_c_wrapper failed: State handed "// &
                "to the callback bundle without a host's record."
            test_stability_check_c_wrapper = .false.
        end if
        if (.not. test_passed) test_stability_check_c_wrapper = .false.

        ! call the stability check without settings, the stability check has to
        ! receive the default settings and a callback bundle that holds the given
        ! callback function but neither optional callback functions nor a host context
        test_passed = .false.
        error = stability_check_c_wrapper(h_diag, hess_x_c_funptr, n_param_c, stable, &
                                          state_c_ptr=c_null_ptr, &
                                          kappa_c_ptr=c_null_ptr)
        if (received_stability_settings /= default_stability_settings) then
            write(stderr, *) "test_stability_check_c_wrapper failed: Default "// &
                "settings not passed without settings."
            test_stability_check_c_wrapper = .false.
        end if
        if (.not. same_callbacks(received_stability_settings, &
                                 default_stability_settings)) then
            write(stderr, *) "test_stability_check_c_wrapper failed: Callback "// &
                "functions passed without settings."
            test_stability_check_c_wrapper = .false.
        end if
        if (c_associated(received_callbacks%host_context)) then
            write(stderr, *) "test_stability_check_c_wrapper failed: Host context "// &
                "passed without settings."
            test_stability_check_c_wrapper = .false.
        end if
        if (.not. test_passed) test_stability_check_c_wrapper = .false.

        ! call the stability check without a Hessian linear transformation, the
        ! wrapper has to return an error with an error message, which is the only
        ! message passed to the logging function, and an unstable point without calling
        ! the stability check
        call get_reference_stability_values(settings)
        call unset_callbacks(settings)
        settings%logger = c_funloc(mock_logger)
        call arm_host_context_c(settings%context)
        settings%verbose = int(verbosity_error, kind=c_ip)
        settings%initialized = .true.
        test_passed = .false.
        stable = .true.
        error = stability_check_c_wrapper(h_diag, c_null_funptr, n_param_c, stable, &
                                          settings, c_null_ptr, c_null_ptr)
        if (error /= error_stability_check + 1) then
            write(stderr, *) "test_stability_check_c_wrapper failed: No error "// &
                "returned without Hessian linear transformation."
            test_stability_check_c_wrapper = .false.
        end if
        if (host_context%n_messages == 0) then
            write(stderr, *) "test_stability_check_c_wrapper failed: No error "// &
                "message printed without Hessian linear transformation."
            test_stability_check_c_wrapper = .false.
        end if
        if (test_passed) then
            write(stderr, *) "test_stability_check_c_wrapper failed: Stability "// &
                "check called without Hessian linear transformation."
            test_stability_check_c_wrapper = .false.
        end if
        if (stable) then
            write(stderr, *) "test_stability_check_c_wrapper failed: Stable point "// &
                "returned without Hessian linear transformation."
            test_stability_check_c_wrapper = .false.
        end if

        ! call the stability check without a Hessian linear transformation and
        ! without settings, whose logging function would copy the state into the
        ! host's record, the wrapper has to leave the default state there itself
        call get_reference_stability_state_values(state)
        error = stability_check_c_wrapper(h_diag, c_null_funptr, n_param_c, stable, &
                                          state_c_ptr=c_loc(state), &
                                          kappa_c_ptr=c_null_ptr)
        if (.not. (state == stability_state_type())) then
            write(stderr, *) "test_stability_check_c_wrapper failed: Default state "// &
                "not left in the host's record without Hessian linear transformation."
            test_stability_check_c_wrapper = .false.
        end if

        ! restore the procedure pointer so later tests do not inherit the mock
        stability_check => standard_stability_check

    end function test_stability_check_c_wrapper

    logical(c_bool) function test_convert_solver_settings_c() bind(C)
        !
        ! this function tests the subroutine that converts C solver settings and stores
        ! their optional callback functions and host contexts in the callback bundles
        ! of the solver and of its internal stability check
        !
        use opentrustregion_core, only: solver_settings_type, solver_state_type
        use c_interface, only: solver_settings_type_c, solver_state_type_c, &
                               c_callbacks_type, convert_solver_settings_c
        use test_reference, only: host_context_type, get_reference_solver_values, &
                                  host_context, arm_host_context_c, &
                                  host_context_reached, unset_callbacks, &
                                  same_callbacks, ref_solver_settings, operator(/=)

        type(solver_settings_type_c) :: settings_c
        type(solver_settings_type) :: settings
        type(c_callbacks_type), target :: callbacks, stability_callbacks
        type(c_callbacks_type) :: expected_callbacks, expected_stability_callbacks
        type(solver_state_type), target :: state
        type(solver_state_type_c), target :: state_c
        type(host_context_type), target :: nested_host_context
        type(c_ptr) :: expected_context
        integer(ip) :: i_case
        character(len=34), parameter :: case_names(4) = &
            [character(len=34) :: "without nested context", "with nested context", &
             "with nested callback functions", "with uninitialized nested settings"]

        ! assume tests pass
        test_convert_solver_settings_c = .true.

        ! the bundle of the solver has to hold the orbital update stored beforehand and
        ! the optional callback functions of the solver settings
        expected_callbacks = c_callbacks_type( &
            update_orbs=mock_update_orbs, precond=mock_precond, project=mock_project, &
            get_extra_trial_vectors=mock_get_extra_trial_vectors, &
            conv_check=mock_conv_check, stability_hess_x=mock_stability_hess_x, &
            logger=mock_logger)

        ! convert settings whose nested stability check settings provide neither
        ! callback functions nor a context of their own, that provide a context, that
        ! provide a context and callback functions and that provide both but were not
        ! initialized, the callback bundle of the nested settings has to hold the
        ! nested settings' own callback functions and context where these were provided
        ! and initialized and the solver's otherwise
        do i_case = 1, size(case_names)
            ! associate optional settings with the reference values and callback
            ! functions
            call get_reference_solver_values(settings_c)
            call unset_callbacks(settings_c%stability_settings)
            settings_c%stability_settings%context = c_null_ptr
            settings_c%precond = c_funloc(mock_precond)
            settings_c%project = c_funloc(mock_project)
            settings_c%get_extra_trial_vectors = c_funloc(mock_get_extra_trial_vectors)
            settings_c%conv_check = c_funloc(mock_conv_check)
            settings_c%stability_hess_x = c_funloc(mock_stability_hess_x)
            settings_c%logger = c_funloc(mock_logger)

            ! set host contexts and the nested settings' own callback functions
            call arm_host_context_c(settings_c%context)
            if (i_case >= 2) &
                settings_c%stability_settings%context = c_loc(nested_host_context)
            if (i_case >= 3) then
                settings_c%stability_settings%precond = c_funloc(mock_stability_precond)
                settings_c%stability_settings%project = c_funloc(mock_stability_project)
                settings_c%stability_settings%approx_hess_x = &
                    c_funloc(mock_approx_hess_x)
                settings_c%stability_settings%get_extra_trial_vectors = &
                    c_funloc(mock_stability_get_extra_trial_vectors)
                settings_c%stability_settings%conv_check = &
                    c_funloc(mock_stability_conv_check)
                settings_c%stability_settings%logger = c_funloc(mock_stability_logger)
            end if
            if (i_case == 4) settings_c%stability_settings%initialized = .false.

            ! set expected nested callback functions and context, the nested bundle
            ! starts as a copy of the solver's
            expected_stability_callbacks = expected_callbacks
            if (i_case == 3) then
                expected_stability_callbacks%precond => mock_stability_precond
                expected_stability_callbacks%project => mock_stability_project
                expected_stability_callbacks%get_extra_trial_vectors => &
                    mock_stability_get_extra_trial_vectors
                expected_stability_callbacks%approx_hess_x => mock_approx_hess_x
                expected_stability_callbacks%conv_check => mock_stability_conv_check
                expected_stability_callbacks%logger => mock_stability_logger
            end if
            if (i_case == 2 .or. i_case == 3) then
                expected_context = c_loc(nested_host_context)
            else
                expected_context = c_loc(host_context)
            end if

            ! start the bundle of the solver with the orbital update and the state the
            ! caller stores in it beforehand
            callbacks = c_callbacks_type()
            stability_callbacks = c_callbacks_type()
            callbacks%update_orbs => mock_update_orbs
            callbacks%solver_state => state
            callbacks%solver_state_c => state_c

            ! convert settings
            call convert_solver_settings_c(settings_c, settings, callbacks, &
                                           stability_callbacks)

            ! check if optional settings are correctly converted in the first case, the
            ! conversion of the nested settings the other cases vary is covered by the
            ! tests of the conversion routines
            if (i_case == 1 .and. settings /= ref_solver_settings) then
                write(stderr, *) "test_convert_solver_settings_c failed: Optional "// &
                    "settings converted with wrong values."
                test_convert_solver_settings_c = .false.
            end if

            ! check that the converted settings and the nested settings hand their
            ! bundles to the callback wrappers and that the bundle of the solver refers
            ! to that of the internal stability check
            if (.not. associated(settings%context, callbacks) .or. .not. associated( &
                settings%stability_settings%context, stability_callbacks) .or. &
                .not. associated(callbacks%stability, stability_callbacks)) then
                write(stderr, *) "test_convert_solver_settings_c failed: Callback "// &
                    "bundles not handed to the settings "//trim(case_names(i_case))//"."
                test_convert_solver_settings_c = .false.
            end if

            ! check the callback bundle of the solver, which only holds the optional
            ! callback functions of the solver settings next to what it held before
            if (.not. same_callbacks(callbacks, expected_callbacks)) then
                write(stderr, *) "test_convert_solver_settings_c failed: Callback "// &
                    "functions of the solver wrong "//trim(case_names(i_case))//"."
                test_convert_solver_settings_c = .false.
            end if
            if (.not. c_associated(callbacks%host_context, c_loc(host_context))) then
                write(stderr, *) "test_convert_solver_settings_c failed: Context "// &
                    "of the solver wrong "//trim(case_names(i_case))//"."
                test_convert_solver_settings_c = .false.
            end if

            ! check the callback bundle of the nested settings
            if (.not. same_callbacks(stability_callbacks, &
                                     expected_stability_callbacks)) then
                write(stderr, *) "test_convert_solver_settings_c failed: Callback "// &
                    "functions of internal stability check wrong "// &
                    trim(case_names(i_case))//"."
                test_convert_solver_settings_c = .false.
            end if
            if (.not. c_associated(stability_callbacks%host_context, &
                                   expected_context)) then
                write(stderr, *) "test_convert_solver_settings_c failed: Context "// &
                    "of internal stability check wrong "//trim(case_names(i_case))//"."
                test_convert_solver_settings_c = .false.
            end if

            ! check that both bundles refer to the state the caller stored beforehand
            if (.not. associated(callbacks%solver_state, state) .or. &
                .not. associated(callbacks%solver_state_c, state_c) .or. &
                .not. associated(stability_callbacks%solver_state, state) .or. &
                .not. associated(stability_callbacks%solver_state_c, state_c)) then
                write(stderr, *) "test_convert_solver_settings_c failed: State not "// &
                    "kept in or handed to the bundles "//trim(case_names(i_case))//"."
                test_convert_solver_settings_c = .false.
            end if

            ! check that a warning was printed through the logging function of the
            ! solver settings with their host context exactly when the nested settings
            ! were not initialized
            if (host_context%stability_warning_logged .neqv. i_case == 4) then
                write(stderr, *) "test_convert_solver_settings_c failed: Warning "// &
                    "for nested settings that were not initialized printed wrong "// &
                    trim(case_names(i_case))//"."
                test_convert_solver_settings_c = .false.
            end if
            if (i_case == 4) then
                if (.not. host_context_reached("convert_solver_settings_c")) &
                    test_convert_solver_settings_c = .false.
            end if
        end do

        ! convert settings that were not initialized but carry callback functions and a
        ! host context, while their nested settings are initialized and carry their
        ! own, none of which may reach the callback bundles since the conversion
        ! replaces these settings by the default settings, whose warning is printed on
        ! stderr since they provide no logging function
        call get_reference_solver_values(settings_c)
        settings_c%precond = c_funloc(mock_precond)
        settings_c%project = c_funloc(mock_project)
        settings_c%get_extra_trial_vectors = c_funloc(mock_get_extra_trial_vectors)
        settings_c%conv_check = c_funloc(mock_conv_check)
        settings_c%stability_hess_x = c_funloc(mock_stability_hess_x)
        settings_c%logger = c_funloc(mock_logger)
        settings_c%context = c_loc(host_context)
        settings_c%stability_settings%precond = c_funloc(mock_stability_precond)
        settings_c%stability_settings%project = c_funloc(mock_stability_project)
        settings_c%stability_settings%approx_hess_x = c_funloc(mock_approx_hess_x)
        settings_c%stability_settings%get_extra_trial_vectors = &
            c_funloc(mock_stability_get_extra_trial_vectors)
        settings_c%stability_settings%conv_check = c_funloc(mock_stability_conv_check)
        settings_c%stability_settings%logger = c_funloc(mock_stability_logger)
        settings_c%stability_settings%context = c_loc(nested_host_context)
        settings_c%initialized = .false.
        callbacks = c_callbacks_type()
        stability_callbacks = c_callbacks_type()
        call convert_solver_settings_c(settings_c, settings, callbacks, &
                                       stability_callbacks)
        if (.not. associated(settings%context, callbacks) .or. .not. associated( &
            settings%stability_settings%context, stability_callbacks)) then
            write(stderr, *) "test_convert_solver_settings_c failed: Callback "// &
                "bundles not handed to settings that were not initialized."
            test_convert_solver_settings_c = .false.
        end if
        if (.not. same_callbacks(callbacks, c_callbacks_type()) .or. &
            .not. same_callbacks(stability_callbacks, c_callbacks_type())) then
            write(stderr, *) "test_convert_solver_settings_c failed: Callback "// &
                "functions passed for settings that were not initialized."
            test_convert_solver_settings_c = .false.
        end if
        if (c_associated(callbacks%host_context) .or. &
            c_associated(stability_callbacks%host_context)) then
            write(stderr, *) "test_convert_solver_settings_c failed: Host context "// &
                "passed for settings that were not initialized."
            test_convert_solver_settings_c = .false.
        end if

    end function test_convert_solver_settings_c

    logical(c_bool) function test_store_optional_c_callbacks() bind(C)
        !
        ! this function tests the subroutine that stores the optional C callback
        ! functions and the host context of C settings in a callback bundle
        !
        use c_interface, only: c_callbacks_type, store_optional_c_callbacks
        use test_reference, only: host_context, same_callbacks

        type(c_callbacks_type) :: callbacks, stored

        ! assume tests pass
        test_store_optional_c_callbacks = .true.

        ! bundle of the callback functions that are provided
        stored = c_callbacks_type( &
            precond=mock_precond, project=mock_project, &
            get_extra_trial_vectors=mock_get_extra_trial_vectors, &
            conv_check=mock_conv_check, stability_hess_x=mock_stability_hess_x, &
            approx_hess_x=mock_approx_hess_x, logger=mock_logger)

        ! store the callback functions and host context of initialized settings
        call store_optional_c_callbacks( &
            callbacks, .true._c_bool, c_funloc(mock_precond), c_funloc(mock_project), &
            c_funloc(mock_get_extra_trial_vectors), c_funloc(mock_conv_check), &
            c_funloc(mock_stability_hess_x), c_funloc(mock_approx_hess_x), &
            c_funloc(mock_logger), c_loc(host_context))
        if (.not. same_callbacks(callbacks, stored)) then
            write(stderr, *) "test_store_optional_c_callbacks failed: Callback "// &
                "functions of initialized settings not stored."
            test_store_optional_c_callbacks = .false.
        end if
        if (.not. c_associated(callbacks%host_context, c_loc(host_context))) then
            write(stderr, *) "test_store_optional_c_callbacks failed: Host context "// &
                "of initialized settings not stored."
            test_store_optional_c_callbacks = .false.
        end if

        ! store initialized settings that provide nothing, the callback functions and
        ! host context already in the bundle have to be kept
        call store_optional_c_callbacks( &
            callbacks, .true._c_bool, c_null_funptr, c_null_funptr, c_null_funptr, &
            c_null_funptr, c_null_funptr, c_null_funptr, c_null_funptr, c_null_ptr)
        if (.not. same_callbacks(callbacks, stored)) then
            write(stderr, *) "test_store_optional_c_callbacks failed: Callback "// &
                "functions in the bundle replaced by ones that were not provided."
            test_store_optional_c_callbacks = .false.
        end if
        if (.not. c_associated(callbacks%host_context, c_loc(host_context))) then
            write(stderr, *) "test_store_optional_c_callbacks failed: Host context "// &
                "in the bundle replaced by one that was not provided."
            test_store_optional_c_callbacks = .false.
        end if

        ! store the callback functions and host context of settings that were not
        ! initialized in an empty bundle, nothing may be stored
        callbacks = c_callbacks_type()
        call store_optional_c_callbacks( &
            callbacks, .false._c_bool, c_funloc(mock_precond), c_funloc(mock_project), &
            c_funloc(mock_get_extra_trial_vectors), c_funloc(mock_conv_check), &
            c_funloc(mock_stability_hess_x), c_funloc(mock_approx_hess_x), &
            c_funloc(mock_logger), c_loc(host_context))
        if (.not. same_callbacks(callbacks, c_callbacks_type())) then
            write(stderr, *) "test_store_optional_c_callbacks failed: Callback "// &
                "functions of settings that were not initialized stored."
            test_store_optional_c_callbacks = .false.
        end if
        if (c_associated(callbacks%host_context)) then
            write(stderr, *) "test_store_optional_c_callbacks failed: Host context "// &
                "of settings that were not initialized stored."
            test_store_optional_c_callbacks = .false.
        end if

    end function test_store_optional_c_callbacks

    logical(c_bool) function test_copy_state_to_c() bind(C)
        !
        ! this function tests the subroutine that copies the state of a call into the
        ! host's records which were given
        !
        use opentrustregion_core, only: solver_state_type, stability_state_type
        use c_interface, only: c_callbacks_type, solver_state_type_c, &
                               stability_state_type_c, copy_state_to_c
        use opentrustregion_mock, only: mock_solver_state, mock_stability_state
        use test_reference, only: get_reference_solver_state_values, &
                                  get_reference_stability_state_values, &
                                  ref_solver_state, ref_stability_state, operator(/=)

        type(c_callbacks_type) :: callbacks
        type(solver_state_type), target :: solver_state
        type(stability_state_type), target :: stability_state
        type(solver_state_type_c), target :: solver_state_c
        type(stability_state_type_c), target :: stability_state_c
        integer(ip) :: i_case
        character(len=40), parameter :: case_names(3) = &
            [character(len=40) :: "with both records", &
             "with only the solver's record", "with only the stability check's record"]

        ! assume tests pass
        test_copy_state_to_c = .true.

        ! copy a solver state and a stability check state whose values differ from the
        ! reference values the host's records start from, so that a field which is not
        ! copied is detected, into both records, or into one, which has to leave the
        ! other at its values
        solver_state = mock_solver_state
        stability_state = mock_stability_state
        callbacks%solver_state => solver_state
        callbacks%stability_state => stability_state
        do i_case = 1, size(case_names)
            call get_reference_solver_state_values(solver_state_c)
            call get_reference_stability_state_values(stability_state_c)
            callbacks%solver_state_c => null()
            callbacks%stability_state_c => null()
            if (i_case /= 3) callbacks%solver_state_c => solver_state_c
            if (i_case /= 2) callbacks%stability_state_c => stability_state_c
            call copy_state_to_c(callbacks)
            if ((i_case /= 3 .and. solver_state_c /= solver_state) .or. &
                (i_case == 3 .and. solver_state_c /= ref_solver_state)) then
                write(stderr, *) "test_copy_state_to_c failed: Solver state copied "// &
                    "wrong "//trim(case_names(i_case))//"."
                test_copy_state_to_c = .false.
            end if
            if ((i_case /= 2 .and. stability_state_c /= stability_state) .or. &
                (i_case == 2 .and. stability_state_c /= ref_stability_state)) then
                write(stderr, *) "test_copy_state_to_c failed: Stability check "// &
                    "state copied wrong "//trim(case_names(i_case))//"."
                test_copy_state_to_c = .false.
            end if
        end do

    end function test_copy_state_to_c

    logical(c_bool) function test_update_orbs_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the orbital update
        !
        use opentrustregion_core, only: update_orbs_type, hess_x_type
        use c_interface, only: c_callbacks_type, update_orbs_f_wrapper, hess_x_f_wrapper
        use test_reference, only: check_update_orbs_funptr, host_context, &
                                  arm_host_context_c, arm_state_c, host_context_reached

        procedure(update_orbs_type), pointer :: update_orbs_funptr
        type(c_callbacks_type), target :: callbacks, stability_callbacks
        class(*), pointer :: context, foreign_context
        real(rp), target :: foreign_context_target
        procedure(hess_x_type), pointer :: hess_x_funptr
        real(rp) :: kappa(n_param), func, grad(n_param), h_diag(n_param)
        integer(ip) :: error

        ! assume tests pass
        test_update_orbs_f_wrapper = .true.

        ! inject mock C function and hand the bundle to the wrapper as its context
        callbacks%update_orbs => mock_update_orbs
        call arm_host_context_c(callbacks%host_context)
        call arm_state_c(callbacks)
        context => callbacks

        ! attach the bundle of an internal stability check, which has to receive the
        ! returned Hessian linear transformation as well
        callbacks%stability => stability_callbacks

        ! get pointer to subroutine
        update_orbs_funptr => update_orbs_f_wrapper

        ! test orbital update wrapper
        if (.not. check_update_orbs_funptr(update_orbs_funptr, &
                                           "update_orbs_f_wrapper", "", context)) &
            test_update_orbs_f_wrapper = .false.

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("update_orbs_f_wrapper")) &
            test_update_orbs_f_wrapper = .false.

        ! check that the returned Hessian linear transformation is handed to the bundle
        ! of the internal stability check
        if (.not. associated(stability_callbacks%hess_x, mock_hess_x)) then
            write(stderr, *) "test_update_orbs_f_wrapper failed: Hessian linear "// &
                "transformation not handed to internal stability check."
            test_update_orbs_f_wrapper = .false.
        end if

        ! without the bundle of an internal stability check, the returned Hessian
        ! linear transformation is only kept in the bundle of the call
        callbacks%stability => null()
        callbacks%hess_x => null()
        kappa = 1.0_rp
        call update_orbs_f_wrapper(kappa, func, grad, h_diag, hess_x_funptr, error, &
                                   context)
        if (error /= 0) then
            write(stderr, *) "test_update_orbs_f_wrapper failed: Produced error "// &
                "without bundle of internal stability check."
            test_update_orbs_f_wrapper = .false.
        end if
        if (.not. associated(callbacks%hess_x, mock_hess_x)) then
            write(stderr, *) "test_update_orbs_f_wrapper failed: Hessian linear "// &
                "transformation not kept without bundle of internal stability check."
            test_update_orbs_f_wrapper = .false.
        end if

        ! an orbital update that succeeds without providing a Hessian linear
        ! transformation leaves the Hessian linear transformation disassociated, even
        ! if it was associated before, so that the solver reports the missing one
        callbacks%update_orbs => mock_update_orbs_no_hess_x
        hess_x_funptr => hess_x_f_wrapper
        call update_orbs_f_wrapper(kappa, func, grad, h_diag, hess_x_funptr, error, &
                                   context)
        if (error /= 0) then
            write(stderr, *) "test_update_orbs_f_wrapper failed: Produced error "// &
                "for missing Hessian linear transformation."
            test_update_orbs_f_wrapper = .false.
        end if
        if (associated(hess_x_funptr)) then
            write(stderr, *) "test_update_orbs_f_wrapper failed: Did not leave "// &
                "missing Hessian linear transformation disassociated."
            test_update_orbs_f_wrapper = .false.
        end if

        ! check that an error of the C function is passed on when it does not provide a
        ! Hessian linear transformation
        host_context%mock_error = 2
        call update_orbs_f_wrapper(kappa, func, grad, h_diag, hess_x_funptr, error, &
                                   context)
        if (error /= 2) then
            write(stderr, *) "test_update_orbs_f_wrapper failed: Did not pass on "// &
                "the error of the C function."
            test_update_orbs_f_wrapper = .false.
        end if
        host_context%mock_error = 0

        ! a context this module did not create is reported rather than dereferenced
        foreign_context => foreign_context_target
        call update_orbs_f_wrapper(kappa, func, grad, h_diag, hess_x_funptr, error, &
                                   foreign_context)
        if (error /= 1) then
            write(stderr, *) "test_update_orbs_f_wrapper failed: Did not report an "// &
                "invalid context."
            test_update_orbs_f_wrapper = .false.
        end if

    end function test_update_orbs_f_wrapper

    logical(c_bool) function test_hess_x_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the Hessian linear transformation
        !
        use opentrustregion_core, only: hess_x_type
        use c_interface, only: c_callbacks_type, hess_x_f_wrapper
        use test_reference, only: check_hess_x_funptr, host_context, &
                                  arm_host_context_c, arm_state_c, host_context_reached

        procedure(hess_x_type), pointer :: hess_x_funptr
        type(c_callbacks_type), target :: callbacks
        class(*), pointer :: context, foreign_context
        real(rp), target :: foreign_context_target
        real(rp) :: x(n_param), hess_x(n_param)
        integer(ip) :: error

        ! assume tests pass
        test_hess_x_f_wrapper = .true.

        ! inject mock C function and hand the bundle to the wrapper as its context
        callbacks%hess_x => mock_hess_x
        call arm_host_context_c(callbacks%host_context)
        call arm_state_c(callbacks)
        context => callbacks

        ! get pointer to subroutine
        hess_x_funptr => hess_x_f_wrapper

        ! test Hessian linear transformation wrapper
        if (.not. check_hess_x_funptr(hess_x_funptr, "hess_x_f_wrapper", "", context)) &
            test_hess_x_f_wrapper = .false.

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("hess_x_f_wrapper")) &
            test_hess_x_f_wrapper = .false.

        ! check that an error of the C function is passed on
        host_context%mock_error = 2
        x = 1.0_rp
        call hess_x_f_wrapper(x, hess_x, error, context)
        if (error /= 2) then
            write(stderr, *) "test_hess_x_f_wrapper failed: Did not pass on the "// &
                "error of the C function."
            test_hess_x_f_wrapper = .false.
        end if
        host_context%mock_error = 0

        ! a context this module did not create is reported rather than dereferenced
        foreign_context => foreign_context_target
        call hess_x_f_wrapper(x, hess_x, error, foreign_context)
        if (error /= 1) then
            write(stderr, *) "test_hess_x_f_wrapper failed: Did not report an "// &
                "invalid context."
            test_hess_x_f_wrapper = .false.
        end if

    end function test_hess_x_f_wrapper

    logical(c_bool) function test_hess_x_f_wrapper_impl() bind(C)
        !
        ! this function tests the subroutine which calls a given C Hessian linear
        ! transformation for Fortran variables with a given host context
        !
        use c_interface, only: hess_x_f_wrapper_impl
        use test_reference, only: host_context, arm_host_context_c, host_context_reached

        procedure(hess_x_c_type), pointer :: hess_x_c_funptr
        type(c_ptr) :: host_context_c
        real(rp) :: x(n_param), hess_x(n_param)
        integer(ip) :: error

        ! assume tests pass
        test_hess_x_f_wrapper_impl = .true.

        ! point to the mock C function and arm the host context
        hess_x_c_funptr => mock_hess_x
        call arm_host_context_c(host_context_c)

        ! check that the C function receives the vector and that its result is returned
        call random_number(x)
        call hess_x_f_wrapper_impl(hess_x_c_funptr, x, hess_x, error, host_context_c)
        if (error /= 0) then
            write(stderr, *) "test_hess_x_f_wrapper_impl failed: Produced error."
            test_hess_x_f_wrapper_impl = .false.
        end if
        if (.not. all(is_close(hess_x, 4.0_rp * x))) then
            write(stderr, *) "test_hess_x_f_wrapper_impl failed: Result of the C "// &
                "function not returned."
            test_hess_x_f_wrapper_impl = .false.
        end if

        ! check that the host context reached the C function
        if (.not. host_context_reached("hess_x_f_wrapper_impl")) &
            test_hess_x_f_wrapper_impl = .false.

        ! check that an error of the C function is passed on
        host_context%mock_error = 2
        call hess_x_f_wrapper_impl(hess_x_c_funptr, x, hess_x, error, host_context_c)
        if (error /= 2) then
            write(stderr, *) "test_hess_x_f_wrapper_impl failed: Did not pass on "// &
                "the error of the C function."
            test_hess_x_f_wrapper_impl = .false.
        end if
        host_context%mock_error = 0

    end function test_hess_x_f_wrapper_impl

    logical(c_bool) function test_obj_func_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the objective function
        !
        use opentrustregion_core, only: obj_func_type
        use c_interface, only: c_callbacks_type, obj_func_f_wrapper
        use test_reference, only: check_obj_func_funptr, host_context, &
                                  arm_host_context_c, arm_state_c, host_context_reached

        procedure(obj_func_type), pointer :: obj_func_funptr
        type(c_callbacks_type), target :: callbacks
        class(*), pointer :: context, foreign_context
        real(rp), target :: foreign_context_target
        real(rp) :: kappa(n_param), func
        integer(ip) :: error

        ! assume tests pass
        test_obj_func_f_wrapper = .true.

        ! inject mock C function and hand the bundle to the wrapper as its context
        callbacks%obj_func => mock_obj_func
        call arm_host_context_c(callbacks%host_context)
        call arm_state_c(callbacks)
        context => callbacks

        ! get pointer to subroutine
        obj_func_funptr => obj_func_f_wrapper

        ! test objective function wrapper
        if (.not. check_obj_func_funptr(obj_func_funptr, "obj_func_f_wrapper", "", &
                                        context)) test_obj_func_f_wrapper = .false.

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("obj_func_f_wrapper")) &
            test_obj_func_f_wrapper = .false.

        ! check that an error of the C function is passed on
        host_context%mock_error = 2
        kappa = 1.0_rp
        func = obj_func_f_wrapper(kappa, error, context)
        if (error /= 2) then
            write(stderr, *) "test_obj_func_f_wrapper failed: Did not pass on the "// &
                "error of the C function."
            test_obj_func_f_wrapper = .false.
        end if
        host_context%mock_error = 0

        ! a context this module did not create is reported rather than dereferenced
        foreign_context => foreign_context_target
        func = obj_func_f_wrapper(kappa, error, foreign_context)
        if (error /= 1) then
            write(stderr, *) "test_obj_func_f_wrapper failed: Did not report an "// &
                "invalid context."
            test_obj_func_f_wrapper = .false.
        end if

    end function test_obj_func_f_wrapper

    logical(c_bool) function test_precond_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the preconditioner function
        !
        use opentrustregion_core, only: precond_type
        use c_interface, only: c_callbacks_type, precond_f_wrapper
        use test_reference, only: check_precond_funptr, host_context, &
                                  arm_host_context_c, arm_state_c, host_context_reached

        procedure(precond_type), pointer :: precond_funptr
        type(c_callbacks_type), target :: callbacks
        class(*), pointer :: context, foreign_context
        real(rp), target :: foreign_context_target
        real(rp) :: residual(n_param), precond_residual(n_param)
        integer(ip) :: error

        ! assume tests pass
        test_precond_f_wrapper = .true.

        ! inject mock C function and hand the bundle to the wrapper as its context
        callbacks%precond => mock_precond
        call arm_host_context_c(callbacks%host_context)
        call arm_state_c(callbacks)
        context => callbacks

        ! get pointer to subroutine
        precond_funptr => precond_f_wrapper

        ! test preconditioner wrapper
        if (.not. check_precond_funptr(precond_funptr, "precond_f_wrapper", "", &
                                       context)) test_precond_f_wrapper = .false.

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("precond_f_wrapper")) &
            test_precond_f_wrapper = .false.

        ! check that an error of the C function is passed on
        host_context%mock_error = 2
        residual = 1.0_rp
        call precond_f_wrapper(residual, 1.0_rp, precond_residual, error, context)
        if (error /= 2) then
            write(stderr, *) "test_precond_f_wrapper failed: Did not pass on the "// &
                "error of the C function."
            test_precond_f_wrapper = .false.
        end if
        host_context%mock_error = 0

        ! a context this module did not create is reported rather than dereferenced
        foreign_context => foreign_context_target
        call precond_f_wrapper(residual, 1.0_rp, precond_residual, error, &
                               foreign_context)
        if (error /= 1) then
            write(stderr, *) "test_precond_f_wrapper failed: Did not report an "// &
                "invalid context."
            test_precond_f_wrapper = .false.
        end if

    end function test_precond_f_wrapper

    logical(c_bool) function test_project_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the projection function
        !
        use opentrustregion_core, only: project_type
        use c_interface, only: c_callbacks_type, project_f_wrapper
        use test_reference, only: check_project_funptr, host_context, &
                                  arm_host_context_c, arm_state_c, host_context_reached

        procedure(project_type), pointer :: project_funptr
        type(c_callbacks_type), target :: callbacks
        class(*), pointer :: context, foreign_context
        real(rp), target :: foreign_context_target
        real(rp) :: vector(n_param)
        integer(ip) :: error

        ! assume tests pass
        test_project_f_wrapper = .true.

        ! inject mock C function and hand the bundle to the wrapper as its context
        callbacks%project => mock_project
        call arm_host_context_c(callbacks%host_context)
        call arm_state_c(callbacks)
        context => callbacks

        ! get pointer to subroutine
        project_funptr => project_f_wrapper

        ! test projection wrapper
        if (.not. check_project_funptr(project_funptr, "project_f_wrapper", "", &
                                       context)) test_project_f_wrapper = .false.

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("project_f_wrapper")) &
            test_project_f_wrapper = .false.

        ! check that an error of the C function is passed on
        host_context%mock_error = 2
        vector = 1.0_rp
        call project_f_wrapper(vector, error, context)
        if (error /= 2) then
            write(stderr, *) "test_project_f_wrapper failed: Did not pass on the "// &
                "error of the C function."
            test_project_f_wrapper = .false.
        end if
        host_context%mock_error = 0

        ! a context this module did not create is reported rather than dereferenced
        foreign_context => foreign_context_target
        call project_f_wrapper(vector, error, foreign_context)
        if (error /= 1) then
            write(stderr, *) "test_project_f_wrapper failed: Did not report an "// &
                "invalid context."
            test_project_f_wrapper = .false.
        end if

    end function test_project_f_wrapper

    logical(c_bool) function test_conv_check_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the convergence check function
        !
        use opentrustregion_core, only: conv_check_type
        use c_interface, only: c_callbacks_type, conv_check_f_wrapper
        use test_reference, only: check_conv_check_funptr, host_context, &
                                  arm_host_context_c, arm_state_c, host_context_reached

        procedure(conv_check_type), pointer :: conv_check_funptr
        type(c_callbacks_type), target :: callbacks
        class(*), pointer :: context, foreign_context
        real(rp), target :: foreign_context_target
        logical :: converged
        integer(ip) :: error

        ! assume tests pass
        test_conv_check_f_wrapper = .true.

        ! inject mock C function and hand the bundle to the wrapper as its context
        callbacks%conv_check => mock_conv_check
        call arm_host_context_c(callbacks%host_context)
        call arm_state_c(callbacks)
        context => callbacks

        ! get pointer to subroutine
        conv_check_funptr => conv_check_f_wrapper

        ! test convergence check wrapper
        if (.not. check_conv_check_funptr(conv_check_funptr, "conv_check_f_wrapper", &
                                          "", context)) &
            test_conv_check_f_wrapper = .false.

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("conv_check_f_wrapper")) &
            test_conv_check_f_wrapper = .false.

        ! check that the result of a C function which reports no convergence is
        ! passed on
        callbacks%conv_check => mock_conv_check_not_converged
        converged = conv_check_f_wrapper(error, context)
        if (error /= 0) then
            write(stderr, *) "test_conv_check_f_wrapper failed: Produced error "// &
                "when C function reports no convergence."
            test_conv_check_f_wrapper = .false.
        end if
        if (converged) then
            write(stderr, *) "test_conv_check_f_wrapper failed: Did not pass on "// &
                "that the C function reports no convergence."
            test_conv_check_f_wrapper = .false.
        end if
        callbacks%conv_check => mock_conv_check

        ! check that an error of the C function is passed on
        host_context%mock_error = 2
        converged = conv_check_f_wrapper(error, context)
        if (error /= 2) then
            write(stderr, *) "test_conv_check_f_wrapper failed: Did not pass on "// &
                "the error of the C function."
            test_conv_check_f_wrapper = .false.
        end if
        host_context%mock_error = 0

        ! a context this module did not create is reported rather than dereferenced
        foreign_context => foreign_context_target
        converged = conv_check_f_wrapper(error, foreign_context)
        if (error /= 1) then
            write(stderr, *) "test_conv_check_f_wrapper failed: Did not report an "// &
                "invalid context."
            test_conv_check_f_wrapper = .false.
        end if

    end function test_conv_check_f_wrapper

    logical(c_bool) function test_stability_hess_x_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the Hessian linear transformation
        ! of the stability check
        !
        use opentrustregion_core, only: hess_x_type
        use c_interface, only: c_callbacks_type, stability_hess_x_f_wrapper
        use test_reference, only: check_hess_x_funptr, host_context, &
                                  arm_host_context_c, arm_state_c, host_context_reached

        procedure(hess_x_type), pointer :: funptr
        type(c_callbacks_type), target :: callbacks
        class(*), pointer :: context, foreign_context
        real(rp), target :: foreign_context_target
        real(rp) :: x(n_param), hess_x(n_param)
        integer(ip) :: error

        ! assume tests pass
        test_stability_hess_x_f_wrapper = .true.

        ! inject mock C function next to the other Hessian linear transformations,
        ! which scale by different factors, so that a wrapper calling one of them is
        ! detected, and hand the bundle to the wrapper as its context
        callbacks%hess_x => mock_hess_x
        callbacks%stability_hess_x => mock_stability_hess_x
        callbacks%approx_hess_x => mock_approx_hess_x
        call arm_host_context_c(callbacks%host_context)
        call arm_state_c(callbacks)
        context => callbacks

        ! get pointer to subroutine
        funptr => stability_hess_x_f_wrapper

        ! test wrapper
        if (.not. check_hess_x_funptr(funptr, "stability_hess_x_f_wrapper", "", &
                                      context, 5.0_rp)) &
            test_stability_hess_x_f_wrapper = .false.

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("stability_hess_x_f_wrapper")) &
            test_stability_hess_x_f_wrapper = .false.

        ! check that an error of the C function is passed on
        host_context%mock_error = 2
        x = 1.0_rp
        call stability_hess_x_f_wrapper(x, hess_x, error, context)
        if (error /= 2) then
            write(stderr, *) "test_stability_hess_x_f_wrapper failed: Did not pass "// &
                "on the error of the C function."
            test_stability_hess_x_f_wrapper = .false.
        end if
        host_context%mock_error = 0

        ! a context this module did not create is reported rather than dereferenced
        foreign_context => foreign_context_target
        x = 1.0_rp
        call stability_hess_x_f_wrapper(x, hess_x, error, foreign_context)
        if (error /= 1) then
            write(stderr, *) "test_stability_hess_x_f_wrapper failed: Did not "// &
                "report an invalid context."
            test_stability_hess_x_f_wrapper = .false.
        end if

    end function test_stability_hess_x_f_wrapper

    logical(c_bool) function test_approx_hess_x_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the approximate Hessian linear
        ! transformation
        !
        use opentrustregion_core, only: hess_x_type
        use c_interface, only: c_callbacks_type, approx_hess_x_f_wrapper
        use test_reference, only: check_hess_x_funptr, host_context, &
                                  arm_host_context_c, arm_state_c, host_context_reached

        procedure(hess_x_type), pointer :: funptr
        type(c_callbacks_type), target :: callbacks
        class(*), pointer :: context, foreign_context
        real(rp), target :: foreign_context_target
        real(rp) :: x(n_param), hess_x(n_param)
        integer(ip) :: error

        ! assume tests pass
        test_approx_hess_x_f_wrapper = .true.

        ! inject mock C function next to the other Hessian linear transformations,
        ! which scale by different factors, so that a wrapper calling one of them is
        ! detected, and hand the bundle to the wrapper as its context
        callbacks%hess_x => mock_hess_x
        callbacks%stability_hess_x => mock_stability_hess_x
        callbacks%approx_hess_x => mock_approx_hess_x
        call arm_host_context_c(callbacks%host_context)
        call arm_state_c(callbacks)
        context => callbacks

        ! get pointer to subroutine
        funptr => approx_hess_x_f_wrapper

        ! test wrapper
        if (.not. check_hess_x_funptr(funptr, "approx_hess_x_f_wrapper", "", context, &
                                      6.0_rp)) test_approx_hess_x_f_wrapper = .false.

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("approx_hess_x_f_wrapper")) &
            test_approx_hess_x_f_wrapper = .false.

        ! check that an error of the C function is passed on
        host_context%mock_error = 2
        x = 1.0_rp
        call approx_hess_x_f_wrapper(x, hess_x, error, context)
        if (error /= 2) then
            write(stderr, *) "test_approx_hess_x_f_wrapper failed: Did not pass on "// &
                "the error of the C function."
            test_approx_hess_x_f_wrapper = .false.
        end if
        host_context%mock_error = 0

        ! a context this module did not create is reported rather than dereferenced
        foreign_context => foreign_context_target
        x = 1.0_rp
        call approx_hess_x_f_wrapper(x, hess_x, error, foreign_context)
        if (error /= 1) then
            write(stderr, *) "test_approx_hess_x_f_wrapper failed: Did not report "// &
                "an invalid context."
            test_approx_hess_x_f_wrapper = .false.
        end if

    end function test_approx_hess_x_f_wrapper

    logical(c_bool) function test_get_extra_trial_vectors_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the extra trial vector function
        !
        use opentrustregion_core, only: get_extra_trial_vectors_type
        use c_interface, only: c_callbacks_type, get_extra_trial_vectors_f_wrapper
        use test_reference, only: check_get_extra_trial_vectors_funptr, host_context, &
                                  arm_host_context_c, arm_state_c, &
                                  host_context_reached, n_extra_trial_vectors

        procedure(get_extra_trial_vectors_type), pointer :: funptr
        type(c_callbacks_type), target :: callbacks
        class(*), pointer :: context, foreign_context
        real(rp), target :: foreign_context_target
        real(rp) :: trial_vectors(n_param, n_extra_trial_vectors)
        integer(ip) :: error

        ! assume tests pass
        test_get_extra_trial_vectors_f_wrapper = .true.

        ! inject mock C function and hand the bundle to the wrapper as its context
        callbacks%get_extra_trial_vectors => mock_get_extra_trial_vectors
        call arm_host_context_c(callbacks%host_context)
        call arm_state_c(callbacks)
        context => callbacks

        ! get pointer to subroutine
        funptr => get_extra_trial_vectors_f_wrapper

        ! test wrapper
        if (.not. check_get_extra_trial_vectors_funptr( &
            funptr, "get_extra_trial_vectors_f_wrapper", "", context)) &
            test_get_extra_trial_vectors_f_wrapper = .false.

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("get_extra_trial_vectors_f_wrapper")) &
            test_get_extra_trial_vectors_f_wrapper = .false.

        ! check that an error of the C function is passed on
        host_context%mock_error = 2
        call get_extra_trial_vectors_f_wrapper(trial_vectors, error, context)
        if (error /= 2) then
            write(stderr, *) "test_get_extra_trial_vectors_f_wrapper failed: Did "// &
                "not pass on the error of the C function."
            test_get_extra_trial_vectors_f_wrapper = .false.
        end if
        host_context%mock_error = 0

        ! a context this module did not create is reported rather than dereferenced
        foreign_context => foreign_context_target
        call get_extra_trial_vectors_f_wrapper(trial_vectors, error, foreign_context)
        if (error /= 1) then
            write(stderr, *) "test_get_extra_trial_vectors_f_wrapper failed: Did "// &
                "not report an invalid context."
            test_get_extra_trial_vectors_f_wrapper = .false.
        end if

    end function test_get_extra_trial_vectors_f_wrapper

    logical(c_bool) function test_logger_f_wrapper() bind(C)
        !
        ! this function tests the Fortran wrapper for the logging function
        !
        use c_interface, only: c_callbacks_type, logger_f_wrapper
        use test_reference, only: host_context, arm_host_context_c, arm_state_c, &
                                  host_context_reached

        type(c_callbacks_type), target :: callbacks
        class(*), pointer :: context, foreign_context
        real(rp), target :: foreign_context_target

        ! assume tests pass
        test_logger_f_wrapper = .true.

        ! inject mock C function and hand the bundle to the wrapper as its context
        callbacks%logger => mock_logger
        call arm_host_context_c(callbacks%host_context)
        call arm_state_c(callbacks)
        context => callbacks

        ! call subroutine with a message with trailing blanks, which the mock logging
        ! function only records if they are dropped before the null terminator
        call logger_f_wrapper("test  ", context)

        ! check if logging test boolean is as expected
        if (.not. host_context%logger_called) then
            write(stderr, *) "test_logger_f_wrapper failed: Called logging "// &
                "subroutine wrong."
            test_logger_f_wrapper = .false.
        end if

        ! check that the wrapper handed the host context to the C function
        if (.not. host_context_reached("logger_f_wrapper")) &
            test_logger_f_wrapper = .false.

        ! a context this module did not create is dropped rather than dereferenced,
        ! the logger has no error channel so it must simply not be called
        foreign_context => foreign_context_target
        host_context%logger_called = .false.
        call logger_f_wrapper("test", foreign_context)
        if (host_context%logger_called) then
            write(stderr, *) "test_logger_f_wrapper failed: Called logging "// &
                "subroutine with an invalid context."
            test_logger_f_wrapper = .false.
        end if

    end function test_logger_f_wrapper

    logical(c_bool) function test_init_solver_settings_c() bind(C)
        !
        ! this function tests that the solver settings initialization routine correctly
        ! initializes all settings to their default values
        !
        use opentrustregion_core, only: default_solver_settings
        use c_interface, only: solver_settings_type_c, init_solver_settings_c
        use test_reference, only: operator(/=), get_reference_solver_values

        type(solver_settings_type_c) :: settings

        ! assume tests pass
        test_init_solver_settings_c = .true.

        ! initialize settings that hold the reference values, the conversion the
        ! initialization uses discards their callback functions and host contexts,
        ! which the conversion test covers
        call get_reference_solver_values(settings)
        call init_solver_settings_c(settings)

        ! check settings
        if (settings /= default_solver_settings) then
            write(stderr, *) "test_init_solver_settings_c failed: Settings not "// &
                "initialized correctly."
            test_init_solver_settings_c = .false.
        end if

    end function test_init_solver_settings_c

    logical(c_bool) function test_init_stability_settings_c() bind(C)
        !
        ! this function tests that the stability check settings initialization routine
        ! correctly initializes all settings to their default values
        !
        use opentrustregion_core, only: default_stability_settings
        use c_interface, only: stability_settings_type_c, init_stability_settings_c
        use test_reference, only: operator(/=), get_reference_stability_values

        type(stability_settings_type_c) :: settings

        ! assume tests pass
        test_init_stability_settings_c = .true.

        ! initialize settings that hold the reference values, the conversion the
        ! initialization uses discards their callback functions and host context,
        ! which the conversion test covers
        call get_reference_stability_values(settings)
        call init_stability_settings_c(settings)

        ! check settings
        if (settings /= default_stability_settings) then
            write(stderr, *) "test_init_stability_settings_c failed: Settings not "// &
                "initialized correctly."
            test_init_stability_settings_c = .false.
        end if

    end function test_init_stability_settings_c

    logical(c_bool) function test_solver_settings_size() bind(C)
        !
        ! this function tests that the size of the C solver settings is returned
        !
        use c_interface, only: solver_settings_type_c, solver_settings_size

        type(solver_settings_type_c) :: settings

        ! assume tests pass
        test_solver_settings_size = .true.

        ! check size
        if (solver_settings_size() /= c_sizeof(settings)) then
            write(stderr, *) "test_solver_settings_size failed: Returned size wrong."
            test_solver_settings_size = .false.
        end if

    end function test_solver_settings_size

    logical(c_bool) function test_stability_settings_size() bind(C)
        !
        ! this function tests that the size of the C stability check settings is
        ! returned
        !
        use c_interface, only: stability_settings_type_c, stability_settings_size

        type(stability_settings_type_c) :: settings

        ! assume tests pass
        test_stability_settings_size = .true.

        ! check size
        if (stability_settings_size() /= c_sizeof(settings)) then
            write(stderr, *) "test_stability_settings_size failed: Returned size wrong."
            test_stability_settings_size = .false.
        end if

    end function test_stability_settings_size

    logical(c_bool) function test_solver_state_size() bind(C)
        !
        ! this function tests that the size of the C solver state is returned
        !
        use c_interface, only: solver_state_type_c, solver_state_size

        type(solver_state_type_c) :: state

        ! assume tests pass
        test_solver_state_size = .true.

        ! check size
        if (solver_state_size() /= c_sizeof(state)) then
            write(stderr, *) "test_solver_state_size failed: Returned size wrong."
            test_solver_state_size = .false.
        end if

    end function test_solver_state_size

    logical(c_bool) function test_stability_state_size() bind(C)
        !
        ! this function tests that the size of the C stability check state is returned
        !
        use c_interface, only: stability_state_type_c, stability_state_size

        type(stability_state_type_c) :: state

        ! assume tests pass
        test_stability_state_size = .true.

        ! check size
        if (stability_state_size() /= c_sizeof(state)) then
            write(stderr, *) "test_stability_state_size failed: Returned size wrong."
            test_stability_state_size = .false.
        end if

    end function test_stability_state_size

    logical(c_bool) function test_assign_solver_f_c() bind(C)
        !
        ! this function tests that the function that converts solver settings from C to
        ! Fortran correctly perform this conversion
        !
        use opentrustregion_core, only: solver_settings_type, default_solver_settings
        use c_interface, only: solver_settings_type_c, assignment(=)
        use test_reference, only: ref_solver_settings, get_reference_solver_values, &
                                  operator(/=), same_callbacks, unset_callbacks, &
                                  callbacks_wrapped

        type(solver_settings_type_c) :: settings_c
        type(solver_settings_type) :: settings, expected_settings
        integer(ip) :: i
        character(len=38), parameter :: logical_names(7) = &
            [character(len=38) :: "stability", "line_search", "refresh_hess", &
             "grad_noise", "hess_symm", "stability_settings.hess_symm", &
             "stability_settings.stop_on_instability"]

        ! assume tests pass
        test_assign_solver_f_c = .true.

        ! initialize the C settings with the reference values and callback functions
        call get_reference_solver_values(settings_c)

        ! convert to Fortran settings
        settings = settings_c

        ! check that every callback function, including those of the nested stability
        ! check settings, is converted to its wrapper
        if (.not. callbacks_wrapped(settings)) then
            write(stderr, *) "test_assign_solver_f_c failed: Callback functions "// &
                "not converted to their wrappers."
            test_assign_solver_f_c = .false.
        end if

        ! check against reference values
        if (settings /= ref_solver_settings) then
            write(stderr, *) "test_assign_solver_f_c failed: Settings not "// &
                "converted correctly."
            test_assign_solver_f_c = .false.
        end if

        ! convert again with only one of the logicals other than initialized set at a
        ! time, since the logicals cannot all differ from each other and from their
        ! default values, so that a logical that is swapped with another or not
        ! converted is detected
        do i = 1, size(logical_names)
            call get_reference_solver_values(settings_c, &
                                             trim(logical_names(i))//c_null_char)
            settings_c%initialized = .true.
            settings_c%stability_settings%initialized = .true.
            expected_settings = ref_solver_settings
            expected_settings%stability = logical_names(i) == "stability"
            expected_settings%line_search = logical_names(i) == "line_search"
            expected_settings%refresh_hess = logical_names(i) == "refresh_hess"
            expected_settings%grad_noise = logical_names(i) == "grad_noise"
            expected_settings%hess_symm = logical_names(i) == "hess_symm"
            expected_settings%stability_settings%hess_symm = &
                logical_names(i) == "stability_settings.hess_symm"
            expected_settings%stability_settings%stop_on_instability = &
                logical_names(i) == "stability_settings.stop_on_instability"
            settings = settings_c
            if (settings /= expected_settings) then
                write(stderr, *) "test_assign_solver_f_c failed: Settings with "// &
                    "only "//trim(logical_names(i))//" set not converted correctly."
                test_assign_solver_f_c = .false.
            end if
        end do

        ! convert initialized C settings without callback functions and check that no
        ! callback functions are associated
        call unset_callbacks(settings_c)
        settings = settings_c
        if (.not. same_callbacks(settings, default_solver_settings)) then
            write(stderr, *) "test_assign_solver_f_c failed: Function pointers "// &
                "associated for callback functions that were not provided."
            test_assign_solver_f_c = .false.
        end if

        ! convert C settings with callback functions that were not initialized, the
        ! custom values and callback functions they still carry have to be replaced by
        ! the default settings
        call get_reference_solver_values(settings_c)
        settings_c%initialized = .false.
        settings = settings_c
        if (.not. same_callbacks(settings, default_solver_settings)) then
            write(stderr, *) "test_assign_solver_f_c failed: Function pointers "// &
                "converted for settings that were not initialized."
            test_assign_solver_f_c = .false.
        end if
        if (settings /= default_solver_settings) then
            write(stderr, *) "test_assign_solver_f_c failed: Settings that were "// &
                "not initialized not converted to default values."
            test_assign_solver_f_c = .false.
        end if

    end function test_assign_solver_f_c

    logical(c_bool) function test_assign_stability_f_c() bind(C)
        !
        ! this function tests that the function that converts stability check settings
        ! from C to Fortran correctly performs this conversion
        !
        use opentrustregion_core, only: stability_settings_type, &
                                        default_stability_settings
        use c_interface, only: stability_settings_type_c, assignment(=)
        use test_reference, only: ref_stability_settings, &
                                  get_reference_stability_values, operator(/=), &
                                  same_callbacks, unset_callbacks, callbacks_wrapped

        type(stability_settings_type_c) :: settings_c
        type(stability_settings_type) :: settings, expected_settings
        integer(ip) :: i
        character(len=19), parameter :: logical_names(2) = &
            [character(len=19) :: "hess_symm", "stop_on_instability"]

        ! assume tests pass
        test_assign_stability_f_c = .true.

        ! initialize the C settings with the reference values and callback functions
        call get_reference_stability_values(settings_c)

        ! convert to Fortran settings
        settings = settings_c

        ! check that every callback function is converted to its wrapper
        if (.not. callbacks_wrapped(settings)) then
            write(stderr, *) "test_assign_stability_f_c failed: Callback functions "// &
                "not converted to their wrappers."
            test_assign_stability_f_c = .false.
        end if

        ! check against reference values
        if (settings /= ref_stability_settings) then
            write(stderr, *) "test_assign_stability_f_c failed: Settings not "// &
                "converted correctly."
            test_assign_stability_f_c = .false.
        end if

        ! convert again with only one of the logicals other than initialized set at a
        ! time, so that a logical that is swapped with another or not converted is
        ! detected
        do i = 1, size(logical_names)
            call get_reference_stability_values(settings_c)
            settings_c%hess_symm = logical_names(i) == "hess_symm"
            settings_c%stop_on_instability = logical_names(i) == "stop_on_instability"
            expected_settings = ref_stability_settings
            expected_settings%hess_symm = logical_names(i) == "hess_symm"
            expected_settings%stop_on_instability = &
                logical_names(i) == "stop_on_instability"
            settings = settings_c
            if (settings /= expected_settings) then
                write(stderr, *) "test_assign_stability_f_c failed: Settings with "// &
                    "only "//trim(logical_names(i))//" set not converted correctly."
                test_assign_stability_f_c = .false.
            end if
        end do

        ! convert initialized C settings without callback functions and check that no
        ! callback functions are associated
        call unset_callbacks(settings_c)
        settings = settings_c
        if (.not. same_callbacks(settings, default_stability_settings)) then
            write(stderr, *) "test_assign_stability_f_c failed: Function pointers "// &
                "associated for callback functions that were not provided."
            test_assign_stability_f_c = .false.
        end if

        ! convert C settings with callback functions that were not initialized, the
        ! custom values and callback functions they still carry have to be replaced by
        ! the default settings
        call get_reference_stability_values(settings_c)
        settings_c%initialized = .false.
        settings = settings_c
        if (.not. same_callbacks(settings, default_stability_settings)) then
            write(stderr, *) "test_assign_stability_f_c failed: Function pointers "// &
                "converted for settings that were not initialized."
            test_assign_stability_f_c = .false.
        end if
        if (settings /= default_stability_settings) then
            write(stderr, *) "test_assign_stability_f_c failed: Settings that were "// &
                "not initialized not converted to default values."
            test_assign_stability_f_c = .false.
        end if

    end function test_assign_stability_f_c

    logical(c_bool) function test_assign_solver_c_f() bind(C)
        !
        ! this function tests that the function that converts solver settings from
        ! Fortran to C correctly performs this conversion
        !
        use opentrustregion_core, only: solver_settings_type, default_solver_settings
        use c_interface, only: solver_settings_type_c, assignment(=)
        use test_reference, only: ref_solver_settings, operator(/=), same_callbacks, &
                                  unset_callbacks, get_reference_solver_values

        type(solver_settings_type) :: settings
        type(solver_settings_type_c) :: settings_c, no_callbacks_c
        integer(ip) :: i
        character(len=38), parameter :: logical_names(7) = &
            [character(len=38) :: "stability", "line_search", "refresh_hess", &
             "grad_noise", "hess_symm", "stability_settings.hess_symm", &
             "stability_settings.stop_on_instability"]

        ! assume tests pass
        test_assign_solver_c_f = .true.

        ! convert Fortran settings with the reference values to C settings which hold
        ! callback functions and host contexts that the conversion has to discard
        settings = ref_solver_settings
        call get_reference_solver_values(settings_c)
        settings_c = settings

        ! check that no callback function pointers and host contexts are associated
        call unset_callbacks(no_callbacks_c)
        if (.not. same_callbacks(settings_c, no_callbacks_c)) then
            write(stderr, *) "test_assign_solver_c_f failed: Callback function "// &
                "pointers associated."
            test_assign_solver_c_f = .false.
        end if
        if (c_associated(settings_c%context)) then
            write(stderr, *) "test_assign_solver_c_f failed: Host context associated."
            test_assign_solver_c_f = .false.
        end if
        if (c_associated(settings_c%stability_settings%context)) then
            write(stderr, *) "test_assign_solver_c_f failed: Host context of "// &
                "nested stability check settings associated."
            test_assign_solver_c_f = .false.
        end if

        ! check the converted C settings against the reference values
        if (settings_c /= ref_solver_settings) then
            write(stderr, *) "test_assign_solver_c_f failed: Settings not "// &
                "converted correctly."
            test_assign_solver_c_f = .false.
        end if

        ! convert the default settings into C settings which hold the reference values
        ! and are marked as not initialized, so that a field which is not converted,
        ! including the initialized flags, keeps a value that differs from the
        ! expected one
        call get_reference_solver_values(settings_c)
        settings_c%initialized = .false.
        settings_c%stability_settings%initialized = .false.
        settings = default_solver_settings
        settings_c = settings
        if (settings_c /= default_solver_settings) then
            write(stderr, *) "test_assign_solver_c_f failed: Default settings not "// &
                "converted correctly."
            test_assign_solver_c_f = .false.
        end if

        ! convert again with only one of the logicals set at a time, since the logicals
        ! cannot all differ from each other and from their default values, so that a
        ! logical that is swapped with another or not converted is detected
        do i = 1, size(logical_names)
            settings = ref_solver_settings
            settings%stability = logical_names(i) == "stability"
            settings%line_search = logical_names(i) == "line_search"
            settings%refresh_hess = logical_names(i) == "refresh_hess"
            settings%grad_noise = logical_names(i) == "grad_noise"
            settings%hess_symm = logical_names(i) == "hess_symm"
            settings%stability_settings%hess_symm = &
                logical_names(i) == "stability_settings.hess_symm"
            settings%stability_settings%stop_on_instability = &
                logical_names(i) == "stability_settings.stop_on_instability"
            settings_c = settings
            if (settings_c /= settings) then
                write(stderr, *) "test_assign_solver_c_f failed: Settings with "// &
                    "only "//trim(logical_names(i))//" set not converted correctly."
                test_assign_solver_c_f = .false.
            end if
        end do

    end function test_assign_solver_c_f

    logical(c_bool) function test_assign_stability_c_f() bind(C)
        !
        ! this function tests that the function that converts stability check settings
        ! from Fortran to C correctly performs this conversion
        !
        use opentrustregion_core, only: stability_settings_type, &
                                        default_stability_settings
        use c_interface, only: stability_settings_type_c, assignment(=)
        use test_reference, only: ref_stability_settings, operator(/=), &
                                  same_callbacks, unset_callbacks, &
                                  get_reference_stability_values

        type(stability_settings_type) :: settings
        type(stability_settings_type_c) :: settings_c, no_callbacks_c
        integer(ip) :: i
        character(len=19), parameter :: logical_names(2) = &
            [character(len=19) :: "hess_symm", "stop_on_instability"]

        ! assume tests pass
        test_assign_stability_c_f = .true.

        ! convert Fortran settings with the reference values to C settings which hold
        ! callback functions and a host context that the conversion has to discard
        settings = ref_stability_settings
        call get_reference_stability_values(settings_c)
        settings_c = settings

        ! check that no callback function pointers and host context are associated
        call unset_callbacks(no_callbacks_c)
        if (.not. same_callbacks(settings_c, no_callbacks_c)) then
            write(stderr, *) "test_assign_stability_c_f failed: Callback function "// &
                "pointers associated."
            test_assign_stability_c_f = .false.
        end if
        if (c_associated(settings_c%context)) then
            write(stderr, *) "test_assign_stability_c_f failed: Host context "// &
                "associated."
            test_assign_stability_c_f = .false.
        end if

        ! check the converted C settings against the reference values
        if (settings_c /= ref_stability_settings) then
            write(stderr, *) "test_assign_stability_c_f failed: Settings not "// &
                "converted correctly."
            test_assign_stability_c_f = .false.
        end if

        ! convert the default settings into C settings which hold the reference values
        ! and are marked as not initialized, so that a field which is not converted,
        ! including the initialized flag, keeps a value that differs from the expected
        ! one
        call get_reference_stability_values(settings_c)
        settings_c%initialized = .false.
        settings = default_stability_settings
        settings_c = settings
        if (settings_c /= default_stability_settings) then
            write(stderr, *) "test_assign_stability_c_f failed: Default settings "// &
                "not converted correctly."
            test_assign_stability_c_f = .false.
        end if

        ! convert again with only one of the logicals set at a time, since the logicals
        ! cannot all differ from each other and from their default values, so that a
        ! logical that is swapped with another or not converted is detected
        do i = 1, size(logical_names)
            settings = ref_stability_settings
            settings%hess_symm = logical_names(i) == "hess_symm"
            settings%stop_on_instability = logical_names(i) == "stop_on_instability"
            settings_c = settings
            if (settings_c /= settings) then
                write(stderr, *) "test_assign_stability_c_f failed: Settings with "// &
                    "only "//trim(logical_names(i))//" set not converted correctly."
                test_assign_stability_c_f = .false.
            end if
        end do

    end function test_assign_stability_c_f

    logical(c_bool) function test_assign_solver_state_c_f() bind(C)
        !
        ! this function tests that the function that converts a solver state from
        ! Fortran to C correctly performs this conversion
        !
        use opentrustregion_core, only: solver_state_type
        use c_interface, only: solver_state_type_c, assignment(=)
        use test_reference, only: ref_solver_state, operator(/=)

        type(solver_state_type) :: state
        type(solver_state_type_c) :: state_c

        ! assume tests pass
        test_assign_solver_state_c_f = .true.

        ! convert the reference state, whose fields all differ from each other, and
        ! check every field, including those of the nested stability check state
        state_c = ref_solver_state
        if (state_c /= ref_solver_state) then
            write(stderr, *) "test_assign_solver_state_c_f failed: State not "// &
                "converted correctly."
            test_assign_solver_state_c_f = .false.
        end if

        ! convert the reference state with the opposite maximum precision flag, so
        ! that a conversion which writes a constant flag is detected
        state = ref_solver_state
        state%max_precision_reached = .false.
        state_c = state
        if (state_c /= state) then
            write(stderr, *) "test_assign_solver_state_c_f failed: State with the "// &
                "opposite maximum precision flag not converted correctly."
            test_assign_solver_state_c_f = .false.
        end if

    end function test_assign_solver_state_c_f

    logical(c_bool) function test_assign_stability_state_c_f() bind(C)
        !
        ! this function tests that the function that converts a stability check state
        ! from Fortran to C correctly performs this conversion
        !
        use c_interface, only: stability_state_type_c, assignment(=)
        use test_reference, only: ref_stability_state, operator(/=)

        type(stability_state_type_c) :: state_c

        ! assume tests pass
        test_assign_stability_state_c_f = .true.

        ! convert the reference state, whose fields all differ from each other, and
        ! check every field
        state_c = ref_stability_state
        if (state_c /= ref_stability_state) then
            write(stderr, *) "test_assign_stability_state_c_f failed: State not "// &
                "converted correctly."
            test_assign_stability_state_c_f = .false.
        end if

    end function test_assign_stability_state_c_f

    logical(c_bool) function test_character_from_c() bind(C)
        !
        ! this function tests conversion of a null-terminated keyword field of the C
        ! settings to a Fortran character string
        !
        use opentrustregion_core, only: kw_len
        use c_interface, only: character_from_c

        character(kind=c_char) :: char_c(kw_len + 3)
        character(len=:), allocatable :: char_f

        ! assume tests pass
        test_character_from_c = .true.

        ! check that a keyword terminated by a null character is converted up to it
        char_c = c_null_char
        char_c(1:4) = ["t", "e", "s", "t"]
        char_f = character_from_c(char_c)
        if (len(char_f) /= 4 .or. char_f /= "test") then
            write(stderr, *) "test_character_from_c failed: Terminated keyword not "// &
                "converted correctly."
            test_character_from_c = .false.
        end if

        ! check that a field without a null character is taken whole without reading
        ! past it into the characters that follow it here
        char_c(1:kw_len + 1) = "x"
        char_c(kw_len + 2) = "y"
        char_f = character_from_c(char_c)
        if (len(char_f) /= kw_len + 1 .or. char_f /= repeat("x", kw_len + 1)) then
            write(stderr, *) "test_character_from_c failed: Field without null "// &
                "character not converted correctly."
            test_character_from_c = .false.
        end if

    end function test_character_from_c

    logical(c_bool) function test_character_to_c() bind(C)
        !
        ! this function tests conversion of a Fortran character string to a C
        ! null-terminated character array
        !
        use opentrustregion_core, only: kw_len
        use c_interface, only: character_to_c

        character(len=*), parameter :: test_string = "test  "
        character(kind=c_char) :: char_c(kw_len + 1)
        integer(ip) :: n, i

        ! assume tests pass
        test_character_to_c = .true.

        ! perform conversion, the array has the size of the keyword fields of the C
        ! settings by declaration
        char_c = character_to_c(test_string)

        ! check characters, trailing blanks are dropped
        n = len_trim(test_string)
        do i = 1, n
            if (char_c(i) /= test_string(i:i)) then
                write(stderr, *) "test_character_to_c failed: Character array "// &
                    "mismatch at character ", i, "."
                test_character_to_c = .false.
            end if
        end do

        ! check null terminator and that the remainder is filled with null characters
        if (any(char_c(n + 1:) /= c_null_char)) then
            write(stderr, *) "test_character_to_c failed: Character array not "// &
                "filled with null characters after the string."
            test_character_to_c = .false.
        end if

    end function test_character_to_c

end module c_interface_unit_tests
