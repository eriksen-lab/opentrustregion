# Copyright (C) 2025- Jonas Greiner
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.

from __future__ import annotations

import numpy as np
import weakref
from ctypes import POINTER, byref, c_void_p
from dataclasses import dataclass
from inspect import signature
from typing import TYPE_CHECKING
from pyopentrustregion.python_interface import (
    lib,
    c_int,
    c_real,
    callback_type,
    CallbackInterface,
    hess_x_interface_type,
    HessXPyInterface,
    c_buffer,
    write_back,
    LibraryCall,
)

if TYPE_CHECKING:
    from typing import Tuple, Callable, Optional, Any, Dict, Sequence
    from pyopentrustregion.python_interface import SolverSettings

    GetResponseType = Callable[[np.ndarray, np.ndarray], None]
    EvaluateDMType = Callable[
        [np.ndarray, Optional[np.ndarray], bool],
        Tuple[float, Optional[GetResponseType]],
    ]


# callback function ctypes specifications, ctypes can only deal with simple return
# types so we interface to Fortran subroutines by creating pointers to the relevant data
get_response_interface_type = callback_type(c_int, POINTER(c_real), POINTER(c_real))
evaluate_dm_interface_type = callback_type(
    c_int,
    POINTER(c_real),
    POINTER(c_real),
    POINTER(c_real),
    POINTER(get_response_interface_type),
)


# define interface factories
@dataclass
class GetResponseInterface(CallbackInterface):
    """
    this class provides the interface to write the response to the memory provided for
    a given density matrix
    """

    get_response: GetResponseType
    n_ao: int
    n_particle: int
    closed_shell: bool

    def call(self, dm_ao_ptr, response_ptr) -> int:
        # convert matrix pointers to numpy arrays and make the density matrix read-only
        if self.closed_shell:
            dm_ao = np.ctypeslib.as_array(dm_ao_ptr, shape=2 * (self.n_ao,))
            response = np.ctypeslib.as_array(response_ptr, shape=2 * (self.n_ao,))
        else:
            dm_ao = np.ctypeslib.as_array(
                dm_ao_ptr, shape=(self.n_particle, self.n_ao, self.n_ao)
            )
            response = np.ctypeslib.as_array(
                response_ptr, shape=(self.n_particle, self.n_ao, self.n_ao)
            )
        dm_ao.flags.writeable = False

        # get response
        self.get_response(dm_ao, response)

        return 0


@dataclass
class EvaluateDMInterface(CallbackInterface):
    """
    this class provides the interface to the density matrix evaluating function
    """

    evaluate_dm: EvaluateDMType
    n_ao: int
    n_particle: int
    closed_shell: bool
    get_response_funptr: Optional[Any] = None

    def call(self, dm_ao_ptr, energy_ptr, fock_ptr, get_response_funptr) -> int:
        # convert matrix pointers to numpy arrays and make the density matrix read-only
        shape = (
            2 * (self.n_ao,)
            if self.closed_shell
            else (self.n_particle, self.n_ao, self.n_ao)
        )
        dm_ao = np.ctypeslib.as_array(dm_ao_ptr, shape=shape)
        dm_ao.flags.writeable = False
        fock = np.ctypeslib.as_array(fock_ptr, shape=shape) if fock_ptr else None

        # get energy, and the Fock matrix and response function where wanted
        energy_ptr[0], get_response = self.evaluate_dm(
            dm_ao, fock, bool(get_response_funptr)
        )

        if get_response_funptr:
            if get_response is None:
                self.library_call.failure = RuntimeError(
                    "evaluate_dm returned no response function although one was "
                    "requested."
                )
                return 1

            # keep the interface of the response function on this object so that it is
            # not garbage collected while the library still calls it
            self.get_response_funptr = get_response_interface_type(
                GetResponseInterface(
                    get_response, self.n_ao, self.n_particle, self.closed_shell
                )
            )
            get_response_funptr[0] = self.get_response_funptr

        return 0


@dataclass
class ObjFuncPyInterface:
    """
    this class provides the Python interface to the objective function a factory
    returns, which is called with the context the factory has written into the solver
    settings and keeps the owner of the factory's object alive
    """

    obj_func_funptr: Any
    saved_objects: Dict[str, Any]
    context: Optional[int] = None

    def __call__(self, kappa: np.ndarray) -> float:
        # initialize real
        func = c_real()

        # get pointers to arrays
        kappa_buffer = c_buffer(kappa)
        kappa_ptr = kappa_buffer.ctypes.data_as(POINTER(c_real))

        # objective function
        LibraryCall("objective function", kappa_buffer.size).run(
            self.obj_func_funptr, kappa_ptr, byref(func), self.context
        )

        return func.value


def extension_functions(
    update_orbs_funptr: Any,
    obj_func_funptr: Any,
    solver_settings: SolverSettings,
    copy_back: Optional[Callable[[], None]] = None,
) -> Tuple[UpdateOrbsPyInterface, ObjFuncPyInterface]:
    """
    this function returns the orbital updating function and the objective function a
    factory returns, the Python interfaces to the C functions the C factory returned,
    which are called with the context the factory has written into the solver settings
    and keep the owner of the factory's object alive, which the factory has handed the
    settings, and the orbital update of which copies the orbitals back if the library
    moves a copy of them
    """
    saved_objects = {"owner": solver_settings._extension_owner}
    context = solver_settings.settings_c.context
    return (
        UpdateOrbsPyInterface(
            update_orbs_funptr=update_orbs_funptr,
            saved_objects=saved_objects,
            context=context,
            copy_back=copy_back,
        ),
        ObjFuncPyInterface(
            obj_func_funptr=obj_func_funptr,
            saved_objects=saved_objects,
            context=context,
        ),
    )


def release_extension(extension: Optional[int]) -> None:
    """
    this function frees the extension object a C factory returned, looking up the
    release of the library when it runs, so that tests can replace it
    """
    lib.release_extension.restype = None
    lib.release_extension.argtypes = [c_void_p]
    lib.release_extension(extension)


class ExtensionOwner:
    """
    this class owns the extension object a factory created for a Python host and the
    solver settings it wired, which, like their nested stability check settings, keep
    their latest owner alive in place of the owner of the object they were wired with
    before, which the new owner keeps alive; the functions the factory returned keep
    this owner alive rather than the settings, since the owner of a later factory can
    take these functions as the host's, which would otherwise keep the settings that
    keep it alive in a reference cycle; it releases the object once nothing keeps it
    alive any longer and keeps alive what the object calls: the callback interfaces of
    the factory call, the C callback functions of the solver settings and their nested
    settings, which the object took from them and may call once only the nested
    settings keep it alive, the settings of the extension and the record of the solver
    state
    """

    def __init__(
        self,
        extension: Optional[int],
        solver_settings: SolverSettings,
        saved_objects: Dict[str, Any],
    ):
        self.extension = extension
        self.saved_objects = {
            **saved_objects,
            "settings_callbacks": (
                solver_settings._callbacks,
                solver_settings.stability_settings._callbacks,
            ),
            "wired_before": getattr(solver_settings, "_extension_owner", None),
        }
        self.release = weakref.finalize(self, release_extension, extension)
        solver_settings._extension_owner = self
        solver_settings.stability_settings._extension_owner = self


class OrbitalOwner(ExtensionOwner):
    """
    this class owns the orbital basis object an MO or OAO factory created for a Python
    host like ExtensionOwner and also holds the dimensions of its orbitals and, if the
    library moves a copy of the orbitals of the caller, the function that copies them
    back, which the density QN factory, which builds on the object, needs for its own
    callback interfaces and orbital updating function
    """

    def __init__(
        self,
        extension: Optional[int],
        solver_settings: SolverSettings,
        saved_objects: Dict[str, Any],
        n_ao: int,
        n_particle: int,
        copy_back: Optional[Callable[[], None]] = None,
    ):
        super().__init__(extension, solver_settings, saved_objects)
        self.n_ao = n_ao
        self.n_particle = n_particle
        self.copy_back = copy_back


def check_callback_arguments(
    callback: Any, name: str, arguments: Sequence[str]
) -> None:
    """
    this function raises if a callback cannot be called with the given positional
    arguments, which the C interface cannot check since it only receives a function
    pointer; callbacks without an inspectable signature are not checked
    """
    try:
        sig = signature(callback)
    except (ValueError, TypeError):
        return
    try:
        sig.bind(*arguments)
    except TypeError:
        raise TypeError(f"{name} has to take ({', '.join(arguments)}).") from None


@dataclass
class UpdateOrbsPyInterface:
    """
    this class provides the Python interface to the orbital updating function a factory
    returns, which is called with the context the factory has written into the solver
    settings and keeps the owner of the factory's object alive
    """

    update_orbs_funptr: Any
    saved_objects: Dict[str, Any]
    hess_x: Optional[Callable[[np.ndarray, np.ndarray], None]] = None
    context: Optional[int] = None
    # function copying the orbitals back to the array of the caller after every update
    # if the library moves a copy of them
    copy_back: Optional[Callable[[], None]] = None

    def __call__(
        self, kappa: np.ndarray, grad: np.ndarray, h_diag: np.ndarray
    ) -> Tuple[float, Callable[[np.ndarray, np.ndarray], None]]:
        # initialize real
        func = c_real()

        # get pointers to arrays
        kappa_buffer, grad_buffer, h_diag_buffer = (
            c_buffer(kappa),
            c_buffer(grad),
            c_buffer(h_diag),
        )
        kappa_ptr = kappa_buffer.ctypes.data_as(POINTER(c_real))
        grad_ptr = grad_buffer.ctypes.data_as(POINTER(c_real))
        h_diag_ptr = h_diag_buffer.ctypes.data_as(POINTER(c_real))

        # initialize Hessian linear transformation function pointer
        hess_x_funptr = hess_x_interface_type()

        # update orbital function and copy the orbitals back, also on failure, since
        # they may have been moved by then
        try:
            LibraryCall("orbital update", kappa_buffer.size).run(
                self.update_orbs_funptr,
                kappa_ptr,
                byref(func),
                grad_ptr,
                h_diag_ptr,
                byref(hess_x_funptr),
                self.context,
            )
        finally:
            if self.copy_back is not None:
                self.copy_back()
        write_back(grad, grad_buffer)
        write_back(h_diag, h_diag_buffer)

        # keep the interface of the Hessian linear transformation available as an
        # attribute and let it keep the owner of the factory's object alive, not this
        # function, which keeps it
        self.hess_x = HessXPyInterface(
            hess_x_funptr, self.context, _owner=self.saved_objects["owner"]
        )

        return func.value, self.hess_x
