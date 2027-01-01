# type: ignore
import ctypes
import inspect
import os
import os.path as osp
import platform
import sys
from collections.abc import Sequence
from ctypes import POINTER, Structure, byref, c_bool, c_double, c_float, c_int
from typing import ClassVar, TypeAlias

import numpy as np
from numpy.ctypeslib import ndpointer
from numpy.typing import NDArray


def ndpointer_or_null(*args, **kwargs):
    # allows passing None to fortran optional arguments
    # from https://stackoverflow.com/a/37664693/1022775
    base = ndpointer(*args, **kwargs)

    def from_param(cls, obj):
        if obj is None:
            return obj
        return base.from_param(obj)

    return type(base.__name__, (base,), {"from_param": classmethod(from_param)})


numpy_3d = ndpointer(c_double, flags="C_CONTIGUOUS", ndim=3)
numpy_2d = ndpointer(c_double, flags="C_CONTIGUOUS", ndim=2)
numpy_1d = ndpointer(c_double, flags="C_CONTIGUOUS")
numpy_1d_or_null = ndpointer_or_null(c_double, flags="C_CONTIGUOUS")
numpy_1d_int = ndpointer(c_int, flags="C_CONTIGUOUS")

Array1D: TypeAlias = Sequence[np.number | float | int] | NDArray[np.number]
NumberOrArray1D: TypeAlias = float | Array1D

BASEDIR = osp.abspath(osp.dirname(__file__))
if platform.system() == "Windows":
    DLLNAME = "cambdll.dll"

else:
    DLLNAME = "camblib.so"
CAMBL = osp.join(BASEDIR, DLLNAME)


# Fortran does not standardize how module procedure/variable names are exported from a
# shared library. Every call site in this package spells names in gfortran's convention
# (__module_MOD_name); _NAME_MANGLERS below remaps that to whichever convention the loaded
# library actually uses, determined once by probing for a known symbol in _detect_compiler().
def _gfortran_mangle(module, name, kind="proc"):
    return f"__{module}_MOD_{name}"


def _ifort_mangle(module, name, kind="proc"):
    return f"{module}_mp_{name}_"


def _flang_mangle(module, name, kind="proc"):
    # LLVM flang: procedures are tagged P, module variables/parameters are tagged E.
    return f"_QM{module}{'E' if kind == 'data' else 'P'}{name}"


_NAME_MANGLERS = {"gfortran": _gfortran_mangle, "ifort": _ifort_mangle, "flang": _flang_mangle}

compiler = "gfortran"
gfortran = True


class MultiCompilerLoader(ctypes.CDLL):
    def __getitem__(self, name_or_ordinal):
        if compiler == "gfortran" or not isinstance(name_or_ordinal, str) or "_MOD_" not in name_or_ordinal:
            return super().__getitem__(name_or_ordinal)
        module, name = name_or_ordinal[2:].split("_MOD_", 1)
        return super().__getitem__(_NAME_MANGLERS[compiler](module, name))


if not osp.isfile(CAMBL):
    sys.exit(
        f"Library file {CAMBL} does not exist.\nMake sure you have installed or built the camb package "
        '(e.g. using "python setup.py make"); or remove any old conflicting installation and install again.'
    )

if platform.system() == "Windows" and osp.isfile(osp.join(BASEDIR, "libomp.dll")):
    # Windows builds with LLVM flang link OpenMP dynamically against LLVM's own libomp.dll
    # (bundled alongside cambdll.dll; see setup.py). If anything else already loaded in the
    # process (e.g. scipy/MKL's libiomp5md.dll) has initialized a *different* OpenMP runtime,
    # loading a second one aborts the process with "OMP: Error #15: ... already initialized."
    # This is a well-known conflict across the numpy/scipy Windows ecosystem (the same fix is
    # used by e.g. PyTorch); only applied here, and only if the user hasn't already set it.
    os.environ.setdefault("KMP_DUPLICATE_LIB_OK", "TRUE")

camblib = ctypes.LibraryLoader(MultiCompilerLoader).LoadLibrary(CAMBL)

_raw_getitem = ctypes.CDLL.__getitem__
for compiler, mangler in _NAME_MANGLERS.items():
    try:
        _raw_getitem(camblib, mangler("handles", "getallocatablesize"))
        break
    except (OSError, AttributeError, ValueError):
        continue
else:
    sys.exit(
        f"Could not determine the Fortran name-mangling convention used by {CAMBL}.\n"
        "Recognized conventions: " + ", ".join(_NAME_MANGLERS) + "."
    )

gfortran = compiler == "gfortran"


class _dll_value:
    __slots__ = ["f"]

    def __init__(self, f):
        self.f = f

    def __get__(self, instance, owner):
        return self.f.value

    def __set__(self, instance, value):
        self.f.value = value


class _dll_logical(_dll_value):
    # Fortran logicals are 4 bytes (setting one byte with c_bool does not make the -1 used for .true. by Intel false)
    __slots__ = []

    def __get__(self, instance, owner):
        return self.f.value != 0

    def __set__(self, instance, value):
        self.f.value = int(bool(value))


def import_property(tp, module, func):
    name = _NAME_MANGLERS[compiler](module.lower(), func.lower(), kind="data")
    if tp is c_bool:
        return _dll_logical(c_int.in_dll(camblib, name))
    return _dll_value(tp.in_dll(camblib, name))


def _check_cpu():
    # The PyPI wheels for Linux and Windows on x86-64 use AVX2 and FMA. Without this check, running on a CPU (or virtual
    # machine) that does not have them ends Python with an illegal instruction error.
    try:
        if not import_property(c_bool, "config", "requires_avx2").f.value:
            return
    except ValueError:
        return  # library built from an older version, see check_fortran_version
    try:
        from numpy._core._multiarray_umath import __cpu_features__ as features
    except ImportError:
        from numpy.core._multiarray_umath import __cpu_features__ as features
    if not (features.get("AVX2", True) and features.get("FMA3", True)):
        raise ImportError(
            "This CAMB binary needs a CPU with AVX2 and FMA. To use CAMB on this machine compile it from source, using "
            '"pip install --force-reinstall --no-deps --no-binary camb camb" (needs gfortran), or install from conda-forge.'
        )


_check_cpu()


def lib_import(module_name, class_name, func_name, restype=None):
    if class_name:
        class_name += "_"
    func = getattr(camblib, "__" + module_name.lower() + "_MOD_" + (class_name + func_name).lower())
    if restype:
        func.restype = restype
    return func


def filepath_to_fortran(path):
    encoded = os.fsencode(os.fspath(path))
    return ctypes.create_string_buffer(encoded), ctypes.c_long(len(encoded))


def set_cl_template_file(cl_template_file=None):
    if cl_template_file and not osp.exists(cl_template_file):
        raise ValueError(f"File not found : {cl_template_file}")

    template = cl_template_file or osp.join(BASEDIR, "HighLExtrapTemplate_lenspotentialCls.dat")
    if not osp.exists(template):
        template = osp.abspath(osp.join(BASEDIR, "..", "fortran", "HighLExtrapTemplate_lenspotentialCls.dat"))
    func = camblib.__handles_MOD_set_cls_template
    func.argtypes = [ctypes.c_char_p, ctypes.c_long]
    s, path_len = filepath_to_fortran(template)
    func(s, path_len)


def check_fortran_version(version):
    func = camblib.__camb_MOD_camb_getversion
    func.argtypes = [ctypes.c_char_p, ctypes.c_long]
    s = ctypes.create_string_buffer(33)
    func(s, ctypes.c_long(32))
    fortran_version = s.value.decode("ascii").strip()
    if fortran_version != version:
        raise CAMBFortranError(
            f"Version {fortran_version} of fortran library does not match python version ({version})."
            + '\nUpdate install or use "setup.py make" to rebuild library.'
            + "\n(also check camb.__file__ is actually at the path you think you are loading)"
        )


set_cl_template_file()


def _get_fortran_sizes():
    _get_allocatable_size = camblib.__handles_MOD_getallocatablesize
    allocatable = c_int()
    allocatable_array = c_int()
    allocatable_object_array = c_int()
    _get_allocatable_size(byref(allocatable), byref(allocatable_array), byref(allocatable_object_array))
    return allocatable.value, allocatable_array.value, allocatable_object_array.value


_f_allocatable_size, _f_allocatable_array_size, _f_allocatable_object_array_size = _get_fortran_sizes()
assert (
    _f_allocatable_size % ctypes.sizeof(ctypes.c_void_p) == 0
    and _f_allocatable_array_size % ctypes.sizeof(ctypes.c_void_p) == 0
    and _f_allocatable_object_array_size % ctypes.sizeof(ctypes.c_void_p) == 0
)

# make dummy type of right size to hold fortran allocatable; must be ctypes pointer type to keep auto-alignment correct
f_pointer = ctypes.c_void_p * (_f_allocatable_size // ctypes.sizeof(ctypes.c_void_p))

# These are used for general types, so avoid type checking (and making problematic temporary cast objects)
_get_allocatable = lib_import("handles", "F2003Class", "GetAllocatable")
_set_allocatable = lib_import("handles", "F2003Class", "SetAllocatable")
_new_instance = lib_import("handles", "F2003Class", "new")
_free_instance = lib_import("handles", "F2003Class", "free")
_get_id = lib_import("handles", "F2003Class", "get_id")


class FortranAllocatable(Structure):
    pass


# member corresponding to class(...), allocatable :: member in fortran
class _AllocatableObject(FortranAllocatable):
    _fields_ = (("allocatable", f_pointer),)

    def get_allocatable(self):
        # local ctypes scratch variables: the Fortran call releases the GIL, so shared ones are not thread safe
        pointer = ctypes.c_void_p()
        typed_id = f_pointer()
        _get_allocatable(byref(self), byref(typed_id), byref(pointer))
        if pointer:
            obj = ctypes.cast(pointer, POINTER(F2003Class._class_pointers[tuple(typed_id)])).contents
            # obj is a view of memory owned by the parent object: keep the parent alive while the view is in use
            obj._parent_ref = self
            return obj
        else:
            return None

    def set_allocatable(self, instance, name):
        if instance and not isinstance(instance, self._baseclass):
            raise TypeError(f"{name} expects an object that is an instance of {self._baseclass.__name__}")
        if instance:
            instance = _owned_instance(instance)  # must stay referenced until the call returns
            _set_allocatable(byref(self), byref(instance.fortran_self))
        else:
            _set_allocatable(byref(self), None)


def _owned_instance(instance):
    # Fortran frees the old value of an allocatable before copying in the new one. If instance is a view of memory
    # owned by another object (e.g. pars.InitPower, or an element of pars.SourceWindows), it may be (part of) the
    # value being replaced, so assign from an independent copy instead.
    if getattr(instance, "_key", None) is None:
        return instance.copy()
    return instance


_class_cache: dict[type, type] = {}


# noinspection PyPep8Naming
def AllocatableObject(cls=None):
    if cls is None:
        cls = F2003Class
    if not issubclass(cls, F2003Class):
        raise TypeError("AllocatableObject type must be descended from F2003Class")
    res = _class_cache.get(cls)
    if res:
        return res
    else:
        res = type("Allocatable" + cls.__name__, (_AllocatableObject,), {"_baseclass": cls})
        _class_cache[cls] = res
        return res


class _AllocatableArray(FortranAllocatable):  # member corresponding to allocatable :: d(:) member in fortran
    _fields_ = (("allocatable", ctypes.c_void_p * (_f_allocatable_array_size // ctypes.sizeof(ctypes.c_void_p))),)

    def get_allocatable(self):
        pointer = ctypes.c_void_p()
        size = self._get_allocatable_1D_array(byref(self), byref(pointer))
        if size:
            arr = ctypes.cast(pointer, POINTER(self._ctype * size)).contents
            arr._parent_ref = self  # keep the owning object alive while the view is in use
            return arr
        else:
            return np.empty(0, dtype=self._dtype)

    def set_allocatable(self, array, name):
        self._set_allocatable_1D_array(
            byref(self), np.array(array, dtype=self._dtype), byref(c_int(0 if array is None else len(array)))
        )


class _ArrayOfAllocatable(FortranAllocatable):
    def __getitem__(self, item):
        value = self.allocatables[item]
        if isinstance(value, list):
            return [x.get_allocatable() for x in value]
        else:
            return value.get_allocatable()

    def __setitem__(self, key, value):
        alloc = self.allocatables[key]
        alloc.set_allocatable(value, self.__class__.__name__)

    def __len__(self):
        return len(self.allocatables)

    def __str__(self):
        s = ""
        for i in range(len(self.allocatables)):
            item = self[i]
            content = item._as_string() if isinstance(item, CAMB_Structure) else str(item)
            s += (f"{i}: <{item.__class__.__name__}>\n  " + content.replace("\n", "\n  ")).strip(" ")
        return s

    def __repr__(self):
        return repr(list(self))


def _make_array_class(baseclass, size):
    res = _class_cache.get((baseclass, size), None)
    if res:
        return res

    class Temp(_ArrayOfAllocatable):
        _fields_ = (("allocatables", AllocatableObject(baseclass) * size),)

    Temp.__name__ = f"{baseclass.__name__}Array_{size}"
    _class_cache[(baseclass, size)] = Temp
    return Temp


class _AllocatableObjectArray(FortranAllocatable):
    # member corresponding to allocatable :: d(:) array of allocatable classes
    _fields_ = (
        ("allocatable", ctypes.c_void_p * (_f_allocatable_object_array_size // ctypes.sizeof(ctypes.c_void_p))),
    )

    def get_allocatable(self):
        pointer = ctypes.c_void_p()
        size = self._get_allocatable_object_1D_array(byref(self), byref(pointer))
        if size:
            arr = ctypes.cast(pointer, POINTER(_make_array_class(self._baseclass, size))).contents
            arr._parent_ref = self  # keep the owning object alive while the view is in use
            return arr
        else:
            return []

    def set_allocatable(self, array, name):
        if array is None:
            array = []
        pointers = (f_pointer * len(array))()
        instances = []  # keep any copies alive until the Fortran assignment is done
        for i, instance in enumerate(array):
            if not isinstance(instance, self._baseclass):
                raise TypeError(f"{name} expects an object that is an instance of {self._baseclass.__name__}")
            instances.append(_owned_instance(instance))
            pointers[i] = instances[-1].fortran_self

        self._set_allocatable_object_1D_array(byref(self), byref(pointers), byref(c_int(len(array))))


_AllocatableObjectArray._get_allocatable_object_1D_array = camblib.__handles_MOD_get_allocatable_object_1d_array
_AllocatableObjectArray._get_allocatable_object_1D_array.restype = c_int
_AllocatableObjectArray._set_allocatable_object_1D_array = camblib.__handles_MOD_set_allocatable_object_1d_array


# noinspection PyPep8Naming
def AllocatableObjectArray(cls=None):
    if cls is None:
        cls = F2003Class
    if not issubclass(cls, F2003Class):
        raise TypeError("AllocatableObject type must be descended from F2003Class")
    return type("AllocatableArray" + cls.__name__, (_AllocatableObjectArray,), {"_baseclass": cls})


class AllocatableArrayInt(_AllocatableArray):
    _dtype = np.int32
    _ctype = c_int


AllocatableArrayInt._get_allocatable_1D_array = camblib.__handles_MOD_get_allocatable_1d_array_int
AllocatableArrayInt._get_allocatable_1D_array.restype = c_int
AllocatableArrayInt._set_allocatable_1D_array = camblib.__handles_MOD_set_allocatable_1d_array_int
AllocatableArrayInt._set_allocatable_1D_array.argtypes = [POINTER(AllocatableArrayInt), numpy_1d_int, POINTER(c_int)]


class AllocatableArrayDouble(_AllocatableArray):
    _dtype = np.float64
    _ctype = c_double


AllocatableArrayDouble._get_allocatable_1D_array = camblib.__handles_MOD_get_allocatable_1d_array
AllocatableArrayDouble._get_allocatable_1D_array.restype = c_int
AllocatableArrayDouble._set_allocatable_1D_array = camblib.__handles_MOD_set_allocatable_1d_array
AllocatableArrayDouble._set_allocatable_1D_array.argtypes = [POINTER(AllocatableArrayDouble), numpy_1d, POINTER(c_int)]


def fortran_array(c_pointer, shape, dtype: type = np.float64, order="F", own_data=True):
    if not hasattr(shape, "__len__"):
        shape = np.atleast_1d(shape)
    arr_size = np.prod(shape[:]) * np.dtype(dtype).itemsize
    buf_from_mem = ctypes.pythonapi.PyMemoryView_FromMemory
    buf_from_mem.restype = ctypes.py_object
    buf_from_mem.argtypes = (ctypes.c_void_p, ctypes.c_ssize_t, ctypes.c_int)
    buffer = buf_from_mem(c_pointer, arr_size, 0x100)
    arr: np.ndarray = np.ndarray(tuple(shape[:]), dtype, buffer, order=order)
    if own_data and not arr.flags.owndata:
        return arr.copy()
    else:
        return arr


class CAMBError(Exception):
    """Error in a calculation, or parameters that a model does not support."""


class CAMBValueError(ValueError):
    """Invalid value of an argument or parameter."""


class CAMBUnknownArgumentError(ValueError):
    pass


class CAMBParamRangeError(CAMBError):
    pass


class CAMBFortranError(Exception):
    pass


def check_strictly_increasing(name: str, values, min_points: int = 2, positive: bool = False) -> None:
    # shared validation for tabulated x-arrays (k, z, a, ...) passed to Fortran splines, which otherwise
    # either error unhelpfully or silently interpolate garbage for non-monotonic or too-short input
    if len(values) < min_points:
        raise CAMBValueError(f"{name} must have at least {min_points} points")
    if positive and values[0] <= 0:  # increasing, so the first value is the smallest
        raise CAMBValueError(f"{name} values must be positive and strictly increasing")
    if not np.all(np.diff(values) > 0):  # also rejects NaN
        raise CAMBValueError(f"{name} must be strictly increasing")


def method_import(module_name, class_name, func_name, restype=None, extra_args=(), nopass=False):
    func = lib_import(module_name, class_name, func_name, restype)
    if extra_args is not None and len(extra_args):
        func.argtypes = ([] if nopass else [POINTER(f_pointer)]) + list(extra_args)
    return func


# Handle custom field types inspired by:
# https://stackoverflow.com/questions/45527945/extend-ctypes-to-specify-field-overloading
class FortranManagedField:
    __slots__ = ["name", "real_name", "type_"]

    def __init__(self, name, type_):
        self.name = name
        self.type_ = type_
        self.real_name = "_" + name

    def __get__(self, instance, owner):
        value = getattr(instance, self.real_name)
        if issubclass(self.type_, FortranAllocatable):
            return value.get_allocatable()
        return value

    def __set__(self, instance, value):
        field_value = getattr(instance, self.real_name)
        if issubclass(self.type_, FortranAllocatable):
            field_value.set_allocatable(value, self.name)
            return
        if issubclass(self.type_, F2003Class):
            field_value.replace(value)
            return
        setattr(instance, self.real_name, value)


class NamedIntField:
    __slots__ = ["name_values", "real_name", "values"]

    def __init__(self, name, **kwargs):
        self.real_name = "_" + name
        names = kwargs["names"]
        self.values = {}
        if isinstance(names, (list, tuple)):
            self.name_values = {}
            start = kwargs.get("start", 0)
            for i, _name in enumerate(names):
                self.name_values[_name] = i + start
                self.values[i + start] = _name
        else:
            assert isinstance(names, dict)
            self.name_values = names
            for _name, value in names.items():
                self.values[value] = _name

    def __get__(self, instance, owner):
        value = getattr(instance, self.real_name)
        return self.values[value]

    def __set__(self, instance, value):
        if isinstance(value, str):
            if value not in self.name_values:
                raise ValueError(f"Value {value!r} not in allowed: {list(self.name_values)}")
            value = self.name_values[value]
        elif value not in self.values:
            raise ValueError(f"Value {value} not in allowed: {self.name_values}")
        setattr(instance, self.real_name, value)


class BoolField:  # fortran-compatible boolean (actually c_int internally)
    __slots__ = ["real_name"]

    def __init__(self, name):
        self.real_name = "_" + name

    def __get__(self, instance, owner):
        return getattr(instance, self.real_name) != 0

    def __set__(self, instance, value):
        if isinstance(value, str):
            # bool("F") is True, so do not silently convert strings
            raise TypeError(f"{self.real_name[1:]} must be a boolean, not a string ({value!r})")
        if not isinstance(value, (bool, int, np.integer, np.bool_)) or int(value) not in (0, 1):
            raise TypeError(f"{self.real_name[1:]} must be a boolean (True/False or 0/1), not {value!r}")
        setattr(instance, self.real_name, int(value))


class SizedArrayField:  # statically sized array with another field determining size
    __slots__ = ["real_name", "size_name"]

    def __init__(self, name, size_name):
        self.real_name = "_" + name
        self.size_name = size_name

    def __get__(self, instance, owner):
        size = getattr(instance, self.size_name)
        value = getattr(instance, self.real_name)
        if size == len(value):
            return value
        return POINTER(value._type_ * size)(value).contents

    def __set__(self, instance, value):
        field = getattr(instance, self.real_name)
        if len(value) > len(field):
            raise CAMBParamRangeError(f"{self.real_name[1:]} can be of max length {len(field)}")
        field[: len(value)] = value
        setattr(instance, self.size_name, len(value))


class CAMBStructureMeta(type(Structure)):
    # noinspection PyMethodParameters
    def __new__(metacls, name, bases, namespace):
        _fields = namespace.get("_fields_", "")
        ctypes_fields = []
        try:
            F2003 = F2003Class
        except NameError:

            class F2003:
                pass

        tps = {
            c_bool: "boolean",
            c_double: "float64",
            c_int: "integer",
            c_float: "float32",
            AllocatableArrayDouble: "float64 array",
            AllocatableArrayInt: "integer array",
            ctypes.c_void_p: "pointer",
        }
        field_doc = ""
        for field in _fields:
            field_name = field[0]
            field_type = field[1]
            if field_type == c_bool:
                new_field = BoolField(field_name)
                ctypes_fields.append(("_" + field_name, c_int))
            elif issubclass(field_type, FortranAllocatable) or issubclass(field_type, F2003):
                new_field = FortranManagedField(field_name, field_type)
                ctypes_fields.append(("_" + field_name, field_type))
            elif len(field) > 2 and isinstance(field[2], dict):
                dic = field[2]
                if "names" in dic:
                    if field_type != c_int:
                        raise CAMBFortranError("Named fields only allowed for c_int")
                    new_field = NamedIntField(field_name, **dic)
                    ctypes_fields.append(("_" + field_name, c_int))
                elif "size" in dic:
                    if not issubclass(field_type, ctypes.Array):
                        raise CAMBFortranError("sized fields only allowed for ctypes Arrays")
                    if dic["size"] not in [x[0] for x in _fields]:
                        raise CAMBFortranError(
                            "size must be the name of a field in same structure ({} for {})".format(
                                dic["size"], field_name
                            )
                        )
                    new_field = SizedArrayField(field_name, dic["size"])
                    ctypes_fields.append(("_" + field_name, field_type))
                else:
                    raise CAMBFortranError(f"Unknown dictionary content for {field_name}, {dic}")
            else:
                new_field = None
            if new_field:
                namespace[field_name] = new_field
            else:
                ctypes_fields.append((field_name, field_type))
            if field[0][0] != "_":  # add :ivar: documentation for each field
                field_doc += f"\n:ivar {field[0]}:"
                if isinstance(field[-1], dict) and field[-1].get("names", None):
                    field_doc += " (integer/string, one of: {}) ".format(", ".join(field[-1]["names"]))
                else:
                    tp = tps.get(field[1], None)
                    if tp:
                        field_doc += f" (*{tp}*)"
                    elif issubclass(field[1], ctypes.Array):
                        field_doc += f" (*{tps[field[1]._type_]} array*)"
                    elif issubclass(field[1], CAMB_Structure):
                        field_doc += f" :class:`{field[1].__module__}.{field[1].__name__}`"
                    elif issubclass(field[1], _AllocatableObject):
                        field_doc += f" :class:`{field[1]._baseclass.__module__}.{field[1]._baseclass.__name__}`"
                    elif issubclass(field[1], _AllocatableObjectArray):
                        field_doc += (
                            f" array of :class:`{field[1]._baseclass.__module__}.{field[1]._baseclass.__name__}`"
                        )

                if len(field) > 2 and not isinstance(field[-1], dict):
                    field_doc += " " + field[-1]

        namespace["_fields_"] = ctypes_fields

        if field_doc:
            namespace["__doc__"] = inspect.cleandoc(namespace.get("__doc__", "")) + "\n" + field_doc

        # noinspection PyTypeChecker
        cls: CAMB_Structure = super().__new__(metacls, name, bases, namespace)

        if name == "F2003Class" or issubclass(bases[0], F2003):
            cls._class_imports = {}
            if "_fortran_class_name_" not in cls.__dict__:
                cls._fortran_class_name_ = name

        prefix = getattr(cls, "_method_prefix_", "f_")
        methods = cls.__dict__.get("_methods_", "")

        def make_method(_func, _name, _nopass, doc):
            if _nopass:

                def method_func(self, *args):
                    return _func(*args)
            else:

                def method_func(self, *args):
                    return _func(self.fortran_self, *args)

            if doc:
                method_func.__doc__ = doc
            method_func.__name__ = _name
            return method_func

        for method in methods:
            method_name = method[0]
            extra_args = method[1]
            restype = method[2] if len(method) > 2 else None
            opts = method[3] if len(method) > 3 else {}
            nopass = opts.get("nopass", False)
            try:
                func = method_import(
                    cls._fortran_class_module_,
                    cls._fortran_class_name_,
                    method_name,
                    extra_args=extra_args,
                    nopass=nopass,
                    restype=restype,
                )
            except AttributeError:
                raise AttributeError(
                    f"No function {cls._fortran_class_name_}_{method_name} found in module {cls._fortran_class_module_}"
                )
            new_method = make_method(func, prefix + method_name, nopass, opts.get("doc", ""))
            setattr(cls, prefix + method_name, new_method)

        return cls


# noinspection PyPep8Naming
class CAMB_Structure(Structure, metaclass=CAMBStructureMeta):
    # _fields_ store ctypes fields, but here overridden
    _fields_: Sequence[tuple[str, type] | tuple[str, type, str | dict] | tuple[str, type, dict, str]]

    # noinspection PyUnresolvedReferences
    @classmethod
    def get_all_fields(cls):
        if cls != CAMB_Structure:
            fields = cls.__bases__[0].get_all_fields()
        else:
            fields = []
        fields += [
            (name[1:], value) if name.startswith("_") else (name, value)
            for name, value in cls.__dict__.get("_fields_", [])
            if not name.startswith("__")
        ]
        return fields

    @classmethod
    def get_valid_field_names(cls):
        return {field[0] for field in cls.get_all_fields()}

    def _as_string(self):
        s = ""
        for field_name, field_type in self.get_all_fields():
            obj = getattr(self, field_name)
            if isinstance(obj, (CAMB_Structure, FortranAllocatable)):
                content = obj._as_string() if isinstance(obj, CAMB_Structure) else str(obj)
                s += (field_name + f": <{obj.__class__.__name__}>\n  " + content.replace("\n", "\n  ")).strip(" ")
            else:
                if isinstance(obj, ctypes.Array):
                    if len(obj) > 20:
                        s += field_name + " = " + str(obj[:7])[:-1] + ", ...]\n"
                    else:
                        s += field_name + " = " + str(obj[: len(obj)]) + "\n"
                else:
                    s += field_name + " = " + str(obj) + "\n"
        return s

    @classmethod
    def dict(cls, state):
        """
        Make an instance of the class from a dictionary of field values (used to restore from repr)

        :param state: dictionary of values
        :return: new instance
        """
        c = cls.__new__(cls)
        c.__setstate__(state)
        return c

    def __repr__(self):
        return f"{self.__class__.__module__}.{self.__class__.__name__}.dict(" + repr(self.__getstate__()) + ")"

    def _repr_pretty_(self, p, cycle):
        if cycle:
            p.text(self.__class__.__name__ + "(...)")
        else:
            p.text(str(self))

    def __str__(self):
        return f"class: <{self.__class__.__name__}>\n " + self._as_string().replace("\n", "\n ")

    def __reduce__(self):
        return self.__class__, (), self.__getstate__()

    def __getstate__(self) -> dict:
        state = {}
        exclude = getattr(self, "_pickle_exclude", ())
        for field_name, _ in self.get_all_fields():
            if field_name in exclude:
                continue
            obj = getattr(self, field_name)
            if isinstance(obj, (ctypes.Array, np.ndarray, _ArrayOfAllocatable)):
                state[field_name] = list(obj[: len(obj)])
            elif isinstance(obj, ctypes.c_void_p):
                if obj.value is not None:
                    raise CAMBFortranError("Cannot save class with general pointer")
            else:
                state[field_name] = obj
        return state

    def __setstate__(self, state):
        for key, value in state.items():
            setattr(self, key, value)


class _FortranSelf:
    def __get__(self, instance, owner):
        if not instance and owner.__class__ is CAMBStructureMeta:
            # prevent error during introspection of classes
            return None
        pointer = f_pointer()
        owner._fortran_selfpointer_function(byref(ctypes.pointer(instance)), byref(pointer))
        instance.fortran_self = pointer
        return pointer


class F2003Class(CAMB_Structure):
    # Wraps a Fortran type/class that is allocated in Fortran, potentially containing allocatable _fields_
    # elements that are instances of classes, allocatable arrays that are wrapped in Python, and a list
    # of class _methods_ from Fortran.
    #
    # Note that assigning to allocatable fields makes a deep copy of the object so the object always owns all memory
    # belonging to its fields. Accessing an allocatable field makes a new class pointer object on the fly, which
    # is a view of the owner's memory: it keeps the owner alive, but becomes undefined if the allocatable field is
    # reassigned.

    # Classes are referenced by their Fortran null pointer object. _class_pointers is a dictionary relating these
    # f_pointer objects to Python classes. Elements are added for each class by the @fortran_class decorator.
    _class_pointers: ClassVar[dict[type, int]] = {}

    # dictionary mapping class names to classes
    _class_names: ClassVar[dict[str, type]] = {}

    __slots__ = ()

    # _methods_ for calling fortran functions name, arguments and optional return value
    _methods_: Sequence[tuple[str, list | None, type] | tuple[str, list] | tuple[str, list, type, dict]]

    # pointer to fortran class; generated once per instance using _fortran_selfpointer_function then replaced with
    # the actual value
    fortran_self = _FortranSelf()

    def __new__(cls, *args, **kwargs):
        return cls._new_copy()

    def __init__(self, **kwargs):
        if kwargs and (unknowns := set(kwargs).difference(self.get_valid_field_names())):
            raise ValueError(f"Unknown argument(s): {unknowns}")
        super().__init__(**kwargs)

    @classmethod
    def _new_copy(cls, source=None):
        if source is None:
            _key = POINTER(cls)()
        else:
            _key = POINTER(cls)(source)
        pointer_func = getattr(cls, "_fortran_selfpointer_function", None)
        if pointer_func is None:
            if getattr(cls, "_optional_compile", False):
                raise CAMBFortranError(
                    f"Class {cls.__name__} has not been built into the Fortran binary,"
                    " edit Makefile_main and rebuild to use."
                )
            raise CAMBFortranError(
                f"Cannot instantiate {cls.__name__}, is base class or needs @fortran_class decorator"
            )
        _new_instance(byref(_key), byref(pointer_func))
        instance = _key.contents
        instance._key = _key
        return instance

    def copy(self):
        """
        Make an independent copy of this object.

        :return: a deep copy of self
        """
        return self._new_copy(source=self)

    __copy__ = copy

    def __deepcopy__(self, memo):
        return self.copy()

    @classmethod
    def import_method(cls, tag, extra_args=(), restype=None, nopass=False, allow_inherit=True):
        func = cls._class_imports.get(tag, None)
        if func is None:
            try:
                func = method_import(
                    cls._fortran_class_module_,
                    cls._fortran_class_name_,
                    tag,
                    extra_args=extra_args,
                    nopass=nopass,
                    restype=restype,
                )
            except AttributeError:
                try:
                    if not allow_inherit or cls.__bases__[0] == F2003Class:
                        raise
                    # noinspection PyUnresolvedReferences
                    func = cls.__bases__[0].import_method(tag, extra_args, restype, nopass=nopass)
                except AttributeError:
                    raise AttributeError(f"No function {cls._fortran_class_name_}_{tag} found ")
            cls._class_imports[tag] = func
        return func

    def call_method(self, tag, extra_args=(), args=(), restype=None, nopass=False, allow_inherit=True):
        func = self.import_method(
            tag, extra_args=extra_args, restype=restype, nopass=nopass, allow_inherit=allow_inherit
        )
        if nopass:
            return func(*args)
        else:
            return func(byref(self.fortran_self), *args)

    def __del__(self):
        key = getattr(self, "_key", None)
        if key:
            _free_instance(byref(key), byref(self.__class__._fortran_selfpointer_function))

    def replace(self, instance):
        """
        Replace the content of this class with another instance, doing a deep copy (in Fortran)

        :param instance: instance of the same class to replace this instance with
        """
        if type(instance) is not type(self):
            raise TypeError(f"Cannot assign non-identical types ({type(instance)} to {type(self)}, non-allocatable)")
        self.call_method(
            "Replace", extra_args=[POINTER(f_pointer)], allow_inherit=False, args=[byref(instance.fortran_self)]
        )

    @staticmethod
    def make_class_named(name, base_class=None):
        if not isinstance(name, type):
            cls = F2003Class._class_names.get(name, None)
            if not cls:
                raise CAMBValueError(f"Class not found: {name}")
        else:
            cls = name
        if base_class is None or issubclass(cls, base_class):
            return cls()
        else:
            raise CAMBValueError(f"class {cls.__name__} is not a type of {base_class.__name__}")


# Decorator to get function to get class pointers to each class type, and build index of classes
# that allocatables could have
def fortran_class(cls, optional=False):
    class_module = getattr(cls, "_fortran_class_module_", None)
    if not class_module:
        msg = f"F2003Class {cls.__name__} must define _fortran_class_module_"
        print(msg)
        raise CAMBFortranError(msg)
    try:
        cls._fortran_selfpointer_function = lib_import(class_module, cls._fortran_class_name_, "selfpointer")
    except AttributeError as e:
        if optional:
            cls._optional_compile = True
            return cls
        else:
            print(e)
            raise CAMBFortranError(
                f"Class {cls.__name__} cannot find fortran {cls._fortran_class_name_}_SelfPointer method in module {class_module}."
            )

    typed_id = f_pointer()
    _get_id(byref(cls._fortran_selfpointer_function), byref(typed_id))
    F2003Class._class_pointers[tuple(typed_id)] = cls
    F2003Class._class_names[cls.__name__] = cls
    return cls


def optional_fortran_class(cls):
    return fortran_class(cls, optional=True)
