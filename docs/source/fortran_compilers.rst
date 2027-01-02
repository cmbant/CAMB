.. _fortran-compilers:

Fortran compilers
=================

CAMB internally uses modern (object-oriented) Fortran 2008 for most numerical calculations (see `docs <https://camb.info/doc/>`_),
and needs a fortran compiler to build the numerical library. The recommended compilers are

- gfortran (version 10 or later is recommended)
- Intel Fortran (ifx, or ifort version 18.0.1 or higher)

The gfortran compiler is part of the standard "gcc" compiler package, and may be pre-installed on recent unix systems.
Check the version using "gfortran --version".

If you do not have a suitable Fortran compiler, you can get one as follows:

:Mac:
    With `Homebrew <https://brew.sh>`_, use "brew install gcc" (which includes gfortran), or download a
    `binary installation <https://gcc.gnu.org/wiki/GFortranBinaries>`_. You also need the Xcode command line tools
    ("xcode-select --install").
:Windows:
    Download the latest MinGW-w64 build from niXman on `GitHub <https://github.com/niXman/mingw-builds-binaries/releases>`_,
    choosing an x86_64 "ucrt" version (e.g. x86_64-15.2.0-release-posix-seh-ucrt-rt_v13-rev1, as tested with CAMB).
    Extract the .7z file so that gfortran is in "C:\\Program Files\\mingw64\\bin", where it is found automatically when
    building CAMB (or put it elsewhere and add its bin directory to your PATH).

    Avoid "msvcrt" versions: they use an old Windows runtime with slow maths functions, and can make CAMB take about 1.5 times
    longer. Other `current MinGW-w64 toolchains <https://www.mingw-w64.org/downloads/>`_ that include Fortran can also be used,
    but the installer on SourceForge only has old versions (up to gcc 8.1).
:Linux:
    To install from the standard repository use:

     - "sudo apt-get update; sudo apt-get install gfortran"

Alternatively you can compile and run in a container: the repository's `.devcontainer`
configuration (see `Dev Containers <https://code.visualstudio.com/docs/devcontainers/containers>`_ for VS Code, or open
directly as a `GitHub Codespace <https://docs.github.com/en/codespaces>`_) builds a ready-to-use Linux environment with
gfortran and other useful tools already installed.

Intel Fortran
-------------

If the older ``ifort`` is found on ``PATH`` it is used by default. The current ``ifx`` compiler is used if there is no
ifort or gfortran, or to select it use::

    COMPILER=ifx python setup.py make

Use ``COMPILER=gfortran`` to use gfortran when ifort is also available.

LLVM Flang (experimental)
--------------------------

CAMB can also be built with `LLVM Flang <https://flang.llvm.org/docs/>`_, the Fortran front end that is part of
the main LLVM project. Flang 21 or later is required (`download/install instructions
<https://releases.llvm.org/download.html>`_; on Debian/Ubuntu the easiest route is the `apt.llvm.org
<https://apt.llvm.org/>`_ bootstrap script, e.g. ``bash -c "$(wget -O - https://apt.llvm.org/llvm.sh)" -- 22``, plus
the ``flang-22`` package).

To build with flang, either set it explicitly::

    COMPILER=flang python setup.py make

or leave ``COMPILER`` unset: it is used automatically as a fallback if no other compiler is found on ``PATH``.
The compiler actually used to build the installed ``camblib.so`` is auto-detected at import time (no separate
configuration needed) and reported as ``camb.baseconfig.compiler``; the same compiler is then also used for any
runtime-compiled code (e.g. :mod:`camb.symbolic`), so other compilers do not need to be installed at all if you only
use flang.

This is newer and less battle-tested than gfortran/ifort: the standard test suite passes, but it has not been used
for production science runs. Report any issues on `GitHub <https://github.com/cmbant/CAMB/issues>`_.

Updating modified Fortran code
------------------------------

In the main CAMB source root directory, to re-build the Fortran binary including any
pulled or local changes use::

    python setup.py make

This needs ``setuptools`` to be installed in the Python environment. Environments made by ``uv venv``, or by ``venv``
with Python 3.12 or later, do not include it, so first use ``uv pip install setuptools`` or ``pip install setuptools``.

This will also work on Windows as long as you have MinGW-w64 installed under Program Files as described above.

By default the library is optimized for the machine it is built on. If it will be used on machines with different CPUs,
set the environment variable ``CAMB_CLUSTER_SAFE=1`` when building to use only standard x86-64 instructions, or ``CAMB_AVX2=1`` for
any x86-64 CPU with AVX2 and FMA (gfortran only, as used for the PyPI wheels). On Windows, native and AVX2 builds need a gfortran
with binutils 2.38 or later; with older versions only standard instructions are used by default.

NOTE: gfortran occasionally produces `memory leaks <https://gcc.gnu.org/bugzilla/show_bug.cgi?id=120637>`_: if you see
leaks running your code, try adding final methods to explicitly free any allocatable arrays or subcomponents.


Note that you will need to close all python instances using camb before you can re-load with an updated library.
This includes in Jupyter notebooks; just re-start the kernel or use::

    import IPython
    IPython.Application.instance().kernel.do_shutdown(True)

If you want to automatically rebuild the library from Jupyter you can do something like this::

    import subprocess
    import sys
    import os
    src_dir = '/path/to/git/CAMB'
    try:
        subprocess.check_output(r'python "%s" make'%os.path.join(src_dir, 'setup.py'),
                                stderr=subprocess.STDOUT)
        sys.path.insert(0,src_dir)
        import camb
        print('Using CAMB %s installed at %s'%(camb.__version__,
                                        os.path.dirname(camb.__file__)))

    except subprocess.CalledProcessError as E:
        print(E.output.decode())
