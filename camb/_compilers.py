import os
import platform
import re
import shutil
import subprocess
import tempfile

is_windows = platform.system() == "Windows"

compiler_environ = os.environ.copy()

gfortran_min = "6"


def call_command(cmd):
    try:
        return subprocess.check_output(cmd, shell=True, stderr=subprocess.STDOUT, env=compiler_environ).decode().strip()
    except subprocess.CalledProcessError:
        return None


def get_ifort_version():
    return call_command("ifort -v")


def get_gfortran_version(command="gfortran"):
    ver = call_command(command + " -dumpversion")
    if ver and "." not in ver:
        ver = call_command(command + " -dumpfullversion")
    return ver


def supports_assembler_flag(compiler, flag):
    """Whether gfortran can assemble with the given flag (e.g. -Wa,-option), which depends on the binutils version"""
    with tempfile.TemporaryDirectory() as tmpdir:
        source = os.path.join(tmpdir, "empty.s")
        with open(source, "w"):
            pass
        return call_command(f'{compiler} {flag} -c "{source}" -o "{os.path.join(tmpdir, "empty.o")}"') is not None


def check_ifort():
    return get_ifort_version() or False


def find_flang_command():
    """Locate an LLVM flang executable on PATH, preferring an unversioned name
    (flang-new/flang) but falling back to a versioned one (e.g. flang-21)."""
    for name in ("flang-new", "flang"):
        if shutil.which(name):
            return name
    candidates = []
    for directory in os.environ.get("PATH", "").split(os.pathsep):
        if not directory or not os.path.isdir(directory):
            continue
        for entry in os.listdir(directory):
            if re.fullmatch(r"flang(-new)?-\d+", entry) and os.access(os.path.join(directory, entry), os.X_OK):
                candidates.append(entry)
    if candidates:
        candidates.sort(key=lambda name: int(name.rsplit("-", 1)[1]))
        return candidates[-1]
    return None


def check_gfortran(version=gfortran_min, msg=False, retry=False):
    from packaging.version import parse as parse_version

    gfortran_version = get_gfortran_version()
    version = str(version)
    if gfortran_version:
        ok = parse_version(version) <= parse_version(gfortran_version)
    else:
        ok = False
    if not ok and is_windows and not retry:
        newpath = None
        best_version = gfortran_min
        for root in (os.path.expanduser("~"), os.environ["ProgramFiles"]):
            mingw = os.path.join(root, "mingw-w64")
            if not os.path.isdir(mingw):
                mingw = os.path.join(root, "mingw64")

            if os.path.isdir(mingw):
                # look for mingw installation
                dirs = [
                    name for name in os.listdir(mingw) if "x86_64" in name and os.path.isdir(os.path.join(mingw, name))
                ]
                for x in dirs:
                    if "." in x:
                        ver = x.split("-")[1]
                        if parse_version(best_version) <= parse_version(ver):
                            best_version = ver
                            newpath = os.path.join(mingw, x)
                            if os.path.exists(os.path.join(newpath, "mingw64", "bin")):
                                newpath = os.path.join(newpath, "mingw64", "bin")
                            elif os.path.exists(os.path.join(newpath, "bin")):
                                newpath = os.path.join(newpath, "bin")
                bin_path = os.path.join(mingw, "bin")
                if os.path.exists(bin_path):
                    ver = get_gfortran_version('"' + os.path.join(bin_path, "gfortran") + '"')
                    if ver and parse_version(best_version) <= parse_version(ver):
                        best_version = ver
                        newpath = bin_path
        if newpath and os.path.exists(os.path.join(newpath, "gfortran.exe")):
            if not compiler_environ["PATH"].startswith(newpath):
                compiler_environ["PATH"] = newpath + ";" + compiler_environ["PATH"]
            return check_gfortran(version, msg, retry=True)
    if ok and is_windows:
        version_str = str(subprocess.check_output("gfortran -dumpmachine", shell=True, env=compiler_environ))
        ok = "x86_64" in version_str
    if not ok and msg:
        raise RuntimeError(
            f"You need gfortran {version} or higher (or ifort, ifx or flang) to compile (found: {gfortran_version}).\n"
            "See https://camb.readthedocs.io/en/latest/fortran_compilers.html\n"
            "or install from pypi using pip ('pip install camb') to just use pre-built binary wheels."
        )

    return ok, gfortran_version


def makefile_dict(filename):
    # this is very non-general, just enough for pulling source file names from Makefile
    with open(filename) as f:
        lines = f.readlines()
    vals = {}
    lastval = None
    append = False
    for line in lines:
        parts = line.split("\\")
        line = parts[0].strip()
        if "?=" in line:
            key, _ = line.split("?=")
            if env := os.environ.get(key.strip(), None):
                vals[key.strip()] = env
                lastval = None
                append = False
                continue
            else:
                line = line.replace("?=", "=")
        if append and lastval:
            vals[lastval] += " " + line
        elif "=" in line:
            if len(line.split("=")) == 2 and ":" not in line:
                lastval, value = line.split("=")
                lastval = lastval.strip()
                vals[lastval] = value.strip()
        else:
            lastval = None
        append = len(parts) > 1

    def repl(groups):
        if groups.group(1) in vals:
            return vals[groups.group(1)]
        else:
            return groups.group(0)

    for key, value in vals.items():
        if "$" in value:
            vals[key] = re.sub(r"\$\((\w+)\)", repl, value)
    return vals
