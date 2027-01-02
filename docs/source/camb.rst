Basic functions
==================================

.. note::
   Calculations (e.g. of power spectra, time evolution or background) must not overlap in different Python threads,
   as they share Fortran data: results can be wrong without an error, or Python can crash, even with separate results
   objects. Use separate processes, or one lock around the calls. Each calculation uses multiple (OpenMP) threads itself.

.. note::
   By default OpenMP normally uses all available hardware threads, which is inefficient on machines with many cores.
   Set the ``OMP_NUM_THREADS`` environment variable before starting Python to change this. When running chains (e.g.
   with Cobaya), normally use at most 4 cores per chain: calculations are then already fast, and using more is less
   efficient than running more chains. If each process has its own cores, setting ``OMP_WAIT_POLICY=active`` can also
   make repeated calls faster when there is other work between them, as threads then do not sleep between parallel
   regions. Do not use it if cores are shared, as waiting threads keep them busy.

.. automodule:: camb
   :members: get_results, get_background, get_transfer_functions, set_params, set_params_cosmomc, read_ini, write_ini, get_matter_power_interpolator, get_age, get_zre_from_tau, set_feedback_level, run_ini, get_valid_numerical_params


Exceptions
----------

.. autoexception:: camb.baseconfig.CAMBError
   :show-inheritance:

.. autoexception:: camb.baseconfig.CAMBValueError
   :show-inheritance:

Type aliases
------------

.. py:class:: camb.Array1D

   Type alias for 1D array-like inputs: ``Sequence[np.number | float | int] | NDArray[np.number]``.
   Functions accepting Array1D can take lists, tuples, or numpy arrays of numbers.
