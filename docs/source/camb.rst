Basic functions
==================================

.. note::
   Calculations (e.g. of power spectra, time evolution or background) must not overlap in different Python threads,
   as they share Fortran data: results can be wrong without an error, or Python can crash, even with separate results
   objects. Use separate processes, or one lock around the calls. Each calculation uses multiple (OpenMP) threads itself.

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
