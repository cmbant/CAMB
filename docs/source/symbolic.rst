Symbolic manipulation
==================================

:meth:`~camb.results.CAMBdata.get_time_evolution` and custom scalar sources can use most of the variables.
Densities, pressures and the total perturbations ``delta``, ``q`` and ``Pi`` must be multiplied by :math:`\kappa`,
e.g. ``kappa * rho_b``, as CAMB does not use a value for :math:`\kappa`. The perturbations of each component, such as
``Delta_b`` or ``pi_g``, are relative to its density so do not need this. The total ``delta_P``, ``Delta_P_de``,
massive neutrino ``q_nu``, ``pi_nu`` and ``Delta_P_nu``, and multipoles of the hierarchies apart from ``J_3``, ``E_2``
and ``E_3``, are not available.

.. automodule:: camb.symbolic
   :members:
