wbsae: unit-level small area estimation of poverty
==================================================

``wbsae`` is the Python port of the World Bank Stata package ``sae`` (version 2.2.4) for
unit-level small area estimation of poverty and inequality. It implements

* the ELL (PovMap) method of Elbers, Lanjouw and Lanjouw (2003): :func:`~wbsae.sim_lmm`,
  :func:`~wbsae.sim_ell`;
* CensusEB under a Henderson III or ELL fit with heteroskedastic errors and survey weights, with
  parametric bootstrap MSE (Corral, Molina and Nguyen 2021): :func:`~wbsae.sim_h3`,
  :func:`~wbsae.sim_elleb`;
* EB and CensusEB under one-fold (Molina and Rao 2010) and two-fold (Marhuenda et al. 2017) nested
  error models fitted by REML: :func:`~wbsae.sim_reml`, :func:`~wbsae.sim_reml2`;
* zero-skewness Box-Cox and log-shift transformations, benchmarking, FGT, generalized entropy and
  Gini indicators, model selection, and post-processing of saved simulations.

Function and option names follow the Stata commands (``sae sim h3`` is ``wbsae.sim_h3``,
``sae model reml`` is ``wbsae.model_reml``), census and simulation files use the portable
``.wbsae`` format shared with the R package ``wbsae``, and results are pandas data frames. On the
same data, model estimates equal Stata's to every displayed digit; simulated estimates differ only
by Monte Carlo error.

Installation
------------

.. code-block:: bash

   pip install wbsae              # numpy, scipy and pandas
   pip install "wbsae[parquet]"   # + pyarrow, to read and write .parquet files

From a source checkout: ``pip install .`` in the ``Python`` folder. Python 3.9 or later.

.. toctree::
   :maxdepth: 2
   :caption: Contents

   quickstart
   api
   user_guide
   syntax_comparison

Citation
--------

Corral, P., Molina, I. and Nguyen, M. (2021). Pull your small area estimates up by the bootstraps.
*Journal of Statistical Computation and Simulation*, 91(16), 3304-3357.
`doi:10.1080/00949655.2021.1926460 <https://doi.org/10.1080/00949655.2021.1926460>`_

Indices
-------

* :ref:`genindex`
* :ref:`search`
