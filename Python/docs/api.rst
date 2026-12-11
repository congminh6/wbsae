API reference
=============

.. currentmodule:: wbsae

Every function corresponds to a command of the Stata package. ``wbsae.sae(cmd, subcmd, ...)``
dispatches with Stata's command names.

Data
----

.. autosummary::
   :toctree: generated
   :nosignatures:

   data_import
   data_export
   read_census
   make_population
   make_survey

First-stage models
------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   fit_lmm
   model_h3
   model_ell
   model_lmm
   model_reml
   model_reml2
   model_auto
   vif
   stepvif

Simulation and small area estimates
-----------------------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   sim_h3
   sim_elleb
   sim_censuseb
   sim_reml
   sim_reml2
   sim_lmm
   sim_ell
   sim_auto

Post-processing of saved simulations
------------------------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   proc_indicators
   proc_stats

Transformations and indicators
------------------------------

.. autosummary::
   :toctree: generated
   :nosignatures:

   bcskew0
   lnskew0
   fgt
   ge
   gini
   direct_indicators
   stata_pctile

Result classes
--------------

.. autosummary::
   :toctree: generated
   :template: autosummary/class.rst
   :nosignatures:

   LMMResult
   REMLResult
   EBResult
   SimResult

Dispatcher
----------

.. autosummary::
   :toctree: generated
   :nosignatures:

   sae
