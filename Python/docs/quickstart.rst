Quick start
===========

The workflow has three steps: import the census, fit and check the model on the survey, and
simulate the small area estimates.

.. code-block:: python

   import wbsae

   # Synthetic census (5,000 households in 100 areas) and a 20% survey
   pop = wbsae.make_population(n_obs=5000)
   svy = wbsae.make_survey(pop, frac=0.2)

   # 1. sae data import
   cen = wbsae.data_import(pop, ["x1", "x2", "hhsize", "pvar"], area="HID",
                           uniqid="hhid", dataout="census.wbsae")

   # 2. sae model h3
   m = wbsae.model_h3(svy, "Y", ["x1", "x2"], "HID", weights="weights")
   print(m.summary())
   m.coef_table("gls")

   # 3. sae sim h3: CensusEB with bootstrap MSE, at the area level and for 10 domains
   r = wbsae.sim_h3(svy, "Y", ["x1", "x2"], "HID", weights="weights", lny=True,
                    matin=cen, pwcensus="hhsize", uniqid="hhid", plinevar="pvar",
                    indicators=["fgt0", "fgt1"], aggids=[0, 2], mcrep=100, bsrep=100)
   est = r.estimates
   est["cv_fgt0"] = est.mse_avg_fgt0_pvar ** 0.5 / est.avg_fgt0_pvar

The same model in Stata and R:

.. code-block:: stata

   sae data import, datain(census) varlist(x1 x2 hhsize pvar) area(HID) uniqid(hhid) dataout(census)
   sae sim h3 Y x1 x2 [aw=weights], area(HID) lny matin(census) pwcensus(hhsize) uniqid(hhid) ///
       plinevar(pvar) indicators(fgt0 fgt1) aggids(0 2) mcrep(100) bsrep(100)

.. code-block:: r

   cen <- sae_data_import(pop, c("x1", "x2", "hhsize", "pvar"), area = "HID",
                          uniqid = "hhid", dataout = "census.wbsae")
   r <- sae_sim_h3(svy, "Y", c("x1", "x2"), "HID", weights = "weights", lny = TRUE,
                   matin = cen, pwcensus = "hhsize", uniqid = "hhid", plinevar = "pvar",
                   indicators = c("fgt0", "fgt1"), aggids = c(0, 2), mcrep = 100, bsrep = 100)

Output columns
--------------

``Unit`` is the area identifier at each aggregation level, ``nHHLDs`` and ``nIndividuals`` the
number of census households and individuals, ``Mean`` the mean welfare, ``avg_<indicator><line>``
the indicators, and ``mse_<column>`` the bootstrap MSE (CensusEB/EB) or ``se_<indicator><line>``
the standard deviation over simulations (ELL). ``<line>`` is ``_<plinevar>`` or the poverty line with
``.`` replaced by ``_`` (``avg_fgt0_16_5`` for a line of 16.5).

Random numbers
--------------

numpy's generator differs from Stata's and R's, so simulated estimates from the three programs agree
only up to Monte Carlo error. Use enough simulations (``mcrep``, ``bsrep``, ``rep``) for the
precision you need; a fixed ``seed`` reproduces results within Python.
