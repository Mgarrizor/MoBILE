.. _gui:

Using the GUI
=============

MoBILE comes with a graphical user interface (GUI) that runs in your web browser, on your own computer. It sets up
a run, runs the real model (it fills in a copy of ``utils/run_MOBILE.sh`` for each run, so every run can also be
repeated from the command line), shows the results on a map, runs sensitivity analyses of the parameters, and
calibrates the model against observations, on your computer or on a cluster.

This page is generated from the user parts of the GUI guide, ``python/GUI.md`` in the repository
(`on GitHub <https://github.com/Mgarrizor/MoBILE/blob/gui/python/GUI.md>`_), whose last part describes the code for developers.

Before you start
----------------

The GUI compiles and runs MoBILE on your computer, so first make sure that

- the :ref:`requirements <software>` are installed: a FORTRAN compiler, ``make`` and netCDF-Fortran
  (``nf-config`` and ``nc-config`` must work in a terminal);
- the ``MOBILE`` :ref:`environmental variable <env_var>` points to your copy of the MoBILE repository.

Installing the package
----------------------

The GUI is part of ``mobile``, a Python package (Python 3.11 or newer). We recommend installing it in
its own virtual environment:

.. code-block:: console

   python3 -m venv ~/mobile-env
   source ~/mobile-env/bin/activate
   pip install $MOBILE/python

``pip`` also installs the Python packages it needs. Check the installation with

.. code-block:: console

   mobile help

and open the GUI with the example bundled with MoBILE, from a folder outside the MoBILE repository:

.. code-block:: console

   mkdir -p ~/mobile-work && cd ~/mobile-work
   mobile gui

Your browser opens the GUI. Press **Apply setup**, then **Run** in tab 3. Run: after a few minutes, a map of
the results over Senegal appears in tab 4. Results. Close the GUI with its **Close GUI** button.

.. note::

   Activate the environment (``source ~/mobile-env/bin/activate``) in every new terminal before
   using ``mobile``.

Getting started
---------------

Start and stop
~~~~~~~~~~~~~~

**Always start the GUI from a folder outside the MoBILE repository**, never from inside it:

::

   export MOBILE=/path/to/MoBILE
   mkdir -p ~/mobile-work && cd ~/mobile-work
   mobile gui

Why: each run compiles the model and writes its results into the results folder, and that folder cannot be inside the
MoBILE repository (the model's scripts refuse it, and it would fill the repository with output). The folder you start
from only sets the default, ``runs/`` in that folder. Started inside the repository, the GUI stops with "runs_dir cannot
be inside the MoBILE repository". You can pick any other results folder in the Setup tab.

- The page opens at http://127.0.0.1:8000. If that port is busy, the next free one is used (up to 20 tried) and printed.
- ``mobile gui --port 8100`` chooses the first port to try, ``--no-browser`` does not open a window.
- ``mobile gui my_config.yaml`` starts from a configuration file (``mobile example my_config.yaml`` writes a copy of the
  bundled example to edit; see *Configuration files*). Without one, the GUI starts with the settings of your last
  session, or the bundled example the first time.
- Close it with the **Close GUI** button, at the top right, or Ctrl+C in the terminal. Closing the browser tab does not
  stop it. With a run, an analysis or a calibration in progress, Close GUI asks first (**Keep running** or **Cancel run
  and close**): closing cancels it, and an analysis or a calibration can be resumed later.

The first time the GUI opens with a connection, it downloads the map background (land, lakes, rivers, borders) from
`Natural Earth <https://www.naturalearthdata.com/>`__ to ``~/.cache/mobile``, and the relief from ETOPO 2022 when its
Terrain switch is first turned on. Without a connection, the map is plain.

Ideas the GUI is built on
~~~~~~~~~~~~~~~~~~~~~~~~~

- **Setup, parameters, outputs.** A run needs three things: a *setup* (tab 1: the model, the driving files, the period,
  the region, the age structure, the results folder), the *parameters* of the model's ``&CONST`` namelist (tab 2, on
  sliders) and the *outputs* it writes (tab 2). Runs, sensitivity analyses and calibrations all use the same three.
- **Applied, or not.** What you change in tabs 1 and 2 is used only once you press **Apply setup** or **Apply parameters
  & outputs**. A dot on each tab says whether what is shown is applied (green), changed but not applied (amber) or
  invalid (red). A run uses the setup applied last; with parameters not applied, Run refuses to start. Two settings need
  no Apply because they change from run to run: **HA** (humans per agent) and **Seed**.
- **Agents.** MoBILE is an agent-based model: each agent stands for HA people. The number of agents is the people of the
  simulated region over HA. Results depend on HA, so keep it fixed when comparing runs.
- **Seeds and threads.** Results depend on the seed *and* on the number of threads per run. Keep both fixed to compare
  runs. A *seed band* runs several consecutive seeds with the same parameters, to see how much is chance.
- **The results folder.** Everything the GUI makes goes into one folder of your choice (by default ``runs/`` in the
  folder you start from): runs, seed bands, sensitivity analyses (``sensitivity/``), calibrations (``calibration/``) and
  the observations saved for them (``calibration/data/``). See *What the GUI leaves on disk*.
- **The model is built once.** Each run compiles MoBILE from the source tree in ``$MOBILE``. A seed band, an analysis
  and a calibration build it once, keep it (``bin/mobile.out``) and run it as it is for every other run
  (``mobile.sh -E``).
- **Nothing the GUI makes is a compatibility layer.** The GUI is in development: when the format of what it writes
  changes, older folders are not converted or read. A calibration or analysis made by an earlier version of the GUI may
  not open; make it again. (The last round of such changes: 1 December 2026, see *Conventions, in the part of
  python/GUI.md for developers*.)

The page
~~~~~~~~

The tabs follow the order of the work: **1. Setup**, **2. Parameters & SA**, **3. Run**, **4. Results**, then
**Calibration (in development)** and **Help**. The GUI opens on Setup. The **Analysis (to come)** menu lists work that
is not implemented yet (time series, demography, mobility). **Help** has a short guide, the documentation and the
publications on VECTRI and VECTRI-ABM (listed in ``mobile/publications.yaml``, where new ones are added). Hover over ⓘ
beside a setting for an explanation.

The header with the tabs stays in view while the page scrolls, and a tab opens at its top. At its right: **Close GUI**,
the colour theme and the logo.

A dot before **1. Setup** and **2. Parameters & SA** says the state of the tab (hover over it for the words):

+--------------------+---------------+----------------------------------------+----------------------------------------+
| Tab                | Green         | Amber                                  | Red                                    |
+====================+===============+========================================+========================================+
| 1. Setup           | Applied setup | Not applied: the boxes differ from the | Problem in the setup                   |
|                    |               | setup applied                          |                                        |
+--------------------+---------------+----------------------------------------+----------------------------------------+
| 2. Parameters & SA | Applied set   | Changed set, not applied               | Invalid: e.g. an output an objective   |
|                    |               |                                        | of the calibration needs is not        |
|                    |               |                                        | ticked, or the agents cannot grow as   |
|                    |               |                                        | the setup asks                         |
+--------------------+---------------+----------------------------------------+----------------------------------------+

**Light**, **System** and **Dark** at the top right set the colours of the page and of the plots. *System* follows the
setting of the computer. The browser keeps the choice. The colours of the data and of the map are the same in both.

A progress bar above the tabs shows a run as it goes: compiling, spin-up, and the day being integrated.

The tabs
--------

Setup (tab 1)
~~~~~~~~~~~~~

Everything a run needs that is not a parameter or an output. The settings are remembered for the next session in
``~/.config/mobile/last_setup.json``.

Model
^^^^^

At the top, three rows of buttons, each leading to the next:

1. **Human representation**: Agents (Bulk is *in development*).
2. **Disease**: Malaria (Dengue and Cholera *to come*).
3. **Vector**, the species of the disease: *An. gambiae* (the default), *An. funestus* (*not evaluated*: its values in
   VECTRI are not checked against data) and *An. sacharovi*.

Choices in development or to come are greyed out. The run passes the species to the model (``mobile.sh -V``,
``vectorID`` in ``run_MOBILE.sh``).

- **Vector ecology only** (a switch above the rows): VECTRI's ponds, larvae and adult vectors in each cell, from
  rainfall and temperature, with no people modelled (``mobile.sh -e 1``, with ``-v 1 -d 1``). The human and disease rows
  hide, and the Vector row offers every species, **Aedes included** (*Ae. albopictus*, *Ae. aegypti*: the dengue model
  is not written, so Aedes runs only here). While such a setup is applied, HA, the age structure, growth and optional
  files (Setup), the Human and Demography sliders (tab 2), and the human outputs and infective vectors (Outputs) are
  hidden and not used: the outputs are rainfall, temperature, the water fields and the vectors. A calibration can
  compare those; the observational model, which needs people, is refused.
- **The species' own values.** VECTRI sets some parameters per species (``init_constants`` in
  ``utils/vectri/mo_constants.f90``), but a run writes every slider to ``&CONST``, which the model reads afterwards. So
  applying a new species puts its values on the sliders it changes (``species`` in ``parameters.yaml``: ``wpond_ratio``,
  ``wperm_ratio``, ``wurbn_ratio``, ``dgono``, ``dsporo``, ``rtgono``, ``rtsporo``, ``rlarv_tmin``, ``rlarvsurv``,
  ``rbiocapacity``, ``neggmn``, ``rlarv_flushmin``), with a note; a value outside a slider's range gets the range value
  ±50 %, a placeholder. Other sliders you moved keep their value. Below the rows, before applying, a note says what a
  new species will change. **Use as template** (Calibration) brings the species and the mode back.

Run parameters
^^^^^^^^^^^^^^

- **Project name**, and the **period** to simulate: a start and an end date, by default the first and last day of the
  rainfall file, to which **Reset** returns; the total time is printed below. A period shorter than the driving data is
  run on copies of the rainfall, temperature and immunity forcing files cut to it, kept in the run folder. With a date
  that is not in the files, a warning says so.
- **Spin-up** to equilibrium (on or off) and **threads** per run (at most 32: the model's random-number streams allow no
  more). With spin-up on, the model needs at least 365 simulated days: the tab says so under the period, and refuses a
  shorter one until spin-up is turned off.
- **HA** (humans per agent) and **Seed**, below Threads, need no **Apply setup**: the next run, analysis or calibration
  takes them as they are. The number of agents follows from HA: the people of the simulated region over HA, shown under
  it. HA close to 1 is best for reliable results: more agents is slower, but closer to the real population. When HA is
  outside 0.5–2 (e.g. after choosing a small region), the line also says how many agents HA = 1 would be; with fewer
  than 1,000 agents and HA above 1 it warns that the results will be very noisy. Below 1 there are more agents than
  people and the model stops at once: the line turns red, and Run and Run analysis refuse to start.

Results folder
^^^^^^^^^^^^^^

Where the runs are saved. It does not have to be the folder you started from. Type a path or use **Browse** (as every
Browse button, it opens in the folder the GUI was started from; ``..`` goes up). To make a new folder, type its name
under *New folder in the folder shown* and press **Create and open**; it then opens, and **Use this folder** selects it.
Names use letters, digits, ``.``, ``_`` and ``-`` only (no spaces), and the folder cannot be inside the MoBILE
repository. It takes effect with **Apply setup**, and *Earlier runs* in tab 3 then lists the runs in that folder.

Driving files
^^^^^^^^^^^^^

- **What the driving files must be**, folded above the cards: the table of the README of MoBILE for the GUI (variable
  names, units, time axis, and how to put each file on the model grid with CDO), the coordinates, what the GUI does not
  need, and, under *Why these choices*, why conservative remapping and when ``fracarea`` or ``destarea``. An amber note
  says that only a file you make with a single latitude or longitude needs cell bounds; regions cut in the GUI keep
  them.
- **Driving files**: three netCDF files on one grid, the model grid (that of the population file): rainfall (mm/day,
  daily), temperature (°C, daily means on the same days) and population density (persons per m², static). **The model
  applies no unit conversion**: ERA5 temperature in K needs ``cdo subc,273.15``, WorldPop density per km²
  ``cdo mulc,1e-6``, and a count per pixel dividing by the pixel's area first. Cells with no data in any of the three
  are not simulated. There is no parameter file (the parameters are set in tab 2) and no cell-area file (the model
  computes the cell areas from the grid of the population file). Type a path or use **Browse**. The files filled in at
  first are the example that comes with MoBILE (``utils/test_run`` in the repository): Senegal, 2012 to 2014, on a 0.05°
  grid (rainfall CHIRPS, temperature CHIRTS, population WorldPop 2020). A note says so while they are in use.
- **Optional files**, folded and marked *Beta release - do not use*: mortality, birth rate, time-varying mortality,
  immunity forcing, and the counterfactual demography switch. Hidden with vector ecology only.

Age structure (WorldPop)
^^^^^^^^^^^^^^^^^^^^^^^^

In the same card: a **Product**, a **Country** (Sub-Saharan Africa) and a **Year**. The products are WorldPop Global
2000–2020 (1 km, unconstrained: people in every land cell) and R2025A (2015–2030, 1 km, constrained to settled cells;
2025 to 2030 are projections, marked so in the menu, and Eritrea is left out: its rasters are about 430 MB a year). By
default both are chosen from the start of the period: 2000–2020 before 2015, R2025A from 2015, and the year closest to
the start (2008 for a run from 2008, 2015 for a run from 2015); the line under the menus names them, and a link goes to
the product's source. An amber note says that the model does not use the sex structure yet: female and male are
averaged.

The first time a country and year are used, **Apply setup** downloads the 36 rasters of WorldPop (18 age groups by sex;
2 MB for The Gambia, about 150 MB for Nigeria) and analyses them as ``utils/fetch_age.sh`` does, with progress and a
Cancel button. The result, a few kilobytes, is kept in the settings folder (``~/.config/mobile/worldpop/``) and the
rasters are deleted. The age file the model reads is written into each run folder from it, and recorded in the run's
``run.json``; it is never an input. The example's result (Senegal 2012, 2000–2020 product) comes with the package, so
the example runs without a connection.

The **Age structure** card of the applied setup shows the fitted mortality γ and four figures, as those of
``utils/fetch_age.sh``: the weight of each year of age with the fit A·exp(−γ·age); the cumulative weights the model
reads, through those of WorldPop's age groups; the mean share of each age group by sex; and, for each age group, the
histograms of its share in the people of each 1 km cell (one narrow peak: the same structure everywhere, as the model
assumes). *How the age structure is computed* gives the steps.

Shapefile of areas (optional)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

Areas such as districts or villages, each named on hovering. They are drawn on the results map after Apply and, with the
**Shapefile** switch that appears beside them once a shapefile is in the box (off at first), on the region map and the
driving-files preview, also before Apply. Choose the ``.shp`` (with its ``.shx``, ``.dbf`` and ``.prj`` next to it) or a
``.zip`` holding them. Any coordinates: they are converted to longitude and latitude with the ``.prj`` (pyproj); without
one, coordinates in degrees are taken as longitude and latitude, with a note. **Areas named by** a field of the table
(at first the one with the most different values) and, optionally, **Merged by** another, e.g. villages into their
districts; merging drops the slivers under 1,000 m² left between areas that do not quite meet. The maps open on the grid
and all the areas. The model does not use them; the setup and each run's ``run.json`` record them as
``shapes: {file, name, merge}``, also in a configuration file. A shapefile moved since is left out, and the rest of the
setup still loads.

Population growth
^^^^^^^^^^^^^^^^^

In the same card (off at first): the population grows by a rate a year, typed in **Growth (% a year)**, from the end of
the spin-up (which does not grow), keeping the age structure: the model derives the birth and age-specific mortality
rates from it (its growth mode, ``mobile.sh -G``, given the annual factor, e.g. 1.0213, on the ``growth=`` line of
``run_MOBILE.sh``). Or **Fit to the period** a population series: a table (comma, tab, semicolon or spaces) with a
column named ``date``, written YYYY-MM-DD (e.g. 1975-01-15), and a population column named N, pop, population or people,
e.g. the population column of the case data; the rate is that of a straight line through the log of the population
within the period.

A note gives the growth over the period (e.g. ×1.658 for 2.13 % a year over 1980–2003), the ``growth_ratio_ceiling`` it
needs, and, after a fit, how far the values are from the line and whether the population file has the series' population
at the start (the growth starts from the file's: set it to the start of the period). The agents need room to grow:
``growth_ratio_ceiling`` (Parameters, Demography) at least 1.15 times the growth over the period, rounded up to 0.1 (2.0
for ×1.658); below that, tab 2 is red (Invalid) and nothing runs. The spare slots are placed per cell at the start and
never move, so a cell can run out before the total does: with ×1.31 growth, a ceiling of 1.4 left 1.7 % of the births
unclaimed by the last year (Senegal); 2.0 for ×1.65 left none (a 24-year test run). Growth is not possible with the
optional demography files or the counterfactual, nor with vector ecology only.

Apply setup
^^^^^^^^^^^

Centred above the region card. It checks the settings and switches to the Parameters & SA tab. It also checks the
driving files against each other (grid, days) and the units of rainfall (mm/day) and temperature (°C); any difference
opens a window, *Check the driving files*, with **Apply anyway** and **Go back and change the files**. When the age
structure chosen is not ready, a window downloads and analyses it first (rasters read so far, and Cancel), and the setup
is applied when it is done. Problems are listed under the button. It cannot be used while a run, an analysis or a
calibration is in progress.

Region to simulate
^^^^^^^^^^^^^^^^^^

Optional, its own card with its own map of the population density, or of the mean rainfall or temperature over the
period (all year, a season such as JJA, or one month), to help choose the region.

- **Whole grid**, the default: the map is only for looking.
- **Subregion**: type its North, West, South and East edges in degrees (as in the Copernicus data store), or drag a
  rectangle on the map; a new rectangle replaces the one before, and the draw button of the map toolbar (dotted square)
  brings drawing back after zooming.
- **Single point**: type its latitude and longitude, or click a cell on the map.

The cells of the region are those with their centre inside it; a point, or a box narrower than a cell, gives the cell it
falls in. The map outlines these cells (a ring marks a point), and the line under the choice gives their number, how
many are simulated (with population, and rain and temperature on the first day) and the people in those, as the model
counts them. The run of a region gets copies of the driving files cut to it; the cut population file keeps the cell
bounds of the whole grid (``lat_bnds``, ``lon_bnds``), from which the model computes the area of the cells of a point or
a row. The region is part of the setup, applied with **Apply setup**, and HA is then that of the region.

Preview driving files
^^^^^^^^^^^^^^^^^^^^^

Draws a file as a map (rainfall and temperature by day, with the day player; population density) before you apply it,
each on the grid of its own file, so mismatched grids show up early. Each map has its own colour map, linear or log
scale, minimum and maximum, and **Automatic range** (rainfall starts in blues, temperature in a cool-to-warm map,
population in reds on a log scale). **Dots on the map** mark cells whose daily values are plotted below the map, one
line per dot. There is one dot to start with, near the middle of the data. A click on the map moves the highlighted dot;
press **Add dot** and click the map to place another (up to 8, each in its own colour). The dots are listed with their
coordinates: click a row to highlight its dot, and its cross to remove it. The dots stay while you switch between files
on the same grid. The preview works while a run is in progress.

.. _parameters--sa-tab-2:

Parameters & SA (tab 2)
~~~~~~~~~~~~~~~~~~~~~~~

Parameters for single runs
^^^^^^^^^^^^^^^^^^^^^^^^^^

Every parameter of the model's ``&CONST`` namelist that the GUI shows (68 of 86), in tabs, each with folded sections by
theme. A slider starts at the default compiled into the model. Only the sliders you move are changed for the next run;
an amber dot marks a moved slider, its section and its tab, so a change in a folded section is not missed. **Reset
parameters** puts them all back. Hover over the name of a parameter (or move to it with Tab) for what it does and where
it comes from in the source.

+---------------+------------------------------------------------------------------------------------------------------+
| Tab           | Sections (parameters)                                                                                |
+===============+======================================================================================================+
| Human         | Immunity acquisition (``e_0``, ``e1``, ``e2``, ``A1``, ``e_0_par``, ``e1_par``, ``e2_par``,          |
|               | ``A1_par``, ``e_th``, ``mat_rate``); Immunity waning (``d_c``, ``d_a``, ``k_e``, ``d_c_par``,        |
|               | ``d_a_par``, ``k_e_par``); Symptomatic probability (``i_star_c``, ``i_star_a``, ``k_star``, ``m_c``, |
|               | ``m_a``, ``k_m``, ``alph_min``, ``alph_a``, ``k_alph``); Chronic asymptomatics (``fA_chr``,          |
|               | ``tau_chr``); Transmission to humans (``P_v0``, ``psi_0``, ``k_psi``)                                |
+---------------+------------------------------------------------------------------------------------------------------+
| Vector        | Transmission (``P_max``, ``P_h0``, ``K_h``, ``b_rate``, ``k_NB``); Development (``dsporo``,          |
|               | ``dgono``, ``rtgono``, ``rtsporo``, ``rbeta_indoor``); Adult survival (``rvecsurv``,                 |
|               | ``rvecsurv_min``); Larvae and eggs (``rlarv_tmin``, ``rlarvsurv``, ``rbiocapacity``, ``neggmn``)     |
+---------------+------------------------------------------------------------------------------------------------------+
| Hydro         | Temporary ponds (``wpond_max``, ``wpond_min``, ``wpond_ratio``, ``wpond_shapep2``,                   |
|               | ``wpond_depthref``, ``wpond_CN``, ``wpond_ref``, ``wpond_evap``, ``soilinfil_SA``); Permanent water  |
|               | (``wperm_ratio``, ``wperm_default``); Urban water (``wurbn_ratio``, ``wurbn_tau``, ``wurbn_sf``);    |
|               | Rain-driven larval mortality (``rlarv_flushtau``, ``rlarv_flushmin``)                                |
+---------------+------------------------------------------------------------------------------------------------------+
| Demography    | Mortality and births (``mu``, ``birth_rate``); Agent capacity (``growth_ratio_ceiling``)             |
+---------------+------------------------------------------------------------------------------------------------------+
| Interventions | ``interv_factor``, ``interv_beta``, ``interv_theta``                                                 |
+---------------+------------------------------------------------------------------------------------------------------+

The parameters of the cholera model and of mobility are not shown and keep their compiled default.

- **Units.** Sliders are in the units of the model, except: rates per day such as ``mu`` and ``birth_rate`` are shown
  per year, and tiny or wide-ranging fractions (``wpond_min``, ``wperm_ratio``, ``wperm_default``) as log10 of the value
  (the permanent-water sliders from 1e-5 to 1). The label says so.
- **Ranges.** Only 20 ranges are curated so far (``curated: true`` in ``parameters.yaml``); the others are the default
  ±50 % (fractions at most 1), placeholders to be set by hand. The pond parameters are all curated, e.g. ``wpond_evap``
  (evaporation from ponds, 1–9 mm/day, default 5) and ``wpond_shapep2`` (0.5–2). A slider's range always includes its
  starting value: for a species whose default lies outside it, the range is that value ±50 %.
- **Linked starts.** ``birth_rate``, whose compiled default −1 means "equal to ``mu``", starts at the value of ``mu``.
- **Use the fitted mortality**, under ``mu`` (Demography), sets it to the γ fitted to the age structure of the setup
  (widening the slider if γ is outside it): with births equal to deaths, the default, a population with mortality γ has
  an age structure of that slope.
- **Where this comes from.** All of it is in ``mobile/parameters.yaml``: the default, the range, the display, the tab,
  the section, the description, the source and the per-species values of each parameter. The tests compare the defaults
  with the Fortran source and the per-species values with the SELECT CASE of VECTRI's ``init_constants``, so a default
  changed in the model, or a parameter added to ``&CONST``, must be added there too (*Extending the GUI, in the part of
  python/GUI.md for developers*).

Outputs
^^^^^^^

Which fields the next run writes: only those ticked, none at first. Rainfall and temperature are always written. Fields
by age give large files. A sensitivity analysis and a calibration write the same fields, and only these can be analysed
afterwards. Adding an objective, or using a calibration as a template, ticks the outputs its objectives need, listed
above the switches with the objectives that need them (in red if not ticked).

+----------------------------------------+-----------------------------------------------------------------------------+
| Group                                  | Outputs (flag of ``&OUTPUT``)                                               |
+========================================+=============================================================================+
| Human                                  | Population density (``out_pop``), Age structure (``out_age``), Agents per   |
|                                        | cell (``out_N``), Humans per agent (``out_HA``), Susceptible (``out_S``),   |
|                                        | Exposed (``out_E``), Symptomatic (``out_I``), New symptomatic cases         |
|                                        | (``out_I_new``), Asymptomatic (``out_A``), Recovered (``out_R``),           |
|                                        | Entomological inoculation rate (``out_EIR``), Probability of an infective   |
|                                        | bite (``out_P1``), Human biting rate (``out_hbr``), Clinical immunity       |
|                                        | (``out_imm``), Anti-parasite immunity (``out_imm_par``)                     |
+----------------------------------------+-----------------------------------------------------------------------------+
| Human, by age (one field per age band) | Symptomatic (``out_Ia``), New symptomatic cases (``out_Ia_new``),           |
|                                        | Asymptomatic (``out_Aa``), Clinical immunity (``out_imm_a``), Agents        |
|                                        | (``out_N_a``)                                                               |
+----------------------------------------+-----------------------------------------------------------------------------+
| Vector                                 | Vector density (``out_vect``), Infective vector density (``out_vecinfc``),  |
|                                        | Larval density (``out_larv``)                                               |
+----------------------------------------+-----------------------------------------------------------------------------+
| Hydro                                  | Pond fraction (``out_wpond``), Permanent water fraction (``out_wperm``),    |
|                                        | Urban water fraction (``out_wurbn``)                                        |
+----------------------------------------+-----------------------------------------------------------------------------+

With vector ecology only, the human outputs and the infective vectors are hidden and not written.

.. _apply-parameters--outputs:

Apply parameters & outputs
^^^^^^^^^^^^^^^^^^^^^^^^^^

Under both cards. Runs, sensitivity analyses and calibrations use the parameters and outputs applied. With a changed set
not applied (amber dot on the tab) or an invalid one (red), Run, the analysis and the calibration refuse to start.
Applying shows the Run tab; under the button, what is applied.

Sensitivity analysis
~~~~~~~~~~~~~~~~~~~~

Below the parameters in tab 2. How much of the variance of an output each parameter explains, from many runs with the
parameters drawn from their distributions (`SALib <https://salib.readthedocs.io/>`__, Sobol). It uses the setup applied
in tab 1 and its HA and seed, and every parameter not sampled at its slider value.

1. **Parameters to sample**: tick at least two, by group. Choose a distribution (uniform, log-uniform, normal or
   log-normal, the last two truncated to the minimum and maximum) and its bounds, which start at the range of the
   slider, in the same units. Normal needs a mean and sd; log-normal those of ln x.
2. **Sobol**: the base samples N, a power of 2 from 2 to 16,384 (256 at first: Sobol sequences are balanced only for
   powers of 2, and more samples give narrower confidence intervals), and whether to compute second-order indices (S2,
   for each pair). The number of runs is shown with its formula: N(2D+2) with S2, N(D+2) without, D the parameters
   sampled. (Morris screening, which ranks many parameters with far fewer runs, is a future development.)
3. **Stochastic** (amber): repeat the analysis for several seeds (5 at first), from the seed of tab 1 up, with the same
   samples, to see how much chance changes the indices. The number of runs is multiplied by the seeds.
4. **Runs at the same time**: each uses the threads of the setup; the line under the number of runs warns when they need
   more cores than the computer has. **Analysis name** (optional) names its folder.
5. **Run analysis** shows the progress (runs done, running, failed, time elapsed and left); **Cancel** stops it. A
   single Run and an analysis cannot go on at the same time. The model is built once, by the first run, and kept in the
   analysis folder (``bin/mobile.out``, its checksum in ``sa.json``); the other runs, and those of a resumed analysis,
   run it as it is (``mobile.sh -E``), side by side, without building again.

**Earlier analyses** lists the analyses in the results folder, with their parameters. **Resume** goes on with a
cancelled one, running only the runs left. The runs are kept, so a finished analysis can be analysed again in other ways
without running again. If the first 3 runs of an analysis all fail, it stops and shows the end of the log of one: they
would all fail alike. Fix the cause and press Resume.

**Analyse the runs** of the analysis chosen under Earlier analyses:

- **Variable**, **Days** (from, to) and **Months** (e.g. only those of the wet season).
- **Over the days**: mean, sum or maximum of each run.
- **Over the cells**:

  - *Mean* or *Sum over the populated cells*: one number per run. Bars of S1 (alone) with ST − S1 (with the others)
    stacked on top, so that the whole bar is ST, with 95 % confidence intervals; S2 for each pair; a table and a CSV. A
    run of a single cell has no map: choose Mean or Sum, which for one cell both give the number of that cell.
  - *None: a map of the indices*: indices cell by cell, a tab for each parameter, and the index of each cell against its
    mean rainfall and temperature over the same days and its population density (log scale); netCDF.
  - *None, month by month*: the days of each month reduced apart and the indices computed in each cell. For each month,
    a box of the indices of the cells (10th to 90th percentile, with the 25th, 50th and 75th) and a line for the indices
    of the mean over the cells, with 95 % intervals; CSV.

- With several seeds, the indices are those of the mean over the seeds, and each seed alone shows as dots (or as its
  range across seeds, on the maps). The share of the variance from chance is the variance across the seeds of the same
  sample over the variance of all the runs.

**Sensitivity by age.** The runs must write at least **Agents** and one more output under *Human, by age* (e.g. *New
symptomatic cases*): tick them before running the analysis. The Variable menu then has two more groups:

- *By age band*: an output by age band (the model writes them as rates per person of each band), analysed *age band by
  age band*: the indices in each cell for each of the 17 bands (0, 1, … 8–9, … 80 and over), shown as month by month;
  CSV.
- *Age profile*: the share of the cases under 5 years old, and their mean age (each band at its middle, the band of 80
  and over at 85 years), as numbers per run that can be analysed in any of the ways above. The cases of a band are its
  rate times its agents, day by day.

**How the indices are calculated** and **How the age sensitivities are calculated**, under the choices, say what the
numbers mean: SALib's estimators (Saltelli 2010 for S1 and S2, Jansen 1999 for ST), with 95 % confidence intervals from
100 bootstrap resamples; the maps have none (a bootstrap for every cell would take too long). Each result has a download
button (CSV of the indices, netCDF of the maps, CSV by month or by age band). The first analysis of a variable reads
every run, which for thousands of runs takes minutes; what is read is kept (``metrics/``), so analysing it again is
quick.

Run (tab 3)
~~~~~~~~~~~

- **Run simulation**: **Seed band** runs several consecutive seeds, from the seed of tab 1, with the same parameters, to
  see the spread between them. The model is built once, by the first seed, and kept in the band (``bin/mobile.out``);
  the others run it as it is. **Run name** (optional) is the name of the output folder, letters, digits, ``.``, ``_``,
  ``-`` only; without one, it is named after the date. **Run** starts the run and shows the Results tab. **Cancel**
  stops it, and can only be pressed during a run.
- **Earlier runs** and **Load run**: reload a run or seed band from the results folder, and show it in the Results tab.
  Its sliders, outputs and setup are restored, and applied, and so are its HA and seed.
- **What the next run uses**, at the right: the setup applied (model, period, region and its people, agents and seeds,
  threads, driving files, results folder) and the parameters and outputs applied (the sliders moved from their defaults,
  and the outputs written). A line above it says when tab 1 has changes not applied (the run uses the setup applied
  last) or tab 2 has (the run refuses to start).

Results (tab 4)
~~~~~~~~~~~~~~~

Until there are results, the tab says how to get them.

1. Press **Run** (tab 3). The progress bar above the tabs shows compiling, spin-up and the day being integrated.
2. Choose a **Variable** (and an **Age group** for variables by age) and move the **Day** slider, or play the days with
   the buttons beside it.
3. Click a cell on the map for its time series below (it is marked at the centre of the cell, wherever in it you click,
   also on the outline of an area of a shapefile). Click a second cell to compare. The dotted line marks the day on the
   map. Drag to zoom in, double-click to see the whole grid again.
4. With a seed band, pick which seed is on the map; a third plot shows the median and range across seeds.
5. **Map display: colours, range and terrain** (closed at first): colour map, linear or log scale, and minimum and
   maximum. **Automatic range** goes back to the 1st to 99th percentile of the whole run. On a log scale, zeros show in
   the lowest colour. **Terrain** lays the relief over the map as a shading (slopes facing away from the light, from the
   northwest, darker; those facing it lighter; flat ground and the sea unchanged), so that it shows where there are data
   too; its detail follows the size of the area, so a small region gets as much as a large one.

Calibration
~~~~~~~~~~~

Calibration compares the model with observations and tunes what you choose (temperature offsets, model parameters, a
reporting model) with `Optuna <https://optuna.org/>`__, keeping the trials that do best on all the objectives together:
the **Pareto front**. The tab is in development.

The workflow
^^^^^^^^^^^^

The tab is laid out in the order of the work, and a column at its right follows it:

1. **Setup applied** (tabs 1 and 2): the setup, parameters and outputs a calibration's runs will use.
2. **Data loaded** (Data box): the observations, imported and processed by steps.
3. **Model chosen** (Model box): an output of a finished run, processed by steps like the data.
4. **Model and data compared**: paired, plotted, with metrics.
5. **Objectives added**: each comparison you want optimised, with its metric (and views, drawn only).
6. **What to calibrate**: temperature offsets, model parameters, the observational model; the sampler and the runs.
7. **Calibration created** (Create only or Run calibration).
8. **Run**: here, without the GUI (``mobile calibrate``), or on a cluster.
9. **Results**: the Pareto table, a trial against the data, Optuna's figures.

**The steps column.** On screens 992 px wide or more, a column at the right of the tab shows these steps as boxes joined
by arrows, and stays in view as the page scrolls. Each box is grey while its step is to do (dashed border), amber while
it is going on or needs attention (e.g. a calibration interrupted, or not comparable yet) and green once it is done; it
says which in words and gives a short note (e.g. "running on leonardo, 37 of 300 trials"). Clicking a box scrolls to its
card; Setup applied opens tab 1. A switch at the top says which calibration the steps follow: **This calibration** (the
one chosen under Calibrations, or running: what it was made from is stored in it, so its steps up to What to calibrate
are done, with notes from its record) or **A new one** (the steps of the form, as you prepare a calibration). Choosing a
calibration under Calibrations makes them follow it; loading data, choosing a run in the Model box or adding an
objective makes them follow a new one; the switch changes it by hand. The » button collapses the column into a narrow
rail of numbered squares in the same colours (a C or N above them says which calibration; hover a square for its title
and state; « opens it again); the browser remembers the choice.

The Model box
^^^^^^^^^^^^^

Takes an output of a finished run or seed band from the results folder (**Refresh** lists runs made since), or of a run
in any other folder: type it under **Or a run in another folder**, or **Browse**, and press **Use this run**. The
comparison only reads its outputs, and the setup does not change; **Earlier runs** in tab 3 stays on the results folder.

- **Output**, as in the Results tab.
- **Over the cells (each day)**: how the cells are put together each day: the mean weighted by the people of each cell
  (the value per person of the whole region, for per-person outputs such as new cases), a plain mean, or a sum. A run on
  a point has one cell.
- **Seed**, for a seed band: one seed, or all of them. With all, each seed is processed by the steps, and the plot and
  the comparison show their **median** with their **range** (lowest to highest seed) as a shaded band, as the seed bands
  of the Results tab (of the processed values, e.g. of monthly sums); the metrics use the median.
- **Steps**, as in the Data box below. Over time only the steps decide: an **Aggregate** step is pre-filled with the sum
  for amounts per day (new cases, bites: summed by month they give the amount per month) and with the mean for states
  (prevalence, densities), and its menu can change it. An amber note says when an amount per day is averaged, which
  gives an average per day instead of the amount per period.

The output becomes a daily series in the same form as the data, with its own plot and **Compare with**. An objective
takes the steps exactly as they are then, and its description lists them (e.g. "then sum by month").

The Data box
^^^^^^^^^^^^

1. Type the path of a file of observations, or **Browse**, and press **Load**. A file in the standard netCDF form of the
   GUI loads at once; a table (CSV, or text separated by blanks, as written by R) opens an import form.
2. **Import**: say what the values are (dated, a climatology of calendar months or of seasons, yearly, by age band, or a
   single value), which column holds them, whether they add up (counts, e.g. cases) or are averaged (rates,
   prevalences), their units, and the columns of their shape: for dated values a date per row (standing for the period
   that contains it, e.g. a mid-month date for that month; best written as YYYY-MM-DD) or a first and last day. A year
   and a month in separate columns are not dates: join them into one column first (the Data box says so above the file).
   **Each date stands for** a day, week, month (the default) or year. Optionally an uncertainty column (a standard
   deviation), and other columns to keep, such as the population (a column **N**, which the per-person steps and the
   observational model need). The separator is found by itself; ``NA``, ``NaN``, empty, ``-``, ``NULL``, ``-999`` and
   ``-9999`` are read as missing. Rows repeated exactly are kept once, rows giving different values for the same period
   are refused, and gaps and missing values are reported.
3. **Processing** is a list of steps you build, applied in order to the values loaded: choose a step under the list and
   press **Add step**; each step can be changed, moved up or down (↑ ↓) or removed (×), and the plot, the table and the
   notes follow at once. The steps are described in *Processing steps*.
4. **Compare with**, above the plot, draws an earlier stage with the result: the values loaded, or after any step but
   the last. With the same shape and units it is overlaid in grey (e.g. before and after a filter); otherwise it is in a
   second panel below, sharing the time axis if both are dated (e.g. cases before dividing by the population, or the
   months before a climatology), so values in different units never share an axis.
5. The plot and the table show the result; **Save as standard netCDF** writes it to ``calibration/data/`` in the results
   folder. The standard file has the values with their units and how they add up, their periods (CF ``time_bnds``),
   calendar months, seasons, years or age bands, any uncertainty and other columns, the notes of what was done and the
   steps themselves, so they can be seen and applied again.

Several files can be loaded: **Data set shown** picks the one whose steps are edited, and a **Combine** step uses the
others.

**The common period.** Once a run and dated observations are both loaded, the Model and Data boxes cut them, as loaded,
to the years both cover (e.g. data for 1975–2025 and a run for 1985–2004 are both cut to 1985–2004) before their steps,
so that statistics such as a climatology cover the same years on both sides; each box and the text under the comparison
say the period. Observations loaded as a climatology or yearly are not cut, nor the data sets a Combine step takes.

Processing steps
^^^^^^^^^^^^^^^^

The same steps serve the Data box and the Model box.

- **Aggregate into longer periods**: week, month, quarter, season (DJF, MAM, JJA, SON; December counts in the DJF of the
  next year), year, or a number of days, by sum, day-weighted mean, median, minimum or maximum. With **Complete periods
  only** (the default) a period the values do not cover entirely, or with a missing value, is left out; without it, it
  is kept with its coverage as a column.

- **Arithmetic** with a kept column or a number: divide (e.g. cases per person, with the population, which takes away
  its growth), multiply, add, subtract.

- **Select**: a window of time, or chosen months, seasons, years or age bands (e.g. without June and July).

- **Climatology** by calendar month or by season: the mean over the years, with their spread as error bars. From monthly
  values a season is the mean month of the season; for seasonal totals, aggregate into seasons (sum) first.

- **Transform**: natural log or log10 (with an offset, e.g. 1 for counts with zeros), standardise, anomaly from the
  mean, moving average. A log's **Offset in** is written as its formula with the offset typed: **log(value + offset)**,
  the offset in the values' units, or **log((cases + offset)/N)**, the offset in cases, divided by the population N of
  each value, for cases per person: an offset of 1 is then the usual log(y + 1) of counts, made per person (the step
  reads e.g. "log (offset 1 cases)"). In the Data box the second is offered when the values have a column N. In the
  Model box it needs the observational model (*The calibration card*) and observations with N: the model's series takes
  the observations' population of each month, as the observational model makes its reported series per person, and
  Create only and Run refuse it with the switch off.

- **Frequency filter**: low, high or band pass, with the cut-off periods in days, months or years (a Butterworth filter
  of order 4, run forward and backward, so nothing shifts in time). The cut-off is gradual: half the amplitude is kept
  at the cut-off period, so to remove the annual cycle cut at about 2 years. Missing values and missing periods do not
  stop it: **Interpolate short gaps** fills gaps of up to N values (3 at first) by a straight line only for the filter
  to run, and puts them back as missing after; **Filter each stretch separately** interpolates nothing. Either way
  longer gaps split the series into stretches filtered separately, stretches too short for the cut-off stay missing, and
  the notes and the step say what was done. Data are never filled in.

  **Ends.** The filter starts up at each end of the series (and of each stretch), where its values are off. How far is
  measured for each filter as set: it is run on 6 test cycles across those it keeps at 90 % of their amplitude or more,
  each at 8 phases, on a series as long, and compared with the same cycles far from the ends (times the filter's gain
  there). The ends reach as far as the error exceeds **Error kept** (5 % of a cycle's amplitude at first). **Cut them**
  (the default): they are missing, so never compared with the model, and the plots still show them, dotted, over a red
  band marked "cut" (in a comparison of the model and the data, "model cut" or "data cut" at the start of the side's own
  cut months, "cut" where both sides were cut alike). In such a comparison over time, each side is drawn over all its
  own values, the model and its band also where the data were cut, and the other way round; the metrics compare only the
  months both have. **Keep them**: only a note says how far they reach. Either way the notes give the reach, the test
  cycles and the largest error. A filter that, once cut, leaves less than two of its longest periods is refused, with
  the length it needs. As a guide, on monthly values with a 5 % error: a low pass at 2 years cuts 1 to 2 years at each
  end; a high pass at 18 months, 20 months; a band of 1.5 to 3 years needs about 22 years of values, and a band of 3 to
  8 years about 50. Later steps carry the cut: an aggregate period with a value cut is cut too; a transform changes the
  cut values with the same numbers as the others (e.g. the mean of those kept).

- **Combine** with another loaded data set of the same coordinates: sum, mean or difference. An objective whose data
  combine other data sets keeps only the observations as processed then (see *Objectives, limits, views and recipes*).

Model and data
^^^^^^^^^^^^^^

Pairs the two on the periods (or months, seasons, years, age bands) they share, leaving out pairs with a missing value
on either side, and says what to change when they cannot be paired (e.g. monthly data and a daily model output:
aggregate the model by month). It plots both and gives the metrics, with the number of pairs:

+------------------------------------------------+------------------------------------------------+--------------------+
| Metric                                         | What it says                                   | Optimised as       |
+================================================+================================================+====================+
| RMSE                                           | root mean square of model − data, in the units | minimised          |
|                                                | of the data                                    |                    |
+------------------------------------------------+------------------------------------------------+--------------------+
| RMSE of the series each divided by its mean    | scale-free: the timing and the size of the     | minimised          |
|                                                | swings, whatever the level (e.g. the share of  |                    |
|                                                | cases reported)                                |                    |
+------------------------------------------------+------------------------------------------------+--------------------+
| Correlation (Pearson)                          | scale-free: the timing only; 1 for the same    | maximised          |
|                                                | timing, 0 for none, −1 for the opposite        |                    |
+------------------------------------------------+------------------------------------------------+--------------------+
| Bias                                           | mean of model − data, in the units of the data | its size minimised |
+------------------------------------------------+------------------------------------------------+--------------------+
| CRPS                                           | how far the band of reported series of the     | minimised          |
|                                                | observational model is from the data, in the   |                    |
|                                                | units of the data (the absolute error for a    |                    |
|                                                | band of no width)                              |                    |
+------------------------------------------------+------------------------------------------------+--------------------+

The comparison here pairs one model series with the data, so its table lists the first four; the CRPS needs the
observational model's draws and is given for the trials of a calibration only. The RMSE of standardised series is not
given: it carries the same information as the correlation. The relative RMSE needs both means positive: after a log or
an anomaly it is not defined, and Add as objective says so (use the correlation, or the RMSE, instead).

**Scale the model to the mean of the data** multiplies the model on the plot only, to compare timing by eye; the legend
gives the factor. If the units of the two differ by name, an amber note asks to check that they are the same quantity.
With validation windows on (*The calibration card*), the card gives the metrics of all the years and of each window, and
marks the windows on its plot.

**Possible drivers**, below the comparison, draws what may drive the cases, from the run chosen in the Model box, within
the periods the model and the data share and on the same time axis (zooming in one panel zooms them all). Each has its
own row: a switch to show it, the periods (as they are, week, month, season or year), the statistic (sum, mean, minimum,
maximum) and **Climatology by month**:

+------------------+-------------------------------------------------+-------------------------------------------------+
| Driver           | What is drawn                                   | The run must write                              |
+==================+=================================================+=================================================+
| Rainfall         | rainfall as the model read it (by default       | always written                                  |
|                  | monthly sums, in mm per month)                  |                                                 |
+------------------+-------------------------------------------------+-------------------------------------------------+
| Temperature      | temperature as the model read it (by default    | always written                                  |
|                  | monthly means)                                  |                                                 |
+------------------+-------------------------------------------------+-------------------------------------------------+
| Vector densities | vector density on the left axis, infective      | Vector density and Infective vector density     |
|                  | vector density (much lower) on its own scale at |                                                 |
|                  | the right                                       |                                                 |
+------------------+-------------------------------------------------+-------------------------------------------------+
| Pond fraction    | the fraction of each cell covered by temporary  | Pond fraction                                   |
|                  | ponds (VECTRI's breeding sites)                 |                                                 |
+------------------+-------------------------------------------------+-------------------------------------------------+

Each simulated cell is processed on its own, then the panel shows the median over the cells, with 5–95 % of the cells as
a band around a line, or as whiskers on bars (rainfall), as the climate notebooks show the cells; a single cell has no
band. For a seed band, each cell is first the mean over the seeds taken. A driver whose output the run did not write
says which output to tick in the Outputs card before running again. The drivers are for looking only: they do not enter
the metrics.

Objectives, limits, views and recipes
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Add as objective**, under the comparison, makes it an objective of the calibration: the observations as loaded and the
steps of the Data box (saved in ``calibration/data/`` of the results folder as ``objective_<name>_<date>_raw.nc``, with
the observations as processed now as ``objective_<name>_<date>.nc``; ``view_…`` for a view), the output, cells and steps
of the Model box, a **name** and a **metric**. The output it compares is ticked in the Outputs card of tab 2, to be
applied there. Each trial cuts its output and the observations to the period they share before the steps, as the
comparison does. If a step of the Data box combines other data sets, only the observations as processed now are kept,
not cut again by each trial; the objective's description says so, and such an objective cannot be used with validation
windows or the observational model, which need the observations as loaded. The correlation is maximised, the RMSEs and
the CRPS minimised, the size of the bias minimised.

Add several, e.g. the monthly series with the correlation (timing), then, with a climatology step in both boxes, the
relative RMSE (season). With one objective the Pareto front is simply the best trial; with two or more it is the set of
trade-offs no other trial beats on every objective.

**Limit (optional)**, under the name and metric, keeps off the Pareto front any trial worse than it on this objective
(empty: none). Its words follow the metric and the steps: for a bias after a log, **within ×** a factor (e.g. 3: the
model off by at most 3 times on average, either way); for an RMSE after a log, also **within ×** (e.g. 1.5: off by at
most 1.5 times in root mean square, some points may be further off); for a correlation **at least** (e.g. 0.5); for an
RMSE without a log, **within** a number in its units (the relative RMSE has none); for a bias otherwise **\|bias\| at
most**, in the units of the data. Beside it, the value of the comparison shown, in the same words. A factor is stored as
its log, as the engine compares it. A trial beyond a limit completes as **infeasible**, like one where transmission died
out: kept out of the front, graded by how far beyond for the sampler, and said why. The limits are listed with the
objectives, in the calibration's description and in the messages of Run calibration and Create only; Use as template
restores them; under the Pareto table a line counts the trials beyond each limit, apart from those where transmission
died out.

**Pin as a view**, beside it, keeps the comparison with the calibration without optimising it: the same observations,
steps and output as an objective, no metric. Each trial keeps its series, and "A trial of the front" can be drawn
against it, e.g. the plain monthly series of model and data next to objectives that filter or summarise them. Views are
listed under the objectives (removable), restored by Use as template, and named in the calibration's description; a view
that cannot be had for a trial is left out of it without failing the trial.

**Recipe**, above the name and metric, fills the steps of both boxes and the metric for common objectives that do not
depend on how many of the cases are reported. The steps that prepare the values are kept, in their order, at the top:
aggregate, arithmetic, select and combine (e.g. monthly sums divided by the population). Removed: transforms (log,
log10, standardise, anomaly, moving average), climatologies and frequency filters, so another recipe replaces the first,
and a moving average or standardise of your own is removed too (add it back afterwards). The recipe's steps come after
those kept. A note under the menu says, for each box, which steps were kept, which removed and which added. Prepare
first (e.g. aggregate the model into months), then apply the recipe: a preparing step added after it lands at the end,
after the log; Apply again puts it back at the top. Every step can then be changed.

+------------------------------+---------------------------------+------------------+---------------------------------+
| Recipe                       | Steps after those kept          | Metric           | What it compares                |
+==============================+=================================+==================+=================================+
| Seasonal shape               | log, climatology by month       | Correlation      | the timing of the season, blind |
|                              |                                 |                  | to the height of its peak       |
+------------------------------+---------------------------------+------------------+---------------------------------+
| Decadal shape                | log, low pass 5 years, anomaly  | RMSE (log units) | how the level rises and falls   |
|                              |                                 |                  | over the years, blind to its    |
|                              |                                 |                  | height                          |
+------------------------------+---------------------------------+------------------+---------------------------------+
| Decadal level                | log, low pass 5 years           | Bias (log units) | how high the level is, as a     |
|                              |                                 |                  | ratio: ln 10 = 2.30 is 10 times |
|                              |                                 |                  | too many cases, −2.30 too few   |
+------------------------------+---------------------------------+------------------+---------------------------------+
| Decadal tendency, scale-free | low pass 5 years                | Correlation      | the timing of the rises and     |
|                              |                                 |                  | falls, blind to their size      |
+------------------------------+---------------------------------+------------------+---------------------------------+

In log space RMSE² = bias² + RMSE² of the anomalies, so the decadal shape and level split the RMSE of the low-pass
series without counting the shape twice. The log, the same in both boxes, is chosen under the recipe each time it is
applied, with nothing chosen at first: **log(cases/N + 1e-5)**, the offset per person, in the values' units, or
**log((cases + 1)/N)**, the offset in cases. Apply refuses without a choice, and refuses the second unless both boxes
can take it (the Data box's values a column N; the Model box the observational model on and observations with N),
changing nothing. Another offset can be set afterwards in the log step. Against a model far too low the offset weighs:
its low values sink towards the offset and flatten, so the shape is penalised too, not only the level. On synthetic
monthly cases per person (1980–2003, about 1e-4 to 2e-3), the decadal shape's RMSE was 0.04 for the model right, 0.06
for 10 times too many cases and 0.23 for 10 times too few; the seasonal shape's correlation and the decadal tendency's
did not change with the scale (to 0.002), and fell from 1.0 to 0.01 for a season three months late.

What a trial is
^^^^^^^^^^^^^^^

A **trial** is one set of values of what is calibrated. For each trial, the calibration:

1. samples the values (Optuna's sampler, from the ranges given);
2. writes the trial's temperature file, if offsets are calibrated, and runs the model once per **seed** with the setup
   applied, its HA, the sliders, and the trial's values;
3. processes each run's output as each objective says (the Model box's steps), takes the median over the seeds (each
   seed processed), and compares it with the observations (the Data box's steps): the metrics are the trial's objective
   values;
4. records how long transmission lasted, its regime (epidemic or endemic), its scores on each validation window, and
   keeps the series it compared (``series/``), from which its plots are drawn.

The first trial, when the ranges allow it, has no temperature offset: the temperatures of the file, where the
calibration starts from. It is processed and scored like every other trial.

The calibration card
^^^^^^^^^^^^^^^^^^^^

**Calibration with Optuna** runs the model many times with the setup applied and its HA and seed, and the sliders, each
time with other values of what is calibrated.

**Validation window** (a switch under the objectives) splits the period the model and the data share, to test the
calibrated model on years it did not see:

- the **validation window**, a block of years given by its first and last day (at first the last five years). Its data
  are never used to calibrate: each trial is scored on it too, with the same metrics, only to show how well it does on
  years left out;
- the **calibration window**, the rest of the period. The calibration uses only the data of these years: each trial is
  scored on them, and Optuna chooses the next trials from those scores.

**Add a validation window**, under the dates, adds one more window at a time (at first up to five years after the
latest, or, with no room after it, the five years before the earliest), each with **Remove**; its dates can be any
within the period the setup simulates (tab 1), which a window after the run loaded in Model and data needs. Use several
to hold out more than one stretch, e.g. an episode the calibration should not be pressed to fit and the last years. The
calibration window is then the period without any of them, and each trial is scored on each window on its own; the
windows may not overlap, and are numbered in date order (**Validation 1**, **Validation 2**, …) wherever they are said
or shown.

A side whose steps have a time filter (e.g. a 5-year low pass) is filtered over the whole period first and only then
split, so its unreliable ends, cut, are only those of the whole period; other steps (e.g. a climatology) are applied to
each window on its own, so a climatology objective is that of the calibration window only. It needs objectives that keep
the observations as loaded (not those whose data combine other data sets).

Under the dates, a line says the windows as the calibration will use them, as you type, e.g. **Calibration:** 1980-01 to
1995-12 (16 years, 192 values) · **Validation:** 1996-01 to 2003-12 (8 years, 96 values): the observations of the
objectives as loaded, cut to the period the setup simulates, then split; the values are those not missing, as each trial
counts them; with several windows, one **Validation k** for each. Objectives whose observations split differently get a
line each. It warns when the validation window is longer than the calibration window (*is this the right way round?*:
the dates given are those of the validation window) and when values straddle an end of the window (they are in neither);
it stops Create only and Run when a window would have no values, and says to extend the period (tab 1) or move the
window when it lies outside the period simulated. The same line is repeated in the messages of Create only, Run
calibration and Use as template, and in the description of a calibration chosen under Calibrations.

**Observational model** (a switch, off at first) compares the data with the cases a trial's model would have had
reported, not with its cases:

- Reported cases are drawn from a negative binomial around ρ̄ × the model's monthly cases, counted in the model's own
  population (each day, the new cases per person of each cell × its agents × its humans per agent, which growth
  changes), with dispersion k. Each draw is then made per person as the data are (÷ the data's population N of each
  month) and processed exactly as the data (the objective's steps, its windows).
- **ρ̄** (the average share of the cases reported, 0.05–1 at first) and **k** (how much that share varies from month to
  month, a coefficient of variation 1/√k; 0.5–50 at first) are calibrated with the rest, log-uniform.
- Each trial draws **Draws per trial** reported series (500 by default, at least 20). With several seeds per trial, each
  seed gets its share of the draws around its own cases and the draws are pooled, so the band holds the model's own
  randomness as well as the reporting; with one seed it holds the reporting only.
- An objective with the metric **CRPS** scores the draws against the data directly; the other metrics compare the data
  with their median, month by month.
- It needs the outputs **Agents per cell** and **Humans per agent**: turning the switch on ticks them in tab 2 (press
  **Apply parameters & outputs** there), and while it is on, Create only, Run and Apply refuse outputs without them. The
  objectives need the observations as loaded with a column N; Create only and Run say which lack it, and refuse CRPS
  with the switch off. It is refused with vector ecology only.
- The band is a lower bound on the uncertainty: the months are drawn independently, so a reporting error that persists
  for years would widen it.

**Temperature offsets**, **one per cell** or **one per region** (the cells in each box of a size you give, e.g. 0.5°,
with edges on multiples of it: the cells of a coarser grid, as when finer driving files were made from coarser ones):

- The cells of a region share its offset and keep their differences; its mean is that of its cells weighted by their
  people (where people live). At most 20 cells or regions are calibrated, of a setup of at most 5,000 simulated cells.
- A map shows the cells in the colour of their region, numbered as in the table, grey if not ticked, with a
  **Shapefile** switch when the applied setup has one. The table lists the cells or regions with their mean temperature
  over the setup period and their people, from the coolest to the warmest.
- The switch is on at first, with dT₁ from −3 to +3 °C. The cells ticked are shifted: with one, by dT₁ only; with more,
  the first by dT₁ and each next one by a gap above the one before (the gap range is asked for then, 0 to 5 °C at
  first), so the order of their temperatures is kept in every trial. **Keep the order of the cells** (or regions), on at
  first, can be turned off: each offset is then sampled on its own within the range of dT₁, so their order can change,
  to explore combinations the order rules out. A box under the ranges writes how each day's temperature is made. Cells
  not ticked keep the temperatures of the file. Each trial writes its own temperature file.
- **Temperature trend** (off at first): one warming rate, dT_trend in °C per decade (at first −0.5 to +1.5), added to
  the offset of every cell or region ticked, times the decades from the middle of the period (where it is 0). It tilts
  the temperature series without changing their means over the period, so the gaps and the order mean what they did; the
  first trial has none (if its range holds 0). The Pareto table then has a column **Trend [°C/decade]**.

**Model parameters**, by group as on the Parameters tab: tick a parameter to calibrate it, sampled uniformly or
log-uniformly (for ranges over orders of magnitude) within a range in the units of its slider, at first the range of the
slider; those not ticked keep their slider value. They can be calibrated with the offsets, or alone.

**Optuna**: the sampler, with a link to its documentation:

====================================== ===========================================================================
Sampler                                When
====================================== ===========================================================================
TPE (Tree-structured Parzen Estimator) the default: multivariate, with a constant liar for trials run side by side
Random                                 every trial drawn independently, as a reference
NSGA-II                                genetic, for several objectives
====================================== ===========================================================================

Then the number of trials (100 at first) and of start-up trials drawn at random (10 at first). With TPE, fewer start-up
trials than runs at the same time are warned of: the sampler would suggest trials while almost none have ended.

**Runs**: seeds per trial (1 at first, from the seed of tab 1 up; the objectives then compare the median of the seeds,
each processed), threads per run (at first those of the setup; kept with the calibration, as results depend on them),
runs at the same time (at first as many as fit in the cores; labelled **this computer**: not kept with the calibration,
a job on a cluster takes those of its Cluster settings), and a name. The runs write the outputs applied in tab 2,
nothing more: the card refuses to start until those the objectives need are among them, and says what else is not
written: without New symptomatic cases the regime of each trial is not measured; without Vector density, Infective
vector density or Pond fraction, the drivers of a trial cannot show them. The settings **kept with the calibration**
(and so used wherever it runs) are labelled so.

Running a calibration
^^^^^^^^^^^^^^^^^^^^^

- **Run calibration** creates it and runs it here, showing the progress; **Cancel** stops it. **Create only** makes it
  without running it and chooses it under Calibrations: run it with **Resume here**, send it to a cluster (*On a cluster
  (LEONARDO, CINECA)*), or run it with ``mobile calibrate`` (*The command line*).
- **The model is built once**, by the first run, into the calibration's ``bin/``, and every other run uses it.
- **Resume here**, under Calibrations, goes on with a calibration on this computer, also in a new GUI and after the GUI
  was closed or crashed: it is then listed as **interrupted** (recorded as running, but no process runs it any more). A
  calibration runs in one process at a time: Resume refuses one that another GUI or script is running. The model runs of
  a GUI that was closed or crashed go on without it, on its cores and writing in their trial folders: resumed, a
  calibration first stops those still running on this computer (each run folder holds a ``run.pid`` file naming its
  processes while they run). A resumed calibration keeps its threads per run, and runs as many at a time as fit in the
  cores with them.
- **Where transmission dies out.** A seed *dies out* when the objectives' outputs have no positive value in the last 365
  days of its run. A trial is **infeasible** when every seed died out, or a model series did not vary (no cases, so e.g.
  a correlation is not defined). It does not fail: it completes, kept out of the Pareto front and of the best, drawn as
  grey rings in the plot of the objectives. How far it is from persisting is given to Optuna with it (the share of the
  run after the last case, the mean over the seeds: just above 0 if it died out at the very end, 1 if there were no
  cases at all), so the sampler learns where the boundary between dying out and persisting is and searches along it,
  instead of losing those trials. Its objectives get the values of a series that does not vary (correlation 0, the
  relative RMSE of a constant series). Every trial records when its last case was, in each seed. A seed that died out in
  a trial whose other seeds persist is still scored (with the observational model, through its draws).
- **Failures.** A failed run is tried once more before its trial fails; a trial that fails is made up for by another,
  until as many trials have **completed** as asked for. The calibration stops if its first 3 trials all fail, or more
  than one in ten of the trials asked for (at least 3); at once if the disk or the quota is full (a trial's files could
  not be written: every trial after it would fail alike); and on an error not expected. The card then shows the end of
  the log of a run, or the error (in a job, its log). Trials left running by a process that ended (the GUI closed, a job
  killed) are not counted as failures.
- **Status.** The process running a calibration writes ``status.json`` in its folder at least every minute: a
  calibration run by another process, on this computer or another, is shown as running ("by another process: job 123 on
  lrdn0042, last heard of 40 s ago, 17 of 100 trials completed") and drawn again as it goes on. On another computer it
  counts as running while Slurm lists its job, or, where Slurm cannot be asked, while its status is less than 5 minutes
  old. The number of trials completed, in the list of calibrations, is counted in its study, so it follows a job on a
  cluster at each Refresh.
- **Disk.** Only the trials of the Pareto front keep their model output (``seed_<seed>/output/``, ``run.log``) and their
  temperature (``t2m.nc``), which their drivers are drawn from: once a trial is scored and off the front, or drops off
  it later, they are deleted (a Kericho trial of 0.1° cells: 6 MB before, 0.3 MB after), here and in a job on a cluster
  alike. Every trial keeps the series it compared, so its plots can always be drawn. A trial without its series is left
  whole, as are failed trials.

Following a calibration
^^^^^^^^^^^^^^^^^^^^^^^

The calibration running, or the one chosen under Calibrations, is drawn below the card. While it runs these are read
again every few seconds, but a plot is drawn again only when what it shows changes, and the menus keep the choice made:
a zoom or a choice is not undone by the next reading.

- **The objectives, trial by trial**, with the best so far. **Log scale** under it puts an objective's panel on a log
  scale, offered for those whose values are all above 0. Infeasible trials are grey rings.
- **The Pareto table**, in a panel that folds (click its title), one row per trial of the front, with the columns:
  Trial; Distance to the ideal; each objective; with validation windows, each objective's score on each window (in
  grey); for each cell or region, its offset and the mean temperature it gives (e.g. "+0.80 → 21.35 °C"); the trend;
  each model parameter calibrated; with the observational model, their ρ̄ and k and, per objective and part, their
  **coverage**: the share of the data within the band of the middle 95 % of the reported series (about 95 % for a model
  consistent with the data). With one objective the front is the best trial, so the table has one row (more only for
  ties). Click a column title to sort by it, again for the other way (▼ high to low, ▲ low to high; an objective sorts
  best first at the first click; trials without a value last). It is sorted at first by the distance to the ideal point,
  closest first (each objective scaled from its best value on the front, 0, to its worst, 1; then the distance over all
  of them: 0 is a trial best on all). The first 10 are shown, **Show all** for the rest. The table is sent again only
  when what it shows changes (a trial joining or leaving the front), so its scroll stays where it is between new trials.
  Under it, lines count the trials where transmission died out and those beyond each limit.
- **A trial of the front**, in a box of its own: the trial chosen against the data of an objective or a pinned view (the
  model scaled to the mean of the data), with its **Possible drivers** (rainfall, temperature, vector densities, pond
  fraction, as in *Model and data*). With the observational model the model is drawn as the median of its reported
  series, not scaled, with the band of the middle 95 % of them shaded (whiskers on bars for a climatology), and the
  title gives its ρ̄, k and coverage; an objective that is not a dated series, e.g. a climatology, is drawn for the
  calibration window only, as scored.
- **Where the calibration started**, below it, in a box of its own: its first trial, with no temperature offset (when
  the ranges allow it), with its Possible drivers.
- With validation windows, semi-transparent bars along the top of these plots mark the calibration window (green) and
  each validation window (purple), and their titles give the trial's validation scores on each, and in a second line the
  values each part really compared, e.g. **Compared:** calibration 127 months (1982-06 to 1997-12) · validation 1: 60
  months (1989-01 to 1993-12) · validation 2: 23 months (1998-01 to 1999-11): a filter's cut ends are not among them, so
  a part may start or end inside its bar.

Results figures
^^^^^^^^^^^^^^^

**Results**, for the calibration running or chosen: a figure chosen from a menu, of the objective chosen where the
figure is of one, with what it shows and a link to Optuna's documentation.

+-----------------------------------------------+----------------------------------------------------------------------+
| Figure                                        | What it shows                                                        |
+===============================================+======================================================================+
| Distributions of the calibrated values        | each offset and model parameter (log-uniform ones on a log scale)    |
|                                               | over all the trials (grey), the best tenth by the objective (blue)   |
|                                               | and the Pareto front (red): a narrow spread of the best means the    |
|                                               | data tell the value well; a wide one, that they hardly do            |
+-----------------------------------------------+----------------------------------------------------------------------+
| Pareto front                                  | each trial by its objectives (two or three, the first ones)          |
+-----------------------------------------------+----------------------------------------------------------------------+
| Parameter importances                         | how much each sampled value matters for the objective (PED-ANOVA,    |
|                                               | turned for objectives that are maximised); they add up to 1          |
+-----------------------------------------------+----------------------------------------------------------------------+
| Slice                                         | the objective against each sampled value, trial by trial, coloured   |
|                                               | by trial number (later trials show where the sampler converges).     |
|                                               | **Log scale** puts the objective (y) on a log scale, to tell the     |
|                                               | best trials apart when a few poor ones stretch the axis; values at   |
|                                               | or below 0 (e.g. a correlation) cannot be drawn there, and a note    |
|                                               | says how many are left out                                           |
+-----------------------------------------------+----------------------------------------------------------------------+
| Parallel coordinates                          | each trial a line across the sampled values, coloured by its         |
|                                               | objective                                                            |
+-----------------------------------------------+----------------------------------------------------------------------+
| Contour                                       | the objective over each pair of sampled values, interpolated between |
|                                               | the trials                                                           |
+-----------------------------------------------+----------------------------------------------------------------------+
| Rank                                          | each pair of sampled values, the trials coloured by the rank of      |
|                                               | their objective                                                      |
+-----------------------------------------------+----------------------------------------------------------------------+
| Empirical distribution (EDF)                  | the share of the trials with at most each value of the objective     |
+-----------------------------------------------+----------------------------------------------------------------------+
| Timeline                                      | when each trial ran, how long, and how it ended (completed, failed)  |
+-----------------------------------------------+----------------------------------------------------------------------+
| Epidemic or endemic: year-to-year variability | each calibrated value against the coefficient of variation of the    |
|                                               | yearly cases of the trial (each full calendar year, the median over  |
|                                               | its seeds): low when endemic, high when outbreak years alternate     |
|                                               | with quiet ones                                                      |
+-----------------------------------------------+----------------------------------------------------------------------+
| Epidemic or endemic: fade-out                 | each calibrated value against the share of the months of the trial   |
|                                               | with no new case: 0 when transmission never stops                    |
+-----------------------------------------------+----------------------------------------------------------------------+
| Epidemic or endemic, by pairs                 | the trials over each pair of calibrated values (the first five),     |
|                                               | coloured by their fade-out share                                     |
+-----------------------------------------------+----------------------------------------------------------------------+

The three *Epidemic or endemic* figures place the trials between the two regimes by measures that do not depend on the
number of cases or the site, from the new cases of each run; trials where transmission died out are in red. The measures
are recorded with every trial, not optimised: no regime is imposed on the calibration. They need New symptomatic cases
written. Optuna's figures include the trials where transmission died out, with the values a series that does not vary
scores (correlation 0, the relative RMSE of a constant series), and say so.

Optuna's figures show what it samples: dT₁ and the gaps (and dT_trend); the offsets of the cells follow from them.

On a cluster (LEONARDO, CINECA)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

**Run on LEONARDO (CINECA)**, under Calibrations, a Slurm cluster, for the calibration chosen there:

- **Send** copies its folder to the cluster (into the folder there of the Cluster settings), with the driving files and
  the observations it uses, its paths made relative to it, and its age structure (compute nodes have no internet); its
  observations are listed and copied only once you tick that they may be.
- **Submit job** writes a batch script there and submits it: one node, ``mobile calibrate`` with as many runs at a time
  as fit in the CPUs with the calibration's threads per run; a job submitted while another is listed waits for it
  (``--dependency=afterany``). Close the GUI if you like.
- **Refresh** copies back the status, a snapshot of the study, the series each trial compared and the job logs (never
  the model output), and asks Slurm about the jobs: the views then show it as for a calibration run here, with the end
  of the log of the last job.
- **Stop job** asks a running job to stop as at its time limit (resumable: submit again), or cancels a queued one.

While a calibration is on a cluster, the copy here only shows it: it is not run here. Every action uses
``ssh -o BatchMode=yes <host>``: log in first (e.g. CINECA's certificate of the day), or it says so at once.

The **Cluster settings** (host, folder there, MoBILE there, setup lines, account, partition, QOS, time limit, CPUs,
whole node, runs at the same time, a guess of how long a trial takes) each have an ⓘ and what to put (the account and
the folder there are your own, empty at first); they are kept for the next session (``~/.config/mobile/cluster.json``).
**Check**, under *Cluster information*, reads in one ssh call, with read-only commands, the budgets, projects, QOS and
partitions with their limits, your jobs and how busy the nodes are (about a minute); the Account, Partition and QOS are
then chosen from what it found. Under the buttons, a line says what a job of these settings costs at most (CPUs × time
limit, in core-hours; a whole node is billed with ``--exclusive``). After a Check, under the **Account**: when the
project chosen ends within a week, has ended, or has not started (by saldo's dates), a line says so, with a button for
each other project of yours still running (e.g. "Use iscrc_malagic (66,000 core-hours left, to 23 Aug 2027)") that
chooses it. Under the **Folder there**: when its path names another of your projects than the Account (its work area), a
line says to move it to the Account's work area once that exists; a calibration already sent keeps refreshing from the
folder it was sent to (its own ``cluster.json``). In the Cluster information, the project chosen is marked "(the Account
chosen)", and Slurm's name of a project is followed by CINECA's where they differ (iscrc_malagic (IscrC_MALAGIC)).
Defaults: CINECA LEONARDO, the DCGP partition, a whole node of 112 cores for 6 hours, runs at the same time from the
CPUs and the calibration's threads per run. On such a node, 16 runs × 7 threads per run did best for Senegal 1998–2003
(9.85 M agents); other setups may differ.

Use as template
^^^^^^^^^^^^^^^

**Use as template**, under Calibrations, fills the card and the objectives from the calibration chosen, for a new one:
its objectives (those whose observations are still where they were), its views and limits, what it calibrates and the
ranges (its cells or regions found again on the setup now), the validation windows, the observational model, the
sampler, trials, start-up trials, seeds (the first one in tab 1) and threads per run, and a new name (e.g. look_2).
Change what you like, then Create only or Run calibration; the calibration chosen is not changed.

It also fills the other tabs, for you to apply: its setup in the boxes of tab 1 (the dot turns amber if it differs from
the setup applied: press Apply setup), its fixed parameters on the sliders and the outputs its objectives need, the
others off (tab 2 turns amber: press Apply parameters & outputs), and HA for its number of agents (at once if its grid
is that of the setup applied, else when its setup is applied). Until then the box Setup applied, in the steps column,
says to apply it. The message says what it filled and what it could not (e.g. a driving file moved since).

Reference
---------

The command line
~~~~~~~~~~~~~~~~

``mobile help`` prints all of this. Run every command from a folder outside the MoBILE repository.

+--------------------------------------------------------------------------------------+----------------------------------------------------------+
| Command                                                                              | What it does                                             |
+======================================================================================+==========================================================+
| ``mobile gui [config.yaml] [--port N] [--no-browser]``                               | opens the GUI (alias ``mobile app``)                     |
+--------------------------------------------------------------------------------------+----------------------------------------------------------+
| ``mobile run [config.yaml] [--set NAME=VALUE …] [--run NAME=VALUE …] [--name NAME]`` | runs the model once, without the GUI; ``--set`` changes  |
|                                                                                      | a parameter of ``&CONST`` (in the units of the model),   |
|                                                                                      | ``--run`` a run setting (e.g. ``seed=1``)                |
+--------------------------------------------------------------------------------------+----------------------------------------------------------+
| ``mobile example FILE``                                                              | writes a copy of the bundled example configuration       |
+--------------------------------------------------------------------------------------+----------------------------------------------------------+
| ``mobile calibrate FOLDER [options]``                                                | runs or continues a calibration made in the GUI, e.g. in |
|                                                                                      | a batch job                                              |
+--------------------------------------------------------------------------------------+----------------------------------------------------------+
| ``mobile help``                                                                      | the help text                                            |
+--------------------------------------------------------------------------------------+----------------------------------------------------------+

``mobile calibrate`` prints one line per trial and a summary at the end. Its options:

- ``--parallel N``: runs at the same time (default: the cores this process may use, divided by the threads per run).
- ``--end-time 2026-11-12T08:00``: start no trial that cannot end 2 minutes before then (default: the end of the Slurm
  job, from ``SLURM_JOB_END_TIME``), judged by how long trials take.
- ``--trial-minutes M``: how long a trial takes, a guess used until 10 have completed.
- ``--mobile PATH``: the MoBILE clone (default: that of the calibration if it exists, else ``$MOBILE``).
- ``--trials N``: first raise the number of trials to N, e.g. to continue one that has finished (not below those
  completed; refused while it runs).

It exits 0 when done, 3 when stopped before the deadline or by SIGTERM/Ctrl+C (run it again to go on), 1 on failures or
errors. In a job script, start it with ``exec`` so that it gets the signal. It needs the compilers only to build the
model, not once the model is in the folder (``bin/mobile.out``).

From Python, ``import mobile`` gives ``Config``, ``Runner``, ``load_run``, ``load_seed_band``, ``list_runs`` and
``help()``; ``mobile help`` shows how to run the model and analyse a sensitivity analysis again.

Configuration files
~~~~~~~~~~~~~~~~~~~

A configuration file is YAML with only these keys; parameters, outputs and sliders are set in the GUI (or with
``mobile run --set``), not here. Environment variables (``$MOBILE``) and ``~`` are expanded; input paths are relative to
the file, ``runs_dir`` to the folder the command is run from.

.. code:: yaml

   runs_dir: runs                    # the results folder
   project: MoBILE example           # a name
   mobile: /path/to/MoBILE           # optional: else $MOBILE

   region: {north: 14.6, west: -17.2, south: 14.0, east: -16.4}   # optional; a point has north = south and west = east
   period: {start: 2012-01-01, end: 2012-12-31}                   # optional; else all the driving data

   run:
     disID: 1           # 0: cholera, 1: malaria
     mob: 0             # mobility, not functional yet
     nstep: 365         # days; 0 = the length of the driving fields (a period overrides it)
     spin_up: 1         # 0: none, 1: to equilibrium
     nagent: 1000000
     seed: 12345
     threads: 4         # results depend on this
     vecID: 0           # optional: the vector species (0 An. gambiae, 1 An. funestus, 2 An. sacharovi, 10/11 Aedes)
     ecology: 0         # optional: 1 for vector ecology only

   inputs:
     rain_file: $MOBILE/utils/test_run/rain.nc
     temp_file: $MOBILE/utils/test_run/t2m.nc
     pop_file: $MOBILE/utils/test_run/pop.nc
     # optional: mortality_file, birthrate_file, mortality_time_file, imm_forcing (a path or NONE),
     #           counterfactual (0 or 1), growth (the annual factor, e.g. 1.0213; 0 = off)

   age_structure: {country: SEN}     # WorldPop: country, and optionally product (Global2000_2020 or R2025A) and year
   shapes: {file: districts.shp, name: NAME, merge: null}         # optional, for the maps only

Any other key is refused, with the list of those allowed. The GUI writes the same keys into ``last_setup.json``, each
run's ``run.json`` and each calibration's record.

What the GUI leaves on disk
~~~~~~~~~~~~~~~~~~~~~~~~~~~

**A run**: ``<results folder>/<name or date-id>/`` holds ``output/output.nc`` (the results),
``age_structure/cumm_age.txt`` (the age file the model reads; none with vector ecology only), ``run.log``, ``run.json``
(the record of the run: the setup, the parameters, the MoBILE commit and whether it had local changes, the checksum of
the model binary, the age structure used), ``params.txt`` (the ``&CONST`` it ran with) and the filled-in
``run_MOBILE.sh``. A run on a region or a period also holds ``inputs/``, the driving files cut to it, which
``run_MOBILE.sh`` reads. To repeat a run by hand, run ``bash run_MOBILE.sh`` in a copy of that folder.

**A seed band**: ``<results folder>/seed_band_<date-id>/`` (or the run name given) with ``seed_band.json``,
``bin/mobile.out`` and a run folder ``seed_<seed>/`` for each seed.

**A sensitivity analysis**: ``<results folder>/sensitivity/<name or date-id>/``, apart from single runs:

==================================== ===============================================================================
Path                                 Holds
==================================== ===============================================================================
``sa.json``                          what was sampled and how, the setup, the model's checksum, how far the runs got
``samples.txt``                      the parameter values, one row per sample
``inputs/``                          the driving files cut once for all the runs, with a region or a period
``bin/mobile.out``                   the model, built by the first run
``runs/seed_<seed>/sample_<index>/`` one run folder per sample and seed, as above
``metrics/``                         what was read from the runs for each way of analysing them
==================================== ===============================================================================

**A calibration**: ``<results folder>/calibration/<name>/``:

+---------------------------+------------------------------------------------------------------------------------------+
| Path                      | Holds                                                                                    |
+===========================+==========================================================================================+
| ``calibration.json``      | the record: the setup, the fixed parameters and outputs, what is calibrated and the      |
|                           | ranges, the objectives and views (with their observations and steps), the validation     |
|                           | windows, the observational model, the seeds, the sampler, the number of trials, its      |
|                           | status and counts                                                                        |
+---------------------------+------------------------------------------------------------------------------------------+
| ``optuna.db``             | the Optuna study (SQLite): every trial, its values and objectives; a calibration resumes |
|                           | from it                                                                                  |
+---------------------------+------------------------------------------------------------------------------------------+
| ``optuna.snapshot.db``    | a consistent copy of the study, written with the status, that can be copied while the    |
|                           | trials go on                                                                             |
+---------------------------+------------------------------------------------------------------------------------------+
| ``status.json``           | written by the process running it, at least every minute: whether it runs, where (host,  |
|                           | process, Slurm job), how far                                                             |
+---------------------------+------------------------------------------------------------------------------------------+
| ``running.lock``          | held by the process running it (released by the system when the process ends)            |
+---------------------------+------------------------------------------------------------------------------------------+
| ``cluster.json``          | for a calibration sent to a cluster: where, its jobs, and what the last refresh saw      |
+---------------------------+------------------------------------------------------------------------------------------+
| ``inputs/``               | the driving files cut to the region and period of the setup, once for all the trials     |
+---------------------------+------------------------------------------------------------------------------------------+
| ``bin/mobile.out``        | the model, built by the first run                                                        |
+---------------------------+------------------------------------------------------------------------------------------+
| ``trials/trial_<nnnnn>/`` | one folder per trial (five digits, e.g. ``trial_00042``): ``t2m.nc`` (its temperature,   |
|                           | if offset; front trials only), ``seed_<seed>/`` (a run folder per seed; output kept for  |
|                           | front trials only) and ``series/`` (the model and observations of each objective and     |
|                           | view as compared, for each part of the period)                                           |
+---------------------------+------------------------------------------------------------------------------------------+
| ``logs/``                 | the logs of the cluster jobs, copied back by Refresh                                     |
+---------------------------+------------------------------------------------------------------------------------------+

The observations saved for calibrations are in ``<results folder>/calibration/data/``.

**Settings and caches**, outside the results folder:

+--------------------------------------+-------------------------------------------------------------------------------+
| Path                                 | Holds                                                                         |
+======================================+===============================================================================+
| ``~/.config/mobile/last_setup.json`` | the settings of the last session (the folder can be moved with                |
|                                      | ``MOBILE_CONFIG_DIR``)                                                        |
+--------------------------------------+-------------------------------------------------------------------------------+
| ``~/.config/mobile/worldpop/``       | the age structures analysed from WorldPop, a few kilobytes each               |
+--------------------------------------+-------------------------------------------------------------------------------+
| ``~/.config/mobile/cluster.json``    | the Cluster settings last used                                                |
+--------------------------------------+-------------------------------------------------------------------------------+
| ``~/.cache/mobile/``                 | the map background and the relief, downloaded once                            |
+--------------------------------------+-------------------------------------------------------------------------------+

Good to know
~~~~~~~~~~~~

- A run compiles the model, then simulates: the example takes minutes, large grids hours.
- ``mobile.sh`` modifies the shared ``src/`` while it compiles, so runs from the same MoBILE source tree compile one at
  a time; once compiled, the runs of an analysis, a seed band or a calibration go on side by side.
- With spin-up (``spin_up: 1``), the model needs at least 365 simulated days to build its spin-up climatology.
- Results depend on the seed and on the number of threads. Keep both fixed to compare runs.
- Paths the model reads are limited to 200 characters (a namelist read truncates longer ones silently): the GUI refuses
  longer ones, and a calibration folder leaves room for its trials' paths.
- Mobility is not functional in the model yet.

Troubleshooting
~~~~~~~~~~~~~~~

- *Not found, but needed to compile MoBILE*: install ``gfortran``, ``make`` and netCDF-Fortran (``nf-config``,
  ``nc-config``).
- *``ld: library 'System' not found``* at the end of the compilation, on a Mac: no library is missing. gfortran looks
  for the macOS SDK named after the macOS version (``MacOSX27.sdk``), and the Command Line Tools may not have it yet
  when macOS is newer (check with ``ls /Library/Developer/CommandLineTools/SDKs``). The GUI and ``mobile run`` give the
  SDK that is installed (``xcrun --show-sdk-path``) to the run, unless ``SDKROOT`` is set. To run ``mobile.sh`` or
  ``run_MOBILE.sh`` by hand, set it yourself: ``export SDKROOT=$(xcrun --show-sdk-path)``. Updating the Command Line
  Tools in System Settings, Software Update (or ``xcode-select --install`` if they are not installed) also helps.
- *runs_dir cannot be inside the MoBILE repository*: you started the GUI inside the repository. Leave it and start again
  from another folder, or choose a results folder outside it in the Setup tab.
- *MoBILE location unknown*: ``export MOBILE=/path/to/MoBILE`` in the terminal you start ``mobile gui`` from.
- *inputs: unknown [...]* when loading a configuration: a key the GUI does not take, e.g. ``const``, ``area_file`` or
  ``age_file`` from an old configuration. Remove it: the parameters are set in the GUI, the cell areas come from the
  population file, and the age structure from WorldPop (``age_structure: {country: SEN}``).
- *run_MOBILE.sh: expected one line setting …*: the MoBILE clone's ``utils/run_MOBILE.sh`` lacks a line the GUI sets
  (e.g. ``growth=``, ``vectorID=``, ``ecology=``, ``prebuilt=``). Update the clone.
- *The run failed*: the end of its log is shown in the page, the whole log is ``<results folder>/<run>/run.log``.
- *Analysis stopped: its first 3 runs all failed twice*: the end of the log of one is shown; the logs are in
  ``runs/seed_<seed>/sample_<index>/run.log`` of the analysis folder. Common causes: HA below 1 (*More agents than
  people*).
- *A calibration or analysis from an earlier version does not open or resume*: older formats are not read (see *Ideas
  the GUI is built on*). Make it again; Use as template works only on calibrations the current GUI reads.
- *Terrain could not be downloaded*: check the connection and turn the switch on again.
