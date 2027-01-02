<p align="center">
  <img src="documentation/logo/pestpp_logo_banner.png" alt="PEST++ logo" width="600">
</p>



# PEST++

## a Software Suite for Parameter Estimation, Uncertainty Analysis, Management Optimization and Sensitivity Analysis

PEST++ is a software suite aimed at supporting complex numerical models in the decision-support context.  Much focus has been devoted to supporting environmental models (groundwater, surface water, etc) but these tools are readily applicable to any computer model.

<br>

Master branch:  [![master branch](https://github.com/pestpp/pestpp/actions/workflows/ci.yml/badge.svg?branch=master)](https://github.com/pestpp/pestpp/actions/workflows/ci.yml?query=branch%3Amaster)

Develop branch:  [![develop](https://github.com/pestpp/pestpp/actions/workflows/ci.yml/badge.svg?branch=develop)](https://github.com/pestpp/pestpp/actions/workflows/ci.yml?query=branch%3Adevelop)

<br>


## Links to latest binaries

Pre-compiled binaries for windows, linux and mac are available as a github release:

[https://github.com/pestpp/pestpp/releases](https://github.com/pestpp/pestpp/releases)

<br>

## Installing with pip

PEST++ can also be installed from PyPI:

```
pip install pestpp
```

This installs the command line programs (``pestpp-glm``, ``pestpp-ies``, ``pestpp-opt``, ``pestpp-sen``, ``pestpp-swp``, ``pestpp-mou``, ``pestpp-sqp``, ``pestpp-da`` and ``pestpp-appl``) on your PATH, along with the python API (``import pestpp``). Wheels are built for windows (64-bit), linux (x86_64, glibc 2.28 or newer) and mac (apple silicon, macOS 14 or newer). The package needs python 3.9 or newer, and installs numpy, pandas and pyemu with it. See [python/README.md](python/README.md) for the python API.

<br>

## Documentation

The PEST++ user's manual is available two ways:

* as markdown in this repository: [documentation/pestpp_users_manual.md](documentation/pestpp_users_manual.md)
* on Read the Docs, which also includes the C++ API reference: [https://pestpp.readthedocs.io](https://pestpp.readthedocs.io)

<br>

## What's new in version 6

### Major changes and additions

* ``pestpp-sqp``: sequential quadratic programming for constrained single-objective optimisation, with gradients estimated from an ensemble, BFGS or SR1 Hessian updates, a filter that balances the objective against constraint violation, a line search or trust region step, and chance constraints. See chapter 14 of the user's manual and Macasieb, R.Q., and others, in review, An open-source ensemble-based sequential quadratic programming package for high-dimensional, non-linear, constrained optimization under uncertainty: Environmental Modelling & Software.
* ``pestpp-ies``: the ensemble information form (EnIF, experimental), an alternative to the standard ensemble solve that works with the prior parameter precision matrix (the inverse of the covariance, which can be sparse - from a graph of which parameters are connected, a precision file, or the prior parameter covariance) and a linear parameter-to-observation map, optionally estimated by sparse (L1) regression. Turned on with ``ies_use_enif(true)``; see the ``ies_enif_*`` options. The method is described in Lunde, B.Å.S., 2025, An Ensemble Information Filter: Learning and Encoding Sparse Structures in Ensemble Kalman Methods, arXiv:2501.09016, [https://arxiv.org/abs/2501.09016](https://arxiv.org/abs/2501.09016).
* ``pestpp-ies``: structural noise during reinflation (experimental). The part of the residuals the model cannot remove can be added as extra noise on the observation targets (``ies_reinflate_structnoise_frac``), and optionally used to lower the weights (``ies_structnoise_deweight``). Also new for reinflation: ``ies_reinflate_solver`` and ``ies_reinflate_multimodal_alpha`` choose the solver (ies, esmda or enif) and the multimodal setting for each reinflation cycle.
* ``pestpp-glm``: L1 (sparse) regularisation by iteratively reweighted least squares (IRLS, experimental), through ``glm_irls_eps``, ``glm_irls_max_dev`` and ``glm_irls_start_iter``.
* ``pestpp-glm``: ``glm_normal_form(jacobi)``, Marquardt's own scaling, where each parameter is damped in proportion to its sensitivity. Most useful when parameter units or sensitivities span many orders of magnitude.
* ``pestpp-mou``: robust optimisation as an alternative to chance constraints (``opt_use_robust``). Each population member is paired with its own realisation of the uncertain parameters.
* ``pestpp-appl``: a new program run from the forward run script that applies the multiplier files set up by pyemu's ``PstFrom`` to the model input files, a compiled equivalent of ``pyemu.helpers.apply_list_and_array_pars()``. See section 5.6 of the user's manual.
* The C API and python bindings (``pestpp-api`` library plus ``python/pestpp.py``) for running pestpp-ies, -da, -glm, -mou, -sqp and -opt from python, in process. This is a 0.x preview; see [python/README.md](python/README.md). Example notebooks in the [examples](examples) folder show how to use it, including [pestpp_api_demo.ipynb](examples/pestpp_api_demo.ipynb), [pestpp_mou_demo.ipynb](examples/pestpp_mou_demo.ipynb), [pestpp_staged_ies_demo.ipynb](examples/pestpp_staged_ies_demo.ipynb), [pestpp_structnoise_demo.ipynb](examples/pestpp_structnoise_demo.ipynb), [pestpp_progress_demo.ipynb](examples/pestpp_progress_demo.ipynb) and [samoo_api_demo.ipynb](examples/samoo_api_demo.ipynb).
* Network security for parallel runs: ``panther_secret`` makes the manager and agents prove they share a secret and signs every message between them. See [Network Security](#network-security) below.
* Model run preemption: the manager can ask agents for partial results while a run is going and end runs early that have already violated an inequality observation (``request_partial_obs_interval``, ``panther_worker_partial_obs_command``, ``panther_worker_status_file``).

### Minor changes and additions

* ``svd_pack`` now defaults to ``bdcsvd`` (Eigen's divide-and-conquer SVD) instead of ``redsvd``. It gives the same exact decomposition as ``eigen`` but is much faster on large matrices.
* ``pestpp-ies``: ``ies_localizer_combine_common`` merges parameters that share the same set of observations in a localisation matrix into one local solve, instead of repeating the same factorisation for each one.
* ``pestpp-ies``: a new way to choose the subset of realisations used to test upgrades, ``ies_subset_how(strat_random)``, and a fix to how ``ies_subset_how(phi_based)`` picks them.
* ``pestpp-glm``: ``reg_use_achievable_target`` lets the measurement objective function target be relaxed for an iteration when it has stalled and FRACPHIM is setting the target.
* ``pestpp-mou``: ``opt_chance_share_dv_weight`` controls how members that were not in the last stack evaluation pick which stacks to share.
* ``panther_agent_max_failed_run_delta``, which stops sending runs to the agents on a host that fails far more runs than the other hosts (for the rest of that batch of runs), is now off by default.
* A Gaussian process regression (GPR) engine, a C++ port of the laGPy library: full and local approximate GPs (laGP), a choice of kernels (squared exponential, exponential, Matern 3/2 and 5/2), maximum likelihood fitting of the lengthscale and nugget, and predictive means and variances. It is available through the C API and python bindings; see [examples/gpr_library_demo.ipynb](examples/gpr_library_demo.ipynb).
* Faster processing of model run results on the manager, which matters most for problems with millions of observations.
* Compiling now needs a C++17 compiler (it was C++11).

### Removed

* ``pestpp-glm``: SVD-assist (super parameters formed internally) has been removed. Its options (``n_iter_base``, ``n_iter_super``, ``max_n_super``, ``super_eigthresh``, ``super_relparmax``, ``max_super_frz_iter``, ``glm_rebase_super``) are still read so old control files work, but are reported as deprecated and ignored. Use the PEST utilities for SVD-assist, or pestpp-ies for dimension reduction.
* ``pestpp-glm``: the differential evolution global optimiser has been removed. ``global_opt``, ``moea_name`` and the ``de_*`` options now stop with a message pointing to pestpp-mou, which has a maintained DE generator.
* ``pestpp-ies``: covariance localisation (``ies_loc_type(covariance)``) is deprecated and falls back to local analysis with a warning.
* ``pestpp-sqp``: ``sqp_risk`` has been retired; use ``opt_risk`` for chance constraints or ``opt_use_robust(true)`` for robust optimisation.
* ``pestpp-mou`` options removed: ``mou_hypervolume_extreme``, ``mou_infill_size``, ``mou_outer_repo_obs_file``, ``mou_pso_omega``, ``mou_resample_command`` and ``mou_resample_every``.

<br>

## Official report

The latest official report documenting PEST++ is available from the USGS:

[https://pubs.er.usgs.gov/publication/tm7C26](https://pubs.er.usgs.gov/publication/tm7C26)

##### Suggested Citation:

White, J.T., Hunt, R.J., Fienen, M.N., and Doherty, J.E., 2020, Approaches to Highly Parameterized Inversion: PEST++ Version 5, a Software Suite for Parameter Estimation, Uncertainty Analysis, Management Optimization and Sensitivity Analysis: U.S. Geological Survey Techniques and Methods 7C26, 52 p., [https://doi.org/10.3133/tm7C26](https://doi.org/10.3133/tm7C26).

<br>

## Compiling
PEST++ is built with CMake on all operating systems, using g++, clang, MSVC and/or intel C++. A C++17 compiler and CMake 3.15 or later are needed.

See details [here](documentation/cmake.md) to compile using CMake.

The [scripts](scripts) folder has build scripts for each platform. Each one does a clean CMake build and packages the binaries with ``cpack`` into a ``.tar.gz`` or ``.zip`` in the repo root:

* ``build_pestpp_mac.sh`` and ``build_pestpp_mac_arm.sh``: mac (the same build; the ``_arm`` one also sets ``FORCE_STATIC=OFF``)
* ``build_pestpp_linux.sh``: linux with g++
* ``build_pestpp_linux_manylinux.sh``: linux binaries that run on older systems, built in a manylinux container (needs docker or podman)
* ``build_pestpp_win.bat``, ``build_pestpp_win_no_ifort.bat`` and ``build_pestpp_win_vs2026_no_intel.bat``: windows with the intel compilers, the intel C++ compiler without fortran, or Visual Studio 2026 alone

The windows scripts expect the compilers in their default install locations; edit the path at the top of the script if yours are elsewhere. With [pixi](https://pixi.sh), ``pixi run build-release`` configures and builds a release build in ``_build``.

<br>

## Overview
The PEST++ software suite includes several stand-alone tools for model-independent (non-intrusive) computer model parameter estimation and uncertainty analysis.  Codes include:

* ``pestpp-glm``: deterministic Gauss-Levenberg-Marquardt (GLM) parameter estimation for highly parameterized inversion, with FOSM-based parameter and (optional) forecast uncertainty estimation and support for generating Bayes-linear posterior parameter realizations.

* ``pestpp-sen``: Global sensitivity analysis using either Morris or Sobol

* ``pestpp-swp``: a generic parallel run utility driven by a CSV file of parameter values

* ``pestpp-opt``: constrained single-objective optimization under uncertainty using sequential linear programming and linearized chance constraints

* ``pestpp-ies``: iterative ensemble smoother implementation of GLM (based on the work Chen and Oliver 2013) with support for localization (local analysis) and the ensemble information form (EnIF, experimental)

* ``pestpp-mou``: multi-objective optimization under uncertainty using evolutionary algorithms (single objective also!)

* ``pestpp-da``: model-independent ensemble-based sequential and batch iterative data assimilation with options to use standard Kalman update, multiple data assimilation (MDA), or the GLM algorithm of Chen and Oliver (2013).

* ``pestpp-sqp``: sequential quadratic programming for constrained single-objective optimization under uncertainty, with ensemble-based gradients and a line search or trust region

* ``pestpp-appl``: a utility run from the forward run script that applies the multiplier files set up by pyemu's ``PstFrom`` to the model input files - a compiled equivalent of ``pyemu.helpers.apply_list_and_array_pars()``. See section 5.6 of the user's manual.

All members of the software suite can be compiled for PC, MAC, or Linux and share the same run managers, described below.

<br>

## Run Managers

Every PEST++ program runs the model through one of three run managers, picked on the command line. All three work the same way for every program, and all of them keep the runs of the current batch in a binary run storage file (``case.rns``). See section 5 of the user's manual.

**Serial** (the default): ``pestpp-ies case.pst`` runs the model one run at a time in the folder the program was started in, using the command in the control file's model command line section.

**Parallel (PANTHER)**: one manager hands out runs to any number of agents, on the same machine or on other machines, over TCP/IP. Each agent runs in its own folder holding a copy of the model files, runs the model command from its own copy of the control file, and sends the model outputs back.

* start the manager with ``pestpp-ies case.pst /h :4004``, where 4004 is any free port
* start each agent with ``pestpp-ies case.pst /h hostname:4004``, in its own folder
* ``pyemu.os_utils.start_workers()`` sets up the agent folders and starts the manager and the agents on one machine

Agents can run anywhere that can reach the manager's port over TCP/IP, and a single run can mix them:

* the cores of one computer
* other computers on an office or home network, wired or wireless (WLAN), or across a wide area network (WAN)
* cloud machines (for example AWS, Azure or Google Cloud virtual machines): start the manager on one machine and agents on as many others as needed, and add or remove agents while the run is going
* HPC clusters with a scheduler such as SLURM or PBS: run the manager on one node (or a login node, where allowed) and start the agents as a job array or with ``srun``/``mpirun`` across the allocated nodes, each in its own scratch folder
* high-throughput systems such as HTCondor, submitting agents as jobs

Agents on different networks only need a route to the manager's host and port; the manager never connects out to the agents. See [Network Security](#network-security) before running agents across public networks or on cloud machines.

PANTHER also handles the things that go wrong with many runs on many machines:

* runs that take too long can be started again on another agent (``overdue_resched_fac``) or given up on (``overdue_giveup_fac``), and failed runs are retried up to ``max_run_fail`` times
* agents that drop out are noticed by regular pings, and their runs go back in the queue; agents can join or rejoin at any time
* a host that fails far more runs than the others can be taken out of service for the rest of the batch (``panther_agent_max_failed_run_delta``)
* model output files can be copied back to the manager (``panther_transfer_on_finish``, ``panther_transfer_on_fail``)
* runs that are clearly not going to be useful can be ended early (model run preemption, ``request_partial_obs_interval``)
* messages can be signed with a shared secret (``panther_secret``; see [Network Security](#network-security))
* the manager writes everything about its agents and runs to ``case.rmr``, and each agent writes ``panther_agent.rec`` in its own folder

**External** (``/e``): ``pestpp-ies case.pst /e`` hands each batch of runs to a scheme of your own, such as submitting each run as a SLURM or PBS job on a cluster, or sending the batch to a cloud batch service. This suits systems where long-running agents are not allowed or where machines cannot reach each other over TCP/IP. The program writes the batch to ``case.rns`` and calls the model command line once for the whole batch. Your command runs the batch however it likes, writes the results back into ``case.rns``, and returns. ``pyemu.helpers.RunStor`` reads and writes the run storage file.

Through the C API and python bindings, the run manager (serial, PANTHER or external) is chosen for each session, and the program's steps can be called one at a time, so the caller decides when each batch of runs goes out. A PANTHER batch can be watched and interrupted while it runs. See [python/README.md](python/README.md) and [examples/pestpp_staged_ies_demo.ipynb](examples/pestpp_staged_ies_demo.ipynb).

Other run options for all three: ``num_tpl_ins_threads`` writes model input files and reads output files with more than one thread, for problems with very many template or instruction files, and ``save_all_runs(true)`` keeps every run in ``case.allruns.rns``.

<br>

## Network Security

When model runs are spread across machines, the manager and its agents talk over TCP/IP. How much this matters depends on the network: the risk is low on a trusted local network or the internal network of a cluster, and greater on public or shared networks and on cloud machines whose ports are open to the internet.

What PEST++ does:

* Agents run the model command from their own copy of the control file. The manager sends parameter values and gets model outputs back (and, if ``panther_transfer_on_finish``/``panther_transfer_on_fail`` are used, files from the agent's working directory). It does not send commands for the agent to run.
* With ``panther_secret(<string>)``, the manager and each agent prove to each other that they hold the same secret when the agent connects, without sending the secret itself. Agents that cannot are turned away, and the run management record says why.
* With ``panther_secret``, every message carries a code worked out from the secret and the message's contents, so a message that has been changed, made up, replayed or reordered is rejected and that agent's run goes back in the queue. Each connection gets fresh keys.
* The secret is never written to the record file or the run management record.

What PEST++ does not do:

* It does not encrypt anything. Parameter values, model outputs and transferred files can be read by anyone who can watch the network traffic, with or without ``panther_secret``.
* Without ``panther_secret`` (the default), it does not check who connects. Anything that can reach the manager's port can join a run as an agent and return made-up model results, or send agents requests to kill runs.
* It does not protect the control file. The secret is only as safe as that file, and anyone who has it can sign messages.
* It does not sandbox the model. The model command runs with the permissions of the user who started the agent.
* It does not limit which addresses can connect. That is up to the network and firewall.

Where network security is a concern, run the manager and agents over a virtual private network (VPN), or a mesh VPN such as Tailscale, which encrypts all traffic and limits who can reach the manager's port. On cloud machines, also set firewall rules so only the agents' addresses can reach the manager's port. ``panther_secret`` can be used on top of either. See sections 5.3.2.1 and 5.3.5.24 of the user's manual.

<br>

## Funding

Funding for PEST++ has been provided by the U.S. Geological Survey. The New Zealand Strategic Science Investment Fund as part of GNS Science’s (https://www.gns.cri.nz/) Groundwater Research Programme has also funded contributions 2018-present.  Intera, Inc. also provides ongoing support for PEST++.

<br>

## Tutorials: the GMDSI notebooks

The Groundwater Modelling Decision Support Initiative (GMDSI) has a set of self-guided jupyter notebooks that teach decision-support modelling with PEST/PEST++ and pyEMU, using the synthetic Freyberg MODFLOW 6 model throughout: [https://github.com/gmdsi/GMDSI_notebooks](https://github.com/gmdsi/GMDSI_notebooks). They cover both how to use the software and how to think about using it:

* part 0: background - the Freyberg model, pyEMU, regression, Bayes, SVD, geostatistics, and data space inversion
* part 1: the basics on a small model - manual and automated calibration, pilot points, regularization, FOSM, sensitivity, Monte Carlo, and a first look at ``pestpp-ies``
* part 2: a full workflow with pyEMU's ``PstFrom`` - observations and weights, global sensitivity (``pestpp-sen``), prior Monte Carlo, ``pestpp-glm`` with FOSM and data worth, ``pestpp-ies``, sequential data assimilation (``pestpp-da``), management optimization (``pestpp-opt``, ``pestpp-mou``), and data space inversion

The notebooks can be run or just read. They are described in Hugman, R.T., White, J.T., Fienen, M.N., Hemmings, B., and Markovich, K.H., 2024, Self-Guided Decision Support Groundwater Modelling with Python: Journal of Open Source Education, 7(82), 240, [https://doi.org/10.21105/jose.00240](https://doi.org/10.21105/jose.00240). GMDSI also has non-programmatic tutorials at [https://gmdsi.org/education/tutorials/](https://gmdsi.org/education/tutorials/).

<br>

## PEST++ References:

Macasieb, R.Q., and others, in review, An open-source ensemble-based sequential quadratic programming package for high-dimensional, non-linear, constrained optimization under uncertainty: Environmental Modelling & Software.

White, J.T., Knowling, M.J., Fienen, M.N., Siade, A., Rea, O., and Martinez, G., 2022, A model-independent tool for evolutionary constrained multi-objective optimization under uncertainty: Environmental Modelling & Software, 149, 105316, [https://doi.org/10.1016/j.envsoft.2022.105316](https://doi.org/10.1016/j.envsoft.2022.105316).

White, J.T., Hunt, R.J., Fienen, M.N., and Doherty, J.E., 2020, Approaches to Highly Parameterized Inversion: PEST++ Version 5, a Software Suite for Parameter Estimation, Uncertainty Analysis, Management Optimization and Sensitivity Analysis: U.S. Geological Survey Techniques and Methods 7C26, 52 p., https://doi.org/10.3133/tm7C26.

Welter, D.E., White, J.T., Hunt, R.J., and Doherty, J.E., 2015, Approaches in highly parameterized inversion— PEST++ Version 3, a Parameter ESTimation and uncertainty analysis software suite optimized for large environmental models: U.S. Geological Survey Techniques and Methods, book 7, chap. C12, 54 p., [http://dx.doi.org/10.3133/tm7C12](http://dx.doi.org/10.3133/tm7C12).

Welter, D.E., Doherty, J.E., Hunt, R.J., Muffels, C.T., Tonkin, M.J., and Schreüder, W.A., 2012, Approaches in highly parameterized inversion—PEST++, a Parameter ESTimation code optimized for large environmental models: U.S. Geological Survey Techniques and Methods, book 7, section C5, 47 p., available only at [http://pubs.usgs.gov/tm/tm7c5](http://pubs.usgs.gov/tm/tm7c5).

<br>

### Related Links:

* [https://www.usgs.gov/software/pest-parameter-estimation-code-optimized-large-environmental-models](https://www.usgs.gov/software/pest-parameter-estimation-code-optimized-large-environmental-models)
* [http://www.pesthomepage.org](http://www.pesthomepage.org)
* [https://github.com/pypest/pyemu](https://github.com/pypest/pyemu)

<br>

## Testing

The ``benchmarks`` folder contains a simple worked example and basic testing routines that are used for basic CI testing.  Many full-worked test problems of varying sizes are now located in separate repos:

* [pestpp-glm benchmarks](https://github.com/pestpp/pestpp-glm_benchmarks)
* [pestpp-ies benchmarks](https://github.com/pestpp/pestpp-ies_benchmarks)
* [pestpp-opt benchmarks](https://github.com/pestpp/pestpp-opt_benchmarks)
* [pestpp-mou benchmarks](https://github.com/pestpp/pestpp-mou_benchmarks)
* [pestpp-da benchmarks](https://github.com/pestpp/pestpp-da_benchmarks)
* [pestpp-sqp benchmarks](https://github.com/pestpp/pestpp-sqp_benchmarks)

### pestpp-selftest

``pestpp-selftest`` is built and installed with the other programs. It is a quick set of in-memory checks of the code itself, with no model runs and no run manager, so it is the first thing to run after compiling:

```
pestpp-selftest
```

It prints a line for each group of checks and finishes with ``pestpp-selftest: PASS (n/n checks)``, and returns a non-zero exit code if any check fails. CI runs it right after the build, before any of the benchmarks. It covers things the benchmark runs cannot reach easily, including:

* the ``++`` option handling: every option's default and parsing, changing options after start-up (which the C API relies on), and per-tool defaults
* reading instruction files, including partial reads while a model is still running, and the run storage file
* the PANTHER message signing (``panther_secret``), input checks, overdue-run and failing-host decisions
* ensemble handling, reinflation and structural noise, EnIF, IRLS, the Jacobi scaling and the ``bdcsvd`` SVD

It leaves a few hundred small ``selftest_*`` files in the folder it is run from, so run it from a scratch folder.

<br>

## License and disclaimer

PEST++ is in the public domain; see [LICENSE.md](LICENSE.md). See also [DISCLAIMER.md](DISCLAIMER.md), [CONTRIBUTING.md](CONTRIBUTING.md) and [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md).
