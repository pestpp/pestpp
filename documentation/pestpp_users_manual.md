
 <img src="./logo/pestpp_logo_banner.png" style="width:6.26806in;height:2.2126in" alt="PEST++ logo" />

# <a id='s1' />PEST++ Users Manual

Version 6.0.0a7

<img src="./media/image2.png" style="width:6.26806in;height:3.05972in" />

PEST++ Development Team

# <a id='s2' />Acknowledgements

Initial funding for the development of PEST++ was provided by the United States Geological Survey (USGS). Further support for development of programs comprising the PEST++ suite was provided by the USGS, GNS Science (New Zealand), and Intera, Inc.

The writing of this manual, and improvements to the PEST++ parallel run manager, were funded by the Queensland Water Modelling Network. A little funding was also provided by the GMDSI project overseen by National Centre for Groundwater Research and Training and sponsored by BHP-Billiton and Rio Tinto.

The original basis for the parallel run manager in PEST++ is based on the PANTHER run manager developed by Dave Welter and Chas Egan.

Thanks are also due to the following people who have contributed in the distant or more recent past to the development of the PEST++ suite, and to modelling education based on the PEST++ suite:

- Chas Egan (Queensland Department of Environment and Science)

- Mike Toews (GNS Science)

- Mike Fienen (USGS)

- Randy Hunt (USGS)

- Wes Kitlasten (GNS Science)

- Matt Knowling (GNS Science)

- Brioch Hemmings (GNS Science)

- Chris Muffels (SS Papadopoulos and Associates)

- Damian Merrick (HydroAlgorithmics)

- Chris Nicol (Groundwater Logic)

- Ayman Alzraiee (USGS)

- Joe Hughes (INTERA)

- Rui Hugman (INTERA)

- Katie Markovich (University of New Mexico)

- Reygie Macasieb (INTERA)

- Michael Morphew (Neptune)

# <a id='s3' />Preface

Interoperability between programs of the PEST++ suite and those of the original PEST suite has been greatly improved with the release of version 15 of PEST. This should promote conjunctive use of the two suites. In particular, many of the utility programs that comprise the PEST suite (including its groundwater and surface water utilities) can perform the same support roles for programs of the PEST++ suite that they do for PEST itself. At the same time, the ever-expanding functionality of the PyEMU suite (White et al, 2016) can facilitate use of PEST as it does the same for PEST++.

This document is the manual for the current version of PEST++.

The term “PEST++” describes a suite of programs which have certain things in common. Chief among these is their ability to conduct many model runs in parallel on a single computer, over an office network, on a high-performance or high-throughput cluster and on the computing cloud. Members of the PEST++ suite employ the same protocol for communicating with a model as PEST does. They all employ a modular, fault-tolerant parallel run manager named PANTHER.

A theme that runs through all members of the PEST++ suite is that of adding value to environmental modelling as it is conducted in the decision-making context. Programs which comprise the PEST++ suite apply methods for model calibration, exploration of post-calibration parameter and predictive uncertainty, and management optimisation under uncertainty. Their algorithms can handle large numbers of parameters and use regularisation devices. Several members of the suite optimise environmental system management in a modelling context that respects the (sometimes high) levels of uncertainty that accompany all model predictions.

The PEST++ suite is still under active open-source development. Anyone interested is encouraged to contribute.

# <a id='s4' />License

Unless otherwise noted, This project is in the public domain in the United
States because it contains materials that originally came from the United
States Geological Survey, an agency of the United States Department of
Interior. For more information, see the official USGS copyright policy at
https://www.usgs.gov/information-policies-and-instructions/copyrights-and-credits

Additionally, we waive copyright and related rights in the work
worldwide through the CC0 1.0 Universal public domain dedication.


**CC0 1.0 Universal Summary**


This is a human-readable summary of the
[Legal Code (read the full text)](https://creativecommons.org/publicdomain/zero/1.0/legalcode).


**No Copyright**

The person who associated a work with this deed has dedicated the work to
the public domain by waiving all of his or her rights to the work worldwide
under copyright law, including all related and neighboring rights, to the
extent allowed by law.

You can copy, modify, distribute and perform the work, even for commercial
purposes, all without asking permission.


**Other Information**

In no way are the patent or trademark rights of any person affected by CC0,
nor are the rights that other persons may have in the work or in how the
work is used, such as publicity or privacy rights.

Unless expressly stated otherwise, the person who associated a work with
this deed makes no warranties about the work, and disclaims liability for
all uses of the work, to the fullest extent permitted by applicable law.
When using or citing the work, you should not imply endorsement by the
author or the affirmer.


THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.


# Table of Contents

- [PEST++ Users Manual](#s1)
- [Acknowledgements](#s2)
- [Preface](#s3)
- [License](#s4)
- [1. Introduction](#s5)
    - [1.1 PEST++ and PEST](#s5-1)
    - [1.2 Software Installation](#s5-2)
    - [1.3 This Document](#s5-3)
    - [1.4 A Model: Some Considerations](#s5-4)
        - [1.4.1 Running a Model](#s5-4-1)
        - [1.4.2 Model Input and Output Files](#s5-4-2)
        - [1.4.3 Differentiability of Model Outputs](#s5-4-3)
        - [1.4.4 Observations and Predictions](#s5-4-4)
- [2.  The PEST(++) Model Interface](#s6)
    - [2.1 Introduction](#s6-1)
    - [2.2 PEST++ Input Files](#s6-2)
    - [2.3 Template Files](#s6-3)
        - [2.3.1 Model Input Files](#s6-3-1)
        - [2.3.2 An Example](#s6-3-2)
        - [2.3.3 The Parameter Delimiter](#s6-3-3)
        - [2.3.4 Parameter Names](#s6-3-4)
        - [2.3.5 Setting the Parameter Space Width](#s6-3-5)
        - [2.3.6 How a Parameter Space is Filled with a Number](#s6-3-6)
        - [2.3.7 Multiple Occurrences of the Same Parameter](#s6-3-7)
        - [2.3.8 Preparing a Template File](#s6-3-8)
    - [2.4 Instruction Files](#s6-4)
        - [2.4.1 Precision in Model Output Files](#s6-4-1)
        - [2.4.2 How Model Output Files are Read](#s6-4-2)
        - [2.4.3 An Example Instruction File](#s6-4-3)
        - [2.4.4 The Marker Delimiter](#s6-4-4)
        - [2.4.5 Observation Names](#s6-4-5)
        - [2.4.6 The Instruction Set](#s6-4-6)
        - [2.4.7 Making an Instruction File](#s6-4-7)
- [3. Some Important PEST++ Features](#s7)
    - [3.1 General](#s7-1)
    - [3.2 Parameter Adjustment](#s7-2)
        - [3.2.1 Parameter Transformation](#s7-2-1)
        - [3.2.2 Fixed and Tied Parameters](#s7-2-2)
        - [3.2.3 Upper and Lower Parameter Bounds](#s7-2-3)
        - [3.2.4 Scale and Offset](#s7-2-4)
        - [3.2.5 Parameter Change Limits](#s7-2-5)
    - [3.3 Calculation of Derivatives](#s7-3)
        - [3.3.1 General](#s7-3-1)
        - [3.3.2 Forward or Central Differences](#s7-3-2)
        - [3.3.3 Parameter Increments for Two and Three-Point Derivatives](#s7-3-3)
        - [3.3.4 Settings for Three-Point Derivatives](#s7-3-4)
        - [3.3.5 How to Obtain Derivatives You Can Trust](#s7-3-5)
        - [3.3.6 Looking at Model Outputs under the Magnifying Glass](#s7-3-6)
    - [3.4 The Jacobian Matrix File](#s7-4)
    - [3.5 The Objective Function](#s7-5)
- [4. The PEST Control File](#s8)
    - [4.1 General](#s8-1)
    - [4.2 Naming Conventions](#s8-2)
    - [4.3 Sections](#s8-3)
    - [4.4 Control Variables](#s8-4)
    - [4.5 The PESTCHEK Utility](#s8-5)
    - [4.6 Control Data Section](#s8-6)
        - [4.6.1 General](#s8-6-1)
        - [4.6.2 First Line](#s8-6-2)
        - [4.6.3 Second Line](#s8-6-3)
        - [4.6.4 Third Line](#s8-6-4)
        - [4.6.5 Fourth Line](#s8-6-5)
        - [4.6.6 Fifth Line](#s8-6-6)
        - [4.6.7 Sixth Line](#s8-6-7)
        - [4.6.8 Seventh Line](#s8-6-8)
        - [4.6.9 Eighth Line](#s8-6-9)
        - [4.6.10 Ninth Line](#s8-6-10)
    - [4.7 Singular Value Decomposition Section](#s8-7)
    - [4.8 Parameter Groups Section](#s8-8)
        - [4.8.1 General](#s8-8-1)
        - [4.8.2 Parameter Group Variables](#s8-8-2)
    - [4.9 Parameter Data Section](#s8-9)
        - [4.9.1 General](#s8-9-1)
        - [4.9.2 First Part](#s8-9-2)
        - [4.9.3 Second Part](#s8-9-3)
    - [4.10 Observation Groups Section](#s8-10)
    - [4.11 Observation Data Section](#s8-11)
    - [4.12 Model Command Line Section](#s8-12)
    - [4.13 Model Input Section](#s8-13)
    - [4.14 Model Output Section](#s8-14)
    - [4.15 Prior Information Section](#s8-15)
    - [4.16 Regularisation Section](#s8-16)
    - [4.17 Control Variables for PEST++ Programs](#s8-17)
    - [4.18 Keyword and External File Control File Format](#s8-18)
        - [4.18.1 Keyword and Consolidated Algorithmic Variables](#s8-18-1)
        - [4.18.2 External file support](#s8-18-2)
- [5. Running PEST++ Programs](#s9)
    - [5.1 General](#s9-1)
    - [5.2 Model Runs in Serial](#s9-2)
        - [5.2.1 Concepts](#s9-2-1)
        - [5.2.2 Running PESTPP-XXX](#s9-2-2)
    - [5.3 Model Runs in Parallel](#s9-3)
        - [5.3.1 Concepts](#s9-3-1)
        - [5.3.2 Manager to Agent Communication](#s9-3-2)
            - [5.3.2.1 Network Security](#s9-3-2-1)
        - [5.3.3 Running PESTPP-XXX as Manager and Agent](#s9-3-3)
        - [5.3.4 Run Management Record File](#s9-3-4)
        - [5.3.5 Run Management Control Variables](#s9-3-5)
            - [5.3.5.1 Model Run Preemption](#s9-3-5-1)
            - [5.3.5.2 overdue_resched_fac()](#s9-3-5-2)
            - [5.3.5.3 overdue_giveup_fac()](#s9-3-5-3)
            - [5.3.5.4 overdue_giveup_minutes()](#s9-3-5-4)
            - [5.3.5.5 max_run_fail()](#s9-3-5-5)
            - [5.3.5.6 panther_agent_restart_on_error()](#s9-3-5-6)
            - [5.3.5.7 panther_agent_no_ping_timeout_secs()](#s9-3-5-7)
            - [5.3.5.8 panther_agent_freeze_on_fail()](#s9-3-5-8)
            - [5.3.5.9 panther_echo()](#s9-3-5-9)
            - [5.3.5.10 num_tpl_ins_threads](#s9-3-5-10)
            - [5.3.5.11 pest.stp](#s9-3-5-11)
            - [5.3.5.12 panther_transfer_on_finish/panther_transfer_on_fail](#s9-3-5-12)
            - [5.3.5.13 panther_poll_interval](#s9-3-5-13)
            - [5.3.5.14 panther_persistent_workers](#s9-3-5-14)
            - [5.3.5.15 panther_master_timeout_milliseconds](#s9-3-5-15)
            - [5.3.5.16 panther_master_echo_interval_milliseconds](#s9-3-5-16)
            - [5.3.5.17 panther_ping_interval_secs()](#s9-3-5-17)
            - [5.3.5.18 condor_submit_file()](#s9-3-5-18)
            - [5.3.5.19 save_all_runs()](#s9-3-5-19)
            - [5.3.5.20 request_partial_obs_interval()](#s9-3-5-20)
            - [5.3.5.21 panther_worker_partial_obs_command()](#s9-3-5-21)
            - [5.3.5.22 panther_worker_status_file()](#s9-3-5-22)
            - [5.3.5.23 panther_agent_max_failed_run_delta()](#s9-3-5-23)
            - [5.3.5.24 panther_secret()](#s9-3-5-24)
            - [5.3.5.25 panther_recv_timeout_secs()](#s9-3-5-25)
            - [5.3.5.26 panther_max_missed_pings()](#s9-3-5-26)
    - [5.4 Run Book-Keeping Files](#s9-4)
        - [5.4.1 Failed Run Storage File](#s9-4-1)
        - [5.4.2 All Runs Storage File](#s9-4-2)
    - [5.5 PEST++ API](#s9-4-3)
    - [5.6 PESTPP-APPL](#s9-4-4)
- [6. PESTPP-GLM](#s10)
    - [6.1 Introduction](#s10-1)
    - [6.2 Highly Parameterised Inversion](#s10-1b)
        - [6.2.1 Basic Equations](#s10-1-1)
        - [6.2.2 Choosing the Regularisation Weight Factor](#s10-1-2)
        - [6.2.3 Inter-Regularisation Group Weighting](#s10-1-3)
        - [6.2.3.1 L1 Regularisation by Iterative Reweighting (experimental)](#s10-1-3-1)
        - [6.2.4 Choosing Values for the Marquardt Lambda](#s10-1-4)
        - [6.2.5 Singular Value Decomposition](#s10-1-5)
        - [6.2.6 Expediting the First Iteration](#s10-1-7)
        - [6.2.7 First Order, Second Moment Uncertainty Analysis and Monte Carlo](#s10-1-8)
        - [6.2.8 Model Run Failure](#s10-1-9)
        - [6.2.9 Composite Parameter Sensitivities](#s10-1-10)
        - [6.2.10 Other Controls](#s10-1-11)
        - [6.2.11 Running PESTPP-GLM](#s10-1-12)
        - [6.2.12 PESTPP-GLM Output Files](#s10-1-13)
    - [6.3 Summary of PESTPP-GLM Control Variables](#s10-2)
        - [6.3.1 General](#s10-2-1)
        - [6.3.2 Control Variables in the PEST Control File](#s10-2-2)
        - [6.3.3 PEST++ Control Variables](#s10-2-3)
- [7. PESTPP-SEN](#s11)
    - [7.1 Introduction](#s11-1)
        - [7.1.1 General](#s11-1-1)
        - [7.1.2 Grouped Parameters](#s11-1-2)
    - [7.2 Method of Morris](#s11-2)
        - [7.2.1 Elementary Effects](#s11-2-1)
        - [7.2.2 Sampling Scheme](#s11-2-2)
        - [7.2.3 Control Variables](#s11-2-3)
    - [7.3 Method of Sobol](#s11-3)
        - [7.3.1 Sensitivity Indices](#s11-3-1)
        - [7.3.2 Control Variables](#s11-3-2)
    - [7.4 PESTPP-SEN Output Files](#s11-4)
- [8. PESTPP-OPT](#s12)
    - [8.1 Introduction](#s12-1)
        - [8.1.1 A Publication](#s12-1-1)
        - [8.1.2 Overview](#s12-1-2)
        - [8.1.3 Calculation of Uncertainty](#s12-1-3)
        - [8.1.4 Optimisation](#s12-1-4)
        - [8.1.5 Chance Constraints](#s12-1-5)
    - [8.2 Using PESTPP-OPT](#s12-2)
        - [8.2.1 The PEST Control File](#s12-2-1)
        - [8.2.2 Decision Variables and Parameters](#s12-2-2)
        - [8.2.3 Defining the Objective Function](#s12-2-3)
        - [8.2.4 Constraints](#s12-2-4)
        - [8.2.5 Observations](#s12-2-5)
        - [8.2.6 Regularisation](#s12-2-6)
        - [8.2.7 Prior Covariance Matrix](#s12-2-7)
        - [8.2.8 Risk](#s12-2-8)
        - [8.2.9 Jacobian and Response Matrices](#s12-2-9)
        - [8.2.10 Solution Convergence](#s12-2-10)
        - [8.2.11 Other Control Variables](#s12-2-11)
        - [8.2.12 Final Model Run](#s12-2-12)
        - [8.2.13 Restarts](#s12-2-13)
        - [8.2.14 Zero Run Solution](#s12-2-14)
    - [8.3 PESTPP-OPT Output Files](#s12-3)
    - [8.4 Summary of Control Variables](#s12-4)
- [9. PESTPP-IES](#s13)
    - [9.1 Introduction](#s13-1)
        - [9.1.1 Publications](#s13-1-1)
        - [9.1.2 Overview](#s13-1-2)
        - [9.1.3 Ensemble Kalman Filters and Ensemble Smoothers](#s13-1-3)
        - [9.1.4 Some Repercussions of Using Ensembles](#s13-1-4)
        - [9.1.5 Iterations](#s13-1-5)
        - [9.1.6 Measurement Noise](#s13-1-6)
        - [9.1.7 Regularisation](#s13-1-7)
        - [9.1.8 Base Realisation](#s13-1-8)
        - [9.1.9 Parameter Transformation Status](#s13-1-9)
        - [9.1.10 Inequality Observations](#s13-1-10)
        - [9.1.11 Localisation](#s13-1-11)
        - [9.1.12 Use of observation noise covariance matrices](#s13-1-12)
        - [9.1.13 Detecting and resolving prior-data conflict](#s13-1-13)
        - [9.1.14 Multi-modal solution process](#s13-1-14)
        - [9.1.15 Covariance Reinflation](#s13-1-15)
        - [9.1.16 The Ensemble Information Form (experimental)](#s13-1-16)
        - [9.1.17 Structural Noise from Irreducible Residuals (experimental)](#s13-1-17)
    - [9.2 Using PESTPP-IES](#s13-2)
        - [9.2.1 General](#s13-2-1)
        - [9.2.2 Initial Realisations](#s13-2-2)
        - [9.2.3 “Regularisation”](#s13-2-3)
        - [9.2.4 Prior Parameter Scaling](#s13-2-4)
        - [9.2.5 The Marquardt Lambda](#s13-2-5)
        - [9.2.6 Restarting](#s13-2-6)
        - [9.2.7 Failed Model Runs and Filtering of Bad Realisations](#s13-2-7)
        - [9.2.8 Reporting](#s13-2-8)
        - [9.2.9 Termination Criteria, Objective Functions, and Upgrade Acceptance](#s13-2-9)
        - [9.2.10 Internal Weight Adjustment](#s13-2-10)
        - [9.2.11 Selective Updates](#s13-2-11)
        - [9.2.12 Using the Ensemble Information Form (experimental)](#s13-2-12)
    - [9.3 PESTPP-IES Output Files](#s13-3)
        - [9.3.1 CSV Output Files](#s13-3-1)
        - [9.3.2 Non-CSV Output Files](#s13-3-2)
    - [9.4 Summary of Control Variables](#s13-4)
- [10. PESTPP-SWP](#s14)
    - [10.1 Introduction](#s14-1)
    - [10.2 Using PESTPP-SWP](#s14-2)
    - [10.3 Summary of Control Variables](#s14-3)
- [11. PESTPP-PSO](#s14b)
    - [11.1 Introduction](#s14-4)
        - [11.1.1 Multi-Objective Particle Swarm Optimisation](#s14-4-1)
        - [11.1.2 Decision Variable Transformations](#s14-4-2)
    - [11.2 Using PESTPP-PSO](#s14-5)
        - [11.2.1 General](#s14-5-1)
        - [11.2.2 Estimation Mode](#s14-5-2)
        - [11.2.3 Pareto Mode](#s14-5-3)
    - [11.3 PESTPP-PSO Output Files](#s14-6)
- [12. PESTPP-DA](#s15)
    - [12.1 Introduction](#s15-1)
    - [12.2 Theory](#s15-2)
        - [12.2.1 Background and Basic Equations](#s15-2-1)
        - [12.2.2 Schemes for Assimilating Temporal Data](#s15-2-2)
        - [12.2.2.1 Batch Data Assimilation with PESTPP-DA](#s15-2-3)
        - [12.2.2.2 Sequential Data Assimilation with PESTPP-DA](#s15-2-4)
        - [12.2.3 State estimation, parameter estimation and joint state-parameter estimation](#s15-2-5)
        - [12.2.4 Parameter, Observation and Weight Cycle Tables](#s15-2-6)
        - [12.2.5 Steps for Data Assimilation implementation](#s15-2-7)
        - [12.2.6 Running PESTPP-DA](#s15-2-8)
        - [12.2.7 Other uses for PESTPP-DA](#s15-2-9)
        - [12.2.8 PESTPP-DA Output Files](#s15-2-10)
    - [12.3 Summary of PESTPP-DA Control Variables](#s15-3)
        - [12.3.1 General](#s15-3-1)
        - [12.3.2 Control Variables in the PEST Control File](#s15-3-2)
        - [12.3.3 PEST++ Control Variables](#s15-3-3)
- [13. PESTPP-MOU](#s16)
    - [13.1 Introduction](#s16-1)
    - [13.2 Theory](#s16-2)
        - [13.2.1 Background and Basic Equations](#s16-2-1)
        - [13.2.2 Evaluating chances in a population-based algorithm](#s16-2-2)
        - [13.2.3 PESTPP-MOU workflow](#s16-2-4)
        - [13.2.4 Advanced functionality](#s16-2-5)
        - [13.2.5 Running PESTPP-MOU](#s16-2-6)
        - [13.2.6 PESTPP-MOU Output Files](#s16-2-7)
    - [13.3 Summary of PESTPP-MOU Control Variables](#s16-3)
- [14. PESTPP-SQP](#s17)
    - [14.1 Introduction](#s17-1)
    - [14.2 Theory](#s17-2)
        - [14.2.1 Background and Basic Equations](#s17-2-1)
        - [14.2.2 Gradient approximation](#s17-2-2)
        - [14.2.3 Improving iterative realisation sampling using adaptive covariance](#s17-2-3)
        - [14.2.4 PESTPP-SQP workflow](#s17-2-4)
        - [14.2.5 Running PESTPP-SQP](#s17-2-5)
        - [14.2.6 PESTPP-SQP Output Files](#s17-2-6)
    - [14.3 Summary of PESTPP-SQP Control Variables](#s17-3)
- [15. References](#s18)



# <a id='s5' />1. Introduction

## <a id='s5-1' />1.1 PEST++ and PEST

The name “PEST++” refers to a suite of programs which share a common model interface based on PEST and codebase but which are also very different from each other. The names of all programs which comprise the suite begin with “PESTPP”. PEST stands for “Parameter ESTimation”.

PEST was released in 1995; it has been continually improved since then. It undertakes highly parameterised inversion of environmental models. In doing so, it runs a model many times, either sequentially or in parallel. It does this in a non-intrusive manner. Before it runs a model, it records parameter values that it wishes the model to use on that particular run via input files required by the model. User-prepared template files of model input files guide it in this task. After the model run is complete, PEST reads numbers from model output files which it then compares with field measurements. User-prepared instruction files guide it in this task. All other information which PEST requires is recorded in a PEST control file.

PESTPP-GLM is the original member of the PEST++ suite; it was originally named “PEST++” itself. Like PEST, PESTPP-GLM undertakes non-intrusive, highly parameterised inversion of an environmental model. As such, it can be considered as a direct replacement for PEST. While omitting some PEST functionality, it includes significant functionality that is absent from PEST. It uses the same template and instruction files that PEST uses to interact with a model. It reads a PEST control file to acquire information on problem definition. Like PEST, it can conduct model runs in serial or in parallel.

For all members of the PEST++ suite, parallelisation of model runs follows the “manager” (or "master") and “agent” concept. The user must start agents in all folders in which model runs are to be carried out. Agents can run on the same computer as the manager, on network-connected personal computers, on nodes of a high-performance or high-throughput computing cluster, and on the cloud. Agents communicate with their manager using the TCP/IP protocol. If the manager’s machine can be “pinged” from the agent’s machine, and if an agent’s machine can be “pinged” from the manager’s machine, then communication channels are open for parallelisation of model runs. Whenever a member of the PEST++ suite requires that a model run be undertaken, its parallel run manager chooses an agent for the task, and then sends to the agent the numbers that must be written to model input files. Using template files, the agent writes these numbers to model input files; then it commands its local operating system to run the model. When the model run is complete, it reads model output files using instruction files. It then sends the numbers which it reads from these files back to the manager using TCP/IP.

One of the original design specifications of PESTPP-GLM was that its parallel run manager be modular, and separate from PESTPP-GLM, so that it could be used by any program that conducts non-intrusive, parallelised model runs for any purpose. It is this facet of its design that has spawned the development of other members of the PEST++ suite. At the time of writing, the composition of the PEST++ suite is listed in Table 1.1.

| Program Name | Function                                                                                                  |
|------------------|---------------------------------------------------------------------------------------------------------------|
| PESTPP-GLM       | Highly parameterised inversion, and FOSM/Monte Carlo uncertainty analysis                                     |
| PESTPP-SEN       | Global sensitivity analysis using the methods of Morris and Saltelli                                          |
| PESTPP-OPT       | Constrained single objective decision optimisation under uncertainty using sequential linear programming and linearised chance constraints |
| PESTPP-IES       | Iterative ensemble smoother for production of a suite of calibration-constrained parameter fields             |
| PESTPP-SWP       | Undertakes a suite of parallelised model runs for any reason                                                  |
| PESTPP-DA        | Iterative ensemble filter and smoother data assimilation                                                      |
| PESTPP-MOU       | Constrained single and multiple objective constrained optimisation under uncertainty using evolutionary heuristics                  |
| PESTPP-SQP       | Constrained single objective optimisation under uncertainty using ensemble-based sequential quadratic programming              |
| PESTPP-PSO       | Single and multiple objective optimisation using particle swarm optimisation                                  |

Table 1.1. Programs comprising the PEST++ suite.

As well as containing a built-in parallel run manager and using template and instruction files for non-intrusive communication with a model, the programs listed in Table 1.1 have other commonalities. They all manipulate model parameters (which sometimes play the roles of decision variables). Most of them quantify mismatch between model outputs and field data. Information on parameters and field data is obtained from a PEST control file. So too is information that controls the way in which their algorithms operate.

Use of a PEST control file for storage of parameter, observation and control data was an important design consideration for the original version of PESTPP-GLM. This allowed interchangeable use with PEST. This remains a consideration for many members of the PEST++ suite.

When reading a PEST control file, most programs of the PEST++ suite obtain the values of control variables that are unique to that program from lines within the PEST control file that begin with the “++” string. PEST, and most of its associated utility software, ignores these lines. Interoperability of the PEST and PEST++ suites is thereby maintained.

If salient to the tasks which they implement, members of the PEST++ suite write two other file types that are compatible with PEST-suite files that hold the same information. These are parameter value files (i.e., PAR files) and Jacobian matrix files (i.e., JCO files). This, together with compatibility of the PEST control file, allows utilities which support the use of PEST to perform the same roles for members of the PEST++ suite. See Doherty et al (2018c) for an overview of PEST utility support software.

## <a id='s5-2' />1.2 Software Installation

Copy PEST++ executable programs to a suitable folder on your hard disk. Then make sure that this folder is cited in the PATH environment variable, so that your computer can find them regardless of your current working folder.

Source code, Visual Studio solution files and UNIX makefiles for PEST++ suite programs are also freely available.

With the exception of PESTPP-PSO, the PEST++ tools are C++. Users who want to compile PEST++ need a C++17 compiler (for example MSVC, gcc or Intel C++) and CMake (version 3.15 or later). Users who want to compile PESTPP-PSO also need a Fortran compiler, enabled through the CMake *ENABLE_Fortran* option.

## <a id='s5-3' />1.3 This Document

This document constitutes a manual for programs of the PEST++ suite. As such, it records their capabilities and lists variables that control their operation. However, while it discusses the algorithms which they implement to some extent, it does not describe them in detail. Instead, reference is made to publications where these explanations are made. These texts thus constitute recommended reading for those who wish to take full advantage of PEST++ software. Another relevant publication is the “PEST Book” (Doherty, 2015). This provides an extensive theoretical overview of model calibration and linear/nonlinear predictive uncertainty analysis. It also discusses the role that modelling can play in environmental decision support.

To avoid excessive cross-referencing, parts of the PEST manual are reproduced in this document. This allows a user of the PEST++ suite to dispense with the need to read the manual for PEST in addition to the present text. However, the reader’s attention is drawn to Part 2 of the PEST manual (Doherty, 2018b) which describes PEST utility support software. Attention should also be given to documentation of the PEST Groundwater Data Utilities. At the time of writing, both of these utility suites are undergoing expansion in order to provide better support for members of the PEST++ suite.

PEST++ users should also be aware of setup and processing assistance provided by the Python PyEMU library. This is discussed by White et al (2016).

## <a id='s5-4' />1.4 A Model: Some Considerations

### <a id='s5-4-1' />1.4.1 Running a Model

In the course of estimating its parameters, optimising its decision variables, and/or computing sensitivities of model outputs to its parameters, members of the PEST++ suite must run a model many times. They can do this in “serial” (one at a time), or they can run the model parallel, distributed across several cores and/or multiple machines. In either case, the model is run by submitting its command line to the operating system through a so-called “system call”. This call has the same effect as typing the name of the model (and any arguments required by the model which follow its name) in a command line window. Hence the model must be accessible to a user (and therefore to the pertinent PEST++ program) through the command line. Ideally, the folder (i.e., the directory) in which the model executable resides should be featured in the PATH environment variable so that the operating system knows where to find it.

Some models are not accessible to a user in this way because they can only be run through their own model-specific, graphical user interface; they may be called as a dynamic linked library (e.g., DLL) by this interface. Models which can only be accessed in this way cannot be used with members of the PEST++ suite unless a “driver” program is available (or written) that can call the DLL.

Nevertheless, there is a considerable amount of flexibility in what constitutes “a model” that can be run by programs of the PEST++ suite. A model can be a batch script (on a WINDOWS system) a shell script (on a UNIX system), or a python script (on either system). These scripts can be used to run one or a number of executable programs in succession. Hence, for example, a numerical simulator can be accompanied by pre-processors and postprocessors. The former may manipulate parameters (for example, it may interpolate the values of pilot point parameters to the cells of a model grid), while the latter may manipulate model outputs (for example, it may interpolate model outputs from grid cell centres to the locations of observation points). Alternatively, or as well, the model may actually be comprised of a number of simulators which are run in succession (for example, a flow model followed by a contaminant transport model).

Where simulators and pre/postprocessors are accessed through a script, it is a good idea to commence such a script with commands to delete all files which are written by one executable program and then read by another. Thus, if the first executable program fails to run, the second executable program will not read an old file generated by the first executable program, mistaking it for a new one. It will therefore crash, as will all succeeding executable programs. Some or all of the files which must be read by the PEST++ program which commissioned the model run will then be absent; members of the PEST++ suite delete these files before they run the model. The PEST++ program will then cease execution gracefully with an appropriate error message.

Sometimes, in the WINDOWS environment, a model whose execution is initiated from the command line, or through a system call, returns control to the calling program (or to the user prompt) immediately, even though the model is still running. This would cause the PEST++ program which instigated the model run to look for the model’s output files, thinking that its execution was finished. This can be prevented by using the “start /w” command. Type

start /?

at the command line prompt for “start” command details.

If, on commencement of execution, a model prompts the user for keyboard input, this situation can be easily accommodated through input redirection in the batch or shell script environment. The keyboard responses to a model’s prompts can be placed in a text file. Suppose that this file is named *model.inp*. Suppose also that the name of the model executable file is *model.exe*, or simply *model* on a UNIX platform. Then if the model is run using the command

model \< model.inp

the model will look to file *model.inp*, rather than to the keyboard, for its input. A PEST++ program can therefore run the model without the need for any user involvement. On UNIX-based platforms, if the forward run command is a binary or script located in the directory where PEST++ is running, it may be necessary to add a preceding “./” (dot forward slash).

### <a id='s5-4-2' />1.4.2 Model Input and Output Files

As already discussed, programs of the PEST++ suite interact with a model through the model’s own input and output files; these constitute their non-intrusive interface with the model. A model can have many input files and many output files. PEST++ programs can interact with all of these; the number of input and output files does not matter.

A PEST++ user must prepare so-called “template files”, based on model input files, to allow programs of the PEST++ suite to recognise those parts of a model input file which it must change before running the model. Alterations to a model’s input file are only required for the purpose of providing the model with a set of parameter values which are appropriate for a particular model run. A thus-altered model input file must be an ASCII file; it cannot be a binary file. Hence even if a particular model reads much of its input dataset from one or more binary files, the file or files which contain parameter values must be ASCII (i.e., text) files. A script must make the conversion from those text files to actual model input binary files. 

Similar considerations apply to model output files. Programs of the PEST++ suite read numbers from model output files using directives contained in so-called “instruction files”. The files from which these numbers are read must be ASCII files. If the model writes its outputs to a binary file, then a postprocessor which follows the model in a batch or script file must be used to rewrite pertinent model outputs in ASCII format.

Template and instruction files are described in detail in the next chapter.

### <a id='s5-4-3' />1.4.3 Differentiability of Model Outputs

Tasks performed by some (but not all) members of the PEST++ suite include regularised inversion, linear parameter and predictive uncertainty analysis, and nonlinear optimisation (under uncertainty) through sequential linear programming. These methods can be used to manipulate large numbers of parameters and/or decision variables. Some of them rely on partial derivatives of model outputs with respect to adjustable parameters or decision variables, for the purpose of estimating these parameters or optimising these decision variables. Where needed, PEST++ programs calculate these derivatives using finite differences; a PEST++ program varies a parameter or decision variable incrementally, and then divides the incremental change in pertinent model outputs by the incremental change in the parameter or decision variable to approximate the partial derivative.

If numbers calculated by a model are not continuous functions of the model’s parameters or decision variables this process fails. Non-continuity of model outputs with respect to parameters/decision variables can be an outcome of poor model design, or it can be an inadvertent outcome of numerical difficulties that a model may experience – particularly if it employs an iterative scheme to solve the equations which describe the processes which it simulates.

Often some simple steps can (and should) be taken to make use of a model more tractable when it is deployed in conjunction with those members of the PEST++ suite which require continuity of model outputs with respect to adjustable parameters or decision variables. Model-calculated numbers which PEST++ programs read should be recorded on model output files with as much numerical precision as the model allows (seven significant figures if the model uses single precision arithmetic). When a PEST++ program computes a derivative using finite differences, it must subtract numbers which are very similar. Leading significant figures are lost in this process, leaving only the trailing significant figures to carry the value of the derivative. If these are absent from a number, then finite-difference derivatives lose their integrity.

Similarly, convergence criteria of iterative solvers employed by a model should be set tightly. The loss of significant figures incurred by loose convergence matters little in many modelling contexts. However, this can inflict a heavy cost on finite-difference derivatives. Sometimes it may be necessary to limit the use of model numerical devices such as adaptive time stepping if it is felt that they may unwittingly contribute alterations to model outputs that do not arise exclusively from alterations to the values of model parameters or decision variables.

If a PEST++ program which relies on partial derivatives fails to perform well, this may indicate that the integrity of these derivatives is questionable. This can be checked using the JACTEST utility provided with the PEST suite. If derivatives fail the test, then there may be no alternative but to attempt the same task using another methodology that does not require derivatives of model outputs with respect to parameters/decision variables. Both the PEST++ and PEST suites provide global optimisers. The PEST++ suite also provides the PESTPP-IES iterative ensemble smoother whose performance is not hampered by poor numerical derivatives.

### <a id='s5-4-4' />1.4.4 Observations and Predictions

The numbers that PEST++ suite programs read from model output files often (but not always) have measured real-world counterparts. Collectively these numbers comprise a calibration dataset. Sometimes, however, numbers of interest that are read from model output files may comprise predictions for which there are no measured counterparts.

In PEST and PEST++ parlance, any number that is read from a model output file is referred to as “an observation”. “Measured” counterparts to these numbers are provided in the PEST control file. If a measurement is given a weight of zero, it is not actually compared with a model output; the corresponding model output is thus read for its own sake. Hence some “observations” that are provided in a PEST control file can actually be model predictions. As such, they can feature in linear and nonlinear predictive uncertainty analysis, and/or can be used by pertinent PEST utilities and PyEMU functions for purposes such as data worth analysis.

# <a id='s6' />2.  The PEST(++) Model Interface

## <a id='s6-1' />2.1 Introduction

This chapter reproduces material from the seventh edition of the PEST manual. This reflects the fact that programs of both the PEST and PEST++ suites employ template and instruction files as the basis for their non-intrusive model interface.

## <a id='s6-2' />2.2 PEST++ Input Files

Programs of both the PEST and PEST++ suites require three types of input file. These are:

- template files, one for each model input file in which parameters or decision variables reside;

- instruction files, one for each model output file from which numbers must be read; and

- a control file, supplying the PEST or PEST++ program with the names of all template and instruction files, the names of corresponding model input and output files, the values of control variables, initial parameter values, measurement values, weights, etc.

This chapter describes the first two of these file types in detail; the PEST control file is discussed later in this manual. Template files and instruction files can be written using a general-purpose text editor following specifications set out in this chapter. Alternatively, they can be written using special-purpose software that is specific to a particular modelling application. Once built, they can be checked for correctness and consistency using the utility programs TEMPCHEK, INSCHEK and PESTCHEK supplied with the PEST suite. These are documented in part II of the PEST manual (Doherty, 2018b). Alternatively, PyEMU also provides functionality to check these files (White et al., 2016).

In order to make the remainder of this chapter easier to read, the word “parameter” will be used to denote both a parameter and a decision variable. The word “observation” will be used to denote a number that is read from a model output file. A field measurement may correspond to this number; in this case the number read from the model output file is the model-generated counterpart of this measurement. In other cases, the number extracted from a model output file may be a model prediction to which a constraint is applied (by PESTPP-OPT), a model prediction for which sensitivities are required (by PESTPP-GLM, PESTPP-SEN, PEST utilities and PyEMU), or simply a model output of interest.

## <a id='s6-3' />2.3 Template Files

### <a id='s6-3-1' />2.3.1 Model Input Files

Whenever a PEST++ program runs a model, as it must do many times in the course of carrying out the parameter estimation, uncertainty analysis, or optimisation process for which it was designed, it must first write the values of parameters to the model input files which hold them. The model can thus access these values as it would on any other occasion that it is run.

A model may read many input files; however, a template is needed only for those input files which contain parameters.

Programs of the PEST++ suite can only write parameters to ASCII (i.e., text) input files. If a model requires a binary input file, you must write a program which translates data written to an ASCII file to the binary form expected by the model. The translator program, and then the model, can be run in sequence by listing them in a batch or script file which the PEST++ program runs as “the model”. The ASCII input file to the translator program will then become a model input file as far as PEST++ programs are concerned; a template is required for this file.

It is suggested that template files be provided with the extension *.tpl* in order to distinguish them from other types of file.

### <a id='s6-3-2' />2.3.2 An Example

A template file receives its name from the fact that it is simply a replica of a model input file, except that the space occupied by each parameter in the latter file is replaced by a sequence of characters which identify the space as belonging to that parameter.

Consider the model input file shown in figure 2.1; this file supplies data to a program which computes the “apparent resistivity” on the surface of a layered half-space for different surface electrode configurations. Suppose that we wish to use this program (i.e., model) in an inversion process through which properties of each of three half-space layers are estimated from apparent resistivity data collected on the surface of the half-space. The parameters for which we want estimates are the resistivity and thickness of the upper two layers and the resistivity of the third (its thickness is infinite). A suitable template file appears in figure 2.2.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
MODEL INPUT FILE<br>
3, 19 no. of layers, no. of spacings<br>
1.0, 1.0 resistivity, thickness: layer 1<br>
40.0, 20.0 resistivity, thickness: layer 2<br>
5.0 resistivity: layer 3<br>
1.0 electrode spacings<br>
1.47<br>
2.15<br>
3.16<br>
4.64<br>
6.81<br>
10.0<br>
14.9<br>
21.5<br>
31.6<br>
46.4<br>
68.1<br>
100<br>
149<br>
215<br>
316<br>
464<br>
681<br>

1000<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.1. A model input file.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
ptf ~<br>
MODEL INPUT FILE<br>
3, 19 no. of layers, no. of spacings<br>
~res1 ~,~t1 ~ resistivity, thickness: layer 1<br>
~res2 ~,~t2 ~ resistivity, thickness: layer 2<br>
~res3 ~ resistivity: layer 3<br>
1.0 electrode spacings<br>
1.47<br>
2.15<br>
3.16<br>
4.64<br>
6.81<br>
10.0<br>
14.9<br>
21.5<br>
31.6<br>
46.4<br>
68.1<br>
100<br>
149<br>
215<br>
316<br>
464<br>
681<br>

1000<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.2. A template file.

### <a id='s6-3-3' />2.3.3 The Parameter Delimiter

As figure 2.2 shows, the first line of a template file must contain the letters “ptf” followed by a space, followed by a single character (“ptf” stands for “<u>P</u>EST <u>t</u>emplate <u>f</u>ile”). The character following the space is the “parameter delimiter”. In a template file, a “parameter space” is identified as the set of characters between and including a pair of parameter delimiters. When a PEST or PEST++ program writes a model input file based on a template file, it replaces all characters between and including these parameter delimiters by a number representing the current value of the parameter that owns the space; that parameter is identified by name within the parameter space, between the parameter delimiters.

You must choose the parameter delimiter yourself. However, your choice is restricted; the characters \[a-z\], \[A-Z\] and \[0-9\] are invalid. *The parameter delimiter character must appear nowhere within the template file except in its capacity as a parameter delimiter*, for whenever a PEST++ program encounters that character in a template file it assumes that it is defining a parameter space.

### <a id='s6-3-4' />2.3.4 Parameter Names

All parameters are referenced by name. Parameter references are required both in template files (where the locations of parameters on model input files are identified), and in the PEST control file (where parameter initial values, lower and upper bounds and other information are provided). Programs of the PEST suite require that parameter names be from 1 to 12 characters in length; however, parameter name lengths are unlimited in the programs of the PEST++ suite. Any characters in a parameter name are legal except for the space character and the parameter delimiter character. Parameter names are case-insensitive.

Each parameter space is defined by two parameter delimiters; the name of the parameter to which the space belongs must be written between the two delimiters.

If a model input file is such that the space available for writing a certain parameter is limited, the parameter name may need to be short in order that both the name and the left and right delimiters can be written within the limited space available. The minimum allowable parameter space width is thus three characters, one character for each of the left and right delimiters, and one for the parameter name.

### <a id='s6-3-5' />2.3.5 Setting the Parameter Space Width 

In general, the wider is a parameter space (up to a certain limit - see below), the better it is, for numbers can be represented with greater precision in wider spaces than they can be in narrower spaces. However, unlike the case of model-generated observations where maximum precision is crucial to obtaining usable finite-difference derivatives (see section 3.3.5), PEST++ programs can adjust to limited precision in the representation of parameters on model input files, as long as enough precision is employed such that a parameter value can be distinguished from the value of that same parameter incremented for derivatives calculation. Hence, beyond a certain number of characters, the exact number depending on the parameter value and the size and type of parameter increment employed, extra precision is not critical. Nevertheless, it is good practice to endow parameter values with as much precision as the model is capable of reading them with, so that they can be provided to the model with the same precision with which they are calculated by programs of the PEST++ suite.

Generally, a model reads numbers from an input file in either of two ways, namely from specified fields, or as a sequence of numbers, each of which may be of any length; the latter method is often referred to as “free field” input or as “list-directed” input. If the model uses the former method, then somewhere within the model program the format (i.e., field specification) for data entry is defined for every number which must be read in this fashion.

The FORTRAN code of figure 2.3 directs a program to read five real numbers. The first three are read using a format specifier, whereas the last two are read in free field fashion.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>READ(20,100) A,B,C<br>

100 FORMAT(3F10.0)<br>

READ(20,*) D,E<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.3. Formatted and free field input.

The relevant part of the model input file may be as illustrated in figure 2.4.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
6.32 1.42E-05123.456789<br>

34.567, 1.2E17<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.4. Numbers read using the code of figure 2.3.

Notice how no whitespace or comma is needed between numbers which are read using a field specifier. The format statement labelled “100” in figure 2.3 directs that variable *A* be read from the first 10 positions on the line, that variable *B* be read from the next 10 positions, and that variable *C* be read from the 10 positions thereafter. When the program reads any of these numbers it is unconcerned as to what characters lie outside of the field on which its attention is currently focussed. However, the numbers to be read into variables *D* and *E* must be separated by whitespace or a comma in order that the program knows where one number ends and the next number begins.

Suppose all of variables *A* to *E* are model parameters, and that a PEST++ program has been assigned the task of estimating them. For convenience we provide the same names for these parameters as those that are used by the model code (this, of course, will not normally be the case). The template fragment corresponding to figure 2.4 may then be as set out in figure 2.5. Notice how the parameter space for each of parameters *A*, *B* and *C* is 10 characters wide, and that the parameter spaces abut each other in accordance with the expectations of the model as defined through the format specifier of figure 2.3. If the parameter space for any of these parameters is greater than 10 characters in width, then the PEST++ program, when it replaces each parameter space by the current parameter value, would construct a model input file which would be incorrectly read by the model. (You could have designed parameter spaces to be less than 10 characters wide if you wished, as long as you placed enough whitespace between each parameter space in order that the number which will replace each such space when the PEST++ program writes the model input file falls within the field expected by the model. However, defining the parameter spaces in this way would achieve nothing, as there would be no advantage in using less than the full 10 characters allowed by the model.)

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
~ A ~~ B ~~ C ~<br>
~ D ~, ~ E ~<br>
</th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.5. Fragment of a template file corresponding to parameters represented in figure 2.4.

Parameters *D* and *E* are treated very differently to parameters *A*, *B* and *C*. As figure 2.3 shows, the model simply expects two numbers in succession. If the spaces for parameters *D* and *E* appearing in figure 2.5 are replaced by two numbers (each will be 13 characters long) the model’s requirement for two numbers in succession separated by whitespace or a comma will have been satisfied, as will the preference for maximum precision.

Comparing figures 2.4 and 2.5, the spaces for parameters *D* and *E* on the template file are greater than the spaces occupied by the corresponding numbers on the model input file from which the template file was constructed; the same applies for the parameter spaces defined in figure 2.2 pertaining to the model input file of figure 2.1. In most cases of template file construction, a model input file will be used as the starting point. In such a file, numbers read using free field input will often be written with trailing zeros omitted. In constructing the template file, you should recognise which numbers are read using free field input and expand the parameter space (to the right) accordingly beyond the original number, making sure to leave whitespace or a comma between successive spaces, or between a parameter space and a neighbouring character or number.

Similarly, numbers read through field-specifying format statements may not occupy the full field width in a model input file from which a template file is being constructed (e.g., variable *A* in figure 2.4). In such a case you should, again, expand the parameter space beyond the extent of the number (normally to the left of the number only) until the space coincides with the field defined in the format specifier with which the model reads the number. (If you are not sure of this field because the model manual does not inform you of it, or you do not have the model’s source code, you will often, nevertheless, be able to make a pretty good guess as to what the field width is. As long as the parameter space you define does not transgress the bounds of the format-specified field, and the space is wide enough to allow discrimination between a parameter value and an incrementally varied parameter value, this is good enough.)

### <a id='s6-3-6' />2.3.6 How a Parameter Space is Filled with a Number

Programs of the PEST++ suite write as many significant figures to a parameter space as they can. They do this so that even if a parameter space must be small in order to satisfy the input field requirements of a model, there is still every chance that a parameter value can be distinguished from its incrementally varied counterpart so as to allow proper derivatives calculation with respect to that parameter. Also, as has already been discussed, even though PEST++ programs adjust their internal representation of a parameter value to the precision with which the model can read it so that the PEST++ program and the model are using the same number, in general more precision is better.

PEST provides two control variables, PRECIS and DPOINT, that affect the manner in which numbers fill a parameter space. These can optimise representation of numbers that are written to parameter spaces that are very broad or very narrow. Programs of the PEST++ suite do not use these control variables. Instead, the PEST++ suite declares PRECIS to be exclusively “double”. Furthermore, when *fill_tpl_zeros* is true, numbers are padded to the left with zeroes to fill the space (for example, “000001.2345678901234e+001”). Testing has indicated that most numerical models, as well as pre- and post-processing codes (written in languages such as Python) tolerate this padding. This padding is off by default.

In some settings, the model (or its pre-processors) may not tolerate scientific notation representation of numbers. In this case, users can employ the *tpl_force_decimal* option to force template files to be filled with decimal format numbers. This option is off by default.

### <a id='s6-3-7' />2.3.7 Multiple Occurrences of the Same Parameter

The same parameter can appear multiple times on the same template file. It can also appear on multiple template files that are used to transfer numbers to multiple model input files. Where a parameter appears multiple times, and the width of the parameter space differs between these multiple occurrences, the representation of the parameter will nevertheless be the same as it is written to each parameter space. This representation will accord with the shortest of the parameter spaces.

Programs of the PEST++ suite require that each parameter cited in a PEST control file be cited on one or more template files. Conversely, they require that any parameter that is cited in a template file be cited in the PEST control file.

### <a id='s6-3-8' />2.3.8 Preparing a Template File

Preparation of a template file is a simple procedure. For most models it can be done in a matter of moments using a text editor to replace parameter values on a typical model input file by their respective parameter space identifiers.

Once a template file has been prepared, it can be checked for correctness using the utility program TEMPCHEK supplied with PEST; see part II of the PEST manual. TEMPCHEK also has the ability to write a model input file on the basis of a template file and a user-supplied list of parameter values. If you then run your model, providing it with such a TEMPCHEK-prepared input file, you can verify that the model has no difficulties in reading input files written by a program from the PEST++ suite.

Note that TEMPCHEK, like PEST, sets a 12-character limit on the length of parameter names. The `check_interface()` function in pyEMU is another option if using longer parameter names.

## <a id='s6-4' />2.4 Instruction Files

Of the possibly voluminous amounts of information that a model may write to its output file(s), PEST++ programs are interested in only a few numbers. As has already been discussed, these can be numbers for which corresponding field or laboratory data are available. Alternatively, they can be model predictions of particular interest, model-calculated values to which optimisation constraints must be applied, model outputs for which sensitivities with respect to parameters are required, or simply model outputs whose values you need to know. These particular model-generated numbers are referred to as “observations” or “model-generated observations” in the discussion which follows.

For every model output file containing observations, you must provide an instruction file containing the directions which PEST++ programs must follow in order to read that file.

Some models write some or all of their output data to the terminal. You can redirect this screen output to a file using the “\>” symbol. You can teach a PEST++ program how to read this file using a matching instruction file in the usual manner.

It is suggested that instruction files be provided with the extension *.ins* in order to distinguish them from other types of files.

### <a id='s6-4-1' />2.4.1 Precision in Model Output Files

If there are any control variables which allow you to vary the precision with which a model’s output data are written, these should be adjusted such that model outputs which are read by PEST++ programs are recorded with maximum available precision. This applies particularly to members of the PEST++ suite which calculate finite difference derivatives, notably PESTPP-GLM and PESTPP-OPT. Unlike parameter values, for which precision is important but not essential, precision in the representation of model-generated observations is crucial for calculation of numerical derivatives. These are calculated by subtracting model-generated numbers of similar magnitude from each other. Subtraction involves loss of precision if differences are small. Unless the numbers which are read from model output files are represented with maximum precision on those files, loss of precision incurred through subtraction may be sufficient to invalidate thus-calculated derivatives. The algorithm which uses these derivatives may fail as a result.

### <a id='s6-4-2' />2.4.2 How Model Output Files are Read

A program of the PEST++ suite must be taught how to read a model output file, and how to identify the numbers that it must extract from that file. For this to happen, model output files read by PEST++ programs must be text files; they cannot be binary files. If your model produces only binary files, you must write a simple program which reads this binary data and rewrites it in ASCII form; PEST++ programs can then search the ASCII file for the numbers they need.

Unfortunately, numbers cannot be read from model output files using the template concept. This is because many models cannot be relied upon to produce an output file of identical structure on each model run. So instead of using an output file template, you must provide programs of the PEST++ suite with a list of instructions on how to find observations on an output file. Basically, programs which use instruction files find observations on a model output file in the same way that a person does. A person runs his/her eye down the file looking for something which he/she recognises - a “marker”; if this marker is properly selected, observations can usually be linked to it in a simple manner. For example, if you are looking for the outcome of a model’s deliberations at an elapsed time of 100 days, you may instruct a PEST++ program to read the model’s output file looking for the following marker:

STRESS CALCULATED AT FINITE ELEMENT NODES: ELAPSED TIME = 100 DAYS

A particular model output which you must read may then be found, for example, between character positions 23 and 30 on the 4th line following the above marker, or as the 5th item on the 3rd line after the marker, etc. For simple models, especially “home-made”, single-purpose models where little development time has been invested in highly descriptive output files, no markers may be necessary, the default initial marker being the top of the file.

Markers can be of either primary or secondary type. PEST++ programs use a primary marker as they scan the model output file line by line, looking for a reference point for subsequent observation identification or further scanning. A secondary marker is used as a reference point as a single line is examined from left to right.

### <a id='s6-4-3' />2.4.3 An Example Instruction File

Figure 2.6 shows an output file written by the model whose input file appears in figure 2.1. Suppose that we wish to estimate the parameters appearing in the template file of figure 2.2 (i.e., the resistivities of the three half-space layers and the thicknesses of the upper two) by comparing apparent resistivities generated by the model with a set of apparent resistivities provided by field measurements. Then we need to provide instructions which teach PEST++ programs how to read each of the apparent resistivities appearing in figure 2.6. An appropriate instruction file is shown in figure 2.7.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
SCHLUMBERGER ELECTRIC SOUNDING<br>
Apparent resistivities calculated using the linear filter method<br>
electrode spacing apparent resistivity<br>
1.00 1.21072<br>
1.47 1.51313<br>
2.15 2.07536<br>
3.16 2.95097<br>
4.64 4.19023<br>
6.81 5.87513<br>
10.0 8.08115<br>
14.7 10.8029<br>
21.5 13.8229<br>
31.6 16.5158<br>
46.4 17.7689<br>
68.1 16.4943<br>
100. 12.8532<br>
147. 8.79979<br>
215. 6.30746<br>
316. 5.40524<br>
464. 5.15234<br>
681. 5.06595<br>

1000. 5.02980<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.6. A model output file.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
pif @<br>
@electrode@<br>
l1 [ar1]21:27<br>
l1 [ar2]21:27<br>
l1 [ar3]21:27<br>
l1 [ar4]21:27<br>
l1 [ar5]21:27<br>
l1 [ar6]21:27<br>
l1 [ar7]21:27<br>
l1 [ar8]21:27<br>
l1 [ar9]21:27<br>
l1 [ar10]21:27<br>
l1 [ar11]21:27<br>
l1 [ar12]21:27<br>
l1 [ar13]21:27<br>
l1 [ar14]21:27<br>
l1 [ar15]21:27<br>
l1 [ar16]21:27<br>
l1 [ar17]21:27<br>
l1 [ar18]21:27<br>

l1 [ar19]21:27<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.7. A PEST instruction file.

### <a id='s6-4-4' />2.4.4 The Marker Delimiter

The first line of an instruction file must begin with the three letters “pif” which stand for “<u>P</u>EST <u>i</u>nstruction <u>f</u>ile”. Then, after a single space, must follow a single character, the marker delimiter. The role of the marker delimiter in an instruction file is not unlike that of the parameter delimiter in a template file. Its role is to define the extent of a marker; a marker delimiter must be placed just before the first character of a text string comprising a marker and immediately after the last character of the marker string. In treating the text between a pair of marker delimiters as a marker, PEST++ programs do not try to interpret this text as an instruction.

You can choose the marker delimiter character yourself; however, your choice is limited. A marker delimiter must not be one of the characters A - Z, a - z, 0 - 9, !, \[, \], (, ), :, the space or tab characters, or &; the choice of any of these characters may result in confusion, as they may occur elsewhere in an instruction file in a role other than that of marker delimiter. The character you choose as the marker delimiter should not occur within the text of any markers as this, too, will cause confusion.

### <a id='s6-4-5' />2.4.5 Observation Names

In the same way that each parameter must have a unique name, so too must each observation be provided with a unique name. For PEST, observation names must be 20 characters or less in length; for programs of the PEST++ suite, they are unlimited. Observation names must not contain whitespace or the marker delimiter. In the fixed and semi-fixed forms, the name ends at the first closing bracket (\] or \) respectively, so that bracket cannot appear in the name. Names are not case sensitive.

As discussed above, a parameter name can occur more than once within a parameter template file; PEST++ programs simply replace each parameter space in which the name appears with the current value of the pertinent parameter. However, the same does not apply to an observation name. Every observation is unique and must have a unique observation name. In figure 2.7, observations are named “ar1”, “ar2” etc. These same observation names must also be cited in the PEST control file where measurement values and weights are provided.

There is one observation name, however, to which these rules do not apply, namely the dummy observation name “dum”. This name can occur many times, if necessary, in an instruction file; it signifies to a PEST++ program that, although the observation is to be located as if it were a normal observation, the number corresponding to the dummy observation on the model output file is not actually matched with any laboratory or field measurement. Hence an observation named “dum” must not appear in a PEST control file. As is illustrated below, the dummy observation is simply a device for model output file navigation.

### <a id='s6-4-6' />2.4.6 The Instruction Set

Each of the available instructions is now described in detail. When creating your own instruction files, the syntax provided for each instruction must be followed exactly. If a number of instruction items appear on a single line of an instruction file, these items must be separated from each other by at least one space. Instructions pertaining to a single line on a model output file are written on a single line of a PEST instruction file. Thus, the start of a new instruction line signifies that a PEST++ program must read at least one new model output file line; just how many lines it needs to read depends on the first instruction on the new instruction line. If the first instruction on the new line is the character “&”, however, the new instruction line is simply a continuation of the old one. Like all other instruction items, the “&” character used in this context must be separated from its following instruction item by at least one space.

Programs of the PEST++ suite read a model output file in the forward (top-to-bottom) direction, looking to the instructions in the instruction file to tell it what to do next. Instructions should be written with this in mind; an instruction cannot direct a PEST++ program to “backtrack” to a previous line on the model output file. Also, because PEST++ programs process model output file lines from left to right, an instruction cannot direct this program backwards to an earlier part of a model output file line than the part of the line to which its attention is currently focussed as a result of the previous instruction.

**Primary**
Unless it is a continuation of a previous line, each instruction line must begin with either of two instruction items, namely a primary marker or a line advance item. The primary marker has already been discussed briefly. It is a string of characters, bracketed at each end by a marker delimiter. If a marker is the first item on an instruction line, then it is a primary marker; if it occurs later in the line, following other instruction items, it is a secondary marker, the operation of which is discussed below.

On encountering a primary marker in an instruction file, a PEST++ program reads the model output file, line by line, searching for the string between the marker delimiter characters. When it finds the string it places its “cursor” at the last character of the string. (this cursor is never actually seen by the user; it simply marks the point of current processing of the model output file.) This means that if any further instructions on the same instruction line as the primary marker require further processing of this line, that processing must pertain to parts of the model output file line following the string identified as the primary marker.

If there are blank characters in a primary (or secondary) marker, exactly the same number of blank characters is expected in the matching string on the model output file.

Often, as in figure 2.7, a primary marker will be part or all of some kind of header or label; such a header or label often precedes a model’s listing of the outcomes of its calculations, and thus makes a convenient reference point from which to search for the latter. The search for a primary marker is a time-consuming process, however, as each line of the model output file must be individually read and scanned for the marker. Hence if the same observations are always written to the same lines of a model output file (these lines being invariant from model run to model run), you should use the line advance item in preference to a primary marker.

A primary marker may be the only item on an instruction line, or it may precede a number of other items directing further processing of the line containing the marker. In the former case the purpose of the primary marker is simply to establish a reference point for further downward movement within the model output file as set out in subsequent instruction lines.

Primary markers can provide a useful means of navigating a model output file. Consider the extract from a model output file shown in figure 2.8 (the dots replace one or a number of lines not shown in the example in order to conserve space). The instruction file extract shown in figure 2.9 provides a means to read the numbers comprising the third solution vector. Notice how the “SOLUTION VECTOR” primary marker is preceded by the “PERIOD NO. 3” primary marker. The latter marker is used purely to establish a reference point from which a search can be made for the “SOLUTION VECTOR” marker; if this reference point were not established (using either a primary marker or line advance item) the program which is perusing the file would read the solution vector pertaining to a previous time period.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
TIME PERIOD NO. 1 --->;<br>
.<br>
.<br>
SOLUTION VECTOR:<br>
1.43253 6.43235 7.44532 4.23443 91.3425 3.39872<br>
.<br>
.<br>
TIME PERIOD NO. 2 --->;<br>
.<br>
.<br>
SOLUTION VECTOR<br>
1.34356 7.59892 8.54195 5.32094 80.9443 5.49399<br>
.<br>
.<br>
TIME PERIOD NO. 3 --->;<br>
.<br>
.<br>
SOLUTION VECTOR<br>

2.09485 8.49021 9.39382 6.39920 79.9482 6.20983<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.8. Extract from a model output file.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
pif *<br>
.<br>
.<br>
*PERIOD NO. 3*<br>
*SOLUTION VECTOR*<br>
l1 (obs1)5:10 (obs2)12:17 (obs3)21:28 (obs4)32:37 (obs5)41:45<br>
&amp; (obs6)50:55<br>
.<br>

.<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.9. Extract from an instruction file.

**Line**
The syntax for the line advance item is “l*n*” where *n* is the number of lines to advance; the “l” is “el”, the twelfth letter of the alphabet, not “one”. The line advance item must be the first item of an instruction line; it and the primary marker are the only two instruction items which can occupy this initial spot. As was explained above, the initial item in an instruction line is always a directive to move at least one line further in perusal of a model output file (unless it is a continuation character). In contrast to the use of a primary marker, however, a PEST++ program does not need to examine the entirety of each model output file line as it advances forward in the file. It simply moves forward *n* lines, placing the processing cursor just before the beginning of this new line, this point becoming the new reference point for further processing of the model output file.

Normally a line advance item is followed by other instructions. However, if the line advance item is the only item on an instruction line this does not break any syntax rules.

In figure 2.6 model-calculated apparent resistivities are written on consecutive lines. Hence before reading each observation, the program reading the file is instructed to move to the beginning of a new line using the “l1” line advance item; see figure 2.7.

If a line advance item leads the first line of a PEST instruction file, the reference point for line advance is taken as a “dummy” line just above the first line of the model output file. Thus, if the first instruction line begins with “l1”, processing of the model output file begins on its first line; similarly, if the first instruction line begins with “l8”, processing of the model output file begins at its eighth line.

**Secondary**
A secondary marker is a marker which does not occupy the first position of a PEST instruction line. Hence it does not direct the PEST++ program which reads the file to move downwards in the model output file (though it can be instrumental in achieving this - see below); instead, it instructs this program to move its cursor along the current model output file line until it finds the secondary marker string, and to place its cursor on the last character of that string ready for subsequent processing of that line.

Figure 2.10 shows an extract from a model output file while figure 2.11 shows the instructions necessary to read the potassium concentration from this output file. A primary marker is used to place the cursor on the line above that on which the calculated concentrations are recorded for the distance in which we are interested. Then the program which reads the file is directed to advance one line and read the number following the “K:” string in order to find an observation named “kc”; the exclamation marks surrounding “kc” will be discussed shortly.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>.<br>

.<br>
DISTANCE = 20.0: CATION CONCENTRATIONS:-<br>
Na: 3.49868E-2 Mg: 5.987638E-2 K: 9.987362E-3<br>
.<br>

.<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.10. Extract from a model output file.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
pif ~<br>
.<br>
.<br>
~DISTANCE = 20.0~<br>
l1 ~K:~ !kc!<br>
.<br>

.<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.11. Extract from an instruction file.

A useful feature of secondary marker functionality is illustrated in figures 2.12 and 2.13 which represent a model output file extract and a corresponding instruction file extract, respectively. If a particular secondary marker is preceded only by other markers (including, perhaps, one or a number of secondary markers and certainly a primary marker), and the text string corresponding to that secondary marker is not found on a model output file line on which the previous markers’ strings have been located, a PEST++ program will assume that it has not yet found the correct model output line and resume its search for a line which holds the text pertaining to all three markers. Thus, the instruction “%TIME STEP 10%” will cause this program to pause on its downward journey through the model output file at the first line illustrated in figure 2.12. However, when it does not find the string “STRAIN” on the same line, it re-commences its perusal of the model output file, looking for the string “TIME STEP 10” again. Eventually it finds a line containing both the primary and secondary markers and, having done so, commences execution of the next instruction line.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
.<br>
.<br>
TIME STEP 10 (13 ITERATIONS REQUIRED) STRESS --->;<br>
X = 1.05 STRESS = 4.35678E+03<br>
X = 1.10 STRESS = 4.39532E+03<br>
.<br>
.<br>
TIME STEP 10 (BACK SUBSTITUTION) STRAIN --->;<br>
X = 1.05 STRAIN = 2.56785E-03<br>
X = 1.10 STRAIN = 2.34564E-03<br>
.<br>

.<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.12. Extract from a model output file.

If any instruction items other than markers precede an unmatched secondary marker, it will be assumed that the mismatch is an error condition; an appropriate error message will then be generated. Secondary markers may be used sequentially. For example, if the STRAIN variable is always in position 2, then the pertinent line in the instruction file of figure 2.13 could be replaced by "l1 %=% %=% !str1!".  This is handy for comma-delimited output files.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
pif %<br>
.<br>
.<br>
%TIME STEP 10% %STRAIN%<br>
l1 %STRAIN =% !str1!<br>
l1 %STRAIN =% !str2!<br>
.<br>

.<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.13. Extract from an instruction file.

**Whitespace**
The whitespace instruction is similar to the secondary marker in that it allows the user to navigate through a model output file line prior to reading a non-fixed observation (see below). It directs a PEST++ program to move its cursor forwards from its current position until it encounters the next blank character. The cursor is then moved forward again until it finds a nonblank character, with the cursor finally placed on the blank character preceding this nonblank character (i.e., on the last blank character in a sequence of blank characters) ready for the next instruction. The whitespace instruction is a simple “w”, separated from its neighbouring instructions by at least one blank space.

Consider the model output file line represented below.

MODEL OUTPUTS: 2.89988 4.487892 -4.59098 8.394843

The following instruction line directs a PEST++ program to read the fourth number on the above line.

%MODEL OUTPUTS:% w w w !obs1!

The instruction line begins with a primary marker, allowing this program to locate the above line on the model output file. After this marker is processed, the cursor rests on the “:” character of “OUTPUTS:”, i.e., on the last character of the marker string. In response to the first whitespace instruction, a PEST++ program finds the next whitespace and then moves its cursor to the end of this whitespace, i.e., just before the “2” of the first number on the above model output file line. The second whitespace instruction moves the cursor to the blank character preceding the first “4” of the second number on the above line; processing of the third whitespace instruction results in the cursor being moved to the blank character just before the negative sign. After the fourth whitespace instruction is implemented, the cursor rests on the blank character preceding the last number; the latter can then be read as a non-fixed observation (see below). Unlike PEST, PEST++ treats the comma (“,”) as a whitespace-type character, given its very common use. Additionally, PEST++ also supports an optional “++” argument *additional_ins_delimiters* that users can employ to include additional characters to treat as delimiters (in addition to space, tab, and comma). Using these additional delimiters makes instruction file processing much faster than using repeating secondary markers, especially for reading large CSV-format files.

**Tab**
The tab instruction places the cursor at a user-specified character position (i.e., column number) on the model output file line which is currently being processed. The instruction syntax is “tn” where *n* is the column number. The column number is obtained by counting character positions (including blank characters) from the left side of any line, starting at 1. Like the whitespace instruction, the tab instruction can be useful in navigating through a model output file line prior to locating and reading a non-fixed observation. For example, consider the following line from a model output file:

TIME(1): A = 1.34564E-04, TIME(2): A = 1.45654E-04, TIME(3): A = 1.54982E-04

The value of *A* at TIME(3) could be read using the instruction line:

l4 t60 %=% !a3!

Here it is assumed that the fourth line prior to the above line in the model output file was being currently processed; the marker delimiter character is assumed to be “%”. Implementation of the “t60” instruction places the cursor on the “:” following the “TIME(3)” string, for the colon is in the sixtieth character position of the above line. The PEST++ program is then directed to find the next “=” character. From there it can read the last number on the above line as a non-fixed observation (see below).

**Fixed**
An observation reference can never be the first item on an instruction line; either a primary marker or line advance item must come first in order to place the processing cursor on the line on which one or more observations may lie. If there is more than one observation on a particular line of the model output file, these observations must be read from left to right, backward movement along any line being disallowed.

Observations can be identified in one of three ways. The first way is to tell the PEST++ program that a particular observation can be found between, and including, columns *n*<sub>1</sub> and *n*<sub>2</sub> on the model output file line on which its cursor is currently resting. This is by far the most efficient way to read an observation value because the program that is reading the file does not need to do any searching; it simply reads a number from the space identified. Observations read in this way are referred to as “fixed observations”.

Figure 2.14 shows how the numbers listed in the third solution vector of figure 2.8 can be read as fixed observations. The instruction item informing the PEST++ program how to read a fixed observation consists of two parts. The first part consists of the observation name enclosed in square brackets, while the second part consists of the first and last columns from which to read the observation. No space must separate these two parts of the observation instruction; a space in an instruction file is always construed as marking the end of one instruction item and the beginning of another (unless the space lies between marker delimiters).

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
pif *<br>
.<br>
.<br>
*PERIOD NO. 3*<br>
*SOLUTION VECTOR*<br>
l1 [obs1]1:9 [obs2]10:18 [obs3]19:27 [obs4]28:36 [obs5]37:45<br>
&amp; [obs6]46:54<br>
.<br>

.<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.14. Extract from an instruction file.

Reading numbers as fixed observations is useful when the model writes its output in tabular form using fixed field width specifiers. However, you must be very careful when specifying the column numbers from which to read the number. The space defined by these column numbers must be wide enough to accommodate the maximum length that the number will occupy over the many model runs for which the PEST++ program will read the model’s output file; if it is not wide enough, the program which is reading the file may read only a truncated part of the number or omit a negative sign preceding the number. However, the space must not be so wide that it includes part of another number; in this case a run-time error will occur and the PEST++ program which is reading the file will terminate execution with an appropriate error message.

Where a model writes its results as an array of numbers, it is not an uncommon occurrence for these numbers to abut each other. Consider, for example, the following FORTRAN code fragment.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>A=1236.567<br>
B=8495.0<br>
C=-900.0<br>
WRITE(10,20) A,B,C<br>
20 FORMAT(3(F8.3))<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

The result is 1236.5678495.000-900.000. In this case there is no choice but to read these numbers as fixed observations. (Both of the alternative ways to read an observation require that the observation be surrounded by either whitespace or a string that is invariant from model run to model run and can thus be used as a marker.) Hence to read the above three numbers as observations *A*, *B* and *C* the following instruction line may be used.

l1 \[A\]1:8 \[B\]9:16 \[C\]17:24

If an instruction line contains only fixed observations there is no need for it to contain any whitespace or tabs; nor will there be any need for a secondary marker, (unless the secondary marker is being used in conjunction with a primary marker in determining which model output file line the processing cursor should settle on - see above). This is because these items are normally used for navigating through a model output file line prior to reading a non-fixed observation (see below); such navigation is not required to locate a fixed observation as its location on a model output file line is defined without ambiguity by the column numbers included within the fixed observation instruction.

**Semi-Fixed**
Figure 2.9 demonstrates the use of semi-fixed observations. Semi-fixed observations are similar to fixed observations in that two numbers are provided in the pertinent instruction item, the purpose of these numbers being to locate the observation’s position by column number on the model output file. However, in contrast to fixed observations, these numbers do not locate the observation exactly. When a PEST++ program encounters a semi-fixed observation instruction, it proceeds to the first of the two nominated column numbers and then, if this column is not occupied by a non-blank character, it searches the output file line from left to right beginning at this column number, until it reaches either the second identified column or a non-blank character. If it reaches the second column before finding a non-blank character, an error condition arises. However, if it finds a non-blank character, it then locates the nearest whitespace or comma (or additional instruction file delimiters) on either side of the character; in this way, it identifies one or a number of non-blank characters sandwiched between whitespace (“whitespace” includes the beginning and/or the end of the model output file line). It tries to read these characters as a number, this number being the value of the observation named in the semi-fixed observation instruction. The width of this number can be greater than the difference between the column numbers cited in the semi-fixed observation instruction.

Like a fixed observation, the instruction to read a semi-fixed observation consists of two parts, namely the observation name followed by two column numbers, the latter being separated by a colon; the column numbers must be in ascending order. However, for semi-fixed observations, the observation name is enclosed in round brackets rather than square brackets. Again, there must be no space separating the two parts of the semi-fixed observation instruction.

Reading a number as a semi-fixed observation is useful if you are unsure how large the representation of the number could stretch on a model output file as its magnitude grows and/or diminishes in a series of model runs; it is also useful if you do not know whether the number is left or right justified. However, you must be sure that at least part of the number will always fall between (and including) the two nominated columns and that, whenever the number is written and whatever its size, it will always be surrounded either by whitespace, comma (or additional delimiters) or by the beginning or end of the model output file line. If, when reading the model output file, a PEST++ program encounters only whitespace or comma between (and including) the two nominated column numbers, or if it encounters non-numeric characters or two number fragments separated by whitespace or comma, an error condition will occur and the program will terminate execution with an appropriate error message.

As for fixed observations, it is normally not necessary to have secondary markers, whitespace and tabs on the same line as a semi-fixed observation, because the column numbers provided with the semi-fixed observation instruction determine the location of the observation on the line. As always, observations must be read from left to right on any one instruction line; hence if more than one semi-fixed observation instruction is provided on a single instruction line, the column numbers pertaining to these observations must increase from left to right.

For the case illustrated in figures 2.6 and 2.7, all the fixed observations could have been read as semi-fixed observations, with the difference between the column numbers either remaining the same or being reduced to substantially smaller than that shown in figure 2.7. It takes more effort for a PEST++ program to read a semi-fixed observation than it does for it to read a fixed observation as it must establish for itself the extent of the number that it must read.

After a semi-fixed observation has been read, the cursor resides at the end of the number which it has just read. Any further processing of the line must take place to the right of that position.

**Non-Fixed**
Figures 2.11 and 2.13 demonstrate the use of non-fixed observations. A non-fixed observation instruction does not include any column numbers because the number which must be read is found using secondary markers and/or other navigational aids such as whitespace/comma (or additional delimiters) and tabs which precede the non-fixed observation on the instruction line.

If you do not know exactly where, on a particular model output file line, a model will write the number corresponding to a particular observation, but you do know the structure of that line, then you can use this knowledge to navigate your way to the number. In the instruction file, a non-fixed observation is represented simply by the name of the observation surrounded by exclamation marks; as usual, no spaces should separate the exclamation marks from the observation name, as spaces in an instruction file are interpreted as denoting the end of one instruction item and the beginning of another.

When a PEST++ program encounters a non-fixed observation instruction it first searches forward from its current cursor position until it finds a non-blank, non-comma, non-delimiter character; it assumes this character is the beginning of the number representing the non-fixed observation. Then the program searches forward again until it finds either a blank character, a comma, an additional delimiter, the end of the line, or the first character of a secondary marker which follows the non-fixed observation instruction in the instruction file; the PEST++ program assumes that the number representing the non-fixed observation finishes at the previous character position. In this way it identifies a string of characters which it tries to read as a number; if it is unsuccessful in reading a number because of the presence of non-numeric characters or some other problem, the PEST++ program terminates execution with a run-time error message. A run time error message also occurs if it encounters the end of a line while looking for the beginning of a non-fixed observation.

Consider the output file fragment shown in figure 2.15. The species populations at different times cannot be read as either fixed or semi-fixed observations because the numbers representing these populations cannot be guaranteed to fall within a certain range of column numbers on the model output file because “iterative adjustment” may be required in the calculation of any such population. Hence we must find our way to the number using another method; one such method is illustrated in figure 2.16.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
.<br>
.<br>
SPECIES POPULATION AFTER 1 YEAR = 1.23498E5<br>
SPECIES POPULATION AFTER 2 YEARS = 1.58374E5<br>
SPECIES POPULATION AFTER 3 YEARS (ITERATIVE ADJUSTMENT REQUIRED)= 1.78434E5<br>
SPECIES POPULATION AFTER 4 YEARS = 2.34563E5<br>
.<br>

.<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.15. Extract from a model output file.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>
pif *<br>
.<br>
.<br>
*SPECIES* *=* !sp1!<br>
l1 *=* !sp2!<br>
l1 *=* !sp3!<br>
l1 *=* !sp4!<br>
.<br>

.<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 2.16. Extract from an instruction file.

A primary marker is used to move the processing cursor to the first of the lines shown in figure 2.15. Then, noting that the number representing the species population always follows a “=” character, the “=” character is used as a secondary marker. After it processes a secondary marker, the processing cursor always resides on the last character of that marker, in this case on the “=” character itself. Hence after reading the “=” character, a PEST++ program is able to process the !sp1! instruction by isolating the string “1.23498E5” in the manner described above.

After it reads the model-calculated value for observation “sp1”, the program that is reading the file moves to the next instruction line. In accordance with the “l1” instruction, it reads into its memory the next line of the model output file. It then searches for a “=” character and reads the number following this character as observation “sp2”. This procedure is then repeated for observations “sp3” and “sp4”.

Successful identification of a non-fixed observation depends on the instructions preceding it. The secondary marker, tab and whitespace/comma/additional delimiter instructions will be most useful in this regard, though fixed and semi-fixed observations may also precede a non-fixed observation; remember that in all these cases the PEST++ program places its cursor over the last character of the string or number it identifies on the model output file corresponding to an instruction item, before proceeding to the next instruction.

Consider the model output file line shown below as a further illustration of the use of non-fixed observations.

| 4.33 -20.3 23.392093 3.394382 |
|-------------------------------|

If we are interested in the fourth of these numbers but we are unsure as to whether the numbers preceding it might not be written with greater precision in some model runs (hence pushing the number in which we are interested to the right), then we have no alternative but to read the number as a non-fixed observation. However, if the previous numbers vary from model run to model run, we cannot use a secondary marker either; nor can a tab be used. Fortunately, whitespace comes to the rescue, with the following instruction line taking the program reading the file to the fourth number:

| l10 w w w !obs1! |
|------------------|

Here it is assumed that, prior to reading this instruction, the processing cursor was located on the 10th preceding line of the model output file. As long as we can be sure that no whitespace will ever precede the first number, there will always be three incidences of whitespace preceding the number in which we are interested. However, if it happens that whitespace may precede the first number on some occasions, while on other occasions it may not, then we can read the first number as a dummy observation as shown below:

| l10 !dum! w w w !obs1! |
|------------------------|

As was explained previously, the number on the model output file corresponding to an observation named “dum” is not actually used; nor can the name “dum” appear in the “observation data” section of a PEST control file. The use of this name is reserved for instances like the present case where a number must be read in order to facilitate navigation along a particular line of the model output file. The number is read according to the non-fixed observation protocol, for only observations of this type can be dummy observations.

An alternative to the use of whitespace in locating the observation “obs1” in the above example could involve using the dummy observation more than once. Hence the instruction line below would also enable the number representing “obs1” to be located and read.

| l10 !dum! !dum! !dum! !obs1! |
|------------------------------|

If the numbers in the above example had been separated by commas instead of whitespace, PEST++ would have read this line in the same way.

A number not surrounded by whitespace can still be read as a non-fixed observation with the proper choice of secondary markers. Consider the model output file line shown below.

| SOIL WATER CONTENT (NO CORRECTION)=21.345634% |
|-----------------------------------------------|

It may not be possible to read the soil water content as a fixed observation because the “(NO CORRECTION)” string may or may not be present after any particular model run. Reading it as a non-fixed observation appears troublesome as the number is neither preceded nor followed by whitespace. However, a suitable instruction line is

| l5 \*=\* !sws! \*%\* |
|----------------------|

Notice how a secondary marker (i.e., \*%\*) is referenced even though it occurs after the observation we wish to read. If this marker were not present, a run-time error would occur when a PEST++ program tries to read the soil water content because it would define the observation string to include the “%” character and, naturally, would be unable to read a number from a string which includes non-numeric characters. However, by including the “%” character as a secondary marker after the number representing the observation “sws”, the program reading the file is instructed to separate the character from the string before trying to read the number. If a post-observation secondary marker of this type begins with a numerical character, a PEST++ program will include this character with the number representing the value of the observation if there is no whitespace separating it from the observation. The observation will then be read incorrectly.

The fact that there is no whitespace between the “=” character and the number we wish to read causes no problems. After processing of the “=” character as a secondary marker, the processing cursor falls on the “=” character itself. The search for the first non-blank character initiated by the !sws! instruction terminates on the very next character after “=”, i.e., the “2” character. The program reading the file then accepts this character as the left boundary of the string from which it must read the soil moisture content and searches forwards for the right boundary of the string in the usual manner.

After a PEST++ program has read a non-fixed observation, it places its cursor on the last character of the observation number. It can then undertake further processing of the model output file line to read further non-fixed, fixed or semi-fixed observations, or process navigational instructions as directed.

**Continuation**
As line lengths in PEST++ are unlimited, PEST++ does not support the line continuation character of the PEST instruction set.

### <a id='s6-4-7' />2.4.7 Making an Instruction File

An instruction file can be built using a text editor. Alternatively, it can be written by software dedicated to this purpose such as the graphical user interface of a model which supports PEST and/or PEST++. Alternatively, it can be built by members of the PEST Groundwater and Surface Water Utility suites, both of which are downloadable from the PEST web pages. PyEMU contains several approaches to automate the construction of instruction files.

Caution must always be exercised in building an instruction set to read a model output file, especially if navigational instructions such as markers, whitespace, tabs and dummy observations are used. A PEST++ program which reads a model output file will always follow your instructions to the letter, but it may not read the number that you intend it to read if you get an instruction wrong. If this program tries to read an observation but does not find a number where it expects to find one, a run-time error will occur. The program will inform you of where it encountered the error, and of the instruction it was implementing when the error occurred; this should allow you to find the problem. However, if the program actually reads the wrong number from the model output file, this may only become apparent if an unusually high objective function results, or if the objective function cannot be lowered. Alternatively, if the number which the PEST++ program is instructed to read is a model prediction, or if this program is being asked purely to compute sensitivities of this number to model parameters, the error may never become apparent. If in doubt, check run record and/or other files that are written by the pertinent PEST++ program for numbers that it reads from model output files to ensure that they meet expectations. By default, PEST++ programs will check the consistency between observations listed in the control file and the instruction file(s). This functionality can be disabled with the *check_tplins* option.

Included in the PEST suite are two programs which can be used to verify that instruction files have been built correctly. Program PESTCHEK reads all the instruction files cited in a PEST control file, ensuring that no syntax errors are present in any of these files. Program INSCHEK, on the other hand, checks a single instruction file for syntax errors. If an instruction file is error-free, INSCHEK can then use that instruction file to read a model output file, recording a list of observation values read from that file to another file. In this way you can be sure that your instruction set “works” before it is actually used by a program from the PEST++ suite. (INSCHEK and PESTCHEK, like PEST, set a 20-character limit on the length of observation names). 

Similar to TMPCHEK, pyEMU provides functionality to test instruction files using the `InstructionFile().read_output_file()` method or the `Pst.process_output_files()` method. 

The flexibility of the instruction file syntax accomodates many potentially complex model output formats. It can be expedient and easier to debug, however, to use a scripting language like python to peform the extraction from model files and to write a simple, columnar, formatted file that can be read with a simple instruction file. 

# <a id='s7' />3. Some Important PEST++ Features

## <a id='s7-1' />3.1 General

Before describing the PEST control file, certain features that programs of the PEST++ suite have in common are discussed. This will make the task of explaining the settings of PEST and PEST++ control variables somewhat easier.

As for the previous and ensuing chapters of this manual, parts of the present chapter are taken from version 7 of the PEST manual.

## <a id='s7-2' />3.2 Parameter Adjustment

### <a id='s7-2-1' />3.2.1 Parameter Transformation

All of the programs of the PEST++ suite adjust values ascribed to a model’s parameters (and sometimes its decision variables, though they are given the umbrella name “parameters” in the present chapter). However, behind the scenes, these programs can be asked to adjust the logarithms of parameter values instead of the parameter values themselves. This adjustment strategy often renders an inversion or optimisation process more numerically stable, and faster, than it would otherwise be. It also removes large inequalities in sensitivities between parameters which may be an artefact of the units employed for their representation.

Programs of the PEST++ suite require that all parameters that are cited in the “parameter data” section of a PEST control file be designated as untransformed, log-transformed, fixed or tied; the latter two options are discussed below. If a parameter is designated as log-transformed, any prior information pertaining to that parameter must pertain to the log (to base 10) of that parameter. However, despite the fact that programs of the PEST++ suite work with the logarithms of parameters if they are user-designated as log-transformed, these programs record the actual values that are estimated for these parameters rather than the logarithms of these values.

PEST++ programs learn whether a parameter is log-transformed through a parameter-specific variable named PARTRANS. A parameter must not be log-transformed if its initial value, lower bound or upper bound is zero or negative. A PEST++ program reports an error if this occurs.

More complex parameter transformations can be undertaken using the PAR2PAR parameter pre-processor provided with the PEST suite; see part II of the PEST manual.

### <a id='s7-2-2' />3.2.2 Fixed and Tied Parameters

A parameter can be referenced in a template file yet take no part in the parameter estimation or optimisation process. In this case it must be declared as “fixed” in the PEST control file so that its value does not vary from that assigned to it in that file. This is accomplished by setting the PARTRANS variable associated with that parameter to “fixed” in the “parameter data” section of the PEST control file.

Programs of the PEST++ suite allow one or more parameters to be tied (i.e., linked) to a “parent” parameter. A value is not estimated for a tied parameter. Instead, a value is estimated for the parent parameter; the ratio of tied parameter value to parent parameter value is then maintained through the inversion or optimisation process. Thus, tied parameters “piggyback” on their parents. A parameter cannot be tied to a parameter which is either fixed or tied to another parameter itself. Parameters are tied through setting PARTRANS to “tied”. As is described in the following chapter, parent parameters of tied parameters are specified in the second part of the “parameter data” section of the PEST control file.

Programs of the PEST++ suite allow groups of parameters to be adjusted as a single parameter through use of a PEST++-specific control variable named *tie_by_group*. This has a similar effect to multiple PARTRANS settings of “tied”, but can be easier to implement in many contexts.

In PEST, the bounds of tied parameters are not enforced. The same is true in PEST++ unless users activate tied parameter bounds enforcement via the *enforce_tied_bounds* option. This option should be used with caution because it can effectively limit the bounds range of the adjustable parameters–this has a number of implications across the various codes of the PEST++ suite. However, under some circumstances, it can be important to maintain all parameters within their bounds for stability reasons.

### <a id='s7-2-3' />3.2.3 Upper and Lower Parameter Bounds

Upper and lower bounds, defining the maximum and minimum values that a parameter is allowed to assume during an inversion or optimisation process, must be supplied for all parameters. These are provided through the PARLBND and PARUBND variables in the “parameter data” section of a PEST control file.

It is important that upper and lower parameter bounds be chosen wisely. For many models, parameters can lie only within certain well-defined domains determined by the theory on which the model is based. In such cases model-generated floating-point errors may result if a PEST++ program is not prevented from adjusting a parameter to a value outside its allowed domain. For example if, at some stage during a model run, the logarithm or square root of a particular parameter is taken, then that parameter must be prevented from ever becoming negative (or zero if the model takes the log of the parameter). If the reciprocal is taken of a parameter, that parameter must never be zero.

For some programs belonging to the PEST++ suite, parameter bounds have a significance beyond that of parameter range confinement. Bounds can be used to provide an estimate of prior parameter uncertainty. By default, this estimate is based on the assumption that the difference between a parameter’s upper and lower bound is equal to four standard deviations of its prior probability distribution. (This assumption can be altered using the PEST++ *par_sigma_range* control variable, discussed in detail elsewhere in this document). If a parameter is log-transformed, the difference is calculated between the logarithms of its bounds, and the standard deviation is applied to the logarithm of parameter values.

### <a id='s7-2-4' />3.2.4 Scale and Offset

A scale and offset (variables SCALE and OFFSET in the “parameter data” section of a PEST control file) must be supplied for all parameters. Before writing the value of a parameter to a model input file, programs of the PEST++ suite multiply the parameter’s value by the scale and add the offset.

The SCALE and OFFSET variables can be very convenient in some situations. For example, in a particular model, a certain parameter may have a non-zero base level; it may be convenient to re-define the parameter as the actual parameter minus this base level. Elevation may be such a parameter. If a reference elevation is subtracted from the true, model-required elevation, the result may be thickness; this may be a more “natural” parameter to estimate than elevation. In particular, it may make more sense to express a derivative increment (see below) as a fraction of thickness than as a fraction of elevation, to which an arbitrary datum has been added. Also, an inversion or optimisation process may be better behaved if the thickness parameter is log-transformed. (In contrast, it would be surprising if log-transformation of elevation improved inversion or optimisation performance due to the arbitrary datum with respect to which an elevation must be expressed.) PEST++ programs can thus estimate thickness, converting this thickness to elevation on each occasion that they write a model input file by adding the reference elevation stored as the parameter’s OFFSET.

The SCALE variable is equally useful. A model’s parameter may be such that it can only be ascribed negative values; such a parameter cannot be log-transformed. However, if a new parameter is defined as the negative of the model-required parameter, a program of the PEST++ suite can estimate this new parameter, log-transforming it if necessary to enhance inversion efficiency. Just before it writes the parameter to a model input file, the program multiplies it by its SCALE (-1 in this case) so that the model receives the parameter it expects.

To leave a parameter unscaled and unoffset, provide its SCALE as 1 and its OFFSET as zero.

It should be stressed that programs of the PEST++ suite are oblivious to a parameter’s SCALE and OFFSET until the moment its value is written to a model input file. It is at this point (and only this point) that it first multiplies the value of the parameter by the SCALE and then adds the OFFSET; the SCALE and OFFSET take no other part in the parameter adjustment process. Fixed and tied parameters must each be supplied with a SCALE and OFFSET, just like their adjustable (log-transformed and untransformed) counterparts.

### <a id='s7-2-5' />3.2.5 Parameter Change Limits

When programs of the PEST++ suite adjust the value of a parameter, they respect the upper and lower bound of that parameter as recorded in a PEST control file. However, this is not the only limitation that can be placed on the adjustment of a parameter. In common with PEST, the PESTPP-GLM program places a further limit on the amount by which the value of a parameter is permitted to change during any one iteration of the inversion process.

In the course of estimating parameters, PESTPP-GLM attempts to lower an objective function that defines the current level of model-to-measurement misfit. Unless the model whose parameters are being estimated is strongly nonlinear, an updated parameter set will result in a lower objective function. However, if a model is highly nonlinear, the parameter upgrade vector may “overshoot” the objective function minimum, and the new value of the objective function may actually be worse than the old one. This is because the equations employed for calculation of the upgrade vector are based on a local linearity assumption which may not extend as far into parameter space from current parameter estimates as the magnitude of the upgrade vector itself.

To obviate the possibility of overshoot, it is good practice to place a reasonable limit on the maximum change that any adjustable parameter is allowed to undergo in any iteration of the inversion process that is undertaken by PESTPP-GLM. The limits imposed by PESTPP-GLM may be of two types, namely “relative”, and “factor”. (PEST allows an “absolute” limit in addition to these.) The type of change limit that applies to each adjustable parameter is set through the parameter-specific variable PARCHGLIM (in the “parameter data” section of the PEST control file). Meanwhile, the RELPARMAX and FACPARMAX control variables provide the maximum allowed relative and factor changes for all relative-limited and factor-limited parameters respectively. These variables appear in the “control data” section of the PEST control file.

Let *f* represent the user-defined maximum allowed parameter factor change for factor-limited parameters (i.e., FACPARMAX); *f* must be greater than unity. Then if *b*<sub>0</sub> is the value of a particular factor-limited parameter at the beginning of a PESTPP-GLM iteration, the value *b* of this same parameter at the beginning of the next iteration will lie between the limits

*b*<sub>0</sub>/*f* ≤ *b* ≤ *fb*<sub>0</sub> if *b*<sub>0</sub> is positive, and *fb*<sub>0</sub> ≤ *b* ≤ *b*<sub>0</sub>/*f* if *b*<sub>0</sub> is negative (3.1)

If a parameter is subject to factor-limited changes, it can never change sign.

Let *r* represent the user-defined maximum allowed relative parameter change for all relative-limited parameters (i.e., RELPARMAX); *r* can be any positive number. Then if *b*<sub>0</sub> is the value of a particular relative-limited parameter at the beginning of a PESTPP-GLM iteration, its value *b* at the beginning of the next iteration will be such that

\|*b* – *b*<sub>0</sub>\| / \|*b*<sub>0</sub>\| ≤ *r* (3.2)

In this case, unless *r* is less than or equal to unity, a parameter can, indeed, change sign. However, there may be a danger in using a relative limit for some types of parameters. If *r* is one or greater, *b* may fall to a minute fraction of *b*<sub>0</sub> (or even to zero), without transgressing the parameter change limit. For some types of parameters in some models this will be fine; in other cases a parameter factor change of this magnitude may significantly transgress model linearity limits.

In implementing the constraints set by the change relations above, PESTPP-GLM limits the magnitude of the parameter upgrade vector such that neither of these equations is violated for any parameter to which the pertinent equation applies. Naturally, if only one type of parameter change limit is featured in a particular PESTPP-GLM inversion process (for example if parameters are all factor-limited or are all relative-limited) only the pertinent one of these limits is invoked.

If, in the course of the inversion process, PESTPP-GLM assigns to a parameter a value which is very small relative to its initial value, then either of change relations may place an undue restriction on subsequent parameter adjustments. Thus, if *b*<sub>0</sub> for one parameter is very small, the changes to all parameters may be set intolerably small so that change relations are respected for this one parameter. To circumvent this problem, PESTPP-GLM employs another variable, FACORIG (also residing in the “control data” section of the PEST control file), to limit the effect that an unduly low parameter value can have in this regard. If the absolute value of a parameter is less than FACORIG times its initial absolute value, and if PESTPP-GLM wishes to adjust that parameter such that its absolute value will increase, then the parameter’s current value *b*<sub>0</sub> is replaced by FACORIG times its initial value in equation 3.1 and in the denominator of equation 3.2. A suitable value for FACORIG varies from case to case; a value of 0.001 is often appropriate. FACORIG is not used to adjust change limits for log-transformed parameters.

Problems associated with imposing change limits on relative- or factor-limited parameters when their values become very low can sometimes be prevented by providing them with suitable OFFSET values in the “parameter data” section of the PEST control file. Naturally, their upper and lower bounds must also be appropriately offset.

A given *random_seed* reproduces PEST++ results across Windows, Linux and macOS. The Mersenne twister engine that PEST++ seeds is specified bit-for-bit by the C++ standard, but the standard library facilities built on top of it are not: the shuffling algorithm in particular consumes the engine differently on each of the three standard C++ libraries, so identical engine state produced entirely different permutations. PESTPP-MOU shuffles through its own integer arithmetic, which removes that source of divergence.


## <a id='s7-3' />3.3 Calculation of Derivatives

### <a id='s7-3-1' />3.3.1 General

The ability to calculate partial derivatives of model outputs with respect to adjustable parameters and/or decision variables is fundamental to implementation of the inversion and linear uncertainty analysis methodologies implemented by PESTPP-GLM, and to management optimisation under chance constraints implemented by PESTPP-OPT. Because programs of the PEST++ suite interact with a model non-intrusively, they must evaluate these derivatives themselves, using model outputs calculated on the basis of incrementally varied parameters and/or decision variables.

Accuracy in derivatives calculation is fundamental to good performance of numerical methods that solve an inversion or optimisation problem through a series of local linear approximations. Solution of the overall problem is then achieved iteratively. Methods which rely on successive local linearisation are often referred to as “gradient methods”.

Reduction of the numerical integrity of finite-difference derivatives may arise from the presence of round-off errors in numbers that are recorded on model output files. It can also be an outcome of poor model numerical performance, whereby changes in model outputs following incremental changes in the value of a parameter are caused not only by alterations to the parameter’s value, but also by problematic convergence of the model’s solver, or by the presence of artificial thresholds and discontinuities in the model’s simulation algorithm. Fortunately, many algorithms which rely on finite-difference derivatives have a moderate tolerance for errors in these derivatives. However, if the numerical behaviour of a model is too degraded, then the performance of programs which require finite difference derivatives may suffer to the point where they cannot be used with that model. In this case alternative estimation/optimisation tools must be sought. The evolutionary algorithms of PESTPP-MOU, and the randomised Jacobian process supported by PESTPP-IES provide such alternatives.

The variables which control finite-difference derivatives calculation are assigned to parameter groups rather than to individual parameters. Parameters are assigned to groups in a PEST control file. The assignment of derivative-pertinent control variables to groups, rather than to individual parameters, reduces the complexity of a PEST++ input dataset. Furthermore, in many instances, parameters naturally fall into a small number of categories. For example, if the domain of a two- or three-dimensional spatial model is parameterised using pilot points, pilot-point parameters which describe system properties of the same type would normally be assigned to the same group. To treat each parameter differently as far as derivatives calculation is concerned, assign each parameter to a group of its own.

### <a id='s7-3-2' />3.3.2 Forward or Central Differences 

The simplest way to calculate numerical derivatives is through the method of forward differences. To calculate derivatives in this manner, a PEST++ program varies each parameter in turn by adding an increment to its current value (unless this would take the parameter above its upper bound, in which case the increment is subtracted). The program then runs the model, reads altered model outputs, and approximates the derivative of each of these outputs with respect to the incrementally varied parameter as the model output increment divided by the parameter value increment. (For log-transformed parameters this quotient is then multiplied by the current parameter value times the natural log of 10.) Hence if derivatives with respect to all parameters are calculated by the method of forward differences, the filling of a Jacobian matrix requires that a number of model runs be carried out equal to the number of adjustable parameters. Generally, this procedure is repeated during each iteration of the inversion or optimisation process.

If the parameter increment is properly chosen (see below), this method can work well. However, it is often found that as the solution to a nonlinear inverse or optimisation problem is approached, greater accuracy in derivatives calculation than that afforded by the method of forward differences is required to achieve that solution. For this reason, programs of the PEST++ suite also allow for derivatives to be calculated using three incrementally different parameter values rather than two. Experience shows that derivatives calculated on this basis are accurate enough for most occasions provided, once again, that parameter increments are chosen wisely. As three-point derivative calculations are normally carried out by first adding an increment to a current parameter value and then subtracting an increment, the method is referred to herein as the “central” or “three-point” method of derivatives calculation. If a parameter value is at its upper bound, the parameter increment is subtracted once and then twice; if it is at its lower bound, the increment is added once and then twice.

Programs of the PEST++ suite use one of two methods to calculate central derivatives. In the first or “outside points” method, the two outer parameter values (i.e., that for which an increment has been added and that for which an increment has been subtracted) are used in the same finite-difference type of calculation as is used in the forward difference method. This method yields more accurate derivative values than the forward difference method because the (unused) current parameter value is at the centre of the finite-difference interval (except where the parameter is at its upper or lower bound). The second method is to define a parabola through the three parameter-model-output pairs and to calculate the derivative of this parabola with respect to the incrementally varied parameter at the current value of that parameter. This method, referred to as the “parabolic” method, can yield very accurate derivatives if the values of model outputs can be read with sufficient precision. Any DERMTHD value other than “parabolic” results in the outside points method.

If the central method of derivatives calculation is used for all parameters, each iteration of an inversion or optimisation process requires that at least twice as many model runs be carried out as there are adjustable parameters. If the central method is used for some parameters and the forward method is used for others, the number of model runs will lie somewhere between the number of adjustable parameters and twice the number of adjustable parameters.

### <a id='s7-3-3' />3.3.3 Parameter Increments for Two and Three-Point Derivatives

Because of the importance of reliable finite-difference derivatives calculation, programs of the PEST++ suite (in common with PEST) provide considerable flexibility in the way that parameter increments are chosen. Mathematically, a parameter increment should be as small as possible so that the finite-difference method provides a good approximation to the partial derivative in a theoretical sense (remember that the derivative is defined as the limit of the finite difference as the increment approaches zero). However, if the increment is made too small, accuracy of derivatives calculation suffers because of the effect of round-off errors as two, possibly large, numbers are subtracted to yield a much smaller number. In most cases intuition and experience, backed up by trial and error, are the best guide in reconciling these conflicting demands on increment size.

As stated above, variables which control derivatives calculation are assigned to parameter groups, rather than to parameters themselves. These variables reside in the “parameter groups” section of the PEST control file.

Three control variables, namely INCTYP, DERINC and DERINCLB are of primary relevance to the setting of parameter increments. INCTYP determines the type of increment to use, for which there are two options, namely “absolute” and “relative”. If the increment type for a parameter group is “absolute”, the increment used for all parameters in the group is supplied as the input variable DERINC; this increment is added (and subtracted for central derivatives calculation) directly to the current value of a particular group member when calculating derivatives with respect to that parameter. However, if the increment type is “relative”, DERINC is multiplied by the current absolute value of a parameter in order to determine the increment for that parameter. In this way the parameter increment is adjusted upwards and downwards as the parameter itself is adjusted upwards and downwards; this may have the effect of maintaining significance in the difference between model outcomes calculated on the basis of the incrementally varied parameter.

Further protection against the occurrence of near-zero increments for the “relative” increment type is provided through the variable DERINCLB. This variable provides a standby absolute increment which is used in place of the “relative” increment if the increment calculated for a particular parameter falls below the absolute increment value provided by DERINCLB.

If a parameter is log-transformed then it is wise that its increment be calculated using the “relative” method, though programs of the PEST++ suite do not insist on this.

When choosing an increment for a parameter, care must be taken to ensure that the parameter can be written to the model input file with sufficient precision to distinguish an incremented parameter value from one which has not been incremented. Thus, for example, if a model input file template is such that a particular parameter value must be written to a space which is only four characters wide, and if the increment type for that parameter is “absolute” and the increment value is 0.0001 while the current parameter value is .01, it will not be possible to discriminate between the value of the parameter with and without its increment added. To rectify this situation, either increase the parameter field width in the template file (making sure that the model can still read the parameter) or increase the increment to a value whereby the incremented parameter’s value is distinguishable from its non-incremented value in a field width of only four characters.

It will be recalled that programs of the PEST++ suite write parameter values to model input files with the maximum possible precision, given parameter field widths provided in the pertinent template file. Also, for the purposes of derivatives calculation, PEST++ programs adjust a parameter increment to be exactly equal to the difference between a current parameter value and the incremented value of that parameter as represented (possibly with limited precision) in the model input file, as read by the model.

### <a id='s7-3-4' />3.3.4 Settings for Three-Point Derivatives

The FORCEN control variable, featured in the “parameter groups” section of the PEST control file, determines whether derivatives for the parameters belonging to a particular group are calculated using the forward-difference method, the central-difference method, or whether the method should change as the inversion process progresses. FORCEN can be designated as “always_2”, “always_3” or “switch”. If it is supplied as “always_2”, derivatives calculation is through forward differences for all parameters within the group for the duration of the inversion or optimisation process; if it is set to “always_3”, central (i.e., three-point) derivatives are used for the entirety of the inversion or optimisation process. However, if FORCEN is supplied as “switch”, a PEST++ program will commence the inversion process using forward differences for all members of the group, and switch to using central differences on the first occasion, after the first NOPTSWITCH iterations, that the relative reduction in the objective function between iterations is less than the value of the variable PHIREDSWH (both reside in the “control data” section of the PEST control file).

Two parameter group variables pertain specifically to the calculation of derivatives using higher order methods. These are DERINCMUL and DERMTHD. If FORCEN is set to “always_3” or “switch”, DERMTHD must be set to “outside_pts” or “parabolic”; this determines the method of central derivatives calculation to be used by programs of the PEST++ suite. These two options are discussed above.

The variable DERINCMUL is the parameter increment multiplier; this is the value by which DERINC is multiplied when it is used to evaluate increments for any of the three central derivatives methods. Sometimes it is useful to employ larger increments for central derivatives calculation than for forward derivatives calculation, especially where the model output dependence on parameter values is “bumpy” (see the next section). However, if the increment is raised too high, derivative precision must ultimately fall. DERINCMUL can also reduce the increment used for central derivatives calculation.

For increments calculated using the “relative” method, the variable DERINCLB has the same role in central derivatives calculation as it does in forward derivatives calculation, namely to place a lower limit on the absolute increment value. DERINCLB is not multiplied by DERINCMUL when central derivatives are calculated.

### <a id='s7-3-5' />3.3.5 How to Obtain Derivatives You Can Trust

Reliability of derivatives calculation can suffer if the model being calibrated or used for management optimisation does not write its outcomes to its output file(s) using many significant figures. Where the precision with which a model writes its output data can be controlled, the maximum possible precision of representation should be requested. Although PESTPP-GLM and PESTPP-OPT can adjust parameters or decision variables on the basis of limited-precision model outputs, their ability to perform their parameter estimation or decision variable optimisation tasks decreases as the precision of model outputs decreases.

If a model is comprised of multiple sub-model executables run through a batch or script file, then numbers must also be transferred between these sub-models with maximum precision. Thus, every sub-model comprising the composite model should record numbers to those of its output files which are read by other sub-models with full numerical precision.

Many models employ finite difference or finite element approximations to partial differential equations. Through these models, problems which are continuous in space and time are approximated by discrete representations of the same problem in order that the partial differential equation(s) describing the original problem can be cast as a matrix equation of high order. The resulting matrix equation is then often solved by an iterative technique in which the system state solution vector is successively approximated until “convergence” is judged to have been attained. Most iterative solvers deem a solution to be acceptable when no element of the solution vector varies by more than a user-specified tolerance between successive iterations. If this threshold is set too large, model output precision is reduced. This may not matter for some model applications. However, it may seriously compromise the numerical integrity of finite-difference derivatives calculated by programs of the PEST++ suite. Hence a model’s solution convergence criterion may need to be set tighter than normal when that model is being used with PESTPP-GLM or PESTPP-OPT than when it is being used on its own. Caution must be exercised, however. If the closure criterion is set too small, this may result in excessively long run times, or even model-perceived failure of the iterative solution process.

Sometimes the adaptive time-stepping scheme employed by a highly non-linear model can contribute to numerical granularity of its outputs. An incremental variation in the value of a particular parameter may lead to adoption of a different time-stepping strategy by a model from that which it employed for the non-incremented parameter. Differences in model outputs at a particular simulation time may then partially reflect the solution trajectory; they may not therefore be a unique function of the difference in parameter values.

If numerical models of these types are to be used with PESTPP-GLM and PESTPP-OPT whose algorithms rely on finite difference derivatives, it is important that model control variables that govern its numerical solution procedure be set in favour of precision over execution speed. Although the model run-time may increase as a result, the time spent in solving an inversion or optimisation problem may actually be reduced.

Even after the model has been set to write to its output file(s) with as much precision as possible, and its solution settings have been adjusted for heightened precision, model outputs may still be “granular” because of the nature of a simulator’s algorithm. In this case it may be wise to set parameter increments larger than normal, in order that local “bumps” in model outputs are bridged by these increments. While use of a large increment incurs penalties due to poor representation of a derivative by a finite difference (especially for highly nonlinear models), this can be mitigated by the use of one of the three-point methods of derivatives calculation offered by programs of the PEST++ suite. Because of its second order representation of the relationship between model output and parameter values, the parabolic method can generate reliable derivatives even for large parameter increments.

### <a id='s7-3-6' />3.3.6 Looking at Model Outputs under the Magnifying Glass

If PESTPP-GLM or PESTPP-OPT does not perform as expected, poor numerical derivatives may be the cause. The PEST suite includes a number of utility programs which allow the integrity of finite-difference derivatives to be explored. See documentation for JACTEST, POSTJACTEST and MULJCOSEN in part II of the PEST manual.

## <a id='s7-4' />3.4 The Jacobian Matrix File

Elements of a Jacobian matrix represent partial derivatives of model outputs with respect to model parameters. In the present context, “model outputs” are model-calculated numbers that are named in the “observation data” section of a PEST control file; these are read from model output files using instruction files. “Parameters” are those which are declared as adjustable in the “parameter data” section of a PEST control file.

Each column of the Jacobian matrix contains partial derivatives of model outputs with respect to a particular parameter. Each row of a Jacobian matrix contains partial derivatives of a particular model output with respect to all adjustable parameters. If a parameter is denoted as log-transformed in a PEST control file, then partial derivatives contained in a Jacobian matrix file are with respect to the log of that parameter.

In common with PEST, programs PESTPP-GLM and PESTPP-OPT of the PEST++ suite record the Jacobian matrix which they calculate in a binary, compressed file named *case.jco* where *case* is the filename base of a PEST control file. (This is commonly referred to as a “JCO file” in PEST parlance.) The protocol used by programs of the PEST++ suite for storage of a Jacobian matrix in a JCO file is identical to that used by PEST; see appendix 3.5. Hence this type of file is interchangeable between the two suites.

A number of utility programs provided with PEST record part or all of the contents of a JCO file in ASCII format where it can be read by a human being. See the JACWRIT, JCO2MAT and JROW2VEC utilities in particular. Another useful PEST utility is JCO2JCO. This builds a JCO file corresponding to a new PEST control file from that corresponding to an existing PEST control file, provided that the contents of the former file are a subset of those of the latter file. Other PEST utilities support the construction of a large JCO file from component JCO files built on the basis of smaller PEST (and hence PEST++) datasets. See part II of the PEST manual for details. PyEMU provides similar capabilities for JCO file manipulation within a Python environment.

A JCO file has many uses. Many of these uses are as important as the model calibration process itself. Hence it is not unusual for PEST or PESTPP-GLM to be run purely for the purpose of filling a Jacobian matrix and writing a JCO file. For either of these programs, this is achieved by setting the NOPTMAX variable in the “control data” section of the PEST control file to -1 or ‑2.

Uses to which a JCO file may be put include the following.

- Examination of local sensitivities of model outputs to parameters and/or decision variables.

- Giving PEST or PESTPP-GLM a “head start” in calibrating a model by providing it with a pre-calculated Jacobian matrix to use in its first iteration. PEST uses this matrix if started with the “/i” switch. For PESTPP-GLM this is achieved through use of the *base_jacobian* control variable.

- To support the many types of linear analysis implemented by utility programs supplied with PEST, and functions provided by PyEMU; these calculate

  - parameter identifiability;

  - parameter and predictive uncertainty;

  - parameter contributions to predictive uncertainty;

  - data worth;

  - the effects of model defects.

## <a id='s7-5' />3.5 The Objective Function

Most programs of the PEST and PEST++ suites minimise a weighted least-squares objective function. This is calculated as the sum of squared weighted differences between measurements (or prior information equations) and corresponding model outputs (or parameter values). The difference between a measurement and a model output to which it corresponds is referred to as a residual. Let the *i*<sup>th</sup> residual be designated as *r<sub>i</sub>*. Let the weight associated with the *i*<sup>th</sup> observation (which may be a prior information equation) be designated as *w<sub>i</sub>*. Then the objective function Φ is calculated as

Φ = Σ<sub>*i*</sub>(*w<sub>i</sub>r<sub>i</sub>*)<sup>2</sup> (3.3)

If an observation is ascribed a weight of zero, then the residual associated with that observation makes no contribution to the total objective function. An observation can therefore be removed from an inversion process by assigning it a weight of zero. This provides a far easier mechanism for removal of an observation from the calibration dataset than that of re-building the PEST control file (and the pertinent instruction file) with this observation absent. Zero-weighted observations can be valuable to track model outputs for which there are no measured values to compare with. These can include model diagnostic/performance metrics or forecasts under a different condition than the calibration period. 

Observations can be divided into so-called “observation groups”. (The term “observation group” includes prior information groups. Prior information is, after all, “observations” which pertain directly to parameters, or to linear combinations of parameters; see chapter 4 for full details.) Where observations and prior information equations are grouped in this manner, programs of the PEST and PEST++ suites calculate an objective function for each such group. These objective function components are listed to the screen and to pertinent run record files. A user can employ this information to ensure that no observation group dominates the overall objective function, or is invisible to the objective function. Either situation can be rectified by adjusting weights assigned to members of pertinent groups. Utility programs supplied with PEST, and functionality provided by PyEMU can facilitate this operation. Programs within the PEST Groundwater and Surface Water Utility suites can also be used for inter-group weights adjustment.

Where Tikhonov regularisation is employed to promulgate parameter uniqueness during highly parameterised inversion, the total objective function is further partitioned into two components, namely the measurement objective function and the regularisation objective function. The former quantifies model-to-measurement misfit. The latter quantifies departures of parameters from a preferred state which acts as a kind of “parameter fall-back position” which parameters should adopt unless there is information to the contrary in the calibration dataset. See Doherty (2015) for full details.

The philosophy of weights assignment is a complex topic. Higher weights should be awarded to measurements that are accompanied by less noise. However, measurement noise is not the only consideration to be taken into account when assigning weights. So-called “structural noise” often makes a significant contribution to model-to-measurement misfit. Weighting strategies that can accommodate various types of structural noise are addressed by Doherty (2015), Doherty and Welter (2010) and White et al (2014). A simple procedure that often works well is to assign observations of different types to different observation groups, and to then use a utility program such as PWTADJ1 from the PEST suite to ensure that the contribution made to the objective function by each observation group is about the same as that made by any other observation group at the commencement of the inversion process. PyEMU contains flexible and general approaches to adjust weights.

When calibrating a surface water model, or when including contaminant concentrations as a component of the calibration dataset of a groundwater model, it may be useful for the magnitudes of weights to reflect the magnitudes of measurements. Using this strategy, small flows/concentrations (which are often high in information content) can be rendered visible in the inversion process. They can therefore influence parameter values that are estimated through that process. Programs supplied with the PEST Ground and Surface Water Utilities provide ideas and assistance in designing a suitable weighting strategy.

Unlike PEST, PESTPP-GLM does not support use of covariance matrices in formulation of an objective function.

# <a id='s8' />4. The PEST Control File

## <a id='s8-1' />4.1 General

Programs of the PEST++ suite, like PEST itself, require three types of input file. Two of these were discussed in chapter 2 of this manual, namely template and instruction files. On any occasion that a PEST++ program is run, as many of each of these must be provided as there are model input files in which parameters and/or decision variables reside, and model output files from which numbers must be read, respectively. However, there is only one PEST control file.

This chapter describes the PEST control file. However, it will not be discussed in the same detail as in part I of the PEST manual. This is because programs of the PEST++ suite do not read all of the variables that reside in this file. Furthermore, some entire sections of a PEST control file have no relevance for programs of the PEST++ suite because they pertain to functionality which the PEST++ suite does not offer. Programs of the PEST++ suite do require their own specific control variables, however. As will be discussed later in this chapter, these can be provided anywhere in a PEST control file following a line that begins with the “++” character string or as keywords in the enhanced control file format (see Section 4.18). Conversely, lines that begin with the “++” string are ignored by programs of the PEST suite.

With the exception of section headers and lines that begin with the “++” string, each line of a PEST control file is comprised of the values of variables listed in sequence. These values may be integers, real numbers or text strings, the latter often providing the names of files. Each such item must be separated from its neighbour by whitespace, i.e., spaces or tabs. Multiple consecutive spaces or tabs are permitted. To avoid confusion, a text variable which contains a space must be enclosed in quotes. The variable to which each number or text string pertains is identified by the line on which it resides, and by its position on that line.

The first line of a PEST control file must begin with the string “pcf”; this stands for “PEST control file”. No other variables must appear on this first line. Versions of PEST from 15 onwards, and versions of PEST++ from 4 onwards, allow blank lines to be interspersed with data lines in a PEST control file. They also allow for the presence of comments. Comments are preceded by the “#” character. Any text to the right of that character is treated as a comment, and hence ignored by a PEST++ program (including the entirety of a line if the “#” character leads the line). However, unless the “#” character is the first character on a line, it must be preceded by a space; also, it must not be part of a string that is enclosed in quotes. These precautions prevent the occurrence of the “#” character within a filename from being misinterpreted as introducing a comment. These mid-line "#" comments are only parsed on lines starting with "++".

## <a id='s8-2' />4.2 Naming Conventions

A PEST control file must have an extension of *.pst*. Suppose that its filename base is *case*. Then the PEST control file must be named *case.pst*.

As they run, programs of the PEST++ suite produce many files. The number and type of files that are written depend on the program. All of these files have the same filename base as that of the PEST control file on which their run is based (*case* in the present example).

## <a id='s8-3' />4.3 Sections

The PEST control file is subdivided into sections. Each section begins with a header. A header is easily recognised because it begins with the “\*” character followed by a space. Table 4.1 shows sections that can appear in a PEST control file. For PEST, some of these sections are optional and can be omitted. Those that are present must be provided in the order shown in this table. Programs of the PEST++ suite ignore many of these sections.

| Section                  | Status for PEST programs | Status for PEST++ programs | Contents                                                                                                                                                                  |
|------------------------------|------------------------------|--------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| control data                 | mandatory                    | mandatory                      | Problem dimensions, mode of PEST operation, termination criteria, change limits and other control variables.                                                                  |
| automatic user intervention  | optional                     | ignored                        | Variables which govern operation of PEST’s automatic user intervention functionality. Not used by PEST++                                                                      |
| singular value decomposition | optional                     | optional                       | Variables which govern operation of singular value decomposition when used as an inverse problem solution device.                                                             |
| lsqr                         | optional                     | ignored                        | Variables which govern operation of the LSQR algorithm when used as an inverse problem solution device. Not used by PEST++                                                    |
| sensitivity reuse            | optional                     | ignored                        | Variables which determine whether and how PEST reuses some parameter sensitivities in consecutive iterations. Not used by PEST++                                             |
| svd assist                   | optional                     | ignored                        | Variables which specify the manner in which the SVD-assist methodology is implemented in solving an inverse problem.                                                          |
| parameter groups             | mandatory                    | mandatory                      | Variables which govern the way in which finite-difference derivatives are calculated.                                                                                         |
| parameter data               | mandatory                    | mandatory                      | Parameter initial values, transformation status, bounds, groups, scales and offsets.                                                                                          |
| observation groups           | mandatory                    | mandatory                      | Lists observation groups, and provides the names of files which hold observation covariance matrices.                                                                         |
| observation data             | mandatory                    | mandatory                      | Lists observations, weights and groups to which observations belong.                                                                                                          |
| derivatives command line     | optional                     | ignored                        | Provides the command used to run the model if the model calculates some or all of its own derivatives, and the file from which these derivatives are read. Not used by PEST++ |
| model command line           | mandatory                    | mandatory                      | Provides one or a number of commands used to run the model.                                                                                                                   |
| model input                  | mandatory                    | mandatory                      | Lists template and corresponding model input files.                                                                                                                           |
| model output                 | mandatory                    | mandatory                      | Lists instruction and corresponding model output files.                                                                                                                       |
| prior information            | optional                     | optional                       | Provides linear prior information equations employed in the inversion process.                                                                                                |
| predictive analysis          | optional                     | ignored                        | Contains variables which govern implementation of PEST’s “predictive analysis” functionality. Not used by PEST++                                                              |
| regularisation               | optional                     | optional                       | Contains variables which govern implementation of PEST’s “regularisation” functionality.                                                                                      |
| pareto                       | optional                     | ignored                        | Contains variables which govern implementation of PEST’s “pareto” functionality. Not used by PEST++                                                                           |

Table 4.1. Sections of a PEST control file.

In table 4.1, separate sections are required for model input files and model output files. In previous versions of the PEST control file, these were combined into a single section. New versions of PEST++ programs tolerate the old convention in order to maintain backwards compatibility with PEST control files prepared for previous versions.

## <a id='s8-4' />4.4 Control Variables

Figure 4.1 names variables which appear in a PEST control file. They are listed according to the position that they occupy in the file. This figure omits sections of the PEST control file that programs of the PEST++ suite ignore. It also omits control variables which are optional for PEST but are ignored by PEST++ programs. It does include some variables, however, which must be present within a PEST control file even though their values are not used by programs of the PEST++ suite. The presence of these variables defines line numbers and/or the locations of variables that follow them on a certain line. A control file provided to a PEST++ suite program should include all of these variables.

In figure 4.1, variables whose values are actually used by a program of the PEST++ suite to control its operations are shaded; these are described below. Of these variables, those which are optional are enclosed in square brackets. The roles of all other variables which appear in figure 4.1 are discussed in PEST documentation. Nevertheless, a number of these variables are discussed herein as PEST-acceptable values for these variables will preclude objections being raised by the PESTCHEK checking utility (see below).

Not all programs of the PEST++ suite use all of the variables that are shaded in figure 4.1. Furthermore, any particular PEST++ program may use a particular PEST control variable under certain circumstances.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>pcf<br>
* control data<br>
RSTFLE <mark>PESTMODE</mark><br>
<mark>NPAR</mark> NOBS NPARGP NPRIOR NOBSGP<br>
NTPLFLE NINSFLE PRECIS DPOINT [<mark>NUMCOM</mark>]<br>
RLAMBDA1 RLAMFAC PHIRATSUF PHIREDLAM NUMLAM<br>
<mark>RELPARMAX FACPARMAX FACORIG</mark><br>
<mark>PHIREDSWH</mark><br>
<mark>NOPTMAX PHIREDSTP NPHISTP NPHINORED RELPARSTP NRELPAR</mark><br>
ICOV ICOR IEIG<br>
* singular value decomposition<br>
SVDMODE<br>
<mark>MAXSING EIGTHRESH</mark><br>
EIGWRITE<br>
* parameter groups<br>
<mark>PARGPNME INCTYP DERINC DERINCLB FORCEN DERINCMUL DERMTHD</mark><br>
(<em>one such line for each parameter group</em>)<br>
* parameter data<br>
<mark>PARNME PARTRANS PARCHGLIM PARVAL1 PARLBND PARUBND PARGP SCALE OFFSET DERCOM</mark><br>
(<em>one such line for each parameter</em>)<br>
<mark>PARNME PARTIED</mark><br>
(<em>one such line for each tied parameter</em>)<br>
* observation groups<br>
<mark>OBGNME</mark><br>
(<em>one such line for each observation group</em>)<br>
* observation data<br>
<mark>OBSNME OBSVAL WEIGHT OBGNME</mark><br>
(<em>one such line for each observation</em>)<br>
* model command line<br>
<mark>COMLINE</mark><br>
(<em>one such line for each model command line</em>)<br>
* model input<br>
<mark>TEMPFLE INFLE</mark><br>
(<em>one such line for each template file</em>)<br>
* model output<br>
<mark>INSFLE OUTFLE</mark><br>
(<em>one such line for each instruction file</em>)<br>
* prior information<br>
<mark>PILBL PIFAC * PARNME + PIFAC * log(PARNME) ... = PIVAL WEIGHT OBGNME</mark><br>
(<em>one such line for each article of prior information</em>)<br>
* regularization<br>
<mark>PHIMLIM PHIMACCEPT</mark> [<mark>FRACPHIM</mark>]<br>
<mark>WFINIT WFMIN WFMAX</mark><br>
<mark>WFFAC WFTOL</mark> [<mark>IREGADJ]</mark><br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.1. Variables comprising a minimalist PEST control file.

Figure 4.2 provides an example of a simple PEST control file.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>pcf<br>
* control data<br>
restart regularization<br>
5 19 2 2 3<br>
2 3 single point<br>
10.0 -3.0 0.3 0.03 10<br>
10.0 10.0 0.001<br>
0.1<br>
50 0.005 4 4 0.005 4<br>
1 1 1<br>
* parameter groups<br>
ro relative 0.01 0.0 switch 2.0 parabolic<br>
h relative 0.01 0.0 switch 2.0 parabolic<br>
* parameter data<br>
ro1 fixed factor 0.5 .1 10 ro 1.0 0.0<br>
ro2 log factor 5.0 .1 10 ro 1.0 0.0<br>
ro3 tied factor 0.5 .1 10 ro 1.0 0.0<br>
h1 none factor 2.0 .05 100 h 1.0 0.0<br>
h2 log factor 5.0 .05 100 h 1.0 0.0<br>
ro3 ro2<br>
* observation groups<br>
obsgp1<br>
obsgp2<br>
prgp1<br>
* observation data<br>
ar1 1.21038 1.0 obsgp1<br>
ar2 1.51208 1.0 obsgp1<br>
ar3 2.07204 1.0 obsgp1<br>
ar4 2.94056 1.0 obsgp1<br>
ar5 4.15787 1.0 obsgp1<br>
ar6 5.7762 1.0 obsgp1<br>
ar7 7.7894 1.0 obsgp1<br>
ar8 9.99743 1.0 obsgp1<br>
ar9 11.8307 1.0 obsgp2<br>
ar10 12.3194 1.0 obsgp2<br>
ar11 10.6003 1.0 obsgp2<br>
ar12 7.00419 1.0 obsgp2<br>
ar13 3.44391 1.0 obsgp2<br>
ar14 1.58279 1.0 obsgp2<br>
ar15 1.1038 1.0 obsgp2<br>
ar16 1.03086 1.0 obsgp2<br>
ar17 1.01318 1.0 obsgp2<br>
ar18 1.00593 0.0 obsgp2<br>
ar19 1.00272 0.0 obsgp2<br>
* model command line<br>
model.bat<br>
* model input<br>
ves1.tpl a_model.in1<br>
ves2.tpl a_model.in2<br>
* model output<br>
ves1.ins a_model.ot1<br>
ves2.ins a_model.ot2<br>
ves3.ins a_model.ot3<br>
* prior information<br>
pi1 1.0 * h1 = 1.0 3.0 prgp1<br>
pi2 1.0 * log(ro2) + 1.0 * log(h2) = 2.6026 2.0 prgp1<br>
* regularization<br>
125.0 130.0 0.1000000<br>
1.0 1.0e-10 1.0e10<br>
1.3 1.0e-2 1<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.2. Example of a PEST control file.

## <a id='s8-5' />4.5 The PESTCHEK Utility

PESTCHEK is a utility program that is supplied with the PEST suite. It reads an entire PEST input dataset, this being comprised of a PEST control file and all template and instruction files cited therein. It checks all of these files for correctness and consistency. In doing so, it performs all of the tasks performed by the TEMPCHEK and INSCHEK utilities that were mentioned in chapter 2 of this manual. However, it goes further than this. It ensures that any parameter that is cited in a template file is also cited in a PEST control file (and vice versa), and that any observation that is cited in an instruction file is also cited in the PEST control file (and vice versa). The benefits of such checking are significant.

PESTCHEK also subjects a PEST control file to thorough error and consistency checking. For example, it informs a user if a parameter is not between its upper and lower bounds, or if a parameter which is denoted as being log-transformed is endowed with a zero or negative initial value. It checks that the number of tied-parent parameter relationships that are provided in the second half of the “parameter data” section of a PEST control file are in accordance with the number of parameters that are denoted as being tied in the first half of this section. Consistency checks are made between equations comprising the “prior information” section of a PEST control file and the transformation status of parameters in the “parameter data” section of the PEST control file.

PESTCHEK ignores lines in a PEST control file that begin with the “++” string. Hence it performs no checking of control variables that are specific to members of the PEST++ suite. The above examples of its checking functionality indicate, however, that it can still be used to at least partially ensure the quality of a PEST++ input dataset. However, if it is to provide this service, certain conditions must be met. These include the following.

- Variables such as NOBS, NPARGP, NOBSGP and NPRIOR that are ignored by programs of the PEST++ suite, but that are read by PESTCHEK (and PEST), should have the correct values. These indicate the number of observations, parameter groups, observation groups and prior information equations respectively that are featured in a PEST control file. (Programs of the PEST++ suite evaluate these numbers themselves based on the contents of respective sections of a PEST control file.)

- Control variables such as those which govern PEST’s calculation of the Marquardt lambda (RLAMBDA1, RLAMFAC, PHIRATSUF, PHIREDLAM and NUMLAM) should be coherent. Suitable values are suggested below for these and other variables, though little will be said about their usage by PEST.

Variables appearing in a PEST control file which are used by members of the PEST++ suite are now described. At the same time, sensible, PESTCHEK-safe placeholder values are provided for all variables whose presence is required in a PEST control file, but which are not actually used by members of the PEST++ suite. The interested reader is referred to part I of the PEST manual for further details.

All of the PEST++ tools will check that the parameters and observations between the control file and template/instruction files are aligned. This checking can be disabled by setting *check_tplins* to *false*.

## <a id='s8-6' />4.6 Control Data Section

### <a id='s8-6-1' />4.6.1 General

Variables appearing in the “control data” section of a minimalist PEST control file are shown in figure 4.3 (which is reproduced from figure 4.1).

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* control data<br>
RSTFLE PESTMODE<br>
<mark>NPAR</mark> NOBS NPARGP NPRIOR NOBSGP<br>
NTPLFLE NINSFLE PRECIS DPOINT [<mark>NUMCOM</mark>]<br>
RLAMBDA1 RLAMFAC PHIRATSUF PHIREDLAM NUMLAM<br>
<mark>RELPARMAX FACPARMAX FACORIG</mark><br>
<mark>PHIREDSWH</mark><br>
<mark>NOPTMAX PHIREDSTP NPHISTP NPHINORED RELPARSTP NRELPAR</mark><br>
ICOV ICOR IEIG<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.3. Variables appearing in the “control data” section of a PEST control file.

### <a id='s8-6-2' />4.6.2 First Line

The first line of the “control data” section of a PEST control file must contain the string “\* control data”. The “\*” character is followed by a space.

### <a id='s8-6-3' />4.6.3 Second Line

This line holds two variables, namely RSTFLE and PESTMODE. The first of these variables informs PEST whether it should record files that hold restart information. Set this to “restart”. The second variable sets the mode of PEST behaviour. Set this to “estimation” unless you wish to run PESTPP-GLM in “regularisation” mode. If this is the case, then PESTPP-GLM will read the “regularisation” section of the PEST control file if it is present; if a “regularisation” section is not present, PESTPP-GLM provides default values for all regularisation control variables.

### <a id='s8-6-4' />4.6.4 Third Line 

Although programs of the PEST++ suite read only the first variable on this line, the other variables that are featured on this line in figure 4.3 must be set to correct values to pass the scrutiny of PESTCHEK. All of these variables are integers. Their values must be greater than zero, except for NPRIOR which can be zero.

NPAR is the number of parameters featured in the “parameter data” section of a PEST control file. NOBS is the number of observations featured in the “observation data” section of a PEST control file. NPARGP is the number of parameter groups featured in the “parameter groups” section, while NPRIOR is the number of prior information equations featured in the “prior information” section of a PEST control file. The final variable on this line (NOBSGP) is the number of observation groups featured in the “observation groups” section of a PEST control file.

### <a id='s8-6-5' />4.6.5 Fourth Line 

The two leading variables on this line are NTPFLE and NINSFLE. Both of these are integers. Both must be greater than 0. Programs of the PEST++ suite do not use NINSFLE, and use NTPFLE only to separate template files from instruction files in a legacy combined “model input/output” section. Both should be given correct values to ensure that a PEST control file is PESTCHEK-friendly. NTPFLE is the number of template files featured in the “model input” section of the PEST control file, while NINSFLE is the number of instruction files featured in the “model output” section of the PEST control file.

PRECIS and DPOINT are text variables which guide PEST in the writing of parameter values on model input files. Programs of the PEST++ suite do not use these variables. Set them to “single” and “point” respectively to render a PEST control file PESTCHEK-friendly.

NUMCOM, an integer variable, is the number of model command lines featured in the “model command line” section of a PEST control file. If there is only a single command line, set this to 1 or omit it altogether.

### <a id='s8-6-6' />4.6.6 Fifth Line

The fifth line of the “control data” section of a PEST control file contains variables which control the way in which PEST selects a Marquardt lambda. Programs of the PEST++ suite which employ a Marquardt lambda do not read this line because they use their own lambda control variables. For PESTCHEK-friendliness, set RLAMBDA1, RLAMFAC, PHIRATSUF, PHIREDLAM and NUMLAM to 10.0, -2.0, 0.3, 0.01 and 10 respectively.

### <a id='s8-6-7' />4.6.7 Sixth Line

This line contains the three real-valued variables, RELPARMAX, FACPARMAX and FACORIG. As is discussed in section 3.2.5 of this manual, these are used by PESTPP-GLM to limit the change that any parameter can undergo during any iteration of an inversion process. Where a model is highly nonlinear, and where adjustments to parameter values are calculated using local gradients (i.e., using a Jacobian matrix that is based on current parameter values), the calculated amounts by which parameters should change in order to accrue a reduction in an objective function may actually cause the objective function to rise because of large changes in the objective function gradient along the trajectory of parameter adjustment. Use of these control variables to limit the change that any parameter can undergo during any iteration of an inversion process can safeguard that process from severe oscillations caused by successive parameter over-adjustment and ensuing over-compensation. All parameters are subject to a change limit. The length of the overall parameter adjustment vector is reduced (but its direction is not changed) to ensure that these limits are respected.

Values of 10.0 are often suitable for both RELPARMAX and FACPARMAX. FACPARMAX can never be less than 1.0; RELPARMAX can be less than 1.0 as long as no parameter’s upper and lower bounds are of opposite sign. PESTCHEK will inform you if you get this wrong.

A suitable value for FACORIG is 0.001. See section 3.2.5 for further details.

### <a id='s8-6-8' />4.6.8 Seventh Line

The seventh line of the minimalist “control data” section of figure 4.3 contains only one variable, namely PHIREDSWH. The only program of the PEST++ suite which reads this variable is PESTPP-GLM.

If the parameter-group-specific FORCEN variable appearing in the “parameter groups” section of the PEST control file is set to “switch”, then PESTPP-GLM will automatically switch from forward to central derivatives calculation if progress of an inversion process appears to be slowing. Switching takes place if the relative reduction in the objective function between successive iterations is less than the user-supplied value for PHIREDSWH. Thus if, for the *i*<sup>th</sup> iteration of an inversion process implemented by PESTPP-GLM,

(Φ<sub>*i-*1</sub> - Φ*<sub>i</sub>* )/Φ<sub>*i-*1</sub> ≤ PHIREDSWH (4.1)

(where Φ*<sub>i</sub>* is the objective function achieved at the end of the *i*<sup>th</sup> iteration), then PESTPP-GLM will use three-point derivatives in iteration *i+*1 (and all successive iterations) for all parameter groups for which FORCEN is set to “switch”.

A value of 0.1 is often suitable for PHIREDSWH.

### <a id='s8-6-9' />4.6.9 Eighth Line

The eighth line of the “control data” section of a PEST control file holds variables which control termination of an inversion process. These are NOPTMAX, PHIREDSTP, NPHISTP, NPHINORED, RELPARSTP and NRELPAR. Suitable (PESTCHEK-friendly) values for these variables are provided in figure 4.2, namely 50, 0.005, 4, 4, 0.005 and 4. PESTPP-GLM uses all of these variables; PESTPP-IES uses all except RELPARSTP and NRELPAR. Other programs of the PEST++ suite use only NOPTMAX.

NOPTMAX, an integer variable, sets the maximum number of iterations that an inversion or optimisation process is allowed to run. However, values of 0, -1 and -2 trigger behaviour that is dependent on the PEST++ program that reads the PEST control file.

If NOPTMAX is set to 0, PESTPP-GLM does not estimate parameters. Instead it completes one model run using parameter values supplied in the “parameter data” section of the PEST control file. It computes objective function components based on the result of this single model run. This can be used to ensure that PESTPP-GLM setup is correct, and that weights assigned to observations in the “observation data” section of the PEST control file are suitable.

If NOPTMAX is set to -1 or -2, PESTPP-GLM calculates a Jacobian matrix and stores it in a Jacobian matrix file (i.e., a JCO file). If asked to do so, it also calculates linear statistics based on that Jacobian matrix. It then ceases execution. The same Jacobian matrix is available for more complex linear analysis using pertinent PEST utilities, as well as PyEMU. The Jacobian matrix that is stored in the JCO file can also be put to other uses; see section 3.4.

PHIREDSTP is a real variable whereas NPHISTP is an integer variable. If, in the course of a PESTPP-GLM inversion process, there have been NPHISTP optimisation iterations for which (Φ*<sub>i</sub>* - Φ*<sub>min</sub>* )/Φ*<sub>i</sub>* ≤ PHIREDSTP (Φ*<sub>i</sub>* being the objective function value at the end of the *i*<sup>th</sup> optimisation iteration and Φ<sub>min</sub> being the lowest objective function achieved to date), PESTPP-GLM considers that the inversion process is at an end. Alternatively, if PESTPP-GLM has failed to lower the objective function over NPHINORED successive iterations, it ceases execution. PESTPP-IES supplies these same termination criteria to ensemble-mean objective functions.

If the magnitude of the maximum relative parameter change is less than RELPARSTP over NRELPAR successive iterations, then PESTPP-GLM ceases execution. The relative parameter change between iterations for any parameter is calculated using equation 3.2. PESTPP-GLM evaluates this change for all adjustable parameters at the end of all iterations, and determines the relative parameter change with the highest magnitude. If this maximum relative change is less than RELPARSTP, a counter is advanced by one; if it is greater than RELPARSTP, the counter is zeroed.

### <a id='s8-6-10' />4.6.10 Ninth Line

The integer ICOV, ICOR and IEIG variables recorded on the 9<sup>th</sup> line of the control data section of a PEST control file are not used by any member of the PEST++ suite. Set all of these to 0 for PESTCHEK-friendliness.

## <a id='s8-7' />4.7 Singular Value Decomposition Section

Singular value decomposition (i.e., SVD) as a solution device, and as a mechanism for ensuring numerical stability in solution of an ill-posed inverse problem, is discussed at length by Doherty (2015).

PESTPP-GLM always uses singular value decomposition, or a closely related numerical device, to solve an inverse problem. It uses default settings to govern the operation of this process. However, these can be over-ridden by a user if he/she includes a “singular value decomposition” section in a PEST control file.

If a PEST control file includes a “singular value decomposition” section, then PESTPP-GLM only reads the MAXSING and EIGTHRESH variables from this section. These are used to determine the dimensionality of the calibration solution space, that is the number of combinations of parameters that are estimated through the inversion process. MAXSING sets the dimensionality of this space directly. EIGTHRESH sets it implicitly to the index immediately preceding that at which the square of the singular value is EIGTHRESH times the maximum singular value. Singular values pertain to Q<sup>½</sup>J, where Q is the weight matrix and J is the Jacobian matrix. The squares of these singular values pertain to J<sup>t</sup>QJ. See Doherty (2015), and section 6 of this manual, for further details.

Unless you wish to over-ride internal PESTPP-GLM settings for implementation of singular value decomposition, it is best to omit the “singular value decomposition” section from the PEST control file. If you do decide to include it, PESTCHEK-friendly values for control variables are those shown in figure 4.2. However, set MAXSING to a number equal to, or greater than, the number of parameters featured in the PEST control file unless you specifically wish to reduce the dimensionality of the inverse problem solution space.

PESTPP-GLM, PESTPP-IES, and PESTPP-DA support only SVD-based inversion and contain internal default values for the SVD truncation arguments. If this section exists, then MAXSING and EIGTHRESH override internal defaults, even if SVDMODE is set to 0.

## <a id='s8-8' />4.8 Parameter Groups Section

### <a id='s8-8-1' />4.8.1 General

Every parameter must belong to a parameter group; the group to which each parameter belongs is denoted by the parameter-specific PARGP variable supplied in the “parameter data” section of the PEST control file.

Each parameter group must possess a unique name. For PEST this name must be 12 characters or less in length; for programs of the PEST++ suite it must be 200 characters or less in length. However, certain advantages accrue if the name is less than six characters in length. As is described in part II of the PEST manual, the PEST ADDREG1 utility (which adds Tikhonov regularisation to a PEST control file) groups prior information equations associated with different parameter groups into different regularisation groups. A prefix of “regul\_” is appended to parameter group names in formulating prior information group names. The last six characters of a parameter group name are lost (if they exist) in formulating these names. If the first six characters of two parameter group names are the same, prior information group names formulated in this way are not unique.

Notwithstanding the role of the PEST ADDREG1 utility, the primary purpose of parameter groups is to provide a basis for assignment of variables which govern calculation of finite-difference derivatives. These variables are assigned to parameter groups, rather than to individual parameters, because the number of the latter may be very large in many inversion contexts. At the time of writing, programs of the PEST++ suite which calculate derivatives using finite parameter differences are PESTPP-GLM (unless it us implementing global optimisation) and PESTPP‑OPT. PESTPP-OPT calculates derivatives with respect to both model parameters and decision variables; the word “parameter” is used to refer to both of these in the discussion that follows.

Tied and fixed parameters must also be assigned to groups; however, as derivatives are not calculated with respect to these parameters, the groups to which they belong are of no significance.

The many options available for finite-difference derivatives calculation are discussed in section 3.3 of this manual, as are the variables which control these options. That discussion is not repeated here; only a short description of the role of each variable is presented below.

Minimalist specifications (i.e., specifications which pertain only to functionality offered by members of the PEST++ suite) of the “parameter groups” section of a PEST control file are provided in figure 4.4.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* parameter groups<br>
PARGPNME INCTYP DERINC DERINCLB FORCEN DERINCMUL DERMTHD<br>
(<em>one such line for each parameter group</em>)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.4. Minimalist specifications for the “parameter groups” section of a PEST control file.

### <a id='s8-8-2' />4.8.2 Parameter Group Variables

**PARGPNME**
PARGPNME is the parameter group name. This must be a maximum of 200 characters in length. However, if compatibility with the PEST suite is sought, it should be 12 characters or less in length, though for reasons stated above, there are occasions when its length is best limited to six characters.

If a group is featured in the “parameter groups” section of a PEST control file it is not essential that any parameters belong to that group. However, if, in the “parameter data” section of a PEST control file, a parameter is declared as belonging to a group that is not featured in the “parameter groups” section of the same PEST control file, an error condition will arise.

**INCTYP**
INCTYP is a character variable which can assume the values “relative” or “absolute”. If it is “relative”, the increment used for forward-difference calculation of derivatives with respect to any parameter belonging to the group is calculated as a fraction of the current value of that parameter; that fraction is provided as the real variable DERINC. However, if INCTYP is “absolute” the parameter increment for parameters belonging to the group is fixed, being again provided as the variable DERINC.

Thus, for example, if INCTYP is “relative” and DERINC is 0.01 (a suitable value in many cases), the parameter increment for each group member is calculated as 0.01 times the current value of that parameter; this applies in all iterations of the inversion or optimisation process. However, if INCTYP is “absolute” and DERINC is 0.01, the parameter increment is the same for all members of the group over all iterations, this being 0.01.

For the “relative” option, a DERINC value of between 0.01 and 0.02 is often appropriate. However, no suggestion for an appropriate DERINC value can be provided for the “absolute” increment option; the most appropriate increment will depend on parameter magnitudes and types.

**DERINCLB**
If a parameter increment is calculated as “relative”, it may become too low if the parameter’s value becomes very small. A parameter increment becomes “too low” if it does not allow reliable derivatives to be calculated with respect to that parameter because of round-off errors incurred in the subtraction of nearly equal model outputs.

To circumvent this possibility, an absolute lower bound can be placed on parameter increments; this lower bound is the same for all group members, and is provided as the value of the DERINCLB control variable. Thus, if a parameter value is currently 1000.0 and it belongs to a group for which INCTYP is “relative”, DERINC is 0.01, and DERINCLB is 15.0, the parameter increment will be 15.0 instead of 10.0 calculated on the basis of DERINC alone. If you do not wish to place a lower bound on parameter increments in this fashion, you should provide DERINCLB with a value of 0.0.

If INCTYP is “absolute”, DERINCLB is ignored.

**FORCEN**
The character variable FORCEN (an abbreviation of “<u>for</u>ward/<u>cen</u>tral”) determines whether derivatives for group members are calculated using forward differences, or using one of the variants of the central difference method.

If FORCEN for a particular group is “always_2”, derivatives for all parameters belonging to that group will always be calculated using the forward difference method; filling of the columns of the Jacobian matrix corresponding to members of the group will require as many model runs as there are adjustable parameters in the group. If FORCEN is provided as “always_3”, the filling of these same columns will require twice as many model runs as there are parameters within the group. However, the derivatives will be calculated with greater numerical precision.

If FORCEN is set to “switch”, derivatives calculation for all adjustable group members begins using the forward difference method. However, it switches to the central difference method for the remainder of the inversion process on the iteration after which the relative objective function reduction between successive iterations is less than PHIREDSWH. A value for PHIREDSWH is supplied in the “control data” section of the PEST control file.

Experience has shown that in most instances, the most appropriate value for FORCEN is “switch”. This allows speed to take precedence over accuracy in the early stages of an inversion or optimisation process when accuracy is not critical to objective function improvement, and accuracy to take precedence over speed later in the process when achievement of an objective function improvement requires that derivatives be calculated with as much precision as possible.

**DERINCMUL**
If derivatives are calculated using one of the three-point methods, the parameter increment is added to the current parameter value prior to a model run, and then subtracted prior to another model run. In some cases it may be desirable to increase the value of the increment when calculating derivatives using a three-point method. The real variable DERINCMUL allows you to do this. If three-point derivatives calculation is employed, the value of DERINC is multiplied by DERINCMUL; this applies whether DERINC holds the increment factor, as it does for the “relative” or “rel_to_max” increment types, or holds the parameter increment itself, as it does for the “absolute” increment type.

A DERINCMUL value of between 1.0 and 2.0 is usually satisfactory.

**DERMTHD**
As is described in section 3.3 of this manual, the three-point method of derivatives calculation implemented by programs of the PEST++ suite has two variants. If FORCEN for a particular parameter group is set to “always_3” or “switch”, the program must be informed of which alternative to employ. This is accomplished through the character variable DERMTHD, which must be supplied as “parabolic” or “outside_pts”. If FORCEN is set to “always_2” for a particular group, you must still provide one of these two legal values for DERMTHD; however, for such a parameter group, the value of DERMTHD has no bearing on derivatives calculation for its member parameters.

On most occasions, FORCEN should be set to “switch” while DERMTHD should be set to “parabolic”.

**PESTCHEK-Friendly**
Programs of the PEST++ suite which do not calculate finite difference derivatives ignore the contents of the “parameter groups” section of a PEST control file. Nevertheless, as was discussed above, sensible values should still be provided for variables appearing in this section so that PESTCHEK does not object. PESTCHEK will raise no objections to the values listed in figure 4.2 unless the initial values of some parameters are zero. Then a non-zero value for DERINCLB is required.

## <a id='s8-9' />4.9 Parameter Data Section

### <a id='s8-9-1' />4.9.1 General

It is the task of programs of the PEST++ suite to adjust parameters or decision variables in order to achieve some goal. This goal varies from program to program. They include

- achievement of a good fit with a calibration dataset (PESTPP-GLM);

- management optimisation under chance constraints (PESTPP-OPT, PESTPP-SQP, PESTPP-MOU);

- exploration of global sensitivity (PESTPP-SEN);

- sampling of a posterior parameter distribution or ensemble-based parameter estimation (PESTPP-IES).

For the sake or brevity in the following discussion, the term “parameter” refers to both parameters and decision variables, both or which represent adjustable model input quantities.

For every parameter that is cited in a template file, ten pieces of information must be provided in the PEST control file in which the name of that parameter file is cited. Conversely, every parameter featured in a PEST control file must be cited at least once in a template file.

The “parameter data” section of a PEST control file is divided into two parts; in the first part of this section a line must be dedicated to each parameter. The second part of this section provides extra information for tied parameters, namely the name of the parameter to which each such tied parameter is linked. If there are no tied parameters, the second part of the “parameter data” section of a PEST control file is omitted.

Each item of parameter data is now discussed in detail. Specifications of the “parameter data” section of a PEST control file are provided in figure 4.5.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* parameter data<br>
PARNME PARTRANS PARCHGLIM PARVAL1 PARLBND PARUBND PARGP SCALE OFFSET DERCOM<br>
(<em>one such line for each parameter</em>)<br>
PARNME PARTIED<br>
(<em>one such line for each tied parameter</em>)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.5. Specifications of the “parameter data” section of a PEST control file.

### <a id='s8-9-2' />4.9.2 First Part

**PARNME**
PARNME is the parameter name. Each parameter name must be unique. For PEST-suite programs a parameter name must be 12 characters or less in length while for programs of the PEST++ suite, its name can extend to 200 characters in length. The name is case insensitive.

**PARTRANS**
PARTRANS is a character variable which must assume one of four values, these being “none”, “log”, “fixed” or “tied”.

If you wish that a parameter be log-transformed throughout an inversion or uncertainty analysis process, the value “log” must be provided: PESTPP-OPT does not allow log transformation of decision variables. Logarithmic transformation of some parameters may have a profound effect on the success of these processes. If a parameter is log-transformed, programs of the PEST++ suite adjust the log of the parameter rather than the parameter itself. For those programs which calculate derivatives, the column of the Jacobian matrix pertaining to that parameter actually contains derivatives with respect to the log of the parameter. However, when you supply the parameter’s initial value (PARVAL1), and its upper and lower bounds (PARUBND and PARLBND), these must pertain to the parameter itself; likewise, at the end of the inversion or uncertainty analysis process, a PEST++ program provides the value of the parameter value itself rather than the log of its value.

Experience has shown repeatedly that log transformation of at least some parameters can make the difference between a successful inversion process and an unsuccessful one. This is because, in many cases, the relationship between model outputs and parameters is more linear if certain parameters are log-transformed. It also follows from the fact that, implied in log-transformation is normalisation of parameters with respect to their innate variability. An inversion process is thereby able to access, to some extent at least, the benefits which follow from Kahunen-Loève transformation of parameters; see Doherty (2015).

However, caution must be exercised when designating parameters as log-transformed. A parameter which can become zero or negative in the course of an inversion process must not be log-transformed; hence if a parameter’s lower bound is zero or less, programs of the PEST++ suite will disallow logarithmic transformation of that parameter. (Note, however, that by using an appropriate SCALE and OFFSET, you can ensure that parameters never become negative. Thus, if you are estimating the value for a parameter whose domain, as far as the model is concerned, is the interval \[‑9.99, 10\], you can shift its effective domain to \[0.01, 20\] by designating a SCALE of 1.0 and an OFFSET of -10.0. Similarly, if a parameter’s domain is entirely negative, you can make its effective domain entirely positive by supplying a SCALE of -1.0 and an OFFSET of 0.0.)

If a parameter is fixed, it takes no part in an inversion, uncertainty analysis or optimisation process. This is implemented by endowing PARTRANS for that parameter with a value of “fixed”. If a parameter is linked to another parameter, this is signified by a PARTRANS value of “tied”. In the latter case the parameter plays only a limited role in the inversion or optimisation process. However, the parameter to which the tied parameter is linked (this “parent” parameter must be neither fixed nor tied itself) takes an active part in this process; the tied parameter simply “piggy-backs” on the parent parameter, the value of the tied parameter maintaining at all times the same ratio to the parent parameter as the ratio of their initial values. The parent parameter of each tied parameter must be provided in the second part of the “parameter data” section of the PEST control file.

If a parameter is neither fixed nor tied, and is not log-transformed, the parameter transformation variable PARTRANS must be supplied as “none”.

If a particular inversion, uncertainty analysis or optimisation problem would benefit from a more complex parameter transformation type than logarithmic, and/or if more complex relationships between parameters than ratio maintenance are required, these can be accomplished through use of the parameter pre-processor PAR2PAR supplied with the PEST suite; see part II of the PEST manual for details. It can also be accommodated using “secondary parameter” functionality available through PEST_HP; see documentation of PEST_HP for details.

**PARCHGLIM**
This character variable is used to designate whether an adjustable parameter is relative-limited, factor-limited or absolute-limited; see section 3.2.5 of this manual, and the discussion of the RELPARMAX and FACPARMAX control variables. PARCHGLIM must be provided with a value of “relative” or “factor”. The former designates that alterations to a parameter’s value are factor-limited whereas the latter designates that alterations to its value are relative-limited.

The following are aspects of change limit specifications:

- The only members of the PEST++ suite which imposes limits on parameter changes in this way are PESTPP-GLM and (optionally) PESTPP-IES (through the *ies_enforce_chglim* option).

- If a parameter is tied or fixed, its change limit is ignored.

- Parameters that are log-transformed cannot be assigned a relative change limit; they can only be assigned a factor change limit.

- At the end of each iteration of the inversion process, PESTPP-GLM lists the maximum factor and relative change undergone by any parameter.

**PARVAL1**
PARVAL1, a real variable, is a parameter’s initial value. For a fixed parameter, this value remains invariant during an inversion, uncertainty analysis or optimisation process. For a tied parameter, the ratio of PARVAL1 to the parent parameter’s PARVAL1 sets the ratio between these two parameters that is maintained throughout the inversion, uncertainty analysis or optimisation process. For an adjustable parameter PARVAL1 is the parameter’s starting value which, together with the starting values of all other adjustable parameters, is successively improved during an inversion or optimisation process.

If using PESTPP-GLM or PESTPP-IES, the initial value of a parameter should be the pre-calibration estimate of the parameter’s value based on expert knowledge alone. Through use of the PEST ADDREG1 utility (see part II of the PEST manual), this value can also be specified as the parameter’s “preferred value” when implementing Tikhonov regularisation.

Caution should be exercised in choosing an initial parameter value of zero for the following reasons.

- If using PESTPP-GLM, a parameter cannot be subjected to relative or factor change limits during the first iteration of an inversion process if its value at the start of that iteration is zero. Furthermore, FACORIG cannot be used to modify the action of RELPARMAX and FACPARMAX (the relative- and factor-limiting control variables) in later iterations.

- A relative increment for derivatives calculation cannot be evaluated during the first iteration of parameter adjustment for a parameter whose initial value is zero. If the parameter belongs to a group for which derivatives are specified as “relative”, a non-zero DERINCLB variable must be provided for that group.

- If a parameter has an initial value of zero, the parameter can be neither a tied nor a parent parameter as the tied:parent parameter ratio cannot be calculated.

**PARLBND**
These two real variables represent a parameter’s lower and upper bound respectively. For adjustable parameters the initial parameter value (PARVAL1) must lie between these two bounds. However, for fixed and tied parameters the values you provide for PARLBND and PARUBND are ignored. (The upper and lower bounds for a tied parameter are determined by the upper and lower bounds of the parameter to which it is tied, and by the ratio between the two.)

**PARGP**
PARGP is the name of the group to which a parameter belongs. As discussed above, parameter group names must be twelve characters or less in length and are case-insensitive. Any group which is cited in the “parameter data” section of a PEST control file must be properly defined in the “parameter groups” section of that file.

**SCALE**
Just before a parameter value is written to a model input file, it is multiplied by the real variable SCALE, after which the real variable OFFSET is added. The use of these two variables allows you to redefine the domain of a parameter. Because they operate on the parameter value “at the last moment” before it is written to a model input file, they take no part in an inversion/optimisation process; in fact they can “conceal” from programs of the PEST++ suite the true value of a parameter as seen by the model. Instead, a PEST++ program adjusts the parameter *k<sub>p</sub>* where *k<sub>p</sub>* = (*k<sub>m</sub>* - *o*)/*s*. Here *k<sub>p</sub>* is the parameter adjusted by a PEST++ program, *k<sub>m</sub>* is the parameter seen by the model, and *s* and *o* are the SCALE and OFFSET for that parameter. If you wish to leave a parameter unaffected by SCALE and OFFSET (the usual case), set the SCALE to 1.0 and the OFFSET to 0.0.

**DERCOM**
PESTPP-GLM (but not PESTPP-OPT) can use different commands to run a model when calculating derivatives with respect to different parameters. The value of the DERCOM variable associated with a particular parameter is the number of that command. Commands are listed in the “model command line” section of a PEST control file. They are implicitly numbered in order of appearance, starting at 1.

In most instances of PEST++ usage, only one command is used to run the model. DERCOM should be set to 1 for all parameters.

### <a id='s8-9-3' />4.9.3 Second Part

The second part of the “parameter data” section of a PEST control file is comprised of one line for each tied parameter; if there are no tied parameters, the second part of the “parameter data” section must be omitted.

Each line within the second part of the “parameter data” section of a PEST control file consists of two entries. The first is PARNME. This is the name of a parameter already cited in the first part of the “parameter data” section of the PEST control file; PARTRANS must be “tied” for this parameter. The second entry on the line, the character variable PARTIED, holds the name of the parameter to which the first-mentioned parameter is tied, i.e., the “parent parameter” of the first-mentioned parameter. The parent parameter must not be a tied or fixed parameter itself.

Multiple tied parameters can be linked to a single parent parameter. However, a tied parameter can, naturally, be linked to only one parent parameter.

Programs of the PEST++ suite support a protocol for tying parameters together that may be convenient in some contexts. This is activated using the *tie_by_group* control variable. Denoting this variable as *true* effectively ties all parameters in a group to a single member of that group so that initial, intra-group parameter ratios are maintained as parameters are adjusted. However, this action does not affect any parameters that a user designates as tied to another parameter, or that has another parameter tied to it.

## <a id='s8-10' />4.10 Observation Groups Section

Specifications for the “observation groups” section of a PEST control file are provided in figure 4.6.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* observation groups<br>
OBGNME<br>
(<em>one such line for each observation group</em>)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.6. Specifications of the “observation groups” section of a PEST control file.

In the “observation groups” section of a PEST control file, a name is supplied for every observation group. These names must be provided one to a line. Observation group names must be 12 characters or less in length for PEST-suite programs. In contrast, for programs of the PEST++ suite, observation group names can extend to 200 characters in length. In both cases these names are case insensitive. A name assigned to one observation group must not be assigned to any other observation group.

Prior information equations are also collected into groups; these groups are also referred to as “observation groups” as they perform an identical role to the groups that represent collected observations.

The same observation group cannot contain both observations and prior information equations.

Observation groups whose name begins with “regul” are special. Observations belonging to these groups are considered to comprise regularisation constraints on an inverse problem. Programs of the PEST++ suite (and PEST itself), give these groups special treatment when PESTMODE is set to “regularisation”. At a minimum, two objective functions are computed. One of these is named the “regularisation objective function”; it is calculated using observations that belong to regularisation groups, i.e., observation groups whose names begin with “regul”. The other objective function (i.e., that computed using members of observation groups whose names do not begin with “regul”) is named the “measurement objective function”.

## <a id='s8-11' />4.11 Observation Data Section

The “observation data” section of a PEST control file is particularly simple. Its specifications are provided in figure 4.7.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* observation data<br>
OBSNME OBSVAL WEIGHT OBGNME<br>
(<em>one such line for each observation</em>)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.7. Specifications of the “observation data” section of a PEST control file.

For every observation cited in a PEST instruction file, there must be one line of data in the “observation data” section of the PEST control file. Conversely, every observation for which data is supplied in the PEST control file must be represented in an instruction file.

Each line within the “observation data” section of a PEST control file must contain four entries. Each of these four entries is now discussed.

**OBSNME**
OBSNME, character variable, contains the observation name. For programs of the PEST suite an observation name must be 20 characters or less in length; for programs of the PEST++ suite, an observation name can extend to 200 characters in length. In both cases it must contain no spaces, and is case-insensitive. Observation names must be unique.

**OBSVAL**
OBSVAL, a real variable, is the field or laboratory measurement corresponding to a model-generated observation. It is the role of many programs of the PEST++ suite to minimise the difference between this number and the corresponding model-calculated number through adjustment of parameter values. This difference is referred to as a residual.

**WEIGHT**
WEIGHT, a real variable, is the weight attached to each residual in calculation of an objective function. The manner in which weights are used in objective function formulation is discussed in section 3.5 of this manual. See also chapter 6.

**OBGNME**
OBGNME is the name of the observation group to which an observation is assigned. When recording objective functions in their respective output files, programs of the PEST++ suite list the contribution made to the total objective function by all observation groups. It is good practice to assign observations of different types to different observation groups. This gives you the ability to choose observation weights in a way that ensures that one observation type does not dominate others in the inversion process by virtue of a vastly greater contribution to the objective function, or that one observation group is not dominated by others because of a diminutive contribution to the objective function.

The observation group name supplied through OBGNME must also be listed in the “observation groups” section of a PEST control file. As has been previously stated, observation group names must be 12 characters or less in length if PEST compatibility is sought. However, PEST++ allows an observation group name to extend to 200 characters in length.

## <a id='s8-12' />4.12 Model Command Line Section

The “model command line” section of a PEST control file supplies the command which programs of the PEST++ suite must use to run the model. Optionally, this section can contain multiple commands; however, not all programs of the PEST++ suite support multiple command line functionality.

PESTPP-GLM (like PEST) supports the use of different commands for running a model to compute derivatives with respect to different parameters. The model command number associated with each parameter is provided by the parameter-specific DERCOM variable which appears in the “parameter data” section of a PEST control file.

Figure 4.8 shows specifications for the “model command line” section of a PEST control file.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* model command line<br>
COMLINE<br>
(<em>one such line for each model command line</em>)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.8. Specifications of the “model command line” section of a PEST control file.

The model command line may be simply the name of an executable file, or it may be the name of a batch or script file containing a complex sequence of steps. You may include the path name in a model command if you wish. If a program of the PEST++ suite is to be successful in running the model, then the model batch or script file, and all executable programs cited therein, must reside in the working folder (i.e., directory) of that program. Alternatively, full paths must be provided for all of these, or it must be ensured that the model batch or script file, and all executable programs cited therein, reside in a folder that is cited in the PATH environment variable. The safest option when parallelising model runs over many computers is to include the batch/script file, and all executable programs cited therein, in the folder of each PEST++ agent.

## <a id='s8-13' />4.13 Model Input Section

The “model input” section of a PEST control file relates PEST template files to model input files Its specifications are provided in figure 4.9.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* model input<br>
TEMPFLE INFLE<br>
(<em>one such line for each template file</em>)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.9. Specifications of the “model input” section of a PEST control file.

For each template file - model input file pair, there should be a line within the “model input” section of the PEST control file containing two entries, namely the character variables TEMPFLE and INFLE. The first of these is the name of a PEST template file while the second is the name of the model input file to which the template file is matched. Filenames which contain a space should be enclosed in quotes. Pathnames should be provided for both the template file and the model input file if they do not reside in the current working folder. Construction details for template files are provided in chapter 2 of this manual.

It is possible for a single template file to be linked to more than one model input file; a separate line must be provided for each such pair of files in the “model input” section of the PEST control file. A model input file cannot be linked to more than one template file.

## <a id='s8-14' />4.14 Model Output Section

The “model output” section of a PEST control file relates PEST instruction files to model output files.

Specifications of the “model output” section of a PEST control file are provided in figure 4.10.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* model output<br>
INSFLE OUTFLE<br>
(<em>one such line for each instruction file</em>)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.10. Specifications of the “model output” section of a PEST control file.

The “model output” section of the PEST control file contains instruction file - model output file pairs. If a filename contains a space, its name must be enclosed in quotes. Pathnames must be provided for both instruction files and model output files if they do not reside in the current working folder. Construction details for instruction files are provided in chapter 2 of this manual.

A single model output file may be read by more than one instruction file. However, any particular observation can only be read once; hence an instruction file cannot be matched to more than one model output file.

## <a id='s8-15' />4.15 Prior Information Section

Prior information can be thought of as observations which pertain directly to parameters themselves. As such, they comprise part of a calibration dataset which, together with the observations themselves, assists in the estimation of parameters. An “observation” which comprises a prior information equation can involve more than one parameter. Relationships between parameters that are encapsulated in prior information equations must be linear. If parameter-constraining “observations” pertain to nonlinear relationships between parameters, these relationships must be calculated by the model itself. The PEST PAR2PAR utility can accomplish this task; see part II of the PEST manual.

The manner in which prior information equations are recorded in the “prior information” section of a PEST control file is not unlike that in which you would write an equation on paper yourself; however, certain strict protocols must be observed. Refer to figure 4.2 for an instance of a PEST control file containing prior information. (PEST utilities such as ADDREG1 and ADDREG2, as well as some of the programs in the Groundwater Data Utility suite, add prior information to a PEST control file automatically. Similar functionality is available in PyEMU.)

Each item on a prior information line must be separated from its neighbouring items by at least one space. Each new article of prior information must begin on a new line. While programs of the PEST suite require that no item of prior information exceed 300 characters in length, this limit does not apply to programs of the PEST++ suite. A continuation character (“&” followed by a space at the start of a line) allows you to write a lengthy prior information equation over several successive lines.

Prior information lines must adhere to the syntax set out in figure 4.11.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>PILBL PIFAC * PARNME + PIFAC * log(PARNME) ... = PIVAL WEIGHT OBGNME<br>
(one such line for each article of prior information)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.11. The syntax of a prior information line.

Each prior information article must begin with a prior information label; this is the character variable PILBL depicted in figure 4.11. Like observation names, this label must be no more than 20 characters in length if PEST-compatibility is required. However, programs of the PEST++ suite will permit a 200-character length for prior information labels. Prior information labels must be unique to each prior information equation.

Following the prior information label is the prior information equation. To the left of the “=” sign there are one or more combinations of a factor (PIFAC) plus parameter name (PARNME), with a “log” prefix to the parameter name if appropriate. PIFAC and PARNME are separated by a “\*” character (which must be separated from PIFAC and PARNME by at least one space) signifying multiplication. All parameters referenced in a prior information equation must be adjustable parameters; i.e., you must not include any fixed or tied parameters in an article of prior information. Furthermore, any particular parameter can be referenced only once in any one prior information equation; however, it can be referenced in more than one equation.

The parameter factor must never be omitted. Suppose, for example, that a prior information equation consists of only a single term, namely that an untransformed, adjustable parameter named “par1” has a preferred value of 2.305, and that you would like this information included in the inversion process with a weight of 1.0. If this article of prior information is given the label “pi1”, the pertinent prior information line can be written as

| pi1 1.0 \* par1 = 2.305 1.0 pr_info |
|-------------------------------------|

If you had simply written

| pi1 par1 = 2.305 1.0 pr_info |
|------------------------------|

programs of the PEST++ suite would have objected, complaining of a syntax error.

If a parameter is log-transformed, you must provide prior information pertinent to the log of that parameter, rather than to the parameter itself. Furthermore, the parameter name must be placed in brackets and preceded by “log” (there is no space between “log” and the following opening bracket). Thus, in the above example, if parameter “par1” is log-transformed, the prior information equation should be rewritten as

| pi1 1.0 \* log(par1) = .362671 1.0 pr_info |
|--------------------------------------------|

All logs are taken to base 10.

The left side of a prior information equation can be comprised of the sum and/or difference of a number of factor-parameter pairs of the type already illustrated; these pairs must be separated from each other by a “+” or “-” sign, with a space to either side of the sign. For example

| pi2 1.0 \* par2 + 3.43435 \* par4 - 2.389834 \* par3 = 1.09e3 3.00 group_pr |
|-----------------------------------------------------------------------------|

Prior information equations which include log-transformed parameters must express a relationship between the logs of those parameters. For example, if you would like the ratio between the estimated values of parameters “par1” and “par2” to be about 40.0, the prior information equation may be written as

| pi3 1.0 \* log(par1) - 1.0 \* log(par2) = 1.60206 2.0 group_pr |
|----------------------------------------------------------------|

To the right of the “=” sign of each article of prior information are two real variables and a character variable, namely PIVAL, WEIGHT and OBGNME. The first of these is the “observed value” of the prior information equation. The second is the weight assigned to the article of prior information in the parameter estimation process. This can be zero if you wish (thereby removing the prior information equation from consideration); however, it must not be negative.

The final item associated with each article of prior information must be the observation group to which the prior information equation belongs. Recall that each observation, and each prior information equation, cited in a PEST control file must be assigned to an observation group. In the course of implementing an inversion process, programs such as PESTPP-GLM and PESTPP-IES calculate the contribution made to the objective function by each such observation group. The name of any observation group to which an item of prior information is assigned must also be cited in the “observation groups” section of the PEST control file. As was discussed above, the name of an observation group must be 12 characters or less in length for PEST-compatibility; however, programs of the PEST++ suite allow observation group names of 200 characters in length.

When adding prior information to a PEST control file, no two prior information equations should apply to exactly the same combination of parameters. Thus, the following pair of prior information lines is illegal.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>pi1 2.0 * log(par1) + 2.5 * log(par2) - 3.5 * log(par3) = 1.342 1.00 obgp1<br>
pi2 4.0 * log(par1) + 5.0 * log(par2) - 7.0 * log(par3) = 2.684 1.00 obgp2<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

If you wish to break a single prior information equation into more than one line, use the continuation character “&”. This must be placed at the beginning of each continuation line, separated from the item which follows it by a space. The line break must be placed between individual items of a prior information equation, not within an item. Thus, the following lines convey the same information as does the first of the above pair of prior information lines.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>pi1<br>
&amp; 2.0<br>
&amp; *<br>
&amp; log(par1)<br>
&amp; +<br>
&amp; 2.5<br>
&amp; *<br>
&amp; log(par2)<br>
&amp; -<br>
&amp; 3.5<br>
&amp; *<br>
&amp; log(par3)<br>
&amp; =<br>
&amp; 1.342<br>
&amp; 1.00<br>
&amp; obgp1<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

However, the following article of prior information is illegal because of the break between “log” and “par2":

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>pi1 2.0 * log(par1) + 2.5 * log<br>
&amp; (par2) - 3.5 * log(par3) = 1.342 1.00 obgp1<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

## <a id='s8-16' />4.16 Regularisation Section

The regularisation section of a PEST control file is optional. If PESTMODE is not set to “regularisation”, it is redundant. If it is set to “regularisation” and a “regularisation” section is not provided, the PESTPP-GLM program (the only program of the PEST++ suite which uses this section) provides default values for the control variables that are featured in it. These variables are now described. To clarify the meanings of some of the terms that appear in the following explanation, see the description of PESTPP-GLM in chapter 6 of this manual. For more general information on regularisation, see Doherty (2015).

**PHIMLIM**
PHILIM is the target measurement objective function; it is the measurement objective function that PESTPP-GLM “aims for” while keeping the regularisation objective function as low as possible. During every iteration of the inversion process, PESTPP-GLM calculates a regularisation weight factor that attempts to achieves this balance.

If you do not know how good a fit can be achieved between model outputs and the calibration dataset, set PHIMLIM very low (for example 1.0E-10) just to see how good a fit you can get between model outputs and field measurements. Meanwhile, the FRACPHIM control variable (see below) can be set to a value such as 0.1; this prevents regularisation constraints on parameter values from being totally ignored on the way to achieving the best possible fit with the data. If it turns out that the fit between model outcomes and the calibration dataset is poor, this may indicate that the model needs refinement; by seeking the best possible fit with the calibration dataset you get to find this out early in the calibration process. However, if the fit is good, then PHIMLIM can be set to a value 5 percent to 10 percent higher than the best measurement objective function attained during this PESTPP-GLM run, before running PESTPP-GLM again. Parameter values achieved during the next PESTPP-GLM run should be far more pleasing than those achieved during the first run; it is normally in achieving the last 5 percent to 10 percent reduction in the measurement objective function that parameters are assigned values that violate sensibility constraints as over-fitting occurs.

**PHIMACCEPT**
During PHIMACCEPT each iteration, just after it has linearised the inverse problem through calculating the Jacobian matrix, and just before it begins calculation of the parameter upgrade vector, PESTPP-GLM calculates the optimal value of the regularisation weight factor for that iteration. This is the value which, under the linearity assumption encapsulated in the Jacobian matrix, results in a parameter upgrade vector for which the measurement objective function is equal to PHIMLIM. However, due to the approximate nature of the linearity assumption, PESTPP-GLM may not be able to lower the measurement objective function to PHIMLIM in spite of the fact that it uses a number of different values for the Marquardt lambda in attempting to do so. If it cannot lower the measurement objective function to an acceptable level, it simply accepts the upgraded parameters, proceeds to the next iteration and tries again. However, if it does succeed in lowering PHIMLIM to an acceptable level, or if it has succeeded in doing this on previous iterations, then PESTPP-GLM slightly alters its philosophy of choosing new Marquardt lambdas, in that it now attempts to lower the regularisation objective function while maintaining the measurement objective below this acceptable level. This acceptable level is PHIMACCEPT; it should be set slightly higher than PHIMLIM in order to give PESTPP-GLM some “room to move” in its attempts to lower the regularisation objective function while keeping the measurement objective function below, or close to, PHIMLIM. It needs this “room to move” because of the fact that it bases its calculations on a linearity assumption that is only approximately satisfied.

Normally PHIMACCEPT should be set between 2 percent and 5 percent greater than PHIMLIM.

**FRACPHIM**
The FRACPHIM variable allows you to set PHIMLIM very low (possibly lower than is achievable), but still retain the benefits of regularisation.

If FRACPHIM is provided with a value of between 0.0 and 1.0 (values of 1.0 or greater are illegal), then PESTPP-GLM calculates a new value for PHIMLIM at the beginning of each iteration of the inversion process. This value is calculated as the current value of the measurement objective function times FRACPHIM, or the user-supplied value of PHIMLIM, whichever is higher. Thus, PESTPP-GLM always “aims for” a measurement objective function that is lower than the current one. However, it does not pursue a target that is so low as to require the complete abandonment of regularisation.

If FRACPHIM is provided with a value of zero or less, it has no effect on the inversion process and PHIMLIM alone sets the target. This is rarely what you want. With FRACPHIM at zero and a PHIMLIM that is lower than the model can achieve, the target is out of reach from the first iteration, so the weight-factor search spends its whole budget travelling down and pins at WFMIN without a single iteration meeting the target.

The default value of FRACPHIM is 0.2, which is the middle of the 0.1 to 0.3 range that PEST recommends; the PEST ADDREG1 utility writes 0.1. Before version 5.2.29 the default was 1.0, which is the conservative end of the range - it asks only that the measurement objective function not increase, so PHIMLIM ends up doing all of the work.

As well as adjusting the value of PHIMLIM during every iteration, PESTPP-GLM also adjusts the value of PHIMACCEPT. This adjustment is made such that, during every iteration, the ratio of PHIMACCEPT to PHIMLIM is the same as that supplied in the PEST control file.

**WFINIT**
WFINIT is the initial regularisation weight factor. During every iteration of the inversion process PESTPP-GLM calculates a suitable regularisation weight factor to employ during that iteration using an iterative, numerical solution procedure; its initial value when implementing this procedure for the first iteration is WFINIT. If there are many adjustable parameters, calculation of the regularisation weight factor for the first iteration can be time-consuming if WFINIT is far from optimal. Hence if you have any idea of what the weight factor should be (for example from a previous PESTPP-GLM run), then you should provide WFINIT with this value. Otherwise simply set it to 1.0.

**WFMIN,**
WFMIN and WFMAX are the minimum and maximum permissible values that the regularisation weight factor is allowed to take. Normally settings of 1.0E-10 and 1.0E10 are suitable; settings of 1.0E-15 and 1.0E15 are normally fine as well. If PESTPP-GLM wishes to transgress these limits it will notify you of this. This normally indicates that regularisation constraints are too weak to ensure inverse problem uniqueness (if the upper weight factor limit is encountered), or that measurement weights are too low (if the lower weight factor limit is encountered).

**WFFAC,**
In order to calculate an appropriate regularisation weight factor to use during any iteration of the inversion process, PESTPP-GLM uses an iterative procedure which begins at the value of the regularisation weight factor calculated during the previous iteration; for the first iteration it uses WFINIT to start the procedure. In the process of finding the weight factor which, under the linearity assumption used in its calculation, will result in a measurement objective function of PHIMLIM, PESTPP-GLM first travels along a path of progressively increasing or decreasing weight factor (it decides which one of these alternatives to explore on the basis of the value of the current measurement objective function with respect to PHIMLIM). In undertaking this exploration, it either multiplies or divides the weight factor by WFFAC; it continues to do this until it has found two successive weight factors which lie on either side of the optimal weight factor for that iteration. Once it has done this, it uses Newton’s method to calculate the optimal weight factor, through a series of successive approximations. When two subsequent weight factors calculated in this way differ from each other by no more than a relative amount of WFTOL, the optimal weight factor is deemed to have been calculated.

Experience has shown that a suitable value for WFFAC is about 1.3; it must be greater than 1.0. WFTOL is best set to somewhere between 1.0E-3 and 1.0E-2. However, if there are many adjustable parameters and PESTPP-GLM consumes a large amount of time in determining the optimal weight factor, a tolerance of somewhat higher than 1E-2 may prove suitable.

**IREGADJ**
PESTPP-GLM does not support the same range of values for IREGADJ as does PEST. When using PESTPP-GLM, IREGADJ should be set to 1 or 0; omitting it from the PEST control file has the same effect as setting it to 0. An IREGADJ setting of 1 instructs PESTPP-GLM to adjust relatively of weighting between regularisation groups prior to calculating an overall, regularisation weight factor. See section 6.2.3 for further details.

## <a id='s8-17' />4.17 Control Variables for PEST++ Programs 

Each of the programs comprising the PEST++ suite requires its own control variables. Unlike variables that control the operation of PEST, variables that are specific to PEST++ programs are not identified by their position in the PEST control file. Instead, they are introduced through a variable-specific keyword.

Any line in a PEST control file that begins with the character string “++” is ignored by PEST-suite programs, and by PESTCHEK. However, programs of the PEST++ suite read these lines, expecting to find one or more keywords.

Some keywords that were once recognised are now deprecated. A deprecated keyword is accepted and then ignored, and the fact that it was ignored is reported on the screen and in the run record file, so that an existing PEST control file can still be read without editing. The keywords in this position are *auto_norm*, *mat_inv*, *upgrade_augment*, *upgrade_bounds*, and the SVD-assist keywords *n_iter_base*, *n_iter_super*, *max_n_super*, *super_eigthresh*, *super_relparmax*, *max_super_frz_iter* and *glm_rebase_super*. A smaller number of keywords have been retired outright, because ignoring them would quietly do something other than what was asked; these are refused by name, with a message saying what replaced them.

Figure 4.12 shows a PEST control file that includes the values of some PEST++ control variables (and a comment line). Wherever a PEST++ keyword is supplied, one or more values for the control variable that is associated with that keyword must follow it in parentheses. Where more than one value is associated with a keyword, these values must be comma-delimited within the parentheses. More than one keyword can be supplied on a “++” line. If so, they must be separated by one or more whitespace characters. Text to the right of a “#” character on a “++” line is ignored, as is a line that begins with “++#”.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>pcf<br>
* control data<br>
restart estimation<br>
5 19 2 2 3<br>
2 3 single point<br>
10.0 -3.0 0.3 0.03 10<br>
10.0 10.0 0.001<br>
0.1<br>
50 0.005 4 4 0.005 4<br>
1 1 1<br>
* parameter groups<br>
ro relative 0.01 0.0 switch 2.0 parabolic<br>
h relative 0.01 0.0 switch 2.0 parabolic<br>
* parameter data<br>
ro1 fixed factor 0.5 .1 10 ro 1.0 0.0<br>
ro2 log factor 5.0 .1 10 ro 1.0 0.0<br>
ro3 tied factor 0.5 .1 10 ro 1.0 0.0<br>
h1 none factor 2.0 .05 100 h 1.0 0.0<br>
h2 log factor 5.0 .05 100 h 1.0 0.0<br>
ro3 ro2<br>
* observation groups<br>
obsgp1<br>
obsgp2<br>
prgp1<br>
* observation data<br>
ar1 1.21038 1.0 obsgp1<br>
ar2 1.51208 1.0 obsgp1<br>
ar3 2.07204 1.0 obsgp1<br>
ar4 2.94056 1.0 obsgp1<br>
ar5 4.15787 1.0 obsgp1<br>
ar6 5.7762 1.0 obsgp1<br>
ar7 7.7894 1.0 obsgp1<br>
ar8 9.99743 1.0 obsgp1<br>
ar9 11.8307 1.0 obsgp2<br>
ar10 12.3194 1.0 obsgp2<br>
ar11 10.6003 1.0 obsgp2<br>
ar12 7.00419 1.0 obsgp2<br>
ar13 3.44391 1.0 obsgp2<br>
ar14 1.58279 1.0 obsgp2<br>
ar15 1.1038 1.0 obsgp2<br>
ar16 1.03086 1.0 obsgp2<br>
ar17 1.01318 1.0 obsgp2<br>
ar18 1.00593 0.0 obsgp2<br>
ar19 1.00272 0.0 obsgp2<br>
* model command line<br>
model.bat<br>
* model input<br>
ves1.tpl a_model.in1<br>
ves2.tpl a_model.in2<br>
* model output<br>
ves1.ins a_model.ot1<br>
ves2.ins a_model.ot2<br>
ves3.ins a_model.ot3<br>
* prior information<br>
pi1 1.0 * h1 = 1.0 3.0 prgp1<br>
pi2 1.0 * log(ro2) + 1.0 * log(h2) = 2.6026 2.0 prgp1<br>
&#35; This is a comment line<br>
++ forecasts(ar18,ar19) parcov(param.unc)<br>
++ lambdas(0.1, 1.0, 10,100)<br>
++ base_jacobian(pest.jco)<br>
++ par_sigma_range(6)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.12. A PEST control file which includes PEST++ control variables.

Values that are supplied with a keyword can be integer, real or text (for example filenames), this depending on the keyword. Text can be optionally surrounded by single or double quotes; this option becomes a necessity if a filename provided with a keyword includes blanks.

If a program of the PEST++ suite does not use a keyword, it simply ignores it. Hence a PEST control file can contain keywords that are pertinent to a number of members of the suite. The PEST++ program that is currently using the PEST control file only reads values for control variables that it recognises. If a ++ argument is not recognised, this will raise an exception; if users want to “forgive” unrecognised ++ args, the “++forgive_unknown_args(true)” should be supplied.

Table 4.2 lists control variables that are common to several programs of the PEST++ suite and are not described in the chapter of a single program. Defaults are in parentheses after the name.

| Variable | Type | Role |
|---|---|---|
| *additional_ins_delimiters* | text | Characters to be treated as additional delimiters when instruction files are processed. |
| *check_tplins(true)* | Boolean | If *true*, check that parameters and observations cited in the PEST control file agree with the template and instruction files at start-up (see section 4.5). |
| *enforce_tied_bounds(false)* | Boolean | Enforce parameter bounds on tied parameters (see section 3.1). |
| *ensemble_output_precision(20)* | integer | Number of significant digits written to ASCII ensemble files. |
| *fill_tpl_zeros(false)* | Boolean | Pad numbers written to template-file parameter spaces with leading zeros (see section 2.3). |
| *forgive_unknown_args(false)* | Boolean | If *true*, unrecognised or unused “++” arguments (or keywords) are reported but do not stop the run. |
| *max_run_fail(3)* | integer | Maximum number of attempts at a model run, and of concurrent runs of the same parameter set (see section 5.3.5.5). |
| *num_tpl_ins_threads(1)* | integer | Number of threads used to process template and instruction files (see section 5.3.5.10). |
| *overdue_resched_fac(1.15)*, *overdue_giveup_fac(100)*, *overdue_giveup_minutes(1.0E+30)* | real | Control rescheduling and abandonment of overdue model runs (see sections 5.3.5.2 to 5.3.5.4). |
| *par_sigma_range(4.0)* | real | Difference between a parameter’s upper and lower bounds, expressed in standard deviations, when the prior parameter covariance matrix is built from bounds. |
| *random_seed(358183147)* | integer | Seed for the random number generator. Also accepted as *rand_seed*. |
| *save_all_runs(false)* | Boolean | Retain every model run in *case.allruns.rns* (see section 5.3.5.19). |
| *save_dense(false)* | Boolean | Write binary ensembles in dense format (*.bin* extension). Applies only if *save_binary* is *true*. |
| *tie_by_group(false)* | Boolean | Tie all adjustable parameters in a group to a single member of that group (see section 4.9.3). |
| *tpl_force_decimal(false)* | Boolean | Write decimal rather than scientific notation to template-file parameter spaces. |

Table 4.2. General PEST++ control variables.

## <a id='s8-18' />4.18 Keyword and External File Control File Format

As of version 4.3.0, the programs in the PEST++ suite support an enhanced control file format, which has been designed to support an increasingly diverse set of tools. This new format requires significantly less “in depth” knowledge of the algorithmic controls over the PEST++ tools from the user as all of these control variables now have internal default values, so arguments that are not specified in the control file simply use these internal defaults. Additionally, the sections of the control file with tables or lists of data (e.g., “\* parameter data”, “\* observation data”, among others) can now be stored in external files; only the name of this file and some optional parsing information is needed in the control file.

Empty blanks lines are tolerated in the enhanced format as are lines that start with “#” as comment lines. Once a “#” is encountered on a line, the remaining characters to the right are ignored. This allows users to have both full comment lines and partial comment lines.

Below is a more detailed description of this enhanced format.

### <a id='s8-18-1' />4.18.1 Keyword and Consolidated Algorithmic Variables

The enhanced control file format now accepts a “\* control data keyword” section. This section replaces the following section in the standard control file format:

- \* control data

- \* singular value decomposition

- \* regularisation

- ++ arguments

Therefore, if users construct a “\* control data keyword” section, these cannot also be listed–an error message will be issued if you try. The format of the “\* control data keyword”, as expected is by keywords. An example section is shown on Figure 4.13. Keyword-value pairs should be separated by one or more whitespace (tabs acceptable as well). For values that have multiple entries (like the PESTPP-GLM control variable “lambdas”), users should comma separate each separate value (as shown on Figure 4.13). If a keyword is not recognised, this will raise an exception; to “forgive” unrecognised keywords, set *forgive_unknown_args* to true.

### <a id='s8-18-2' />4.18.2 External file support

As shown in Figure 4.13, the enhanced control file format allows users to store list-directed input in external files. These files must have the same number of entries on each line and the location of these files in the user’s directory structure must be the path from where the control file is located to where the external file is located. For example, if the control file is saved in the directory “model” and parameter data is stored in the file “parameters.csv”, the entry in the “\* parameter data external” must be “parameters.csv”, regardless of where the calling program is instantiated.

Counters for the number of parameters, observations, etc. are no longer needed. Additionally, the \* parameter group and \* observation group sections are now optional – default values for all \* parameter group entries are available internally for each PEST++ tool that needs parameter group information.

The external file support for listed-directed sections of control file is activated by appending “external” to the section name (Figure 4.13). Multiple external files can be listed for each external section, allowing users to group inputs into separate files if desired.

Each line in the external sections is required to have one entry and may have additional, optional entries. The one required entry is the filename, the optional entries provide instructions for how to parse the file. Currently supported optional entries are:

- “sep” (for separator). Default is “,” (comma). It must be a single character. For whitespace-delimited (one or more whitespaces) use “w”

- “missing_value”. Default is empty/whitespace (for comma-separated). Users are strongly encouraged to supply this option for whitespace-delimited files.

These options should be supplied as whitespace-separated options on the same line as the filename (see Figure 4.13 for an example)

Using the “sep”, each line of the external file must have the same number entries. Additionally, each external file must have a header line for the first row that labels the fields in the file. The names of the fields must be either the formal PEST variable names or an alias. The formal names (and aliases in parentheses if available) for each are listed below:

- \* parameter groups external

  - pargpnme – parameter group name

  - inctyp – increment type

  - derinc – increment value

  - derinclb – absolute lower bound of the increment

  - forcen – central-difference option

  - derincmul – increment multiplier

  - dermthd – derivative method

  - splitthresh, splitreldiff – optional; if present, these are also read

- \* parameter data external

  - parnme(name) – parameter name

  - partrans(transform) – parameter transformation

  - parchglim(change_limit) – parameter change limit type

  - parval1(value) – initial parameter value

  - parubnd(upper_bound) – parameter upper bound

  - parlbnd(lower_bound) – parameter lower bound

  - pargp(group) – parameter group

  - scale – parameter scale

  - offset – parameter offset

  - dercom – derivative command line

  - partied – name of the parent parameter; required only if any parameter is “tied”

- \* observation groups external

  - obgnme – observation group name

- \* observation data external

  - obsnme(name) – observation name

  - obsval(value) – observation value

  - weight – observation weight

  - obgnme(group) – observation group

- \* model input external

  - pest_file – template file name

  - model_file – corresponding model input file name

- \* model output external

  - pest_file – instruction file name

  - model_file – corresponding model output file name

- \* prior information external

  - pilbl – the name of the PI equation

  - equation – the PI equation, including both LHS and RHS

  - weight – the PI equation weight

  - obgnme – the PI equation group

Blank lines and lines that begin with “#” in an external file are skipped. Each of the listed formal names (or its alias) must be found in the header row of the external file. Users can put any additional columns in these external files that they wish – this is a nice way to carry metadata through a PEST++ analysis. It is anticipated that current and future PEST++ tools may require additional columns in external files – those requirements will be listed in the individual tool sections of this manual.

Through the use of these external files, PEST++ programs support the use of following optional quantities:

- *standard_deviation*: If this column appears in any external file for either \* *parameter data external* or *\* observation data external* section, then the rows of that external file with values in the *standard_deviation* column that can be parsed to double-precision floating point values will be used as the prior parameter standard deviation and observation noise standard deviation, respectively. This is to allow the parameter bounds to serve solely an algorithmic function and the weights to be used solely to define a composite objective function. In this way, users can define a prior uncertainty for parameters separate from the parameter bounds and an observation noise separate from observation weights

- *upper_bound, lower_bound*: if this column appears in any external file for *\* observation data external* section, then the rows of that external file with values in the *upper_bound* and/or *lower_bound* column that can be parsed to double-precision floating point values will be used to limit the values of realised observation ensemble values. This is primarily used in the ensemble tools where realisations of noise are drawn and added to the observation values in the control file; In some cases, extreme noise values may be drawn and the use of *upper_bound* and *lower_bound* can reduce the effect of these extreme values by replacing realised observation values greater than *upper_bound* with the value of *upper_bound* and vice versa from *lower_bound*.

Not all external files or even every row in an external file must have a valid value for these optional quantities. For rows where the values are “missing”, the standard operating procedure is applied.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th># comment line<br>
pcf<br>
* control data keyword<br>
# more comments here<br>
pestmode estimation<br>
maxsing 100<br>
#Phimlim 1234 variable commented out<br>
forecasts ar18,ar19<br>
Parcov param.unc # the prior cov matrix in unc file format<br>
lambdas 0.1, 1.0, 10,100 # some lambda values<br>
base_jacobian pest.jcb<br>
par_sigma_range 6<br>
ies_par_en par.jcb<br>
* parameter data external<br>
Par_hk.csv<br>
Par_rech.dat sep w missing_value nan<br>
# observation data split into separate file for each type<br>
* observation data external<br>
head_obs.dat sep w missing_value missing<br>
flux_obs.csv<br>
additional_valuable_obs.csv<br>
* model command line<br>
model.bat<br>
* model input external<br>
Model_input.csv<br>
* model output external<br>
Model_output.csv<br>
* prior information external<br>
Pi.csv<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 4.13. An enhanced PEST control file.

# <a id='s9' />5. Running PEST++ Programs

## <a id='s9-1' />5.1 General

To simplify the following discussion, let PESTPP-XXX signify the name of a program belonging to the PEST++ suite. This can be any of the programs listed in table 1.1.

## <a id='s9-2' />5.2 Model Runs in Serial

### <a id='s9-2-1' />5.2.1 Concepts

Programs of the PEST++ suite have in common the fact that they run a model many times. These runs can be undertaken in serial or in parallel. Where a PEST++ program undertakes model runs in serial, it issues a command directly to the operating system whenever it requires that a model run be undertaken. The command which it issues is provided in the “model command line” section of the PEST control file.

On most occasions of its use, execution of PESTPP-XXX should be initiated from the folder in which a PEST control file resides. In many cases, this folder will also contain all files that are needed by the model. Once the model has run to completion, this folder may then contain all files that the model produces. For this simple setup there is no need to prefix template, instruction and model input/output filenames with relative or absolute paths when referencing them in the PEST control file. However, where setup is not so simple, pathnames must be prefixed to model input and/or output files which do not reside in the PESTPP-XXX working folder.

If the model program resides in the folder from which PESTPP-XXX is run, or resides in a folder that is cited in the PATH environment variable, there is no need to prefix the model command with an absolute or relative pathname in the PEST control file. If the model is a batch or shell script, the same applies to executable programs which are cited in this script. However, if this is not the case, then pathnames are required.

### <a id='s9-2-2' />5.2.2 Running PESTPP-XXX

Where model runs are undertaken in serial, PESTPP-XXX is run using the command

| pestpp-xxx *case* |
|-------------------|

where *case* is the filename base of the PEST control file. The *.pst* extension can be included.

All members of the PEST++ suite support multithreaded template and instruction file processing, which can be important for very high-dimensional problems with hundreds of template and instruction files. The number of threads is controlled by the *num_tpl_ins_threads* option (see section 5.3.5.10). Parallel agents also use this option. Multiple threads use more memory and processor time than a single thread.

## <a id='s9-3' />5.3 Model Runs in Parallel

### <a id='s9-3-1' />5.3.1 Concepts

Tasks that are carried out by programs of the PEST++ suite require that a model be run many times. By undertaking these model runs in parallel, the time required for completion of an inversion or optimisation task can be reduced considerably. Parallel computing facilities include the multiple cores of a personal computer, computers connected through a local network, high-performance or high-throughput computing clusters and cloud computing.

Where model runs that are commissioned by a program of the PEST++ suite are parallelised, each instance of the model must run in its own working folder. It can therefore read its own input files and write its own output files with no interference from other instances of the model. Working folders for these model runs may be situated on one or many different computers. In each case, the computer which owns the folder is the one on which the model should be run. The system command to run the model is issued by the same member of the PEST++ suite, acting as a local supervising program.

Execution of PESTPP-XXX when acting as a local run supervisor (or “agent”) should be initiated in all folders in which parallel model runs are to be undertaken. Hence as many instances of PESTPP-XXX must be initiated as there are folders which are set up for the undertaking of these runs. As stated above, these folders will normally be equipped with a complete set of model input files. Meanwhile, execution of the PESTPP-XXX program that is undertaking inversion, optimisation, sensitivity, or uncertainty analysis (referred to as the PESTPP-XXX “manager”) is initiated in its own working folder on its own computer. There is no reason why this folder cannot coincide with the folder of one of its agents.

Each instance of a PESTPP-XXX agent establishes communication with the PESTPP-XXX manager as soon as both of these programs are running. (It does not matter which of them is started first. Agents can be added to or removed from the computing pool at any time.) The PESTPP-XXX manager is thus always aware of the agents at its disposal. Before it notifies the manager of its existence, each agent performs local calculations to find out how fast its machine is, and provides this information to the manager. The manager updates its database of relative computing speeds as model runs are completed, so that it always knows which agent can commission the fastest model run. (Model execution speed can be affected by other tasks that an agent’s computer may be carrying out, including that of undertaking other model runs under the control of other agents.)

When the PESTPP-XXX manager requires a model run be carried out, it chooses one of its agents to carry out that run. This is normally the agent that is operating on the fastest available machine. It then informs the agent of the parameter values that the model is to use for that run. If there is more than one model command line, it also informs the agent which command to use. On receipt of this information, the local instance of the PESTPP-XXX agent writes model input files using local copies of model template files. It then issues the system command to run the model. When the model has completed execution, the PESTPP-XXX agent reads pertinent numbers from model output files using local copies of instruction files. It then transmits them to the PESTPP-XXX manager and awaits a request to supervise another model run.

In order to write model input files and read model output files, each instance of the PESTPP-XXX agent must have access to template files and instruction files. Normally copies of all template and instruction files that are listed in the PEST control file used by the PESTPP-XXX manager are placed in the working folder of each PESTPP-XXX agent, together with files required by the model. The PESTPP-XXX agent knows of these template and instruction files because it reads the PEST control file when it commences execution.

### <a id='s9-3-2' />5.3.2 Manager to Agent Communication

The PESTPP-XXX manager and the PESTPP-XXX agent communicate with each other using the TCP/IP communications protocol. Where an agent resides on a different machine from that of the manager, network management must permit this kind of communication between them. This permission exists if the manager’s machine can be “pinged” from the agent’s machine, and the agent’s machine can be “pinged” from the manager’s machine.

When the PESTPP-XXX manager commences execution, it opens a so-called “port”. Agents must be informed of the IP address or hostname of the machine on which the manager is operating, and of the number of this port (see below). In contrast, the PESTPP-XXX manager does not need to know the locations of its agents. It knows that an agent exists through the TCP/IP connection which the agent initiates when it commences execution. Acceptance of this connection is sufficient for the communications pathway to exist. Then, whenever the manager requires that an agent carry out a model run, it sends parameter values to that agent through this connection. When the model run that is supervised by the agent is complete, the manager receives the values of model-calculated observations read from model output files by the agent through the same connection. It is oblivious to the location of the agent, and hence of the computer and folder in which these model runs are being carried out.

#### <a id='s9-3-2-1' />5.3.2.1 Network Security

The manager opens a TCP/IP port and accepts a connection from any program that can reach it. Messages between the manager and its agents are not encrypted. Anyone who can reach the manager’s port can therefore join a run as an agent and return made-up model results. Anyone who can watch the network traffic can read parameter values, model outputs and transferred files.

How much this matters depends on the network. On a trusted local network, or the internal network of a computing cluster, the risk is low. The risk is greater on public or shared networks, and on cloud machines whose ports are open to the internet.

The *panther_secret* option (see section 5.3.5.24) stops agents that do not hold a shared secret from joining a run, and detects messages that have been changed or replayed. It does not encrypt messages.

Where network security is a concern, run the manager and agents over a virtual private network (VPN), or a mesh VPN such as Tailscale. This encrypts all traffic between machines and limits who can reach the manager’s port. On cloud machines, also set firewall rules so that only the agents’ addresses can reach the manager’s port. *panther_secret* can be used in addition to either.

### <a id='s9-3-3' />5.3.3 Running PESTPP-XXX as Manager and Agent

When model runs are parallelised, execution of the PESTPP-XXX manager must be initiated using the following command:

| pestpp-xxx case /h :port |
|--------------------------|

As usual, *case* is the filename base of the PEST control file. *port* in the above command signifies a TCP/IP port number that has not already been opened by another program on the machine on which the PESTPP-XXX manager is running. Choosing a high number such as 4000 or above generally forestalls conflicts. “/h” is case-insensitive; “/H” is also acceptable.

When run with this command, the PESTPP-XXX manager opens the nominated port and “listens” on that port for agents that try to connect. Once a connection has been established by a particular agent, communication between the manager and that agent can take place freely.

Execution of each instance of the PESTPP-XXX agent must be initiated as follows:

| pestpp-xxx case /h textstring:port |
|------------------------------------|

*case* is the filename base of the PEST control file. *textstring* can be any of the following:

- the IP version 4 address of the machine on which the PESTPP-XXX manager is running;

- the IP version 6 address of the machine on which the PESTPP-XXX manager is running;

- the UNC (uniform naming convention) hostname of the machine on which the PESTPP-XXX manager is running.

If the manager and multiple agent instances run on the same machine, and that machine is not connected to the internet, only the last of these three options is available. Type

| hostname |
|----------|

in a command line window to ascertain the hostname of a machine.

If, for some reason, an agent ceases execution, or the computer on which it resides loses its connection with the manager, it should be re-started using the above command. An agent does not need a “/r” switch on restart, as its tasks (receive parameters, run the model, send model outputs to the manager) are repetitive and simple.

All of the PEST++ tools also support an "external" run manager, which relies on an external scheme to process model runs. The external scheme interacts with the run storage file (*case.rns*). When the external run manager is used, the model command line(s) in the PEST control file are called only once per batch of runs, so users can call their own run management scheme from the model command. pyEMU can read and update the binary run storage file with the `helpers.RunStor` class. The external run manager is invoked with the “/e” command line switch:

| pestpp-xxx case /e|
|-------------------|

**Warning: with the external run manager, PEST++ does not check the model outputs.** When a model output is read through an instruction file, a value that is not a number (“nan”) or is infinite (“inf”) cannot be read, so the run is counted as failed. With the external run manager the external scheme writes the output values straight into the run storage file and sets each run’s status, and the instruction files are not used to read them. A nan or inf written there is taken as a good model output and goes into the results like any other value – into phi, parameter upgrades, Jacobians, dominance sorting and so on – with no warning. The one exception is the stack runs for chance constraints in PESTPP-MOU, PESTPP-OPT and PESTPP-SQP: a stack run with a nan or inf for a constraint is treated as a failed run. Everywhere else, it is up to the external scheme to mark a run as failed (a run status of -99 with pyEMU’s `helpers.RunStor`) rather than write nan or inf for its outputs.

### <a id='s9-3-4' />5.3.4 Run Management Record File

The PESTPP-XXX manager records all communications between it and its agents in a run management record file. This file is named *case.rmr* where *case* is the filename base of the PEST control file. Each agent writes all information related to communications with the manager to the *panther_agent.rec* file in its local working folder.

### <a id='s9-3-5' />5.3.5 Run Management Control Variables 

The following PESTPP-XXX control variables control parallel run management. They are supplied on lines of the PEST control file that begin with “++”. They are passed directly to the parallel run manager used by all members of the PEST++ family, so their action is the same regardless of the PEST++ program that reads the control file. As described in section 4.17, the value of a PEST++ control variable is enclosed in brackets immediately after its keyword.

#### <a id='s9-3-5-1' />5.3.5.1 Model Run Preemption

For slow models, especially in cloud environments where computing time is paid for, users may not want to wait for runs that are evidently not going to be useful or successful. "Preemption" terminates a run early when there is an indication that it is not useful. The parallel run manager in PEST++ supports preemption in the following ways:

- "partial observations" processing: agents can try to process the output files using the instruction files while the model is still executing. Not all observations can be read, but some may be. The observations that are read are transferred to the manager and stored in the binary run storage file (observations that cannot be read are assigned a null value).

- "drop_violations": PESTPP-IES, PESTPP-DA, PESTPP-MOU, and PESTPP-SQP support a special observation data column named "drop_violations", that when used in conjunction with the inequality observation group naming scheme, is used to identify a model run result that is unacceptable.  If a partial observation request returns a violating value for an observation nominated as a "drop_violation" type, the manager preempts that model run. An example is monitoring the MODFLOW-6 water budget and dropping any model run with a budget error greater than 5%. Because MODFLOW-6 writes the CSV budget file after each output time, a struggling run can be detected early and preempted instead of running to completion.

- *panther_worker_partial_obs_command*: a separate, possibly fault-tolerant system command that processes available model outputs into the form that an instruction file reads. The agent issues this command locally just before it attempts to read partial observations. If the command fails, the current run and the agent are not affected.

- *request_partial_obs_interval*: how often, in minutes, the manager requests partial observations from agents with an active run.

- *panther_worker_status_file*: a file whose last few characters are sent to the manager with each partial reply.

- *pest.stp* extensions for interactive preemption (section 5.3.5.11).

- the PEST++ API for interactive preemption (section 5.5).

#### <a id='s9-3-5-2' />5.3.5.2 overdue_resched_fac

If the run manager is still awaiting completion of a simulation that has run for more than *overdue_resched_fac* times the average model run time (calculated from previous successful runs), it asks another agent to start the same run if one is available. The maximum number of concurrent runs that employ the same set of parameters is set by the *max_run_fail* control variable (this variable is further discussed below). Re-running a simulation on another agent guards against the computer on which the delayed run is executing having become busy with other tasks. The first of the concurrent model runs to finish successfully is accepted, and the remaining concurrent runs are terminated by PESTPP-XXX. If *max_run_fail* is set to 1, however, concurrent model run scheduling is not undertaken.

The value of *overdue_resched_fac* must be a real number that is 1.0 or greater. Its default value is 1.15. A larger value may be desirable in circumstances where the time required for completion of a simulation is sensitive to parameter values.

#### <a id='s9-3-5-3' />5.3.5.3 overdue_giveup_fac

The value of *overdue_giveup_fac* is a real number. If a simulation has taken more than *overdue_giveup_fac* times the average model run time and is still not complete, the run manager declares the run to have failed and instructs the supervising agent to kill it. The agent is then free to supervise another model run. The default value of *overdue_giveup_fac* is 100.0, except for PESTPP-IES, PESTPP-DA, PESTPP-MOU and PESTPP-SQP, which use a default value of 2.0 unless the user supplies a value.

#### <a id='s9-3-5-4' />5.3.5.4 overdue_giveup_minutes

This control variable can be used to place a “hard” upper bound on the acceptable model run time. The value of *overdue_giveup_minutes* must be a real number. A model run is deemed to have failed if it has been executing for more than this number of minutes. This criterion works as an “or” condition with *overdue_giveup_fac*: a model run is marked as a failure if its duration exceeds *overdue_giveup_minutes* or *overdue_giveup_fac* times the average model run time. The default value is 1.0E+30, which effectively disables it. The bound is applied to each model run on its own, whether or not other agents are idle and regardless of the average run time: a run that passes it is killed, counted as a failure of that parameter set, and requeued if *max_run_fail* allows another attempt.

#### <a id='s9-3-5-5' />5.3.5.5 max_run_fail

A model run is declared to have failed if the agent cannot read one or more of the model’s output files. Excessive execution time can also be deemed a model run failure, as discussed above. Run failure is normally caused by the model failing to run with the parameter set it was given. It can also be caused by external problems such as operating system faults or network failure. The parallel run manager can therefore attempt a failed model run again on another agent, up to a maximum number of failures set by the integer *max_run_fail*. A value of 1 requests no repetition of model runs. The default value is 3, except for PESTPP-IES, PESTPP-DA, PESTPP-MOU and PESTPP-SQP, which use a default value of 1 unless the user supplies a value.

As discussed above, *max_run_fail* is also used to control the number of concurrent runs that are allowed when the *overdue_resched_fac* criterion is exceeded.

#### <a id='s9-3-5-6' />5.3.5.6 panther_agent_restart_on_error

In certain Wide Area Network (WAN) environments, manager-agent communications can become “broken”, or “half-open”, where one side does not know that the other has closed the connection. This can happen with TCP/IP connections when there are long periods of no communication, such as during extended periods when the PEST++ manager is busy calculating parameter upgrades or undertaking localisation calculations in PESTPP-IES. To help alleviate this, a separate run manager ping thread pings agents at least once every two minutes when the run manager is idle (that is, when the manager is not communicating with agents but is busy with other intensive calculations). In addition, agents can be restarted if communication errors still occur, instead of terminating or remaining in a half-open state. By default this option is inactive (it is set to *false*). It is activated by supplying ++*panther_agent_restart_on_error(true)*.

#### <a id='s9-3-5-7' />5.3.5.7 panther_agent_no_ping_timeout_secs

An agent terminates (if *panther_agent_restart_on_error* is *false*) or restarts (if it is *true*) when no ping message has been received from the run manager for more than the number of seconds given by *panther_agent_no_ping_timeout_secs*. The default value is -1; a value of zero or less disables the check.

#### <a id='s9-3-5-8' />5.3.5.8 panther_agent_freeze_on_fail

It can be difficult to debug run failures in a parallel run environment, especially when agents are on separate hosts. When a run fails, the run manager immediately schedules another run on the same agent, which rewrites the template files and erases temporary files, making it nearly impossible to investigate the cause of the failure. Supplying *panther_agent_freeze_on_fail* as *true* in the control file read by an agent causes that agent to “freeze” when a run fails. The freeze can only be undone by forcing the agent to exit and restarting it. Freezing the agent allows direct inspection of all temporary files related to the failed run.

#### <a id='s9-3-5-9' />5.3.5.9 panther_echo

The manager updates its run summary on screen in place, using a carriage return. If stdout and stderr of the manager are redirected to a file, the carriage return is ignored or converted to a line return and the file can grow large. Supplying *panther_echo(false)* turns off this updating during the run sequence. The run management process can still be inspected through the run management record file. The default is *true*.

#### <a id='s9-3-5-10' />5.3.5.10 num_tpl_ins_threads

For very high-dimensional problems, the time required to process template and instruction files can be considerable. The parallel agents can multithread these input and output processing operations. By default one thread is used. The number of threads used is the minimum of the number of files and the value of *num_tpl_ins_threads*. Multithreading uses more memory and processor time.

#### <a id='s9-3-5-11' />5.3.5.11 pest.stp

Users may want to stop a PEST++ tool at a certain stage of the algorithm. Ctrl+C quits (nearly) immediately without recording any results from the current stage. For example, during an ensemble evaluation with PESTPP-IES or PESTPP-DA, users may not want to wait for one or more very slow model runs to finish, but still want the results of the completed runs to be written to files. In this case, users can place a file named “pest.stp” (case sensitive, lower case) in the folder where the PESTPP-XXX manager is running, with “1” or “2” as the first whitespace-delimited token on its first line. The PESTPP-XXX manager then exits gracefully. If the file is detected during run management, all remaining runs (queued or running) are marked as failed (supported by both the parallel and serial run managers), the algorithm records any relevant results, and PESTPP-XXX exits gracefully.

Alternatively, users may want the run manager to stop waiting for slow runs without quitting PESTPP-XXX. In this case, users create the “pest.stp” file with “4” as the first whitespace-delimited token on the first line. The run manager marks all remaining runs as failed and returns control to the calling program. The program continues its execution and removes the pest.stp file, so the file is gone the next time the run manager is called.

Two further values are supported exclusively by the parallel run manager and relate to model run preemption (section 5.3.5.1). They do not stop anything; they act on the batch of runs in progress.

A “5” as the first token in pest.stp file asks every agent that is currently running a model for whatever model outputs can be read so far, as *request_partial_obs_interval* polling does (section 5.3.5.20). The runs are not disturbed. The manager reports how many agents were asked, and “pest.stp” is removed so that the request is not repeated on the next pass of the scheduling loop. The current partial observations are then written into the run storage file, which can be processed by pyEMU.

A “6” in the pest.stp file identifies a specific model run to abandon. The “6” is followed by whitespace and an integer run id, as defined in the run storage file and the run management record file. For example, “6 41” kills and abandons run 41. This is the surgical form of the “4” command: where “4” gives up on every outstanding run, “6” gives up on the one run that is holding everything else up. A “6” with no run identifier after it is reported and ignored.

#### <a id='s9-3-5-12' />5.3.5.12 panther_transfer_on_finish/panther_transfer_on_fail

In some cases, users may want to retrieve one or more model output files from the agent working directories and collect those files in the master directory. For example, users may want an entire model output binary file for further processing after a successful model run. Or, if a model run fails to complete, users may wish to see certain model input/output files to diagnose issues. In a parallel run setting, both of these tasks can be difficult. The PEST++ tools therefore allow files to be transferred from the agent folders to the manager folder through the *panther_transfer_on_finish* and *panther_transfer_on_fail* options. Each option is a comma-separated list of file names (or a single file name). After successful completion or run failure, respectively, the run manager transfers the nominated files to the manager working folder. The files transferred are those listed in the *agent’s* control file, so different files can be transferred from each agent. To avoid naming conflicts in the manager folder, the saved file name is prepended with a unique tag starting with “ftx\_” and a counter. Additional metadata information including agent hostname, agent working directory, run manager run id value, run manager group id value and run manager information text (this information text usually includes information like realisation name from PESTPP-IES/PESTPP-DA and parameter name for Jacobian filling and global sensitivity analysis) are added to the run management record file along with the unique “ftx\_” tag, so that users can determine which agent and context a file originated from.

#### <a id='s9-3-5-13' />5.3.5.13 panther_poll_interval

Once a panther agent is initialised, it tries to connect to the manager. On some operating systems, each attempt opens an operating system “file handle”, and many handles can accumulate if the agent waits a long time. To prevent this, the agent sleeps between connection attempts for the number of seconds given by *panther_poll_interval*, a real value. The default is 1 second.

#### <a id='s9-3-5-14' />5.3.5.14 panther_persistent_workers

By design, panther agents persist for the duration of a PESTPP run. All PESTPP-XXX programs have iterative steps that leave agents idle, and with long and variable run times the idle time can be significant and wasteful where computing time is paid for. *panther_persistent_workers* is a Boolean option (default *true*) that, if *false*, shuts down agents when no more forward runs are requested. This decreases idle time but requires users to restart agents manually for the next batch of forward runs, because all agents are shut down at the completion of a batch. It is recommended to set *panther_master_timeout_milliseconds* to a higher value (\>=1000) if setting *panther_persistent_workers* to *false* to prevent overloading the master.


#### <a id='s9-3-5-15' />5.3.5.15 panther_master_timeout_milliseconds

Where the forward model run time is very short, the manager should be as responsive as possible. Where network traffic is heavy and latency is high, the manager should be patient when communicating with agents. The *panther_master_timeout_milliseconds* option controls how quickly the manager responds to requests. A positive value is used as a fixed timeout. The default value of -999 lets the manager choose a timeout of at most 500 milliseconds, based on the average model run time. If “deadlock” occurs on the manager, increase the value.

#### <a id='s9-3-5-16' />5.3.5.16 panther_master_echo_interval_milliseconds

Where the forward model run time is very short, echoing as fast as agents communicate can slow the responsiveness of the host machine. The *panther_master_echo_interval_milliseconds* option controls how often the manager reports to the screen. The default is 1000 milliseconds.

#### <a id='s9-3-5-17' />5.3.5.17 panther_ping_interval_secs()

The manager pings each agent periodically to confirm that it is still alive and to hold the connection open. This variable sets that interval, in seconds; its default value is 60. The user can set this as high as 120 seconds but not higher. It is read when the run manager is created, so it cannot be changed once execution is under way.

#### <a id='s9-3-5-18' />5.3.5.18 condor_submit_file()

PESTPP-GLM only. If a value is supplied, PESTPP-GLM uses the HTCondor-aware form of the PANTHER manager and submits its agents using the named HTCondor submit file; the file must exist when execution commences. If no value is supplied, agents are started by the user in the usual way.

#### <a id='s9-3-5-19' />5.3.5.19 save_all_runs()

If supplied as *true*, every model run undertaken over the course of the analysis is copied into a permanent binary storage file named *case.allruns.rns*. Its default value is *false*. See section 5.4.2.

#### <a id='s9-3-5-20' />5.3.5.20 request_partial_obs_interval()

An inequality observation can be violated long before a model run finishes. Where that is so, the run is a foregone conclusion: its results will be discarded when they arrive, and every minute it continues is an agent not doing useful work. Preemption ends such a run early.

Supply *request_partial_obs_interval* with the interval, in minutes, at which running models should be asked what they have so far. Its default value is zero, which disables the asking altogether. On that cadence the manager asks each agent that is running a model for whatever model outputs can be read at that moment. What comes back is recorded against the run and reported in the run management record file, along with whatever the model itself last said if *panther_worker_status_file* is also supplied, and it is available programmatically through the PEST++ API.

Asking is worth doing on its own, so nothing else is required to use this variable. It also does a second job when the *drop_violations* column of the observation data section (section 4.11) has been used to nominate observations: each reply is then tested against those observations using the same violation test that is applied to a completed run, and a run that is already violating is killed and abandoned. Because the test is the same one, a run abandoned this way is a run that would have been discarded on arrival, so preempting it is a saving in wall-clock time and should not change the outcome of the analysis. With nothing nominated, replies are reported and no run is ever abandoned.

This variable is honoured by PESTPP-IES, PESTPP-DA, PESTPP-MOU and PESTPP-SQP. Nominating only observations that carry zero weight is reported as a warning, because the violation test skips them and so no run could ever be abandoned. Partial results are a PANTHER concept: the serial and external run managers have no agents to ask, and agents built before this facility existed are skipped rather than asked.

The older name for this variable, *preemption_poll_interval_minutes*, is still accepted.

#### <a id='s9-3-5-21' />5.3.5.21 panther_worker_partial_obs_command()

A command that an agent runs in its own working directory before it reads model output files for a partial reply, for example to make a still-running model flush its output. If no value is supplied, no command is run. Only used when preemption is active.

#### <a id='s9-3-5-22' />5.3.5.22 panther_worker_status_file()

The name of a file in an agent's working directory. The last few characters of this file are sent to the manager with each partial reply, so that a model's own progress reporting can be seen at the manager. If no value is supplied, no status text is sent. Only used when preemption is active.

#### <a id='s9-3-5-23' />5.3.5.23 panther_agent_max_failed_run_delta()

When several agents run on more than one machine, a single bad host - a failing disk, a missing model executable, a misconfigured environment - can consume a large share of a run batch. Each of its agents accepts work, fails it, and accepts more. Because the failures are spread across several agents, they can look like unrelated one-off problems rather than one machine at fault.

This check is off by default (earlier versions switched it on with a value of 3). When it is switched on by giving *panther_agent_max_failed_run_delta* a value above 0, PEST++ keeps, for each host, the number of runs it has finished or failed and the number that failed, summed across every agent on that host, and compares each host's failure rate with the failure rate of the other hosts still in service:

> expected failures = (runs on host) &times; (failures on other hosts) &divide; (runs on other hosts)

A host is judged an outlier when its failures exceed that expected number by more than *panther_agent_max_failed_run_delta*, and the difference between its failure rate and that of the other hosts is statistically significant (a two-proportion z score above 3.5). The comparison is made on runs rather than on agents because agents are not equal: a machine with faster processors completes more runs per agent, so it also meets more of the model's own failures. The significance test is there because the check is made continually as runs come back; a margin of a few failures on its own is crossed by chance once failures number in the tens.

Only failures that can be pinned on one host are counted. A run that has failed on two different hosts is taken to be a failure of the model at those parameter values, not of either host.

The comparison also means that a problem affecting all hosts equally - a model that fails for some parameter values, or badly chosen parameter bounds - does not trigger it, however unevenly the runs are spread across hosts. Every host then fails at about the same rate and none is an outlier. Only a *concentration* of failures on one machine is flagged.

When a host is judged an outlier, PEST++ does the following, and reports each step to the run management record file:

- every agent on that host is moved to the QUARANTINED state. The agents remain connected and continue to respond to pings, but are given no further runs in the current batch. They are not disconnected: an agent that is disconnected simply reconnects and takes more work, and a closed connection reads like a network fault rather than a decision PEST++ made.
- runs that failed on that host, together with any run active on it at the time, are returned to the waiting queue.
- the failures recorded against those runs on that host are forgiven, so that they are not counted towards *max_run_fail*. The runs failed because of where they were sent, not because of anything about the runs themselves. A run that has also failed on another host keeps its failures.

At most one host is quarantined at a time, so each comparison is made without the hosts already removed. Quarantine lasts for the current batch of runs only: at the start of the next batch, the counts are reset and the agents on quarantined hosts are returned to service. A host that is genuinely at fault is quarantined again after a few failures, and those failures are forgiven when it is.

A summary of quarantined hosts is written to the run management record file at the end of each batch, listing each host with its failure count, the expected number it exceeded, the number of agents removed, and the number of runs returned to the queue. A line is written when no host has been quarantined, so that its absence is not mistaken for the check not having run.

The check applies only when agents are connected from more than one host, since a single host has nothing to be compared against. This is re-evaluated continually, so the check begins to apply as soon as a second host connects. PEST++ will not quarantine the last host still in service, as this would leave no agents to complete the batch.

The default value is 0, which disables the check. A value of 3 is a reasonable starting point when it is wanted.

#### <a id='s9-3-5-24' />5.3.5.24 panther_secret()

By default anything that can reach the manager's port can talk to it. Every message starts with the same fixed five bytes, which are there to screen out stray traffic, not to keep anyone out. Someone on the same network could send the manager made-up model results, or send agents requests to kill runs.

Supplying *panther_secret(<string>)* turns on signing of every message between the manager and its agents. The manager and all agents must be given the same string. Because agents read the same control file as the manager, putting the option in that control file is usually all that is needed. When it is set:

- when an agent connects, the manager and agent each prove to the other that they hold the secret, without sending the secret itself. An agent that cannot prove it is turned away before the manager acts on anything it sends, and the run management record file says why.
- every message after that carries a short code worked out from the secret and the message's contents. A message that has been changed, made up, replayed or reordered fails the check and the connection is closed. Any run that agent had is returned to the waiting queue.
- each connection gets its own keys, made fresh when it connects, so nothing recorded on one connection is any use on another, or after an agent reconnects.

The secret must be at least 20 characters long, and the manager and agents stop with an error if it is shorter. Use a long random string, not a word or a number. The secret is only as safe as the control file that holds it, and anyone who has that file can sign messages. The secret is never written to the record file or the run management record file.

Signing stops messages from being forged or changed. It does not hide them: parameter values, model outputs and transferred files can still be read by anyone who can watch the network traffic.

#### <a id='s9-3-5-25' />5.3.5.25 panther_recv_timeout_secs()

When an agent starts sending a message, the manager reads the whole message before it does anything else. If the agent's machine loses power or its network part way through sending, nothing tells the manager the connection is gone, and without a limit the manager would wait for the rest of the message for ever while every other agent sat idle. *panther_recv_timeout_secs* sets how long, in seconds, the manager waits for more of a message once an agent has started sending it. If nothing more arrives in that time, the manager drops that agent and puts its run back in the queue, the same as for any other lost agent. The run is not counted as a failed run.

The limit is on silence, not on the whole message: a large message that arrives slowly but steadily is never cut off. While the manager is waiting it does not serve any other agent, so a smaller value means a shorter pause when an agent dies part way through a message, but a value that is too small risks dropping an agent whose machine was only briefly stalled (for example, by heavy swapping or a virtual machine being paused). The default is 120 seconds. A value of 0 turns the limit off, so the manager waits for as long as it takes.

#### <a id='s9-3-5-26' />5.3.5.26 panther_max_missed_pings()

The manager pings each agent periodically (see *panther_ping_interval_secs*). An agent answers pings at once, between runs and while its model is running, so an agent that answers nothing for a whole ping interval is most likely on a machine that has frozen, lost power or lost its network, without the connection having been closed. *panther_max_missed_pings* sets how many pings in a row an agent can leave unanswered before the manager drops it and puts any run it had back in the queue; the run is not counted as a failed run. Anything at all received from the agent resets the count. An agent with three or more missed pings is no longer counted as available when the manager decides whether a run can be tried again on another agent. The default is 10, which, with pings every 60 to 120 seconds, means 10 to 20 minutes of complete silence. The smallest allowed value is 1.

When *panther_secret* is not supplied, which is the default, the manager and agents use the original, unsigned messages, and builds of PEST++ with and without this option work together as before. When it is supplied, every agent must also have it and must be a build that supports it. An agent from an older build, or one given no secret or a different secret, is turned away by the manager with a message in the run management record file. An agent that has the secret but connects to a manager without it stops with a message saying so.

## <a id='s9-4' />5.4 Run Book-Keeping Files

A program of the PEST++ suite writes a number of (possibly large) files to the folder from which it is run. These are *case.rns*, *case.rnu* and *case.rnj*, where *case* is the filename base of the PEST control file. These are binary files that are used for temporary storage of “raw” run results. They assist parallel run management and restart of an interrupted PEST++ run. They are removed if PESTPP-XXX exits gracefully. These run storage files can be read and processed using pyEMU.

### <a id='s9-4-1' />5.4.1 Failed Run Storage File

Unlike the *case.rns*, *case.rnu* and *case.rnj* run storage files described above, which are removed when PESTPP-XXX exits gracefully, the run manager also writes a *case.rnf* file that is left behind on purpose. This file records the parameter values for any model runs that were declared permanently failed, that is, runs that were attempted *max_run_fail* times without success, so that the parameter combinations the model could not handle can be identified after the run. Each entry holds the parameter values that were sent to the model, along with the relevant metadata (for example, the realisation name in PESTPP-IES or PESTPP-DA) and the number of times that run was attempted before being given up on. The *case.rnf* file uses the same binary format as the *case.rns* file, so it can be read and processed with pyEMU. It is written incrementally as runs fail, so its contents are available even if PESTPP-XXX is interrupted, and if no runs fail the file is simply left empty.

This file is a useful diagnostic, especially in highly parameterised or ensemble-based analyses where some parameter combinations push the model into a state from which it cannot recover. The parameter values in *case.rnf* identify regions of parameter space that are problematic for the model. They can be used to tighten parameter bounds, adjust the prior, or revisit the model input files. The file is also useful when setting up PEST++ for a new model.

### <a id='s9-4-2' />5.4.2 All Runs Storage File

By default, the temporary run storage files described above hold only the current batch of runs and are removed when PESTPP-XXX exits gracefully. To keep a permanent record of *every* model run undertaken during an analysis, supply the *save_all_runs* control variable as *true* (the default is *false*). When this option is activated, the run manager copies each completed run into an additional binary storage file named *case.allruns.rns*. Unlike the temporary *case.rns*, *case.rnu* and *case.rnj* files, this file is retained after PESTPP-XXX finishes, and it accumulates runs across all iterations or batches rather than being overwritten each iteration. It uses the same binary format as *case.rns*, so it can be read and processed with pyEMU. The *save_all_runs* option is honoured by all programs of the PEST++ suite. On graceful completion, PESTPP-XXX prints a summary of the *case.allruns.rns* file to the screen and to the run record file.

## <a id='s9-4-3' />5.5 PEST++ API

As well as the executables described above, the PEST++ suite can now be built as a shared library with a C interface, so the tools can be driven in-process instead of being launched as programs, not dissimilar to the MODFLOW-6 API. The release bundle carries the library in bin, the header in include and a Python layer in python. Two modules are provided: pestpp_lib.py, a thin binding with one method per library function, and pestpp.py, which presents each tool as a class working in pandas and pyEMU objects.

Using the shared library affords control over the loop the executables run internally, including initialisation, solving algorithms, and run management. A caller program using the API can evaluate the initial ensemble, examine it, change it, and carry on; can take one iteration at a time, changing observation weights or algorithmic variables between iterations; and can take ownership of every batch of model runs, so no model run happens inside a library call that the caller did not ask for.  Users can change a number of PEST++ settings at runtime if desired.

The API is at an early stage and is not yet published as a package on PyPI. See python/README.md in the release bundle for installation and a description of both layers, and the notebooks in examples for worked cases.

## <a id='s9-4-4' />5.6 PESTPP-APPL

PESTPP-APPL is a small utility for models set up with pyemu's *PstFrom* class. *PstFrom* writes a table, *mult2model_info.csv*, listing for each model input file the saved original file, the multiplier (or addend) files to apply to it and how to apply them; at model run time the forward run script normally calls *pyemu.helpers.apply_list_and_array_pars* to read that table and write the model input files. PESTPP-APPL does the same job as a compiled program, which is quicker for large models. It is run from the model's forward run script, once per model run, in the agent's working folder:

pestpp-appl [mult2model_info.csv] [--apply_order *value*] [--threads *n*] [--ignore_functions] [--skip_pilot_points]

It handles array files (rows with an empty *index_cols* entry) and list files (rows with an *index_cols* entry), applies each row's operator, enforces the ultimate bounds, and makes pilot point multiplier arrays from text factor files (rows with a *pp_file* entry), as *pyemu.geostats.fac2real* does. Rows that write the same pilot point multiplier file must agree on its pilot point file, factor file, fill value and limits, or PESTPP-APPL stops with an error.

The command line arguments are:

- *--apply_order value*: process only the rows with this *apply_order* value.
- *--threads n*: the number of threads to use. The default is 1. Because PESTPP-APPL runs inside each model run, often with many agents on one machine, raise this only where the machine has cores to spare.
- *--ignore_functions*: process the whole table even though it has entries in the *pre_apply_function* or *post_apply_function* columns. Those entries are Python code, which PESTPP-APPL cannot run.
- *--skip_pilot_points*: do not make the pilot point multiplier arrays; the forward run script has already written them.
- *-v* or *--version*: print the version number and stop.

PESTPP-APPL does not run the Python in the *pre_apply_function* and *post_apply_function* columns, and does not read the binary factor files written by pypestutils. Where a table has either, the forward run script does that part itself, runs PESTPP-APPL once for each *apply_order* value in turn (with *--apply_order*), and uses *--skip_pilot_points* if it made the pilot point arrays itself. PESTPP-APPL stops with an error message and a non-zero exit code if anything is wrong, so a failed application shows up as a failed model run.

# <a id='s10' />6. PESTPP-GLM

## <a id='s10-1' />6.1 Introduction

PESTPP-GLM was the original member of the PEST++ suite; its original name was “PESTPP”. The intention behind its creation was to reproduce much of the functionality of PEST in code that is modular, object oriented and supportive of collaborative programming. At the same time, it was hoped that certain aspects of PEST’s performance could be improved by taking advantage of the “new slate” that was offered by PESTPP-GLM.

Like all versions of the PEST++ suite, PESTPP-GLM is written in C++. PESTPP-GLM uses a built-in parallel run manager.

Like PEST, PESTPP-GLM undertakes highly parameterised inversion. It once also offered global optimisation through the differential evolution (DE) method; that implementation has been removed, and the *global_opt* and *de_\** control variables that selected it are now refused with a message pointing at PESTPP-MOU, which carries a maintained DE generator.

PESTPP-GLM once also formed super parameters internally (“SVD-assist”). That has been removed as well. Unlike the DE variables, the keywords that controlled it - *n_iter_base*, *n_iter_super*, *max_n_super*, *super_eigthresh*, *super_relparmax*, *max_super_frz_iter* and *glm_rebase_super* - are still accepted, because they appear in a great many existing PEST control files that have to remain readable. Each is reported as deprecated and then ignored. Users who want SVD-assist should use the PEST utilities; users who want dimension reduction within the PEST++ suite should look at PESTPP-IES.

## <a id='s10-1b' />6.2 Highly Parameterised Inversion

### <a id='s10-1-1' />6.2.1 Basic Equations

When used to undertake highly parameterised inversion, PESTPP-GLM implements theory and methodologies that are programmed into PEST. However, many implementation details have been improved. In order to explain these details, it is necessary to present some theory. This theory employs matrices and vectors. These are used to describe the linearised inverse problem on which so-called “gradient methods” are based. Through repeated linearisation of the inverse problem over successive iterations, these methods achieve their purpose of model calibration, notwithstanding the nonlinear relationship that exists between model outputs and model parameters. Full details of this theory are presented in Doherty (2015). A graphical and mathematical overview is also presented in Fienen et al (2025).

Let the matrix Z represent the (linearised) action of the model on its parameters; let these parameters be characterised by the vector k. The action of a model under calibration conditions can be described by the following equation:

h = Zk + ε (6.1)

In equation 6.1, the vector h represents observations comprising the calibration dataset, while ε represents measurement noise associated with these observations.

Tikhonov regularisation may be introduced to an inverse problem to promulgate parameter uniqueness and sensibility. This can be comprised of observations and/or prior information equations that pertain directly to parameters and/or to relationships between parameters. For PEST and PESTPP-GLM, an observation or prior information equation is classed as “regularisation” if the following conditions are met:

- The PESTMODE control variable is set to “regularisation”;

- The observation group to which the observation or prior information equation belongs has a name that begins with “regul”.

If regularisation constraints are referenced explicitly in equation 6.1, it becomes

[<u>h</u> ; <u>h</u><sub>r</sub>] = [Z ; Z<sub>r</sub>]<u>k</u> + [<u>ε</u> ; <u>ε</u><sub>r</sub>] (6.2)

where the square brackets denote column-wise concatenation: the regularisation observations <u>h</u><sub>r</sub> are appended below the measurements <u>h</u>, the regularisation sensitivities Z<sub>r</sub> below Z, and the regularisation noise <u>ε</u><sub>r</sub> below <u>ε</u>.

In equation 6.2, the elements of h<sub>r</sub> are “regularisation observations” (which can include the “observed” values of prior information equations). They normally penalise departure from a preferred parameter condition. This condition may be comprised of a set of values that parameters should adopt unless there is information to the contrary in the calibration dataset. ε<sub>r</sub> is the “noise” associated with this condition; it reflects the tolerance of a modeller for departures from this condition incurred by the necessity for model outputs to fit a calibration dataset. Generally this tolerance is not known ahead of the calibration process. Instead, the modeller knows the tolerance for model-to-measurement misfit, and is prepared to adjust the tolerance for parameter departures from preferred values (at least to some extent) on that basis.

The symbol <u>k</u> designates the parameter set (hopefully of minimum error variance) estimated through the inversion process. <u>k</u> is calculated using the following equation.

<u>k</u> = \[ZQZ<sup>t</sup> + *μ*<sup>2</sup>Z<sub>r</sub>Q<sub>r</sub>­Z<sup>t</sup><sub>r</sub>\]<sup>-1</sup>\[Z<sup>t</sup>Qh + *μ*<sup>2</sup>Z<sub>r</sub>Q<sub>r</sub>h<sub>r</sub>\] (6.3)

In equation 6.3 Q is a weight matrix ascribed to measurement noise while Q<sub>r</sub> is a weight matrix ascribed to “regularisation noise”. Ideally

Q ∝ C(ε)  (6.4a)  <br>
Q<sub>r</sub> ∝ C(ε<sub>r</sub>)  (6.4b)  <br>
where C() signifies a covariance matrix. The *μ*<sup>2</sup> term in equation 6.3 accommodates flexibility in the strength with which regularisation constraints are enforced. Like PEST, PESTPP-GLM calculates the value of *μ*<sup>2</sup> itself. It is referred to herein as the “regularisation weight factor”.

In practice, the Jacobian matrix J replaces the Z matrix of equation 6.3. This is the matrix of partial derivatives of model outputs with respect to parameter values. As such, it constitutes a local linearisation of the action of the model. As was discussed in previous chapters of this manual, the Jacobian matrix is filled through finite parameter differencing. Where parameters are large in number, this can be by far the most laborious component of the inversion process.

Because calculation of <u>k</u> using equation 6.3 relies on a linearity assumption that is invoked when J replaces Z, solution of the overall inverse problem of model calibration becomes an iterative procedure. Once <u>k</u> is calculated using equation 6.3, a new J is calculated using that <u>k</u>. An improved <u>k</u> is then calculated. When <u>k</u> stops changing, or when model-to-measurement misfit stops improving, the inversion process is terminated.

Nonlinear model behaviour is also accommodated by introducing a so-called Marquardt lambda to equation 6.3. The equation becomes

<u>k</u> = \[ZQZ<sup>t</sup> + *μ*<sup>2</sup>Z<sub>r</sub>Q<sub>r</sub>­Z<sup>t</sup><sub>r</sub> + *λ*I\]<sup>-1</sup>\[Z<sup>t</sup>Qh + *μ*<sup>2</sup>Z<sub>r</sub>Q<sub>r</sub>h<sub>r</sub>\] (6.5)

A nonzero lambda increases diagonal elements of the matrix \[ZQZ<sup>t</sup> + *μ*<sup>2</sup>Z<sub>r</sub>Q<sub>r</sub>­Z<sup>t</sup><sub>r</sub> + *λ*I\]. It is apparent from equation 6.5 that this matrix must be inverted. Increasing its diagonal elements has two effects. Firstly, it contributes to invertibility of the matrix. Secondly, it migrates the direction of parameter improvement so that it is more aligned with the gradient (with respect to parameters k) of the objective function which is used to characterise model-to-measurement and parameter-to-preferred-value misfit. This increases the efficiency of early iterations of the inversion process when implemented in conjunction with a nonlinear model.

The objective function that is employed by PEST and PESTPP-GLM (designated herein as Φ) represents model-to-measurement misfit as a sum of weighted squared discrepancies between model outputs and field observations h, and between model parameters and regularisation observations h<sub>r</sub>. It is calculated using the following equation:

Φ = (h – Zk)<sup>t</sup>Q(h – Zk) + *μ*<sup>2</sup>(h<sub>r</sub> – Z<sub>r</sub>k)<sup>t</sup>Q<sub>r</sub>(h<sub>r</sub> – Z<sub>r</sub>k) (6.6)

That is

Φ = Φ<sub>m</sub> + *μ*<sup>2</sup>Φ<sub>r</sub> (6.7)

where Φ<sub>m</sub> is referred to as the “measurement objective function” and Φ<sub>r</sub> is referred to as the “regularisation objective function”.

If PESTPP-GLM is not run in “regularisation” mode then, of course, regularisation terms in the above equations are omitted. This does not preclude the use of prior information in the inversion process; however, the ability of PESTPP-GLM to adjust the importance that it gives to prior information through the regularisation weight factor *μ*<sup>2</sup> is lost.

PESTPP-GLM also offers users the option of using “regularised Gauss-Levenberg-Marquardt” of Hanke (1996), where prior parameter covariance matrix based regularisation is “baked in” to the upgrade calculation process. This form of upgrade calculations is activated with the *glm_normal_form(prior)* option. Users can specify a prior parameter covariance matrix via the *parcov* option; if a covariance matrix is not supplied, then one is constructed on the fly using the parameter bounds and the optional *par_sigma_range* argument. In this case, MAXSING and EIGTHRESH become the “knobs” to control regularisation – “regularisation” mode and the associated variables in the “\* regularisation” section are not allowed in this mode of operation.

### <a id='s10-1-2' />6.2.2 Choosing the Regularisation Weight Factor

The value that is assigned to *μ*<sup>2</sup> strongly influences the inversion process. If it is too small, then overfitting may occur. If it is too large, then the fit that is attained with the calibration dataset may not be satisfactory.

When using PESTPP-GLM (and PEST), the user does not choose a value for *μ*<sup>2</sup>. Instead, the user chooses a value for the target measurement objective function. This is the PEST variable PHIMLIM that appears in the “regularisation” section of the PEST control file. PESTPP-GLM then calculates the regularisation weight factor itself. This is done through an iterative procedure that is controlled by the values supplied for the PHIMACCEPT, WFINIT, WFMIN, WFMAX, WFFAC and WFTOL regularisation control variables that are described in section 4.16 of this document. These play the same roles for PESTPP-GLM that they do for PEST.

As was discussed in section 4.16, the level of fit that can be achieved with a calibration dataset is often difficult to predict. To accommodate this, it may be useful to endow PHIMLIM with a very low value (for example 1.0E-10). This shows how good a fit can be obtained with the calibration dataset, possibly at the cost of over-fitting that dataset. At the same time, the value of the FRACPHIM control variable should be left at its default of 0.2, or set somewhere in the 0.1 to 0.3 range. If FRACPHIM is set to a value greater than zero, PESTPP-GLM adjusts the target measurement objective function internally to be FRACPHIM times the current value of the actual measurement objective function. Hence regularisation is operative, notwithstanding the pursuit of what may turn out to be too good a fit with the calibration dataset. Then, on a subsequent PESTPP-GLM run, PHIMLIM should be set about five percent greater than the best measurement objective function attained through the preceding “range finder” run.

FRACPHIM and PHIMLIM cooperate while the measurement objective function is descending: FRACPHIM governs while phi is far from the goal, and PHIMLIM takes over near it. Neither has any notion of phi having stopped improving. If phi plateaus above PHIMLIM, the target stays at FRACPHIM times the current phi and is therefore permanently out of reach; the only lever available to the weight-factor search is the weight itself, so it drives the weight to WFMIN every iteration and the regularisation objective function is annihilated.

The *reg_use_achievable_target* control variable, which is active by default, closes that gap. It asks PESTPP-GLM never to demand a larger reduction than the previous iteration actually delivered. It can only relax a target, never tighten one, so a run that is converging is unaffected. It applies only when phi has genuinely stalled (this iteration's phi is at least 99 percent of the previous one) and only where FRACPHIM is the binding term. When it fires, the run record file records the original target, the relaxed target and the ratio that triggered it. Set it to false to restore the previous behaviour.

### <a id='s10-1-3' />6.2.3 Inter-Regularisation Group Weighting

Experience gained in using PEST suggests that a Tikhonov-regularised inversion process can benefit from automatic balancing of weights between different regularisation groups (i.e., observation groups that contain regularisation observations). Ideally, a higher weight factor should be applied to regularisation groups that feature parameters that are mildly influenced by the calibration dataset than to groups which feature parameters whose values are heavily influenced by the calibration dataset. Not only can this ensure that the former set of parameters do not depart much from their preferred values (which should also be their initial values); it can contribute to numerical stability of the inversion process.

The IREGADJ variable supplied in the “regularisation” section of a PEST control file controls this aspect of the regularised inversion process implemented by PESTPP-GLM. If IREGADJ is set to zero, or omitted from the PEST control file, then no inter-regularisation group weight factor adjustment takes place. Alternatively, if it is set to 1, then weight factor adjustment is implemented. Unlike PEST, PESTPP-GLM does not modify its weights balancing behaviour if the value supplied for IREGADJ is greater than 1; it simply reduces it internally to 1.

For a particular observation or prior information equation (let us specify its index as *j*), the “composite observation sensitivity” is defined as

cso<sub>j</sub> = ((Q<sup>0.5</sup>JJ<sup>T</sup>Q<sup>0.5</sup>)<sup>0.5</sup>)<sub>j</sub>/m. (6.8)

where *m* is the number of adjustable parameters featured in the PEST control file. Equation 6.8 specifies that the composite sensitivity of observation *j* is the magnitude of the *j*<sup>th</sup> row of the Jacobian matrix multiplied by the weight associated with that observation; this magnitude is then divided by the number of adjustable parameters. It is thus a measure of the sensitivity of the model output corresponding to that observation to all parameters involved in the inversion process. The total composite observation sensitivity of a particular regularisation group can be calculated by summing the composite sensitivities of all observations or prior information equations that comprise the group.

If IREGADJ is set to 1, PESTPP-GLM multiplies the weights pertaining to all members of each regularisation group by a group-specific factor. This factor is chosen so that, after this operation has been performed, the total composite sensitivities of all regularisation groups are the same.

### <a id='s10-1-3-1' />6.2.3.1 L1 Regularisation by Iterative Reweighting (experimental)

*This section, and the functionality it describes, is a draft. The options have been tested on one small synthetic problem and may change.*

The Tikhonov regularisation described above penalises the squared residual of each regularisation observation and prior information equation; the regularisation objective function is Σ(w<sub>k</sub>r<sub>k</sub>)² where r<sub>k</sub> is the residual of equation k and w<sub>k</sub> its weight. A squared penalty accepts many small departures from the preferred condition over a few large ones, and so tends to produce smooth, muted parameter fields with some variability everywhere. An L1 penalty, Σw<sub>k</sub>²|r<sub>k</sub>|, does the opposite: it is cheap for a few large departures and expensive for many small ones. With zeroth-order (preferred value) equations this yields sparse changes, where most parameters stay exactly at their preferred values and a few move a lot. With first-order (preferred difference) equations it yields total variation regularisation, where the field is piecewise constant with a small number of sharp jumps, which is often a better description of geological zonation than a smooth field.

PESTPP-GLM implements the L1 penalty by the iteratively reweighted least squares (IRLS) approach. The Gauss Levenberg Marquardt equations are unchanged; instead, after every iteration, once the upgraded parameters have been accepted, the weight of each regularisation prior information equation is recomputed internally from its own residual at those parameters:

w<sub>k</sub> = w<sub>k</sub><sup>0</sup> / sqrt(max(|r<sub>k</sub>|, ε))

where w<sub>k</sub><sup>0</sup> is the weight the equation was given in the control file. Substituting this into the squared penalty gives (w<sub>k</sub>r<sub>k</sub>)² = (w<sub>k</sub><sup>0</sup>)²|r<sub>k</sub>|, that is, the L1 penalty, once the iteration has converged. ε is a floor on the residual: without it an equation whose residual reaches zero would be given near-infinite weight and could never move again, a problem in nonlinear settings. It is expressed in the units of the residuals, which for log-transformed parameters are log<sub>10</sub> units. A value of about one thousandth of the range of the parameters concerned has worked; larger values make the penalty behave more like the standard squared one, smaller values make it sharper but make the weight factor search (see below) less stable.

IRLS is activated by supplying a positive value for *glm_irls_eps*. It requires PESTMODE to be "regularisation" and at least one prior information equation with a nonzero weight in a regularisation group; PESTPP-GLM will stop with an error otherwise. Only prior information equations in regularisation groups are reweighted; regularisation observations and equations with zero weight are left alone. *glm_irls_start_iter* (default 1) delays the first reweighting until after that iteration, so that the residuals it is computed from come from a partly calibrated parameter set rather than from the initial values (where every zeroth-order residual is zero and every equation would start at the floor).

The floor can also be solved for rather than chosen. If *glm_irls_max_dev* is given a value of zero or more, then at each reweighting PESTPP-GLM ranks the reweighted equations by the absolute value of their residuals and raises the floor to the (*glm_irls_max_dev*+1)-th largest, so that at most *glm_irls_max_dev* equations sit above it and receive the L1 treatment while the rest share one quadratic weight. The value of *glm_irls_eps* is then the minimum the floor may take; it still needs to be positive, since it is what activates IRLS and it stops the floor from following shrinking residuals all the way to zero. This turns the choice of ε into a choice of how many departures from the preferred condition are to be allowed: with zeroth-order equations, how many parameters may leave their preferred values, and with first-order equations, how many jumps the field may have. A value of zero puts every equation at the floor and recovers the standard squared penalty; a value at or above the number of reweighted equations never raises the floor and behaves as if it were not set. Equations whose residuals tie at the cut all land at the floor, so the number active can be less than the cap but never more. The measurement objective function target (PHIMLIM) is still met by the weight factor search, which runs after the reweighting as before; the cap and the target are two separate controls, one on the shape of the regularisation and one on its strength. The run record file reports the floor that was solved for and the number of equations above and below it after each reweighting.

Some things to be aware of:

- The regularisation weight factor search still operates. IRLS sets the *relative* weights of the equations; the PHIMLIM-driven search described in section 6.2.2 still finds a single factor that scales all of them so that the measurement objective function meets PHIMLIM. The two coexist, but each reweighting changes the regularisation objective function (it typically jumps up, because equations with small residuals gain weight), and the search then has to pull the factor back at the start of the next iteration. This shows in the run record file as a larger regularisation objective function immediately after the reweighting than at the end of the next iteration. If the weight factor reaches WFMIN or WFMAX the reweighting has outrun the search range; widen it or increase ε.
- IREGADJ should be 0. Inter-regularisation group weight adjustment (section 6.2.3) equalises the contribution of each regularisation group, which works against the IRLS scheme whose purpose is to make contributions unequal. At the time of writing the combination is not refused.
- More iterations (and therefore model runs) may be needed. The weights only stop changing once the residuals stop changing, so IRLS converges more slowly than the standard penalty, and the regularisation objective function can keep moving, or oscillate, after the measurement objective function has flattened. Each extra iteration is a full Jacobian, so on large problems the cost is real. Set NOPTMAX with this in mind. The termination criteria (PHIREDSTP, NPHISTP, NPHINORED) are evaluated on an objective function whose weights are changing, so they may trip earlier or later than they would otherwise.
- The reported regularisation objective function changes meaning. It is computed with the current weights, so once IRLS is active it is (approximately) the L1 penalty, not the squared one, and is not comparable with a run that does not use IRLS. The measurement objective function is unaffected and is comparable.
- Choose the equations to match the expected field. On a synthetic problem with a smoothly varying hydraulic conductivity field, L1 with zeroth-order equations gave the worst result of the four combinations tried (it left a third of the pilot points untouched and over-fitted the rest), while L1 with first-order equations gave the best. The L1 penalty is a strong prior; it helps when that prior is not obviously wrong and hurts when it is.

After each reweighting PESTPP-GLM writes a short block to the run record file giving ε, the number of equations reweighted, how many are at the floor, the minimum, median and maximum reweighting factor, and the regularisation objective function before and after the reweighting.

### <a id='s10-1-4' />6.2.4 Choosing Values for the Marquardt Lambda

In contrast to PEST, PESTPP-GLM does not use the control variables specified on the fifth line of the “control data” section of the PEST control file to govern how it chooses Marquardt lambdas. Instead, it receives Marquardt lambda control information from PEST++ control variables. Two of these are *lambdas* and *lambda_scale_fac*. Default settings for these variables are as follows:

*lambdas(0.1,1,10,100,1000)*

*lambda_scale_fac(0.75,1.0,1.1)*

More than one value can be associated with each of these control variables. Values supplied for *lambdas* specify the Marquardt lambdas that PESTPP-GLM uses during each iteration of the inversion process. For each Marquardt lambda, PESTPP-GLM calculates one upgraded parameter set for each value of *lambda_scale_fac*. These sets correspond to fractional lengths along the upgrade vector calculated on the basis of the Marquardt lambda alone, the latter corresponding to a *lambda_scale_fac* value of 1.0.

If *lambdas* is supplied in the control file, the values are used as given in all iterations of the inversion process. If it is not supplied, PESTPP-GLM adjusts the default lambda list over the course of the inversion process. A lambda one power of ten above (or below) the list is added if the best parameters obtained during an iteration were calculated using the highest (or lowest) lambda of the current list, so that the previous best lambda is bracketed by members of the adjusted list. The opposite end member is removed so that the number of upgrade runs stays the same among iterations.

If *++glm_hp_lambdas(true)* is added to the control file, the lambda calculation process changes completely to mimic how PEST_HP handles lambda calculations. A midpoint lambda is determined by *phi/n_obs*, then lambdas above and below that value are added depending on the number of available panther agents. *lambda_scale_fac* is likewise altered to mimic how PEST_HP handles lambda scaling. If the run manager is not PANTHER, 3 lambdas and a scale factor of 1 are used. To mimic PEST_HP performance, also set *++glm_normal_form(HP)* so that normal matrix scaling more closely matches PEST_HP. Otherwise the same lambda values can produce notably different phi reductions in the two programs. (PESTPP-GLM and PEST_HP are written in different languages and have different SVD solvers, so an exact match is unlikely. PEST_HP’s lambda selection and normal matrix scaling are not always the best option for every model calibration.)

If *++glm_panther_lambdas(true)* is added to the control file, then "PESTPP-GLM"-style lambda vectors and lambda scale vectors are used during the lambda search. However, PESTPP-GLM will automatically increase or decrease the number of upgrade tests depending on the number of panther agents currently connected. When combined with the default values of *lambdas* and *lambda_scale_fac*, this is an easy way to use the appropriate number of agents during the upgrade step.

*++glm_hp_lambdas(true)* overrides *++glm_panther_lambdas(true)*.

### <a id='s10-1-5' />6.2.5 Singular Value Decomposition

In order to simplify the following equations, it is assumed that regularisation observations and/or prior information equations are assimilated into the rows of Z using a weight factor that has already been evaluated.

If the Marquardt lambda is ignored, equation 6.5 becomes

<u>k</u> = (Z<sup>t</sup>QZ)<sup>-1</sup>Z<sup>t</sup>Qh (6.9)

This equation cannot be employed if an inverse problem is nonunique, or borders on nonuniqueness despite inclusion of Tikhonov regularisation. Under these circumstances Z<sup>t</sup>QZ is a singular or near-singular matrix. As such, it cannot be inverted, or can be inverted only with a high potential for numerical error. Attempts to solve an inverse problem through direct use of equation 6.9 under these circumstances can lead to numerical instability at best, and cessation of progress of the inversion process at worst. However, while these problems may afflict PEST if using its default solver (that has been in place since its inception), they will never afflict programs of the PEST++ suite. This is because they employ singular value decomposition (or methods closely related to it) for solution of the inverse problem.

A matrix has a null space if there exists at least one non-zero vector δk for which

0 = Zδk (6.10)

By combining equations 6.9 to 6.10, it is readily apparent that the existence of a null space promulgates nonuniqueness of solution of an inverse problem; if <u>k</u> is a solution to that problem, then so is <u>k</u>+δk.

Like any matrix, the matrix Q<sup>½</sup>Z can, through singular value decomposition, be expressed as

Q<sup>½</sup>Z = USV<sup>t</sup> (6.11)

For convenience of the following discussion, let us suppose that Q<sup>½</sup>Z has more columns than rows. It will definitely have a null space under these circumstances. Equation 6.11 can then be expanded as

Q<sup>½</sup>Z = US<sub>1</sub>V<sup>t</sup><sub>1</sub> + US<sub>2</sub>V<sup>t</sup><sub>2</sub> (6.12)

where S<sub>1</sub> contains only positive singular values and S<sub>2</sub> contains singular values which are zero or near-zero. The columns of V<sub>2</sub> then span the (effective) null space of Q<sup>½</sup>Z while the columns of V<sub>1</sub> span its orthogonal complement which we describe herein as “the solution space”.

A unique solution of minimum error variance to the inverse problem posed by equation 6.1 can then be calculated as

<u>k</u> = V<sub>1</sub>S<sup>-1</sup><sub>1</sub>U<sup>t</sup> Q<sup>½</sup>h (6.13)

Numerical stability of the solution process implemented through equation 6.13 is guaranteed because the only matrix that needs to be inverted is S<sub>1</sub>; this has positive-valued diagonal entries and zero-valued off-diagonal entries.

It is easy to show that singular value decomposition of Z<sup>t</sup>QZ of equation 6.9 leads to

Z<sup>t</sup>QZ = VS<sup>2</sup>V<sup>t</sup> (6.14)

where V and S in equation 6.14 are the same as those of equation 6.11. The same solution <u>k</u> to the inverse problem as that obtained through equation 6.13 can then be calculated as

<u>k</u> = (V<sub>1</sub>S<sup>-2</sup><sub>1</sub>V<sup>t</sup><sub>1</sub>)Z<sup>t</sup>Qh (6.15)

Like the solution calculated using equation 6.13, the solution to the inverse problem calculated using 6.15 is numerically stable regardless of the ill-posedness of the inverse problem. This is because the solution is restricted to the orthogonal complement of the null space of Q<sup>½</sup>Z, and because no singular or near-singular matrices need to be inverted in obtaining this solution. While the solution is not unique, it is of minimised error variance. See Doherty (2015) for details.

As stated above, PESTPP-GLM uses singular value decomposition, or variants thereof, to solve the inverse problem that is defined through the PEST control file with which it is provided. However, only one of the above options is available: singular value decomposition is undertaken only on Z<sup>t</sup>QZ. (Actually, although not discussed in the present sub-section, the Marquardt lambda is included in these matrices before they are decomposed in order to enhance inversion performance in nonlinear contexts.)

The PEST++ control variable *svd_pack* governs the way in which singular value decomposition is undertaken by PESTPP-GLM. The same variable selects the decomposition used in the ensemble solve of PESTPP-IES and PESTPP-DA, and in the decision-variable covariance of PESTPP-SQP. Three choices select the numerical library that is employed for singular value decomposition:

- “eigen”. This uses a Jacobi method supplied with the Eigen library. Eigen is a C++ template library for linear algebra; see <http://eigen.tuxfamily.org>

- “bdcsvd”. This uses the bidiagonal divide-and-conquer SVD supplied with the Eigen library. It computes the same exact decomposition as “eigen” to round-off, but is much faster for large matrices; for matrices with fewer than 16 columns Eigen uses the Jacobi method internally, so small problems see no difference.

- “redsvd”. This uses the redsvd library available from <https://github.com/cequencer/redsvd>. Randomised methods are employed to undertake singular value decomposition. These are very fast; where matrices are large and sparse, their performance is outstanding. Furthermore, randomised methods only solve the factorisation problem to the number of singular components needed. This means the variable MAXSING can be used to increase the efficiency of large SVD factorisations.

The default value for *svd_pack* is “bdcsvd”, which all PEST++ tools use if *svd_pack* is not supplied.

Two variables that are recorded in the PEST control file can also affect PESTPP’s deployment of singular value decomposition to solve an inverse problem. These are the MAXSING and EIGTHRESH variables featured in the “singular value decomposition” section of that file. If a “singular value decomposition” section is not provided in the PEST control file that is read by PESTPP-GLM, then PESTPP-GLM assigns MAXSING a value that is equal to the number of adjustable parameters that define the current inverse problem; at the same time, EIGTHRESH is assigned a value of 1.0E-7. (Recall from section 4.7 that MAXSING and EIGTHRESH are used to define the singular value truncation point.) However, if the PEST control file includes a “singular value decomposition” section, then PESTPP-GLM employs values for MAXSING and EIGTHRESH that it reads from this file. If *glm_normal_form(prior)* is specified, then MAXSING and EIGTHRESH also function as the consolidated regularisation controls.

### <a id='s10-1-7' />6.2.6 Expediting the First Iteration

In the normal course of events, PESTPP-GLM commences an inversion process by running the model in order to determine the value of the objective function based on initial parameter values. In doing this, it also determines the reference values of all model outputs for use in finite difference derivatives calculation. It then commences the long process of filling the Jacobian matrix. As has been explained, this requires at least as many model runs as there are adjustable parameters.

If model runs are parallelised (see section 5.3), then the first batch of parallelised model runs commissioned by PESTPP-GLM actually includes the initial model run, as well as those required for filling of the initial Jacobian matrix. However, if this initial model run has already been completed, then PESTPP-GLM can use the outcomes of this already-completed run rather than having to repeat it at the start of the inversion process. This action is instigated through use of the *hotstart_resfile* control variable. The argument for this variable is the name of the residuals file (see below) which PESTPP-GLM recorded when it completed the initial model run. As is explained elsewhere in this manual, PESTPP-GLM can be run with the NOPTMAX termination control variable set to 0 specifically to undertake a single model run for the purpose of writing this (and other) files. A residuals file is named *case.res* where *case* is the filename base of the PEST control file.

Significant savings can also be made by employing an already-calculated Jacobian matrix for the first iteration of an inversion process. The *base_jacobian* control variable instructs PESTPP-GLM to take this action. The value of this variable is the name of a Jacobian matrix (i.e., JCO) file. This file is named *case.jco* or *case.jcb* where *case* is the filename base of the PEST control file on which its calculation was based. This file can be produced by running PESTPP-GLM with the NOPTMAX control variable set to -1 or -2. (NOPTMAX is the first variable appearing on the eighth line of the “control data” section of a PEST control file.)

If both of the *hotstart_resfile* and *base_jacobian* options are selected at the same time, PESTPP-GLM does not need to run the model at all prior to calculating and testing parameter upgrades. This can sometimes be useful when fine-tuning PESTPP-GLM settings for optimal inversion performance.

### <a id='s10-1-8' />6.2.7 First Order, Second Moment Uncertainty Analysis and Monte Carlo

A Jacobian matrix calculated by PESTPP-GLM can be used as a basis for first-order, second-moment (FOSM) parameter and predictive uncertainty analysis as well as FOSM-based Monte Carlo. The equations used by PESTPP-GLM for implementation of FOSM analysis are derived from Bayes equation. They are outlined by Fienen et al (2010) and Doherty (2015). These same equations form the basis for analyses undertaken by the PEST PREDUNC suite of utility programs and by the PyEMU library.

The integrity of FOSM analysis is based on the following assumptions:

- The relationship between model outputs and parameters is linear;

- Prior parameter uncertainties (and hence posterior parameter uncertainties) are described by multi-Gaussian probability distributions;

- Measurement noise is also Gaussian.

When implemented by PESTPP-GLM, an additional assumption is made. It is that the standard deviation of measurement noise associated with each observation is proportional to the current observation residual. This attempts to account for how well (or otherwise) the model reproduces the observations. If the model is not fitting a given observation, then that implies a large uncertainty for that observation, which in turn prevents the observation from conditioning the parameter(s) it is sensitive to. The residual weight adjustment process will never increase weights (measurement noise standard deviations will never be decreased).

FOSM analysis is implemented by PESTPP-GLM if the *uncertainty* control variable is set to *true* (it is *true* by default). In implementing FOSM analysis, PESTPP-GLM ignores regularisation observations and prior information equations. However, this does not prevent a user from denoting prior correlation between parameters; this can be supplied through a covariance matrix prescribed through the *parcov* control variable. As presently coded, PESTPP-GLM will undertake FOSM-based uncertainty analyses during each iteration and also at the end of iterations.

If parameters are log-transformed in a PEST control file, then FOSM-based analyses pertains to the log (to base 10) of these parameters. Calculations that involve log-transformation are invisible to the user. However, if a user elects to provide prior parameter uncertainties (through a prior parameter covariance matrix or uncertainty file), these must pertain to the logs of log-transformed parameters. Similarly variances that appear in the parameter covariance matrix that is produced by PESTPP-GLM pertain to the logs of log-transformed parameters.

FOSM-based uncertainty analysis requires a Jacobian matrix. PESTPP-GLM uses the last base parameter Jacobian matrix that it has calculated (or read using the *base_jacobian* control variable) as a basis for this analysis. It also requires that prior parameter uncertainties be provided. PESTPP-GLM offers a number of options for this.

Unless a *parcov* control variable is provided in the PEST control file, PESTPP-GLM assumes that all adjustable parameters are statistically independent. In this case, by default, the prior standard deviation of each parameter is calculated as a quarter of the difference between its upper and lower bounds as provided in the PEST control file. However, the *par_sigma_range* control variable (the default value for which is 4.0) can be used to specify that the difference between parameter bounds is equivalent to a different number of standard deviations from this. If a parameter is log-transformed, the prior standard deviation of its log is calculated from the difference between the logs of its bounds.

Alternatively, the name of a file can be supplied as the value of the *parcov* control variable. If so, PESTPP-GLM reads prior parameter uncertainties from this file. Options for this file are as follows:

- A parameter uncertainty file; see appendix B of this manual for the format of this type of file. PESTPP-GLM recognises this file type through the fact that it possesses an extension of *.unc*.

- A file holding a single prior covariance matrix; see appendix B of this manual for the format of this type of file. PESTPP-GLM recognises this file type through an extension of *.cov*.

- A binary file in JCO or JCB format that stores a covariance matrix. PESTPP-GLM recognises this type of file by an extension of *.jco* or *.jcb*. (See Appendix B.)

When asked to undertake FOSM analysis, PESTPP-GLM calculates a current-iteration posterior parameter covariance matrix. This is stored in a file named *case.N.post.cov* where *case* is the filename base of the PEST control file and *N* is the current iteration. As already stated, posterior variances and covariances pertaining to parameters that are log-transformed in the PEST control file, pertain to the logs of these respective parameters. This is the same posterior covariance matrix as that calculated by the PEST PREDUNC7 utility, and by the PyEMU `Schur` object.

The PESTPP-GLM posterior parameter (and optional forecast) uncertainty analyses require an observation noise covariance matrix. As presently coded, this matrix is formed from the observation weights (e.g., it is diagonal). However, these weights assume that the final measurement objective function is equal to the number of non-zero weighted observations – this almost never happens, largely as a result of model error. This is a problem for posterior FOSM-based uncertainty analyses because the weights in the control imply a more complete transfer of information from observations to parameters than was actually achieved. To rectify this issue, PESTPP-GLM will scale the weights used for posterior FOSM analysis to account for the final residuals, adopting Morozov’s discrepancy principle. The scaled weights are written to separate residuals file for inspection named *case.fosm_reweight.rei.*

PESTPP-GLM-calculated prior and posterior parameter uncertainties are recorded in the run record file. They are also recorded in a comma delimited file named *case.par.usum.csv* (“usum” stands for “uncertainty summary”). Prior and posterior means, standard deviations and bounds in the latter file pertain to the logs (to base 10) of parameters which are log-transformed in the PEST control file. These upper and lower posterior parameter bounds are calculated as the parameter’s current estimated or initial value (depending on whether or not inversion has been carried out) plus and minus standard deviations calculated according to *par_sigma_range*.

If the *glm_num_reals(N)* argument is supplied, then PESTPP-GLM will also generate *N* stochastic realisations from the FOSM-approximated posterior parameter covariance matrix (these realisations comprising a posterior parameter ensemble). It will then calculate model outputs using these realisations by running the model once for each of them (in parallel if PESTPP-GLM is being run in parallel mode). The parameter ensemble is saved to a CSV file named *case.N.post.paren.csv*, while the resulting model output ensemble is saved to a CSV file named *case.N.post.obsen.csv*. Alternatively, if *save_binary* is set to *true*, the ensembles are saved in binary “enhanced Jacobian” (JCB) files named *case.N.post.paren.jcb* and *case.N.post.obsen.jcb*. This posterior Monte Carlo is undertaken at the completion of PESTPP-GLM iterations. If *glm_iter_mc* is set to *true*, it is also undertaken during each iteration, in which case the realisations are queued and run with the lambda upgrade vectors.

If *glm_accept_mc_phi* is *true*, PESTPP-GLM accepts the lowest-phi FOSM-based parameter realisation if it yields a lower phi than the lowest phi from lambda testing. In this way, PESTPP-GLM can be used as a hybrid global-local algorithm which combines efficient local search via subspace GLM solution process with the randomised search from the FOSM-based Monte Carlo realisations.

As well as calculating parameter uncertainties, PESTPP-GLM can also be asked to calculate the prior and posterior uncertainties of some predictions. This functionality is activated through use of the *forecasts* control variable. The values which must be supplied for this variable are the names of predictions whose uncertainties are sought, or, optionally, the name of a file that stores multiple entries. For example, *forecasts(ar10,ar11)* requests that prior and predictive uncertainties be evaluated for model outputs named “ar10” and “ar11” in the PEST control file on which PESTPP-GLM’s operations are based. Despite the fact that these model outputs are predictions, they must be listed in the “observation data” section of the PEST control file; hence sensitivities of these model outputs to parameters are available as rows of the Jacobian matrix which is calculated by PESTPP-GLM. Model predictions should be endowed with weights of zero in a PEST control file; this is because predictions are not used to constrain parameters, and hence do not form part of a calibration dataset. (PESTPP-GLM issues a warning message if this is not the case.). If the *forecasts* argument is not supplied and the *uncertainty* flag is true, then PESTPP-GLM will treat all zero-weighted observations as forecasts. The uncertainties and lower/upper bounds of forecasts that are specified in this way are listed in the PESTPP-GLM run record file, and in a comma-delimited file named *case.N.pred.usum.csv*. Posterior predictive lower and upper bounds are calculated by subtracting and adding two standard deviations from/to the value of the prediction as calculated by the model using initial or estimated parameter values.

### <a id='s10-1-9' />6.2.8 Model Run Failure

The inversion process implemented by PESTPP-GLM is an iterative procedure. Each iteration is subdivided into two parts. Finite-difference derivatives are calculated in the first part of each iteration; parameter upgrades are calculated and tested in the second part. Model run failure is much more likely to occur during the second of these parts than in the first of these parts as parameter values may vary significantly from model run to model run in the latter case. Where an updated parameter set precipitates model run failure, PESTPP-GLM deems the objective function to be very high; the offending parameter set is therefore judged to be far from optimal.

Model run failure during finite difference derivatives calculation is more worrisome, for a single parameter undergoes only an incremental change from its current value for each model run. A strategy for handling failed model runs under these circumstances is to prevent adjustment of that parameter for the remainder of the current iteration, effectively freezing it at its current value. On some occasions, this may be a shortsighted strategy, for if incremental variation of one parameter instigates model run failure, incremental variation of another parameter may do the same. An alternative strategy is to abandon the inversion process as the likelihood of further parameter improvement has been cast into doubt.

The *der_forgive* control variable can be used to govern PESTPP’s behaviour under these circumstances. It must be supplied as either *true* or *false*. If it is supplied as *true* (its default value) then model run failure when finite difference derivatives are being calculated is accommodated using the first of the above alternatives, that is through temporary freezing of the parameter at its current value. However, if it supplied as *false*, then model run failure during calculation of finite-difference derivatives precipitates cessation of PESTPP-GLM execution.

### <a id='s10-1-10' />6.2.9 Composite Parameter Sensitivities

PESTPP-GLM records composite parameter sensitivities in a file named *case.sen* where *case* is the filename base of the PEST control file. These are recorded during each iteration of the inversion process. Two composite parameter sensitivities are recorded. The first is the *csp* statistic of Doherty (2015), calculated using the equation

csp<sub>j</sub>= ((J<sup>T</sup>QJ)<sup>0.5</sup>)<sub>j</sub>/n (6.16)

where J is the Jacobian matrix, Q is the weight matrix and *n* is the number of non-zero-weighted observations. PESTPP-GLM also records the composite scaled sensitivity of Hill and Tiedeman (2007) in this same file; see that text for details of its computation. Where regularisation is employed in the inversion process, two sets of these two composite sensitivities are calculated. Regularisation observations and prior information equations are included in one of them, while these are excluded from the other. Where they are included, the weights applied to regularisation are multiplied by the current regularisation weight factor.

### <a id='s10-1-11' />6.2.10 Other Controls

PESTPP-GLM records (and continually updates) a comma-delimited file named *case.upg.csv* (where “upg” stands for “upgrade”). This file lists the values of parameters used for every model run in which parameter upgrades are tested. Iteration numbers, lambda values and fractional lengths along parameter upgrade vectors are also recorded in this file. Unless *iteration_summary* is set to *false*, PESTPP-GLM also records files named *case.ipar*, *case.iobj*, *case.isen* and *case.rid*. The first three of these are comma-delimited files; they list iteration-specific values of parameters, objective function components and composite parameter sensitivities respectively. *case.rid* links model runs undertaken for derivatives calculation to run identifiers in the parallel run management file; a user can thus be informed of the agent that undertook a particular finite-difference model run.

If the *jac_scale* control variable is set to *true*, the equations that are used for calculating parameter upgrades are slightly modified from those presented in section 6.2.1. Prior to estimation, parameters are scaled by their sensitivities. Estimated scaled parameters then undergo post-estimation back-transformation; see equation 5.4.6 of Doherty (2015). This strategy can reduce numerical errors in some instances; however, it can also increase computation times. The default value for *jac_scale* is *true*.

### <a id='s10-1-12' />6.2.11 Running PESTPP-GLM

See chapter 5 for how to run PESTPP-GLM. As described there, model runs can be undertaken in series or in parallel. In either case, a prematurely terminated PESTPP-GLM run can be restarted by commencing PESTPP-GLM execution using the “/r” command line switch.

### <a id='s10-1-13' />6.2.12 PESTPP-GLM Output Files

The following table summarises the contents of files that are recorded by PESTPP-GLM when it is asked to undertake highly-parameterised inversion. Most of these have been discussed above. It is assumed that the PEST control file on which the inversion process is based is named *case.pst*.

| File                       | Contents                                                                                                                                                                                                                                                                                                            |
|--------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *case.rec*                     | Run record file. This file records a complete history of the inversion process. It is available for user-inspection at any time during that process.                                                                                                                                                                    |
| *case.rmr*                     | Parallel run management record file.                                                                                                                                                                                                                                                                                    |
| *case.par*                     | Parameter value file. This is compatible with a file of the same name written by PEST. It records the best parameter values obtained up until any point of the inversion process, and at its end.                                                                                                                       |
| *case.parN*                    | Parameter value file for iteration *N*. This file contains best parameters calculated during iteration *N* of the inversion process.                                                                                                                                                                                    |
| *case.parb*                    | Same as *case.bpa*.                                                                                                                                                                                                                                                                                                     |
| *case.res*                     | Residuals file. This file lists model outputs, observations, residuals and related data calculated using best parameters achieved through the inversion process. The latter are listed in file *case.par*.                                                                                                              |
| *case.reiN*                    | An intermediate residuals file. This file lists model outputs, observations, residuals and related data calculated using best parameters achieved during iteration *N* of the inversion process. The latter are listed in file *case.parN*.                                                                             |
| *case.rei*                     | The latest incidence of *case.reiN*.                                                                                                                                                                                                                                                                                    |
| *case.sen*                     | Parameter sensitivity file. This file contains composite parameter sensitivities; it is updated during every iteration of the inversion process.                                                                                                                                                                        |
| *case.ipar*                    | This file is recorded unless the *iteration_summary* control variable is set to *false*. It is a CSV file listing best parameters attained at all iterations of the inversion process.                                                                                                                                |
| *case.iobj*                    | This file is recorded unless the *iteration_summary* control variable is set to *false*. It is a CSV file listing objective function components attained at the end of all iterations of the inversion process.                                                                                                       |
| *case.isen*                    | This file is recorded unless the *iteration_summary* control variable is set to *false*. It is a CSV file containing composite parameter sensitivities calculated during all iterations of the inversion process.                                                                                                     |
| *case.upg.csv*                 | A CSV file containing upgraded parameter values calculated for each Marquardt lambda and each scale factor employed for all iterations of the inversion process.                                                       |
| *case.rid*                     | Links model runs undertaken for calculating finite-difference derivatives with respect to each parameter to model run indices recorded in file *case.rmr*.                                                                                                                                                              |
| *case.svd*                     | Information is appended to this file every time a parameter upgrade direction is calculated using a new Marquardt lambda. It lists the singular values of the (J<sup>t</sup>QJ + λI) matrix.                                                                                                                |
| *case.log*                     | PESTPP-GLM performance record. This file records the times at which PESTPP-GLM commenced and completed various processing tasks.                                                                                                                                                                                        |
| *case.fpr*                     | Records a history of when parameters were frozen at their bounds, and when they were subsequently released.                                                                                                                                                                                                             |
| *case.jco*                     | A PEST-compatible Jacobian matrix file that is refreshed during every iteration of the inversion process|
| *case.jcb*                     | A PEST-compatible Jacobian matrix file that contains base parameter sensitivities. It is refreshed on every occasion that base parameter sensitivities are re-calculated.                                                                                                                                               |
| *case.N.post.cov*              | Contains the posterior parameter covariance matrix if linear uncertainty (i.e., FOSM) analysis is requested.                                                                                                                                                                                                            |
| *case.N.par.usum.csv*          | Summarises linear uncertainty analysis as it pertains to parameters.                                                                                                                                                                                                                                                    |
| *case.N.pred.usum.csv*         | Summarises linear uncertainty analysis as it pertains to user-specified predictions.                                                                                                                                                                                                                                    |
| *case.N.post.paren.csv*        | (Optional) posterior parameter ensemble CSV file.                                                                                                                                                                                                                                                                       |
| *case.N.post.obsen.csv*        | (Optional) posterior model output ensemble CSV file.                                                                                                                                                                                                                                                                    |
| *case.N.post.paren.jcb*        | (Optional) posterior parameter ensemble binary file.                                                                                                                                                                                                                                                                       |
| *case.N.post.obsen.jcb*        | (Optional) posterior model output ensemble binary file.                                                                                                                                                                                                                                                                    |
| *case.N.fosm_reweight.rei*     | Scaled final weights used in FOSM calculations.                                                                                                                                                                                                                                                                         |
| *case.rst*                     | A binary file containing restart information.                                                                                                                                                                                                                                                                           |
| *case.rns, case.rnj, case.rnu* | Binary files used by the run manager.                                                                                                                                                                                                                                                                                   |
| *case.rnf*                     | Binary file containing parameter values of permanently failed model runs. See section 5.4.1.                                                                                                                                                                                                                           |

Table 6.1. Files recorded by PESTPP-GLM.

## <a id='s10-2' />6.3 Summary of PESTPP-GLM Control Variables

### <a id='s10-2-1' />6.3.1 General

This section summarises variables that control the operation of PESTPP-GLM. First those that feature in the PEST control file are discussed; see chapter 4 of this manual for a full description of the functions that they perform. The roles of PEST++ variables which control the operation of PESTPP-GLM are listed in Table 6.2.

### <a id='s10-2-2' />6.3.2 Control Variables in the PEST Control File 

The PESTMODE variable determines whether PESTPP-GLM runs in “regularisation” or “estimation” modes.

When PESTPP-GLM undertakes gradient based inversion, the NOPTMAX, PHIREDSTP, NPHISTP, NPHINORED, RELPARSTP and NRELPAR variables read from the eighth line of the “control data” section of the PEST control file are used as termination criteria. Calculation of finite difference derivatives is governed by the INCTYP, DERINC, DERINCLB, FORCEN, DERINCMUL and DERMTHD variables recorded in the “parameter groups” section of the PEST control file. The PHIREDSWH control variable controls the switch from two to three point derivatives calculation; RELPARMAX, FACPARMAX and FACORIG impose limits on the change that any parameter can undergo during any iteration of the inversion process.

If the PEST control file on which the inversion process is based contains a “singular value decomposition” section, then the variables MAXSING and EIGTHRESH that appear in this section determine the singular value truncation point. If no “singular value decomposition” section is present in the PEST control file, then the default value for MAXSING is the number of adjustable parameters featured in the PEST control file; the default value for EIGTHRESH is 1.0E-7.

### <a id='s10-2-3' />6.3.3 PESTPP-GLM Control Variables

Table 6.2 lists PEST++ control variables. All of these are optional. If a variable is not supplied, a default value is used. The default is shown in parentheses after the name of each variable. Variables are grouped in approximate accordance with their roles. Variables discussed in section 5.3.5 that control parallel run management are not listed in Table 6.2.

| Variable                    | Type               | Role                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 |
|---------------------------------|------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *jac_scale(true)*               | Boolean                | Scale parameters by their sensitivities when calculating parameter upgrades. This can increase numerical precision; however, it may incur a numerical cost.                                                                                                                                                                                                                                                                                                                                                                                                              |
| *svd_pack(bdcsvd)*              | text                   | This informs PESTPP-GLM of the package that it must employ to undertake singular value decomposition of the J<sup>t</sup>QJ matrix (appropriately modified to include the Marquardt lambda and regularization). Options are “eigen”, “bdcsvd” and “redsvd”.                                                                                                                                                                                                                                                                                                                |
| *lambdas(0.1,1,10,100,1000)*    | set of real numbers    | Values for the Marquardt lambda used in calculation of parameter upgrades. Note that this base list is augmented with values bracketing the previous iteration’s best lambda. However, if a single value is specified, only that lambda (and no other lambda) is used in all iterations.                                                                                                                                                                                                                                                                                 |
| *lambda_scale_fac(.75,1.0,1.1)* | set of real numbers    | These values are used to scale each parameter upgrade vector calculated using different values of lambda. This results in a line search along each upgrade vector direction. The number of tested parameter upgrades (and hence model runs) is equal to the number of lambdas times the number of scaling factors. Set *lambda_scale_fac()* to 1.0 to disable an upgrade direction line search.                                                                                                                                                                          |
| *base_jacobian()*               | text                   | Provide the name of a JCO file. The Jacobian matrix contained in this file will be used for the first iteration of the inversion process.                                                                                                                                                                                                                                                                                                                                                                                                                                |
| *hotstart_resfile()*            | text                   | Specify the name of a residuals file from a previous PESTPP-GLM run. PESTPP-GLM will assume that these are model outputs corresponding to initial parameter values. It will use these instead of undertaking the initial model run.                                                                                                                                                                                                                                                                                                                                      |
| *uncertainty(true)*             | Boolean                | Flag to active or deactivate FOSM-based parameter and (optionally) forecast uncertainty estimation.                                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
| *parcov()*                      | text                   | Provide the name of a JCO, JCB, UNC or COV file from which the prior parameter covariance matrix used in FOSM analysis is read.                                                                                                                                                                                                                                                                                                                                                                                                                                          |
| *par_sigma_range(4.0)*          | real                   | The difference between a parameter’s upper and lower bounds expressed as standard deviations.                                                                                                                                                                                                                                                                                                                                                                                                                                                                            |
| *forecasts()*                   | series of text strings | Provide the names of one or more observations featured in the “observation data” section of the PEST control file; these are treated as predictions in FOSM predictive uncertainty analysis.                                                                                                                                                                                                                                                                                                                                                                             |
| *glm_num_reals(0)*              | integer                | Number of parameter realizations to draw from the posterior parameter distribution (using final, estimated parameter values as the parameter mean vector, and the FOSM-based posterior covariance matrix). Following generation of the realizations, the model is run once for each realization. The resulting observation ensemble is saved in a CSV file named *case.obs.csv*; the parameter ensemble is saved in a CSV file named *case.par.csv.*                                                                                                                     |
| *save_binary(false)*            | Boolean                | A flag to save parameter and observation ensembles in binary format. If this is set to *true*, parameter and observation ensembles are saved in files named *case.par.jcb* and *case.obs.jcb*.                                                                                                                                                                                                                                                                                                                                                                           |
| *tie_by_group(false)*           | Boolean                | Flag to tie all adjustable parameters by group designation; however, all user-supplied parameter tied-parent relationships are preserved. The effective number of adjustable parameters thus becomes the number of parameter groups (which contain at least one adjustable parameter) plus the number of parameters that are listed as having others tied to it.                                                                                                                                                                                                         |
| *iteration_summary(true)*       | Boolean                | This flag activates or deactivates the writing of CSV files summarizing parameters (*case.ipar*), objective functions (*case.iobj*), sensitivities (*case.isen*), trial parameter upgrades (*case.upg.csv*) and parameter-to-run-id mapping (*case.rid*).                                                                                                                                                                                                                                                                                                                |
| *der_forgive(true)*             | Boolean                | If set to *true*, then if model run failure occurs when calculating finite-difference derivatives with respect to a certain parameter, that parameter is frozen at its current value for the remainder of the iteration. If set to *false*, PESTPP-GLM terminates execution with an appropriate message if this occurs.                                                                                                                                                                                                                                                  |
| *Enforce_tied_bounds(false)*    | Boolean                | Flag to enforce parameter bounds on any tied parameters                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                  |
| *glm_accept_mc_phi(false)*      | Boolean                | Flag to accept FOSM-based realization phi each base iteration if the phi is lower than the lambda-testing phi. Default is false.                                                                                                                                                                                                                                                                                                                                                                                                                                         |
| *random_seed(358183147)*          | unsigned integer       | Seed for the random number generator. Used for FOSM-based Monte Carlo. Also accepted as *rand_seed*. |
| *glm_iter_mc(false)*            | Boolean                | Flag to undertake FOSM-based posterior Monte Carlo during each iteration of PESTPP-GLM. Default is False, which will result in Monte Carlo only after iterations are done (depending on the *glm_num_reals* and *uncertainty* flags)                                                                                                                                                                                                                                                                                                                                     |
| *ensemble_output_precision(20)* | int                    | Number of significant digits to use in ASCII format ensemble files. Default is 20                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         |
| *glm_normal_form(diag)*           | string                 | The form of the normal matrix to use. Can be “ident” (identity matrix lambda scaling), “diag” (use the diagonal of X<sup>t</sup>QX for lambda scaling), “prior” (scale with the inverse of the prior parameter covariance matrix), or "HP" (similar to diag but attempts to more closely resemble the exact normal matrix scaling formula from PEST_HP), or "jacobi" (Marquardt's scaling: the damping term is λ·diag(X<sup>t</sup>QX), so each parameter is damped in proportion to its own sensitivity, whereas "diag" applies the same λ to every parameter in parameter units. The scaling 1/sqrt(diag(X<sup>t</sup>QX)) is computed directly, without an additional singular value decomposition, so it is not affected by ill-conditioning of X<sup>t</sup>QX, and the result does not depend on parameter units. Parameters with zero or negligible relative sensitivity are held fixed for the upgrade, and an upgrade that would move any log-transformed parameter more than ten decades is scaled down before the usual change limits apply. Because the least sensitive parameters receive the least damping, this form relies on RELPARMAX and FACPARMAX more than "diag" does and can spend the allowed step on poorly informed parameters. Results are problem dependent: it is most useful where parameter units or sensitivities span many orders of magnitude, and on well-scaled problems it is often no better than "diag"). Default is diag.                                                                                                                                |
| *glm_hp_lambdas(false)*           | string                 | Flag that controls whether to override normal GLM lambda determination with PEST_HP-style lambdas and lambda scale vectors. Default is false.                 
| *glm_panther_lambdas(false)*           | string                 | Flag that controls whether to add or remove from lambdas and lambda_scale_fac as needed depending on the number of agents currently connected to panther. Mutually exclusive with *glm_hp_lambdas*. *glm_hp_lambdas* will override *glm_panther_lambdas* if both are set to true. Does nothing if running in serial. Default is false.                                                                                                                                                                                            |
| *glm_irls_eps(-1.0)*                | double                 | If greater than zero, activates L1 (iteratively reweighted least squares) regularization: after every iteration each regularization prior information equation is reweighted as w = w<sup>0</sup>/sqrt(max(\|r\|, glm_irls_eps)), where r is its residual. The value is the floor on the residual, in residual units. Requires PESTMODE regularization and weighted prior information in a regularization group. Experimental; see section 6.2.3.1. |
| *glm_irls_start_iter(1)*            | integer                | The first iteration after which IRLS reweighting is applied; earlier iterations use the control file weights unchanged. Only used if *glm_irls_eps* is greater than zero. |
| *glm_irls_max_dev(-1)*            | integer                | If zero or greater, the IRLS residual floor is solved for at each reweighting so that at most this many prior information equations sit above it (the deviations that get the L1 treatment); *glm_irls_eps* then acts as the minimum floor. Negative (the default) leaves the floor at *glm_irls_eps*. Only used if *glm_irls_eps* is greater than zero. Experimental; see section 6.2.3.1. |
| *glm_irls_start_iter(1)*            | integer                | The first iteration after which IRLS reweighting is applied; earlier iterations use the control file weights unchanged. Only used if *glm_irls_eps* is greater than zero. |
| *glm_iter_mc(false)* | Boolean | Undertake FOSM-based posterior Monte Carlo during each iteration. If *false*, Monte Carlo is undertaken only after the iterations are complete (depending on the *glm_num_reals* and *uncertainty* flags). |
| *glm_normal_form(diag)*           | text | The form of the normal matrix to use. Can be “ident” (identity matrix lambda scaling), “diag” (use the diagonal of X<sup>t</sup>QX for lambda scaling), “prior” (scale with the inverse of the prior parameter covariance matrix), or "HP" (similar to diag but attempts to more closely resemble the exact normal matrix scaling formula from PEST_HP), or "jacobi" (Marquardt's scaling: the damping term is λ·diag(X<sup>t</sup>QX), so each parameter is damped in proportion to its own sensitivity, whereas "diag" applies the same λ to every parameter in parameter units. The scaling 1/sqrt(diag(X<sup>t</sup>QX)) is computed directly, without an additional singular value decomposition, so it is not affected by ill-conditioning of X<sup>t</sup>QX, and the result does not depend on parameter units. Parameters with zero or negligible relative sensitivity are held fixed for the upgrade, and an upgrade that would move any log-transformed parameter more than ten decades is scaled down before the usual change limits apply. Because the least sensitive parameters receive the least damping, this form relies on RELPARMAX and FACPARMAX more than "diag" does and can spend the allowed step on poorly informed parameters. Results are problem dependent: it is most useful where parameter units or sensitivities span many orders of magnitude, and on well-scaled problems it is often no better than "diag"). |
| *glm_num_reals(0)* | integer | Number of parameter realisations to draw from the posterior parameter distribution (using final, estimated parameter values as the parameter mean vector, and the FOSM-based posterior covariance matrix). The model is run once for each realisation. The resulting observation ensemble is saved in a CSV file named *case.N.post.obsen.csv* and the parameter ensemble in *case.N.post.paren.csv*. |
| *glm_panther_lambdas(false)* | Boolean | Add lambdas and lambda scale factors to, or remove them from, *lambdas* and *lambda_scale_fac* as needed to match the number of agents currently connected to PANTHER. *glm_hp_lambdas* overrides this option if both are *true*. Has no effect in serial. |
| *hotstart_resfile* | text | The name of a residuals file from a previous PESTPP-GLM run. PESTPP-GLM treats the model outputs in this file as those corresponding to initial parameter values, and uses them instead of undertaking the initial model run. |
| *iteration_summary(true)* | Boolean | Activate or deactivate writing of CSV files summarising parameters (*case.ipar*), objective functions (*case.iobj*), sensitivities (*case.isen*) and parameter-to-run-id mapping (*case.rid*). The trial parameter upgrade file (*case.upg.csv*) is written regardless. |
| *jac_scale(true)* | Boolean | Scale parameters by their sensitivities when calculating parameter upgrades. This can increase numerical precision but can also increase computation time. |
| *lambda_scale_fac(0.75,1.0,1.1)* | real | Factors used to scale each parameter upgrade vector calculated using a different value of lambda. This results in a line search along each upgrade vector direction. The number of tested parameter upgrades (and hence model runs) is equal to the number of lambdas times the number of scaling factors. Set *lambda_scale_fac* to 1.0 to disable the line search. |
| *lambdas(0.1,1,10,100,1000)* | real | Values for the Marquardt lambda used in calculation of parameter upgrades. If supplied, these values are used as given in all iterations. If not supplied, the default list is shifted by a factor of 10 towards the previous iteration’s best lambda when that lambda is an end member of the list. |
| *max_reg_iter(20)*           | integer                | The maximum number of iterations of the numerical procedure that finds the regularisation weight factor for an iteration. See section 4.16. |
| *par_sigma_range(4.0)* | real | The number of standard deviations spanned by the difference between a parameter’s upper and lower bounds. PEST++ calculates standard deviation for parameters by dividing the difference between the upper and lower bound by this value.|
| *parcov* | text | The name of a JCO, JCB, UNC or COV file from which the prior parameter covariance matrix used in FOSM analysis is read. |
| *random_seed(358183147)* | unsigned integer | Seed for the random number generator. Used for FOSM-based Monte Carlo. Also accepted as *rand_seed*. |
| *reg_use_achievable_target(true)*           | Boolean | Allow PESTPP-GLM to relax the target measurement objective function for an iteration when the measurement objective function has stalled and FRACPHIM, rather than PHIMLIM, is setting that target. See section 6.2.2. |
| *save_binary(false)* | Boolean | Save parameter and observation ensembles in binary format. If *true*, the ensembles are saved in files named *case.N.post.paren.jcb* and *case.N.post.obsen.jcb*. |
| *svd_pack(bdcsvd)* | text | The package used to undertake singular value decomposition of the J<sup>t</sup>QJ matrix (modified to include the Marquardt lambda and regularisation). Options are “eigen”, “bdcsvd” and “redsvd”. |
| *tie_by_group(false)* | Boolean | Tie all adjustable parameters by group designation; all user-supplied parameter tied-parent relationships are preserved. The effective number of adjustable parameters thus becomes the number of parameter groups (which contain at least one adjustable parameter) plus the number of parameters that have others tied to them. |
| *uncertainty(true)* | Boolean | Activate or deactivate FOSM-based parameter and (optionally) forecast uncertainty estimation. |

Table 6.2. PESTPP-GLM control variables. Variables which control parallel run management can be supplied in addition to these. See section 5.3.5.

# <a id='s11' />7. PESTPP-SEN

## <a id='s11-1' />7.1 Introduction

### <a id='s11-1-1' />7.1.1 General

The purpose of global sensitivity analysis (GSA) is to characterise how model parameters affect model outputs (or a function of model outputs such as an objective function) over a wide range of acceptable parameter values. It provides more information, and is less dependent on the choice of parameter values, than local sensitivity analysis based on partial derivatives of model outputs with respect to model parameters. Because local sensitivity analysis pertains to a single point in parameter space, the information that it yields is often insufficient to describe the behaviour of nonlinear models whose outputs depend on combinations of model parameters in complicated and parameter-value-dependent ways.

The information provided by global sensitivity analysis differs widely between the different methodologies that implement it. In general, the more information that a global sensitivity analysis method provides, the greater is its computational burden. This information can vary from a simple measure of the influence that each parameter has on selected model outputs, to a complete description of how a parameter’s influence varies with its value, and the values of other model parameters. See Saltelli et al (2004; 2008) for coverage of these methods.

Global sensitivity analysis can support environmental modelling in at least the following ways.

1.  Once it is recognised that some parameters affect model outputs to only a limited extent, these parameters can be fixed at user-specified values while others are estimated through calibration. This can considerably reduce the computational burden of running PESTPP-GLM for model calibration with long run times.

2.  Global sensitivity analysis can support construction of a simple model in place of a more complex one for use in calibration, uncertainty analysis and decision support.

3.  Establishing which parameters, and which interactions among parameters, are important reveals much about the system that a model simulates. This information can inform those who manage that system.

PESTPP-SEN currently supports two GSA methods. These are

1.  the Method of Morris (Morris, 1991), with extensions proposed by Campolongo et al (2005), and

2.  the Method of Sobol (Sobol, 2001).

The Method of Morris is a “one-at-a-time” method (Saltelli et al, 2004). It is computationally efficient and is therefore suitable for models with long run times. It provides estimates of the first two moments (mean and variance) of the effect that each parameter has on a model output of interest. These statistics acknowledge that a parameter’s sensitivity may be a function not just of its own value, but of the values of other parameters. In doing so, they reveal those parameters that have the most influence on model outputs of interest, and the consistency of these influences over parameter space. The information that it provides may justify the omission of some parameters from a calibration exercise, and may support the design of a simple, fast-running surrogate model. The Method of Sobol can provide much more detailed information than the Method of Morris. Because it is based on decomposition of variance (Saltelli et al, 2004), it can reveal details of parameter nonlinearity that are beyond the reach of other methods. It can also reveal complex parameter interactions and, by inference, interaction of the processes to which these parameters pertain. This information comes at a high computational cost. Unless Sobol-based global sensitivity analysis is restricted to a few parameters and a fast-running model, it is generally computationally unaffordable.

IMPORTANT: PESTPP-SEN records phi and group phi sensitivity metrics, which rely on the weights in the \* observation data section of the control file. Only observations with non-zero weight contribute. If all observations have zero weight, PESTPP-SEN resets all weights to 1.0. Otherwise, users must ensure that the weights are appropriate for summarising phi sensitivities.

### <a id='s11-1-2' />7.1.2 Grouped Parameters

A modeller may wish to explore sensitivities of one or more model outputs to groups of parameters rather than to a single parameter. For example, in groundwater modelling, a modeller may wish to explore the sensitivity of a particular model output, or of the calibration objective function, to all of the pilot point parameters which collectively describe the vertical hydraulic conductivity of an aquitard. Analysis of the model outoput sensitivity to a group of parameters is easily accomplished by tying all but one of the members of that group to the remaining parameter; the latter then represents the group. In the above example, a single pilot point parameter would be selected as parent to all other pilot point parameters that collectively represent the vertical hydraulic conductivity of the aquitard. Where the sensitivity of the parent parameter is assessed using a global sensitivity analysis methodology, the joint sensitivity of it, and all of the parameters that are tied to it, are thereby assessed. In implementing this strategy, the modeller must ensure that the values assigned to tied parameters in relation to the parent parameter are realistic, because the ratio of these values will be preserved during the entire sensitivity analysis process.

All members of the PEST++ suite (including PESTPP-SEN) can also tie all members of a parameter group together as a single parameter, using the *tie_by_group* control variable. This removes the need to specify individual parameter linkages as described above. Tying parameters together can change the effective upper and lower bounds of the adjustable parameters, which is necessary to keep the tied parameters within their bounds. The effective bounds for each adjustable parameter are calculated at the start of PESTPP-SEN from the distance of each parameter from its bounds, and are reported to the run record file.

## <a id='s11-2' />7.2 Method of Morris

### <a id='s11-2-1' />7.2.1 Elementary Effects

The Method of Morris focuses on quantities called “elementary effects”. In describing this methodology, notation used by Morris (1991) and by Saltelli (2008) is adopted. The latter text explains the method particularly well (see chapter 3 of that text); hence the description provided herein is brief.

In chapter 6, parameters employed by a model are denoted by the vector k. In this chapter these parameters are transformed and described using the vector x. The transformation is such that variability of each element of x (i.e., each parameter *x<sub>i</sub>*) spans the interval \[0, 1\]. If a parameter is log-transformed in a PEST control file, then its log spans this interval. Furthermore, the transformation is such that each parameter has a uniform probability distribution over this interval, and that each parameter is statistically independent of every other parameter. Hence if there are *m* elements in k (and hence in x), the domain of x is a hypercube in parameter space with a length of 1.0 on all sides.

A *p-*level grid is constructed inside this hypercube. Thus, each side *i* of the hypercube is discretised so that each *x<sub>i</sub>* can adopt only the values {0, 1/(*p*-1), 2/(*p*-1), …,1}. In implementing Method of Morris analysis, any individual *x<sub>i</sub>* can vary between one of these values and another (not necessarily its neighbour). This difference is denoted Δ. It applies to all *x<sub>i</sub>*. Only one *x<sub>i</sub>* is varied at a time.

For each of the values taken by x the model is run to calculate an output *y* (which can actually be a function of model outputs such as an objective function). From two model runs the elementary effect EE*<sub>i</sub>* of the *i*<sup>th</sup> parameter on this output is calculated as

EE*<sub>i</sub>* = \[*y(x<sub>1</sub>, x<sub>2</sub>, …x<sub>i-1</sub>, x<sub>i</sub>+*Δ*, x<sub>i+1</sub>,…x<sub>n</sub>*) – y(x)\]/Δ (7.1)

On any given application of the Method of Morris, Δ does not change. Morris (1991) suggests that *p* be even and that Δ be calculated as:

Δ = *p*/\[2(*p*-1)\] (7.2)

Using an efficient sampling strategy (see below), the model is run enough times to calculate *r* elementary effects for each element *x<sub>i</sub>* of x.

The elementary effect of each parameter has a probability distribution. Using standard statistical formulas, a mean *μ* and standard deviation *σ* can be estimated for this probability distribution. The mean characterises the influence that parameter *i* has on the selected model output. The standard deviation characterises the variability of this influence, this being a function of model nonlinearity and of interactions between the selected parameter and other parameters. Campolongo et al (2005) suggest that a further statistic be calculated which they denote as *μ*\*. This is the mean of the absolute values of EE*<sub>i</sub>*. Campolongo et al suggest that this provides a more robust expression of nonlinearity and parameter interactions than does *μ* as the latter can be diminished through cancellation if EE*<sub>i</sub>* is non-monotonic with parameter value.

For each adjustable parameter featured in the “parameter data” section of a PEST control file, PESTPP-SEN computes all of *μ*, *μ*\* and *σ* for the objective function (calculated using equation 3.3) and, optionally, for each model output (i.e., observation) featured in the “observation data” section of the PEST control file.

### <a id='s11-2-2' />7.2.2 Sampling Scheme

The Method of Morris does not have the same theoretical foundations as variance-based sensitivity analysis. Its major attraction is that it can indicate parameter influence, and its variability, in relatively few model runs. Its efficiency is an outcome of the way in which it chooses parameters on which to base these model runs. By varying a single, randomly-chosen parameter at a time by the amount Δ described above, the cost of each new addition to the pool through which *μ*, *μ*\* and *σ* are calculated for each parameter is only one model run. At the same time, the sequencing of model runs makes the effects of model nonlinearity and parameter interactions visible in these statistics. Model runs are performed in sequences of *m* runs (where *m* is the number of parameters used by the model), in which each parameter is varied in random order while all other parameters retain their values from the previous model run. At the end of this sequence a revised estimate of statistics pertaining to all EE*<sub>i</sub>*’s is available. A new model run sequence is then initiated, starting at another random point within the gridded parameter domain. See Morris (1991) and chapter 3 of Saltelli (2008) for full details.

The number of model run sequences (denoted as *r* by Morris, 1991) is provided by the user. For a highly nonlinear model, a greater value of *r* leads to more reliable estimates of *μ*, *μ*\* and *σ*.

### <a id='s11-2-3' />7.2.3 Control Variables

In common with other programs comprising the PEST++ suite, PESTPP-SEN obtains case-defining information from a PEST control file. PEST++ control variables which govern the operation of the Method of Morris can be placed in this file on lines that begin with the “++” character string  or as keywords in the enhanced control file format (see Section 4.18).

PEST++ variables which control the operation of the Method of Morris are listed in Table 7.1. Defaults are in parentheses after the name of each variable. If no GSA variables are provided in the PEST control file, PESTPP-SEN implements the Method of Morris.

| Variable                 | Type         | Role                                                                                                                                                                                                                                                                                                                                |
|------------------------------|------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *gsa_method(morris)*         | text             | Methods are “morris” and “sobol”.                                                                                                                                                                                                                                                                                                       |
| *random_seed(358183147)*       | unsigned integer | Seed for the random number generator. Also accepted as *rand_seed*. |
| *gsa_morris_r(4)*            | integer          | Sample size. The number of times that an elementary effect is computed for each parameter. That is, the number of sequences of *m* model runs undertaken by PESTPP-SEN, where *m* is the number of adjustable parameters featured in the PEST control file.                                                                             |
| *gsa_morris_p(4)*            | integer          | The number of levels employed to grid the interval \[0,1\] associated with each transformed parameter. The number of intervals into which \[0, 1\] is therefore subdivided is *p*-1.                                                                                                                                                    |
| *gsa_morris_r(4)*            | integer          | Sample size. The number of times that an elementary effect is computed for each parameter. That is, the number of sequences of *m* model runs undertaken by PESTPP-SEN, where *m* is the number of adjustable parameters featured in the PEST control file.                                                                             |
| *random_seed(358183147)*       | unsigned integer | Seed for the random number generator. Also accepted as *rand_seed*. |
| *tie_by_group(false)*        | Boolean          | Tie all adjustable parameters together within each parameter group. Initial parameter ratios are maintained as parameters are adjusted. Parameters that are already tied, or that have parameters tied to them, are not affected. |

Table 7.1. Variables used by PESTPP-SEN to control the operation of the Method of Morris.

Saltelli et al. (2004) suggest the following values for Method of Morris control variables:

- 4 for *gsa_morris_p*

- 0.667 for *gsa_morris_delta*

- 4 to 10 for *gsa_morris_r*

## <a id='s11-3' />7.3 Method of Sobol

### <a id='s11-3-1' />7.3.1 Sensitivity Indices

The Method of Sobol is based on the decomposition of variance. It employs theory derived by Sobol (2001) through which it can be shown that any function of an arbitrary number of parameters can be decomposed into summed functions of individual parameters, pairs of parameters, triplets of parameters, etc. From this it follows that the variance of any model output (or function of a model output) can be expressed as separate variances arising from individual parameters, pairs of parameters, triplets of parameters, etc. By discovering and separating these variances, the importance of each parameter to the model output can be revealed. So too can the extent to which the influence of any particular parameter on a model’s output results from its interaction with other parameters rather than being a direct outcome of its own influence. See Sobol (2001) and Homma and Saltelli (1996) for further details. See Saltelli et al. (2004, 2008) for a comprehensive and easily understood discussion of the method, and for further details of concepts that are presented in summary form below.

The total variance *VT*(*y*) of the output *y* of a model with *m* parameters can be decomposed as follows:

V<sub>T</sub> = V<sub>T</sub>(y) = sum<sub>i</sub>(V<sub>i</sub>) + sum<sub>i</sub>(sum<sub>j\>i</sub>V<sub>ij</sub>) + sum<sub>i</sub>(sum<sub>j\>1</sub>(sum<sub>k\>j</sub>V<sub>ijk</sub>)) ….. + V<sub>i,2…m</sub> (7.3)

where

V<sub>i</sub> = V(E(y|x<sub>i</sub>))  (7.4)  <br>
V<sub>ij</sub> = V(E(y|x<sub>i</sub>,x<sub>j</sub>)) – V<sub>i</sub> – V<sub>j</sub>  (7.5)  <br>
V<sub>ijk</sub> = V(E(y|x<sub>i</sub>,x<sub>j</sub>,x<sub>k</sub>)) – V<sub>i</sub> – V<sub>j</sub> – V<sub>k</sub> – V<sub>ij</sub> – V<sub>ik</sub> – V<sub>jk</sub>  (7.6)  <br>
etc.

In the above equations, the expression V(E(y|x<sub>i</sub>)) should be interpreted as “the variance with respect to *x<sub>i</sub>* of the expected value of *y*, with the latter calculated at multiple values at which *x<sub>i</sub>* is fixed while every other parameter is varied”. Similar interpretations apply to higher order terms in the above equations. *V<sub>i</sub>* expresses the so-called “first order” dependence of *y* on *x<sub>i</sub>*. Meanwhile, *V<sub>ij</sub>* expresses the dependence of *y* on *x<sub>i</sub>* and *x<sub>j</sub>* together; the dependence of *y* on *x<sub>i</sub>* and *x<sub>j</sub>* individually is subtracted from the first term on the right of this equation in order to obtain the collective variance.

Application of the Method of Sobol culminates in the calculation of so-called “sensitiv­ity indices”. The first order sensitivity index for parameter *i*, (i.e., *S<sub>i</sub>*), is defined as the ratio of its first order variance to the total variance of *y*. That is

S<sub>i</sub> = V<sub>i</sub>/V<sub>T</sub> (7.7)

Meanwhile the second order sensitivity index that describes the effects of parameters *i* and *j* collectively on *y* is defined as

S<sub>ij</sub> = V<sub>ij</sub> /V<sub>T</sub> (7.8)

The variances featured in the above equations are not easy to calculate. They must be computed empirically by running the model many times and taking averages of pertinent model outputs and of pertinent squared model outputs. Sometimes the model output of interest must be computed many times using many different set of parameters before the averaged quantity stabilises. This is especially the case for quantities such as *V<sub>ij</sub>* which measure the effect of more than one parameter on the model output *y*.

For this reason, Sobol-based sensitivity analysis is normally restricted to calculation of the first order sensitivity index *S<sub>i</sub>* for each parameter *i*, as well as the total sensitivity index *S<sub>Ti</sub>* for each parameter *i*. The first order index measures the individual importance of the parameter. The total sensitivity index includes terms that describe how the parameter effects the model output of interest in nonlinear ways, and through its interaction with other parameters. This is because

*S<sub>Ti</sub>* = *S<sub>i</sub>* + *S<sub>ij</sub>* + … + *S<sub>ij…m</sub>* (7.9)

Fortunately, S*<sub>Ti</sub>* can be calculated without the need to compute the expensive cross terms appearing in equation 7.9 using the relationships

S<sub>Ti</sub> = 1 – (V(E(y\|x<sub>~1</sub>))/V(y) = (E(V(y\|x<sub>~i</sub>))/V(y) (7.10)

where the symbol x<sub>~i</sub> signifies all parameters but *x<sub>i</sub>* being allowed to vary. Calculation of *S<sub>Ti</sub>* using equation 7.10 requires, once again, many model runs and appropriate averaging of model outputs and squared model outputs. However, the numerical burden is far smaller than that required for calculation of second and higher order effects directly.

Notwithstanding its ability to provide a comprehensive characterisation of the relationship between a model output and all parameters employed by a model, use of Sobol’s method is compromised by its high model run requirements. Hence the Method of Morris is normally a more practical alternative unless model run times are minimal.

### <a id='s11-3-2' />7.3.2 Control Variables

PEST++ variables which control the operation of the Method of Sobol are listed in Table 7.2. As for the Method of Morris, these must be provided on “++” lines within a PEST control file or as keywords in the enhanced control file format (see Section 4.18). Defaults are in parentheses after the name of each variable.

| Variable     | Type         | Role                                                                                                                                                                                                                                                                                                                                                                                                                                                                           |
|------------------------|------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *gsa_method(sobol)*    | text             | Select “sobol” to implement Method of Sobol.                                                                                                                                                                                                                                                                                                                                                                                                                                       |
| *random_seed(358183147)* | unsigned integer | Seed for the random number generator. Also accepted as *rand_seed*. |
| *gsa_sobol_samples()*  | integer          | The number of samples to use in computing variances. The number of model runs is actually twice this number because of the need to employ two series of parameter samples. See Saltelli et al (2008) for details.                                                                                                                                                                                                                                                                  |
| *gsa_sobol_par_dist()* | text             | Specifies whether parameter samples should be drawn from a uniform or normal distribution. Values are “unif” or “norm” respectively. In the latter case, samples are centered on parameter values provided in the PEST control file, while the standard deviation is a quarter of the difference between a parameter’s upper and lower bounds. Log-uniform and log-normal distributions are employed for parameters which are denoted as log-transformed in the PEST control file. |
| *tie_by_group(false)*  | Boolean          | Flag to tie all adjustable parameters together within each parameter group. Initial parameter ratios are maintained as parameters are adjusted. Parameters that are designated as already tied, or that have parameters tied to them, are not affected.                                                                                                                                                                                                                            |

Table 7.2. Variables used by PESTPP-SEN to control the operation of the Method of Sobol.

## <a id='s11-4' />7.4 PESTPP-SEN Output Files

PESTPP-SEN writes the following output files. It is assumed that the filename base of the PEST control file on which global sensitivity analysis is based is named *case.pst*.

| File             | Contents                                                                                                                                                                                                                                                                     |
|----------------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *case.msn*           | Morris only. Lists method of Morris outputs (*μ*, *μ*\* and *σ*) for each adjustable parameter. The model-generated quantity for which these provide sensitivity measures is the objective function. This is calculated using equation 3.3 and relies on weights.      |
| *case.group.msn*     | Morris only. Lists method of Morris outputs (*μ*, *μ*\* and *σ*) for each adjustable parameter to each observation group’s objective function contribution. This metric relies on weights.                                                                           |
| *case.mio*           | Morris only. This CSV-format file is recorded if the *gsa_morris_obs_sen* control variable is set to *true* (the default). It records *μ*, *μ*\* and *σ* for all model outputs (i.e., observations) featured in the “observation data” section of the PEST control file. |
| *case.mos*           | Morris only. This CSV-format contains pooled observation ensitivities.                                                                                      |
| *case.raw.csv*       | Morris only. Lists parameter values and objective functions for all model runs.                                                                                                                                                                                        |
| *case.group.raw.csv* | Morris only. Lists parameter values and observation group objective function contributions for all model runs. This objective function value relies on weights.                                                                                                        |
| *case.sobol.si.csv*  | Sobol only. Listing of first-order sensitivity indices for each observation-parameter pair                                                                                                                                                                                       |
| *case.sobol.sti.csv* | Sobol only. Listing of total sensitivity indices for each observation-parameter pair                                                                                                                                                                                             |
| *case.sobol.obs.csv* | Sobol only. Listing of all observations from running the model through the sobol sequence                                                                                                                                                                                        |
| *case.sobol.par.csv* | Sobol only. Listing of all parameter sets used to run the sobol sequence                                                                                                                                                                                                         |
| *case.sbl*           | Sobol only. Lists first order and total sensitivity indices for all model outputs listed in the “observation data” section of the PEST control file with respect to all adjustable parameters listed in the “parameter data” section of the PEST control file.         |
| *case.rmr*           | Parallel run management record. Written if model runs are conducted in parallel.                                                                                                                                                                                    |
| *case.sen.par.csv*   | Morris only. Lists the parameter sets used to run the model.                                                                                                                                                                                                                     |
| *case.rns*           | Binary file used for model run management.                                                                                                                                                                                                                                       |
| *case.rnf*           | Binary file containing parameter values of permanently failed model runs. See section 5.4.1.                                                                                                                                                                                     |

Table 7.3. Files written by PESTPP-SEN. It is assumed that the name of the PEST control file is *case.pst*. Data elements in all of the above files are comma delimited.

# <a id='s12' />8. PESTPP-OPT

## <a id='s12-1' />8.1 Introduction

### <a id='s12-1-1' />8.1.1 A Publication

PESTPP-OPT is described by White et al (2018), where examples of its use are also provided. The following description summarises information available from this source. See also Wagner and Gorelick (1987) where a similar methodology is described.

### <a id='s12-1-2' />8.1.2 Overview

Sustainable management of a natural system often requires that an optimisation problem be solved. Something must be maximised or minimised through adjustment of so-called “decision variables”, subject to certain constraints. For example, it may be desirable to maximise the amount of water extracted from a number of wells (where pumping rates are the decision variables), subject to the constraints that flow in an adjacent stream does not fall below a specified rate, and that groundwater levels in certain observation wells are maintained above certain levels. Design of a contaminant remediation system may attempt to ensure that the cost of water extraction and treatment is minimised subject to the constraint that the contaminant is captured; pumping and injection rates, and the locations of pumping and injection wells, comprise the decision variables in this example.

Models are used to predict the response of a natural system to natural and management-imposed stresses. Where management is optimised, some of the quantities which the model calculates comprise system behaviour on which constraints must be imposed. These outputs are normally uncertain, reflecting the fact that the model’s parameters are uncertain. (Model outputs to which constraints are applied have this in common with any other predictions made by a model.) The question then arises as to whether imposition of constraints should take account of these uncertainties. Where violation of a constraint can result in an unacceptable cost, respect for valuable societal and/or environmental assets requires that model-calculated quantities to which constraints are applied be adjusted to include the range of possibilities that are compatible with the range of reasonable parameters that a model can employ. For example, in the stream flow example discussed above, exercise of the precautionary principle may dictate that the constraint be applied to the lowest streamflow that would be calculated by the model if it were parameterised with the most pessimistic set of parameters (with respect to that particular model output) that are compatible with expert knowledge on the one hand, and the necessity to fit the model calibration dataset on the other hand.

In most environmental modelling contexts, a model is calibrated before it is deployed. As is described by Doherty (2015), if properly undertaken, the calibration process yields a parameter field of minimised error variance. This is its “passport to uniqueness”. The parameter field is not correct; its potential for wrongness (which may be large) is merely minimised. Any prediction that the model makes inherits this status. That is, the prediction is not correct; however, its potential for wrongness has been minimised. Hence a prediction made by a calibrated model lies somewhere near the centre of the posterior probability distribution of that prediction. The same concept can be extended to model outputs that describe environmental behaviour to which constraints must be applied.

If uncertainty is to be taken into account in imposition of an optimisation constraint, the width of the probability distribution associated with the model output to which the constraint is applied must be calculated so that the constraint can be applied to a predictive value that is adjusted in order to accommodate its uncertainty. Often (but not always – see below) it will be adjusted towards the pessimistic end of its probability range.

PESTPP-OPT not only solves a constrained optimisation problem. It solves a constrained optimisation problem that accommodates uncertainties in model outputs to which constraints are applied. These are often referred to as “chance constraints”. In applying chance constraints, PESTPP-OPT assumes that model predictive uncertainty is an outcome of model parameter uncertainty. The latter is, in turn, an outcome of prior parameter uncertainty (i.e., the uncertainty range that emerges from the stochastic nature of expert knowledge), and the extent to which this uncertainty is reduced through the model calibration process. Parameter uncertainty reduction is a function of the information content of the calibration dataset, and the extent to which flow of this information is hampered by the presence of noise within that dataset.

### <a id='s12-1-3' />8.1.3 Calculation of Uncertainty

PESTPP-OPT offers three ways to incorporate uncertainty in model-based constraints: supplying constraint weights in the PEST control file as standard deviations, using “stack-based” constraint uncertainty, and using linear methods.

The simplest way to use chance constraints is to supply the standard deviations of model-based constraints as their weights. These standard deviations could have been calculated through the use of pyEMU or the PREDUNC suite and then transferred to the control file. Or these weights could have been calculated empirically from a Monte Carlo analysis. This option is activated by setting *opt_std_weights* to *true*. When *opt_std_weights* is *true*, the weights directly represent standard deviation rather then the reciprocal in contrast with weights used for history matching with PESTPP-GLM, PESTPP-DA, and PESTPP-IES.

The linear-analysis form of chance constraints use the same methods that are available through PESTPP-GLM (if the *uncertainty* control variable is set to *true*), PyEMU and the PEST PREDUNC utilities. These are also referred to as “first order second moment”, or FOSM, methods. FOSM methods require user-characterisation of prior parameter uncertainty, user-characterisation of measurement noise associated with the calibration dataset, a Jacobian matrix that provides sensitivities of model outputs used in the calibration process to adjustable parameters, and the sensitivities of pertinent model predictions (i.e., the predictions to which chance constraints will be applied during the optimisation process) to parameters used by the model. If asked to do so, PESTPP-OPT can calculate these sensitivities itself. Optionally, it can deduce prior parameter uncertainties from parameter bounds supplied in a PEST control file and also through the use of a \* *parameter data external* section with *standard_deviation* column specified in the external parameter data file(s). It calculates measurement noise from the values of observation weights that appear in this same PEST control file, or, optionally, from an *\* observation data external* section with a *standard_deviation* column specified in the external observation data file(s).

The variance (square of standard deviation) of the post-calibration uncertainty of a model prediction *s* can be calculated using either of the following equations; see Doherty (2015) for details.

σ<sup>2</sup>*<sub>s</sub>* = y<sup>t</sup>C(k)y – y<sup>t</sup>C(k)J<sup>t</sup>\[JC(k)J<sup>t</sup> + C(ε)\]<sup>-1</sup>JC(k)y<sup>t</sup> (8.1a)

σ<sup>2</sup>*<sub>s</sub>* = y<sup>t</sup>\[J<sup>t</sup>C<sup>-1</sup>(ε)J + C<sup>-1</sup>(k)\]<sup>-1</sup>y (8.1b)

In the above equations:

- k is the vector of adjustable parameters;

- C(k) is the prior parameter covariance matrix;

- ε is the vector of measurement noise;

- C(ε) is the covariance matrix of measurement noise (normally diagonal);

- J is the Jacobian matrix pertaining to the model calibration process; and

- y is a vector whose elements are the sensitivities of the prediction *s* to model parameters; in the present context this is the prediction to which a constraint is applied.

Both of the above equations are mathematically equivalent. The choice of which one to use in any numerical circumstance is an outcome of the size of the matrix that must be inverted. For equation 8.1a it is *n × n*, where *n* is the number of observations comprising the calibration dataset. For equation 8.1b it is *m × m*, where *m* is the number of parameters that are estimated through the calibration process.

Because the Jacobian matrix J that is featured in equations 8.1 pertains to the calibration process, it contains sensitivities of model outputs to which there are corresponding field measurements to parameters that are adjusted to fit the calibration dataset. J can be supplied by the user. It can also be calculated by PESTPP-OPT itself; in the latter case its calculation can be repeated if sensitivities encapsulated in J are likely to change as the values of decision variables change during the process through which the latter are optimised.

Elements of the vector y must, in general, be calculated by PESTPP-OPT. While the y vector is similar to the J matrix featured in the above equation in that it contains sensitivities of model outputs to parameters, its sensitivities pertain to the model when run to simulate management conditions rather than when run to simulate historical (i.e., calibration) conditions.

The first of the above equations (i.e., 8.1a) illustrates the role that history-matching plays in reducing the uncertainty of a model prediction. The first term on the right is the prior uncertainty of the prediction *s*. The second term on the right denotes the extent to which this prior uncertainty is reduced through the history-matching process. Where history-matching does not take place, this term is zero.

The posterior parameter covariance matrix can be calculated by removing predictive sensitivities from the above equations. Let us denote this matrix as Cʹ(k). Then

Cʹ(k) = C(k) –C(k)J<sup>t</sup>\[JC(k)J<sup>t</sup> + C(ε)\]<sup>-1</sup>JC(k) (8.2a)

Cʹ(k) = \[J<sup>t</sup>C<sup>-1</sup>(ε)J + C<sup>-1</sup>(k)\]<sup>-1</sup> (8.2b)

The posterior uncertainty of a model output can then be calculated directly from Cʹ(k) using the equation

σ<sup>2</sup>*<sub>s</sub>* = y<sup>t</sup>Cʹ(k)y (8.3)

The stack-based form of chance constraint usage is the most rigorous in that it removes the assumed linear relation between parameters and model-based constraints. The “stack” is essentially a parameter ensemble (possibly resulting from a PESTPP-IES run) that is evaluated during the PESTPP-OPT – the frequency of this evaluation is controlled with the *opt_recalc_chance_every* integer option. In essence, the stack represents parameter uncertainty. When the stack is updated, the columns of the stack that correspond to decision variables are filled with the current decision variable values. When the stack is run, the resulting observation stack or “ensemble” contains columns that represent a stochastic sample of model-based constraints (among the other observations listed in the pest control file). Compared to the risk-shift process from the FOSM-based chance constraints, the risk-shifting for stack-based constraints is simpler. For each model-based constraint, the column of the observation stack corresponding to the constraint is sorted and the value at the index that corresponds to the risk value is selected. For example, if 100 realisations are being used in the stack, the 95<sup>th</sup> value of the sorted column is selected for a risk of 0.95. In this way, the assumption of a Gaussian distribution for the model-based constraints is also relaxed.

If a stack is “reused” for multiple iterations, the same process is used except that the mean value is subtracted from each column and the remaining “anomalies” are added to the current constraint value. This effectively transfers the stack-based probability distribution (represented by each column of the observation stack) to the current constraint value.

### <a id='s12-1-4' />8.1.4 Optimisation

An optimisation problem can be formulated in many ways. For the moment it will be characterised as minimising an objective function. (A maximisation problem can be turned into a minimisation problem simply through reversing the sign of the objective function.) The objective function which PESTPP-OPT minimises must be distinguished from that which is minimised through model calibration. Use of PESTPP-OPT assumes that the model has already been calibrated (or, if not, it assumes that it does not need to be calibrated). The set of parameters that it uses must therefore be those that emerge from the calibration process or (if the model has not been calibrated) those that are of minimised error variance from an expert knowledge point of view. Hence the objective function that is the focus of model calibration is not considered when using PESTPP-OPT. Nevertheless, as will be discussed below, it is implicitly taken into account through the weights that are assigned to observations comprising the calibration dataset that are featured in the PEST control file on which PESTPP-OPT’s operations are based.

PESTPP-OPT minimises a linear objective function φ defined as follows:

φ = c<sup>t</sup>x (8.4a)

In equation 8.4 both c and x are vectors. The vector x contains the current values of decision-variables. As stated above, these are management related quantities (such as pumping or injection rates in various wells at various times) that PESTPP-OPT adjusts in order to achieve system management goals. For constrained optimisation to make sense, all of the elements of c and x must be positive. In practice they do not need to be provided as such; PESTPP-OPT makes the necessary transformations internally.

The vector c contains constants which must be supplied by the user. These are often factors by which decision variables must be multiplied to obtain monetary units, which are then used to express costs. Hence the *i*<sup>th</sup> element of c is the cost associated with the *i*<sup>th</sup> element of x. This is clear if equation 8.4a is re-written as

φ= sum<sub>d</sub>c<sub>i</sub>x<sub>i</sub> (8.4b)

where *d* is the number of decision variables.

While undergoing adjustment to minimise φ, the elements of x are subject to one or more linear constraints. Because they are linear they can be expressed through a matrix equation such as

Ax ≤ b (8.5)

A is often referred to as a “response matrix”. For constraints applied to model-calculated quantities, Ax represents model outputs calculated on the basis of current values of decision variables. Representation of the model’s action on decision variables as a matrix is an approximation. PESTPP-OPT accommodates this approximation in ways discussed below. Meanwhile, the elements of b must be supplied by the user. They are specific to his/her management problem. For example, one particular element of b may represent the rate of flow in a stream that must be maintained. This is actually a “greater than” constraint rather than the “less than” constraints embodied in equation 8.5. PESTPP-OPT handles “greater than” constraints through appropriate internal transformation.

The *i*<sup>th</sup> constrain (i.e., the *i*<sup>th</sup> row of A) can be written as

*a<sub>i</sub>*<sub>1</sub>*x*<sub>1</sub> + *a<sub>i</sub>*<sub>2</sub>*x*<sub>2</sub> + *a<sub>i</sub>*<sub>3</sub>*x*<sub>3 +</sub> …. + *a<sub>id</sub>x<sub>d</sub>* ≤ *b<sub>i</sub>* (8.6)

where *a<sub>ij</sub>* is the element of A that occupies its *i*<sup>th</sup> row and *j*<sup>th</sup> column. Where a constraint represents the action of the model, the coefficients in equation 8.6 are calculated by PESTPP-OPT using finite differences under an assumption of local model linearity with respect to decision variables. This is similar to the way in which programs like PEST and PESTPP-GLM calculate sensitivities when estimating parameters. However, in this case, finite differences are taken of decision variables rather than parameters in order to calculate sensitivities of model outputs to which constraints are applied rather than outputs corresponding to field measurements comprising a calibration dataset. As will be discussed, PESTPP-OPT offers the same range of options in calculating these derivatives as PEST and PESTPP-GLM offer for calculation of derivatives with respect to model parameters. The response matrix which is formed in this way is used in place of all or part of the matrix A appearing in equation 8.5. For other constraints (i.e., constraints which are directly applied to decision variables), the coefficients appearing in equation 8.5 can be supplied directly by the user.

The optimisation algorithm employed by PESTPP-OPT employs a so-called “linear programming” or “simplex” methodology that is accessed through the open-source CLP optimisation library (Forrest et al., 2016), developed through the Computational Infrastructure for Operations Research (COIN-OR) project; see Lougee-Heimer (2003). This algorithm is fast and efficient; it can handle hundreds of thousands of decision-variables. The assumption of a linear relationship between model outputs and decision variables is accommodated by repeating the linear optimisation process in a series of iterations in which the decision variable response matrix (i.e., A of equation 8.5) is re-computed on each occasion. Where decision-variables are many, this can be a time-consuming process. The iterative nature of the optimisation process earns it the name “sequential linear programming”, or simply SLP for short. See Ahlfield and Mulligan (2000) for further details.

### <a id='s12-1-5' />8.1.5 Chance Constraints

A user of PESTPP-OPT can inform it whether he/she would like the optimisation process which it implements to be risk neutral, risk averse, or risk tolerant. In the latter two cases he/she can specify the degree of aversion or tolerance that should characterise that process. Tolerance or aversion is introduced through the way in which model output uncertainty affects the imposition of optimisation constraints.

Suppose that a user specifies that a model output *o* shall have a value no greater than *b*. Suppose also that the standard deviation of post-calibration uncertainty associated with model output *o* is *σ*<sub>o</sub> (*σ*<sub>o</sub> is calculated by PESTPP-OPT using equations 8.1 to 8.3). PESTPP-OPT assumes that model output uncertainties are characterised by a normal distribution. A user can specify, in recognition of the uncertainty associated with *o*, that he/she must be 95% sure that the constraint is not violated. In this case PESTPP-OPT applies the constraint to the model output *o* plus an amount δ*o* calculated to ensure that, according to the normal probability distribution, the chances of *o* being smaller than *o*+ δ*o* are 95%. Alternatively, a user may adopt a risk tolerant strategy by specifying that he/she will be happy as long as there is a 5% chance that the constraint is respected. In that case PESTPP-OPT applies the constraint to *o* minus this same δ*o*. A risk neutral approach results in the constraint being applied to *o*. This technique of shifting model-simulated values to which constraints are applied up or down in accordance with risk tolerance or risk aversion is referred to as chance-constraint programming (Charnes and Cooper, 1959; Miller and Wagner, 1965; Tung, 1986; Wagner and Gorelick, 1987; Hantush and Marino, 1989; Chan, 1994).

A PESTPP-OPT user must provide one number to characterise his/her approach to risk. This number must be between zero and one. A model-output-specific number, representing the uncertainty of that output, is then added or subtracted from it prior to imposition of optimisation constraints on that output. Provision of a value of 0.5 for this variable (signifying risk neutrality) is equivalent to ignoring parameter, and hence predictive, uncertainty. Under these circumstances, PESTPP-OPT does not calculate model output uncertainties at all. This reduces input requirements, at the same time as it accelerates the optimisation process by foregoing the need to (re)calculate the J matrix and/or y vectors of equations 8.1 to 8.3. On the other hand, a value of 0.95 specifies that constraints are applied to model outputs which are corrected to represent the upper end of the 95% one-sided confidence level of that prediction.

## <a id='s12-2' />8.2 Using PESTPP-OPT

### <a id='s12-2-1' />8.2.1 The PEST Control File 

Like other members of the PEST++ suite, execution of PESTPP-OPT is initiated using a command line that references a PEST control file. See chapter 5 of this manual for details. The PEST control file supplied to PESTPP-OPT must define the optimisation problem that it must solve. In particular, this PEST control file must inform it of the following:

- model parameters whose post-calibration uncertainties are responsible for the uncertainties of model outputs;

- model outputs for which there are counterparts in the calibration dataset;

- the noise associated with members of the calibration dataset;

- decision variables that must be optimised;

- model outputs to which constraints are applied during the optimisation process;

- constraints that are exerted on linear combinations of parameters that do not require a model run to calculate;

- how the decision objective function is defined;

- the values of control variables that govern the constrained optimisation process.

As is the normal protocol for members of the PEST++ suite, variables which control the optimisation process that is implemented by PESTPP-OPT are supplied through keywords that can be placed anywhere within a PEST control file on lines that begin with the “++” string.

Each of the above issues is now discussed in detail.

### <a id='s12-2-2' />8.2.2 Decision Variables and Parameters

In a PEST control file, each parameter is assigned to a parameter group. PEST control variables which govern the operation of finite difference derivatives are assigned to these groups. These variables are just as important for PESTPP-OPT as they are for other members of the PEST++ suite (and indeed PEST), as PESTPP-OPT may be required to calculate multiple Jacobian and response matrices using finite parameter differences.

However, for PESTPP-OPT, parameter groups play another important role. They provide the means through which entities defined in the “parameter data” section of a PEST control file are separated into decision variables on the one hand and model parameters on the other hand. The former are adjusted through the constrained optimisation process that is implemented by PESTPP-OPT. The latter are used in calculation of the uncertainties of model outputs to which optimisation constraints are applied; however, they are not actually adjusted.

The PEST++ control variable *opt_dec_var_groups* informs PESTPP-OPT of the names of parameter groups whose members comprise decision variables. A comma-delimited list of parameter group names must be supplied as the value of this control variable. If this variable is omitted from the PEST control file, then PESTPP-OPT assumes that all parameter groups are comprised of decision variables (and hence that there is no uncertainty associated with any model output).

It is not essential that every decision-variable be a model input. As will be discussed below, PESTPP-OPT allows arbitrary designation of the objective function defined by equation 8.4. All that is required is that all “parameters” that are used in calculation of the objective function belong to parameter groups that are nominated as containing decision variables. It is good practice to place decision variables which are not used by the model into different groups from those which influence model behaviour. The former are denoted herein as “external” decision variables. Then, when it fills the management response matrix (i.e., the A matrix of equation 8.5), PESTPP-OPT knows that it does not need to run the model to calculate finite-difference derivatives with respect to these decision variables.

The names of parameter groups which house external decision variables can be supplied through the *opt_ext_var_groups* control variable. The value of this variable is a comma-delimited list of the names of parameter groups which hold external decision variables. Parameter groups whose names are supplied through the *opt_ext_var_groups* keyword must also be supplied through the *opt_dec_var_groups* keyword; the former are a subset of the latter. For the sake of PEST++ protocol consistency, all external parameters must appear in a template file, despite the fact that they are not used by the model. This can be easily accomplished by including their names in a single template file which can be matched (in the “model input” section of the PEST control file) to a model input file which the model never actually reads.

The simplex algorithm that PESTPP-OPT employs to minimise the objective function defined by equation 8.4 is quite different from that used by PEST and PESTPP-GLM to minimise the type of objective function that quantifies model-to-measurement misfit. Hence some of the control variables that are pertinent to the latter optimisation process are not pertinent to the former process. In particular, decision variables that are adjusted by PESTPP-OPT cannot be log-transformed; however, they can be tied or fixed. As they are altered in order to minimise the management objective function, they are not subject to limits imposed by the FACPARMAX and RELPARMAX variables that are featured in the “control data” section of the PEST control file.

### <a id='s12-2-3' />8.2.3 Defining the Objective Function

The coefficients which are employed in formulating the objective function of equation 8.4 are supplied through the *opt_obj_func* control variable. PESTPP-OPT is informed whether this function must be maximised or minimised through the *opt_direction* control variable. The latter must be supplied as either “min” or “max”.

The *opt_obj_func* control variable provides three options for defining the objective function. The first is to supply the name of a prior information equation. This equation must feature all decision variables; the coefficients of these variables in the prior information equation become the coefficients *c<sub>i</sub>* of equation 8.4b. Alternatively, the name of a file can be provided. In this case PESTPP-OPT reads the coefficient associated with each decision variable from that file. The file must have two columns; entries on each line must be space, tab or comma-delimited. The first entry on each line must be the name of a decision variable while the second must be the coefficient associated with that variable. All decision variables featured in the PEST control file must appear in this external file. Any line that begins with the “#” character is treated as a comment and is therefore ignored. Figure 8.1 exemplifies such a file. The third option for the *opt_obj_func* input is to name an observation. This results in the objective function coefficients for the each of the decision variables to be taken from a row in the Jacobian matrix – that is, the objective coefficients are the sensitivities of each of the decision variables to the named observation.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>~ decision_variable coefficient<br>
pump_rate1 3.345<br>
pump_rate2 3.034<br>
inj_rate1 4.321<br>
inj_rate2 4.287<br>
etc.<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 8.1. An external file whose name is supplied with the *opt_obj_func* variable.

If the *opt_obj_func* control variable is not provided in the PEST control file that is featured on the PESTPP-OPT command line, PESTPP-OPT assigns coefficients to decision variables itself; each is assigned a coefficient of 1.0.

### <a id='s12-2-4' />8.2.4 Constraints

Constraints can be applied on model outputs (read from model output files using instruction files) or on prior information equations. PESTPP-OPT allows constraints to be either “less than” or “greater than” constraints; the latter are internally reformulated as “less than” constraints to meet the demands of the linear programming algorithm that it implements. Constraints are identified using observation groups. If an observation group contains “less than” constraints, then its name must begin with “l\_” (that is, the letter “el” followed by an underscore) or “less\_”; if an observation group contains “greater than” constraints then its name must begin with “g\_” or “greater\_”. Prior information equations are also assigned to observation groups.

Naming observation groups in this way is sufficient to denote them as containing constraints. Groups can also be nominated explicitly using the *opt_constraint_groups* control variable. The value of this control variable is a comma-delimited set of observation groups. The name of each such group must begin with “l\_” or “g\_” (or “less\_” or “greater\_”) in accordance with the protocol described above so that PESTPP-OPT knows what type of constraints they are. If an *opt_constraint_groups* keyword is supplied, and if a group name that begins with “l\_” or “g\_” (or “less\_” or “greater\_”) is omitted from the list of groups supplied through this variable, then members of that group do not comprise optimisation constraints. They are therefore observations which comprise part of the calibration dataset (unless the pertinent observations are assigned weights of zero in the PEST control file).

It is important to note that weights assigned in the PEST control file to model outputs and prior information equations to which constraints are applied have no bearing on their operation, unless they are set to zero. If the weight associated with a constraint is set to zero, then the constraint is disabled: it is skipped, and a warning listing it is written to the run record file. This is the same for constraints on model outputs and on prior information equations, and for PESTPP-OPT, PESTPP-SQP and PESTPP-MOU. However, if the weight is positive, its value does not affect the strength with which the constraint is applied, with one exception: if the *opt_std_weights()* option is used, then the weight values for the non-zero weight constraints are treated as standard deviations (uncertainty) for use in the chance constraint process. This option can help speed up the repeated application of PESTPP-OPT by allowing users to pre-calculate constraint uncertainty through application of PREDUNC, pyEMU or through empirical constraint uncertainty estimation via ensembles. In this way, PESTPP-OPT does not need to solve any linear analysis equations and instead simply uses these standard deviations directly.

In the simplex algorithm, all constraints are “hard”. It is the nature of most constrained optimisation problems that the solution to that problem lies at a “corner” of decision variable space that is defined by the intersection of constraint surfaces. In that corner, at least one constraint specification is exactly met.

In addition to constraints applied to model outputs and prior information equations, the upper and lower bounds on decision variables supplied in the “parameter data” section of a PEST control file comprise a further set of constraints which are respected by the constrained optimisation process that is implemented by PESTPP-OPT. These are applied to each decision variable individually.

As presently programmed, PESTPP-OPT requires that at least one constraint be applied to a model output. Hence if the only constraints that are specified in a PEST control file that is read by PESTPP-OPT are those on individual decision variables through their bounds, and/or on prior information equations that feature those decision variables, PESTPP-OPT will cease execution with an appropriate message. 

There are circumstances with PESTPP-OPT (and the other management optimisation codes in PEST++) in which a model output serves as the objective function and also as a constraint. Constraints and objective functions are handled differently, so to implement this dual behaviour, the observation value must be included in the PEST control file twice with different names and different groups. 

### <a id='s12-2-5' />8.2.5 Observations

If an observation that is featured in a PEST control file is not denoted as a constraint, then it is used in the notional calibration process through which posterior parameter uncertainties are calculated. (The same does not apply to prior information equations; if a prior information equation does not feature a decision variable, then PESTPP_OPT simply ignores it.) These posterior parameter uncertainties are used to calculate the uncertainties of model outputs to which constraints are applied; see equations 8.1 to 8.3. The calibration process is described as “notional” because model parameters are not actually adjusted to fit the calibration dataset. Instead, PESTPP-OPT assumes that parameter values have already been adjusted. The posterior uncertainties associated with these parameters are then calculated using equation 8.2. Observations that are employed in the notional calibration process must be featured in the PEST control file that is provided to PESTPP-OPT so that it can calculate the terms of this equation. However, in calculating posterior parameter and model output uncertainties, PESTPP-OPT takes no notice of the values of observations that must be supplied in the “observation data” section of the PEST control file, for these do not appear in equations 8.1 to 8.3; only sensitivities are featured in these equations. The same applies to parameters; hence their values do not need to change in implementing the notional calibration exercise that is embodied in these equations.

The weights assigned to observations that are cited in the “observation data” section of the PEST control are important. These are used in calculating the C(ε) matrix that appears in equations 8.1 and 8.2. PESTPP-OPT assumes that each such weight is equal to the inverse of the standard deviation of noise associated with the corresponding observation. Hence each weight is squared, inverted, and then assigned to the appropriate diagonal element of C(ε) in these equations. In many instances, the weights that are associated with observations in a PESTPP-OPT control file may therefore be different from those that were used in a preceding model calibration process in which parameters were actually adjusted. Utilities such as PWTADJ2 from the PEST suite can be used to adjust calibration weights so that their magnitudes are commensurate with the level of model-to-measurement fit attained through the calibration process. A good rule of thumb is that weights should be such that the (measurement) objective function attained through the calibration process is roughly equal to the number of non-zero weighted observations featured in that process (collectively or on a group-by-group basis). To remove an observation from the notional calibration process, set its weight to zero.

In some optimisation contexts, it may be desirable to set all observation weights to zero. The notional calibration exercise through which a posterior covariance matrix is calculated from a prior covariance matrix is then foregone. In this case, PESTPP-OPT uses the prior covariance matrix to calculate the uncertainties associated with model outputs to which constraints are applied. (This covariance matrix is supplied to PESTPP-OPT in the manner described below.) Alternatively, if all weights are set to zero, a user may provide PESTPP-OPT with a self-calculated posterior parameter covariance matrix in place of the prior parameter covariance matrix for use in calculating parameter and model output uncertainty. For reasons which will be discussed below, this strategy may enhance the efficiency of PESTPP-OPT usage.

### <a id='s12-2-6' />8.2.6 Regularisation 

It is recommended practice when calibrating a model to include Tikhonov regularisation in the inversion process (often through a suite of prior information equations). Tikhonov regularisation expresses expert knowledge as it pertains to parameters. When using PESTPP-OPT, this same expert knowledge is expressed through the prior covariance matrix featured in equations 8.1 and 8.2. All regularisation that was employed in a previous calibration exercise should be removed from a PEST control file before using PESTPP-OPT.

### <a id='s12-2-7' />8.2.7 Prior Covariance Matrix

A prior covariance matrix can be supplied to PESTPP-OPT using the PEST++ *parcov* control variable; this variable is also used by PESTPP-GLM and PESTPP-IES. The name of a covariance matrix file (with extension *.cov*), parameter uncertainty file (with extension *.unc*), or binary file containing a covariance matrix (with extension *.jco* or *.jcb*) can be supplied as the value of this keyword. (See appendix B of this manual for specifications of these file types.) Variances and covariances featured in this file must pertain to the logs (to base 10) of parameters that are declared as log-transformed in the PEST control file. There is no need to feature any decision variables in this file, as these do not appear in equations 8.1 and 8.2. The user is reminded that parameter covariance matrices can be calculated using PyEMU, as well as the PPCOV, PPCOV3D, PPCOV_SVA and PPCOV3D_SVA utilities available from the PEST Groundwater Data Utilities suite.

If a covariance matrix is not supplied, then PESTPP-OPT calculates a prior covariance matrix itself. In doing so, it assumes that parameters are statistically independent, and that the difference between the upper and lower bounds of a parameter (with log transformation taken into account) is equal to 4 standard deviations of its prior probability distribution. (An alternative number of standard deviations can be provided through the *par_sigma_range* control variable.)

### <a id='s12-2-8' />8.2.8 Risk

Using the *opt_risk* control variable, a user specifies his/her disposition with respect to risk. The setting of this variable determines the value of δ*o* discussed in section 8.1. This is the value that is added/subtracted to/from a model output before a constraint is applied to that output.

The value supplied for *opt_risk* should be greater than zero and less than one. If the value supplied for *opt_risk* is 0.5, then operation of PESTPP-OPT is risk neutral. In this case δ*o* is zero. Under these circumstances PESTPP-OPT does not calculate model output uncertainty at all. It therefore does not need to read (or calculate for itself) a prior parameter covariance matrix. Also, it does not need to read (or calculate for itself) derivatives of model outputs with respect to model parameters which are not decision-variables.

An *opt_risk* setting of greater than 0.5 indicates risk aversion. For “less than” constraints (i.e., constraints for which a system state or flux must be less than a certain value), δ*o* is added to the model-calculated system state or flux (i.e., *o*) so that the constraint is applied to *o* + δ*o*. The opposite applies for “greater than” constraints. Suppose, for example, that *opt_risk* is supplied as 0.95. Then, for a “less than” constraint, δ*o* is calculated to be such that there is a 95% chance that the real system state or flux is less than *o* + δ*o*. Similarly, for a “greater than” constraint, δ*o* is calculated to be such that there is a 95% chance that the real system state or flux is greater than *o* – δ*o*. In both of these cases *o* is the value that the model calculates for this quantity based on the current values of decision variables.

A setting for *opt_risk* that is less than 0.5 indicates risk tolerance. For “less than” constraints, the constraint is applied to *o* - δ*o*. The opposite applies for “greater than” constraints. Suppose that *opt_risk* is supplied as 0.05. Then, for a “less than” constraint, δ*o* is calculated to be such that there is a 5% chance that the real system state or flux corresponding to a certain set of decision variables is less than *o* - δ*o*. Similarly, for a “greater than” constraint, δ*o* is calculated to be such that there is a 5% chance that the real system state or flux corresponding to a certain set of decision variables is greater than *o* + δ*o*.

### <a id='s12-2-9' />8.2.9 Jacobian and Response Matrices

During every iteration of the constrained optimisation process, PESTPP-OPT calculates derivatives of model outputs to which constraints are applied to decision variables whose values are optimised. In accordance with the normal PEST/PEST++ protocol, control variables which govern calculation of finite-difference derivatives are read from the “parameter data” section of the PEST control file.

Unless *opt_risk* is set to 0.5, PESTPP-OPT must obtain partial derivatives which comprise the J and y vectors appearing in equations 8.1 to 8.3. The J matrix contains partial derivatives of calibration-relevant model outputs to parameters featured in the PEST control file which are not decision variables. The y vector contains partial derivatives of model outputs to which constraints are applied to these same parameters. These partial derivatives are also calculated using finite parameter differences.

Unlike derivatives of model outputs with respect to decision variables, derivatives of model outputs with respect to model parameters do not necessarily need to be re-calculated during every iteration of the PESTPP-OPT optimisation process. In fact, PESTPP-OPT can calculate values for δ*o* using a set of derivatives that are supplied externally, at the start of the optimisation process (see below). It is possible, however, that sensitivities of model outputs to parameters will change with the values of decision variables. If a user is worried about this, he/she can inform PESTPP-OPT that it should update the J matrix and y vector every now and then. The iteration update interval is set through the *opt_recalc_chance_every* control variable. This must be provided as an integer. If it is set to 1, then J and y are updated at the beginning of every iteration of the constrained optimisation process. If it is set to 2, then J and y are calculated at the beginning of the constrained optimisation process (if they are not supplied externally), and then at the beginning of every second iteration of that process. A similar protocol applies for higher values of this variable. On the other hand, if *opt_recalc_chance_every* is set to an exceedingly high value, then J and y are not updated at all. Nor, therefore, is the value for δ*o* updated for all model outputs to which chance constraints are applied.

It may be possible to avoid calculation of at least some partial derivatives through use of the *base_jacobian* control variable that is described in documentation for PESTPP-GLM (see section 6.2.6). Recall that the value of this variable is the name of a binary Jacobian matrix file (with extension *.jco* or *.jcb*). If this file provides sensitivities for all calibration-relevant model outputs with respect to all model parameters, then PESTPP-OPT does not need to undertake any model runs for calculation of J during the first iteration of the optimisation process. If it also includes sensitivities of constraint-relevant model outputs to all model parameters, then calculation of y during the first iteration of the optimisation process is also avoided. If it also includes sensitivities of constraint-relevant model outputs to all decision variables, then calculation of optimisation sensitivities during the first iteration of the optimisation process is precluded. After reading an external Jacobian matrix, PESTPP-OPT works out for itself what model runs must be undertaken during the first iteration of the optimisation process to calculate partial derivatives that are missing from this matrix.

Filling of the J matrix of equations 8.1 and 8.2 can also be avoided if weights assigned to all calibration-relevant observations in the “observation data” section of the PEST control file are set to zero, or if no calibration-relevant observations are included in this section at all. This signifies to PESTPP-OPT that the model is uncalibrated. PESTPP-OPT then uses prior parameter uncertainties, rather than posterior parameter uncertainties, for calculation of δ*o* values for constraint-relevant model outputs. Using the *parcov* control variable, a user may wish to supply a covariance matrix to PESTPP-OPT instead of letting PESTPP-OPT calculate prior parameter uncertainties itself from parameter bounds (and/or optional *standard_deviation* in external files). Under these circumstances he/she may wish to provide PESTPP-OPT with a posterior parameter covariance matrix instead of a prior covariance matrix. Because PESTPP-OPT “thinks” that this is a prior parameter covariance matrix, and because it has been informed that this matrix does not need modification in accordance with the notional calibration exercise that is embedded in equations 8.1 and 8.2, it simply uses this matrix for calculation of δ*o*; it does not expend model runs to calculate J. This strategy can speed up the optimisation process considerably, at the same time as it ensures that δ*o* is calculated using post-calibration uncertainties.

### <a id='s12-2-10' />8.2.10 Solution Convergence

Notwithstanding the nonlinear nature of most models, the constrained optimisation problem that is solved by PESTPP-OPT is formulated as a linear problem. Model nonlinearities are accommodated by solving this problem in a progressive fashion through a series of iterations in which sensitivities to decision variables are re-calculated during every iteration. This sequential linear programming (SLP) process is deemed to be complete when neither the objective function, nor any decision variable, changes by more than a certain (small) amount from one iteration to the next. This amount is supplied by the user as the value of the *opt_iter_tol* control variable. Its default value is 0.001.

As was stated above, PESTPP-OPT uses the open source CLP library supplied by the Computational Infrastructure for Operational Research (COIN-OR) project. This algorithm provides a history of the SLP solution process, with a level of detail that is set by the calling program. A PESTPP-OPT user can gain access to this history using the *opt_coin_log* control variable. This Boolean variable is *true* by default. The record is written to a file named *case.coin_log*, where *case.pst* is the PEST control file whose name is supplied on the PESTPP-OPT command line. If *opt_coin_log* is *true*, PESTPP-OPT also writes the linear program of each iteration to an MPS file named *case.N.mps*, where *N* is the iteration number.

Nonlinearities of constraint-relevant model outputs with respect to parameters which are not decision variables can be accommodated through intermittent re-calculation of J and y during the SLP process. However, it is important to keep in mind that this strategy constitutes only partial accommodation of this type of nonlinearity, as model parameters which are not decision-variables are not actually varied from iteration to iteration of the SLP process. Re-calculation of J and y accommodates only the effect that changes in the values of decision variables have on these sensitivities. It does not accommodate changes in J and y that may be incurred by variability of model parameters over ranges denoted by their posterior uncertainties. Nor does it accommodate the fact that equations 8.1 to 8.3 assume model linearity with respect to these parameters.

### <a id='s12-2-11' />8.2.11 Other Control Variables

In common with all other members of the PEST++ suite, a PEST control file used by PESTPP-OPT can include variables that govern parallel run management. See section 5.3 of this manual. Variables that pertain to parameters and observations in section 4 of this manual also, generally, apply to decision variables and constraints, respectively.

### <a id='s12-2-12' />8.2.12 Final Model Run

Once it has completed the constrained optimisation process, PESTPP-OPT undertakes one final model run in which it employs optimised values of all decision variables. The optimised values of these variables thus remain on model input files when PESTPP-OPT ceases execution; model output files reflect these inputs. The final model run can be skipped by setting *opt_skip_final* to *true*.

### <a id='s12-2-13' />8.2.13 Restarts

As presently programmed, a prematurely-terminated PESTPP-OPT run cannot be restarted. However, PESTPP-OPT does support use of the *hotstart_resfile* and *base_jacobian* control variables. Strategic use of functionality provided by these variables effectively constitutes a restart.

### <a id='s12-2-14' />8.2.14 Zero Run Solution

PESTPP-OPT offers functionality for solving the chance-constrained SLP problem without the requirement for any model runs. If a user activates the *base_jacobian*, *hotstart_resfile* and *opt_skip_final* options while setting the NOPTMAX control variable to 1, then PESTPP-OPT will not undertake any model runs at all. Instead, it will solve the chance-constrained linear programming problem specified in the control file, report optimal decision variable values and the final objective function, and then cease execution. This can be a useful strategy for exploring the implications of changing decision variable bounds, constraints, risk and/or any of the factors affecting chance constraints. The latter can include prior parameter uncertainties, and the number of observations (and their weights) used to condition parameters.

## <a id='s12-3' />8.3 PESTPP-OPT Output Files

Files recorded by PESTPP-OPT are listed in the following table. The contents of this table are based on the assumption that the PEST control file on which constrained optimisation is based is named *case.pst*.

| File               | Contents                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           |
|------------------------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *case.rec*             | The run record file. This file begins by echoing information provided in the PEST control file. It then records the history of the constrained optimisation process undertaken by PESTPP-OPT. Optimisation results are recorded at the end of this file.                                                                                                                                                                                                                                                               |
| *case.par*             | A parameter value file. This file records best parameters that have been calculated up to any stage in the constrained optimisation process. Only the values of parameters which are identified as decision variables change from iteration to iteration.                                                                                                                                                                                                                                                    |
| *case.N.par*           | A parameter value file listing parameters calculated at the end of iteration *N* of the constrained optimisation process.                                                                                                                                                                                                                                                                                                                                                                                              |
| *case.res*             | A residuals file, recorded at the end of the PESTPP-OPT constrained optimisation process. This is identical to the file of the same named recorded by PESTPP-GLM at the end of an inversion process. Calibration-pertinent model outputs do not change from the beginning to the end of the constrained optimisation process, as parameters that are not decision variables are not altered by PESTPP-OPT. However, model outputs to which constraints are applied change as decision variables are updated. |
| *case.N.jcb.rei*       | A residuals file calculated using the values for decision variables used when evaluating the response/Jacobian matrix at the start of iteration N.                                                                                                                                                                                                                                                                                                                                                                     |
| *case.N.sim.rei*       | A residuals file containing the modelled constraint values calculated using the optimal decision variables at the end of iteration N. Not written if solution is infeasible.                                                                                                                                                                                                                                                                                                                                           |
| *case.N.est.rei*       | A residuals file containing the estimated constraint (from the linear program) using the optimal decision variables at the end of iteration N . Not written if solution is infeasible.                                                                                                                                                                                                                                                                                                                                 |
| *case.N.sim+chance.rei*  | A residuals file containing the modelled constraint values plus the chance constraint offset values at the end of iteration N. Only written if chance constraints are used. Not written if solution is infeasible.                                                                                                                                                                                                                                                                                             |
| *case.N.est+chance.rei*  | A residuals file containing estimated constraint values plus the chance constraint offset values at the end of iteration N. Only written if chance constraints are used. Not written if solution is infeasible.                                                                                                                                                                                                                                                                                            |
| *case.N.jcb* | The response matrix calculated during iteration N. |
| *case.N.jcb+chance.rei* | As *case.N.jcb.rei*, with the chance constraint offset values added to the modelled constraint values. Only written if chance constraints are used. |
| *case.slp.iobj.csv* | The objective function value at the end of each SLP iteration. |
| *case.N.mps* | The linear program solved in iteration N, in MPS format. Only written if *opt_coin_log* is *true*. |
| *case.log*             | Performance log. This file is similar to those recorded by other members of the PEST++ suite. It records the times at which PESTPP-OPT began and ended various processing tasks.                                                                                                                                                                                                                                                                                                                                       |
| *case.coin_log*        | Log of operations performed by the public domain SLP optimisation algorithm.                                                                                                                                                                                                                                                                                                                                                                                                                                           |
| *case.rmr*             | Parallel run management record file. This is recorded if PESTPP-OPT undertakes model runs in parallel.                                                                                                                                                                                                                                                                                                                                                                                                                 |
| *case.rnj*             | A binary file used for run management.                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 |
| *case.N.par_stack.csv* | Optional parameter stack saved each iteration                                                                                                                                                                                                                                                                                                                                                                                                                                                                          |
| *case.N.obs_stack.csv* | Optional observation stack saved each iteration                                                                                                                                                                                                                                                                                                                                                                                                                                                                        |
| *case.rnf*             | Binary file containing parameter values of permanently failed model runs. See section 5.4.1.                                                                                                                                                                                                                                                                                                                                                                                                                           |

Table 8.1. PESTPP-OPT output files. It is assumed that the name of the PEST control file is *case.pst*.

## <a id='s12-4' />8.4 Summary of Control Variables

Table 8.2 tabulates PEST++ control variables used by PESTPP-OPT. All are optional. Defaults are in parentheses after the variable name. Variables discussed in section 5.3.5 that control parallel run management are not listed in this table. Additionally, PESTPP-GLM variables controlling how parameters (decision-variables in this context) and their associated groups are handled apply here. These include starting values (PARVAL1) and the upper and lower bounds (PARUBND and PARLBND). 

Special consideration should be given to the DERINC parameter group value. The default for PESTPP-GLM is typically 0.01. This means, for calculating derivatives entries in the Jacobian matrix, each parameter is perturbed by 1% of its initial value. For decision variables in PESTPP-OPT, however, a more appropriate value for DERINC is often 0.1 or higher. For entries in the response matrix (computationally analagous to the Jacobian matrix) to be meaningful, a larger perturbation is often required to ensure that responses are meaningful and not simply variability within machine precision. 

| Variable                    | Type | Role                                                                                                                                                                                                                                                                                                                                                                                                                                                      |
|---------------------------------|----------|---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *base_jacobian*               | text     | Provide the name of a Jacobian matrix file (with extension *.jco* or *.jcb*). Sensitivities read from this file are used for the first iteration of the constrained optimisation process.                                                                                                                                                                                                                                                                     |
| *enforce_tied_bounds(false)*    | Boolean  | Flag to enforce parameter bounds on any tied parameters                                                                                                                                                                                                                                                                                                                                                                                                       |
| *hotstart_resfile*            | text     | The name of a residuals file produced by PESTPP-GLM or PESTPP-OPT. PESTPP-OPT assumes that model output values contained in this file correspond to the values of parameters (including decision variables) listed in the PEST control file. Hence it does not carry out the initial model run.                                                                                                                                                               |
| *opt_chance_schedule*         | text     | A two-column ASCII file of SLP iteration numbers and Boolean flags that sets the iterations in which chances are re-evaluated. Iterations not listed follow *opt_recalc_chance_every*. Chances are always evaluated in the first iteration.                                                                                                                        |
| *opt_chance_share_dv_weight(0.5)* | real | PESTPP-MOU only, with *opt_chance_points(all)*. A number between 0.0 and 1.0 that sets how members that were not in the last stack evaluation pick the stacked members whose stacks they share. Nearness is a blend of nearness in decision variable space (each decision variable scaled by its bound range) and nearness in simulated constraint/objective space (each scaled by its stack standard deviation). This value is the weight on the decision variable part; 1.0 uses decision variables only, 0.0 uses simulated constraints/objectives only. |
| *opt_chance_share_size_weight(0.0)* | real | PESTPP-MOU only, with *opt_chance_points(all)*. A number between 0.0 and 1.0 that mixes stack size into how members that were not in the last stack evaluation pick the stacked members whose stacks they share. Stacks can differ in size, for example when stack runs fail, and a small stack gives a rougher risk-based value than a large one. The size part is 1 minus (stack size divided by the largest stack size), and the score used to pick the five nearest is (1 - this value) times the blended distance plus this value times the size part. The default of 0.0 does not use stack size. |
| *opt_num_chance_points* | integer or text | PESTPP-MOU only, with *opt_chance_points(all)* or *opt_chance_points(pareto)*; not used with *opt_chance_points(single)*. The largest number of population individuals that the stack is run at each time chances are evaluated, with every other individual sharing those stacks. It is either a single number, used for every generation, or the name of a two-column ASCII file of generation numbers and numbers of individuals; a generation that is not listed uses the number of the last generation listed before it. With *all*, the individuals are picked to fill decision variable space; if this is not set (or is 0) the stack is run at every individual. With *pareto*, they are picked from the pareto sort; if this is not set (or is 0), 5 are used. A number as large as the population runs the stack at every individual that does not already have one. A stack is never run twice at the same individual. |
| *opt_coin_log(true)*            | Boolean  | Flag to record solution information from the optimisation library in *case.coin_log* and to write the linear program of each iteration to an MPS file.                                                                                                                                                                                                                                                                                                                                                                        |
| *opt_constraint_groups*       | text     | Comma- delimited string identifying which observation and prior information groups are to be treated as constraints. Group names for "less than" constraints must start with "l\_" or “less\_”; group names for "greater than" constraints must start with "g\_" or “greater\_”. If this control variable is omitted, all observation and prior information groups that meet these naming conventions are treated as constraints.                             |
| *opt_dec_var_groups*          | text     | Comma-delimited string identifying which parameter groups are to be treated as decision variables. If not supplied, all adjustable parameters are treated as decision variables.                                                                                                                                                                                                                                                                              |
| *opt_direction(min)*            | text     | Either "min" or "max". “min” specifies that the objective function be minimised, while “max” specifies that it be maximised.                                                                                                                                                                                                                                                                                                                                  |
| *opt_ext_var_groups* | text     | Comma-delimited string identifying which parameter groups are to be treated as "external" decision variables, that is decision variables that do not influence model outputs and that therefore do not require a finite-difference run of the model to fill the pertinent column of the response matrix.                                                                                                                                                      |
| *opt_include_bnd_pi(true)*      | Boolean  | Augment the prior information constraints with a pair of constraints per decision variable holding it within its bounds. This is what keeps the linear program from being unbounded, so it should only be set to *false* when the bounds are enforced some other way. |
| *opt_iter_derinc_fac(1.0)*      | real     | Factor by which the DERINC of every decision variable is multiplied after the first SLP iteration, so that response-matrix increments can be tightened as the solution is approached. Must be greater than 0.0 and no greater than 1.0. A value of 1.0 leaves DERINC unchanged. |
| *opt_iter_tol(0.001)*          | real     | Solution closure criterion applied to objective function and decision variables.                                                                                                                                                                                                                                                                                                                                                                              |
| *opt_obj_func*                | text     | String identifying the prior information equation or two-column ASCII file that contains coefficients used in formulation of the objective function (see equation 8.4). If this control variable is not supplied, then each decision variable is given a coefficient of 1.0 in formulation of the objective function.                                                                                                                                         |
| *opt_obs_stack*               | text     | File containing an observation stack. The file extension sets the format: CSV (*.csv*) or binary (*.jcb*, *.jco* or *.bin*). Supplying this file avoids evaluating the stack in the first iteration, and possibly in subsequent iterations depending on the value of *opt_recalc_chance_every*. A nested observation stack recorded by an earlier PESTPP-MOU run can be supplied, together with *opt_par_stack*, to restart without repeating the stack runs; see section 13.2.5.                                                                                                                                                                              |
| *opt_par_stack*               | text     | File containing a parameter stack. The file extension sets the format: CSV (*.csv*) or binary (*.jcb*, *.jco* or *.bin*). The stack in this file must contain all adjustable parameters. A nested parameter stack recorded by an earlier PESTPP-MOU run can be supplied, together with *opt_obs_stack*, to restart without repeating the stack runs; see section 13.2.5.                                                                                                                                                                                                                                                                                    |
| *opt_recalc_chance_every(1)*    | integer  | Number of iterations of the SLP process over which chance constraints are reused. If set to 1, a calibration Jacobian matrix is calculated during every iteration if FOSM-based chance constraints are used, or the stack is re-evaluated if stack-based chance constraints are used. Also accepted as *opt_recalc_fosm_every*. |
| *opt_risk(0.5)*                 | real     | A number between 0.0 and 1.0. A value of 0.5 signifies risk neutrality. A value of 0.95 seeks a 95% risk averse application of optimisation constraints, while a value of 0.05 seeks a 5% risk tolerant application of optimisation constraints.                                                                                                                                                                                                              |
| *opt_skip_final(false)*         | Boolean  | Flag to skip the final model run.                                                                                                                                                                                                                                                                                                                                                                                                                             |
| *opt_stack_size(0)*             | integer  | Number of realisations to use in the stack. If positive, stack-based chance constraints are used. If *opt_par_stack* is not supplied, *opt_stack_size* realisations are drawn from the Prior. If *opt_par_stack* is supplied and the stack in that file is larger than *opt_stack_size*, the stack is truncated to *opt_stack_size*. For PESTPP-MOU with *opt_chance_points(all)* or *opt_chance_points(pareto)*, *opt_stack_size* can instead be the name of a two-column ASCII file of generation numbers and stack sizes; the largest size in the file is the full stack, a generation with a smaller size uses the first realizations of the full stack, and a generation that is not listed uses the size of the last generation listed before it. Every stack that is run, or read from *opt_obs_stack*, is checked for runs that sit far from the rest of the stack: for each constraint, a run more than 10 robust standard deviations (1.4826 times the median absolute deviation) from the stack median is flagged. Flagged runs are reported in a warning and listed in *case.<iter>.stack_outliers.csv*, but are still used. This applies to PESTPP-OPT, PESTPP-SQP and PESTPP-MOU.                                                                                                                          |
| *opt_std_weights(false)*        | Boolean  | Flag that identifies constraint weights as standard deviations. If set to *true*, PESTPP-OPT skips FOSM-based constraint uncertainty calculation and uses observation weights directly as standard deviations in the calculation of risk in contrast with weights used for history matching with PESTPP-GLM, PESTPP-DA, and PESTPP-IES. These standard deviations can be calculated externally via PREDUNC or pyEMU, or can be derived empirically from an ensemble. Setting this flag to true will override all other chance constraint flags and options. |
| *par_sigma_range(4.0)*          | real     | The difference between a parameter’s upper and lower bounds expressed as standard deviations.                                                                                                                                                                                                                                                                                                                                                                 |
| *parcov*                      | text     | Provide the name of a JCO, JCB, UNC or COV file from which the prior covariance matrix used in FOSM analysis is read.                                                                                                                                                                                                                                                                                                                                         |
| *random_seed(358183147)*         | unsigned integer  | Seed for the random number generator. Used for drawing the parameter stack when stack-based chance constraints are active. Also accepted as *rand_seed*. |
| *tie_by_group(false)*           | Boolean  | Flag to tie all adjustable parameters together within each parameter group. Initial parameter ratios are maintained as parameters are adjusted. Parameters that are designated as already tied, or that have parameters tied to them, are not affected.                                                                                                                                                                                                       |
| *enforce_tied_bounds(false)*    | Boolean  | Flag to enforce parameter bounds on any tied parameters                                                                                                                                                                                                                                                                                                                                                                                                       |
| *opt_stack_size(0)*             | integer  | Number of realizations to use in the stack. If positive, stack-based chance constraints are used. If *opt_par_stack* is not supplied, *opt_stack_size* realizations are drawn from the Prior. If *opt_par_stack* is supplied and the stack in that file is larger than *opt_stack_size*, the stack is truncated to *opt_stack_size*. For PESTPP-MOU with *opt_chance_points(all)* or *opt_chance_points(pareto)*, *opt_stack_size* can instead be the name of a two-column ASCII file of generation numbers and stack sizes; the largest size in the file is the full stack, a generation with a smaller size uses the first realizations of the full stack, and a generation that is not listed uses the size of the last generation listed before it. Every stack that is run, or read from *opt_obs_stack*, is checked for runs that sit far from the rest of the stack: for each constraint, a run more than 10 robust standard deviations (1.4826 times the median absolute deviation) from the stack median is flagged. Flagged runs are warned about and listed in *case.<iter>.stack_outliers.csv* but are still used. This applies to PESTPP-OPT, PESTPP-SQP and PESTPP-MOU.                                                                                                                          |
| *opt_par_stack()*               | string   | File containing a parameter stack. The file extension sets the format: CSV (*.csv*) or binary (*.jcb*, *.jco* or *.bin*). The stack in this file must contain all adjustable parameters. A nested parameter stack recorded by an earlier PESTPP-MOU run can be supplied, together with *opt_obs_stack*, to restart without repeating the stack runs; see section 13.2.5.                                                                                                                                                                                                                                                                                    |
| *opt_obs_stack()*               | string   | File containing an observation stack. The file extension sets the format: CSV (*.csv*) or binary (*.jcb*, *.jco* or *.bin*). Supplying this file will forego evaluating the stack for the first iteration and possibly subsequent iterations depending on the value of *opt_recalc_chance_every*. A nested observation stack recorded by an earlier PESTPP-MOU run can be supplied, together with *opt_par_stack*, to restart without repeating the stack runs; see section 13.2.5.                                                                                                                                                                              |
| *opt_chance_share_dv_weight(0.5)* | real   | PESTPP-MOU only, with *opt_chance_points(all)*. A number between 0.0 and 1.0 that sets how members that were not in the last stack evaluation pick the stacked members whose stacks they share. Nearness is a blend of nearness in decision variable space (each decision variable scaled by its bound range) and nearness in simulated constraint/objective space (each scaled by its stack standard deviation). This value is the weight on the decision variable part; 1.0 uses decision variables only, 0.0 uses simulated constraints/objectives only. |
| *opt_chance_share_size_weight(0.0)* | real   | PESTPP-MOU only, with *opt_chance_points(all)*. A number between 0.0 and 1.0 that mixes stack size into how members that were not in the last stack evaluation pick the stacked members whose stacks they share. Stacks can differ in size, for example when stack runs fail, and a small stack gives a rougher risk-based value than a large one. The size part is 1 minus (stack size divided by the largest stack size), and the score used to pick the five nearest is (1 - this value) times the blended distance plus this value times the size part. The default of 0.0 does not use stack size. |
| *opt_num_chance_points* | integer or text | PESTPP-MOU only, with *opt_chance_points(all)* or *opt_chance_points(pareto)*; not used with *opt_chance_points(single)*. The largest number of population individuals that the stack is run at each time chances are evaluated, with every other individual sharing those stacks. It is either a single number, used for every generation, or the name of a two-column ASCII file of generation numbers and numbers of individuals; a generation that is not listed uses the number of the last generation listed before it. With *all*, the individuals are picked to fill decision variable space; if this is not set (or is 0) the stack is run at every individual. With *pareto*, they are picked from the pareto sort; if this is not set (or is 0), 5 are used. A number as large as the population runs the stack at every individual that does not already have one. A stack is never run twice at the same individual. |
| *opt_include_bnd_pi(true)*      | boolean  | Augment the prior information constraints with a pair of constraints per decision variable holding it within its bounds. This is what keeps the linear program from being unbounded, so it should only be set false when the bounds are enforced some other way. Default is true. |
| *opt_iter_derinc_fac(1.0)*      | real     | Factor by which the DERINC of every decision variable is multiplied after the first SLP iteration, so that response-matrix increments can be tightened as the solution is approached. Must be greater than 0.0 and no greater than 1.0. Default is 1.0, which leaves DERINC alone. |
| *random_seed(358183147)*         | unsigned integer  | Seed for the random number generator. Used for drawing the parameter stack when stack-based chance constraints are active. Also accepted as *rand_seed*. |

Table 8.2. PESTPP-OPT control variables. Parallel run management variables can be supplied in addition to these. See section 5.3.5.

# <a id='s13' />9. PESTPP-IES

## <a id='s13-1' />9.1 Introduction

### <a id='s13-1-1' />9.1.1 Publications

The theory and mechanics of PESTPP-IES are described by White (2018), together with an example of its use. Chen and Oliver (2013) describe in detail the theory on which the iterative ensemble smoother methodology implemented by PESTPP-IES rests; they also provide deployment examples. A graphical and mathematical overview is also presented in Fienen et al (2025).

### <a id='s13-1-2' />9.1.2 Overview

Predictions made by environmental models are accompanied by uncertainty. This applies particularly to models of fluid flow and mass transport through the subsurface, where hydraulic properties and system stresses are often only poorly known. Where models are used to support management decisions, the uncertainties associated with their predictions should be quantified. Unless this is done, it is not possible to assess the range of possible outcomes of a particular management action. Without knowledge of the risks associated with an envisioned management strategy, the basis for a decision to adopt it is flawed.

Model predictive uncertainty can arise from many sources. These include the conceptual basis of the model itself. In the present discussion, we ignore this. We assume that model predictive uncertainty can be explored by sampling the probability distribution of its parameters, so that model predictive uncertainty arises only from model parameter uncertainty (where the definition of parameters includes specification of system stresses).

Theoretically, model parameter uncertainty can be quantified using Bayes equation. In its simplest form, this can be expressed as follows.

*P*(k\|h) = *P*(h\|k)*P*(k) (9.1)

In equation 9.1 model parameters comprise elements of the vector k. Meanwhile calibration data comprise elements of the vector h. The symbol *P*() signifies a probability distribution. *P*(k) is known as the prior parameter probability distribution. This expresses pre-calibration parameter uncertainty. That is, it expresses the uncertainties in parameters that accompany expert knowledge of their values, supplemented by direct measurements of system properties at a number of discrete points in space and/or time. *P*(h\|k) is known as the “likelihood function”. This increases with goodness of fit between model outputs and members of the calibration dataset. It thus acts as a kind of “filter” on the prior probability distribution whereby only those parameters that allow the model to fit the calibration dataset are transferred to the left side of equation 9.1 where *P*(k\|h) represents the posterior parameter probability distribution, that is, the probability distribution of k conditioned by h.

Where models are used to support environmental decision-making, it is normally the posterior parameter probability distribution that is of most interest. This is because most environmental models are deployed in contexts where there is at least some data available for history-matching. Unfortunately, it is rarely possible to describe the posterior parameter probability distribution using a mathematical formula. Hence it must be inferred by sampling it. When the model is then used to make a prediction, that prediction is made using all of these samples. The posterior probability density function of the prediction is thereby sampled as well.

PESTPP-IES calculates samples of the posterior parameter probability distribution. It is not the only numerical methodology that provides this service. However, it has properties which allow it to serve this purpose well in many modelling contexts. Unlike FOSM methods (such as those implemented by PESTPP-GLM, PyEMU and programs of the PEST PREDUNC suite), PESTPP-IES’s sampling of the posterior parameter probability distribution is not compromised by an assumption of model linearity. At the same time, where parameter numbers are moderate to high, the numerical burden incurred by use of PESTPP-IES is far smaller than that of popular Bayesian sampling methodologies such as Markov chain Monte Carlo.

The numerical algorithm that is implemented by PESTPP-IES is referred to as an “iterative ensemble smoother”. The job of an ensemble smoother is to assimilate data in a “batch” sense. (This contrasts with recursive data assimilation, as implemented by the familiar ensemble Kalman filter.) For PESTPP-IES these data comprise a calibration dataset. PESTPP-IES implements an approximate form of Bayes equation wherein efficiencies are gained by combining Bayesian methods with subspace methods. These efficiencies greatly reduce the computational burden of giving effect to Bayesian principles, especially where parameter numbers are high. In fact, beyond a certain threshold set by the information content of measurements comprising a calibration dataset, its numerical burden is almost insensitive to the number of parameters that are employed by a model. This number can thus rise to the hundreds of thousands, or even millions, with little extra computational cost. Hence hydraulic property heterogeneity can be represented at the grid-cell level in a groundwater or subsurface reservoir model.

A PESTPP-IES user commences the model parameterisation process with a suite of random parameter fields sampled from the prior parameter probability distribution. These can be generated internally by PESTPP-IES as it begins execution; if parameters exhibit prior spatial correlation this can be expressed using the *parcov* control variable, or, if no prior parameter correlation is expected, PESTPP-IES can generate the prior parameter covariance matrix on-the-fly from the parameter bounds, or, optionally, from external parameter data files with a *standard_deviation* column. Alternatively, PESTPP-IES can read random parameter fields that the user has generated. Where parameters are based on pilot points, the PEST RANDPAR3 utility can be used to generate initial parameter fields; PyEMU provides similar functionality. Parameter fields expressing cell-by-cell heterogeneity may be generated with the help of geostatistical software such as SGEMS (Remy et al, 2011). In accordance with normal PEST and PEST++ protocols, all parameters must be given a name, regardless of their number; these names must be recorded in the “parameter data” section of a PEST control file, and in template files that are cited in the PEST control file.

The suite of initial parameter fields comprises an “ensemble”. In general, the greater the number of parameter fields that comprise this ensemble, the better the history-matching performance of PESTPP-IES. In practice however, the number of realisations is limited by computing resources. A good rule of thumb is to ensure that the number of parameter fields comprising the ensemble exceeds the dimensionality of the solution space of the inverse problem that is posed by the history-matching process. This ensures that the iterative ensemble smoother has access to the directions in parameter space that it requires in order to provide a good fit with the calibration dataset. Normally, this number can only be guessed. However, if a Jacobian matrix is available, the SUPCALC utility from the PEST suite, or functionality available through PyEMU, can be used to assess solution space dimensionality.

Through a series of successive iterations, PESTPP-IES modifies parameter realisations comprising the ensemble such that they all conform with calibration constraints. That is, it adjusts each member of the ensemble such that, when the model is run using each of them, model-to-measurement misfit is good enough for the model to be considered as “calibrated”. The outcome of this multiple parameter field adjustment process is thus an ensemble of parameter fields which can be considered to be samples of the posterior parameter probability distribution.

It is apparent that use of PESTPP-IES constitutes a significant departure from the “calibrate first and do uncertainty analysis later” approach that underpins much environmental model history-matching. PESTPP-IES does not seek a parameter field that is deemed to “calibrate” a model. Instead, it seeks a suite of parameter fields which collectively express posterior parameter uncertainty. As will be discussed below, the numerical cost of obtaining this suite is often low compared with that required to obtain a single “calibrated” parameter field of post-calibration minimum error variance, particularly where parameter numbers are high (which is often required to avoid underestimation of predictive uncertainty).

### <a id='s13-1-3' />9.1.3 Ensemble Kalman Filters and Ensemble Smoothers

The Kalman filter is widely used in time series processing and in engineering control. It constitutes an efficient means of processing noisy measurements in order to provide increasingly better estimates of system state, and of parameters that govern processes which determine system state.

Typically, when deployed to process environmental data, the Kalman filter is used in conjunction with an environmental model that calculates a series of new system states over a series of successive time steps; this process is referred to as “recursive data assimilation”. The calculated state at any time step depends on the previous state of the system, and on the properties of the system, as embodied in model parameters. Model-calculated quantities that are dependent on system state are then compared with corresponding real world measurements; the latter are invariably accompanied by noise. The Kalman filter then corrects the model-represented system state, as well as the parameters that were used in its calculation. The corrected system state and updated parameters are then used as a basis for calculation of the next system state, where the process is repeated.

The mathematics through which corrections to system states and parameters are computed from field measurements is very similar to that employed for parameter estimation. See section 6.2.1. However, alternative forms of these equations are employed. These are better equipped to deal with the large number of system states and parameters which must be adjusted on the basis of information gleaned from what is often a parsimonious measurement dataset.

Sensitivity matrices replace nonlinear model operators in determining adjustments that the Kalman filter must make to parameters and system states. In many Kalman filter applications these are calculated analytically or using relatively fast adjoint methods. Where parameter ensembles are employed, however, these are calculated from parameter-to-model-output covariances computed by running the model once for each parameter realisation comprising the total ensemble. Sensitivities are recalculated during every time step.

While the mathematical underpinnings of the iterative ensemble smoother are similar to those of the Kalman filter, the focus of the smoother is on the estimation of parameters rather than on the simultaneous estimation of parameters and updated system states. Furthermore, while the Kalman filter seeks to recursively estimate states and/or parameters, assimilating information one step at a time, the ensemble smoother works in “batch” mode, running the model over the entirety of its simulation time (in the same way that PEST and PESTPP-GLM do). Moreover, its formulation of the inverse problem allows estimation of a virtually unlimited set of parameters, provided the matrices that are required for this estimation can be quickly filled. This is possible (though approximate) if they are calculated using an ensemble.

The equations which are used by the ensemble smoother are rooted in Bayesian theory. An outcome of their use is a characterisation of post-calibration parameter uncertainty. However, where a model is highly nonlinear, this characterisation may be flawed because its Bayes-theorem-derived parameter adjustment equations assume model linearity. Hence samples of the posterior parameter probability distribution that is characterised using sensitivities calculated on the basis of an initial ensemble may not provide acceptable fits with the calibration dataset when used by the model.

This situation can be remedied by solving the ensemble smoother equations iteratively, while using them to evolve the individual parameter fields comprising the ensemble. In implementing this process, parameter field ensembles actually play a number of important roles. Their initial task is to sample the prior parameter probability distribution. The ensemble smoother then adjusts each member of the ensemble individually until it constitutes an approximation to a sample of the posterior parameter probability distribution. At the same time, the ensemble of evolving, random parameter fields is used repeatedly by the smoother to estimate sensitivities (i.e., partial derivatives) that are then used to further adjust individual members of the ensemble so that they provide a better fit with the calibration dataset.

It is apparent from the above brief description that, unlike PESTPP-GLM and PEST, PESTPP-IES does not calculate derivatives using finite parameter differences. Instead, by running the model using each member of the parameter ensemble, it calculates approximate partial derivatives from cross-covariances between parameter values and model outputs that are calculated using members of the ensemble. The same model runs that are used to test the efficacy of upgrades to ensemble members are used to calculate an approximate set of sensitivities which then form the basis for the next parameter ensemble upgrade.

PESTPP-IES includes two solution techniques: the standard Kalman update (Evensen, 2003) (including the iterative Multiple Data Assimilation scheme of Emerick and Reynolds (2013)) and the ensemble form of the Gauss-Levenberg-Marquardt equation (Chen and Oliver, 2013). These techniques differ in how they calculate parameter updates. By default, the GLM form of Chen and Oliver (2013) is used. Conceptually, if the model is a perfect simulator of the natural system and linear, then the standard Kalman update is optimal in that it is a linearised Bayesian update. However, natural system models are rarely perfect representations, and rarely linear. In this situation, iteration is needed to resolve nonlinearity. The MDA scheme of Emerick and Reynolds (2013) uses a series of covariance inflation factors whose inverses sum to 1, so that the cumulative effect of the assimilation iterations is theoretically the same as the standard Kalman update. The GLM iterative ensemble smoother update scheme of Chen and Oliver takes a different approach by using the GLM trust region formulation that penalises parameter changes so that it too can be derived from a linear Bayesian formulation. Some preliminary testing indicates that the GLM IES solution has stronger capabilities to resolve nonlinearities but both the MDA and GLM solution schemes are widely cited in the literature.

### <a id='s13-1-4' />9.1.4 Some Repercussions of Using Ensembles

The most obvious advantage of using ensembles is their ability to sample the posterior parameter probability distribution. This is critical to a model’s support for environmental decision-making.

There are a number of numerical advantages as well. While partial derivatives calculated using model runs based on random parameters are only approximate, they are often good enough to support a parameter ensemble adjustment process that achieves a good fit between model outcomes and field measurements. Furthermore, because the number of parameter fields that comprise an ensemble need only be as great as the dimensionality of the inverse problem solution space, the number of model runs required to obtain a usable Jacobian matrix to serve as the Z matrix in equations similar to 6.3 can be far fewer than the number of parameters that actually feature in the ensembles. In contrast, when using finite parameter differences to fill a Jacobian matrix, the number of required model runs is equal to the number of parameters.

Another advantage that accrues from use of a randomised Jacobian matrix in place of a finite-difference Jacobian matrix is that the Jacobian-filling process does not require that model outputs have the same numerical precision as that which is required for calculation of derivatives through finite differences. It may therefore be possible to loosen numerical solver convergence settings employed by the model; model run times may fall as a consequence. In addition to this, the chance of being trapped in a local objective function minimum is lowered as partial derivatives that are approximated using an ensemble are at least partially informed by broad scale parameter gradients in addition to local parameter gradients.

The use of an ensemble to calculate partial parameter derivatives does not come without a cost however. Because partial derivatives are approximate, it may not always be possible to achieve as good a fit with the calibration dataset for some or all members of an ensemble as that which can be achieved through adjustment of a single parameter field using partial derivatives calculated through finite parameter differences. Another problem is that even though the number of ensemble members may exceed the dimensionality of the inverse problem solution space, this does not forestall inadvertent entrainment of null space parameter components during the parameter adjustment process. This may introduce bias to some ensemble members. Both of these problems can be reduced by increasing the number of parameter fields that comprise the ensemble. This comes at a numerical cost. (These problems can also be addressed through “localisation”, a process that is described below.)

Another issue associated with the use of random parameter fields is that of model stability. If the model (or models) that is run by PESTPP-IES experiences numerical difficulties when provided with some parameter sets, then use of an ensemble of random parameter fields is likely to trigger occasional model run failures, or occasional simulations whose run times are excessively long. As will be discussed below, PESTPP-IES includes functionality to accommodate this problem.

### <a id='s13-1-5' />9.1.5 Iterations

The parameter adjustment algorithm that is implemented by PESTPP-IES is referred to as an “iterative ensemble smoother”. This reflects the fact that the process through which a prior ensemble becomes a posterior ensemble requires a number of iterations of parameter field adjustment, these iterations being necessary to deal with nonlinearity of the parameter-to-model output relationship. During each of these iterations, a new approximation to the Jacobian matrix is calculated based on the latest ensemble. Upgrades to parameter sets are then calculated using this matrix. The process is then repeated.

An important prerequisite to success of the parameter upgrade process is use of an appropriately valued Marquardt lambda. The Marquardt lambda plays the same role in ensemble parameter field adjustment as it does in single parameter field adjustment such as that undertaken by PESTPP-GLM and PEST. A high value of lambda results in calculation of a damped (i.e., shortened) parameter upgrade vector that is aligned with the gradient of the objective function. This promulgates rapid improvement in the objective function where the latter is far above its minimum. A low value of lambda promulgates better navigation of an objective function surface in which the minimum lies at the bottom of a narrow valley, the existence of which is an outcome of a high degree of post-calibration parameter correlation. Ideally the Marquardt lambda should fall from a high value to a low value as the iterative parameter adjustment process progresses. Like PEST and PESTPP-GLM, PESTPP-IES employs a trial-and-error procedure to find the best value of the Marquardt lambda to employ at any iteration of the ensemble-based inversion process. However, numerical efficiency precludes testing of multiple lambdas when adjusting each parameter field in the entire ensemble, as this would incur an unduly large computation burden. Instead, lambda values are tested using only a few parameter fields. Once the best lambda is identified through this process, the remaining members of the ensemble are adjusted using this lambda. As was stated above, these same runs that are used for testing parameter upgrades are also used for calculation of a new Jacobian matrix.

### <a id='s13-1-6' />9.1.6 Measurement Noise

Variability between parameter fields that sample the posterior parameter probability distribution (and hence quantify the uncertainty of this distribution) arises from three sources. The first is prior parameter uncertainty. The second is a lack of information in the calibration dataset by which to reduce this uncertainty. The third arises from the fact that the calibration dataset is contaminated by measurement noise.

Presumably, the real-world calibration dataset is accompanied by one realisation of measurement noise. Another set of measurements (if they were available) would be accompanied by another realisation of measurement noise. Unfortunately, this alternative measurement dataset is not available. Nevertheless, realisations of measurement noise are needed if the effect of this noise on parameter uncertainty is to be taken into account. Hence, they must be manufactured as part of the ensemble smoother parameter adjustment process.

Because the ensemble smoother must employ realisations of both random parameter fields and measurement noise to explore posterior parameter (and hence predictive) uncertainty, a slightly different “calibration dataset” is used for adjustment of each random parameter field. This dataset is altered from the original calibration dataset through addition to the latter of a realisation of measurement noise. To generate these realisations, PESTPP-IES uses the weights associated with measurements listed in the “observation data” section of the PEST control file as a statistical descriptor of noise stochasticity. It assumes that the weight assigned to each observation is the inverse of the standard deviation of measurement noise associated with that observation. Alternatively, as is further discussed in section 9.2.2, a user can supply a comma-delimited file (i.e., a CSV file) or enhanced Jacobian matrix file (i.e., JCB file) containing observation realisations with noise already added according to their specifications. These can be generated using, for example, the RANDOBS utility from the PEST suite, or PyEMU.

Because of the role that weights play in the ensemble smoother parameter adjustment process, a PESTPP-IES user may need to pay more attention to weights when preparing a PEST control file for the use of PESTPP-IES than when preparing a PEST control file for the use of PESTPP-GLM or PEST. For the latter two programs, correct relativity of weights is all that matters. For PESTPP-IES the absolute values of weights are of great importance.

If weights are “correct” in an absolute sense, the objective function achieved through the calibration process should be roughly equal to the number of observations comprising the calibration dataset. This is because each weighted residual squared will, on average, be equal to 1.0. On many occasions of PESTPP-IES usage, the final objective function is not known in advance of the parameter adjustment process. Hence it must be guessed in order to support calculation of a suitable set of measurement weights. Fortunately, however, an incorrect guess rarely matters; this is especially the case where parameter uncertainty arises predominantly from lack of information in the calibration dataset, and hence is null-space dominated.

Despite the above considerations, there may be occasions when a modeller wishes to use one set of weights in the parameter adjustment process, and another set of weights for generation of observation realisations. For example, they may wish contributions to the initial objective function by different observation groups to be approximately balanced at the start of a parameter adjustment process. This may be achieved using, for example, the PWTADJ1 utility from the PEST suite or with the general adjustment options available in pyEMU, to implement a weighting strategy in the PEST++ control file which is then used in the parameter upgrade process. In parallel with this, observation ensembles may be generated using an entirely different set of weights – pyEMU offers several methods to generate measurement noise realisations and to save them to file formats that PESTPP-IES can read directly (i.e., using the *ies_observation_ensemble* control variable; see section 9.2.2).

Optionally, users can forego the use of measurement noise realisations through the *ies_no_noise* option. In this case, realisations of measurement noise are not needed and users can set the weights in the PEST control file according to the desired, subjective weighting strategy as in PEST.

Still another option to cope with the need to define weights and noise that are non-commensurate is to employ the *external* control file section format for observation data (e.g., *\* observation data external*) and in the external observation data file(s), supply the column *standard_deviation* as values of expected noise and supply the *weight* column in the external files as the values necessary to form a balanced composite objective function. In this way, PESTPP-IES will generate realisations of observation noise using the covariance matrix implied by the *standard_deviation* entries and will use the weights during the upgrade calculation process and during objective function calculations.

Given the issues that users have encountered with the way noise and weights interact, from version 5.2.10 PESTPP-IES defaults to a no-noise setting (*ies_no_noise* true) unless the user supplies a noise-specific option. These are *ies_no_noise* (with either value), *ies_observation_ensemble*, *obscov*, a *standard_deviation* column in the external observation data, or use of the MDA solver. The reset is echoed to the screen and the run record file.  



### <a id='s13-1-7' />9.1.7 Regularisation

The term “regularisation” generally describes numerical devices that are employed to achieve uniqueness of ill-posed inverse problems. Regularisation is thus fundamental to the notion of calibration. If regularisation is properly implemented, the calibrated parameter field is one of minimised error variance. In most calibration contexts, regularisation eliminates from the calibrated parameter field any heterogeneity that is not supported by direct measurements of hydraulic properties or by the calibration dataset.

In the iterative ensemble smoother process implemented by PESTPP-IES, regularisation has a related, but different purpose; it is used to constrain parameter realisations comprising an ensemble to remain as close as possible to their initial (purely stochastic) values as they are adjusted in order for model outputs calculated using these realisations to achieve a good fit with the calibration dataset. Regularisation as implemented by PESTPP-IES thus attempts to ensure that parameters comprising each realisation are changed from their initial values by the smallest amount required for model outputs to reproduce field observations “acceptably” well. PESTPP-IES supports both subspace and Tikhonov regularisation to help limit parameter changes. Use of the former is implicit in the numerical method that it employs to calculate parameter upgrades. Use of the latter is activated through use of the *ies_reg_factor* control variable; see below. Regularisation, as applied to a parameter field ensemble in this fashion, thus attempts to ensure that the ensemble retains as much of its stochastic character as possible. The resulting algorithm resembles the randomised maximum likelihood methodology described by Oliver et al (2008).

As is further discussed below, implementation of this type of regularisation can only be approximate. At the same time, its use may require more iterations of the iterative ensemble smoother process than would otherwise be required to attain a good fit with the calibration dataset. It thus carries a numerical cost.

If PESTPP-IES is provided with a PEST control file that instructs PEST to run in “regularisation” mode (through provision of a “regularisation” setting for the PESTMODE control variable), it ignores this setting. Furthermore, whether or not the PEST control file instructs PEST to run in “regularisation” mode, PESTPP-IES ignores any prior information that it finds in this file.

As with PEST(\_HP) and PESTPP-GLM, the SVD truncation controls (i.e., MAXSING and EIGTHRESH) can also be used to enforce regularisation in PESTPP-IES since these inputs control the number of singular components used in the upgrade calculation process. Setting MAXSING \< the number of realisations will result in fewer singular components being used in the upgrade process, which effectively limits the parameter adjustments. Additional regularisation can also be implemented by using large lambda values and small *lambda_scale_fac* (i.e., line search) values. The optimal regularisation strategy to use for any given PESTPP-IES analysis depends heavily on the problem, but generally, MAXSING seems to be the most effective and efficient means of controlling the level of fit.

### <a id='s13-1-8' />9.1.8 Base Realisation

Optionally (and by default), the parameter ensemble used by PESTPP-IES can include a “base realisation”. Parameter values that comprise this realisation are those which are listed in the “parameter data” section of the PEST control file which PESTPP-IES reads on commencement of execution. Ideally, this set of parameter values is that of minimum pre-calibration error variance; that is, they comprise the expected values of parameters from an expert knowledge point of view. PESTPP-IES pairs this realisation with an observation dataset that has no “manufactured” measurement noise associated with it; this dataset comprises the measurements that appear in the “observation data” section of the PEST control file. After completion of PESTPP-IES, this “base” realisation is the approximate minimum error variance parameter set and is close to the result of standard regularised least-squares parameter estimation. If a user is interested in using only one parameter set from a PESTPP-IES analysis, they should select the base realisation for additional analysis.

By monitoring the fate of the parameter set comprising this base realisation, a user can witness the effect that the ensemble smoother process has on a non-random parameter field. Any bias that is introduced to this parameter field, or any implausible heterogeneity that is introduced to this parameter field, is also presumably introduced to the other random parameter fields which comprise the ensemble. Inspection of this field can aid a modeller in assessing whether, in their opinion, the parameter field ensemble that emerges from the ensemble smoother process comprises a legitimate sample of the posterior parameter probability distribution.

### <a id='s13-1-9' />9.1.9 Parameter Transformation Status

The number of individual parameters which comprise a realisation is equal to the number of parameters that are listed in the “parameter data” section of a PEST control file. However, parameters that are fixed in the “parameter data” section of the PEST control file are never varied from their initial values. Tied parameters maintain a fixed ratio with parent parameters, this ratio being determined by values provided for respective parameters in the “parameter data” section of the PEST control file. If maintenance of this ratio takes a tied parameter beyond its bound (as provided in the PEST control file), however, then the bound is ignored, regardless of the setting of the *ies_enforce_bounds* control variable; see below. (PEST and PESTPP-GLM treat tied parameters in the same way).

Where a user provides their own parameter ensembles, there are circumstances where they may wish to provide values for fixed parameters which differ from realisation to realisation within the ensemble, and which differ from those supplied in the PEST control file. PESTPP-IES allows this. Within each member of the ensemble, PESTPP-IES maintains all fixed parameters at their initial values as it adjusts the values of all other parameters. If a user-supplied realisation omits values for fixed or tied parameters, then PESTPP-IES provides them with values from the PEST control file.

As is usual practice in the PEST++ suite, if a parameter is designated as log-transformed in the “parameter data” section of a PEST control file, then adjustments that are made to the value of the parameter are actually made to the log of the parameter’s value. This takes place behind the scenes, and is invisible to the user. Strategic log-transformation of parameters can render a nonlinear problem much more linear; this can enhance the speed with which the objective function is reduced as parameter realisations comprising an ensemble are adjusted. In fact, most parameters are better log transformed than untransformed; nevertheless, sometimes log-transformation is inappropriate, for example if a parameter can adopt both positive and negative values, or if it represents the value of a quantity whose datum is arbitrary.

### <a id='s13-1-10' />9.1.10 Inequality Observations

PESTPP-IES introduces a special observation type that is not available in PESTPP-GLM or PEST, but resembles constraints supported by PESTPP-OPT. This is the “one way observation” type, which is synonymous with the inequality constraints used in PESTPP-OPT. For observations of this type, a residual is zero unless model outputs are either greater than or less than its “measured” value; the user specifies which of these apply. This reflects the nature of some types of measurements. However, their use is broader than this. “Greater than” and “less than” observations can comprise a powerful mechanism for inserting “soft knowledge” into the history-matching process, as well as accommodating imprecise data within the data assimilation process.

If an observation belongs to an observation group whose name begins with the string “g\_” or “greater\_”, this observation is a “greater than” observation. No objective function penalty is incurred if the modelled value of the pertinent quantity is greater than its observed value as listed in the “observation data” section of the PEST control file. However, if the model-calculated value is less than the observed value, the objective function penalty is calculated in the usual manner, that is as the squared residual times the squared weight. That is, these observations are treated as quadratic penalty inequality constraints.

Similarly, if an observation belongs to an observation group whose name begins with the string “l\_” or “less\_”, then this observation is a “less than” observation. No objective function penalty is incurred if the modelled value of the pertinent quantity is less than the measured value listed in the “observation data” section of the PEST control file. However, if the model-calculated value is greater than the measured value, the objective function penalty is calculated in the usual manner, that is as the squared residual times the squared weight.

As of version 5.2.12, users can describe inequality observations with the version 2 control file by adding an optional “less_than” and/or “greater_than” column to the \* observation data section of the control file. In this use case, only observations that have a non-null/non-nan value for “lower_bound” or “upper_bound” and that have a non-zero weight are used as inequality observations. Users can supply both less_than and greater_than values for the same non-zero weighted observation, which then triggers that observation to be treated as a so-called “range observation”, employing a double-sided equality to constrain the acceptable range of that observation. This use case is synonymous with a uniform error model, in contrast to the standard Gaussian error model that is typically used. If less_than and/or greater_than are supplied for a non-zero weighted observation whose group also meets the standard inequality definitions (stated above), the observation value is used preferentially.

Observation noise is never added to inequality type observations and even if noise realisations are supplied through an external file, PESTPP-IES will ignore the noise values.

Users that wish to (very) strongly enforce inequality conditions are advised to avoid using extremely high weights for inequalities, and instead are encouraged to use the “drop_violations” functionality described later.

### <a id='s13-1-11' />9.1.11 Localisation

Calculating an empirical cross-covariance between large numbers of parameters and observations from a limited number of realisations is likely to result in spurious cross-correlations. Because of this, some parameters will be adjusted when they should not be adjusted. Furthermore, when large numbers of independent observations comprise a calibration dataset, a small ensemble size will almost certainly not provide enough degrees of freedom to reproduce these data. To combat these problems, users can employ localisation. The term “localisation” comes from ensemble Kalman filter parlance. It refers to a strategy whereby only “local” covariances inform unmeasured states in a spatially distributed filtering problem.

PESTPP-IES supports localisation through use of a localisation matrix. This matrix has rows that are observation names and/or observation group names, and columns that are parameter names and/or parameter group names. Elements of the matrix should range between 0.0 and 1.0. Figure 9.1 shows an example localisation matrix. In this example, a mixture of observation names and an observation group (“flx_river”) are used for row names while parameter group names are used for column names. Parameter groups “r1” and “w1” represent future recharge and pumping, respectively. In this example, the localisation matrix “zeros out” any spurious sensitivity between historical observations and future recharge and pumping. If a localisation matrix is specified, PESTPP-IES builds up the upgrade matrices for each lambda value sequentially by each row of the localisation matrix.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>4 5 2<br>
1.0 1.0 0.0 1.0 0.0<br>
1.0 1.0 0.0 1.0 0.0<br>
1.0 1.0 0.0 1.0 0.0<br>
1.0 1.0 0.0 1.0 0.0<br>
* row names<br>
c001cr03c10_19700102<br>
c001cr03c16_19700102<br>
c001cr04c09_19700102<br>
flx_river<br>
* column names<br>
hk<br>
r0<br>
r1<br>
w0<br>
w1<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 9.1. An example localisation matrix.

When applying localisation in a history-matching problem involving large numbers of parameters and observations, a user may wish to define a “local” neighbourhood around each observation location wherein parameters are expected to influence the simulated counterparts to observations. This, in effect, creates a series of “local” history-matching problems using subsets of adjustable parameters and observations. The number of degrees of freedom featured in each local problem can be relatively high, which allows a small ensemble size to better reproduce large numbers of independent observations. Localisation also provides protection against “spurious” (non-plausible) correlations between parameters and observations arising from the limited size of parameter ensembles. For example, standard methods of covariance calculation may suggest a correlation between a pumping rate parameter and a head that precedes it in time. Spurious correlations of this type can lead to parameter compensation and predictive bias. See Chen and Oliver (2016) for a good description of the theory and practice of localisation.

Through localisation, a large-scale parameter estimation problem can be turned into a series of independent parameter estimation problems. Suppose, for example, that localisation is employed in the most granular manner, so that the localisation matrix contains one column for each adjustable parameter and that each column contains a single non-zero value, this pertaining to a single observation which that parameter is presumed to influence. If large numbers of parameters are being adjusted, the parameter upgrade calculation process for a given lambda will require as many truncated SVD solves as there are adjustable parameters. This can require considerable numerical effort. To overcome this problem, the localised upgrade solution process in PESTPP-IES has been multithreaded; this is possible in circumstances such as these where each local solve is independent of every other local solve. The use of multiple threads is invoked through the *ies_num_threads* control variable. The optimal number of threads to use is problem-specific. Furthermore, it should not exceed the number of physical cores of the host machine on which the PESTPP-IES master instance is running. PESTPP-IES does not require that all adjustable parameters and all non-zero weighted observations be included in the localisation matrix. In this case, PESTPP-IES implicitly treats any adjustable parameters not in the localiser as “fixed” and any non-zero weighted observations not in the localiser as zero-weighted. However, users are strongly encouraged to explicitly include all adjustable parameters and all non-zero weighted observations in the localisation matrix.

If a localisation matrix lists parameters individually but many of them share the same set of observations, each of those parameters is a separate local solve, and each local solve repeats the same factorisation of the observation ensemble. Setting *ies_localizer_combine_common* to *true* merges columns with the same nonzero pattern into one local solve, exactly as if those parameters had been listed through a parameter group. Only the pattern matters; the values in the matrix are not used by the solve. With the default approximate solution the result is unchanged to round-off; with the full solution it is the same as the group-column solve, which differs slightly from per-parameter solves because the prior term is factored over the parameters in the solve. The record file reports how many columns were combined into how many solves. The option is also honoured by PESTPP-DA.

PESTPP-IES also supports correlation-based, automatic adaptive localisation. Its algorithm is based on that of Luo et al (2018). This functionality is activated by setting the *ies_autoadaloc* control variable to *true*. If this localisation scheme is employed, a user does not need to provide a localisation matrix to define which parameters can be informed by which observations. Instead, PESTPP-IES uses the parameter ensemble and resulting model-output observation ensemble to calculate a Pearson correlation coefficient between each adjustable parameter and each non-zero-weighted observation. Because the normal usage context of PESTPP-IES is that of numerically efficient parameter estimation and uncertainty quantification, it is expected that the number of realisations that constitute an ensemble will normally be considerably smaller than the number of adjustable parameters. The estimated correlation coefficient between any given parameter and any observation is therefore likely to be somewhat in error. This error decreases (eventually to zero) as the size of an ensemble rises.

Automatic adaptive localisation attempts to estimate and compensate for these errors. It assesses the statistical significance of each correlation coefficient against background “noise” induced by use of a small ensemble size. This is accomplished through repeated calculation of “background” correlation coefficients between all parameters and all observations. Background correlation coefficients are estimated by applying a circular shifting operation to observation ensemble realisation names with respect to their respective parameter ensembles, thus effectively “scrambling” these two ensembles. PESTPP-IES then recalculates each correlation coefficient. A circular shift is simply the advancement of realisation names by one place while the last realisation name moves to the front of the realisation name list (while holding the realisation values constant). Exactly *N-*1 circular-shifts of the observation ensemble can take place through this operation, this yielding *N*-1 background correlation coefficients, where *N* is the number of realisations comprising the ensemble. If N is large enough, these background correlation coefficients would be approximately zero because the shifting operation should yield two statistically independent random variables which, with enough samples (realisations), should exhibit zero correlation. However, if a small ensemble size is employed, these background correlation coefficients may appear to be significantly nonzero.

Using this collection of background correlation coefficients and the optional *ies_autoadaloc_sigma_dist* control variable (whose default value is 1.0) PESTPP-IES determines if the estimated correlation coefficient between any parameter and any observation is significantly (in a statistical sense) different from the background correlation coefficient. If this is the case, the calculated covariance between the parameter and the observation is retained and the absolute value of estimated correlation coefficient between the parameter and observation is used as the localising constant since it naturally ranges from 0 to 1. If estimated correlation coefficient is not significantly different from the background estimates, the covariance is declared to be zero; hence the observation cannot inform that parameter during upgrade calculations. The value for *ies_autoadaloc_sigma_dist* must be supplied as a real number; it represents the number of standard deviations from the background mean that the value of an estimated correlation coefficient must be for it to be considered significant.

The automatic adaptive localisation process can be used in conjunction with a localisation matrix. In this case, the nonzero entries in the localisation matrix are used to constrain the number of parameter-observation pairs to search for statistically significant correlations. In this mode of operation, the actual values of non-zero entries in the localisation matrix are not important. The localisation matrix is only used to identify plausible and possible parameter-observation correlations and the automatic adaptive localisation process then calculates estimated and background correlation coefficients as described previously.

It is unlikely that a user can guess a priori the optimal value of *ies_autoadaloc_sigma_dist*. However, “indicator” (dummy) parameters can help to estimate a suitable cutoff empirically. Indicator parameters are added to the control file but have no effect on simulated results, so their sensitivity to all observations is zero and, in theory, their estimates should not change during the solution process. Because too few realisations produce spurious correlations, the correlations between indicator parameters and observations are not exactly zero, and the estimates of the indicator parameters do change. The maximum absolute correlation between any indicator parameter and any non-zero weighted observation is therefore an estimate of the maximum spurious correlation. It can be used as the correlation threshold when forming the automatic adaptive localiser matrix. PESTPP-IES does this internally; the user need only supply the *ies_autoadaloc_indicator_pars* argument.

If the *ies_verbose_level* flag is set to greater than 1, the automatic adaptive localisation process implemented by PESTPP-IES will record the resulting localisation matrix in a file named *case.N.autoadaloc.mat*, where case is the filename base of the PEST control file. It will also record a CSV file containing results of the adaptive localisation process as *case.N.autodaloc.csv*. Both of these are recorded at the end of each iteration; *N* is the iteration number. The automatic adaptive localisation process can be computationally demanding. However, it can be multi-threaded. This option is activated using the *ies_num_threads* control variable.

### <a id='s13-1-12' />9.1.12 Use of observation noise covariance matrices

In standard operation, PESTPP-IES generates the observation noise covariance matrix (required in the PESTPP-IES parameter adjustment equation) as a diagonal matrix with diagonal entries equal to one over the squared weights listed in the control file. Using this matrix assumes there is no correlation between observations, an assumption that is not always valid, especially in the presence of model error (Doherty and Welter, 2010). With the keyword and external control file, users can specify a “standard_deviation” column in an “observation data external” file – this standard deviation will be used in place of weights for generating the observation noise covariance matrix.

Optionally, users can specify a full observation noise covariance matrix via the *obscov* option (the format of this matrix is determined by its extension - .cov for PEST-style ASCII format or .jcb for extended Jacobian binary format). In the case where *obscov* is specified, some specialised functionality is activated with PESTPP-IES. First, if the specified noise matrix has fewer entries than there are non-zero weighted observations in the control file, PESTPP-IES resets the weight of the missing observations to 0.0, effectively reducing the number of non-zero weighted observations. Second, PESTPP-IES resets the weights of all remaining non-zero weighted observations to the square root of the inverse of the diagonal entries of the specified noise matrix. PESTPP-IES will not increase the weight of any observation; weights will only be decreased.

Together, these two specialised routines enable seamless implementation of the total-error covariance approach described in Alfonso and Oliver (2019) when paired with the *ies_save_rescov* option, which tells PESTPP-IES to record the residual covariance matrix each iteration. So, a general approach to implementing the total-error covariance analysis would be to run PESTPP-IES once with the *ies_save_rescov* option active. Then, after selecting the iteration from this run that the user prefers, supply the residuals covariance matrix from the selected realisation (named case.N.res.cov/.jcb, where the format depends on the *ies_save_binary* option) as the *obscov* option for the next set of PESTPP-IES iterations. Note it is likely this residual covariance will be singular due to the limited number of realisations used in PESTPP-IES compared to the number of non-zero weighted observations and also due to the strong correlations usually present in final residuals–this singularity means the residual covariance matrix cannot be factored for generating realisations of measurement noise. To help users overcome this issue, PESTPP-IES also writes a “shrunk” version of the residual covariance matrix, where this shrinking is implemented according to Target D of Schafer and Strimmer (2005). This shrinking is optimal in the sense that it preserves variances and also reduces the off-diagonal elements just enough to make the matrix non-singular.

Conceptually, this brings some rigour to the usually ad hoc process of trying to decide how to adjust PEST(++) settings between sets of iterations. Using the posterior residual covariance matrix as the observation noise covariance matrix for the next PESTPP-IES analysis treats any bias and correlation in the posterior residuals of the previous analysis as (correlated) expected noise for the next set of iterations. PESTPP-IES generates the noise realisations from the matrix and adjusts the weights to express the variance that it implies, so that the next series of iterations does not try to fit the components of the observations that the previous series could not fit.

In this way, one effectively treats the observation noise covariance matrix as a “hyper-parameter” that is estimated at an “outer iteration” level, where the PESTPP-IES iterations are the “inner iterations”. The total-error covariance process should substantially reduce model-error-induced bias in the resulting parameter ensemble, and subsequently, any forecasts made using this ensemble. This is especially true when combined with prior-data conflict detection and resolution, described below.

Note that as presently coded, the residual covariance matrix is a dense matrix and it is formed for all non-zero-weighted observations simultaneously. This means that if the number of non-zero-weighted observations is greater than about 20,000, this matrix will likely not fit in memory.

### <a id='s13-1-13' />9.1.13 Detecting and resolving prior-data conflict

Closely related to the concept of measurement noise and the associated ensemble (described previously) is the concept of prior-data conflict (Evans and Moshonov (2006), Alfonso and Oliver (2019)). In the most general sense, prior-data conflict is a situation where the simulated outputs from the prior parameter ensemble do not “agree” with the observed values (plus, optionally, measurement noise), where “agree” is measured by the statistical distance between the ensemble of simulated outputs versus the ensemble of observed values plus noise realisations. If these two ensembles do not “agree”, then that implies that extreme parameter values and/or extreme parameter combinations will be needed to ultimately reproduce these conflicted observation values. In this case, the term “extreme” can be used interchangeably with the term “biased”. It is easy to see that continuing with parameter adjustments in the presence of prior-data conflict is a sure way to generate parameter bias, and ultimately, forecast bias.

While detecting prior-data conflict is relatively simple (and PESTPP-IES will do this after evaluating the prior parameter ensemble or during a restart), resolving this issue is more problematic. If time and budget permit, users should investigate the cause of these disagreements through detailed investigation of data sources, as well as through paired complex-simple analyses around model discretisation and process representation. Another, simpler, but likely more controversial approach, is to remove (from the parameter adjustment process) the observations that are in conflict. In this way, users are willing to accept higher posterior variance to avoid bias–a concrete example of the bias-variance trade-off. PESTPP-IES implements this drastic form of prior-data conflict resolution through the *ies_drop_conflicts* option (and the associated *ies_pdc_sigma_distance*). By only specifying the *ies_drop_conflicts* option, an observation whose prior realisations do not overlap or “cover” the corresponding observation values plus noise realisations will be marked as “conflicted”. Optionally, the *ies_pdc_sigma\_*distance can be passed as a positive real number this being the number of standard deviations from the mean for both the prior and observations plus noise realisations that will be treated as point where these two distributions must overlap or “cover” each. If the prior realisations mean value minus *ies_pdc_sigma_distance* times the corresponding standard deviation is greater than the observations plus noise realisations mean plus *ies_pdc_sigma\_*distance times the corresponding standard deviation, then the given observation is treated as conflicted (the converse of this situation is also checked).

With these options active, PESTPP-IES will remove observations in a prior-data conflict state from the parameter adjustment process, that is, these observations will not feature in the residual matrix used for upgrade calculations.

Note that observations tagged with the “drop_violations” flag will not be “dropped” for prior-data conflict reasons.

### <a id='s13-1-14' />9.1.14 Multi-modal solution process

The theory that underpins PEST, PESTPP-GLM and PESTPP-IES is designed to seek a single minimum of the objective function (e.g., a single peak of the likelihood function). For many data assimilation problems however, the objective function surface is not convex with a single minimum located neatly at the bottom. Instead, it may be pitted with local minima and/or contain a curving high-dimensional trough of nearly equal objective function minima. In the context of deterministic parameter estimation, the goal is to seek a unique minimum of the objective function, that is, seeking a minimum error variance solution. However, in the context of uncertainty quantification, and especially in the context of evaluating the likelihood of an unwanted outcome, exploring local minima and/or this high-dimensional trough is paramount.

To that end, and following the work of Zhang and others (2018), PESTPP-IES implements a multi-modal solution process. In essence, this solution process calculates the upgrade vector for each realisation sequentially, using only realisations that are in the neighbourhood of the current realisation. The neighbourhood is defined by two metrics: relative Euclidean distance in parameter space and relative objective function value. In this way, each realisation uses an upgrade direction based on the approximate Jacobian matrix informed only by nearby realisations that have a relatively low objective function value. This allows each realisation to move in a different upgrade direction, compared to the standard IES solution process that calculates upgrade magnitude and direction from the approximate Jacobian using all realisations simultaneously. This is depicted on Figure 9.2, where the posterior is a circle yielding an infinite number of posterior modes.

<img src="./media/image4.png" style="width:6in;height:3in" alt="Chart, scatter chart Description automatically generated" />

Figure 9.2. A demonstration of the multi-modal upgrade process (B) using the example problem from Zhang and others (2018) compared to the standard solution (A). During the first iteration upgrade process, the upgrade for red-dot realisation uses only realisations in the local parameter space/low objective function neighbourhood (cyan dots) out of the entire ensemble (grey dots). This upgrade yields the magenta location, very near the target circle, compared to the nearly no movement from the standard solution (A).

More realisations are required in the PESTPP-IES solution process when using multi-modal upgrades, so that an effectively local group of realisations can be found for each realisation’s upgrade that (a) captures the local objective function behaviour and (b) has enough members to resolve the important relations between parameters and observations. The size of the local group of realisations is controlled by the *ies_multimodal_alpha* argument, which ranges between 0 and 1 and is the fraction of the total ensemble to use for the local group of realisations. Smaller values of *ies_multimodal_alpha* give smaller, more local groups, but with fewer realisations in each. A value between 0.1 and 0.25 seems to work well for a limited number of test cases. Note that as of version 5.2.0, the multi-modal solution process is multithreaded and uses the *ies_num_threads* option; some early testing indicates that 10-15 threads on a high performance laptop is reasonable.

The composite score that PESTPP-IES uses to identify the local group of realisations is made up of two pieces – the distance in parameter space and the objective function value of other realisations. The relative importance of these two pieces is controlled by the *ies_multimodal_phi_weight* argument, which ranges between 0 and 1; a value of 0.5 (the default) weights them equally, which is the original behaviour, while values nearer 1.0 use more phi information and values nearer 0.0 use more parameter-space distance. A related argument, *ies_multimodal_weight_exponent*, offers a continuous alternative to forming a hard local group: rather than selecting a subset of realisations and using them equally (and using only these realisations), users can set *ies_multimodal_alpha* to 1.0 (so that all realisations are retained) and instead set *ies_multimodal_weight_exponent* greater than zero. This scales the contribution of each realisation to a given realisation's upgrade by how near it is in the composite score sense, so that higher composite score realisations contribute more and lower score realisations contribute less. Larger values of the exponent sharpen this down-weighting and, in the limit, approach the behaviour of the hard local group, while a value of zero (the default) weights all realisations equally and recovers the standard solution. Note that *ies_multimodal_weight_exponent* is only active when *ies_multimodal_alpha* is 1.0 – if a local group is already being formed (that is, *ies_multimodal_alpha* less than 1.0), the exponent is ignored. These two arguments are new and have only seen limited testing.

Closely related to the multimodal solution process is the use of a “weights” ensemble with PESTPP-IES. Through the *ies_weight_ensemble* argument, users can specify unique weight vectors for each realisation. This argument can only be used with the multimodal solution process and allows the upgrade of each realisation to use a unique weighting scheme. In this way, PESTPP-IES can be used to explore how different weighting schemes impact the posterior results. This functionality is demonstrated on the ZDT1 bi-objective optimisation benchmark in Figure 9.3.

<img src="./media/image5.png" style="width:5in;height:5in" alt="Chart, scatter chart Description automatically generated" />

Figure 9.3. A demonstration of the multi-modal solution process using a weight ensemble on the ZDT1 benchmark problem. The standard solution process using single weight vector drives the posterior towards a single point, while the multi-modal upgrade process uses unique weights on each of the two objectives (observations in the control file) such that each realisation targets a different point on the trade-off between the two objectives.

### <a id='s13-1-15' />9.1.15 Covariance Reinflation

In highly nonlinear problems, the gradient between parameters and the simulated equivalents of observations can change drastically between iterations of PESTPP-IES. This can drive the need for several iterations in order to fully assimilate data. During each iteration, both the mean and the (co)variance of the parameter ensemble change, and the variance usually decreases substantially. Over multiple iterations the variance of the parameter ensemble can therefore be greatly reduced. This is especially so in highly nonlinear problems, where changing gradients can condition different parameters (and/or parameter combinations) each iteration, and where the prior simulated ensemble has a consistent bias compared to the observed counterparts. Spurious correlations exacerbate this problem.

To combat the variance reduction that occurs across multiple iterations, it might be desirable in some settings to “reset” the variance of the current parameter ensemble to the prior state; this can also be labelled “covariance reinflation”. Mechanically, this is done by subtracting the mean from the prior ensemble (forming the so-called deviations or “anomalies”) and then adding the mean from the current parameter ensemble, thereby translating the prior ensemble across parameter space but (more or less) preserving the variance of the prior ensemble.

Figure 9.4 shows how the reinflation cycles can mitigate variance collapse for a very simple and contrived example problem. Notice how the realisation trajectories collapse after one iteration.

This option is implemented in PESTPP-IES via the *ies_n_iter_reinflate* option. As the name implies, the argument is the number of iterations to undertake before resetting the variance to the prior ensemble state. Note this argument can be a single integer or a sequence of integers like 2,5,9, in which case PESTPP-IES will reinflate the ensemble after the 2<sup>nd</sup> , 7<sup>th</sup>, and 16<sup>th</sup> iterations. Some other behavioural characteristics of using parameter covariance reinflation:

- The phi reduction each iteration may not satisfy the requirements for a “successful” iteration. However, PESTPP-IES will continue iterating anyway and will also undertake partial upgrades of realisations that do show phi improvement; essentially PESTPP-IES will use all of its regular tricks to seek a good fit when using the *ies_n_iter_reinflate* option.

- The iteration count in PESTPP-IES will be incremented during the reinflation. This is so the results of the reinflation can be tracked in the output files. So users may see an iteration number that is greater than NOPTMAX. PESTPP-IES performs exactly NOPTMAX solution iterations.

- Bound enforcement can be a problem when translating the prior realisations to a new mean vector, especially if the mean of the parameter ensemble is very diffuse.

- A related option, *ies_reinflate_factor*, can be a single real number or a sequence of real numbers greater than 0.0 and less than or equal to 1.0. It dampens the variability in the prior parameter ensemble anomalies, so that reinflation is to a scaled-down version of the prior variance rather than the full prior variance.

- During a reinflation cycle, all realisations that have either failed or have been removed for poor performance will be brought back into the current parameter ensemble. If restarting, supplying the previous prior parameter ensemble along with the restart parameter ensemble will enable PESTPP-IES to bring all the prior realisations lost during the previous analysis back into the current ensemble.

- Through the use of *ies_reinflate_num_reals*, which is supplied as a sequence of positive integers, users can adjust the number of realisations used during each reinflation cycle.  For example, a user can supply "10,1000", which results in 10 realisations being used before the first reinflation (including the prior), and then 1000 realisations being used after the first reinflation.  The *ies_reinflate_num_reals* maximum value is limited by the *ies_num_reals* and/or by the number of realisations supplied in an existing parameter ensemble. 

- The multi-modal solution process (section 9.1.14) can also be changed at each reinflation cycle using *ies_reinflate_multimodal_alpha*, which takes a list of values between 0.0 and 1.0, one per cycle, with the last entry held for any remaining cycles. A value of 0.0 turns the multi-modal solution off for that cycle. For example, *ies_reinflate_multimodal_alpha(0.0,0.25)* with *ies_n_iter_reinflate(3)* runs the standard update for three iterations, reinflates, and then uses the multi-modal update with local groups of 25% of the ensemble. When supplied, *ies_multimodal_alpha* is ignored.

- At each reinflation, the residuals the model cannot remove can be turned into extra noise on the observation targets, and optionally used to lower the weights, through *ies_reinflate_structnoise_frac* and *ies_structnoise_deweight*. See section 9.1.17.

- To minimise the number of model evaluations, users may want to use a small(er) ensemble for a few iterations to home in on an acceptable mean parameter vector, and then expand the ensemble to more realisations centred on that mean vector. Standard reinflation resets to the prior parameter variances and correlations (as described by the prior parameter ensemble), which can and should cause a large increase in phi for the reinflated realisations. Where users want to better maintain the phi of the ensemble (that is, keep the realisations more calibrated), new realisations can instead be generated from the current ensemble, so that its variances and correlations are preserved. Depending on the linearity of the inverse problem, the new realisations may then keep a lower phi. This behaviour is activated by supplying a negative *ies_reinflate_num_reals* value. Each new realisation is essentially a linear combination of the current realisations, so the new realisations occupy a subspace whose dimension is at most the number of realisations in the current ensemble. To expand that subspace, users can supply *ies_reinflate_factor* as a negative value from less than zero to -1.0 (inclusive). With a negative *ies_reinflate_factor*, a randomly selected, scaled, centred prior ensemble realisation is added to each new realisation, where the scale is the absolute value of *ies_reinflate_factor*.



<img src="./media/image6_fig93.png" style="width:6.28022in;height:3.83791in" alt="Reinflation compared with standard iterations" />

Figure 9.4. A contrived example showing how standard and reinflation iterations compare. Standard iterations (A/D) quickly collapse, (B/E) using a reinflation with 1 polish iteration yields a high parameter posterior variance, especially for hydraulic conductivity. (C/F) A reinflation at iteration 4 followed by several additional iterations yields nearly the same posterior as standard iterations for this simple mildly nonlinear problem.

### <a id='s13-1-16' />9.1.16 The Ensemble Information Form (experimental)

*This section, and the functionality it describes, is a draft. The options described here have seen limited testing on synthetic problems and may change.*

The ensemble smoother update described above works in the space of covariances: the prior parameter covariance and the cross-covariance (i.e. Jacobian) between parameters and simulated observations are both estimated from the ensemble. The ensemble information form (EnIF) of Lunde et al. (2025) works instead with the "precision" matrix (aka an "information" matrix), that is, the inverse of the covariance. In this “information form” the update is additive: the posterior precision is the prior precision plus the information carried by the observations,

Λ<sub>post</sub> = (1 + λ) Λ<sub>prior</sub> + H<sup>T</sup> R<sup>-1</sup> H

where Λ<sub>prior</sub> is the prior parameter precision, H is a linear map from parameters to simulated observations (similar to the concept of the Jacobian), R is the observation noise covariance and λ is the Marquardt lambda (same as used elsewhere). The parameter upgrade for each realisation is then the solution of a linear system with Λ<sub>post</sub>. This is the same damped Gauss-Levenberg-Marquardt step as the Chen and Oliver (2013) form that PESTPP-IES uses by default, but with two important differences in where the prior and the sensitivities come from:

- The structure of the prior covariance matrix is supplied, not entirely estimated from the ensemble. In the standard iterative ensemble smoother the prior enters only through the ensemble itself, so its rank is at most the number of realisations minus one. In EnIF, the prior precision is an explicit npar-by-npar matrix. Two sources for this matrix are supported. The first is the prior parameter covariance matrix supplied through *parcov_filename*, which is subsequently inverted internally (just like in the IES solution). The second, which distinguishes EnIF, is a so-called "conditional-dependence graph": a graph that says which parameters are directly related to which once all other parameters are known. Internally, the precision matrix is estimated from the prior ensemble using only the allowable patterns in this graph.  This makes the precision matrix (very) sparse, and estimating it is a sequence of small local regressions, rather than one large matrix inversion - this matters in very high dimensional cases, ones where ensemble methods are typically used. For spatially distributed parameters like grid-scale and/or (dense) pilot points, the graph is usually just a neighbourhood relation on the grid or pilot-point network: the prior correlation between two cells may decay slowly with distance, but the partial correlation (the correlation once all other parameters are accounted for) is close to zero beyond the nearest neighbours, which is exactly what a sparse precision expresses.  This rapid decay in partial correlations is the screening effect seen in geostatistics, where measured points near an estimation location effectively reduce the influence of points "behind" those measured points.

- The sensitivity matrix H is regressed from the ensemble row-by-row (i.e. obs-by-obs). IES forms the mapping between parameters and observations in ensemble space - a much reduced space compared to npar and nobs.  EnIF does it differently.  Rather than using the parameter-to-observation cross-covariance directly, EnIF fits a linear model from parameter anomalies to simulated observation anomalies (where "anomalies" are just the ensembles with the mean vector subtracted off). Each of these little row solves seeks to force as many coefficients to strictly zero as possible, so that the minimum number of entries are used, remembering that each entry is sensitivity between the parameters and the current obs (i.e.row) being solved.  Mechanically, this is done by using an L1 (lasso) penalty, so that each observation is explained by the smallest number of parameters. If this sparse set of parameters explains the variability in an observation poorly, the observation noise used in the update is inflated by the variance that the sparse H fails to explain for that observation. This stops the update taking over-confident steps in directions that the regressed H cannot predict.

Because the prior precision is an explicit, full-rank object, EnIF is not limited to the subspace spanned by the ensemble and it provides strong protection against spurious correlations - it does not need a localiser: a structural zero in the sparse H says that an observation carries no information about a parameter, and a structural zero in Λ<sub>prior</sub> says two parameters are conditionally independent. In the testing done to date, EnIF retains quite a bit more of the prior parameter variance than the standard PESTPP-IES update (that is, the posterior ensemble is less collapsed) but at the cost of not fitting the observations as well as the IES solver for a given number of iterations and realisations. It also tends to need more iterations and more realisations than the standard update, and to operate at larger values of lambda. The trade-off between fit and retained variance is the point of the method, not a defect, but users should expect to run more iterations than they are used to.  Because EnIF is not prone to spurious correlation, extra iterations are less risky than with the standard update.

EnIF is activated with *ies_use_enif(true)*. A graph is supplied with *ies_enif_graph*. PESTPP-IES also supports a hybrid mode that uses parts of the EnIF machinery with the standard update:

- Through the reinflation process described in section 9.1.15, the solver can be switched at a reinflation cycle using *ies_reinflate_solver*, which takes a list of solver names, one per cycle. For example *ies_reinflate_solver(ies,enif)* with *ies_n_iter_reinflate(4,999)* runs the standard update for four iterations, reinflates, and then hands the remaining iterations to EnIF. In testing this reached a considerably better fit than EnIF alone in the same number of iterations, because the standard update makes fast early progress and EnIF then refines while preserving spread. Centring the reinflated ensemble on the ensemble mean (a positive *ies_n_iter_reinflate* value) seems to work better than centring on the minimum-phi realisation (a negative value) in this arrangement.


### <a id='s13-1-17' />9.1.17 Structural Noise from Irreducible Residuals (experimental)

*This section, and the functionality it describes, is experimental. The options described here have seen limited testing and may change.*

When the model cannot reproduce part of what was observed - a missing process, a boundary in the wrong place, a stress that is not in the model - the residuals that are left after fitting are much larger than the measurement noise the user stated through the weights. The standard update treats those residuals as information and keeps bending the parameters to try to remove them, which leads to biased parameters and a posterior that is too narrow. PESTPP-IES can instead take the residuals the model cannot remove and turn them into extra noise on the observation targets, so that the bias they carry becomes variance rather than something the parameters chase. This is tied to the reinflation process (section 9.1.15) and only does anything when reinflation is in use.

At the first reinflation with a non-zero *ies_reinflate_structnoise_frac* entry, PESTPP-IES captures the actual residuals (observed minus simulated, without noise) of the current ensemble for all non-zero-weighted observations. These are not centred - the part shared across realisations is the bias that should become variance. By default they are captured once and held for the rest of the run. A negative entry in *ies_reinflate_structnoise_frac* tells PESTPP-IES to capture them again at that reinflation, from the ensemble as it stands, and to use the magnitude of the entry as the fraction; a positive entry reuses the residuals already captured. The user decides when residuals are captured: a run can capture once early, capture again at the end of a later cycle, or capture at every reinflation. Users should be aware that residuals captured from a fit made with lowered weights can feed back on the next capture. At that reinflation and every one after, each noise realisation is rebuilt from the user's original noise realisation plus a fixed random combination of the captured residuals, scaled by the square root of the fraction for that reinflation. The combinations have zero-mean coefficients, so the targets spread symmetrically around the observed values, and their covariance is the residual covariance (uncentred) times the fraction. Each observation only combines its own residuals, so no scaling by weights or standard deviations is involved. The "base" realisation is not changed.

*ies_reinflate_structnoise_frac* is a list, one entry per reinflation, walked like *ies_reinflate_factor*: the first entry is used at the first reinflation, the second at the second, and the last entry is held. A value of 0.0 turns the structural noise off at that reinflation (the user's noise realisations are put back), and if every entry is 0.0 nothing is done at all. A negative value recaptures the residuals at that reinflation (see above), and the first non-zero entry captures them whatever its sign. For example, *ies_reinflate_structnoise_frac(0,1,-1)* adds nothing at the first reinflation, captures and adds the full residual variance at the second, and recaptures at the third and every one after. Values with a magnitude above 1.0 are allowed but a warning is issued. The noise always starts from the user's original noise realisations, so the user's noise stays the floor however many times the residuals are captured.

The structural draws alone widen the spread of the posterior but do little about the parameter bias. *ies_structnoise_deweight(true)* also lowers each observation's weight by its irreducible residual variance at each reinflation:

w' = 1 / sqrt( w<sup>-2</sup> + frac × s<sup>2</sup> )

where s<sup>2</sup> is the mean over realisations of the squared captured residuals for that observation. This is applied to every row of the weight ensemble from that row's own original weights, and to the control file weights, starting from the user's weights every time so nothing accumulates. It is what removes most of the parameter bias. The adjusted weight ensemble and observation data are saved as *case.N.adjusted.weights.csv* and *case.N.adjusted.obs_data.csv*, and the run record carries a per-group summary of the ratio of adjusted to original weights.

At each reinflation where structural noise is in play, PESTPP-IES saves the rebuilt noise realisations (the user's noise plus the structural draws) as *case.N.obs+noise.csv*, where N is the iteration of the reinflation (*.jcb* or *.bin* if *save_binary* or *save_dense* is used). This can be set against *case.obs+noise.csv*, which holds the user's noise realisations, to see what the structural draws added. The run record also carries an extra phi report at each such reinflation, headed "phi report before the reinflation noise and weight reset": it is the ensemble as it stands, scored with the noise and weights it was fitted with, and can be compared with the "reinflation phi report" that follows, which is scored with the rebuilt noise and the adjusted weights.

By default the structural correction is built on the whole captured residual variance s<sup>2</sup>. Because the actual residuals are measured against the observed values, that variance also holds the measurement error in those values, which the user's noise already accounts for. *ies_structnoise_em(true)* builds the correction instead on the excess of the residual variance over the user's noise:

excess = max( 0, s<sup>2</sup> − σ<sup>2</sup> )

where σ<sup>2</sup> is the mean square of the user's noise realisations for that observation (the base realisation left out). This is the expectation-maximisation (EM) update of a structural noise level per observation, with the observation's own residual variance as the shape. σ<sup>2</sup> is taken from the noise realisations, not from the weights, so a user whose weights and noise differ on purpose (for example through a *standard_deviation* column) keeps that difference: the same added variance, *ies_reinflate_structnoise_frac* × excess, goes onto the noise realisations (the structural draws are scaled per observation to that variance) and, with *ies_structnoise_deweight*, onto the weights, each from the user's own starting point. The fraction stays a user scale on the EM correction. An observation whose residuals are no larger than its noise gets no correction at all. One capture recovers roughly (1 − p<sub>eff</sub>/n) of the structural variance, because the realisations absorb part of it; recapturing at each reinflation (negative entries) repeats the EM update and moves it toward the full value. The run record carries a per-group table of the mean s<sup>2</sup>, mean σ<sup>2</sup>, mean excess and the number of observations with no excess at each capture.

Two things are guaranteed. Weights are never increased above the user's weights (after any phi factor adjustment of the prior, see section 9.2.10), and where an observation's s<sup>2</sup> is zero (for example a satisfied inequality observation) its weight is left alone. And noise is never decreased below the user's level - the structural part is added on top of the user's noise realisations.

Some other behavioural characteristics:

- The measured phi gets large from the reinflation where the structural noise comes in, because the noisy targets now carry the structural draws. The actual phi is the one to watch.

- If the observations have *lower_bound* and/or *upper_bound* values in the external observation data, the rebuilt noise realisations are clamped to them at each reinflation, and the number of values clamped is reported in the run record. Near a bound this makes the draws one-sided, and because the structural draws are usually larger than the measurement noise this shows more than it does for the noise alone. The de-weighting is computed from the captured residuals, not the clamped draws.

- The phi factors (*ies_phi_factor_file*) are applied to the prior weights only and are not applied again at a reinflation, since that would count the structure twice. The de-weighting starts from the phi factor weights.

- The same s<sup>2</sup> cuts a large weight proportionally more than a small one, so where the structure is large, the realisations' weights for that observation move toward each other. This is intended - a large structural variance swamps whatever precision the user's weight implied.

- The de-weighting is per observation (diagonal); it does not follow the patterns of the residuals across observations, while the noise draws do. As a result the posterior ensemble tends to be too wide, even though the parameter correction holds up.

- The ESMDA solve does not use the weights, so *ies_structnoise_deweight* has no effect there; the structural noise draws do reach it, through the noise ensemble.

- Structure that the parameters have already absorbed before the residuals are captured never shows up in the residuals, and compensation that leaves no residual (e.g. a parameter fixed at a wrong value that the others make up for exactly) cannot be seen. Real signal that looks like the bias is discounted along with it. The forecasts get the benefit of the corrected parameters, but not any structural error of their own.

## <a id='s13-2' />9.2 Using PESTPP-IES

### <a id='s13-2-1' />9.2.1 General

The parameter adjustment algorithm implemented by PESTPP-IES is described in detail by Chen and Oliver (2013). The reader is referred to that publication for a complete mathematical description of that algorithm; see also the description presented by White (2018). This section focuses on PESTPP-IES implementation details, and on control variables that are available for tuning the Chen and Oliver algorithm implemented by PESTPP-IES to particular history-matching contexts.

As is the usual protocol for members of the PEST++ suite, values of control variables are supplied as arguments to keywords which must be placed on lines within a PEST control file that begin with the “++” character string or as keywords in the enhanced control file format (see section 4.18).

Like most programs of the PEST++ suite, PESTPP-IES can be run without any PEST++ control variables. PESTPP-IES then provides default values for all of these variables. For example, the default position of PESTPP-IES is to assume that the prior parameter covariance matrix is diagonal, and that parameter bounds span four standard deviations of the prior probability distribution of each parameter. Nevertheless, users are encouraged to use PESTPP-IES control variables in order to ensure that its performance is optimised for their particular modelling context.

### <a id='s13-2-2' />9.2.2 Initial Realisations

**Realisations**
Initial parameter realisations can be generated by PESTPP-IES (the default), or they can be supplied by the user. The number of realisations that PESTPP-IES generates is set by the *ies_num_reals* control variable; the default value is 50.

If specifications for prior parameter uncertainty are not provided, PESTPP-IES makes the following assumptions when generating initial parameter realisations.

1.  The prior mean of a parameter is the value supplied for that parameter in the “parameter data” section of the PEST control file.

2.  Every parameter is statistically independent of every other parameter.

3.  The difference between the upper and lower bound of each parameter is equal to *par_sigma_range* standard deviations of its prior probability distribution. If *par_sigma_range(4)* is passed to PESTPP-IES, this indicates that the parameter bounds are set to approximately the 95% confidence interval of the parameter if it is normally distributed (i.e., four standard deviations). So the standard deviation is calculated as the difference in the parameter bounds divided by 4.0. PESTPP-IES adopts this protocol even if the initial value of a parameter is not centrally located with respect to these bounds. Where a parameter is log transformed, the difference between the logarithms of the parameter’s upper and lower bounds is equated to *par_sigma_range* standard deviations of the prior probability distribution of the log of the parameter.

In generating prior parameter realisations, and in adjusting these realisations through the ensemble smoother process, PESTPP-IES ensures that a parameter’s bounds are not violated if the *ies_enforce_bounds* control variable is set to *true* (it is *true* by default). The parameter’s probability density function is therefore effectively truncated by these bounds. In some situations, truncation may affect the performance of PESTPP-IES. Incidences of this occurrence may be reduced by ensuring that bounds are symmetrical with respect to initial parameter values cited in the “parameter data” section of the PEST control file (taking log transformation into account). Alternatively, the *par_sigma_range* control variable may be used to increase the number of standard deviations implied by the parameter bounds so that bounds are less likely to be encountered.

Users can specify the properties of an assumed multi-Gaussian prior parameter probability distribution; this distribution can include correlation between parameters. This is done using the *parcov* control variable – the same variable that is available to users of PESTPP-GLM and PESTPP-OPT. As for other programs of the PEST++ suite, the filename that is supplied as the argument for this control variable can be a parameter uncertainty file (recognised by an extension of *.unc*), a covariance matrix file (recognised by an extension of *.cov*), or a binary, matrix-holding file (recognised by an extension of *.jco* or *.jcb*); see appendix B of this manual for specifications of these file types. In generating random parameter realisations comprising the initial ensemble, parameter values listed in the “parameter data” section of the PEST control file are taken as prior mean parameter values. If the *ies_enforce_bounds* control variable is set to *true*, then parameter realisations are truncated at their bounds, and these bounds are not transgressed during subsequent parameter adjustment.

Unless PESTPP-IES is advised to the contrary (through the *ies_no_noise* option), realisations of measurement noise that are added to the values of observations provided in the “observation data” section of a PEST control file are generated in the manner already stated. That is, the noise associated with any observation is assumed to be statistically independent of the noise associated with all other observations. The standard deviation of noise associated with each observation is assumed to be the inverse of the weight associated with that observation (unless the optional “standard_deviation” column is found in the version 2 control file external observation data files). However, if an observation is given a weight of zero, it plays no part in the history-matching process; nevertheless, these observations are “carried” through the PESTPP-IES reporting process.

“Greater than” and “less than” observations are treated differently from ordinary observations. PESTPP-IES adds no noise to values for these observations provided in the “observation data” section of the PEST control file when formulating observation realisations. This reflects the fact that, on most occasions of their use, observations of this type reflect something that is known about a system rather than something that is measured. At the same time, the penalty for transgressing an observation of this type that is encapsulated in its associated weight should reflect a modeller’s capacity to tolerate this transgression in pursuit of fitting other data. Users who want noise added to these one-way observations can generate their own observation realisations; see below.

If the ­*ies_add_base* control variable is supplied as *true* (which is the default), then PESTPP-IES adds an extra realisation to each of the parameter and observation ensembles. For parameters, this “realisation” comprises the parameter values listed in the “parameter data” section of the PEST control file. For observations, this “realisation” comprises the measurements read from the “observation data” section of the PEST control file. Given the importance of the “base” realisation, users can also give this realisation added importance during parameter upgrade calculations through the use of the *ies_center_on* option. This option instructs PESTPP-IES to use a specific realisation as the “centre” of the ensemble. In the standard form of the upgrade equations, the mean vector is used as the “centre” of the ensemble. By setting *ies_center_on(base)*, PESTPP-IES will treat the base realisation (comprising control file parameter values) as the centre of the ensemble. Limited testing has shown this can improve the resulting phi associated with the base realisation.

**User-Supplied**
Realisations of parameters and/or observations can be prepared by the user and provided to PESTPP-IES in comma-delimited files (i.e., CSV files), and in binary files which adopt the PEST Jacobian matrix file protocol or the PEST++ enhanced Jacobian matrix file protocol. PESTPP-IES recognises the former through an extension of *.csv* and the latter through extensions of *.jco* and *.jcb*. Actually, as CSV and JCB files containing parameter and observation ensembles comprise part of PESTPP-IES’s output dataset, initial realisations can also be prepared by PESTPP-IES itself.

The value of the optional *ies_parameter_ensemble* control variable is the name of a file containing a suite of parameter realisations which collectively comprise an ensemble. If this is a CSV file, it should contain *m*+1 columns, where *m* is the number of parameters featured in the “parameter data” section of the PEST control file. The first column must comprise text strings which endow each realisation of the ensemble with a unique identifier. Each of the subsequent *m* columns must pertain to a single parameter; parameter names must occupy the first row of the CSV file as column headers. It is not necessary that these names be supplied in the same order as in the “parameter data” section of the PEST control file.

PESTPP-IES reads as many rows of the CSV as this file contains, unless a value has been provided for the *ies_num_reals* control variable in the PEST control file. If this is the case, PESTPP-IES reads no more than *ies_num_reals* rows (after the header row) of the CSV file. If *ies_num_reals* exceeds the number of data rows that are present in the CSV file, then the number of realisations comprising the PESTPP-IES parameter ensemble is reduced in accordance with the contents of this file.

Through the *ies_csv_by_reals* control variable a user can transpose rows and columns in CSV files that PESTPP-IES reads and writes. If *ies_csv_by_reals* is set to *false*, then in all CSV files provided to PESTPP-IES or written by PESTPP-IES, parameters/observations are assigned to rows while realisations are assigned to columns. This option can be useful where CSV files are pre/postprocessed in a spreadsheet and parameter/observation numbers are large.

Parameters that are declared as tied and fixed in a PEST control file can be included in a user-prepared parameter ensemble CSV or JCO/JCB file. As has already been discussed, a user can decide whether the values of fixed parameters are invariant from ensemble to ensemble, or whether they are the same as the values provided for these parameters in the PEST control file. However, it is the user’s responsibility to ensure that tied parameters maintain the correct ratios to their parent parameters in all realisations. If this responsibility is not met, PESTPP-IES detects the error and alters the values attributed to tied parameters so that correct tied-to-parent parameter ratios are maintained. Furthermore, if omitted from user-supplied parameter realisations, values for fixed and tied parameters will be provided by PESTPP-IES in accordance with ratios supplied in the “parameter data” section of the PEST control file.

Optionally, one of the realisations provided in a user-supplied parameter ensemble can be named “base”. The significance of the base realisation has already been explained. If a realisation named “base” is provided in a CSV file, and if the *ies_add_base* control variable has been set to *true* (which is the default) then PESTPP-IES assumes that the base realisation has been provided by the user; it will not create one itself. However, if a base realisation is not provided in a CSV file, and *ies_add_base* has been set to *true*, then PESTPP-IES creates the base realisation. As has already been discussed, parameter values comprising a PESTPP-IES-generated base realisation are read from the “parameter data” section of the PEST control file.

If the *ies_enforce_bounds* control variable has been set to *true*, and if the values of any parameters supplied in a CSV file violate bounds provided in a PEST control file, PESTPP-IES alters parameter values to respect them. Note this form of parameter bound enforcement does not scale the entire realisation to bring it within bounds, instead, individual bound-violating parameter values are simply changed to bring them to their respective bound values. In high dimensions with stochastic realisations, this “shrinking” type of enforcement almost guarantees that all realisations will be shrunk by varying degrees. Therefore, this type of bound enforcement is not used in PESTPP-IES. However, PESTPP-IES does implement parameter change limit enforcement (in the same style as PEST and PESTPP-GLM with the variables FACPARMAX and RELPARMAX) via the *ies_enforce_chglim* option. If a restart observation ensemble is passed to PESTPP-IES, bounds enforcement on the initial parameter ensemble is foregone to avoid corrupting the first iteration upgrade calculation process.

The optional *ies_observation_ensemble* keyword provides the name of a CSV or JCO/JCB file containing realisations which comprise an observation plus noise ensemble. Similar protocols apply to this file as those that apply to user-supplied parameter ensemble files. If a user provides both parameter and observation ensemble input files, then PESTPP-IES links realisations in these files according to the order in which they are supplied, regardless of realisation names. If a base realisation is supplied in each of these files, it is the user’s responsibility to ensure that these occupy the same row of their respective files.

That is worth saying again: PESTPP-IES does not require that user-supplied parameter and observation ensembles share realisation names. If a user supplies either a parameter or observation ensemble, PESTPP-IES will check for realisation name commonality between the initial parameter and observation ensemble, and if they share all realisation names but are not aligned, PESTPP-IES will reorder the observation ensemble. If the realisation names are not common between these two ensembles, but there are some shared names, PESTPP-IES will warn the user and continue.

### <a id='s13-2-3' />9.2.3 “Regularisation”

Chen and Oliver (2013) provide two equations through which parameters comprising a particular realisation within an ensemble are adjusted to provide a better fit with the calibration dataset. These are equations 18 and 19 in their paper. Equation 18 is expensive to compute. It incorporates a term that penalises adjusted parameter fields whose statistical properties depart too far from those which characterise the prior parameter distribution. Equation 19 is simpler, and less expensive to compute. It adjusts parameters on the basis of current model-to-measurement misfit only. A user can instruct PESTPP-IES to use the simpler and less expensive equation by setting the *ies_use_approx* control variable to *true*. When *ies_use_approx* is set to *false*, a penalty for changing parameter values is enforced within the upgrade calculation process.

A phenomenon that is sometimes encountered in using an ensemble smoother is a collapse in diversity of parameter realisations as the iterative adjustment process progresses. Sometimes this collapse can invalidate the integrity of posterior parameter and predictive probability distributions that the ensemble attempts to characterise.

This phenomenon can be mitigated if “regularisation” is introduced to the process through which each realisation comprising an ensemble is adjusted to obtain a better fit with field data. PESTPP-IES supports both subspace regularisation (through the MAXSING and EIGTHRESH control variables), and zero-order Tikhonov regularisation of the “preferred value” type. Subspace regularisation truncates pertinent matrices used in upgrade calculations to inhibit large parameter changes. This is the easiest way to control overly aggressive alterations to parameters.

PESTPP-IES also supports preferred-value Tikhonov regularisation in which it is instructed to maintain proximity of adjusted parameter realisations to their respective original realisations, the latter having been generated using the prior parameter probability distribution. As for all constraints of this type, its use raises the problem of how to balance weights assigned to residuals that quantify model-to-measurement misfit against those that quantify parameter departures from initial values.

PEST and PESTPP-GLM calculate regularisation weights using a numerical procedure that depends on the value of a user-supplied “measurement objective function”. This defines the level of model-to-measurement fit that a modeller is not prepared to exceed. Unfortunately, numerical calculation of a regularisation weight factor through this means is an expensive undertaking. PESTPP-IES uses a simpler option, but with less intuitive appeal.

Optionally, a user can supply a value for the *ies_reg_factor* control variable. If this variable is given a value greater than zero, then preferred value regularisation is implemented. That is, an objective function penalty is incurred to the extent that the values of individual parameters that comprise a particular parameter realisation depart from their initial values that were generated on the basis of the prior parameter probability distribution. A “regularisation” objective function is computed which quantifies this departure. The weight assigned to each individual parameter departure is proportional to the inverse of the prior standard deviation of the respective parameter. (At the time of writing, a covariance matrix cannot be employed in formulation of the regularisation objective function because of the computational requirements to invert a covariance matrix of greater than 30,000 entries per dimension, so that each parameter departure is assumed to be statistically independent of every other parameter departure). During every iteration of the parameter adjustment process, PESTPP-IES calculates a penalty function for each realisation that is a function of the deviations from the initial value for each realisation and the variance of each parameter. The value assigned to the *ies_reg_factor* control variable is then a scaling factor to increase or decrease the contribution of the penalty function to the composite objective function.

The PESTPP-IES default value for *ies_reg_factor* is zero; that is, no “after the fact regularisation” is applied (if *ies_use_approx* is false, then regularisation penalties are baked into the upgrade calculation process in Bayesian proportions). Under these circumstances, PESTPP-IES seeks to minimise model-to-measurement misfit for all parameter realisations. Where regularisation is applied, determination of a suitable value for *ies_reg_factor* can be difficult. Its value depends on the nature of the inverse problem, on the number of parameters comprising a realisation, and on the desired level of model-to-measurement misfit. Despite its dependence on all of these variables, a value in the vicinity of 0.25 often works well. Just as for specification of the PHIMLIM control variable in PEST and PESTPP-GLM, a little trial and error may be warranted in choosing a suitable value for *ies_reg_factor*. Assignment of too high a value slows the progress of PESTPP-IES in reducing the objective function. Assignment of too low a value may provide insufficient insurance against parameter field collapse.

In some contexts, a more heuristic approach may be taken to balancing goodness of fit against ensemble diversity. A user may ascribe a low value to *ies_reg_factor* so that, after a number of iterations have elapsed, a very good fit is attained between model outputs and the calibration dataset. The user can then select an ensemble from a previous iteration that, in their opinion, best balances fit with the calibration dataset against parameter field diversity.

In addition to its role in generating initial parameter realisations, the prior parameter probability distribution supports the following aspects of PESTPP-IES calculations.

1.  It features in equation 18 of Chen and Oliver (2013). This term of the equation is omitted if equation 19 is used for parameter field adjustment in its stead; as stated above, this occurs if *ies_use_approx* is set to *true*.  Note users can supply *ies_reg_factor* as a negative value. This implies the full solution: PESTPP-IES resets *ies_use_approx* to *false* with a warning, and the prior component of the full solution upgrade equation 18 of Chen and Oliver is scaled by the absolute value of the regularisation factor. This allows users to apply a portion of the prior component rather than the full prior component.

2.  It provides weights to individual “regularisation observations” that measure departures of adjusted parameter fields from initial parameter fields. This occurs if *ies_reg_factor* is set to a value greater than zero.

3.  It is used in prior parameter scaling; see below.

Where a user-supplied CSV or JCO/JCB file provides initial parameter realisations, the prior covariance matrix that is used for the above purposes can be calculated empirically from these realisations. Alternatively, a prior parameter covariance matrix can be read from a file whose name is supplied with the *parcov* control variable. Regardless of whether the *parcov* control variable has been supplied, PESTPP-IES calculates prior parameter variances empirically for the second and third of the above tasks from user-supplied initial parameter realisations (if the latter are available) if a value of *true* is supplied for the *ies_use_empirical_prior* control variable. If this is done, off-diagonal elements of the prior parameter covariance matrix are assigned values of zero for use in the above calculations, which expedites their implementation.

Note that the default value for *ies_use_empirical_prior* is *false*. Hence PESTPP-IES employs a user-supplied covariance matrix for the above roles if one is available. Note also that, even if *ies_use_empirical_prior* is set to *true*, a user-supplied covariance matrix is always used in the first of the above roles if it can be accessed through a *parcov* file. If this file is not available so that an empirical covariance matrix is used for this task, off-diagonal elements of this matrix are not automatically set to zero.

### <a id='s13-2-4' />9.2.4 Prior Parameter Scaling

Like PESTPP-GLM and PEST, PESTPP-IES uses a Jacobian matrix as a basis for parameter adjustment. The mathematics of parameter adjustment which all of these programs implement is very similar, differing only in some of the details of how to handle problem ill-posedness. The major difference between PESTPP-IES on the one hand and PESTPP/PEST on the other hand is in how the Jacobian matrix is calculated. PESTPP-IES does not use finite parameter differences. Instead, it runs the model using the suite of random parameter fields that comprise an ensemble. It then inspects model outputs that correspond to members of the calibration dataset and calculates cross-covariances between these and individual parameters. From these covariances, with some matrix manipulation, it calculates an approximation to the Jacobian matrix. Where the number of realisations that comprise an ensemble is less than the number of adjustable parameters featured in the PEST control file, this Jacobian matrix is column-rank-deficient. Nevertheless, provided its rank is higher than the dimensionality of the calibration solution space, it can support attainment of parameter values which provide a good fit between model outputs and members of the calibration dataset.

In calculating model-output-to-parameter cross-covariances, certain numerical advantages can be gained if differences between individual parameter realizations and the mean parameter field are scaled. This is done by dividing the difference between each parameter and its mean by the prior standard deviation of that parameter. PESTPP-IES performs this scaling if the *ies_use_prior_scaling()* control variable is set to *true*, which is the default. Set it to *false* to use the unscaled differences.

### <a id='s13-2-5' />9.2.5 The Marquardt Lambda

The Marquardt lambda plays a pivotal role in gradient-based inversion. Use of a high lambda value in early iterations of an inversion process, and a low lambda value later in that process, can have a large impact on the rate at which a good fit with the calibration dataset is attained. However, the best value of the Marquardt lambda to use during any particular iteration must often be determined by trial and error. PESTPP-GLM and PEST test a number of parameter upgrades, calculated using different values of the Marquardt lambda; the cost is one model run for each tested lambda. Optionally, upgrades calculated using fractional lengths along these parameter upgrade vectors can also be tested. The parameter set that leads to the lowest objective function is selected as the upgraded parameter set.

Where a single parameter field is being estimated in a standard model calibration process, this procedure constitutes a good investment in model runs. (In parallel computing environments the cost may actually be very small, as computing cores that would otherwise be idle while waiting to fill the next Jacobian matrix are given something to do.) This investment in finding the best parameter upgrade vector provides the best return on the previously much larger investment of filling a Jacobian matrix.

The situation is different, however, when many parameter fields comprising an ensemble are adjusted, such as is done by PESTPP-IES. For an ensemble smoother, the testing of parameter upgrades and the filling of a Jacobian matrix are the same operation. The cost of this operation would become prohibitive if a trial-and-error lambda search procedure accompanied the adjustment of each parameter realisation comprising an ensemble. Hence a different strategy must be adopted. This strategy is to undertake lambda testing for only a limited number of parameter fields, and to then use the best lambda that emerges from that testing process when upgrading the rest of them. This limited number of realisations used to evaluate objective function values during upgrade testing is referred to as the “subset”. Options for how to pick the subset are available through the *ies_subset_how* argument; valid choices for *ies_subset_how* are “first” (the first *ies_subset_size* realisations along the ensemble's rows), “last” (the last *ies_subset_size* realisations along the ensemble's rows), “random” (randomly select *ies_subset_size* realisations from the ensemble's rows at each iteration), “phi_based” and “strat_random”. The last two use the previous composite objective function distribution: realisations are ranked by composite phi and the ranking is split into *ies_subset_size* strata holding (nearly) equal numbers of realisations. “phi_based” then takes the middle realisation of each stratum, while “strat_random” takes one random realisation from each stratum. Both spread the subset across the whole phi distribution. Note that if the “base” parameter realisation is present, it is always included in the selected subset as the objective function calculated for this realisation has special significance; for “phi_based” and “strat_random”, the stratum that contains it is not sampled again. Random choices (“random” and “strat_random”) are drawn from a dedicated random number stream seeded from *random_seed*.

The number of realisations that comprise the ensemble subset used for lambda testing is set by the value of the *ies_subset_size* control variable, which is given a default value of -10, which indicates to use 10% of the current number of realisations for subset testing; experience has shown this is a good default value in most cases. During each iteration of the ensemble smoother process, values of the Marquardt lambda used for testing realisation upgrades are determined by applying a set of multipliers to the best lambda found during the previous iteration. These multipliers are provided through the *ies_lambda_mults* control variable. A comma separated list of multipliers should be supplied by the user as arguments to this keyword; at least one of these multipliers should be less than 1.0 while, of course, one of them should be greater than 1.0. Line search factors (otherwise known as scale factors) that are applied to each of these lambdas can also be supplied. If so, this is done through the *lambda_scale_fac* control variable, the same variable that is used by PESTPP-GLM. As for *ies_lambda_mults*, scale factors should be supplied as a comma-separated list of numbers spanning a range from below 1.0 to greater than 1.0. The total number of model runs required to test parameter upgrades during a given iteration is thus *ies_subset_size* times the number of multipliers supplied with the *ies_lambda_mults* control variable times the number of factors supplied with the *lambda_scale_fac* control variable.

The value of the Marquardt lambda to use during the first iteration of the ensemble smoother process can be supplied through the *ies_initial_lambda* control variable. Lambda multipliers supplied through *ies_lambda_mults* are applied to this value during the first iteration of this process. The PESTPP-IES default value for *ies_initial_lambda* is 10<sup>floor(log<sub>10</sub>(μ<sub>Φ</sub>/2n))</sup> where *μ*<sub>Φ</sub> is the mean of objective functions achieved using realisations comprising the initial ensemble, and *n* is the number of non-zero-weighted observations featured in the “observation data” section of the PEST control file.

Suppose for example that the following lines appear in a PESTPP-IES control file.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>++ ies_initial_lambda(100)<br>
++ ies_subset_size(4)<br>
++ ies_lambda_mults(0.1,1.0,10.0)<br>
++ lambda_scale_fac(0.9,1.0,1.1)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 9.5. Part of a PESTPP-IES control file.

From figure 9.5, the initial value of the Marquardt lambda is 100.0. During each iteration of the ensemble smoother process, PESTPP-IES employs three values of the Marquardt lambda, these being equal to 0.1, 1.0 and 10 times the value of the best Marquardt lambda from the previous iteration (or the initial Marquardt lambda in the first iteration). PESTPP-IES selects the first 4 realisations from the parameter ensemble and calculates updated parameter fields using these 3 Marquardt lambdas. It also calculates parameter upgrades corresponding to lengths along these lambda upgrade directions of 0.9 and 1.1 times that which is calculated using the Marquardt lambda alone (this corresponding to a line search factor of 1.0). Hence PESTPP‑IES commits a total 36 model runs to establishing the best value of lambda and the best line search factor.

After carrying out these model runs, PESTPP-IES chooses the lambda and scale factor combination that yields the lowest mean objective function for the subset of the ensemble that is dedicated to testing these variables. It then compares these with the prevailing mean objective function calculated for the same subset. If the ratio between the new and prevailing mean is greater than the value of the *ies_accept_phi_fac* control variable (whose default value is 1.05), PESTPP-IES does not accept the lambda and scale factor that it has just determined. Instead, it multiplies lambda by a factor that is equal to the *ies_lambda_inc_fac* control variable (the default value for which is 10.0), and repeats the lambda and scale factor testing procedure described above on the same ensemble subset. Note however, that PESTPP-IES will update any individual realisation in the subset that has a new phi that is less than the previous phi times the value of the *ies_accept_phi_fac* control variable. Hence the mean phi value for the entire ensemble may still improve.

If, after NPHINORED attempts, PESTPP-IES is not able to find a lambda and line search factor for which the objective function is less than *ies_accept_phi_fac* times the prevailing objective function for the ensemble subset, it declares the iterative smoothing process to be over and ceases execution. NPHINORED is a termination criterion supplied on the eighth line of the “control data” section of the PEST control file.

Alternatively, if the mean objective function attained through the lambda and line search factor process described above is less than *ies_accept_phi_fac* times the prevailing mean objective function for the ensemble subset, PESTPP-IES applies the best lambda and line search factor to the remainder of the ensemble. If the mean objective function for the entire ensemble was reduced from its prevailing mean then, on the next iteration of the smoother process, PESTPP-IES lowers the Marquardt lambda by applying a factor of *ies_lambda_dec_fac* to its current value. The default value of *ies_lambda_dec_fac* is 0.75.

### <a id='s13-2-6' />9.2.6 Restarting

As has already been discussed, if either the user or PESTPP-IES has generated a set of random parameter fields (or PESTPP-IES has improved them from a set of previous parameter fields), these can be provided to a newly-restarted PESTPP-IES parameter adjustment process using the *ies_parameter_ensemble* control variable. If a model run has been undertaken for each of these fields (by the user or by PESTPP-IES), then the iterative ensemble smoother can be initiated from these parameter fields in conjunction with the model outputs which correspond to them. PESTPP-IES is instructed to do this using the *ies_restart_observation_ensemble* control variable. The value for this variable is the name of a CSV or JCO/JCB file containing model outputs corresponding to the set of parameter fields which PESTPP-IES already has in its possession.

If a user wishes to track (and optionally enforce) parameter regularisation against the initial parameter ensemble, the *ies_restart_parameter_ensemble* variable should be used in conjunction with the *ies_parameter_ensemble* and *ies_restart_observation_ensemble* options if restarting from an iteration other than the first. In this case, the *ies_restart_parameter_ensemble* should be the ensemble of parameter values that corresponds with the *ies_restart_observation_ensemble* ensemble of observation values, while *ies_parameter_ensemble* should denote the initial parameter ensemble. Note that use of the *ies_restart_parameter_ensemble* control variable requires use of the *ies_restart_observation_ensemble* variable. Note also that the two ensembles cited by these variables must have identical numbers of realisations.

As is the PESTPP-IES convention, the number of columns in the user-supplied, run-results CSV file must be equal to the number of non-zero weighted observations featured in the PEST control file plus one. Alternatively, results of a previous PESTPP-IES run can be supplied as a matrix in a JCO/JCB file; this matrix must possess as many columns as there are non-zero-weighted observations. (PESTPP-IES also accepts model outputs corresponding to zero-weighted observations in these files.) If a CSV file is supplied, then its first row must name these model outputs; names must be in accordance with those listed in the “observation data” section of the PEST control file. The first column must contain unique observation set (i.e., realisation) identifiers. There must be as many of these as there are members of the model output ensemble. Members of the model output ensemble are linked to members of the parameter ensemble by row number. However, if an ensemble of measured values is provided through the *ies_observation_ensemble* keyword, the names of observation ensemble members in the filename supplied through this keyword must agree with those provided in the model output ensemble filename supplied with the *ies_restart_observation_ensemble* keyword. The same protocol applies for an ensemble supplied in a JCO/JCB file.

In the event of model run failure for certain realisations, the parameter and simulated observation ensemble CSV or JCB files produced by PESTPP-IES will have fewer rows than when the PESTPP-IES process commenced (or fewer columns if the *ies_csv_by_reals* option is supplied as *false*). This is because they now possess fewer realisations than the “measured observation” ensemble, this being comprised of measurements plus realisations of measurement noise. Lack of coherence between these ensembles can make a PESTPP-IES restart difficult. On restart, PESTPP-IES does not require that the names of user-supplied parameter and observation ensembles provided in files whose names are cited with the *ies_parameter_ensemble* and *ies_restart_observation_ensemble* keywords be the same. Nor do these names need to be the same as realisation names associated with the measurement observation ensemble supplied with the *ies_observation_ensemble* keyword. Ensembles are simply read sequentially and matched to each other according to their order of appearance in respective files.

PESTPP-IES makes an exception to this protocol, however, if realisation names are the same in filenames supplied with the *ies_parameter_ensemble* and *ies_restart_observation_ensemble* keywords. (This happens automatically if these files were written by PESTPP-IES.) In this case PESTPP-IES links these names to realisation names appearing in the *ies_observation_ensemble* CSV file, ignoring “lost” realisations from this file in the process. Alternatively, a user can remove lost realisations from the *ies_observation_ensemble* file. This is easily accomplished using the Python Pandas library. The easiest and safest way to restart PESTPP-IES is by supplying *ies_observation_ensemble* and *ies_parameter_ensemble* as the “base” observation ensemble (that is observation values plus noise realisations) and the initial parameter ensemble, respectively. Meanwhile *ies_restart_observation_ensemble* and *ies_restart_parameter_ensemble* should cite ensembles produced from the same iteration of a previous PESTPP-IES run. This ensures that failed runs are handled correctly and that any regularisation enforcement is with respect to the initial (prior) parameter ensemble.

### <a id='s13-2-7' />9.2.7 Failed Model Runs and Filtering of Bad Realisations

Where model runs are based on random parameter realisations, the risk of occasional model run failure is high for some models. The parallel run manager used by programs of the PEST++ suite is able to accommodate model run failure in ways described in section 5.3 of this manual. When model run failure is encountered, PESTPP-IES drops the parameter set that precipitated this failure from the ensemble. The ensemble thus loses a member.

PESTPP-IES provides a mechanism for detection of model run failure that extends those provided by its run manager. If the objective function associated with a particular model run is calculated to be greater than a certain threshold, PESTPP-IES deems the model run to have failed. This threshold is supplied as the value of *ies_bad_phi* control variable. In addition to the absolute filtering of realisations provided by *ies_bad_phi*, users can activate a relative filter with *ies_bad_phi_sigma*. This option accepts a floating-point number that represents the number of standard deviations above the mean that a realisation’s phi value must be before it is considered “bad”. This filter is adaptive in that as the realisations move toward a minimum of the objective function, the measured phi value of each realisation changes. A setting of 2.0 for *ies_bad_phi_sigma* results in realisations with a measured phi exceeding the mean phi plus 2 standard deviations being removed. This assumes a normal distribution of measured phi values, which is often violated. In the case where users are concerned about this normality assumption, the value of *ies_bad_phi_sigma* can be supplied as a negative value, in which case the absolute value of *ies_bad_phi_sigma* is treated as the empirical phi quantile value above which realisations are treated as “bad”. For example, an *ies_bad_phi_sigma* value of -95 indicates that realisations above the upper 95<sup>th</sup> quantile of phi should be removed.

PESTPP-IES also supports a more granular approach to identifying and removing “bad” realisations through the use of an additional column in the observation data section (this requires the version 2 control file). This column must be named “drop_violations” and it should contain entries that are either “true” or “false”. If true, then any realisation that violates the observation condition will be dropped. This functionality is designed to work with inequality-type observations so that if a realisation violates the inequality, it is removed from the ensemble, rather than penalising the objective function. Note “drop_violations” also works with standard equality type observation, in which case, any realisation that does not numerically equal the *obsval* quantity of the observation (to within 1.0e-7) will also be dropped. The “drop_violations” functionality respects the weight values for observations, so users can activate and de-activate the violation enforcement by simply changing the weights from non-zero to zero, respectively.

To forestall excessive PESTPP-IES run times incurred by occasional model failure, it is a good idea to set the *max_run_fail* model run control variable to 1 (the default value for PESTPP‑IES), and to choose values for the *overdue_giveup_fac* and/or *overdue_giveup_minutes* control variables judiciously; see section 5.3. Note also that model run failure does not hurt PESTPP-IES as much as it hurts PESTPP-GLM or PEST. This is because the value of any model run undertaken by PESTPP-IES is lower than that undertaken by PEST or PESTPP-GLM. For the latter programs a failed model run during finite-difference derivatives calculation may lead to an empty column of the Jacobian matrix. In contrast, because PESTPP-IES uses an entire ensemble to fill a Jacobian matrix, a single failed model run does not result in an empty Jacobian matrix column. The outcome of model run failure is that the number of model runs employed in the averaging process through which this column is calculated is reduced by one.

### <a id='s13-2-8' />9.2.8 Reporting 

PESTPP-IES records its progress to the screen and to its run record file. It also records many output files. This is intentional: in the ensemble setting the cost of re-evaluating an ensemble is high, so PESTPP-IES writes as much information as possible to avoid that cost. The output files are discussed in the next section. These output files can be supplemented by additional files that record, in ASCII format, matrices that PESTPP-IES formulates in the course of upgrading parameter realisations. The extent of its output file production can be controlled using the *ies_verbose_level* variable. This can be assigned a value of 0, 1, 2 or 3 (larger values are reset to 3). The default is 1.

If a model is numerically unstable, a user may wish to be informed of parameter values that precipitate run failure. As is discussed below, PESTPP-IES records the values of all parameters in all realisations comprising an ensemble, together with model run results, in iteration-specific CSV or JCB files. Parameter sets used in lambda testing can also be recorded if the *ies_save_lambda_ensembles* control variable is set to *true*.

### <a id='s13-2-9' />9.2.9 Termination Criteria, Objective Functions, and Upgrade Acceptance 

Like PEST and PESTPP-GLM, PESTPP-IES reads termination criteria from the eighth line of the “control data” section of a PEST control file.

PESTPP-IES ceases execution after NOPTMAX iterations have elapsed. However, during these NOPTMAX iterations it applies the PHIREDSTP, NPHISTP and NPHINORED termination criteria to the mean objective function calculated using all realisations of the ensemble over successive smoother iterations. If the relative reduction in the mean objective function is less than PHIREDSTP over NPHISTP iterations, or if NPHINORED iterations have elapsed since the last reduction in the mean objective function has occurred, PESTPP-IES ceases execution.

Note that, as described above, PESTPP-IES also ceases execution if, during any particular iteration of the smoother process, it cannot find in successive NPHINORED iterations, a lambda and scale factor that allow it to calculate parameter upgrades for which the objective function is less than *ies_accept_phi_fac*. If the results of a particular iteration’s solution process do not meet the acceptable phi criteria (the previous iteration’s mean composite phi times *ies_accept_phi_fac*), then a “partial upgrade” is performed, where only realisations that yield a phi meeting this criterion are updated. After this partial upgrade, the full ensemble phi statistics are recalculated to determine the lambda value for the next iteration. If, after a partial upgrade, the acceptable phi criterion is still not met, PESTPP-IES will return to upgrade calculations with an increased lambda. In this situation, PESTPP-IES will save “rejected” parameter and observation ensembles in case users want to inspect these quantities.

Special values of NOPTMAX can instigate special PESTPP-IES behaviour. If NOPTMAX is set to -1, PESTPP-IES does not upgrade random parameter sets which comprise an ensemble. It simply runs the model once for each parameter set, records model output values, and then ceases execution, thereby effectively undertaking an unconstrained Monte Carlo analysis. If NOPTMAX is set to zero, execution of PESTPP-IES is even shorter. It evaluates only the parameter values listed in the control file, replicating the behaviour of PESTPP-GLM and PEST. If NOPTMAX is supplied as -2, then PESTPP-IES will calculate the mean value of the initial parameter ensemble, evaluate it (by running the model once) and record the results.

In many cases, users may want to run a single realisation from an existing parameter ensemble file to have access to the underlying model input and output files. Historically, this involved several steps, including extracting the realisation, setting the PARVAL1 quantity in the control file to the realisation values, setting NOPTMAX = 0, saving the control file, and then running PESTPP-IES. This workflow provides many opportunities for error. To make this common set of steps easier and less prone to error, users can set *ies_run_realname* to the name of a realisation in the user-supplied parameter ensemble (through the *ies_parameter_ensemble* option), and set NOPTMAX = -2. When PESTPP-IES is run, it will extract the named realisation and execute the model run process using this realisation, record results and quit.

PESTPP-IES reports several different objective functions, namely “composite”, “measurement”, “regularisation”, and “actual”, depending on the mode of operation. The “measurement” objective function is calculated using the current simulated outputs and the observation values in the PEST control file combined with realisations of additive measurement noise (described elsewhere in this manual). It is calculated using the weights in the PEST control file (unless an *obscov* is supplied, described elsewhere, or unless a user-generated observations plus noise ensemble is supplied, described elsewhere). Note that if the *ies_no_noise* option is activated, the “measurement” and “actual” objective functions are the same and only the “actual” is reported to the screen and record file.

The “regularisation” objective function is calculated as parameter value deviations from the initial (stochastic) realised values–this objective function is scaled by the diagonal of the prior parameter covariance matrix. Note the “regularisation” objective function is only used and reported if the value of *ies_reg_factor* is supplied with a value greater than 0.0.

The “composite” objective function is simply the combination of the measurement and regularisation objective functions. Note the regularisation objective function is reported in the phi summary but the contribution to the composite objective function is controlled by *ies_reg_factor,* which is 0.0 by default. Note the composite objective function is used to select lambda-scale factor pairs and to control termination criteria. Similar to the “regularisation” objective function, the “composite” objective function is only used and reported if *ies_reg_factor* is greater than 0.0.

The “actual” objective function is calculated using the current simulated outputs and the observation values in the control file (that is, without measurement noise realisations). Through the *ies_no_noise* option, users can make the “measurement” and “actual” objective functions one and the same. This is an important consideration when subjective weighting is used to balance the contribution of several types of observations to the objective function–a process that can result in very small weights, which implies very large measurement noise.

### <a id='s13-2-10' />9.2.10 Internal Weight Adjustment 

The importance of designing a composite objective function that emphasises various components of multiple types of observations is a key to success in predictive environmental simulation. Typically, this requires users to run the prior parameter ensemble, stop PESTPP-IES, do some calculations/scripting to “balance” the objective function using the observed data, current weights in the control file, and the simulated results for the prior parameter ensemble. This step can be burdensome and potentially error prone. PESTPP-IES can therefore do this “balancing” internally at runtime.

The internal weight adjustment process is activated with the *ies_phi_factor_file* option. This option is a string which should identify a filename. This filename should identify a file that has two columns and no header – the columns can be comma and/or whitespace delimited. The first column is “tag” – a group of letters and numbers that is used to identify observation groups that have non-zero weighted observations. These groups are identified by the tag if they contain the tag in a sub-string sense. In this way users can “regroup” multiple observation groups into a single “weighting group”. The second column of the *ies_phi_factor_file* is a strictly positive floating point number, which is the phi factor, which represents the portion (or factor) of the existing/current mean measurement phi (that is, the noisy observation phi) that the weighting group should occupy. Note that each non-zero weighted observation group must be identified by one and only one tag and PESTPP-IES will exit with an error message if this condition is not met.

By default, the residuals from the mean of the ensemble are used to calculate the weight adjustments. If a user has provided the *ies_center_on* parameter, then the residuals for the realisation (often the “base”) identified by *ies_center_on* are used for rebalancing the weights.

For example, assume there are two primary observation types: heads and flows. There are likely multiple observation groups that contain head observations (maybe one group per monitoring well) and multiple observation groups that contain flows (one group per gauge station). Suppose the objective function is to be balanced so that it is 75% heads and 25% flows, and that every observation group for heads contains the string “hds” (e.g. “hds_site1”, “hds_site2”) and for flows, “flowout” (e.g. “flowout_g1”,”flowout_g2). In this case, users need to make a simple ASCII file with two rows and two columns:

hds, 0.75

flowout, 0.25

Save this file and pass its name as *ies_phi_factor_file*. With this, PESTPP-IES will evaluate the prior parameter ensemble (or load these results as part of a restart), then using the mean measurement phi and the mean residuals across all realisations, adjust the weights of all non-zero-weighted observations associated with the “weight groups” such that the heads and flows are 75% and 25% of the mean measurement phi. Note that the mean measurement phi value is maintained – if it was 1005 before weight adjustment, it will still be 1005 after the adjustment. But the head-type observations will contribute 753.75 and the flow-type observations will contribute 251.25.

When using a weight ensemble and the multi-modal solution process, users may also wish to control the internal weight adjustment process at the realisation level. This is supported by the *ies_phi_factors_by_real* flag. If set to “true”, PESTPP-IES will expect the format of the *ies_phi_factor_file* file to change such that it is a table of values, where the row labels are the realisation names (which must be coincident with the realisation names in the obs+noise ensemble if supplied through the *ies_observation_ensemble* option), and the column labels should be the same form of observation group “tags” discussed above.

If users want to have more fine-grained control of the weight adjustment, options are available in both pyEMU and the PEST utilities.

### <a id='s13-2-11' />9.2.11 Selective Updates 

In highly nonlinear settings, some realisations may show an increase in phi across iterations, while the majority of realisations show decreases – see Figure 9.6 for an example. This indicates that, because of nonlinearity, the optimal parameter ensemble update that is effective at reducing phi for the ensemble as a whole is not ideal for all realisations. To combat this problem, PESTPP-IES will, by default (as of version 5.2.13), only update realisations that meet the phi reduction criteria. This is identical to the partial upgrade process that is triggered automatically if the mean phi of the entire ensemble does not meet the phi reduction criteria. This behaviour is controlled with the *ies_update_by_reals* option, which is false by default. When the ensemble mean phi does *not* meet the reduction criteria, the realisations that did improve are always kept, regardless of this option – previously, setting *ies_update_by_reals* to true suppressed that salvage, so a rejected iteration updated nothing at all. Setting the option to true additionally applies the same realisation-by-realisation update when the ensemble mean phi *does* meet the criteria, instead of replacing the whole ensemble.

<img src="./media/image7.png" style="width:6.26806in;height:3.20347in" alt="A graph of a graph Description automatically generated with medium confidence" />

Figure 9.6. The ensemble upgrade from iteration 2 to iteration 3 shows that some realisations have an increase in phi values, while most realisations show a decrease in phi.

### <a id='s13-2-12' />9.2.12 Using the Ensemble Information Form (experimental)

*Draft; see the note at the start of section 9.1.16.*

EnIF is activated with *ies_use_enif(true)*. It needs a precision matrix. If neither a graph nor a precision file is supplied, the prior parameter covariance matrix named by *parcov_filename* is used; PESTPP-IES will warn if it falls back to the diagonal covariance it constructs from parameter bounds, since that prior carries no correlation and EnIF then has little to offer over the standard update.

The recommended approach is to supply a conditional-dependence graph with *ies_enif_graph*. The graph is a square matrix, with rows and columns named by adjustable parameters, in any of the formats PESTPP-IES reads for matrices (binary JCO/JCB, ASCII matrix, or CSV). A nonzero entry means the two parameters are directly related; the diagonal is implied. Every adjustable parameter must appear, or PESTPP-IES will stop. For parameters defined on a model grid or a pilot-point network the natural graph is the nearest-neighbour (i.e. a “rook”, four neighbours) or eight-neighbour (i.e. a “queen”) relation between locations; both worked in testing, with the rook graph performing at least as well as the denser queen graph. A graph can also be obtained by inverting the prior covariance matrix and keeping only the largest partial correlations, which for a geostatistical prior recovers a nearest-neighbour lattice. Parameters that are not spatially distributed (for example a single global multiplier) should be connected to the parameters they interact with, or left with no edges, in which case they are treated as independent of everything else in the prior (the standard assumption - remember parameters can still be "linked" through the H matrix if they are correlated in the response to data).

The precision matrix is estimated on the graph from the prior ensemble and is not re-estimated as the ensemble changes, unless *ies_enif_current_prec* is *true* (see below). The estimate involves, for each parameter, a small regression on its graph neighbours (more precisely, on its predecessors in an elimination ordering chosen to keep fill-in small). The number of realisations therefore has to be large enough to support the size of the neighbourhoods: the more realisations, the larger the neighbourhoods that can be supported. If a parameter has more predecessors than half the ensemble size, its neighbourhood is truncated to the strongest half and a warning is written to the run record file; if many parameters trigger this warning the ensemble is too small for the graph, and the estimated precision matrix will be suboptimal. In the testing done to date, a 25-by-25 grid of pilot points with the rook graph needed about 200 realisations before this truncation stopped mattering. *ies_enif_shrink* sets the ridge of each local regression; by default (a negative value) the ridge is chosen per parameter by cross-validation over the realisations, and it rarely needs changing.

A precision matrix can instead be supplied with *ies_enif_prec_file*. It is read in place of estimating it, so *ies_enif_shrink* is not used. The file must be a square, symmetric, positive definite matrix over the adjustable parameters, in any of the matrix formats listed above for the graph. Its sparsity pattern also serves as the graph, so *ies_enif_graph* is not needed (and is ignored if supplied).

By default the precision is the prior precision. If *ies_enif_current_prec* is *true*, the precision is estimated from the current ensemble instead of the prior. As the ensemble contracts, the precision grows and the step shrinks in directions the ensemble has already learned, which is the trust-region behaviour of the standard update. Without it, the prior spread sets the step size throughout the run and lambda must supply all of the damping. This option requires *ies_use_approx* to be *true*; PESTPP-IES stops otherwise. It has no effect if *ies_enif_prec_file* is supplied.

The sparse H is estimated once per iteration by lasso regression. If *ies_enif_save_h* is *true*, H is written each iteration as *case.N.enif_H.jcb* (extended JCB format, observation names as rows and parameter names as columns). It is only written when a sparse H is estimated, that is, when a graph or precision file is supplied or *ies_enif_h_lasso* is greater than zero, and it is not written by the multimodal EnIF solve. *ies_enif_h_lasso* sets the penalty as a fraction of the value that would zero the entire row for that observation, so it is dimensionless; the default of zero means a fixed penalty of 0.01 is used. With too small a penalty and a large ensemble, H can erroneously fit the ensemble almost exactly, in which case the unexplained-variance inflation described in section 9.1.16 does nothing and lambda can climb to very large values; a larger *ies_enif_h_lasso* prevents this. *ies_enif_resid_inflate* turns the inflation off, which is not recommended. What the inflation did is reported every iteration regardless: *case.N.enif_obs_inflate.csv* lists, for each observation, the noise variance, the unexplained variance, the variance the update used, their ratio and the resulting effective weight, and the run record file carries a per-observation-group summary of the same in the shape of the group phi summary. If the ratios are all close to one, H is fitting the ensemble to roundoff and the inflation is doing nothing (see the note on the penalty above); if they are large for a group, that group is being down-weighted in the update relative to its control file weights.

Everything else about the run is the same as for the standard update. EnIF returns a parameter upgrade, and the surrounding lambda search, backtracking, subset testing, bounds enforcement, phi accounting, termination criteria and reinflation all apply unchanged. The Marquardt lambda damps the prior precision, not the observation precision, so large lambdas leave the ensemble where it is rather than pulling it back to the prior; expect the lambdas that PESTPP-IES accepts to be larger (hundreds to thousands) than for the standard update. *ies_use_approx* has the same meaning as for the standard update: *true* (the default) drops the prior-pull term from the gradient, *false* keeps each realisation anchored to its own prior draw. EnIF is not supported with localisation, the multimodal solution process, ESMDA or observation noise covariance matrices, and at the time of writing it does not refuse these combinations, so users should not combine them.

An important by-product of using EnIF is that it produces a sparse Jacobian matrix that represents the relation between parameters and observations in the standard nobs X npar space, similar to PESTPP-GLM and PEST_HP (as opposed to IES, which works in the ensemble space for this relation).  This means that influence diagrams of how observations are pulling and pushing parameters can be made even in very high dimensional problems.


## <a id='s13-3' />9.3 PESTPP-IES Output Files

### <a id='s13-3-1' />9.3.1 CSV Output Files

PESTPP-IES writes a suite of output files. Many of these are comma-delimited files (i.e., CSV files). Alternatively, the contents of some of these files (those which hold parameter and observation ensembles) can be recorded in binary JCB files, this option being activated if the *ies_save_binary* control variable is supplied as *true*. CSV and JCB files that are written by PESTPP-IES are discussed in the current sub-section. Other files that are written by PESTPP-IES are discussed in the following sub-section.

The *ies_csv_by_reals* flag can be used to control how parameter and observation CSV files are written by PESTPP-IES. If *ies_csv_by_reals* is set to *true* (its default value) then each row of a CSV file records a single realisation. Alternatively, if this flag is set to *false*, then each column of parameter and observation ensemble CSV files records a realisation, this effectively transposing the ensemble stored in CSV format.

As always, it is assumed that the filename base of the PEST control file on which history-matching is based is named *case.pst*. *N* is used to signify iteration number in the following filenames. An iteration number of 0 corresponds to initial parameter fields and corresponding model outputs.

| File                          | Contents                                                                                                                                                                                                                                                                                                                                                                                                                                                   |
|-----------------------------------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *case.N.par.csv/jcb*              | Values of all parameters in all realisations comprising an ensemble. For N=0, this is the initial ensemble, sampled from the prior parameter probability distribution. Otherwise, it is the parameter realisations at the end of iteration N                                                                                                                                                                                                                   |
| *case.N.obs.csv/jcb*              | The ensemble of model outputs values which correspond to observations listed in the “observation data” section of the PEST control file. These are calculated using all realisations comprising the parameter ensemble.                                                                                                                                                                                                                                        |
| *case.obs+noise.csv/jcb*          | Base observation values. These are calculated by generating realisations of measurement noise and adding this noise to measured values listed in the “observation data” section of the PEST control file.                                                                                                                                                                                                                                                      |
| *case.N.obs+noise.csv/jcb*        | Written at each reinflation where structural noise is in play (section 9.1.17): the noise realisations rebuilt with the structural draws added, for iteration N. Compare with *case.obs+noise.csv*. |
| *case.N.adjusted.weights.csv*     | Written at each reinflation with *ies_structnoise_deweight(true)* (section 9.1.17): the weight ensemble after the structural de-weighting, for iteration N. |
| *case.N.adjusted.obs_data.csv*    | Written with *case.N.adjusted.weights.csv*: the observation data with the de-weighted control file weights, for iteration N. |
| *case.N.L.lambda.F.scale.csv/jcb* | These files are produced if the *ies_save_lambda_ensembles* control variable is set to *true*. They record parameter values used in testing the effects of different Marquardt lambdas and line search factors. *L* is the value of the Marquardt lambda; *F* is the value of the line search factor.                                                                                                                                                            |
| *case.phi.actual.csv*             | Objective functions calculated during all iterations of the ensemble smoother process for all members of the ensemble. Objective functions are computed from differences between model outputs and measurements recorded in the “observation data” section of the PEST control file using weights that are also provided in this section.                                                                                                                      |
| *case.phi.group.csv*              | Objective function components pertaining to different observation groups calculated for all iterations of the ensemble smoother process. Progression of the regularisation objective function is also recorded; this measures discrepancies between current and initial parameter values. Contributions by different parameter groups to the regularisation objective function are also listed.                                                                |
| *case.phi.meas.csv*               | Objective functions calculated during all iterations of the ensemble smoother process for all members of the ensemble. Objective functions recorded in this file are computed from differences between model outputs calculated using different parameter realisations and corresponding observation realisations, i.e., measurements recorded in the “observation data” section of the PEST control file supplemented with realisations of measurement noise. |
| *case.phi.regul.csv*              | Regularisation objective functions calculated during each iteration of the ensemble smoother process for all members of the ensemble. For a particular realisation this is calculated using differences between current and initial parameter values. The weight applied to a particular difference is the inverse of the prior standard deviation of the parameter.                                                                                           |
| *case.phi.composite.csv*          | The composite objective function is the measurement objective function plus the regularisation objective function multiplied by the value of the *ies_reg_factor* control variable.                                                                                                                                                                                                                                                                              |
| *case.N.autoadaloc.csv*           | The (optional) automatic adaptive localisation summary for each iteration                                                                                                                                                                                                                                                                                                                                                                                      |
| *case.N.enif_obs_inflate.csv*     | Written each iteration by the ensemble information form (section 9.2.12). One row per non-zero-weighted observation: the control file weight, the noise variance (1/weight<sup>2</sup>), the variance the regressed H fails to explain, the variance the update actually used, their ratio, and the effective weight (1/sqrt(used variance)). A per-group summary of the same is written to the run record file. |
| *case.pdc.csv*                    | A summary of prior-data conflict information                                                                                                                                                                                                                                                                                                                                                                                                                   |
| *case.N.pcs.csv*                  | A summary of parameter changes by group compared to the initial parameter ensemble. Note that these changes implicitly include changes in summary statistics resulting from realisations that are dropped or that fail to run.                                                                                                                                                                                                                                 |
| *case.rejected.N.obs.csv/jcb*     | The ensemble of model output values which correspond to observations listed in the “observation data” section of the PEST control file from a “rejected”/failed upgrade solution iteration.                                                                                                                                                                                                                                                                    |
| *case.rejected.N.par.csv/jcb*     | The ensemble of parameter values which correspond to parameters listed in the “parameterdata” section of the PEST control file from a “rejected”/failed upgrade solution iteration.                                                                                                                                                                                                                                                                            |

Table 9.1. CSV and JCB files written by PESTPP-IES. It is assumed that the name of the PEST control file is *case.pst*.

### <a id='s13-3-2' />9.3.2 Non-CSV Output Files

Non-CSV output files written by PESTPP-IES are listed in the following table.

| File                | Contents                                                                                                                                                                              |
|-------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *case.rec*              | The run record file. This echoes information in the PEST control file, and then records a history of the ensemble smoother process. Note that parallel agents write “panther_worker.rec”. |
| *case.rmr*              | Parallel run management record. This file is written if model runs are conducted in parallel.                                                                                             |
| *case.log*              | Performance log. This file records the times at which various processing steps begin and end.                                                                                             |
| *case.rns*              | Binary file used for model run management. This file is typically removed after a successful PESTPP-IES run.                                                                              |
| *case.rnf*              | Binary file containing parameter values of permanently failed model runs. See section 5.4.1. This file persists after a successful PESTPP-IES run.                                        |
| *case.N.res.cov/.jcb*   | (optional) residual covariance matrix saved each iteration.                                                                                                                               |
| *case.N.autoadaloc.mat* | The (optional) localisation matrix yielded by the automatic adaptive localisation process                                                                                                 |
| *case.N.base.par*       | The “base” realisation parameter values for the Nth iteration in a PEST-style par file. Only written if the “base” realisation is available.                                              |
| *case.N.base.rei*       | The “base” realisation simulated values for the Nth iteration in a PEST-style residuals file. Only written if the “base” realisation is available.                                        |

Table 9.2. Non-CSV/JCB files written by PESTPP-IES. It is assumed that the name of the PEST control file is *case.pst*.

## <a id='s13-4' />9.4 Summary of Control Variables

Table 9.3 lists PESTPP-IES control variables. All of these are optional. If a variable is not supplied, a default value is used. The default is shown in parentheses after the name of each variable. Variables discussed in section 5.3.5 of this manual that control parallel run management are not listed in the following table.

The set of control variables may change with time. Refer to the PEST++ web site for the variables used by the latest version of PESTPP-IES.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 33%" />
<col style="width: 14%" />
<col style="width: 52%" />
</colgroup>
<thead>
<tr class="header">
<th><strong>Variable</strong></th>
<th><strong>Type</strong></th>
<th><strong>Role</strong></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td><em>enforce_tied_bounds(false)</em></td>
<td>Boolean</td>
<td>Flag to enforce parameter bounds on any tied parameters. Depending on the ratio between the tied and free parameters, this option can greatly limit parameter changes.</td>
</tr>
<tr class="even">
<td><em>ensemble_output_precision(20)</em></td>
<td>integer</td>
<td>Number of significant digits to use in ASCII format ensemble files.</td>
</tr>
<tr class="odd">
<td><em>ies_accept_phi_fac(1.05)</em></td>
<td>real</td>
<td>The factor (>; 1.0) applied to the previous best mean objective function to determine if the current mean objective function is acceptable.</td>
</tr>
<tr class="even">
<td><em>ies_add_base(true)</em></td>
<td>Boolean</td>
<td>If set to true, instructs PESTPP-IES to include a “realisation” in the initial parameter ensemble comprised of parameter values read from the “parameter data” section of the PEST control file. The corresponding observation ensemble is comprised of measurements read from the “observation data” section of the PEST control file.</td>
</tr>
<tr class="odd">
<td><em>ies_autoadaloc(false)</em></td>
<td>Boolean</td>
<td>Flag to activate automatic adaptive localisation.</td>
</tr>
<tr class="even">
<td><em>ies_autoadaloc_indicator_pars()</em></td>
<td>text</td>
<td>The name of 1 or more parameters to treat as indicator parameters in the automatic adaptive localisation process to help define the level of spurious correlation.</td>
</tr>
<tr class="odd">
<td><em>ies_autoadaloc_sigma_dist(1.0)</em></td>
<td>real</td>
<td>The factor by which a correlation coefficient must exceed the standard deviation of background correlation coefficients to be considered significant.</td>
</tr>
<tr class="even">
<td><em>ies_bad_phi(1.8E308)</em></td>
<td>real</td>
<td>If the objective function calculated as an outcome of a model run is greater than this value, the model run is deemed to have failed.</td>
</tr>
<tr class="odd">
<td><em>ies_bad_phi_sigma(1.8E308)</em></td>
<td>real</td>
<td>If the objective function calculated for a given realisation is greater than the current mean objective function of the ensemble plus the objective function standard deviation of the ensemble times <em>ies_bad_phi_sigma()</em>, that realisation is treated as failed. If negative, its absolute value is treated as the upper quantile for identifying “bad” realisations.</td>
</tr>
<tr class="even">
<td><em>ies_center_on()</em></td>
<td>text</td>
<td>A realisation name that should be used for the ensemble centre in calculating the approximate Jacobian matrix. The realisation name must be in both the parameter and observation ensembles. If not passed, the mean vector is used as the centre. The value “_MEDIAN_” can also be used, which instructs PESTPP-IES to use the median vector for calculating anomalies.</td>
</tr>
<tr class="odd">
<td><em>ies_csv_by_reals(true)</em></td>
<td>Boolean</td>
<td>A flag to save parameter and observation ensemble CSV files by realisation instead of by variable name. If true, each row of the CSV file is a realisation. If false, each column of the CSV file is a realisation.</td>
</tr>
<tr class="even">
<td><em>ies_drop_conflicts(false)</em></td>
<td>Boolean</td>
<td>Flag to remove non-zero weighted observations that are in a prior-data conflict state from the upgrade calculations.</td>
</tr>
<tr class="odd">
<td><em>ies_enforce_bounds(true)</em></td>
<td>Boolean</td>
<td>If set to <em>true</em> PESTPP-IES will not transgress bounds supplied in the PEST control file when generating or accepting parameter realisations, and when adjusting these realisations.</td>
</tr>
<tr class="even">
<td><em>ies_enforce_chglim(false)</em></td>
<td>Boolean</td>
<td>Flag to enforce parameter change limits (via FACPARMAX and RELPARMAX) in a way similar to PEST and PESTPP-GLM (by scaling the entire realisation). Only applied if <em>ies_enforce_bounds</em> is <em>true</em>.</td>
</tr>
<tr class="odd">
<td><em>ies_enif_current_prec(false)</em></td>
<td>Boolean</td>
<td>Estimate the precision from the current ensemble instead of the prior. Requires <em>ies_use_approx(true)</em>. Not used if <em>ies_enif_prec_file</em> is supplied. See section 9.2.12.</td>
</tr>
<tr class="even">
<td><em>ies_enif_graph()</em></td>
<td>text</td>
<td>The name of a square matrix file (JCO/JCB, ASCII matrix or CSV, recognised by extension) whose rows and columns are adjustable parameter names and whose nonzero entries say which parameters are directly related in the prior. The prior precision is estimated on this sparsity pattern from the prior ensemble. Used by <em>ies_use_enif</em>. Every adjustable parameter must appear.</td>
</tr>
<tr class="odd">
<td><em>ies_enif_h_lasso(0.0)</em></td>
<td>real</td>
<td>The L1 penalty used to estimate the sparse parameter-to-observation map H, as a dimensionless fraction of the penalty that would zero the whole row. Used when a graph or precision file is supplied. Without a graph, a value greater than zero also selects the sparse H, with the step taken using <em>parcov_filename</em>. Zero (the default) means a fixed 0.01.</td>
</tr>
<tr class="even">
<td><em>ies_enif_prec_file()</em></td>
<td>text</td>
<td>The name of a square, symmetric, positive definite matrix file (JCO/JCB, ASCII matrix or CSV, recognised by extension) over the adjustable parameters. It is read as the prior precision instead of being estimated, and its sparsity pattern also serves as the graph, so <em>ies_enif_graph</em> is not needed. Used by <em>ies_use_enif</em>.</td>
</tr>
<tr class="odd">
<td><em>ies_enif_resid_inflate(true)</em></td>
<td>Boolean</td>
<td>Inflate the observation noise variance used in the update by the variance that the regressed H fails to explain for each observation. Turning this off is not recommended.</td>
</tr>
<tr class="even">
<td><em>ies_use_prior_scaling(true)</em></td>
<td>Boolean</td>
<td>Use a scaling factor based on the prior parameter distribution when evaluating parameter-to-model-output covariance used in calculation of the randomized Jacobian matrix.</td>
</tr>
<tr class="odd">
<td><em>ies_enif_save_h(false)</em></td>
<td>Boolean</td>
<td>Save the sparse H each iteration as <em>case.N.enif_H.jcb</em>. Only written when a sparse H is estimated (see <em>ies_enif_h_lasso</em>).</td>
</tr>
<tr class="even">
<td><em>ies_enif_shrink(-1.0)</em></td>
<td>real</td>
<td>Ridge added to each local regression when estimating the sparse prior precision, as a fraction of the local variance. If negative, the ridge of each parameter is chosen by cross-validation over the realisations (or set from the ratio of neighbours to realisations if there are fewer than 20 realisations). Not used if <em>ies_enif_prec_file</em> is supplied. Rarely needs changing.</td>
</tr>
<tr class="odd">
<td><em>ies_group_draws(true)</em></td>
<td>Boolean</td>
<td>A flag to draw from the (multivariate) Gaussian prior by parameter/observation groups. This is usually a good idea since groups of parameters/observations are likely to have prior correlation.</td>
</tr>
<tr class="even">
<td><em>ies_initial_lambda()</em></td>
<td>real</td>
<td>The initial Marquardt lambda. The default value is <span class="math inline">\(10^{floor\left( \log_{10}\frac{\mu_{Φ}}{2n} \right)}.\ \ \)</span>If supplied as a negative value, then the abs(ies_initial_lambda) is used as multiplier of the default initial-phi-based value.</td>
</tr>
<tr class="odd">
<td><em>ies_lambda_dec_fac(0.75)</em></td>
<td>real</td>
<td>The factor (<; 1.0) by which to decrease the value of the Marquardt lambda during the next IES iteration if the current iteration of the ensemble smoother process was successful in lowering the mean objective function.</td>
</tr>
<tr class="even">
<td><em>ies_lambda_inc_fac(10.0)</em></td>
<td>real</td>
<td>The factor (>; 1.0) by which to increase the current value of the Marquardt lambda for further lambda testing if the current lambda testing cycle was unsuccessful.</td>
</tr>
<tr class="odd">
<td><em>ies_lambda_mults(0.1,1.0,10.0)</em></td>
<td>real</td>
<td>Comma-separated factors by which to multiply the best lambda from the previous iteration to yield values for testing parameter upgrades during the current iteration.</td>
</tr>
<tr class="even">
<td><em>ies_loc_type(local)</em></td>
<td>text</td>
<td>The form of localisation to apply. Only “local”, meaning local analysis, is supported; “covariance” is deprecated and is reset to local analysis with a warning. Also accepted as <em>ies_localization_type</em>.</td>
</tr>
<tr class="odd">
<td><em>ies_localize_how(parameters)</em></td>
<td>text</td>
<td>Whether the localised solve is decomposed by parameters or by observations. Only “parameters” is supported; “observations” is deprecated and is reset to “parameters” with a warning.</td>
</tr>
<tr class="even">
<td><em>ies_localizer()</em></td>
<td>text</td>
<td>The name of a matrix to use for localisation. The extension of the file is used to determine the type: <em>.mat</em> is an ASCII matrix file, <em>.jcb</em>/<em>.jco</em> signifies use of (enhanced) Jacobian matrix format (a binary format), while <em>.csv</em> signifies a comma-delimited file. Note that adjustable parameters not listed in localisation matrix columns are implicitly treated as “fixed” while non-zero weighted observations not listed in rows of this matrix are implicitly treated as zero-weighted.</td>
</tr>
<tr class="odd">
<td><em>ies_localizer_combine_common(false)</em></td>
<td>Boolean</td>
<td>Merge localiser columns that have the same nonzero pattern into one local solve, the way a parameter group column already is one. Only the pattern matters; the matrix values are not used by the solve. Unchanged results in the approximate form, the group-column result in the full form, and the observation-side factorisation done once per pattern instead of once per parameter.</td>
</tr>
<tr class="even">
<td><em>ies_localizer_forgive_missing(false)</em></td>
<td>Boolean</td>
<td>Tolerate a localiser matrix whose rows or columns name parameters or observations that are not in the active set, rather than stopping. Useful when one localiser is reused across analyses, or when observations are activated part way through. Also accepted as <em>ies_localizer_forgive_extra</em>.</td>
</tr>
<tr class="odd">
<td><em>ies_mda_dec_fac(0.5)</em></td>
<td>real</td>
<td>The factor by which the MDA covariance inflation factor is multiplied each iteration. Only used if <em>ies_use_mda</em> is true.</td>
</tr>
<tr class="even">
<td><em>ies_mda_init_fac(10.0)</em></td>
<td>real</td>
<td>The initial MDA covariance inflation factor. Only used if <em>ies_use_mda</em> is true.</td>
</tr>
<tr class="odd">
<td><em>ies_multimodal_alpha(0.0)</em></td>
<td>real</td>
<td>The fraction of the total ensemble size to use as the local neighbourhood realisations in the multimodal solution process. Must be between 0.0 and 1.0. A value of 0.0 disables the multimodal solution process, and a value of 1.0 is used with <em>ies_multimodal_weight_exponent</em>. Values of 0.1 to 0.25 seem to work well.</td>
</tr>
<tr class="even">
<td><em>ies_multimodal_phi_weight(0.5)</em></td>
<td>real</td>
<td>The relative importance of objective function (phi) value versus parameter-space distance in the composite score used to rank realisations in the multimodal solution process. Must be between 0 and 1. A value of 0.5 (the default) weights the two equally, which recovers the original behaviour; values nearer 1.0 favour phi distance and values nearer 0.0 favour parameter-space distance. Used by both <em>ies_multimodal_alpha</em> and <em>ies_multimodal_weight_exponent</em>.</td>
</tr>
<tr class="odd">
<td><em>ies_multimodal_weight_exponent(0.0)</em></td>
<td>real</td>
<td>Exponent controlling soft, distance-based weighting of realisation contributions when <em>ies_multimodal_alpha</em> is 1.0 (that is, when a local neighbourhood subset is not being used). Larger values more strongly down-weight realisations that have a lower composite score – in combined parameter-space and objective-function distance – from the realisation being upgraded, approaching the behaviour of the local neighbourhood subset; a value of 0.0 (the default) weights all realisations equally and recovers the standard solution. Ignored when <em>ies_multimodal_alpha</em> is less than 1.0.</td>
</tr>
<tr class="even">
<td><em>ies_n_iter_reinflate(0)</em></td>
<td>integer</td>
<td>The number of iterations between covariance reinflation cycles. A value of 0 (the default) does not reinflate the parameter covariance. This argument can also be a sequence of integers, one number of iterations per reinflation cycle. See section 9.1.15.</td>
</tr>
<tr class="odd">
<td><em>ies_no_noise(true)</em></td>
<td>Boolean</td>
<td>Flag to not generate and use realisations of measurement noise. If set as <em>true</em>, including <em>obscov</em> or <em>ies_observation_ensemble</em> will result in an error.</td>
</tr>
<tr class="even">
<td><em>ies_num_reals(50)</em></td>
<td>integer</td>
<td>The number of realisations to draw in order to form parameter and observation ensembles.</td>
</tr>
<tr class="odd">
<td><em>ies_num_threads(-1)</em></td>
<td>integer</td>
<td>The number of threads to use during the localised upgrade solution process, the automatic adaptive localisation process. If the localiser contains many (>;10K) rows, then multithreading can substantially speed up the upgrade calculation process. <em>ies_num_threads()</em> should not be greater than the number of physical cores on the host machine.</td>
</tr>
<tr class="even">
<td><em>ies_observation_ensemble()</em></td>
<td>text</td>
<td>The name of a CSV or JCO/JCB file (recognised by its extension) containing user-supplied observation plus noise realisations comprising the observation plus noise ensemble. If this keyword is omitted, PESTPP-IES generates the observation plus noise ensemble itself.</td>
</tr>
<tr class="odd">
<td><em>ies_ordered_binary(true)</em></td>
<td>Boolean</td>
<td>Flag to write control-file-ordered binary ensemble files. Only used if <em>save_binary</em> is true. If false, hash-ordered binary files are written – for very high dimensional problems, writing unordered binary can save lots of time. If not passed and number of parameters >; 100K, then <em>ies_ordered_binary</em> is set to false.</td>
</tr>
<tr class="even">
<td><em>random_seed(358183147)</em></td>
<td>unsigned integer</td>
<td>Seed for the random number generator. Also accepted as <em>rand_seed</em>.</td>
</tr>
<tr class="odd">
<td><em>ies_pdc_sigma_distance(-1.0)</em></td>
<td>real</td>
<td>The number of standard deviations from the mean used in checking for prior-data conflict. If it is not positive, an observation is in conflict when the range of its prior simulated values does not overlap the range of its observed values plus noise.</td>
</tr>
<tr class="even">
<td><em>ies_phi_factor_file</em></td>
<td>text</td>
<td>A two-column ASCII file that contains observation group “tags” and phi factors. Used to internally adjust weights to implement a balanced objective function using the mean residuals from the initial ensemble. If <em>ies_center_on()</em> identifies a different realisation to centre the ensemble on for upgrades, that residuals of the identified realisation are used instead of the mean to adjust weights.</td>
</tr>
<tr class="odd">
<td><em>ies_phi_factors_by_real(false)</em></td>
<td>Boolean</td>
<td>A flag to use internal weight balancing for each realisation. This option should be used in conjunction with the multi-modal solution process.</td>
</tr>
<tr class="even">
<td><em>ies_reg_factor(0.0)</em></td>
<td>real</td>
<td>Regularisation objective function as a fraction of measurement objective function when constraining parameter realisations to respect initial values.</td>
</tr>
<tr class="odd">
<td><em>ies_reinflate_factor(1.0)</em></td>
<td>real</td>
<td>A scaling factor between 0 and 1 to reduce the variance of the prior parameter ensemble anomalies before translating them to the current parameter ensemble mean vector.</td>
</tr>
<tr class="even">
<td><em>ies_reinflate_multimodal_alpha</em></td>
<td>real</td>
<td>The <em>ies_multimodal_alpha</em> to use in each reinflation cycle, one entry per cycle; the last entry is held for any remaining cycles. Each entry must be between 0.0 and 1.0, and 0.0 turns the multimodal solve off for that cycle. Overrides <em>ies_multimodal_alpha</em> when supplied. For example “0.0,0.25” runs the standard update until the first reinflation and the multimodal update after it. See sections 9.1.14 and 9.1.15.</td>
</tr>
<tr class="odd">
<td><em>ies_reinflate_num_reals</em></td>
<td>integer</td>
<td>The number of realisations to use between reinflation cycles.  If negative, new realisations are drawn from the current ensemble.</td>
</tr>
<tr class="even">
<td><em>ies_reinflate_solver()</em></td>
<td>text</td>
<td>The solver to use in each reinflation cycle, one entry per cycle; the last entry is held for any remaining cycles. Accepted values are “ies”, “esmda” and “enif”. Overrides <em>ies_use_mda</em> and <em>ies_use_enif</em> when supplied. For example “ies,enif” runs the standard update until the first reinflation and the ensemble information form after it. See sections 9.1.15 and 9.1.16.</td>
</tr>
<tr class="odd">
<td><em>ies_reinflate_structnoise_frac(0.0)</em></td>
<td>real</td>
<td>The fraction of the irreducible residual variance added to the noise realisations as structural noise, one entry per reinflation, walked like <em>ies_reinflate_factor</em> (last entry held). The residuals are captured at the first reinflation with a non-zero entry; a negative entry recaptures them at that reinflation and uses the magnitude as the fraction. 0.0 turns it off for that reinflation, and entirely if every entry is 0.0. PESTPP-IES only: PESTPP-DA reads it but does not use it. Experimental; see section 9.1.17.</td>
</tr>
<tr class="even">
<td><em>ies_restart_observation_ensemble()</em></td>
<td>text</td>
<td>The name of a CSV or JCO/JCB file (recognised by its extension) containing model outputs calculated using a parameter ensemble. If it reads this file, PESTPP-IES does not calculate these itself, proceeding to upgrade calculations instead.</td>
</tr>
<tr class="odd">
<td><em>ies_restart_parameter_ensemble()</em></td>
<td>text</td>
<td>The name of a CSV or JCO/JCB file (recognised by its extension) containing a parameter ensemble that corresponds to the <em>ies_restart_observation_ensemble()</em>. This option requires that the <em>ies_restart_observation_ensemble(</em>) control variable also be supplied. This ensemble is only used in the calculation of the regularisation component of the objective function for a restarted PESTPP-IES analysis.</td>
</tr>
<tr class="even">
<td><em>ies_run_realname</em></td>
<td>text</td>
<td>The name of a parameter realisation in an external parameter ensemble file to run. Only used if noptmax = -2.</td>
</tr>
<tr class="odd">
<td><em>ies_save_binary(false)</em></td>
<td>Boolean</td>
<td>A flag to save parameter and observation ensembles in binary (i.e., JCB) format instead of CSV format.</td>
</tr>
<tr class="even">
<td><em>ies_save_lambda_ensembles(false)</em></td>
<td>Boolean</td>
<td>Save a set of CSV or JCB files that record parameter realisations used when testing different Marquardt lambdas.</td>
</tr>
<tr class="odd">
<td><em>ies_save_rescov(false)</em></td>
<td>Boolean</td>
<td>Flag to save the iteration-level residual covariance matrix. If <em>ies_save_binary</em> is True, then a binary format file is written, otherwise an ASCII format (.cov) file is written. The file name is case.N.res.cov/.jcb. Note that this functionality does not scale beyond about 20,000 non-zero-weighted observations</td>
</tr>
<tr class="even">
<td><em>ies_structnoise_deweight(false)</em></td>
<td>Boolean</td>
<td>Also lower each observation weight by its irreducible residual variance at each reinflation where <em>ies_reinflate_structnoise_frac</em> is non-zero, in the weight ensemble and the control file weights. Weights are never increased. Has no effect on the ESMDA solve. Experimental; see section 9.1.17.</td>
</tr>
<tr class="odd">
<td><em>ies_structnoise_em(false)</em></td>
<td>Boolean</td>
<td>Build the structural correction on the excess of each observation's captured residual variance over the user's noise variance (taken from the noise realisations, not the weights), max(0, s<sup>2</sup> − σ<sup>2</sup>), instead of the whole residual variance. This is the EM update of the structural noise level; <em>ies_reinflate_structnoise_frac</em> scales it. Experimental; see section 9.1.17.</td>
</tr>
<tr class="even">
<td><em>ies_subset_how(random)</em></td>
<td>text</td>
<td>How to select the subset of realisations for objective function evaluation during upgrade testing. Valid values are “first”, “last”, “random”, “phi_based” and “strat_random”.</td>
</tr>
<tr class="odd">
<td><em>ies_subset_size(-10)</em></td>
<td>integer</td>
<td>Number of realisations used in testing and evaluation of different Marquardt lambdas. If supplied as a negative value, then abs(<em>ies_subset_size</em>) is treated as a percentage of the current ensemble size, so that the subset size follows the size of the ensemble.</td>
</tr>
<tr class="even">
<td><em>ies_update_by_reals(false)</em></td>
<td>Boolean</td>
<td>Flag to indicate whether or not to update each realisation according to its phi reduction when the ensemble mean phi meets the reduction criteria. Realisations that improve are always kept when the ensemble mean phi does not meet the criteria, independent of this flag.</td>
</tr>
<tr class="odd">
<td><em>ies_upgrades_in_memory(true)</em></td>
<td>Boolean</td>
<td>Flag to hold parameter upgrade ensembles in memory during testing. If false, parameter ensembles are saved to disk during testing and the best-phi ensemble is loaded from disk after testing, which can reduce memory pressure for very high dimensional problems. If not supplied and the number of parameters is greater than 100,000, it is set to false.</td>
</tr>
<tr class="even">
<td><em>ies_use_approx(true)</em></td>
<td>Boolean</td>
<td>Use complex or simple formula provided by Chen and Oliver (2013) for calculation of parameter upgrades. The more complex formula includes a function which constrains parameter realisations to respect prior means and probabilities.</td>
</tr>
<tr class="odd">
<td><em>ies_use_empirical_prior(false)</em></td>
<td>Boolean</td>
<td>Use an empirical, diagonal parameter covariance matrix for certain calculations. This matrix is contained in a file whose name is provided with the <em>ies_parameter_ensemble()</em> keyword.</td>
</tr>
<tr class="even">
<td><em>ies_use_enif(false)</em></td>
<td>Boolean</td>
<td>Use the ensemble information form (experimental) in place of the standard update. Requires a prior: <em>parcov_filename</em>, <em>ies_enif_graph</em> or <em>ies_enif_prec_file</em>. See sections 9.1.16 and 9.2.12.</td>
</tr>
<tr class="odd">
<td><em>ies_use_mda(false)</em></td>
<td>Boolean</td>
<td>Flag to use the (optionally iterative) Kalman update equation – the number of data assimilation iterations is controlled by NOPTMAX; NOPTMAX = 1 and <em>ies_use_mda(true)</em> results in the standard ensemble smoother Kalman update. If false, the GLM iterative ensemble smoother equation is used.</td>
</tr>
<tr class="even">
<td><em>ies_use_phi_lambda_iters(false)</em></td>
<td>Boolean</td>
<td>Flag to recalculate the Marquardt lambda from the current mean objective function at each iteration, instead of only for the first iteration.</td>
</tr>
<tr class="odd">
<td><em>ies_use_prior_scaling(true)</em></td>
<td>Boolean</td>
<td>Use a scaling factor based on the prior parameter distribution when evaluating parameter-to-model-output covariance used in calculation of the randomised Jacobian matrix.</td>
</tr>
<tr class="even">
<td><em>ies_verbose_level(1)</em></td>
<td>integer</td>
<td>The level of diagnostic output provided by PESTPP-IES, from 0 to 3 (larger values are reset to 3). If greater than 1, intermediate matrices are saved to ASCII files. This can require a considerable amount of storage.</td>
</tr>
<tr class="odd">
<td><em>ies_weight_ensemble()</em></td>
<td>text</td>
<td>The name of a CSV or JCO/JCB file (recognised by its extension) containing user-supplied weight vectors for each realisation. Supplying a value required specification of <em>ies_obs_en</em> as well. If this keyword is omitted, PESTPP-IES uses the weight vector in the control file for all realisations. Only used for upgrade calculations with <em>ies_multimodal_alpha</em> or with a non-localized solve centered on a specific realisation <em>ies_center_on</em>. Otherwise used for phi reporting, lambda selection and bad-phi dropping only. This is an experimental feature.</td>
</tr>
<tr class="even">
<td><em>lambda_scale_fac(0.75,1.0,1.1)</em></td>
<td>real</td>
<td>Comma-separated line search factors along parameter upgrade directions computed using different Marquardt lambdas.</td>
</tr>
<tr class="odd">
<td><em>obscov()</em></td>
<td>text</td>
<td>The name of a file containing the observation noise covariance matrix. This can be a parameter uncertainty file (extension <em>.unc</em>), a covariance matrix file (extension <em>.cov</em>) or a binary JCO or JCB file (extension <em>.jco</em> or <em>.jcb</em>). Please see the section on this matrix above to understand the implications of using this matrix</td>
</tr>
<tr class="even">
<td><em>par_sigma_range(4.0)</em></td>
<td>real</td>
<td>The difference between a parameter’s upper and lower bounds expressed as standard deviations.</td>
</tr>
<tr class="odd">
<td><em>parcov()</em></td>
<td>text</td>
<td>The name of a file containing the prior parameter covariance matrix. This can be a parameter uncertainty file (extension <em>.unc</em>), a covariance matrix file (extension <em>.cov</em>) or a binary JCO or JCB file (extension <em>.jco</em> or <em>.jcb</em>).</td>
</tr>
<tr class="even">
<td><em>random_seed(358183147)</em></td>
<td>unsigned integer</td>
<td>Seed for the random number generator. Also accepted as <em>rand_seed</em>.</td>
</tr>
<tr class="odd">
<td><em>save_dense(false)</em></td>
<td>Boolean</td>
<td>Flag to save ensembles in a “dense” binary format, which in contrast to the sparse binary format of jcb/jco. Ensemble files will be given a “.bin” extension. These files can be read by PESTPP-IES (for restarting) and by pyEMU. This option only applies if <em>ies_save_binary</em> is true.</td>
</tr>
<tr class="even">
<td><em>tie_by_group(false)</em></td>
<td>Boolean</td>
<td>Flag to tie all adjustable parameters together within each parameter group. Initial parameter ratios are maintained as parameters are adjusted. Parameters that are designated as already tied, or that have parameters tied to them, are not affected.</td>
</tr>

</tbody>
</table>

Table 9.3. PESTPP-IES control variables. Parallel run management variables can be supplied in addition to these; see section 5.3.5.

# <a id='s14' />10. PESTPP-SWP

## <a id='s14-1' />10.1 Introduction

PESTPP-SWP runs a model using a suite of parameter fields. Parameter values that comprise these fields are supplied in a comma-delimited file (i.e., a CSV file) or in a binary (enhanced) Jacobian matrix file (i.e., a JCO or JCB file). PESTPP-SWP records the values of model outputs calculated using these parameter fields in another CSV file, together with objective function components calculated from these outputs. The PEST control file which PESTPP-SWP reads informs it of observation values, observation weights, observation groups, and the setting of the PESTMODE control variable. If PESTMODE is set to “regularisation”, then PESTPP-SWP calculates a regularisation objective function in addition to the measurement objective function.

On most occasions of PESTPP-SWP usage, model runs are conducted in parallel. PESTPP-SWP gives a modeller easy access to parallel model runs for any purpose. Much of the functionality available through PyEMU uses PESTPP-SWP to undertake parallel model runs and bases its calculations on their outcomes.

## <a id='s14-2' />10.2 Using PESTPP-SWP

As usual, variables which control how PESTPP-SWP operates must be placed in a PEST control file whose name is supplied on its command line; these variables should appear on lines that begin with the “++” character string or as keywords in the enhanced control file format (see Section 4.18).

PESTPP-SWP is directed to a CSV, JCO/JCB, or BIN (dense binary) input file through the value supplied for its *sweep_parameter_csv_file* control variable; the type of file is recognised by its extension. A CSV file must have as many columns as there are parameters featured in the PEST control file, plus one extra column on the left. The first column is reserved for the user-supplied realisation name. Parameter and realisations names are provided in a JCB or JCO file according to the respective protocols of these files. A dense binary file can be written by pyEMU. Unlike the Jacobian formats, which must be read in their entirety, it allows chunks of runs to be read.

The number of realisations contained in a user-prepared PESTPP-SWP input file depends on the number of parameter sets for which model runs are required. Realisation names are chosen by the user. PESTPP-SWP carries out one model run for each realisation.

Parameter names provided in the parameter file must correspond to those that are featured in a PEST control file.

If the *sweep_parameter_file* control variable does not appear in the PEST control file that is cited on the PESTPP-SWP command line, PESTPP-SWP assumes an input file named *sweep_in.csv*.

Note the following.

- If, in the PEST control file read by PESTPP-SWP, a particular parameter is tied to another parameter (i.e., a parent parameter), PESTPP-SWP insists that the child/parent ratio is respected in the user-supplied CSV file. If it is not respected, it alters the value of the child parameter accordingly.

- If a parameter is fixed in the PEST control file, and the value provided for that parameter in the CSV or JCO/JCB file differs from that in the PEST control file, the value in the CSV or JCO/JCB file overrides the value in the PEST control file.


PESTPP-SWP can fill in values for fixed and tied parameters if these are missing from its input file. It can also provide values for other missing parameters if the *sweep_forgive* control variable is set to *true*. These missing values are taken from the PEST control file which is read by PESTPP-SWP.

PESTPP-SWP writes a model output file whose name is provided through the *sweep_output_csv_file* control variable. If this variable is not provided, PESTPP-SWP employs the name *sweep_out.csv*. The file extension determines the format: CSV or BIN (dense binary). This file contains input and output run identifiers, objective function information, and the simulated value for each control file “observation” for each run. Note that, by default, PESTPP-SWP will not calculate the contribution of prior information equations to the total objective function reported in the sweep output file. This can be overridden with the *sweep_include_regul_phi* option.

The control variable *sweep_chunk* pertains to parallelisation of model runs. Runs are done in bundles of size *N*, where *N* is the value supplied for this variable (500 by default). *N* should be a multiple of the number of agents available for model runs.

PESTPP-SWP can be particularly useful if users need complete model output files for a given set of runs. In this case, the file transfer capabilities of the parallel run manager can be used with PESTPP-SWP to run a sweep of parameter values and model output files can be transferred back to the master directory.

## <a id='s14-3' />10.3 Summary of Control Variables

Table 10.1 tabulates PESTPP-SWP control variables. All variables are optional. Defaults are in parentheses after the variable name. Variables discussed in section 5.3.5 that control parallel run management are not listed in this table.


| Variable                             | Type | Role                                                                                                                                                                                                                                                |
|------------------------------------------|----------|---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *enforce_tied_bounds(false)* | Boolean | Flag to enforce parameter bounds on tied parameters. |
| *sweep_chunk(500)* | integer | The number of runs queued for the run manager at one time. Each chunk is read, run and written as a single batch. |
| *sweep_forgive(false)* | Boolean | If *true*, PESTPP-SWP provides values for parameters missing from the *sweep_parameter_csv_file* file, taking them from the PEST control file. |
| *sweep_include_regul_phi(false)* | Boolean | Flag to include the contribution of prior information equations in the total objective function reported in the sweep output file. |
| *sweep_output_csv_file(sweep_out.csv)* | text | The file written by PESTPP-SWP. A *.bin* extension selects dense binary format; any other extension gives CSV. |
| *sweep_parameter_csv_file(sweep_in.csv)* | text | The file that lists the parameter values used for model runs. The extension selects the format: *.csv*, *.jcb* or *.jco* (binary Jacobian-type file), or *.bin* (dense binary). |
| *tie_by_group(false)*                    | Boolean  | Flag to tie all adjustable parameters together within each parameter group. Initial parameter ratios are maintained as parameters are adjusted. Parameters that are designated as already tied, or that have parameters tied to them, are not affected. |

Table 10.1. PESTPP-SWP control variables. Parallel run management variables can be supplied in addition to these; see section 5.3.5

# <a id='s14b' />11. PESTPP-PSO

## <a id='s14-4' />11.1 Introduction

**Publications**
A complete description of the background on PESTPP-PSO (Particle Swarm Optimisation within PEST++) and its basic operation can be found in *Siade et al*, (2019), along with three benchmark problems and two real-world case studies. Therefore, this manual will instead provide a more detailed description on how to implement the software. The reader is also referred to the work by *Coello et al*, (2004) for an additional detailed description on the multi-objective (Pareto) optimisation framework that formed the basis of the corresponding method employed in this software.

Environmental models can be highly nonlinear due to the necessity for some of these models to simulate complex processes. For example, a particular groundwater study may require the explicit simulation of coupled physical groundwater flow, transport and biogeochemical processes in order to manage a contaminant plume. Such models can be difficult to implement within an optimisation framework, e.g., calibration, enhanced remediation design, etc., due to the nonlinear, and sometimes combinatorial, nature of these models. As a result, decision-makers often have to resort to heuristic optimisation techniques to solve their problems. Similar to the Differential Evolution (DE) method discussed later in this document, Particle Swarm Optimisation (PSO) is an evolutionary algorithm that offers a great deal of flexibility when dealing with “difficult” models. Like DE, PSO is less susceptible to entrapment in local minima, and does not require the numerical approximation of derivatives. However, also like DE, the model run requirements are often far greater than that for gradient based techniques.

PSO, in its most basic form, i.e., as a single-objective optimisation algorithm, is extremely simple and was first presented by *Eberhart and Kennedy* (1995). However, even though basic PSO is simple, it is also relatively flexible and can handle general nonlinear/nonconvex objective functions and inequality constraints (the reader is referred to *Siade et al*, (2019) for more details on how inequality constraints are handled). PSO is therefore not restricted to linear objective functions or constraints, and can potentially solve any general nonlinear programming problem,

minimise *f<sub>0</sub>(x),* subject to *fi(x)* less than or equal to *b<sub>i,</sub> i* = 1,…,m (11.1)

where, **x** is a vector of decision variables (which could be model parameters as part of a calibration exercise, or the groundwater extraction rates for management optimisation, or etc.), *f*<sub>0</sub> is a scalar objective function, and *f<sub>i</sub>* is a scalar constraint function.

While PSO is effective for solving single-objective nonlinear programming problems as in equation 11.1, its true power actually lies mainly in its ability to handle multi-objective optimisation problems, integer programming problems, and potentially many other applications like posterior predictive uncertainty quantification. This document will focus on the use of PSO for multi-objective optimisation. Multi-objective optimisation involves the evaluation of a Pareto front, which graphically illustrates the trade-off in one objective function over another objective function(s). This can be useful to decision-makers as real-world management problems rarely consist of only a single objective, and furthermore, multi-objective optimisation can be used as a hypothesis testing mechanism or as means of incorporating prior knowledge about parameter values into the model calibration process.

The multi-objective optimisation version of PSO (MOPSO) is included in PESTPP-PSO and is fundamentally based upon the basic form of PSO; however, the conceptualisation and logical aspects of its operation are relatively complex, and the reader is referred to *Siade et al*, (2019) for these technical details. Generally, multi-objective optimisation is formulated similarly to the optimisation problem in equation 11.1; however, there are now more than one objective function,

minimise {*f*i(x),…,*f<sub>n</sub>*(x)}, subject to *fi(x) i* = n+1,…,m (11.2)

where, *n* is the number of objective functions for which a Pareto front is evaluated (currently PESTPP-PSO is limited to two objective functions, but future developments are under way to increase this number), *m* is the total number of objectives (that is, there are *m* – *n* constraints).

When filling a Pareto front with a discrete set of non-dominated solutions, PSO becomes very efficient due its ability to “swarm” across the Pareto front, along with the memory-like properties of the swarm itself, which are maintained within a *repository*. In contrast to the single-objective basic form of PSO, which requires numerous simulation-model runs for convergence relative to other gradient-based algorithms, MOPSO on the other hand, is likely to be more efficient than other multi-objective optimisation algorithms available.

The use of PSO for integer programming can be seen throughout the clinical trials literature with applications in experimental design. Integer programming via PSO is not yet included in this version of PESTPP-PSO, but remains a topic of future development. Additionally, the use of PSO in a Monte Carlo context for predictive uncertainty quantification also remains a topic of future development.

**Basic**
PSO is an evolutionary algorithm that operates on the socio-cognitive behaviour of individuals within a swarm. Individuals, or particles, “move” within decision space based on three components, (1) the momentum of the movement from the previous iteration, (2) the location in decision space that has had the best performance for that particle so far, in terms of the objective function as defined by equation 11.1 (cognitive component), and (3) the location in decision space associated with the best performance observed by the entire swarm thus far (social component). A particle’s position in decision space is simply defined as the vector of values for the decision variables currently assigned to that particle. The term “decision variables” is used here to indicate that PSO is applicable to any form of optimisation problem, e.g., calibration, management, design, etc., and therefore “parameters” are considered decision variables as well. The movement (or velocity) of a particle at a particular iteration, *t* + 1, is defined as,

v<sub>ij</sub><sup>(t+1)</sup> = ω<sup>(t)</sup>v<sub>ij</sub><sup>(t)</sup> + c<sub>1</sub>r<sub>1</sub>(z<sub>ij</sub><sup>(t)</sup> – p<sub>ij</sub><sup>(t)</sup>) + c<sub>2</sub>r<sub>2</sub>(z<sub>ig</sub><sup>(t)</sup> – p<sub>ij</sub><sup>(t)</sup>)  (11.3)  <br>
where, subscript *i* denotes the decision variable index, subscript *j* denotes the particle index, *v* is the velocity, ω is the inertia, *c*<sub>1</sub> is the cognitive constant, *c*<sub>2</sub> is the social constant, *r* is a random value taken from the interval \[0,1\], *z<sub>ij</sub>* is the best position observed by particle *j* for parameter *i* (often referred to as the personal best or “*p*-best” position for particle *j*), *g* is the index of the best *p*-best position in the swarm or neighbourhood (often referred to as the global best, or “*g*-best” position), and *p* represents the current position of the particle in decision space.

The basic single-objective PSO algorithm proceeds by updating each particle’s position by adding the velocity according to equation 11.3 to each particle’s position iteratively until the particles have “stopped moving”, or a specified number of iterations have commenced. Defining the point where particles stop moving can be based on multiple criteria – the reader is referred to the definitions of the control variables for PESTPP-PSO for more details. Additionally, the swarm must be initialised (iteration 0), which can be done automatically via PESTPP-PSO or externally as the user desires (see the INITP control variable and section 11.2.3)

While basic PSO can approach such a problem, like all other optimisation methods, if the problem is nonconvex it cannot guarantee a globally optimal solution. However, its global search approach to optimisation makes it very effective at avoiding local minima. It is also important to point out that, like other evolutionary algorithms, the number of iterations required for convergence can be relatively high. This can be mitigated somewhat through the choice of values for inertia and the social and cognitive constants. It is recommended that one begin with a relatively high value for inertia (e.g., 0.7) and gradually lower the inertia over successive iterations, perhaps as low as 0.4. Another factor affecting convergence is the swarm size; the larger the swarm the faster the convergence. However, there comes a point where the speed-up in this trade-off diminishes; from the author’s experience this occurs somewhere around a swarm size of 50, but may still be problem-specific. See the sections regarding the use of this software for more details on how to manage these control variables.

### <a id='s14-4-1' />11.1.1 Multi-Objective Particle Swarm Optimisation

Multi-objective optimisation studies often have numerous factors to consider, and some of these factors may be considered objectives (a Pareto front is desired for their trade-offs), or they may be considered as constraints (they are given a limit for which they cannot exceed). Generally, one could consider constraints as objectives in this context, as they can be mixed and matched depending on the perspective of the optimisation problem (equation 11.2). Additionally, the upper limit of the constraints may be perturbed slightly to examine its effects on the Pareto front; such constraints are often referred to as epsilon (ε) constraints.

Most multi-objective optimisation problems in practice generally do not consider more than three objective functions when mapping a Pareto front. This is because higher-dimensional problems suffer from the “curse of dimensionality”, which often requires an infeasible number of model simulations in order to adequately span the front. Additionally, Pareto fronts with a dimension higher than three are difficult to visualise and hence, difficult to use for decision-support. Arguably, most studies can get by with just a two-dimensional Pareto front, with the remaining factors, or objectives, being handled as ε-constraints (see *Siade et al*, (2019) for a real-world example of this process).

MOPSO, like most multi-objective optimisation algorithms in use today, approximates the Pareto front using a discrete set of *non-dominated* decision-variable vectors (or decision vectors). A non-dominated decision vector is a position in decision space that is not dominated by any other position in decision space. That is, there is no other feasible decision vector that performs better than a non-dominated decision vector for all objective functions. In other words, a non-dominated solution will perform better than all other positions in decision space for at least one of its objective functions. The set of all non-dominated decision vectors therefore forms the weakly Pareto optimal set, and their associated objective function values form the Pareto front.

The MOPSO algorithm employed in this software determines the Pareto optimal set iteratively, beginning with an initial swarm population. The initial swarm is executed through the simulation model and the set of non-dominated decision vectors amongst the initial swarm is stored in a *repository*. Then, MOPSO will update the swarm, according to a modified PSO method, and check the dominance relationships between the swarm and the repository (*Siade et al*, 2019). If new decision vectors are obtained that are non-dominated (thus far), they will be added to the repository, and conversely, if decision vectors in the repository become dominated by those in the swarm, they will be discarded. This repeats for a desired number of iterations. At each iteration, the repository objectives and decision vectors are stored to their associated output files (see section 11.3).

### <a id='s14-4-2' />11.1.2 Decision Variable Transformations

Currently, the decision variables (which could consist of parameter values, for example) have a pre-defined transformation status. This status is referred to as *eqlog*, which allows for logarithmic transformation, but with different logarithmic bases for each of the decision variables. The decision variable with the greatest difference between upper and lower bounds (in terms of magnitude) is assigned a logarithm base of 10 during transformation. This is equivalent to the *log* option employed in much of the PEST and PEST++ suite for the variable PARTRANS. The logarithm base for the remaining decision variables are set such that the transformed range for those variables is equivalent to that of the widest one, whose aforementioned base is 10. This ensures that the variability of all transformed decision variables appears exactly the same to the PSO procedure, which enhances overall performance. This could result in some decision variables essentially having no transformation (equivalent to *none* for PARTRANS) or even some variables experiencing an expansion effect, where their transformed range is wider than the original one. Please see *Siade et al*, (2019) for more details.

## <a id='s14-5' />11.2 Using PESTPP-PSO

### <a id='s14-5-1' />11.2.1 General

PESTPP-PSO was developed using the FORTRAN interface provided within the PEST++ source code. Currently, PESTPP-PSO is only designed to operate in parallel, and the command to execute the “manager” is as follows (which differs slightly from the other PEST++ calling programs),

| pestpp-pso case*.*pst port |
|----------------------------|

where, *case* represents the base name for the modelling study and *port* is the port number over which communications occur (please see previous documentation in this manual on the general usage of PEST++, e.g., chapter 5). The main control file follows the format of a standard PEST control file (see chapter 4). The calling program, PESTPP-PSO, will obtain most of the data regarding the optimisation problem from this PEST control file. That is, it will collect some control, parameter and observation data; Figure 11.1 displays which data is actually used by PESTPP-PSO (shaded in grey). Some of this differs from most other PEST++ programs. PESTPP-PSO is designed to be compatible with PEST and its utilities (e.g., PESTCHEK). So, even if PESTPP-PSO is not using some of the variables listed in Figure 11.1, a dummy value must be entered in their place; this can be anything the user wants so long as it’s consistent with the format of the variable as defined by PEST (i.e., the dummy value for an integer variable should still be an integer, a character string should be a character string, etc.).

PESTPP-PSO must use another PEST++ calling program to initiate the “agents”. PESTPP-GLM is recommended for this (see chapter 5). In addition to the information contained in the main control file, PESTPP-PSO will need additional PSO-specific control variables. These will be contained in a separate PSO control file, which is defined by entering a line in the main control file that provides the path to the PSO specs file, and begins with the “++” identifier, i.e.,

++PSO(*case*.pso)

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>pcf<br>
* control data<br>
<mark>RSTFLE PESTMODE</mark><br>
<mark>NPAR NOBS NPARGP NPRIOR NOBSGP</mark><br>
<mark>NTPLFLE NINSFLE</mark> PRECIS DPOINT<br>
RLAMBDA1 RLAMFAC PHIRATSUF PHIREDLAM NUMLAM<br>
RELPARMAX FACPARMAX FACORIG<br>
PHIREDSWH<br>
<mark>NOPTMAX PHIREDSTP NPHISTP</mark> NPHINORED RELPARSTP NRELPAR<br>
ICOV ICOR IEIG<br>
* singular value decomposition<br>
SVDMODE<br>
MAXSING EIGTHRESH<br>
EIGWRITE<br>
* parameter groups<br>
<mark>PARGPNME</mark> INCTYP DERINC DERINCLB FORCEN DERINCMUL DERMTHD<br>
(<em>one such line for each parameter group</em>)<br>
* parameter data<br>
<mark>PARNME</mark> PARTRANS PARCHGLIM <mark>PARVAL1 PARLBND PARUBND PARGP SCALE OFFSET</mark> DERCOM<br>
(<em>one such line for each parameter</em>)<br>
<mark>PARNME PARTIED</mark><br>
(<em>one such line for each tied parameter</em>)<br>
* observation groups<br>
<mark>OBGNME</mark><br>
(<em>one such line for each observation group</em>)<br>
* observation data<br>
<mark>OBSNME OBSVAL WEIGHT OBGNME</mark><br>
(<em>one such line for each observation</em>)<br>
* model command line<br>
<mark>COMLINE</mark><br>
(<em>one such line for each model command line</em>)<br>
* model input<br>
<mark>TEMPFLE INFLE</mark><br>
(<em>one such line for each template file</em>)<br>
* model output<br>
<mark>INSFLE OUTFLE</mark><br>
(<em>one such line for each instruction file</em>)<br>
* prior information<br>
<mark>PILBL PIFAC * PARNME + PIFAC * log(PARNME) ... = PIVAL WEIGHT OBGNME</mark><br>
(<em>one such line for each article of prior information</em>)<br>
* regularization<br>
PHIMLIM PHIMACCEPT [FRACPHIM]<br>
WFINIT WFMIN WFMAX<br>
WFFAC WFTOL [IREGADJ]<br>
++<br>
<mark>++PSO(case.pst)</mark><br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 11.1. Variables comprising a minimalist PEST control file (see Figure 4.1), where the control variables used by PESTPP-PSO are shaded in grey. Note that the very last line designates the PSO control file.

### <a id='s14-5-2' />11.2.2 Estimation Mode

The algorithm employed in *estimation* mode is equivalent to the very basic form of PSO originally introduced by *Eberhart and Kennedy* (1995). Much of the basic mechanics of the algorithm can be summarised by equation 11.3. The PSO control file for estimation mode will have a format as follows (“\*” sections can be in any order),

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* control data<br>
RSTPSO NOBJGP NCON NFORG VERBOSE<br>
NPOP C1 C2 ISEED<br>
INITP VMAX IINERT FINERT INITER<br>
NEIBR NNEIBR<br>
* objective data<br>
OBJNME OBJMETH<br>
* constraint data<br>
CONNME CONMETH UPLIM<br>
(<em>one such line for each constraint function</em>)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 11.2. Variables comprising the PESTPP-PSO control file containing PSO-specific control variables (in estimation mode).

The PSO-specific control variables for *estimation* mode are discussed in the following.

*RSTPSO*

This is an integer variable that controls whether or not the current simulation is being restarted from a previous one. A value of 0 indicates that the simulation is new and not a restart, and a value of 1 indicates that this run is being restarted. In order to restart a PSO simulation, the RSTFLE option in the PEST control file of the previous PSO simulation must have been set to “restart”. This instructs PESTPP-PSO to create a *case.rst* file that is necessary for a restart later on.

*NOBJGP*

The number of objective functions (integer). This must be 1 in estimation mode.

*NCON*

The number of inequality constraints (integer).

*NFORG*

Since PESTPP-PSO is derivative-free, it can continue to operate even if some of the model runs fail. This integer variable informs PESTPP-PSO how many model-run failures are allowed at each iteration. This value should be set such that it is consistent with the swarm population size. For example, if the population size is 100, a good value for NFORG might be 30 or less.

*VERBOSE*

This is an integer flag that controls the level of output being written to the record file at each iteration. A value of 2 will write everything PESTPP-PSO is designed to output. A value of 1 will write all the objective function details of the swarm, but will not write the particle positions of the swarm (which is convenient if the investigation has a large number of decision variables or parameters). A value of 0 will suppress all output from the swarm at each iteration and will only provide the global details, such as iteration number, *g*-best objective value, etc.

*NPOP*

This is an integer variable for the population size of the swarm. This value will depend heavily on model run-time and the number of computer cores available. For example, if the run-time is short, say 5 min, one may want to use a large swarm. However, this swarm should be a multiple of the number of cores available; for example, if one has 10 cores, a good swarm size may be 100, or 50. However, if the run-time is relatively long and only 10 cores are available, one may wish to set the population size to 10. In the author’s experience, when computational resources are limited, there is often more to gain from conducting more iterations of the PSO algorithm than from having a large swarm size.

*C1* and *C2*

These real variables are the cognitive and social constants, respectively (equation 11.3). The cognitive constant represents the emphasis placed on particle movements toward the *p*-best parameter set; whereas the social constant represents the emphasis placed on movements toward the *g*-best parameter set. *Kennedy* \[1998\] suggests that a good rule to follow here is that these constants should sum to ≤ 4.0. In the author’s experience setting them both to 2.0 is often quite effective.

*ISEED*

Initial seed for the random number generator (integer).

*INITP*

This integer variable controls designation of the decision-variable (or parameter) values assigned to the initial swarm positions. If set to 1, the initial parameter set (PARVAL1) is treated as a starting particle position in the swarm and the remaining starting positions of the swarm are randomly generated uniformly between their transformed upper and lower bounds. If set to 0, the initial parameter values listed in the PEST control file are not used and all of the initial positions of the swarm are generated randomly. The user can also set this option to a value of 2, which allows the user to input a series of decision variables when initialising the swarm; these decision variables must be contained in a text file with the appropriate format (see section 11.2.3). The path to this file is then read on the next line of this section, i.e., an extra line should be inserted between this line and the line beginning with NEIBR; an example is shown in Figure 11.4.

*VMAX*

This real variable sets the maximum velocity allowed for the decision variables. This limitation is applied to the transformed value of the particle. Since the transformation is defined as *eqlog*, VMAX should represent a percentage of the transformed range. This value is applied to all parameters since they all have the same transformed range; a value of 0.80 (80%) seems to perform quite well for most cases. This number must range from greater than zero to one.

*IINERT, FINERT,* and *INITER*

The first two real variables are the initial (IINERT, ω<sup>(0)</sup>) and final (FINERT, ω<sup>(INITER)</sup>) inertia values of the PSO algorithm (equation 11.3). The third variable is an integer value representing the iteration upon which the inertia should be set to FINERT. The inertia is therefore varied linearly over the course of the PSO algorithm as follows (at iteration *t*),

ω<sup>(t)</sup> = ω<sup>(0)</sup> + (ω<sup>(INITER)</sup> – ω<sup>(0)</sup>)(t/INITER)  (11.4)  <br>
The inertia value for all subsequent iterations, after INITER, is held constant at FINERT. The value for IINERT should be greater than FINERT; a good example would be 0.7 and 0.4, respectively. These values should range between greater than zero and one.

*NEIBR* and *NNEIBR*

These integer variables tell PESTPP-PSO if neighbourhoods are used, and if so, the size of each neighbourhood. If NEIBR is set to 1, neighbourhoods are used and NNEIBR is read. If NEIBR is set to 0, neighbourhoods are not used and NNEIBR can be set to any value, as is it not used. A neighbourhood is defined as the number of particles for which the *g*-best position is determined for a particular particle position in the swarm. For example, if NNEIBR = 9, then the *g*-best position determined for particle 20, will only consider the objective functions of particles 16 through 24. Therefore, if the *g*-best particle of the entire swarm were at particle 5, it would not be considered as the *g*-best position for particle 20. Using neighbourhoods will result in slower convergence, but will conduct a more thorough search of the decision space.

*OBJNME* and *OBJMETH*

OBJNME is a character string and the name of the objective function being minimised (*f*<sub>0</sub> in equation 11.1). This name must coincide with an observation group name specified in the PEST control file. OBJMETH determines whether the objective function represents a sum of squares (i.e., for calibration) or a general objective function that should be comprised of a single “observation” which comprises the objective function itself. For the former, OBJMETH should be set to 1, and for the latter, set to 2. A user may wish to produce their own post-processed objective function value given a set of decision variables, e.g., for maximising remediation of a contaminated site. In this case, the user should input their calculated objective function as a single “observation” comprising the objective function seen by PESTPP-PSO with OBJMETH set to 2. This will be common for problems that are not calibration problems, and thus do not need a sum of squared residuals.

*CONNME, CONMETH,* and *UPLIM*

CONNME is a character variable that defines the names of the constraints that are to be maintained during optimisation (*f<sub>i</sub>* in equation 11.1). Each CONNME must correspond with an observation group in the PEST control file. CONMETH is similar to OBJMETH and determines if a constraint is comprised of a sum of squared residuals (enter a 1), or a general constraint that is treated as is (enter a 2). UPLIM is simply the upper limit applied to that constraint (*b<sub>i</sub>* in equation 11.1). Constraints with a lower limit can be converted to ones with an upper limit by simply multiplying the constraint value and its associated lower limit value by a -1.

### <a id='s14-5-3' />11.2.3 Pareto Mode

The algorithm employed in *pareto* mode (i.e., multi-objective optimisation) is fundamentally based upon the basic form of PSO (equation 11.3); however, the conceptualisation and logical aspects of its operation are relatively complex, and the reader is referred to *Siade et al*, (2019) for these technical details. The PESTPP-PSO specs file for MOPSO is the same as that for standard PSO, with some minor modifications,

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* control data<br>
RSTPSO NOBJGP NCON NFORG VERBOSE<br>
NPOP C1 C2 ISEED<br>
INITP VMAX IINERT FINERT INITER<br>
NREP REPMODE RFIT RRAMP<br>
NGRID (<em>only if REPMODE = 1</em>)<br>
LONORM (<em>only if REPMODE = 2</em>)<br>
SUPREP NITEROUT<br>
ITEROUT (<em>one such line for each of NITEROUT iterations</em>)<br>
* pareto groups<br>
PTONME PTOLIM<br>
(<em>one such line for each pareto group</em>)<br>
* objective data<br>
OBJNME OBJMETH PTOGPNME PTOW<br>
(<em>one such line for each objective function</em>)<br>
* constraint data<br>
CONNME CONMETH UPLIM<br>
(<em>one such line for each constraint function</em>)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 11.3. Variables comprising the PESTPP-PSO control file containing PSO-specific control variables (in pareto mode).

Since many of the control variables for *pareto* mode are the same as that for *estimation* mode, only the variables that differ for *pareto* mode are described below.

*NOBJGP*

The number of objective functions (integer). In *pareto* mode, each of the two Pareto groups (see *PTONME*) must have at least one objective function. Pareto fronts of higher dimension are still under development.

*NREP*

This integer value sets the repository size, i.e., the maximum number of positions in the repository, or points to define the Pareto front. A value of 100 is generally quite effective.

*REPMODE*

This integer flag sets the repository management method employed. A value of 1 indicates that the adaptive grid-based method of Coello et al. (2004) will be used. A value of 2 indicates that the lexicographical ordering method of Siade et al. (2019) will be used. Adaptive grid management techniques for general use in this software are still under development.

*NGRID*, *LONORM*, *SUPREP*, *NITEROUT* and *ITEROUT*

NGRID is an integer, read only if REPMODE is 1, that sets the number of grid divisions in each objective direction. LONORM is an integer, read only if REPMODE is 2; if set to 1, objective function values are normalised by their range in the repository when the loneliness measure is calculated. SUPREP is an integer that controls repository output to the record file at each iteration: 0 writes nothing, 1 writes the repository position identifiers, and 2 also writes the decision-variable values of the repository positions. If NITEROUT is negative, a *case_xxxx.rep* file is written at every iteration. If NITEROUT is positive, such files are written only at the NITEROUT iterations listed on the following NITEROUT lines (ITEROUT, integer, one per line, each no greater than NOPTMAX).

*RFIT*

This real variable represents the maximum value that the exponent, α, can take during fitness calculations; see equation below (based on Equation (6) of *Siade et al*, (2019)),

f<sub>j</sub><sup>adj</sup> = f<sub>j</sub><sup>α(t)</sup>  (11.5)  <br>
where, *f<sub>j</sub><sup>adj</sup>* is the adjusted fitness for the *j*-th repository position, *f<sub>j</sub>* is the fitness for the *j*-th repository position, and *t* is the iteration count. At each iteration, each particle in the repository is given a value for fitness (ranging from 0 to 1), which is based on the diversity of non-dominated solutions obtained thus far. For example, a repository position that is relatively “far” from other repository positions (in objective space) will be assigned a high fitness value close to 1, and vice versa. The definition of what is meant by “far” will depend on the repository management method used, i.e., REPMODE. This fitness value is then raised to the exponent, α. Therefore, a high value for α will have little effect on fitness values close to 1, but those having small fitness values will be reduced even further, which prevents them from being selected as a *g*-best position for particles in the swarm during the roulette wheel selection step (*Siade et al*., 2019). Therefore, high values of α will cause the algorithm to focus primarily on promoting diversity, which can be important when the repository positions have nearly converged on the true Pareto front. RFIT values around 2.0 seem to work well.

*RRAMP*

This real variable affects how α is adjusted at each iteration based on repository size,

α(t) = 1.0 + [(exp(RRAMP·p<sub>full</sub>) – 1.0) / (exp(RRAMP) – 1.0)](RFIT – 1.0)  (11.6)  <br>
where, *p<sub>full</sub>* is the percentage of the repository that is full. When the repository only has three positions, all fitness values are 1, so the value of α has no effect. Once the repository size becomes four or greater, the value for α begins to increase as a function of how full the repository is. The base value for α is 1.0, and then increases toward RFIT until the repository is full, in which case α equals RFIT. The value for RRAMP affects how quickly RFIT is reached. RRAMP cannot be 0.0; however, values close to 0.0 will yield an approximately linear increase in α. Negative values for RRAMP will cause α to approach RFIT more quickly, and the opposite applies to positive values. If you wish to have a constant value for α simply set RRAMP to a very large negative number, such as -5.0E+02; this will cause RFIT to be reached immediately. The converse is true for large positive values, i.e., α will remain at 1.0 and then suddenly jump to RFIT when the repository is full. The absolute value for RRAMP should not exceed 5.0E+02.

*PTONME* and *PTOLIM*

This character variable defines the names of the composite objective functions for which a Pareto front is obtained. Exactly two Pareto groups are currently supported, so two such lines are required. PTOLIM is a real variable that represents the upper limit allowed for the Pareto group PTONME. This can be used to prevent PESTPP-PSO from filling regions of the Pareto curve that are not of interest, e.g., calibration objective function values well above reason.

*PTOGPNME* and *PTOW*

PTOGPNME is a character variable that tells PESTPP-PSO which Pareto group the corresponding objective function belongs to. This allows for composite objective functions, i.e., the scalarisation of multiple objectives into a single composite objective function. Each objective function must correspond to a Pareto group whose name is defined as PTONME, i.e., each instance of PTOGPNME must match with a PTONME. Accordingly, there must be at least one objective function assigned to each Pareto group; and, as with *estimation* mode, there must be at least one observation (in the PEST control file) assigned to each objective function (see description of OBJNME and OBJMETH in the previous section). PTOW is a real variable representing the weight assigned to each objective group when calculating the value of the composite objective function.

**PESTPP-PSO**
When using PESTPP-PSO, in either *estimation* or *pareto* mode, the initial swarm must be determined before commencement of the algorithm. The user can either chose to have the swarm developed randomly (i.e., uniformly distributed between transformed upper and lower bounds), or alternatively, the user can provide a pre-determined list of decision variables (or parameters) for which the user has already developed in any manner they wish, e.g., via a Latin Hypercube sampling (LHS) algorithm; this is termed as an external initial-swarm file. This is actually encouraged, as basic uniform random sampling is inefficient, and using LHS, for example, to define the initial swarm positions may significantly reduce the number of iterations required for convergence.

To supply PESTPP-PSO with user-defined set of initial swarm positions, the user must supply a value of 2 for the control variable INITP (see section 11.2.2), along with the path to an external text file containing these initial values. An example of a PSO control file for doing this is shown in Figure 11.4 (this is taken from the *Kursawe* (1991) benchmark problem),

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>* control data<br>
0 2 0 10 2<br>
100 1.00E+00 1.00E+00 171<br>
2 9.00E-01 4.00E-01 4.00E-01 1<br>
lhs-initial-swarm.txt<br>
100 2 5.0 3.0<br>
0<br>
2 -1<br>
* pareto groups<br>
obj01 0.00E+00<br>
obj02 1.00E+03<br>
* objective data<br>
objfun01 2 obj01 1.00<br>
objfun02 2 obj02 1.00<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 11.4. An example PSO control file where the initial swarm is set with an external file named *lhs-initial-swarm.txt*.

The first line of the external initial-swarm file gives the number of positions listed (NITP). NITP should not exceed the swarm size NPOP; if it is smaller, the remaining positions are generated randomly. The format for this file is described in Figure 11.5; however, this format is likely to be extended to more flexible formats in the future, e.g., comma-separated-value files.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>NITP<br>
PARNME PARVAL-1 PARVAL-2 … PARVAL-NITP<br>
(<em>one such line for each decision variable (or parameter)</em>)<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure 11.5. Format of the (optional) initial-swarm external file that the user can use to define the initial swarm of the PSO algorithm, either in estimation or in Pareto modes.

The external initial-swarm file can also be used in other ways. For example, if the user simply wishes to execute a large number of model-runs, e.g., from the output of a Monte Carlo algorithm, the user could develop an external initial-swarm file with these realisations listed. Then the user would set NPOP and NITP accordingly, along with NOPTMAX set to 0. Another example could be the case where the user wishes to restart the PSO algorithm from some iteration of a previous PSO run. In this case, the user could use the *case.pbs* (*estimation* mode) or the *case.par* (*pareto* mode) output file from a previous PSO run as the external initial-swarm file, as these output files use the same format as described in Figure 11.5.

## <a id='s14-6' />11.3 PESTPP-PSO Output Files

Output files produced by PESTPP-PSO are listed in the following table. The contents of this table assume that the PEST control file for which PESTPP-PSO is executed is named *case.pst*.

| File                     | Contents                                                                                                                                                                                                                                                                                                                                                                                                             |
|------------------------------|--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *case.rec*                   | The run record file. This file begins by echoing information provided in the PEST and PSO control files. It then records the history of the optimisation process undertaken by PESTPP-PSO. The level of verbose-ness of this file can be controlled with the VERBOSE control variable in the PSO control file.                                                                                                           |
| *case.pbs (estimation mode)* | A decision variable (parameter) value file. This file records the *p*-best particle positions at the end of the simulation. This file is updated after each iteration of the respective PSO algorithm and uses the same format as the external initial-swarm file described in Figure 11.5.                                                                                                                              |
| *case.gbs (estimation mode)* | A decision variable (parameter) file containing the single *g*-best particle position of the swarm at the end of the simulation. This file is updated after each iteration of the PSO algorithm and uses the same format as the external initial-swarm file described in Figure 11.5.                                                                                                                                    |
| *case.obs*                   | This file contains the simulated observations of the *g*-best particle position (*estimation* mode) or the repository positions (*pareto* mode) at the end of the PSO or MOPSO simulation, respectively. This file is updated after each iteration of the respective PSO algorithm.                                                                                                                                      |
| *case.rst*                   | The restart file. If PESTPP-PSO is restarted from a previous simulation (i.e., the control variable RSTPSO is set to 1), PESTPP-PSO will look for a file named *case.rst* to gain all the information necessary to restart the respective PSO simulation.                                                                                                                                                                |
| *case.rep (Pareto mode)*     | This file contains the objective function values corresponding to the repository positions at the end of the simulation; that is, this file contains the Pareto front. This file will be updated at the end of each iteration. Furthermore, additional *case_xxxx.rep* files are created, where xxxx is the four-digit iteration number (including iteration 0). The iterations for which they are written are set by NITEROUT and ITEROUT. These files help the user visualise the convergence of the MOPSO algorithm. |
| *case.par (Pareto mode)*     | This file contains the decision variable (or parameter) values associated with the objective function values that comprise the Pareto front (i.e., the weakly Pareto optimal set), at the end of the simulation. This file is also updated after each iteration and uses the same format as the external initial-swarm file described in Figure 11.5.                                                                    |

Table 11.1. PESTPP-PSO output files. Each file is updated after every iteration, so if a simulation is stopped manually, most of its current status is held in these files. It is assumed that the name of the PEST control file is *case.pst*.

# <a id='s15' />12. PESTPP-DA

## <a id='s15-1' />12.1 Introduction

PESTPP-DA is a generic data assimilation tool. It supports both batch and sequential assimilation. The former is the standard protocol that all tools in the PEST and PEST++ suites support: running the model forward for the entire simulation period each time a model run is requested. Sequential estimation usually requires running the model for a specific period of time, extracting the simulated equivalents of observations, assimilating data to update parameters or dynamic states, and restarting the forward model to simulate the next period of time. To allow PESTPP-DA to handle a wide range of assimilation schemes, the “assimilation cycle” concept is introduced. A “cycle” is usually a period of time during which specific forcings are applied and/or specific discrete-time observations are available to be assimilated. When data assimilation is employed, the simulation period can be divided into as many cycles as required for the problem. Cycles can be used to represent one-time step; in this case the forward model will be run (advanced in time) for one time step to implement an Ensemble Kalman Filter. In other cases, the entire simulation period can be represented using one cycle to implement an Ensemble Smoother. The archetypal sequential data assimilation algorithm is the ensemble Kalman filter (Evensen 2003). “Assimilation cycles” and assimilation schemes are discussed in detail throughout this chapter.

To facilitate PESTPP-DA’s ability to advance cycles, it will normally be necessary to define “dynamic states”, which are quantities that are both inputs to the start of a given assimilation cycle and are simulated by a model to have final values at the end of a cycle. That is, dynamic states are parts of the system that evolve over time across the cycles. For example, in the groundwater modelling context, if cycles are defined to be transient daily stress periods, PESTPP-DA needs to be able to advance the final simulated groundwater heads in all active model cells (outputs) from the previous cycle (e.g., previous day) to become the specified initial groundwater heads for the current cycle (e.g., current day being simulated). The PEST interface provides a natural framework for this state tracking – users simply need to define instruction files (and, if necessary, associated post-processors to act on the model output files during a forward run) to extract and track the final simulated groundwater levels for each cycle, as well as template files (and, if necessary, associated pre-processors to transform the values written through the template files into a format that the model can read) to write the initial groundwater level array(s). Users need to identify these dynamic states to PESTPP-DA in one of two ways: by using identical parameter and observation names or through the use of an additional PESTPP-DA specific column in an external observation data section file. Dynamic states are discussed in more detail below.

The solution equations implemented in PESTPP-DA are identical to those implemented in PESTPP-IES: the standard and MDA iterative form (Emerick and Reynolds, 2013) of the Kalman update equations (Evensen, 2003), as well as the iterative ensemble smoother equations of Chen and Oliver (2013). However, PESTPP-DA facilitates arbitrary cycles of assimilation, while PESTPP-IES is batch estimation only. The arbitrary cycle definitions support in PESTPP-DA allow users to define any form of sequential data assimilation from hourly to daily to arbitrary mixtures of hours, days, months, seasons, decades, etc. In the following section, the theory of data assimilation and terminology used is introduced.

## <a id='s15-2' />12.2 Theory

### <a id='s15-2-1' />12.2.1 Background

Data assimilation is the process of optimally combining uncertain model inputs (parameters and system states) and uncertain observations to estimate model parameters and states as the modelled system evolves in time. The following concepts are used to describe a data assimilation problem:

- Dynamic states are transient quantities that are simulated by the model. In groundwater models, the simulated groundwater levels and flows at all model cells are dynamic states. Usually, a model needs the dynamic states from the previous time step/stress to be used as the “initial conditions” to simulate current time step/stress period. In a standard model run, the forward model internally transfers the previous time simulated states to be the initial conditions for the current time. In data assimilation, we may seek to “forecast” the dynamic state of the next stress period/time forward in time or estimate the dynamic states at the start of the current stress period/time step or estimate static and/or dynamic parameters, or, generally, any combination of these quantities. The formulation used will depend on the purpose of the model, the data available to assimilate, as well as other factors.

- Static parameters are model inputs that are not changing in time but may influence the evolution of the dynamic state. For example, aquifer hydraulic conductivity and storage properties are static parameters that influence the temporal evolution of the dynamic state “hydraulic heads”.

- Dynamic parameters are model inputs that apply only for a discrete cycle or cycles, for example, model input stresses and forcing. In groundwater models, dynamic parameters can include pumping, climate stresses controlling recharge, etc.

- The forward model is mathematical, or numerical representation of a physical system. The model uses the “initial” dynamic state and static and dynamic parameters to compute (simulate) the “forecast” (or “final”) dynamic state for each assimilation cycle. These mathematical or numerical representation can linear or nonlinear.

- Observations are a set of measurements of the actual dynamic states, static parameters, or dynamic parameters, or some derivative/combination thereof. Typically, these observations contain measurement errors, where the exact magnitude of error is unknown and may also represent some of the shortcomings of the model structure. Often this term is used to quantify prior confidence in field measurements.

- “Simulated equivalents” are model outputs that correspond to the observations that were collected or derived from the natural system simulated. The differences between observations and simulated equivalents are the residual errors.

Data assimilation for a given cycle usually includes two stages: forecast stage and update stage. In the forecast stage, the uncertain model inputs (initial dynamic state, static and dynamic parameters) are represented as an ensemble of realisations. The statistical distribution (for example mean and covariance in the case of a normal distribution) represents the prior uncertainty of those parameters/states. These parameters and states are simulated in the model to produce an ensemble of model responses (forecast states). The concatenation of the set of parameters/state ensembles represent the forecast (or prior) matrix of the model input uncertainty.

The observation uncertainty is usually represented with an ensemble of noise realisations that is added to the actual observation values. With the prior parameter/state ensemble (that is the prior for the current cycle), the observation plus noise ensemble and the simulated equivalent ensemble, we can use one of a variety of solution techniques (i.e., Evensen 2003, Emerick and Reynolds 2013, Chen and Oliver 2013) to update the current-cycle prior parameters/states ensemble to form the so called “analysis ensemble”. The analysis ensemble represents the posterior parameters/states of the model given the set of uncertain observation available in the current cycle. The updated parameters and states of the model can now be used to advance the model forward to the next time cycle. As mentioned, PESTPP-DA and PESTPP-IES implement that same solution equations: standard Kalman update (Evensen, 2003) and iterative Kalman update (MDA, Emerick and Reynolds 2013), and the iterative ensemble smoother of Chen and Oliver (2013). All solution schemes use ensembles to approximate cross-covariances (e.g., sensitivities) between parameters and simulated equivalents to observations. The differences between these Kalman and IES solution schemes lie in how parameter adjustments are implemented in the presence of residuals (e.g., innovations). The standard and iterative MDA solution uses the classical Kalman updating scheme of Evensen (2003) and Emerick and Reynolds (2013), while the iterative ensemble smoother scheme uses a regularised Gauss-Levenberg-Marquardt scheme of Chen and Oliver (2013). Both solution techniques have strengths and weaknesses – see the discussion of these techniques in the PESTPP-IES section.

Whereas the solution mechanism and approach are similar, the primary difference between the PESTPP-IES and PESTPP-DA lies in PESTPP-DA’s use of the “cycle” concept to sub-divide/discretise the assimilation process into discrete windows of assimilation, and the capability of PESTPP-DA to estimate and propagate dynamic states across the cycles in flexible ways.

As with PESTPP-IES, PESTPP-DA uses the *NOPTMAX* control variable to define the number of iterations to apply the solution equation. And, as with PESTPP-IES, PESTPP-DA uses the *NOPTMAX* values of 0 and -1 to define a “control file parameter value” run (a single model run) and a prior Monte Carlo run, respectively. For the control file parameter value run, PESTPP-DA uses the values of parameters listed in the control file, along with the cycle information to advance through each cycle, evaluating the control file parameters, recording simulated outputs and updating dynamic states. As the name implies, the prior Monte Carlo analysis with PESTPP-DA evaluates the prior parameter ensemble for each cycle, recording the simulated outputs and updating the dynamic states.

### <a id='s15-2-2' />12.2.2 Schemes for Assimilating Temporal Data

The frequency of assimilating observations depends on the problem and on the need of the practitioner. For example, for weather forecasting atmospheric observations are typically assimilated at high frequency (ref) (in the order of minutes), while groundwater systems, which evolve slowly, might need assimilation frequency in the order of months or years. Sometimes, practitioner might be interested in sequentially assimilating observations for every model simulated time period, or, in other settings, all available historic observations may be assimilated simultaneously.

To access flexibility in frequency of data assimilation, PESTPP-DA requires user to divide the simulation period into time cycles: interval of times that define when observations will be assimilated (See Figure\*\*\*). Every observation and parameter must be associated to a time cycle number. Template and instruction files also require time cycle assignment. This implies that the parameters and/or observations may change depending on the time cycle.

The time cycle might consist of a single model time step, multiple model time steps, or even the entire simulation period. When each time cycle consists of one model time step, data assimilation can be implemented every time step giving rise to the sequential data assimilation schemes such as Ensemble Kalman Filter (EnKF) or Ensemble Kalman Smoother (EnKS). When all observations are assigned to a single time cycle equal to the entire simulation period, all the observations will be assimilated simultaneously leading to the Ensemble Smoother implementation like PESTPP-IES. Between these two extremes, user can mix ES and EnKF arbitrarily (See for example Figure 12.1).

Although EnKF and EnKS schemes assimilate data on multiple time cycles, they differ in the way they restart the model (Ref). EnKF (Figure 12.1) restarts the model using the most updated state as initial conditions, while EnKS (Figure 12.1) restarts the model from a user defined time point (typically from the simulation beginning). PESTPP-DA implements a highly flexible data assimilation approach using standard template files and instructions files associated with each time cycles. For example, to implement EnKF (Fig \*\*\*), the user designs the structure of template files and instruction files to update model inputs using the most updated dynamic state and restart the model starting from end of last time cycles. Instruction files and templates files are used to define how to restart the model, which allows user to choose a rich combination of EnKF, EnKS, and ES.

### <a id='s15-2-3' />12.2.2.1 Batch Data Assimilation with PESTPP-DA

Batch data assimilation “Ensemble Smoother” with PESTPP-DA is conceptually the same process as used in the (optionally iterative) solution process in PESTPP-IES. This method is widely used in model calibration. If no cycle information is found in control file, PESTPP-DA will resort to a batch assimilation process by assigning all parameters, template and instruction files a cycle value of -1, and all observations a cycle value of 0; or the user can explicitly assign all observations, states, and parameters to the same cycle (cycle = 0). See PESTPP-IES for more information on ensemble-based batch data assimilation.

### <a id='s15-2-4' />12.2.2.2 Sequential Data Assimilation with PESTPP-DA

The concept of sequential data assimilation can be thought of as applying the solution scheme discretely for each cycle, then advancing to the next cycle. This process is repeated for all cycles.

In most settings, a cycle will represent a discrete interval of time. Depending on the model, the setting, and other factors, this discrete interval may require specification of initial conditions. Furthermore, each cycle may have final simulated conditions. For example, in a groundwater flow and transport model, the initial conditions would include the initial groundwater level and initial concentration for each active model node at the start of the time interval represented by the current cycle; the final simulated conditions would include the final simulated groundwater levels and concentrations at the end of the time interval represented by the current cycle. Collectively, the specified initial conditions and final simulated conditions are referred to as the “dynamic states”–the dynamic states play a critical role in sequential data assimilation.

It should now be clear that to advance to the next cycle in a meaningful way, we need to transfer the dynamic state values between cycles by treating the final simulated conditions from the previous cycle as the specified initial conditions for the current cycle. This transferring allows PESTPP-DA to drive the model forward across the cycles.

The use of sequential data assimilation has several important implications when compared to standard batch assimilation. First, if cycle-invariant “static” properties are being estimated (for example, hydraulic conductivity in a groundwater model), the estimated values of these static properties can and will change as cycles progress. This may seem counterintuitive: how can static, time-invariant properties be changing in time? The answer lies in the Bayesian formulation that underpins PESTPP-DA. Each cycle with non-zero weighted observations introduces new historic observations of system behaviour. These new observations contain information that may inform these static properties, therefore, assimilating these observations will condition these static properties. PESTPP-DA records the cycle-level and global-level ensembles at the start and end of each cycle so users can evaluate how observations within specific cycles have conditioned static parameters; in some ways, this can be thought of as a form of non-linear data worth analysis. Parameters or states that are updated every cycle can be assigned a cycle number equal to -1.

Another implication of sequential assimilation within the PESTPP-DA framework is that some template and/or instruction files may only apply to a given cycle or group of cycles. This is in contrast to the standard batch assimilation, where all template and instruction files are used for every model run. This means users need to define cycle information not only for parameter and observation data control file sections, but also for the template and instruction file sections. The need to define cycle information was one of the driving factors behind the development of the version 2 pest control file format.

### <a id='s15-2-5' />12.2.3 State estimation, parameter estimation and joint state-parameter estimation

In the standard batch assimilation (Ensemble Smoother) scheme (without dynamic states and with a single assimilation cycle), there are no dynamic states to be estimated, only static and dynamic parameters (recall dynamic parameters include quantities like forcings like stress period recharge rates which can still be estimated in a smoother/batch formulation).

However, in sequential estimation, where dynamic states are used to advance the model through two or more assimilation cycles, the problem definition becomes more complicated. Should the dynamic states be treated as “known” and simply transferred from final simulated conditions to specified initial conditions, essentially forming a sequential parameter estimation problem? Or should these dynamic states be treated as “uncertain” and therefore estimated along with the other parameters listed in the control file – a joint state-parameter estimation? Should the initial and final dynamic states and static and dynamic parameters all be simultaneously estimated each cycle? Or what if the dynamic states are the only parameters listed in the control file (that is, there is nothing else to estimate) – pure state estimation?

Users must decide which formulation best suits their problem and set up the control file appropriately. The recommended practice is to include both parameters and dynamic states in the control file and use PEST’s parameter transformation to enable/disable estimation and/or states depending on the desired formulation – marking dynamic states as “fixed” results in treating them as “known” and simply transferring the final simulated conditions to the specified initial conditions when advancing the cycle. Or, alternatively, marking the non-state parameters as “fixed” results in a “state estimation” formulation.

Dynamic states, which are central to the operation of PESTPP-DA, are identified in two ways within the pest interface. First, any parameters and observations in the control file that share the same name are treated as dynamic states. The other method to define dynamic states is to add a column to the external observation data CSV file named “state_par_link”. For each observation in the control file that is a dynamic state, the “state_par_link” column should list which parameter the observation “links” to so that a dynamic state can be handled.

For example, in a groundwater modelling context, let’s assume we want to treat the simulated groundwater levels as dynamic states so that we can apply PESTPP-DA in a sequential data assimilation analysis using annual cycles for a very simple groundwater model – a cross section model with 10 model cells. To allow PESTPP-DA to advance the model over a series of annual assimilation cycles, we need to read the final simulated groundwater levels at the end of each year and also write initial groundwater levels as inputs to the model. First, we would construct an instruction file to read the final simulated groundwater levels for all 10 active model nodes. Second, we will need to construct a template file to write initial groundwaters for all ten active model nodes. We now need to identify the linkage between model output quantities (named in the instruction files) and the model input quantities (named in the template files) so that PESTPP-DA recognises these as dynamic states, not as more typical “observations” and  
“parameters”. To do this, we could take care to use the same naming scheme in both the template and instruction files so that the resulting parameter and observation quantities in the control file have the same names (e.g., “head_cell_1”,”head_cell_2”, etc). Or we could add a column to the external observation data CSV file called “state_par_link” and populate this column with the control file parameter name that corresponds to the current control file observation name. For example, if we named the simulated groundwater level observation for model cell 1 “simulated_gwlev_1” and named the initial groundwater level parameter for model cell 1 “init_gwlev_1”, then on the row of the observation data csv file that corresponds to “simulated_gwlev_1”, you should enter the value “init_gwlev_1” in the “state_par_link” column. Note that PESTPP-DA also allows you to use a mixture of the common-name and “state_par_link” approaches, and for observations that are not dynamic states, you should just leave the “state_par_link” column empty.

The dynamic states are subject to PEST’s “parameter transformation” and the “parameter bounds” information listed in the parameter data section of the control file. For example, if a dynamic state is assigned a “fixed” transformation status in the parameter data section of the control file, then that dynamic state is not adjusted during the solution process. Rather, it is simply transferred from final simulated value to specified initial value between cycles. Additionally, for dynamic states that are adjusted during the solution process (e.g., transformation status of “none” or “log”), the estimated values for these dynamic states are subject to the parameter upper and lower bounds listed in the control file if the *da_enforce_bounds* argument is true. This is an important consideration and users should carefully consider appropriate and physically reasonable bounds for dynamic states.

Below are several example sequential-estimation use cases that PESTPP-DA can be applied to.

Sequential Parameter Estimation – dynamic states are not estimated but must be tracked by PESTPP-DA so that the model can be evolved forward in time. Users should include parameters for the quantities that are to be estimated as well as parameters for the initial conditions that the model uses initialise its solution process. Observations should be added to record all simulated states and these state observations should be linked to the state parameter quantities above either through sharing the same names and/or through the optional “state_par_link” entry in the observation data section of the control file. The state parameter quantities should be marked as “fixed” in the control file.

Sequential (joint) Initial-State-Parameter Estimation – the initial dynamic states are estimated along with any parameters (the presence of non-state parameters does not change this formulation). This formulation is identical to the Sequential Parameter Estimation use case except the initial state parameters should not be “fixed”.

Sequential (joint) Final-State-Parameter Estimation – the final dynamic states of each cycle are estimated along with any parameters (the presence of non-state parameters does not change this formulation). Users should add parameters for the initial states of each cycle as well as parameters to represent the final states of each cycle. These final-state parameters are never used in the model directly, they are only included in the control file as parameters to provide a mechanism to estimate the final states of each cycle. The initial state parameters should be marked as fixed, meaning the initial conditions of each cycle are not being estimated. At the completion of each cycle, PESTPP-DA transfers the estimated values of the final-state parameters to the (fixed) initial-state parameters, essentially updating the initial conditions of the next cycle. Users must tell PESTPP-DA how the final-state parameters relate to the initial-state parameters. This is done by supplying a “state_par_link” column in the parameter data section of the control file. For each final-state parameter, the value of “state_par_link” should be the name of the corresponding initial-state parameter.

Users are cautioned against using final-state estimation because this formulation may violate the physical processes of the underlying model. For example, the estimated final-state parameter values in a groundwater model would be the groundwater level in every active model cell at the end of each cycle. These estimated water levels, derived from the PESTPP-DA solution process, may not be in harmony with the forcings, properties, or transient character of the simulation. However, in some situations, using estimated final states might be advantageous, depending on the forecast(s) of interest to be made with the model.

You can switch between using estimated and simulated final states by changing the value of *da_use_simulated_states*. If final-state parameters have been included in the control file and you are switching to simulated states, it will be useful to mark the final-states parameters as fixed to reduce the number of quantities to be estimated.

Sequential (joint) Final-and-Initial-State-Parameter Estimation – Estimating the initial and final states of each cycle, along with any parameters. This formulation is setup the same as the Sequential (joint) Final-State-Parameter Estimation except the initial-state parameters are not fixed. Like the Sequential (joint) Final-State-Parameter Estimation, users are cautioned against the formulation because it also may violate the physics of the underlying simulation.

### <a id='s15-2-6' />12.2.4 Parameter, Observation and Weight Cycle Tables

In sequential assimilation, PESTPP-DA needs to have access to the dynamic states. Invariably, one or more of these states may also correspond to a historic observation. For example, in a groundwater model, at different times and spatial locations during the historic period, groundwater levels may have been measured. Since PESTPP-DA is tracking the final simulated conditions, it, by default, is tracking the simulated equivalent to these observations (if you ignore the need for spatial and temporal interpolation from model nodes to observations and model output times to observations). In this case, users need to supply an observation value and weight for these observations so that they can be used in the solution scheme, in words, so that the information in these historic observations can be assimilated. But *what if the same model node also has observations during other cycles and what if these other observations have differing quality or should be assigned a unique weight for other reasons?* Users could accommodate this situation by making cycle specific instruction files with unique observation names so that they are listed as unique entries in the control file. However, *this may result in a large number* of nearly identical instruction files to read the same model output locations for multiple cycles, which can make the problem setup overly complicated.

A more straightforward option is to specify the *da_observation_cycle_table* and, optionally, *da_weight_cycle_table*. These two csv files list cycles as rows and observation names as columns. Any observation listed in these tables must be listed in the control file and must be assigned a non-zero weight in the control file. Additionally, any observation listed in either of these two tables must have a cycle of -1 in the control file – the cycle(s) that a table-listed observation quantity applies to is determined from the tables. Not all non-zero weighted observations need to be listed. The observation cycle table allows users to specify the value of an observation for a specific cycle, overriding the observation value in the control, while the weight cycle table allows users to specify the weight value pertaining to the observation for a given cycle, overriding the weight value in the control file. In this way, spatial locations where repeated state measurements have been or are being collected can be represented in the control file as a single observation listed in a single instruction file, but the observed value and associated weighted can be provided in a more transparent and compact way. For cycles where observations values are not recorded, the observation cycle table should have an empty/null entry. \[add a figure that shows this table\].

In a similar way, when “fixed” parameters have values that may change across cycles, a “parameter cycle table” can be used. For example, one of the fixed (non-adjustable) parameter quantities listed in the control file may represent the length of the time simulated for each cycle. Rather than constructing a unique template file for each cycle and having a unique time-length parameter for each cycle, users can supply a parameter cycle table that lists the cycle-specific values for any/all fixed parameters – not all fixed parameters need to be listed in the parameter cycle table, only those fixed parameters that have values that change across cycles. The row index of this table should list parameter names and the column header lists the cycle values. Just as with the observation and weight cycle tables, any parameter listed in the parameter cycle table should have a cycle value of -1 because the cycles to which each parameter applies is determined from the column header. If a table-listed parameter does not apply to a given cycle, then that row-column entry in the table should be left blank or empty. Only “fixed” parameters should be listed in the parameter cycle table.

### <a id='s15-2-7' />12.2.5 Steps for Data Assimilation implementation

Given a model with a set of ASCII input files, executable file (or a chain of executable files) that represent a forward model run simulating the physical system, a resulting set of output files, and a set of transient observations. The following steps would implement data assimilation:

1)  Based on the goals of data assimilation, the practitioner needs to decide the scheme of data assimilation needed (sequential or batch).

2)  Depending on the assimilation scheme chosen in step (1), decide the number of assimilation cycles. For ensemble smoother one cycle is used. For sequential data assimilation schemes such EnKF and EnKS more than one cycle is needed. The forward model simulation period is usually divided into time intervals at the end of which assimilation will be implemented.

3)  All states, parameters, and observation must be associated with a cycle number. If no cycle number is provided, the “Ensemble smoother” will be implemented. An observation associated with time cycle 3 for example will only be used when the model simulates time cycle 3. Cycle numbers associated states and parameters define cycles within which those states are updated. State and parameters that are updated every cycle can be associated with a negative cycle number.

4)  Identify model input files with parameters/states of interest. Create template files for each. If those parameters/states are updated every cycle, consider using “cycle tables”. If the input files format changes every time cycle consider creating as many template files as needed.

5)  Identify output files with simulated equivalent and/or dynamic states. Create instruction files. Consider using “Cycle tables” if the observations are recurrent across multiple cycles.

6)  Identify any other input file (with no parameters or states) that is needed for restarting the model or needed to be changed in different time cycles. Generate a template files for those input files

7)  Generate prior parameters/state ensembles. An ensemble size between 100 and 500 realisations are typically used. Also, parameters or/and states can be generated by PESTPP-DA (see Section 9.2.2).

8)  Generate an ensemble of error perturbations that will be added to observations. PESTPP-DA can generate this ensemble based on the weight of the observation (see 9.2.2).

9)  In sequential data assimilation is desired, identify the model output names for dynamic states. Dynamic states must exist in the parameter data and observation data. Use “state_par_link” to link states in the observation data and state in the parameter data. You may use the same name in both parameter and observation section to flag dynamic states.

10) Consider using localisation when the number of states/parameters is large and the ensemble size is small (see Section 9.1.1 for more details).

11) Choose either iterative or MDA solution method.

### <a id='s15-2-8' />12.2.6 Running PESTPP-DA

PESTPP-DA is run exactly like all other tools in the PEST++ suite – See chapter 5 for how to run the tools in the PEST++ suite. As is described in that section, model runs can be undertaken in series or in parallel. In either case, a prematurely terminated PESTPP-DA run can be restarted by supplying the requisite global parameter and observation ensemble files (described below).

To restart at a given cycle number, users can supply the optional *da_hotstart_cycle* argument along with the requisite parameter, observation and noise ensemble files. To ensure a proper restart (especially if realisations have failed during evaluation), users should supply the corresponding files written by PESTPP-DA.

The version 2 pest control file format is required to specify cycle numbers. If no cycle numbers are found, then PESTPP-DA proceeds with a batch assimilation (e.g., smoother) assuming all parameters and observations are in cycle 0.

As previously discussed, if NOPTMAX is set to zero, PESTPP-DA will run the model once for each cycle using the values listed in the parameter data section of the control file, updating dynamic states and recording simulated outputs along the way. Furthermore, if NOPTMAX is set to -1, PESTPP-DA will evaluate the prior parameter ensemble for each cycle, updating dynamic states and recording simulated output along the way.

One important note related to the PEST control and parallel run management: because the template and/or instruction files may vary depending on the cycle number, the PESTPP-DA master instance passes the cycle number to the agents at run time so that the agents know what parameter and observation control file quantities are being used and which template and instruction files are in use. So, it is important that the agents are populated with a control file that lists the same cycles information as the control file that the master is using.

Given the complexity of cycle-dependent interface (parameters, observations, template files, instruction files), users may wish to “debug” or test this interface by setting *debug_parse_only* equal to “true” in the control file. With this option, PESTPP-DA will process each listed cycle, checking the parameters and observations against the templates and instruction files to ensure they agree. After this checking, PESTPP-DA will exit.

Note that comprehensive interface checking is also made during the initialisation of each PESTPP-DA analysis if NOPTMAX is not equal to zero because it can be quickest to check the cycles first, rather than start the PESTPP-DA process only to discover a cycle is not defined properly. However, for high dimensional problems, this checking can take significant time. Therefore, users can disable this interface checking by setting *check_tplins* to “false” in the control file.

The “cycle” values assigned to the various components in the control file can be assigned as integers or as a string. The string is colon-delimited, zero-based, start-stop-stride quantity. For example, if users want to have the same recharge multiplier parameter applied every March of a monthly-based simulation that simulates several years of time, the cycle value for the march recharge multiplier could be specified as “2::12”, which reads “starting with the 3<sup>rd</sup> cycle and every 12<sup>th</sup> cycle through the end of the cycles”. If users wanted a parameter to apply every cycle from the 4<sup>th</sup> to the 15<sup>th</sup>, the cycle string value would be “3:14”. A few more examples of string-based cycle values:

- “::2” – every other cycle starting with the first

- “1:5:2” - every other cycle from the 2<sup>nd</sup> up to the 6<sup>th</sup>

- “1::3” – every third cycle starting with the 2<sup>nd</sup> cycle through the end of the cycles

In this way, the string-based cycle values allow users to apply sophisticated rules about how parameters and/or observations are used across multiple cycles.

### <a id='s15-2-9' />12.2.7 Other uses for PESTPP-DA

Although PESTPP-DA is a tool designed for flexible sequential and batch data assimilation, the generalised nature of the cycle concept, in concert with the observation and weight cycle tables, also provides a range of other functionality. In this way, the cycle concept can be thought of as an outer iteration process. For example, users can undertake the advanced “direct predictive hypothesis testing” analysis (e.g., Moore et al., 2010) with PESTPP-DA by constructing a generic weight cycle table where each cycle includes increasing weight on a control file observation quantity that represents a simulated outcome of interest. For example, assume a model has been constructed to simulate surface-water/groundwater exchange (SGE) along an important river reach. Further assume that the simulated SGE along this reach is included in the control file as an observation. To test the hypothesis that the SGE for this reach could be zero, users should set the observation value quantity in the control file to 0.0 and set the weight to 1.0 (this weight will not be used but simply activates this quantity in the PESTPP-DA cycle process). Now users can construct a weight cycle table. Assume 10 cycles. For the historic observations that are being assimilated, the entries for all cycles in the weight cycle table for these observations should be identical to the weights in the control file. The entries for the SGE “observation” in the weight cycle table should slowly increase from 0.0 in the first cycle to a value large enough to dominate the objective function in the last cycle. Conceptually, during each PESTPP-DA “cycle”, a (iterative) ensemble smoother formulation will be used to minimise the objective function, but as cycles progress, the desire to force the SGE towards zero increasingly features in the objective function. In this way, the compatibility between the fitting the historic observations and the ability to make SGE be zero is directly tested. If the ability to fit the past observations is maintained while also making the simulated SGE zero, then one cannot reject the hypothesis that the SGE could be zero on the basis of compatibility with historic observations. This technique is very similar to “pareto mode” in PEST(\_HP), except here, we can take advantage of the computational efficiency of the iterative ensemble solver in PESTPP-DA. Figure 12.1 depicts the results of such an analysis.

<img src="./media/image8.png" style="width:6.26806in;height:6.29514in" alt="Chart, scatter chart Description automatically generated" />

Figure 12.1. Results of a direct predictive hypothesis testing analysis where the relation between fitting historic observations and a desire to make surface-water/groundwater exchange (SGE) zero is evaluated. The ensemble-based pareto trade-off between these two quantities shows that simulating an SGE of zero is not compatible with the historic observations.

### <a id='s15-2-10' />12.2.8 PESTPP-DA Output Files

The following table summarises the contents of files that are recorded by PESTPP-DA when it is asked to undertake highly-parameterised inversion. Most of these have been discussed above. It is assumed that the PEST control file on which the inversion process is based is named *case.pst*.

Since the parameters and observations being used can change across cycles, the PESTPP-DA output files for a given cycle may not contain all of the parameters and observations listed in the control file. However, any file tagged with “global” in the name will contain all parameters and observations listed in the control file.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 33%" />
<col style="width: 66%" />
</colgroup>
<thead>
<tr class="header">
<th><strong>File</strong></th>
<th><strong>Contents</strong></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td><em>case.rec</em></td>
<td>Run record file. This file records a complete history of the inversion process. It is available for user-inspection at any time during that process.</td>
</tr>
<tr class="even">
<td><em>case.rmr</em></td>
<td>Parallel run management record file.</td>
</tr>
<tr class="odd">
<td><em>case.log</em></td>
<td>Performance record. This file records the times at which various processing tasks commenced and completed.</td>
</tr>
<tr class="even">
<td><em>case.global.<;cycle>;.pe.csv</em></td>
<td>The “global” parameter ensemble at the end of cycle <;cycle>;.</td>
</tr>
<tr class="odd">
<td><em>case.global.<;cycle>;.oe.csv</em></td>
<td>The “global” simulated output (e.g., observation) ensemble at the end of cycle <;cycle>;.</td>
</tr>
<tr class="even">
<td><em>case.global.obs+noise.csv</em><br>
<em>case.global.obs+noise.jcb</em><br></td>
<td>The “global” observations plus noise ensemble. Depending on the value of <em>save_binary</em>, the file is stored in csv or binary format.</td>
</tr>
<tr class="odd">
<td><em>case.<;cycle>;.&lt iter &gt;.par.csv</em><br>
<em>case.<;cycle>;.&lt iter &gt;.par.jcb</em><br></td>
<td>The parameter ensemble at the end of cycle <;cycle>; and iteration &lt iter &gt;. Depending on the value of <em>save_binary</em>, the file is stored in csv or binary format</td>
</tr>
<tr class="even">
<td><em>case.<;cycle>;.&lt iter &gt;.obs.csv</em><br>
<em>case.<;cycle>;.&lt iter &gt;.obs.jcb</em><br></td>
<td>The simulated output (e.g., observation) ensemble at the end of cycle <;cycle>; and iteration &lt iter &gt;. Depending on the value of <em>save_binary</em>, the file is stored in csv or binary format</td>
</tr>
<tr class="odd">
<td><em>case.<;cycle>;.obs+noise.csv</em><br>
<em>case.<;cycle>;.obs+noise.jcb</em><br></td>
<td>The observations plus noise ensemble at the start of cycle <;cycle>;. Depending on the value of <em>save_binary</em>, the file is stored in csv or binary format.</td>
</tr>
<tr class="even">
<td><em>case.<;cycle>;.&lt iter &gt;.base.par</em></td>
<td>A pest parameter value file for the “base” realisation if present in the ensemble</td>
</tr>
<tr class="odd">
<td><em>case.<;cycle>;.&lt iter &gt;.base.rei</em></td>
<td>A pest residual value file for the “base” realisation if present in the ensemble</td>
</tr>
<tr class="even">
<td><em>case.global.prior.pe.csv</em><br>
<em>case.global.prior.pe.jcb</em><br></td>
<td>The global prior parameter ensemble. Depending on the value of <em>save_binary</em>, the file is stored in csv or binary format</td>
</tr>
<tr class="odd">
<td><em>case.global.phi.actual.csv</em></td>
<td>The global actual objective function (phi) ensemble csv record. “actual” refers to fact that these objective function values do not rely on the noise realisations.</td>
</tr>
<tr class="even">
<td><em>case.global.<;cycle>;.&lt iter &gt;.pcs.csv</em></td>
<td>The global parameter change summary for cycle <;cycle>; after iteration &lt iter &gt;</td>
</tr>
<tr class="odd">
<td><em>case.rnf</em></td>
<td>Binary file containing parameter values of permanently failed model runs. See section 5.4.1.</td>
</tr>
</tbody>
</table>

Table 12.1. Files recorded by PESTPP-DA.

## <a id='s15-3' />12.3 Summary of PESTPP-DA Control Variables

### <a id='s15-3-1' />12.3.1 General

Like all the tools in the PEST++ suite, PESTPP-DA uses a control file. Because the sequential assimilation process is unique to PESTPP-DA, it requires the version 2 control file, which should use external csv files for all sections. These external csv files have a column labelled “cycle” for parameter data, observation data, model input and model output information.

### <a id='s15-3-2' />12.3.2 Control Variables in the PEST Control File 

As has been discussed, PESTPP-DA shares its solution techniques with PESTPP-IES, PESTPP-DA uses many of the same optional control variables as PESTPP-IES. For example, both PESTPP-DA and PESTPP-IES use a prior parameter ensemble and users can supply these ensembles through existing files. In PESTPP-IES, this ensemble can optionally be supplied as *ies_parameter_ensemble.* In PESTPP-DA, the corresponding argument is *da_parameter_ensemble*. All PESTPP-IES arguments are also accepted by PESTPP-DA with the exceptions of *ies_include_base*, *ies_n_iter_reinflate*, and related variables. The command line options  /g /j /r are also rejected by PESTPP-DA. Users can supply both *ies_parameter_ensemble* and *da_parameter_ensemble* listed and PESTPP-DA will use the “da” argument. If only the “ies” argument is supplied, PESTPP-DA uses that value. In this way, users can use the same arguments for both PESTPP-DA and PESTPP-IES.

There are however, a few PESTPP-DA arguments that only apply to PESTPP-DA, these being the arguments that apply the cycle control process. 

### <a id='s15-3-3' />12.3.3 PEST++ Control Variables

Table 12.2 lists PEST++ control variables that are specific to only PESTPP-DA; many other optional control variables that can be used with PESTPP-DA are listed in section 9.4. All are optional. Defaults are in parentheses after the variable name. As is the usual protocol for members of the PEST++ suite, values of control variables are supplied as arguments to keywords which must be placed on lines within a PEST control file that begin with the “++” character string or as keywords in the enhanced control file format (see section 4.18).

Variables discussed in section 5.3.5 that control parallel run management are not listed in Table 12.2.

| Variable                    | Type | Role                                                                                                                                                                                                                                                                                                                                                                           |
|---------------------------------|----------|------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *da_hotstart_cycle(0)*           | integer  | The cycle number to start PESTPP-DA assimilation/simulation process. If no parameter and restart observation ensemble files are provided, a prior parameter ensemble is generated and used. If this argument is not supplied, the minimum cycle value found in control file quantities is used.                                                                                    |
| *da_noptmax_schedule*         | text     | A two-column ASCII file of integers (space, tab or comma delimited): the cycle number and the NOPTMAX value to use for that cycle. Each NOPTMAX value must be -1 or greater than zero. For cycles that are not listed, NOPTMAX from the control file is used, which must not be zero if this file is supplied. |
| *da_observation_cycle_table*  | text     | The name of a CSV file representing the cycle-specific observation values. The row index should be integer cycle numbers and the column labels (header) should be observation names from the control file – these observation names in the control must be assigned a non-zero weight to activate their use in this table. Missing values should be represented by an empty entry. |
| *da_parameter_cycle_table*    | text     | A csv file that supplies parameter values by cycle, in the same form as the observation and weight cycle tables described in section 12.2.4. Parameters listed in it take the tabulated value for each cycle. If not supplied, parameter values do not vary by cycle. |
| *da_stop_cycle*               | integer  | The cycle number after which PESTPP-DA stops. If not supplied, PESTPP-DA processes all cycles found.                                                                                                                                                                                                                                                                                   |
| *da_use_simulated_states(true)* | Boolean  | Use the simulated states at the end of each cycle as the initial states for the next cycle. Set this option to *false* only for cases that include both initial and final state parameters. Users are cautioned against setting it to *false* (see section 12.2.3).                                                                                         |
| *da_weight_cycle_table*       | text     | The name of a CSV file representing the cycle-specific weight values. The row index should be integer cycle numbers and the column labels (header) should be observation names from the control file – these observation names in the control must be assigned a non-zero weight to activate their use in this table. Missing values should be represented by an empty entry.      |

Table 12.2. PESTPP-DA specific control variables. PESTPP-DA shares all other control variables with PESTPP-IES.

# <a id='s16' />13. PESTPP-MOU

## <a id='s16-1' />13.1 Introduction

PESTPP-MOU is a tool for constrained single- and multiple-objective optimisation under uncertainty. It implements several “global” evolutionary algorithms: simulated binary crossover, differential evolution (including a self-adaptive variant), particle swarm optimisation, polynomial mutation and a gradient simplex. For multiple objectives it uses the Pareto dominance concepts and processes of NSGA-II and SPEA-2 to seek multidimensional Pareto frontiers. It also implements the same “chance” concepts and mechanics as PESTPP-OPT for the model outputs used in constraints and objectives.

## <a id='s16-2' />13.2 Theory

### <a id='s16-2-1' />13.2.1 Background and Basic Equations

The core concepts related to the use of PESTPP-MOU are:

- Objectives: quantities that PESTPP-MOU seeks to minimise or maximise. Objectives can be observations or prior information equations in the control file. Objectives based on observations may be uncertain because they are derived from model outputs.

- Constraints: inequality conditions that PESTPP-MOU respects while seeking the extrema of the objectives. Constraints can be “less than” or “greater than” type, and can be observations or prior information equations in the control file.

- Decision variables: parameters, defined in the parameter data section, that PESTPP-MOU adjusts to seek the extrema of the objectives.

- Parameters: adjustable quantities in the control file that are not decision variables. Parameters can induce uncertainty in model-based objectives and constraints.

- Parameter stack: an ensemble of parameter realisations. See the PESTPP-OPT section of this manual for the use of parameter stacks in risk-based optimisation.

- Individual: a complete set of decision variable values

- Population: a collection of individuals

- Generation: an iteration of an evolutionary algorithm. A new population is generated, evaluated with the model, and then a selection is made of the individuals that move on to the next generation.

- Generator: a component of an evolutionary algorithm that generates new individuals from current individuals

- Selector: a component of an evolutionary algorithm that selects which individuals are most “fit” to continue to the next generation.

PESTPP-MOU operates on populations of decision variables. The population is “evolved” across generations (iterations) so that each generation seeks to outcompete the previous one in finding the extrema of the objectives while respecting any constraints. A generator creates offspring from the current population. An environmental selector then compares the offspring and/or parents with each other. PESTPP-MOU implements several generators and two multi-objective environmental selectors (single-objective selection is trivial).

Available generators are:

- Differential evolution (*de*)

- Simulated binary crossover (*sbx*)

- Particle swarm optimisation (*pso*)---this is the default.

- Highly disruptive polynomial mutation (*pm*)

- Gradient simplex (*simplex*)

*mou_generator* accepts a comma-separated list, in which case the new members of each generation are divided equally among the listed generators. The *pso* generator cannot be combined with other generators.

### <a id='s16-2-2' />13.2.2 Evaluating chances in a population-based algorithm

PESTPP-OPT operates on a single solution, so it evaluates chances at a single point in decision-variable space. PESTPP-MOU operates on a population, so it must decide where and how often to evaluate the uncertainty of model-based constraints and objectives. As in PESTPP-OPT, both FOSM- and stack-based chances are supported. Because PESTPP-MOU is expected to be used on more nonlinear problems than PESTPP-OPT, stack-based chances are likely to be more appropriate.

Stack-based chances can be evaluated at every population individual (*opt_chance_points(all)*) or at a single representative point in decision-variable space, with the result broadcast to every individual (*opt_chance_points(single)*). With *opt_chance_points(all)*, *opt_num_chance_points* can be used to run the stack at only that many individuals of the population being run, picked to fill decision variable space (the first is the individual nearest the population mean and each later one is the individual farthest from those already picked); every other individual shares those stacks as described below. *opt_num_chance_points* can also be the name of a two-column file of generation numbers and numbers of individuals, so that the number changes as the optimisation goes (for example a few individuals early on and every individual in the last generation); a generation that is not listed uses the number of the last generation listed before it. A third choice, *opt_chance_points(pareto)*, also runs the stack at only a few individuals, at most *opt_num_chance_points* of them (5 if it is not set) each time chances are evaluated, and every other individual shares those stacks. For the initial population, where nothing has been run yet, the individuals are picked to fill decision variable space in the same way. In later generations they are taken from the current population in the order of the pareto sort (feasible and nondominated first, then the most isolated), skipping individuals that already have a stack, so no stack is run twice. The stacks of individuals that are still in the population are kept and the stacks of individuals that have left it are dropped. The size of the stack can also change as the optimisation goes: with *opt_chance_points(all)* or *opt_chance_points(pareto)*, *opt_stack_size* can be the name of a two-column file of generation numbers and stack sizes. The largest size in the file is the full stack, and a generation with a smaller size uses the first realizations of the full stack, so the realizations are common between individuals. A generation that is not listed uses the size of the last generation listed before it. An individual that already has a stack is not run again when the size grows, so an individual stacked early keeps its smaller stack; *opt_chance_share_size_weight* can be used so that sharing favours the larger stacks. Chances can also be reused across generations or evaluated anew. *opt_recalc_chance_every* re-evaluates them every N generations (the default of 1 re-evaluates them every generation), and *opt_chance_schedule* names a file that sets, generation by generation, when they are re-evaluated. Chances are always evaluated for the initial population.

Each option trades rigour against computational burden. The cheapest is to evaluate the stack at a single representative point for the initial population and reuse the result in all later generations, which requires the stack to be run only once. The most expensive is to evaluate the stack at every individual in every generation, which can require the full stack to be run hundreds or thousands of times. The best choice depends on the nonlinearity of the problem, the model run time and the available computing resources. Preliminary testing suggests that evaluating the stack at every individual of the initial population, and reusing the result in later generations, is a reasonable compromise in some settings.

When chances are reused for generations or *opt_num_chance_points* is used (with *opt_chance_points(all)*), or with *opt_chance_points(pareto)*, a population individual that does not have a stack of its own shares the stacks of the five nearest individuals that were, using inverse-distance weighting. Nearness is a blend of nearness in decision variable space, with each decision variable scaled by its bound range, and nearness in simulated constraint/objective space, with each scaled by its stack standard deviation; *opt_chance_share_dv_weight* sets the weight on the decision variable part. If stacks differ in size, *opt_chance_share_size_weight* can be used to favour individuals with larger stacks. From each sharing stack, the shift from the stack mean to the risk-based value is applied to the individual's own simulated constraint value, so the individual keeps its own simulated value and borrows only the spread. This assumes the individual's simulated value is close to the mean of its own (unevaluated) stack.

By default, the stacks that can be shared are those of the current generation (*opt_chance_points(all)*) or those of individuals that are still in the population (*opt_chance_points(pareto)*). Setting *mou_cumulative_stack* to true keeps every stack that has been run, including the stacks of individuals that have left the population. A stack does not go out of date: the same realizations are used in every generation, so a stack is always correct for the decision variable values it was run at. Keeping them costs no model runs, and as the generations pass, an individual without a stack is more likely to have stacked individuals nearby to share from. Only the simulated constraint values of each stack and the decision variable values it was run at are held in memory. If *opt_stack_size* changes between generations, the kept stacks differ in size and *opt_chance_share_size_weight* can be used to favour the larger ones. With *mou_archive_stack_eval*, archive members whose stack was run in an earlier generation are not run again.

Whenever stacks are shared, the solutions in the archive at the end of the run may have been judged feasible using a shift borrowed from other individuals rather than from a stack of their own. Setting *mou_archive_stack_eval* to true adds one more evaluation after the last generation: the stack is run at every archive member that does not already have one (a stack is never run twice at the same individual), every archive member is shifted using its own stack, and the archive is sorted again. Members that turn out to be infeasible or dominated are removed, so the archive that is written at the end of the run only holds solutions whose chance constraints were evaluated with their own stack.

Because the shift is taken from the stack mean, a single wild stack run (for example a model run that failed part way through but still wrote outputs) can move the mean a long way and give every individual that shares that stack a large, wrong shift, even though the stacked individual's own chance value, which is read directly from the sorted stack, may look fine. PESTPP-MOU checks every stack it evaluates for runs like this: for each constraint, a stack run is flagged when its distance from the stack median is more than 10 robust standard deviations (1.4826 times the median absolute deviation). It warns on the screen and in the record file when it finds them, lists them in *case.<gen>.stack_outliers.csv*, and, with *opt_chance_points(all)*, warns when those stacks are shared with individuals not in the stack. It does not drop them, so check the flagged runs and fix the model or the stack.


Chance constraints are not the only way to carry uncertainty through a PESTPP-MOU analysis. Setting *opt_use_robust* to *true* selects robust optimisation instead. Each population member is paired with its own realisation of the uncertain (adjustable, non-decision-variable) parameters, and the population is optimised as it stands. No risk shifting is done, because the uncertainty is carried by the pairing, so no chance runs are made. The two approaches are mutually exclusive: PESTPP-MOU stops with an error message if *opt_use_robust* is combined with a non-neutral *opt_risk*.

Robust optimisation requires at least one adjustable parameter group that is not listed in *opt_dec_var_groups*, and a stack of realisations of those parameters from which to draw the pairings. The stack is either supplied with *opt_par_stack* or drawn by PESTPP-MOU when *opt_stack_size* is set. The pairings use their own random sequence, seeded from *random_seed*, so a robust analysis repeats exactly when it is re-run with the same seed.

### <a id='s16-2-4' />13.2.3 PESTPP-MOU workflow

PESTPP-MOU starts by generating or loading a decision-variable population, depending on whether one is supplied. It evaluates this initial population by running the model once for each individual. It then generates a population of offspring using the generator(s) named by *mou_generator*, and evaluates the offspring with the model.

If chance processes are active (through *opt_risk*) and chances are to be evaluated in this generation (see *opt_recalc_chance_every* and *opt_chance_schedule*), the chance-related model runs are made at the same time as the offspring runs.

When all requested runs have finished, PESTPP-MOU uses the environmental selector named by *mou_env_selector* to keep the best individuals from the combined parent and offspring populations. These become the parent population for the next generation.

The definition of “best” depends on the problem formulation. For single-objective problems, the best individuals have objective values closest to the requested extremum (minimum or maximum). For multiple-objective problems, individuals are sorted and ranked by Pareto dominance, according to their position in objective space relative to all other individuals in the population. If constraints are present, infeasible individuals (those that violate constraints) are carried to the next generation only if there are too few feasible individuals. Infeasible individuals are ranked by their feasible distance: the sum, over all violated constraints, of the squared product of the violation and the weight of that constraint. Objectives do not contribute. For chance constraints, the violation is calculated after the risk shift has been applied. Because each violation is multiplied by its weight, the weights determine which constraints matter most when feasibility is being sought. Where constraints have different units or very different magnitudes, weights should be chosen so that violations of similar importance make similar contributions. The feasible distance of every individual is recorded in the *feasible_distance* column of the Pareto summary files. PESTPP-MOU uses the constrained fast nondominated sorting process of NSGA-II and a variant of the SPEA-II ranking process for constrained multiple-objective environmental selection.

### <a id='s16-2-5' />13.2.4 Advanced functionality

PESTPP-MOU provides several advanced functions to increase its value as a decision-support tool.

**Risk as an objective.** PESTPP-MOU can treat risk as an objective to be maximised (driven towards 1.0) simultaneously with the other objectives, so that it maps the trade-off between the objectives and risk. This option transforms the *opt_risk* argument into an objective. To activate it, include an adjustable parameter named *\_risk\_* (leading and trailing underscores required) in the PEST interface and set *mou_risk_objective* to *true*. This is useful where the risk stance is not known a priori, or where the desired stance results in largely infeasible solutions. However, treating risk as an objective increases the complexity and nonlinearity of the problem. This can require more generations and, in some cases, degrade the quality of the solution.

**Self-adaptive differential evolution.** The differential evolution controls (the *f* factor, the crossover rate and the mutation rate) are treated as decision variables. This is activated automatically when decision variables named *\_DE\_F\_*, *\_CR\_* and/or *\_MR\_* are present. Users must give these variables reasonable ranges.

PESTPP-MOU also supports surrogate-assisted multiobjective optimization (SAMOO). Users are referred to *Macasieb et al*, (2025) for the discussion of theories and description of the full algorithm. SAMOO performs two sets of MOO: the inner and outer iterations. Although this means that they each require their own PEST control files, both these iterations are facilitated using PESTPP-MOU. However, the inner iterations 
runs a surrogate model (preferably a Gaussian Process Regression (GPR) model) while the outer iteration executes the deterministic model. These models must be correctly reflected in the "model command line" section of their respective PEST control file. During the dominance sorting process in the inner iteration, the uncertainty of the emulator (i.e., GPR) needs to be considered through Probabilistic Pareto Dominance (PPD) evaluation. PPD looks into the overlap of confidence ellipsoids of GPR prediction of objective function values to decide which are probabilistically "better" individuals. This can be enabled by passing *NSGA_PPD* in the *mou_env_selector* argument. Moreover, the level of confidence for determining which individuals are probabilistically "better" must also be specified through the *mou_ppd_beta* (recommended value: between 0.5-0.7). Lastly, as PPD accounts for uncertainty of GPR prediction of the objective values, the standard deviation of GPR predictions must also be reported by the GPR; hence, each emulated objective observation must have a corresponding standard deviation observation in the "observation data" section of the PEST control file. This can be done either: by adding an observation that is the objective name with suffix “\_SD” for each emulated observation, or by supplying the objective standard deviation observation name (does not necessarily need to end in “\_SD”) under the "link_to" column of their respective objective observation name in the observation data external file. These standard deviation observations must have a weight of zero; a non-zero weight is an error. This works the same whether the objectives are listed in *mou_objectives* or found by PESTPP-MOU from the group names. Prior information objectives (including “\_risk\_” when *mou_risk_objective* is used) have no uncertainty: they need no standard deviation observation, and their standard deviation is taken as zero in the dominance sort (this is noted in the run record file). All objectives, prior information objectives included, are used when PESTPP-MOU marks the ends of each front during crowding.

During dominance sorting in the inner optimisation, the uncertainty of the emulator is accounted for through probabilistic Pareto dominance (PPD). PPD examines the overlap of the confidence ellipsoids of the GPR-predicted objective values to decide which individuals are probabilistically “better”. Activate PPD by setting *mou_env_selector* to *nsga_ppd*, and set the required level of confidence with *mou_ppd_beta* (recommended range 0.5 to 0.7). PPD also needs the standard deviation of each GPR prediction, so each emulated objective observation must have a corresponding standard deviation observation in the observation data section of the control file. Either add an observation named for the objective with the suffix *\_SD*, or give the name of the standard deviation observation (which need not end in *\_SD*) in the *link_to* column of the objective’s row in the observation data external file. Standard deviation observations must have a weight of zero; a non-zero weight is an error. This works the same whether the objectives are listed in *mou_objectives* or found by PESTPP-MOU from the group names. Prior information objectives (including “\_risk\_” when *mou_risk_objective* is used) have no uncertainty: they need no standard deviation observation, and their standard deviation is taken as zero in the dominance sort (this is noted in the run record file). All objectives, prior information objectives included, are used when PESTPP-MOU marks the ends of each front during crowding.


**Dropping violating members.** PESTPP-MOU honours the *drop_violations* column of the observation data section, which is described for PESTPP-IES in section 9.2.7. A population member whose simulated outputs violate an observation nominated in that column is removed from the population when its run is processed, rather than being carried forward and penalised. As in PESTPP-IES, the nomination respects observation weights, so a nominated observation with a weight of zero is not enforced. The same nomination also decides which runs may be abandoned before they finish when partial results are requested; see *request_partial_obs_interval* in section 5.3.5.

### <a id='s16-2-6' />13.2.5 Running PESTPP-MOU

PESTPP-MOU is run like all other tools in the PEST++ suite; see chapter 5. Model runs can be made in serial or in parallel.

**Restarting.** A PESTPP-MOU run can be restarted from the files recorded by an earlier run. The decision-variable population is supplied through *mou_dv_population_file*. If the names of its members carry generation numbers from the earlier run, the generation counter continues from the largest of them, so that new members do not repeat existing names.

If chances are not being used, the model outputs for that population can also be supplied, through *mou_obs_population_restart_file*. PESTPP-MOU then makes no model runs for the initial population. The two files must hold the same members; members found in only one of them are not used.

If stack-based chances are being used, *mou_obs_population_restart_file* cannot be used; PESTPP-MOU stops with an error message. Instead, the stack runs of the earlier run are reused. Where chances are evaluated at every population member (*opt_chance_points* is "all"), PESTPP-MOU records the stack runs of generation N in the files *case.N.nested.par_stack.csv* and *case.N.nested.obs_stack.csv* (or their binary equivalents, with an extension of *.jcb* or *.bin*). These files are recorded in every generation in which the stack is evaluated. A restart is made by supplying three files from the same generation:

- *mou_dv_population_file*: the population, for example *case.0.dv_pop.csv*
- *opt_par_stack*: the nested parameter stack, for example *case.0.nested.par_stack.csv*
- *opt_obs_stack*: the nested observation stack, for example *case.0.nested.obs_stack.csv*

Both stack files are required. PESTPP-MOU runs the model once for each population member, but does not repeat the stack runs. For a population of 30 members and a stack of 30 realisations, this is 30 model runs in place of 930. In later generations the stack is evaluated as usual, according to *opt_recalc_chance_every* or *opt_chance_schedule*.

Rows in the nested stack files are named "stack realisation||member name". Rows are matched to population members by member name, so the order of rows does not matter. A member needs at least three stack rows. A member that has no rows in the files, as happens when all of its stack runs failed in the earlier run, uses the stacks of nearby members, in the same way as during a normal run (see section 13.2.2). A member that appears in only one of the two stack files is not used, and is named in a warning in the run record file.

Because the model outputs are taken from files, the parameters, observations, decision variables and stack must be the same as in the earlier run. Observation values and weights can be changed. This allows constraint values and weights to be revised after the first generation without repeating its stack runs.

A restart can be made from the files of any generation. The generation 0 population is always recorded; the populations of later generations are only recorded if *mou_save_population_every* is used. Note that *case.N.dv_pop.csv* holds the members generated in generation N. Members carried forward from earlier generations, and the archive, are not part of it. If the stack was evaluated in generation N, a restart from the generation N files gives each member the same chance-shifted values that it had in the earlier run. If the stack was not evaluated in generation N, the most recently recorded nested stack files can be supplied instead. No member of the population then has a stack of its own, so every member uses the stacks of nearby members. The chance-shifted values are close to those of the earlier run, but they are not identical. This is because nearby members are identified using model outputs as well as decision variable values, and the nested stack files do not hold the model outputs of the members at which the stacks were evaluated.

In the same way, an existing set of nested stack files can be used with a new population, with every member using the stacks of nearby members. Care must be taken with member names when doing this. A member whose name appears in the nested stack files is given the stack recorded under that name, whatever its decision variable values. The members of a new population must therefore have names that do not appear in the nested stack files.

If NOPTMAX is zero, PESTPP-MOU runs the model once, using the values in the parameter data section of the control file. If NOPTMAX is -1, PESTPP-MOU evaluates the initial decision-variable population and any requested chance runs, records the outputs and stops.

Constraints/objectives are identified in exactly the same way as PESTPP-OPT: via the observation/prior information equation group names. Group names that start with “less_than” are identified as less-than constraints/minimization objectives; group names that start with “greater_than” are identified as greater-than constraints/maximization objectives. The distinction between constraints and objectives is made via the *mou_objectives* argument. Any observation and prior information equation names (not group names) passed via *MOU_OBJECTIVES* are treated as objectives, not constraints. Objectives must have a non-zero weight: listing a zero-weighted observation or prior information equation in *mou_objectives* is an error. If *mou_objectives* is not supplied, every non-zero-weighted observation and prior information equation in a “less_than” or “greater_than” group is treated as an objective, and zero-weighted ones are ignored. While it may seem tempting to make all constraints objectives, in practice, the algorithm elements encoded in PESTPP-MOU can tolerate up to 5 objectives, and, more realistically, 2-3 objectives may be a better choice. Also, note the dual behavior of one objective as a constraint and objective (see section 8.2.4). If a modeler wants to use a single model output as an objective and also subject it to a constraint, the same objective must be supplied to PEST++ twice with difference names/groups. This can help performance by focusing solutions around the optimal tradeoff portion of the Pareto frontier and not allowing the algorithm to waste time on solutions far from the Pareto efficient knee solution. 

Decision variables are distinguished from other parameters through *opt_dec_var_groups*, which lists the parameter groups whose members are decision variables. If it is not specified, all adjustable parameters are treated as decision variables. Global evolutionary methods do not scale to high dimensions; a realistic maximum is likely hundreds of decision variables.

### <a id='s16-2-7' />13.2.6 PESTPP-MOU Output Files

Table 13.1 summarises the files recorded by PESTPP-MOU. The PEST control file is assumed to be named *case.pst*. Population files are stored in CSV format or in binary (JCB) format, depending on the value of *save_binary*.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 33%" />
<col style="width: 66%" />
</colgroup>
<thead>
<tr class="header">
<th><strong>File</strong></th>
<th><strong>Contents</strong></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td><em>case.rec</em></td>
<td>Run record file. A complete history of the optimisation process, available for inspection at any time during the run.</td>
</tr>
<tr class="even">
<td><em>case.rmr</em></td>
<td>Parallel run management record file.</td>
</tr>
<tr class="odd">
<td><em>case.log</em></td>
<td>Performance record file. The times at which various processing tasks commenced and completed.</td>
</tr>
<tr class="even">
<td><em>case.pareto.summary.csv</em></td>
<td>Pareto-dominant solutions in each generation.</td>
</tr>
<tr class="odd">
<td><em>case.archive.dv_pop.csv</em><br>
<em>case.archive.obs_pop.csv</em></td>
<td>Decision-variable population and simulated outputs of the archive of nondominated solutions. Generation-specific versions are named <em>case.&lt iter &gt;.archive.dv_pop.csv</em> and <em>case.&lt iter &gt;.archive.obs_pop.csv</em>.</td>
</tr>
<tr class="odd">
<td><em>case.chance.obs_pop.csv</em><br>
<em>case.chance.obs_pop.jcb</em><br></td>
<td>Chance-shifted simulated outputs for the current generation.</td>
</tr>
<tr class="even">
<td><em>case.chance.dv_pop.csv</em><br>
<em>case.chance.dv_pop.jcb</em><br></td>
<td>Decision-variable population for the current generation that corresponds to the chance-shifted simulated outputs.</td>
</tr>
<tr class="odd">
<td><em>case.obs_pop.csv</em><br>
<em>case.obs_pop.jcb</em><br></td>
<td>Raw (unshifted) simulated outputs for the current generation.</td>
</tr>
<tr class="even">
<td><em>case.dv_pop.csv</em><br>
<em>case.dv_pop.jcb</em><br></td>
<td>Decision-variable population for the current generation that corresponds to the raw simulated outputs.</td>
</tr>
<tr class="odd">
<td><em>case.&lt iter &gt;.obs_pop.csv</em><br>
<em>case.&lt iter &gt;.obs_pop.jcb</em><br></td>
<td>Raw (unshifted) simulated outputs for generation &lt iter &gt;.</td>
</tr>
<tr class="even">
<td><em>case.&lt iter &gt;.dv_pop.csv</em><br>
<em>case.&lt iter &gt;.dv_pop.jcb</em><br></td>
<td>Decision-variable population for generation &lt iter &gt; that corresponds to the raw simulated outputs.</td>
</tr>
<tr class="odd">
<td><em>case.&lt iter &gt;.chance.obs_pop.csv</em><br>
<em>case.&lt iter &gt;.chance.obs_pop.jcb</em><br></td>
<td>Chance-shifted simulated outputs for generation &lt iter &gt;.</td>
</tr>
<tr class="even">
<td><em>case.&lt iter &gt;.chance.dv_pop.csv</em><br>
<em>case.&lt iter &gt;.chance.dv_pop.jcb</em><br></td>
<td>Decision-variable population for generation &lt iter &gt; that corresponds to the chance-shifted simulated outputs.</td>
</tr>
<tr class="odd">
<td><em>case.lineage.csv</em></td>
<td>Parents used to generate each offspring, by generation.</td>
</tr>
<tr class="even">
<td><em>case.rnf</em></td>
<td>Binary file containing parameter values of permanently failed model runs. See section 5.4.1.</td>
</tr>
</tbody>
</table>

Table 13.1. Files recorded by PESTPP-MOU.

## <a id='s16-3' />13.3 Summary of PESTPP-MOU Control Variables

Table 13.2 lists the PEST++ control variables that are specific to PESTPP-MOU. Many other optional control variables used by PESTPP-MOU are listed in the PESTPP-OPT section of this manual (section 8.4). All of these are optional, but variables not specific to PESTPP-OPT typically also apply to PESTPP-MOU. In particular, veriables defining decision variables and constraints use PESTPP-OPT variables. If a variable is not supplied, a default value is used. The default is shown in parentheses after the name of each variable. 

Variables discussed in section 5.3.5 that control parallel run management are not listed in the table. As is the usual protocol for members of the PEST++ suite, values of control variables are supplied as arguments to keywords which must be placed on lines within a PEST control file that begin with the “++” character string or as keywords in the enhanced control file format (see section 4.18).

| Variable | Type | Role |
  |---|---|---|
  | *Mou_population_size(100)* | int | The size of the population to use in PESTPP-MOU. Default is 100 |
  | *Mou_generator(PSO)* | text | The generator to use. Valid values are "de" (differential evolution), "pso" (particle swarm optimization), "sbx" (simulated binary cross over), and "pm" (polynomial mutation), "simplex" (gradient simplex with increased parallelism). Default is "pso"  |
  | *Mou_dv_population_file()* | text | A file ending in .csv or .jco/.jcb that contains the initial population to use. If not passed, the initial population is generated from a uniform distribution defined by decision variable upper and lower bounds. |
  | *Mou_obs_population_restart_file()* | text | File ending in .csv, .jcb, .jco or .bin that contains the simulation results to restart PESTPP-MOU  with. Requires *mou_dv_population_file* and it is up to the user to make sure these two files are coherent (e.g., from the same generation of a   previous PESTPP-MOU analysis). Cannot be used with chances; see section 13.2.5. |
  | *Mou_objectives()* | text | Comma-separated list of observations and/or prior information equations to use as objectives. These quantities must have a group name that defines the desired extrema to seek (minimize or maximize) using the same rules used to name constraints. Each must have a non-zero weight. |
  | *Mou_max_archive_size(500)* | int | The maximum number of solutions to track in the archive. Default is 500. |
  | *Mou_risk_objective(false)* | boolean | Flag to use risk-as-an-objective. Requires an adjustable parameter named "\_risk\_" and chance processes to be active. |
  | *Mou_verbose_level(1)* | int | Level of verbosity for PESTPP-MOU. 1 is minimal, 4 is everything. |
  | *Mou_env_selector(NSGA)* | text | Which environmental selector to use. Values are "nsga" or "spea". Default is "nsga" |
  | *Mou_crossover_probability(0.75)* | double | The crossover probability used in several generators. Default is 0.75 |
  | *Mou_mutation_probability()* | double | The mutation probability used in several generators. If not passed, then 1.0 over number of decision variables is used. |
  | *Mou_mating_selector(tournament)* | text | The mating selector to use. Values can be "tournament" or "random". Default is "tournament" |
  | *Mou_de_f(0.8)* | double | The differential evolution "f" factor. Default is 0.8 |
  | *Mou_save_population_every(-1)* | int | How often, in generations, to save the population files to disk. Default is -1 – don't save any generation-specific populations. |
  | *Mou_pso_cognitive_const(2.0)* | double | The particle swarm cognitive constant. The default is 2.0 |
  | *Mou_pso_inertia(0.7, 0.4, 0)* | double | The particle swarm omega values: IINERT, FINERT, INITER, respectively. If INITER is 0.0, inertia is kept constant throughout iterations. |
  | *Mou_pso_social_const(2.0)* | double | The particle swarm social constant. Default is 2.0 |
  | *Mou_pso_vmax_factor(0.8)* | double | The particle swarm VMAX. Default value is 0.8. |
  | *Mou_pso_alpha(1.0)* | double | Exponent α for pso fitness calculation. If set to 0.0, it is adjusted every iteration starting from α = 1.0 to RFIT. Default value is 1.0 |
  | *Mou_pso_rramp(-500)* | double | The particle swarm RRAMP variable that affects how α is adjusted each iteration (if α = 0.0 is passed). Default value is -500. |
  | *Mou_pso_rfit(2.0)* | double | The maximum value that the particle swarm α can take, if it is adjusted. |
  | *Mou_pso_dv_bound_handling(clamp)* | text | Method used to restore generated out of bound decision variable values. Values can be: "clamp": set to the nearest bound, "reperturb": keep drawing perturbations until it is within bounds; "hybrid": combination of clamp and reperturb. Default is "hybrid". |
  | *Mou_population_schedule()* | text | A two column ascii file that defines the size of the population to use for each generation. Generations not listed use *mou_population_size*. This can be useful for finding a group of feasible initial population individuals. |
  | *Mou_simplex_reflections(10)* | int | Number of poor performing individuals to reflect. Must be less than the population size minus 1. Default is 10. |
  | *Mou_simplex_factors(0.5,0.6,0.7,0.8)* | double | Backtracking points to test along each reflected simplex individual. |
  | *Mou_simplex_mutation(false)* | boolean | Flag to add Gaussian mutation to the reflected simplex individuals. Default is false. |
  | *Mou_use_multigen_population(false)* | boolean | Flag to retain and reuse all members across all generations when evaluating dominance and feasibility. This can result in re-enforcing the preference for feasible solutions, which can help with highly nonlinearly constrained problems. However, with a large population and many generations, this option can slow down the execution time of PESTPP-MOU since it must dominance sort a much larger number of members. Default is false. Note the option activates automatically when using chances with "all" chance points when chances are reused across generations. |
  | *Mou_archive_stack_eval(false)* | boolean | Flag to run the stack at every member of the archive after the last generation. Only used with stack-based chance constraints. The stack is run at each archive member that does not already have one, every archive member is then shifted using its own stack, and the archive is sorted again so that members that are no longer feasible or nondominated are removed. The archive files are written again with these values. The cost is one model run plus one stack for each archive member without a stack. |
  | *Mou_cumulative_stack(false)* | boolean | Flag to keep the stacks from earlier generations so that they can still be shared. Only used with stack-based chance constraints and *opt_chance_points* of "all" or "pareto". Without it, a stack is dropped when its individual leaves the population ("pareto") or when the stacks of the next generation are run ("all"). No extra model runs are made. |
  | *Opt_chance_schedule()* | text | A two column ascii file that defines when to re-evaluate chances. Generations not listed are set to false. This can be useful to have more granular control regarding chance evaluation. |
  | *Mou_ppd_beta(0.5)* | real | Level of confidence required for probabilistic Pareto dominance sorting when NSGA_PPD is used as environmental selector. Default is 0.50. |
  | *Opt_use_robust(false)* | boolean | Flag to use robust optimization instead of chance constraints: each population member is paired with its own realization of the uncertain parameters and no risk shifting is done. Mutually exclusive with a non-neutral *opt_risk*. Requires uncertain parameters (an adjustable group not listed in *opt_dec_var_groups*) and a stack, from either *opt_par_stack* or *opt_stack_size*. See section 13.2.2. Default is false. |
  | *Mou_max_nn_search()* | int | The number of nearest neighbours examined when crowding distance is calculated for probabilistic Pareto dominance sorting. Defaults to *mou_population_size*. |
  | *Mou_fit_gamma(0.25)* | double | The confidence level used in the crowding-distance calculation for probabilistic Pareto dominance sorting. If set to zero, it is derived from *mou_ppd_beta* and *mou_fit_epsilon* instead. Default is 0.25. |
  | *Mou_fit_epsilon(0.05)* | double | Used with *mou_ppd_beta* to derive the confidence level when *mou_fit_gamma* is zero. Default is 0.05. |
  | *Mou_shuffle_fixed_pars(false)* | boolean | Shuffle the per-member values of fixed parameters across the new population each generation, rather than keeping each member's fixed values with it. Only has an effect when the population carries per-member fixed parameter values. Default is false. |
  | *Random_seed(358183147)* | unsigned integer | Seed for the random number generator. Used for drawing the initial population, for the generators, for any chance-constraint stack, and for the member pairing under *opt_use_robust*. Also accepted as *rand_seed*. |

                        
Table 13.2. PESTPP-MOU specific control arguments. PESTPP-MOU shares many other control arguments with PESTPP-OPT


# <a id='s17' />14. PESTPP-SQP

## <a id='s17-1' />14.1 Introduction

PESTPP-SQP is a tool for constrained nonlinear optimisation that implements sequential quadratic programming (SQP) with ensemble-based gradient estimation for a single objective. It is designed for decision-support workflows in which the model is computationally expensive and the model-based constraints are complex, including chance constraints that account for uncertainty in constraint satisfaction.

At each iteration PESTPP-SQP forms a local quadratic model of the Lagrangian function around the current decision-variable vector. This replaces the nonlinear problem with a quadratic programming subproblem, whose Karush-Kuhn-Tucker (KKT) conditions are solved by a direct or null-space method. The Hessian of the Lagrangian is updated using BFGS or SR1, with automatic fallback to diagonal rescaling or steepest descent when the approximation is ill-conditioned.

Gradients are estimated from an ensemble, using the cross-covariance approach of Chen et al. (2009) as modified by Fonseca et al. (2015) (stochastic gradients). The gradient is computed from the cross-covariance between decision-variable perturbations and objective function responses across the ensemble. Singular value decomposition with user-controlled truncation thresholds forms the pseudoinverse of the decision-variable covariance matrix, which gives robustness when ensemble members are highly correlated.

A filter maintains a partial ordering of candidate points in the two-dimensional space of objective function value and constraint violation. This balances optimality and feasibility without rigid penalty weights. Once a KKT search direction has been computed, a line search evaluates candidate steps at user-specified scale factors along that direction, with optional adaptive refinement around promising candidates, and the filter selects the best step. A trust-region step is available as an alternative to the line search. A covariance adaptation mechanism generates the population proposals and helps to avoid convergence to local minima.

A working set tolerance controls the activation and deactivation of constraints. Optimisation can be hot-started from previous observation and decision-variable ensembles to reduce the cost of restarting. Chance constraints are evaluated at either a single representative point or all ensemble members, depending on *opt_chance_points*. The objective function, decision variables and constraints are defined using the same arguments and syntax as in PESTPP-OPT (see chapter 8).

## <a id='s17-2' />14.2 Theory

### <a id='s17-2-1' />14.2.1 Background and Basic Equations

PESTPP-SQP forms a local quadratic model of the Lagrangian function around the current decision-variable vector *x*. This approximates the nonlinear optimisation problem with a quadratic subproblem that can be solved efficiently. The constrained problem is

minimise *f*(*x*), subject to *g<sub>i</sub>*(*x*) ≤ 0, *i* = 1,…,*m* (14.1)

where *f* is the objective function and *g<sub>i</sub>* are the inequality constraints. The Lagrangian function is

*L*(*x*, *λ*) = *f*(*x*) + sum<sub>i</sub>*λ<sub>i</sub>g<sub>i</sub>*(*x*) (14.2)

where *λ<sub>i</sub>* ≥ 0 are the Lagrange multipliers of the inequality constraints. At iteration *k*, PESTPP-SQP approximates the Lagrangian around the current point (*x<sub>k</sub>*, *λ<sub>k</sub>*) as

*L*(*x<sub>k</sub>* + *d*, *λ<sub>k</sub>*) ≈ *L*(*x<sub>k</sub>*, *λ<sub>k</sub>*) + ∇<sub>x</sub>*L*(*x<sub>k</sub>*, *λ<sub>k</sub>*)<sup>T</sup>*d* + ½*d*<sup>T</sup>*B<sub>k</sub>d* (14.3)

where *d* is the search direction and *B<sub>k</sub>* approximates the Hessian matrix of the Lagrangian. The quadratic subproblem is then

minimise ∇*f*(*x<sub>k</sub>*)<sup>T</sup>*d* + ½*d*<sup>T</sup>*B<sub>k</sub>d*, subject to *g<sub>i</sub>*(*x<sub>k</sub>*) + ∇*g<sub>i</sub>*(*x<sub>k</sub>*)<sup>T</sup>*d* ≤ 0, *i* = 1,…,*m* (14.4)

Internal KKT solvers (direct and null-space) solve this subproblem, yielding a search direction *d<sub>k</sub>* that moves towards optimality while maintaining feasibility.

**Hessian approximation.** *B<sub>k</sub>* captures the curvature of the objective function and constraints. By default PESTPP-SQP updates it with the BFGS (Broyden-Fletcher-Goldfarb-Shanno) method with Powell damping, which keeps the approximation positive definite and the subproblems well conditioned. The SR1 (symmetric rank-1) update, which can represent indefinite curvature (for example near saddle points), and an ensemble-based approximation (StoSAG) are also available; see *sqp_hessian_update_method*. If the computed search direction is not a descent direction, or the Hessian approximation becomes ill-conditioned, PESTPP-SQP falls back to diagonal rescaling or steepest descent, so that progress continues when curvature information is unreliable.

The BFGS approximation starts as the identity matrix, which says nothing about the size of the curvature. Before the first update PESTPP-SQP therefore multiplies it by a single number worked out from the first step *s* and the change in gradient over that step *y*. The *sqp_bfgs_initial_scaling* option chooses that number:

- “yy_sy” (the default) uses *y<sup>t</sup>y / s<sup>t</sup>y*. This is the reciprocal of the scaling Nocedal and Wright (2006) give for the inverse Hessian, and it is what Dakota uses. It leans towards the steepest curvature, so on a badly scaled problem the first few steps can be short.
- “sy_ss” uses *s<sup>t</sup>y / s<sup>t</sup>Bs*, the curvature along the step that was taken. It is never larger than “yy_sy”.
- “sy_yy” uses *s<sup>t</sup>y / y<sup>t</sup>y*. It makes the approximation very small, so the search direction is long, is cut back to the step-length limit, and the line search does the rest. It uses no curvature in the early iterations, but it can be quick on a badly scaled problem.
- “identity” applies no scaling.
- “auto” builds the Hessian approximation each of the four gives, takes a trial step with each from the current point at each positive *sqp_alpha_mults* value, and keeps the one whose trial did best (a trial that meets the constraints beats one that does not, then the better objective). If a scaling leaves the first update skipped (the scaled approximation has no curvature along the step), the approximation as it was is tried for that scaling; scalings that are skipped share it, so it is tried once and the run record file says which ones it stands for. The choice is reported in the run record file. The trial steps cost one extra batch of model runs (up to four times the number of positive *sqp_alpha_mults* values), once per run, or again after each Hessian reset; they are used only to choose, and the iteration that follows makes its own candidates. This option needs the decision variable ensemble.

The scaling is applied once, at the first update (and again after the Hessian has been reset to the identity). Its effect fades as later updates accumulate.

**Search direction.** The equality-constrained subproblem is formed from the working set of active inequality constraints at the current point, that is, the constraints that are binding. PESTPP-SQP computes the search direction using either the null-space method (the default) or direct KKT solution; see *sqp_solve_method*. The null-space method applies a Householder QR decomposition to the Jacobian of the active constraints to obtain range-space (*Y*) and null-space (*Z*) basis matrices. It computes a reduced-space Newton step in the null space, and then applies a range-space correction to ensure feasibility. Singular value decomposition is used as a numerical fallback for specific sub-system solutions when LDLT decomposition fails.

**KKT conditions.** The KKT conditions drive both step computation and working set updates. At an optimal solution *x\**, the gradient of the objective function must be a weighted combination of the gradients of the active constraints, where the weights (the Lagrange multipliers) are non-negative for inequality constraints. The conditions are

∇*f*(*x\**) + sum<sub>i</sub>*λ<sub>i</sub>*∇*g<sub>i</sub>*(*x\**) = 0 (stationarity) (14.5)

*g<sub>i</sub>*(*x\**) ≤ 0 (primal feasibility) (14.6)

*λ<sub>i</sub>* ≥ 0 (dual feasibility) (14.7)

*λ<sub>i</sub>g<sub>i</sub>*(*x\**) = 0 (complementary slackness) (14.8)

Complementary slackness means that inactive constraints (*g<sub>i</sub>*(*x\**) < 0) have zero multipliers, whereas active constraints (*g<sub>i</sub>*(*x\**) = 0) can have positive multipliers. PESTPP-SQP uses these conditions to decide when constraints enter or leave the working set, and to compute search directions. Variable bounds are enforced at all times.

**Globalisation.** To converge from any starting point, PESTPP-SQP combines a filter method with a line search. The filter is an alternative to penalty functions. It holds a set of acceptable points in the two-dimensional space of objective function value and total constraint violation. A trial point is accepted if it improves either the objective function or the total constraint violation relative to the existing filter members, which creates a partial ordering (similar to Pareto analysis) that balances optimality and feasibility. The line search scales the search direction by the multipliers in *sqp_alpha_mults*, with optional adaptive refinement around promising candidates (*sqp_num_refined_search_pts*). Acceptance of a trial point is decided entirely by the filter.

### <a id='s17-2-2' />14.2.2 Gradient approximation

PESTPP-SQP estimates gradients using an ensemble-based stochastic approach similar in spirit to the gradient estimation used in PESTPP-IES. Gradients are estimated from the statistical relationships between decision-variable perturbations and objective function responses across an ensemble of realisations.

The approach follows the cross-covariance formulation of Chen et al. (2009), Dehdari and Oliver (2012) and Fonseca et al. (2015). For each ensemble member, decision-variable anomalies are computed as deviations from a “base” realisation (the current best decision-variable estimate, around which the gradient is approximated) rather than from the ensemble mean, as in PESTPP-IES. This localises the gradient estimate around the current point. The gradient is estimated as

∇*f* ≈ *C<sub>dd</sub>*<sup>+</sup>*C<sub>dJ</sub>* (14.9)

where *C<sub>dd</sub>* is the sample covariance matrix of the decision-variable ensemble, *C<sub>dd</sub>*<sup>+</sup> is its pseudoinverse, and *C<sub>dJ</sub>* is the sample cross-covariance between the decision-variable anomalies and the objective function anomalies. Following Dehdari and Oliver (2012), the pseudoinverse of *C<sub>dd</sub>* is computed using singular value decomposition (SVD) with user-controlled truncation thresholds (the EIGTHRESH and MAXSING variables in the *singular value decomposition* section of the control file). This limits ill-conditioning when ensemble members are highly correlated or nearly singular.

This ensemble gradient is the only gradient that PESTPP-SQP computes. Unlike other members of the PEST++ suite, it does not fall back on finite-difference derivatives, and it does not use a Jacobian for the search direction, so the remarks on finite-difference derivatives in section 3.3 do not apply to it. A PESTPP-SQP run therefore always needs an ensemble: either *sqp_num_reals* realisations drawn by PESTPP-SQP (50 by default), or an existing ensemble supplied through *sqp_dv_en*. If *sqp_num_reals* is zero and *sqp_dv_en* is not supplied, there is no means of estimating a gradient and PESTPP-SQP stops with an error message.

Because the gradient is estimated from a sample, its quality depends on the ensemble size, as for any Monte Carlo estimate. If there are too few realisations relative to the number of decision variables, *C<sub>dd</sub>* is poorly conditioned and the search direction is noisy. The SVD truncation described above limits this effect, and is why the default ensemble size is 50.

For computational efficiency, PESTPP-SQP supports subset selection. At each iteration, a subset of ensemble members is selected for the line search by ranking members by total constraint violation and retaining those with the lowest violation. The base realisation is always included. The full ensemble is used for gradient and Hessian estimation. This is particularly valuable for large problems, where evaluating every member at every candidate step would be prohibitively expensive.

The ensemble also supports optimisation under uncertainty. Because each member includes both decision variables and uncertain (adjustable, non-decision-variable) parameters, the ensemble represents a distribution of possible model outcomes. PESTPP-SQP offers two mutually exclusive ways to account for this uncertainty:

- Chance constraints (*opt_risk*): as in PESTPP-MOU and PESTPP-OPT, a stack of the uncertain parameters is run at a decision-variable point, and the resulting distribution shifts each constraint to a user-specified reliability level. Chances can be evaluated at a single representative point or across all members, depending on *opt_chance_points*.

- Robust optimisation (*opt_use_robust*): each decision-variable realisation is paired with its own uncertain-parameter realisation, and the ensemble is optimised as it stands. No risk shifting is done, because the uncertainty is carried by the pairing, so no stack is needed and no chance runs are made.

### <a id='s17-2-3' />14.2.3 Improving iterative realisation sampling using adaptive covariance

PESTPP-SQP uses a Covariance Matrix Adaptation (CMA)-inspired adaptive covariance mechanism to generate and update the decision-variable ensemble used for gradient estimation. It uses CMA principles, including rank-one and rank-mu covariance updates, evolution paths and CMA-derived learning rates. It differs from the standard CMA-ES algorithm in three respects. Parent selection is archive-based (members are ranked by constraint violation and feasibility rather than by the standard generational fitness sorting). The rank-mu update does not use negative weights. Step-size adaptation through a sigma evolution path is available as an experimental option, but is disabled by default (see *sqp_cma_stepsize_control*).

The covariance matrix is updated every iteration using the best-ranked members of the archive, so that new realisations are progressively better positioned around the current base realisation. Reinflation prevents degeneracy when the covariance matrix becomes ill-conditioned. Archives of feasible and infeasible solutions are maintained to guide the adaptation.

PESTPP-SQP also scales steps and gradients automatically. It monitors the size of steps relative to gradients and adjusts diagonal scaling factors accordingly. When the Hessian is unreliable or produces a non-descent direction, PESTPP-SQP falls back to a scaled identity matrix whose diagonal elements are based on these scaling factors.

The working set tolerance (*sqp_working_set_tol*) determines when constraints enter or leave the working set. It is adjusted automatically as the optimisation progresses: successful iterations tighten it and failures relax it, to maintain feasibility.

### <a id='s17-2-4' />14.2.4 PESTPP-SQP workflow

PESTPP-SQP follows an iterative workflow that combines SQP theory with ensemble-based gradient estimation and a filter-based globalisation strategy.

**1. Initialisation and setup.** PESTPP-SQP reads the PEST control file, identifies the decision variables (through *opt_dec_var_groups*), and defines the objective function from the observation and prior information equation groups. Previously saved observation and decision-variable ensembles can be supplied to avoid redundant model runs, which is particularly valuable for expensive models. The initial ensemble is either supplied by the user or drawn using the parameter covariance information.

**2. Gradient estimation and Hessian approximation.** PESTPP-SQP calculates the cross-covariances of the current decision-variable ensemble with the objective function (and with the constraints, to approximate the constraint Jacobian), and estimates the gradients as described in section 14.2.2. It then updates the Hessian approximation with BFGS with Powell damping (the default), SR1 or an ensemble-based approximation. BFGS maintains positive definiteness and so well-conditioned subproblems. SR1 can capture indefinite curvature. When curvature information is unreliable, PESTPP-SQP falls back to a scaled identity matrix.

**3. Quadratic programming subproblem.** PESTPP-SQP identifies the working set of active inequality constraints, using the current working set tolerance, and constructs the Jacobian of these constraints. It computes the search direction using the null-space method (the default) or direct KKT solution, as described in section 14.2.1.

**4. Globalisation and step acceptance.** A filter-based line search evaluates candidate steps at the scale multipliers in *sqp_alpha_mults*. Candidates are tested against parameter bounds and constraint satisfaction. The filter accepts trial points that improve either the objective function or the constraint violation, without unacceptable degradation in the other. The working set tolerance is tightened after successful iterations and relaxed after failures.

**5. Adaptive covariance ensemble update.** PESTPP-SQP updates the covariance of the decision-variable ensemble as described in section 14.2.3, using archive members ranked by constraint violation, and generates new realisations around the current base realisation. If the base solution is infeasible, reinflation expands the sampling distribution to restore exploration.

**6. Feasibility recovery.** If the number of consecutive infeasible iterations exceeds *sqp_max_consec_infeas_ies*, PESTPP-SQP switches to a feasibility search based on PESTPP-IES, which seeks feasibility only (for at most *sqp_seek_feas_max_iter* iterations) before returning to the main optimisation. If *sqp_use_ies_infeas* is true, the same search is also made before the first iteration when the initial solution is infeasible.

**Termination.** PESTPP-SQP monitors stagnation in objective function reduction and in constraint improvement, and checks the consistency of the KKT conditions for the active constraints to verify optimality. It also honours the standard PEST stop file.

**Dropping violating members.** PESTPP-SQP honours the *drop_violations* column of the observation data section, which is described for PESTPP-IES in section 9.2.7. A realisation whose simulated outputs violate an observation nominated in that column is dropped when its run is processed, at whichever stage of the iteration the run was made, so that it takes no part in the gradient estimate or the line search. The nomination respects observation weights, so a nominated observation with a weight of zero is not enforced. The same nomination also decides which runs may be abandoned before they finish when partial results are requested; see *request_partial_obs_interval* in section 5.3.5.

### <a id='s17-2-5' />14.2.5 Running PESTPP-SQP

PESTPP-SQP is run like all other tools in the PEST++ suite; see chapter 5. Model runs can be made in serial or in parallel, using the manager/agent workflow described there.

PESTPP-SQP requires a PEST control file (with parameters and bounds, observations and prior information equations, model command lines, and template and instruction files). It can also read observation and decision-variable ensembles (CSV, JCO or JCB) to hot-start the optimisation (*sqp_dv_en* and *sqp_restart_obs_en*), which avoids redundant model runs.


### <a id='s17-2-6' />14.2.6 PESTPP-SQP Output Files

Table 14.1 summarises the files recorded by PESTPP-SQP. The PEST control file is assumed to be named *case.pst*. Ensemble files are stored in CSV format or in binary (JCB) format, depending on the value of *save_binary*. In the following, N is the iteration number.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 33%" />
<col style="width: 66%" />
</colgroup>
<thead>
<tr class="header">
<th><strong>File</strong></th>
<th><strong>Contents</strong></th>
</tr>
</thead>
<tbody>
<tr class="odd">
<td><em>case.rec</em></td>
<td>Run record file. A complete history of the optimisation process, with per-iteration summaries of objective function values, constraint violations, working set and filter decisions, and Hessian updates.</td>
</tr>
<tr class="even">
<td><em>case.rmr</em></td>
<td>Parallel run management record file.</td>
</tr>
<tr class="odd">
<td><em>case.log</em></td>
<td>Performance record file. The times at which various processing tasks commenced and completed.</td>
</tr>
<tr class="even">
<td><em>case.phi_viol.summary.csv</em></td>
<td>Objective function value and total constraint violation of the accepted solution at each iteration.</td>
</tr>
<tr class="odd">
<td><em>case.base.par</em></td>
<td>Decision-variable values of the current accepted solution (the base realisation). Overwritten each iteration (ensemble mode).</td>
</tr>
<tr class="even">
<td><em>case.base.par</em></td>
<td>Decision variable values of the current accepted solution (the &ldquo;base&rdquo; realization). Overwritten each iteration (ensemble mode).</td>
</tr>
<tr class="odd">
<td><em>case.&lt;N&gt;.base.par</em></td>
<td>Decision variable values of the accepted solution at iteration N.</td>
</tr>
<tr class="even">
<td><em>case.base.rei</em></td>
<td>Residuals file for the current accepted solution. Overwritten each iteration (ensemble mode).</td>
</tr>
<tr class="odd">
<td><em>case.&lt;N&gt;.base.rei</em></td>
<td>Residuals file for the accepted solution at iteration N.</td>
</tr>
<tr class="even">
<td><em>case.phi_viol.summary.csv</em></td>
<td>Objective function value and total constraint violation of the accepted solution at each iteration.</td>
</tr>
<tr class="odd">
<td><em>case.&lt;N&gt;.jcb</em></td>
<td>Jacobian matrix at iteration N; N = 0 is the initial Jacobian (finite difference mode only).</td>
</tr>
<tr class="even">
<td><em>case.&lt;N&gt;.dv_candidates.csv</em></td>
<td>Candidate decision variable values evaluated during the line search (or trust region step) at iteration N.</td>
</tr>
<tr class="odd">
<td><em>case.&lt;N&gt;.oe_candidates.csv</em></td>
<td>Model outputs (and prior information values) of the candidates in <em>case.&lt;N&gt;.dv_candidates.csv</em>.</td>
</tr>
<tr class="even">
<td><em>case.&lt;N&gt;.par.csv</em><br>
<em>case.&lt;N&gt;.par.jcb</em></td>
<td>Decision variable ensemble at iteration N; N = 0 is the initial ensemble (ensemble mode). Depending on the value of <em>SAVE_BINARY</em>, the file may be stored in csv format or binary format.</td>
</tr>
<tr class="odd">
<td><em>case.&lt;N&gt;.obs.csv</em><br>
<em>case.&lt;N&gt;.obs.jcb</em></td>
<td>Observation ensemble at iteration N; N = 0 is the initial ensemble (ensemble mode). Depending on the value of <em>SAVE_BINARY</em>, the file may be stored in csv format or binary format.</td>
</tr>
<tr class="even">
<td><em>case.&lt;N&gt;.pcs.csv</em></td>
<td>Decision variable change summary for iteration N (ensemble mode).</td>
</tr>
<tr class="odd">
<td><em>case.&lt;N&gt;.CMA.cov</em><br>
<em>case.&lt;N&gt;.CMA.jcb</em></td>
<td>Adaptive covariance matrix at iteration N. Only recorded if <em>sqp_save_cov_every</em> is greater than zero. Depending on the value of <em>SAVE_BINARY</em>, the file may be stored in ASCII format or binary format.</td>
</tr>
<tr class="even">
<td><em>case.mean.par.csv</em><br>
<em>case.mean.obs.csv</em></td>
<td>Mean decision variable values of the initial ensemble and the corresponding model outputs. Only recorded if NOPTMAX is set to -2.</td>
</tr>
<tr class="odd">
<td><em>case.0.par_stack.csv</em><br>
<em>case.&lt;N&gt;.obs_stack.csv</em></td>
<td>Parameter stack and observation stacks used for stack-based chance constraints (see section 8.1.5). Only recorded if chance constraints are active and are not FOSM-based. Depending on the values of <em>SAVE_BINARY</em> and <em>SAVE_DENSE</em>, these files may instead have a <em>.jcb</em> or <em>.bin</em> extension.</td>
</tr>
<tr class="even">
<td><em>feas_ies_&lt;N&gt;_case.*</em></td>
<td>Files recorded by the PESTPP-IES-based feasibility search started at iteration N. Only recorded if <em>sqp_use_ies_infeas</em> is true or the solution has been infeasible for more than <em>sqp_max_consec_infeas_ies</em> consecutive iterations. These files follow the PESTPP-IES naming conventions (see section 9).</td>
</tr>
<tr class="odd">
<td><em>case.rnf</em></td>
<td>Binary file containing parameter values of permanently failed model runs. See section 5.4.1.</td>
</tr>
</tbody>
</table>  

Table 14.1. Files recorded by PESTPP-SQP.


## <a id='s17-3' />14.3 Summary of PESTPP-SQP Control Variables
### <a id='s17-3-1' />14.3.1 General

Like all the tools in the PEST++ suite, PESTPP-MOU uses a control file, template files, and instruction files.

### <a id='s17-3-2' />14.3.2 Control Variables in the PEST Control File 

### <a id='s17-3-3' />14.3.3 PEST++ Control Variables

Table 14.2 lists PEST++ control variables that are specific to only PESTPP-SQP. The objective function is identified using the same control variable used for PESTPP-OPT. Likewise, constraints are identified the same way as in PESTPP-OPT/MOU (via group names and inequality sense). If a variable is not supplied, a default value is employed. The value of the default is presented along with the name of each variable in the table below.

Variables discussed in section 5.3.5 that control parallel run management are not listed in table 14.2. Variables prefixed with *sqp_debug_* are intended for development and testing only and are also not listed.

| Variable                        | Type | Role                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                   |
|-------------------------------------|----------|----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| *sqp_num_reals(50)*                   | integer  | Number of decision-variable realizations used to estimate the stochastic gradient. Must be positive: PESTPP-SQP implements the ensemble gradient only, so a value of 0 or less leaves it with no way to compute a search direction and the run is refused. Ignored when *sqp_dv_en* supplies an ensemble, which brings its own size. |
| *sqp_dv_en()*                         | text     | Initial decision-variable ensemble file (CSV/JCO/JCB). If omitted, draws from prior parameter covariance. |
| *sqp_restart_obs_en()*                | text     | Observation ensemble for warm-starting (CSV/JCO/JCB); must be matched to the DV ensemble. |
| *sqp_alpha_mults(0.001,0.005,0.01,0.1,0.5,1.0)* | list of reals | Line-search scale multipliers applied to the KKT search direction. |
| *sqp_num_refined_search_pts(1)*       | integer  | Number of intermediate (adaptively refined) candidate points added around the best line-search scale factor. |
| *sqp_filter_tol(0.001)*               | real     | Tolerance for objective/violation dominance in the filter acceptance criterion. |
| *sqp_working_set_tol(0.10)*           | real     | Relative tolerance used to classify an inequality constraint as active (in the working set). |
| *sqp_viol_pad(1e-4)*                  | real     | Feasibility tolerance used by the filter. Individual constraint violations smaller than this value are ignored, and a solution whose total constraint violation is smaller than this value is treated as feasible. |
| *sqp_update_hessian(true)*            | boolean  | Enable Hessian updates each iteration. If false, the identity matrix is used throughout. |
| *sqp_hessian_update_method(BFGS)*     | text     | Hessian update formula: BFGS (default, with Powell damping), SR1, or STOSAG (ensemble-approximated curvature). |
| *sqp_bfgs_initial_scaling(yy_sy)*     | text     | The scale put on the Hessian approximation before the first BFGS update: “yy_sy” (default), “sy_ss”, “sy_yy”, “identity”, or “auto” to try all four and keep the best. |
| *sqp_powell_damping_factor(0.2)*      | real     | Damping factor used in Powell's modification to the BFGS update to maintain positive definiteness. |
| *sqp_hess_max_cond_num(1e8)*          | real     | Maximum condition number allowed for the Hessian before regularization is applied. |
| *sqp_reset_hessian_every(-1)*         | integer  | Reset the Hessian to the identity every N iterations. -1 disables periodic resets. |
| *sqp_use_ensemble_approx_hessian(true)* | boolean | Use the ensemble-approximated (STOSAG-based) curvature to initialize the Hessian at the first iteration. |
| *sqp_solve_method(NULL)*              | text     | KKT subproblem solver: NULL (null-space method, default) or DIRECT (direct KKT solve). |
| *sqp_rescale_search_dir(true)*        | boolean  | Rescale the KKT search direction by parameter ranges prior to the line search. |
| *sqp_subset_size(-10)*                | integer  | Number of ensemble members used in the line search. Negative values are interpreted as a percentage of the current ensemble size. |
| *sqp_enforce_bounds(true)*            | boolean  | Clamp line search candidate decision variables to their bounds before they are run. |
| *opt_use_robust(false)*               | boolean  | Robust optimization: each decision-variable realization is paired with its own uncertain-parameter realization and the ensemble is optimized as it stands. **No risk shifting is done**, so this cannot be combined with a non-neutral *opt_risk*. Supported by PESTPP-SQP and PESTPP-MOU; PESTPP-OPT rejects it. For PESTPP-SQP, a supplied *sqp_dv_en* must contain the uncertain parameters. For PESTPP-MOU, see section 13.2.2. |
| ~~*sqp_risk*~~                        | —        | **Retired.** It was both a risk value and a switch selecting ensemble-based shifting, and it silently overrode *opt_risk*. Use *opt_risk* for chance constraints, or *opt_use_robust* for robust optimization. |
| *sqp_max_consec_infeas_ies(3)*        | integer  | Number of consecutive infeasible iterations before switching to IES-based feasibility recovery. |
| *sqp_seek_feas_max_iter(3)*           | integer  | Maximum number of IES iterations allowed during feasibility recovery. |
| *sqp_scale_down_factor(1.0)*          | real     | Factor by which the base search-direction scale is reduced when the previous step was rejected. |
| *sqp_cma_parent_num(-1)*              | integer  | Number of parent members used in the adaptive covariance update. -1 defaults to lambda/4. |
| *sqp_cma_c1(-1)*                      | real     | Rank-one learning rate for the covariance update. -1 uses the auto-computed CMA default. |
| *sqp_cma_cmu(-1)*                     | real     | Rank-mu learning rate for the covariance update. -1 uses the auto-computed CMA default. |
| *sqp_cma_cc(-1)*                      | real     | Cumulation time scale for the rank-one evolution path. -1 uses the auto-computed CMA default. |
| *sqp_cma_reinflation_factor(-1)*      | real     | Multiplicative reinflation applied to the covariance matrix when the base realization is infeasible. -1 disables explicit reinflation. |
| *sqp_max_reinflation_cond_num(500.0)* | real     | Maximum covariance matrix condition number permitted before reinflation is triggered. |
| *sqp_save_cov_every(-1)*              | integer  | Save the adaptive covariance matrix every N iterations. -1 disables saving. |
| *sqp_cma_stepsize_control(false)*     | boolean  | Enable experimental step-size adaptation via a sigma evolution path. Disabled by default. |
| *sqp_search_method(line)*             | text     | How the step length along the search direction is chosen. “line”, “line_search” or “ls” performs a line search over *sqp_alpha_mults*; “trust_region”, “trust” or “tr” uses a trust region instead. Default is “line”. |
| *sqp_cma_bound_handling(reject)*      | text     | What to do with an adaptive-covariance draw that falls outside the decision variable bounds. “reject” redraws the whole vector, up to a maximum number of attempts; “reflect” folds the offending decision variable back inside its bounds; “clip” pins it to the bound. Default is “reject”, but on problems with many decision variables whole-vector rejection can dominate the run time, and “reflect” or “clip” is then the better choice. |
| *sqp_use_ies_infeas(false)*           | boolean  | If the initial solution violates the constraints, use the PESTPP-IES-based feasibility search to find a feasible point before the optimization proper begins. See also *sqp_max_consec_infeas_ies* and *sqp_seek_feas_max_iter*. Default is false. |
| *random_seed(358183147)*                | unsigned integer | Seed for the random number generator. Used for drawing the decision-variable ensemble, for the adaptive covariance draws, and for any chance-constraint stack. Also accepted as *rand_seed*. |

Table 14.2 lists the PEST++ control variables that are specific to PESTPP-SQP. The objective function is identified using the same control variable as for PESTPP-OPT (*opt_obj_func*). Constraints are identified as in PESTPP-OPT and PESTPP-MOU, through group names and inequality sense. Decision variables and other general optimisation concepts are also defined using PESTPP-OPT variables. All of these variables are optional. If a variable is not supplied, a default value is used. The default is shown in parentheses after the name of each variable. Variables discussed in section 5.3.5 that control parallel run management are not listed in the table.  

As is the usual protocol for members of the PEST++ suite, values of control variables are supplied as arguments to keywords which must be placed on lines within a PEST control file that begin with the “++” character string or as keywords in the enhanced control file format (see section 4.18).

| Variable | Type | Role |
|---|---|---|
| *opt_use_robust(false)* | Boolean | Use robust optimisation: each decision-variable realisation is paired with its own uncertain-parameter realisation, and the ensemble is optimised as it stands. No risk shifting is done, so this cannot be combined with a non-neutral *opt_risk*. Supported by PESTPP-SQP and PESTPP-MOU; PESTPP-OPT rejects it. For PESTPP-SQP, a supplied *sqp_dv_en* must contain the uncertain parameters. For PESTPP-MOU, see section 13.2.2. |
| *random_seed(358183147)* | unsigned integer | Seed for the random number generator. Used for drawing the decision-variable ensemble, for the adaptive covariance draws and for any chance-constraint stack. Also accepted as *rand_seed*. |
| *sqp_alpha_mults(0.001,0.005,0.01,0.1,0.5,1.0)* | real | Line-search scale multipliers applied to the KKT search direction. |
| *sqp_cma_bound_handling(reject)* | text | How to treat an adaptive covariance draw that falls outside the decision-variable bounds. “reject” redraws the whole vector, up to a maximum number of attempts; “reflect” folds the offending decision variable back inside its bounds; “clip” pins it to the bound. On problems with many decision variables, whole-vector rejection can dominate the run time, and “reflect” or “clip” is then a better choice. |
| *sqp_cma_c1(-1)* | real | Rank-one learning rate for the covariance update. -1 uses the automatically computed CMA default. |
| *sqp_cma_cc(-1)* | real | Cumulation time scale for the rank-one evolution path. -1 uses the automatically computed CMA default. |
| *sqp_cma_cmu(-1)* | real | Rank-mu learning rate for the covariance update. -1 uses the automatically computed CMA default. |
| *sqp_cma_parent_num(-1)* | integer | Number of parent members used in the adaptive covariance update. -1 uses one quarter of the ensemble size. |
| *sqp_cma_reinflation_factor(-1)* | real | Multiplicative reinflation applied to the covariance matrix when the base realisation is infeasible. -1 disables explicit reinflation. |
| *sqp_cma_stepsize_control(false)* | Boolean | Enable experimental step-size adaptation through a sigma evolution path. |
| *sqp_debug_cma(false)* | Boolean | Debugging flag. Record the CMA-approximated covariance matrix and update metrics. |
| *sqp_debug_enable_constraint_weighted_jco(true)* | Boolean | If true, the constraint gradients are estimated using realisation weights specific to each constraint in the cross-covariance calculation. If false, all realisations are weighted equally. |
| *sqp_debug_hessian(false)* | Boolean | Debugging flag. Record the Hessian approximation, including after regularisation, in the run record file. |
| *sqp_debug_stosag_grad(false)* | Boolean | Debugging flag. Record the gradient calculated from the ensemble (StoSAG) in the run record file. |
| *sqp_dv_en* | text | Initial decision-variable ensemble file (CSV, JCO or JCB). If not supplied, realisations are drawn from the prior parameter covariance. |
| *sqp_enforce_bounds(true)* | Boolean | Clamp line-search candidate decision variables to their bounds before they are run. |
| *sqp_filter_tol(0.001)* | real | Tolerance for objective function and violation dominance in the filter acceptance criterion. |
| *sqp_hess_max_cond_num(1e8)* | real | Maximum condition number allowed for the Hessian before regularisation is applied. |
| *sqp_hessian_update_method(bfgs)* | text | Hessian update formula: “bfgs” (with Powell damping), “sr1” or “stosag” (ensemble-approximated curvature). |
| *sqp_bfgs_initial_scaling(yy_sy)* | text | The scale put on the Hessian approximation before the first BFGS update: “yy_sy” (the default), “sy_ss”, “sy_yy”, “identity”, or “auto” to try all four and keep the best. |
| *sqp_max_consec_infeas_ies(3)* | integer | Number of consecutive infeasible iterations after which PESTPP-SQP switches to PESTPP-IES-based feasibility recovery. |
| *sqp_max_reinflation_cond_num(500.0)* | real | Maximum condition number of the covariance matrix permitted before reinflation is triggered. |
| *sqp_num_reals(50)* | integer | Number of decision-variable realisations used to estimate the stochastic gradient. Must be positive: PESTPP-SQP uses only the ensemble gradient, so a value of zero or less leaves it with no way to compute a search direction and the run is refused. Ignored when *sqp_dv_en* supplies an ensemble, which brings its own size. |
| *sqp_num_refined_search_pts(1)* | integer | Number of intermediate (adaptively refined) candidate points added around the best line-search scale factor. |
| *sqp_powell_damping_factor(0.2)* | real | Damping factor used in Powell’s modification of the BFGS update to maintain positive definiteness. |
| *sqp_rescale_search_dir(true)* | Boolean | Rescale the KKT search direction by parameter ranges before the line search. |
| *sqp_reset_hessian_every(-1)* | integer | Reset the Hessian to the identity matrix every N iterations. -1 disables periodic resets. |
| *sqp_restart_obs_en* | text | Observation ensemble file (CSV, JCO or JCB) with which to hot-start. Must correspond to the decision-variable ensemble. |
| *sqp_risk* | n/a | Deprecated. PESTPP-SQP stops with an error message if it is supplied. Use *opt_risk* for chance constraints, or *opt_use_robust* for robust optimisation. |
| *sqp_save_cov_every(-1)* | integer | Save the adaptive covariance matrix every N iterations. -1 disables saving. |
| *sqp_scale_down_factor(1.0)* | real | Factor by which the base search-direction scale is reduced when the previous step was rejected. |
| *sqp_search_method(line)* | text | How the step length along the search direction is chosen. “line”, “line_search” or “ls” performs a line search over *sqp_alpha_mults*. “trust_region”, “trust” or “tr” uses a trust region instead. |
| *sqp_seek_feas_max_iter(3)* | integer | Maximum number of PESTPP-IES iterations during feasibility recovery. |
| *sqp_solve_method(null)* | text | KKT subproblem solver: “null” (null-space method) or “direct” (direct KKT solution). |
| *sqp_subset_size(-10)* | integer | Number of ensemble members used in the line search. Negative values are interpreted as a percentage of the current ensemble size. |
| *sqp_update_hessian(true)* | Boolean | Update the Hessian every iteration. If false, the identity matrix is used throughout. |
| *sqp_use_ensemble_approx_hessian(true)* | Boolean | Use the ensemble-approximated (StoSAG-based) curvature to initialise the Hessian at the first iteration. |
| *sqp_use_ies_infeas(false)* | Boolean | If the initial solution violates the constraints, use the PESTPP-IES-based feasibility search to find a feasible point before the optimisation begins. See also *sqp_max_consec_infeas_ies* and *sqp_seek_feas_max_iter*. |
| *sqp_viol_pad(1e-4)* | real | Feasibility tolerance used by the filter. Individual constraint violations smaller than this value are ignored, and a solution whose total constraint violation is smaller than this value is treated as feasible. |
| *sqp_working_set_tol(0.10)* | real | Relative tolerance used to classify an inequality constraint as active (in the working set). |

Table 14.2. PESTPP-SQP control variables. PESTPP-SQP shares many other control variables with PESTPP-OPT.


# <a id='s18' />15. References

Ahlfeld, D.P. and Mulligan, A.E., 2000. Optimal Management of Flow in Groundwater Systems. Vol 1. Academic Press.

Alfonso, M., and Oliver, D.S. 2019. Evaluating prior predictions of production and seismic data. Computational Geosciences.

Campolongo, F., Cariboni, J., Saltelli, A. and Schoutens, W., 2005, Enhancing the Morris Method, *in* Hanson, K.M., and Hemez, F.M, eds., Sensitivity analysis of model output - Proceedings of the 4th International Conference on Sensitivity Analysis of Model Output (SAMO 2004) Santa Fe, New Mexico, March 8–11, 2004: Los Alamos National Laboratory Research Library, p. 369–379.

Chan, N., 1994. Partial infeasibility method for chance-constrained aquifer management. *J. Water Resour. Plan. Manag.* 120 (1), 70-89.

Charnes, A., Cooper, W.W., 1959. Chance-constrained programming. *Manag. Sci*. 6 (1), 73-79.

Chen, Y. and Oliver, D. S., 2013. Levenberg–Marquardt forms of the iterative ensemble smoother for eﬃcient history-matching and uncertainty quantiﬁcation. *Computational Geosciences*. 17(4), 689–703.

Chen, Y. and Oliver, D.S., 2016. Localization and regularization for iterative ensemble smoothers. *Comput. Geosci.* DOI 10.1007/s10596-016-9599-7.

Coello, C.A.C., Pulido, G.T., Lechuga, M.S., (2004). Handling multiple objectives with particle swarm optimization. *IEEE Transactions on Evolutionary Computing* 8. doi: <https://doi.org/10.1109/tevc.2004.826067>.

Dehdari, V., and Oliver, D.S., (2012). "Sequential Quadratic Programming for Solving Constrained Production Optimization–Case Study From Brugge Field." *SPE Journal* (17) 874–884. doi: <https://doi.org/10.2118/141589-PA>

Doherty, J., 2015. Calibration and uncertainty analysis for complex environmental models. Published by Watermark Numerical Computing, Brisbane, Australia. 227pp. ISBN: 978-0-9943786-0-6. doi: <http://www.pesthomepage.org>.

Doherty, J., 2018a. Manual for PEST: Model-Independent Parameter Estimation. Part 1: PEST, SENSAN and Global Optimisers. Watermark Numerical Computing, Brisbane, Australia. Downloadable from [www.pesthomepage.org](http://www.pesthomepage.org).

Doherty, J., 2018b. Manual for PEST: Model-Independent Parameter Estimation. Part 2: PEST Utility Support Software. Watermark Numerical Computing, Brisbane, Australia. Downloadable from [www.pesthomepage.org](http://www.pesthomepage.org).

Doherty, J., White, J. and Welter, D., 2018c PEST and PEST++: An Overview. Watermark Numerical Computing, Brisbane, Australia. Downloadable from [www.pesthomepage.org](http://www.pesthomepage.org).

Doherty, J. and Welter, D., 2010, A short exploration of structural noise, *Water Resour. Res*., 46, W05525, doi:10.1029/2009WR008377.

Doherty, J., Welter, D. and White, J.T. 2018. Overview of the PEST and PEST++ Suites. *Caelum*. Downloadable from <http://www.caelumsoftware.org>

Eberhart, R., Kennedy, J., (1995). A new optimizer using particle swarm theory. *Micro Machine and Human Science, Sixth International Symposium on*. doi: <https://doi.org/10.1109/MHS.1995.494215>.

Emerick, A. A., & Reynolds, A. C. 2013. Ensemble smoother with multiple data assimilation. Computers & Geosciences, 55, 3-15.

Engelbrecht, A.P., 2007. Computational intelligence: an introduction. John Wiley & Sons.

Evans, M., Moshonov, H. 2006. Checking for prior data conflict. Bayesian Analysis.

Evensen, G. 2003. The ensemble Kalman filter: Theoretical formulation and practical implementation. Ocean dynamics, 53(4), 343-367.

Fienen, M.N., Doherty, J.E., Hunt, R.J., and Reeves, H.W., 2010. Using Prediction Uncertainty Analysis to Design Hydrologic Monitoring Networks: Example Applications from the Great Lakes Water Availability Pilot Project. U.S. Geological Survey Scientific Investigations Report 2010–5159, 44 p. \[http://pubs.usgs.gov/sir/2010/5159 \]

Fienen, M.N., White, J.T. and Hayek, M., 2025. Parameter estimation with the Gauss–Levenberg–Marquardt algorithm: An intuitive guide. Groundwater, 63(1), pp.93-104. \[https://doi.org/10.1111/gwat.13433 \]

Fonseca, R. M., Leeuwenburgh, O., Van den Hof, P. M., and J. D. Jansen. "Improving the Ensemble Optimization Method Through Covariance Matrix Adaptation (CMA-EnOpt)." Paper presented at the SPE Reservoir Simulation Symposium, The Woodlands, Texas, USA, February 2013. doi: <https://doi.org/10.2118/163657-MS>.

Forrest, J., Nuez, D., Lougee-Heimer, R., 2016. CLP: COIN-OR Linear Programming Solver. https://projects.coin-or.org/Clp. (Accessed 9 November 2016).

Hantush, M.M., Marino, M.A., 1989. Chance-constrained model for management of stream-aquifer system. *J. Water Resour. Plan. Manag.* 115 (3), 259-277.

Hill, M.C. and Tiedeman, C.R., 2007. Effective groundwater model calibration: With analysis of data, sensitivities, predictions, and uncertainty. Wiley and Sons, New York, New York, 455 p

Homma T, Saltelli A. 1996. Importance measures in global sensitivity analysis of model output. *Reliability Engineering and System Safety*. 52(1), 1-17.

Kennedy, J. (1998), The behavior of particles, *Evolutionary Programming VII: Proceedings of the Seventh Annual Conference on Evolutionary Programming*, pp. 581–589.

Lougee-Heimer, R., 2003. The common optimization interface for operations research: promoting open-source software in the operations research community. IBM J. Res. Dev. 47 (1), 57-66.

Lunde, B.A.S., Arntzen, M.T., and others, 2025. Ensemble Information Filter: retrieving dynamical information from a sparse Gaussian graphical model. arXiv:2501.09016. Reference implementation: https://github.com/equinor/graphite-maps.

Luo, X., Bhakta, T. and Naevdal, G., 2018. Correlation-based adaptive localization with applications to ensemble-based 4d seismic history-matching. *SPE Journal, April 2018, 396-427.*

Macasieb, R. Q., White, J. T., Pasetto, D., & Siade, A. J. (2025). A probabilistic approach to surrogate‐assisted multi‐objective optimization of complexgroundwater problems. *Water Resources Research*, 61, e2024WR038554. doi: <https://doi.org/10.1029/2024WR038554>.

Miller, B.L., Wagner, H.M., 1965. Chance constrained programming with joint constraints. *Operations Res.* 13 (6), 930-945.

Moore, C., Wohling, T., Doherty, J., 2010. Efficient regularization and uncertainty analysis using a global optimization methodology. *Water Resources Research* 46 (8), W08527. http://dx.doi.org/10.1029/2009WR008627.

Morris, M.D., 1991, Factorial sampling plans for preliminary computational experiments. *Technometrics*, 33 (2), 161–174.

Oliver, D.S., Reynolds, A.C. and Liu, N., 2008. Inverse theory for petroleum reservoir characterization and history-matching*.* Cambridge University Press.

Remy, N., Boucher, A. and Wu, J., 2011. Applied Geostatistics with SGEMS. A Users Guide. Cambridge University Press.

Saltelli, A., Tarantola, S., Campolongo, F., and Ratto, M., 2004. Sensitivity Analysis in Practice—A Guide to Assessing Scientific Models. John Wiley & Sons Ltd., 219p.

Saltelli, A., Ratto, M., Andres, T., Campolongo, F., Cariboni, J., Gatelli, D. Saisana, M., and Tarantola, S., 2008, Global Sensitivity Analysis—The Primer. John Wiley & Sons Ltd., 292p.

Schafer, J. and Strimmer, K. 2005. A shrinkage approach to large scale covariance matrix estimation and implications for functional genomics. Statistical applications in genetics and molecular biology.

Siade, A. J., Rathi, B., Prommer, H., Welter, D., and Doherty, J., (2019). Using heuristic multi-objective optimization for quantifying predictive uncertainty associated with groundwater flow and reactive transport models, *Journal of Hydrology*, 577. doi: <https://doi.org/10.1016/j.jhydrol.2019.123999>.

Sobol, I.M., 2001, Global sensitivity indices for nonlinear mathematical models and their Monte Carlo estimates. *Math­ematics and Computers in Simulation*. 55, 271–280.

Storn, R. and Price, K., 1995. Differential Evolution - A Simple and Efficient Adaptive Scheme for Global Optimization over Continuous Spaces. *Tech. Report, International Computer Science Institute (Berkeley)*.

Storn, R. and Price, K., 1997. Differential evolution – a simple and efficient heuristic for global optimization over continuous spaces, *Journal of Global Optimization*. 11, 341-359.

Tung, Y.-K., 1986. Groundwater management by chance-constrained model. *J. Water Resour. Plan. Manag.* 112 (1), 1-19.

Wagner, B.J. and Gorelick, S.M., 1987. Optimal groundwater quality management under parameter uncertainty. *Water. Resour. Res.* 23(7), 1162-1174.

Welter, D.E., Doherty, J.E., Hunt, R.J., Muffels, C.T., Tonkin, M.J., and Schreüder, W.A., 2012. Approaches in highly parameterized inversion - PEST++, a Parameter ESTimation code optimized for large environmental models: U.S. Geological Survey Techniques and Methods, book 7, section C5, 47 p., available at <https://pubs.usgs.gov/tm/tm7c5>.

Welter, D.E., White, J.T., Hunt, R.J., and Doherty, J.E., 2015. [Approaches in highly parameterized inversion: PEST++ Version 3, a Parameter ESTimation and uncertainty analysis software suite optimized for large environmental models](https://pubs.er.usgs.gov/publication/tm7C12). U.S. Geological Survey Techniques and Methods, book 7, section C12, 54 p.

White, J.T., 2018. A model-independent iterative ensemble smoother for efficient history-matching and uncertainty quantification in very high dimensions. Accepted for publication in *Environmental Modelling and Software*.

White, J.T., Fienen, M.N., Barlow, P.M. and Welter, D.E., 2018. A tool for efficient, model-independent management optimization under uncertainty. *Environmental Modelling and Software*, 100, 213-221.

White, J.T., Fienen, M.N. and Doherty, J.E., 2016. A Python framework for environmental model uncertainty analysis. *Environmental Modelling and Software*, 85, 217-228.

White, J.T., Doherty, J.E. and Hughes, J.D., 2014. Quantifying the predictive consequences of model error with linear subspace analysis. *Water Resour. Res*. 50 (2): 1152-1173. DOI: 10.1002/2013WR014767

Zhang, J., Lin, G., Li, W., Wu, L., & Zeng, L. (2018). An iterative local updating ensemble smoother for estimation and uncertainty assessment of hydrologic model parameters with multimodal distributions. *Water Resources Research*, 54, 1716– 1733.

## Appendix  

This appendix provides specifications for a PEST control file.

Variables are recognized by their position in the file. They must be placed on the correct line of this file and separated from their neighbours by at least one space.

PEST, BEOPEST and many of the PEST-support utility programs which are documented in part II of the PEST manual tolerate the presence of the following items in a PEST control file:

- blank lines;

- comments;

- lines that begin with the character string “++”.

Lines that begin with “++” are used for the insertion of variables which control the operation of the PEST++ suite of programs.

Comments can be placed on their own line. Alternatively, they can be placed at the end of a line which provides PEST control data. In either case, a comment follows a “#” character. Note, however, that this character is not construed as denoting the presence of an ensuing comment under any of the following circumstances:

- it is not preceded by a space, tab or the beginning of a line;

- it is part of a string that is enclosed in quotes.

These exceptions preclude mis-construing the presence of the “#” character in a filename as signifying the start of a comment.

Some of the older utilities that are documented in part II of the PEST manual do not tolerate the presence of blank lines, “++” lines or comments. All of these items can be removed from a PEST control file using the PSTCLEAN utility supplied with the PEST suite.

Figure A1.1 Names and locations of variables in the PEST control file. Optional variables are enclosed in square brackets.

pcf

\* control data

RSTFLE PESTMODE

NPAR NOBS NPARGP NPRIOR NOBSGP \[MAXCOMPDIM\]\[DERZEROLIM\]

NTPLFLE NINSFLE PRECIS DPOINT \[NUMCOM JACFILE MESSFILE\] \[OBSREREF\]

RLAMBDA1 RLAMFAC PHIRATSUF PHIREDLAM NUMLAM \[JACUPDATE\] \[LAMFORGIVE\] \[DERFORGIVE\]

RELPARMAX FACPARMAX FACORIG \[IBOUNDSTICK UPVECBEND\] \[ABSPARMAX\]

PHIREDSWH \[NOPTSWITCH\] \[SPLITSWH\] \[DOAUI\] \[DOSENREUSE\] \[BOUNDSCALE\]

NOPTMAX PHIREDSTP NPHISTP NPHINORED RELPARSTP NRELPAR \[PHISTOPTHRESH\] \[LASTRUN\] \[PHIABANDON\]

ICOV ICOR IEIG \[IRES\] \[JCOSAVE\] \[VERBOSEREC\] \[JCOSAVEITN\] \[REISAVEITN\] \[PARSAVEITN\] \[PARSAVERUN\]

\* sensitivity reuse

SENRELTHRESH SENMAXREUSE

SENALLCALCINT SENPREDWEIGHT SENPIEXCLUDE

\* singular value decomposition

SVDMODE

MAXSING EIGTHRESH

EIGWRITE

\* lsqr

LSQRMODE

LSQR_ATOL LSQR_BTOL LSQR_CONLIM LSQR_ITNLIM

LSQRWRITE

\* automatic user intervention

MAXAUI AUISTARTOPT NOAUIPHIRAT AUIRESTITN

AUISENSRAT AUIHOLDMAXCHG AUINUMFREE

AUIPHIRATSUF AUIPHIRATACCEPT NAUINOACCEPT

\* svd assist

BASEPESTFILE

BASEJACFILE

SVDA_MULBPA SVDA_SCALADJ SVDA_EXTSUPER SVDA_SUPDERCALC SVDA_PAR_EXCL

\* parameter groups

PARGPNME INCTYP DERINC DERINCLB FORCEN DERINCMUL DERMTHD \[SPLITTHRESH SPLITRELDIFF SPLITACTION\]

(*one such line for each of NPARGP parameter groups*)

\* parameter data

PARNME PARTRANS PARCHGLIM PARVAL1 PARLBND PARUBND PARGP SCALE OFFSET DERCOM

(*one such line for each of NPAR parameters*)

PARNME PARTIED

(*one such line for each tied parameter*)

\* observation groups

OBGNME \[GTARG\] \[COVFLE\]

(*one such line for each of NOBSGP observation group*)

\* observation data

OBSNME OBSVAL WEIGHT OBGNME

(*one such line for each of NOBS observations*)

\* derivatives command line

DERCOMLINE

EXTDERFLE

\* model command line

COMLINE

(*one such line for each of NUMCOM command lines*)

\* model input/output

TEMPFLE INFLE

(*one such line for each of NTPLFLE template files*)

INSFLE OUTFLE

(*one such line for each of NINSLFE instruction files*)

\* prior information

PILBL PIFAC \* PARNME + PIFAC \* log(PARNME) ... = PIVAL WEIGHT OBGNME

(*one such line for each of NPRIOR articles of prior information*)

\* predictive analysis

NPREDMAXMIN \[PREDNOISE\]

PD0 PD1 PD2

ABSPREDLAM RELPREDLAM INITSCHFAC MULSCHFAC NSEARCH

ABSPREDSWH RELPREDSWH

NPREDNORED ABSPREDSTP RELPREDSTP NPREDSTP

\* regularization

PHIMLIM PHIMACCEPT \[FRACPHIM\] \[MEMSAVE\]

WFINIT WFMIN WFMAX \[LINREG\] \[REGCONTINUE\]

WFFAC WFTOL IREGADJ \[NOPTREGADJ REGWEIGHTRAT \[REGSINGTHRESH\]\]

\* pareto

PARETO_OBSGROUP

PARETO_WTFAC_START PARETO_WTFAC_FIN NUM_WTFAC_INC

NUM_ITER_START NUM_ITER_GEN NUM_ITER_FIN

ALT_TERM

OBS_TERM ABOVE_OR_BELOW OBS_THRESH NUM_ITER_THRESH (*only if ALT_TERM is non-zero*)

NOBS_REPORT

OBS_REPORT_1 OBS_REPORT_2 OBS_REPORT_3.. (*NOBS_REPORT items*)

Table A1.1 Variables in the “control data” section of the PEST control file.

| Variable   | Type     | Values                                                 | Description                                                                                                                 |
|----------------|--------------|------------------------------------------------------------|---------------------------------------------------------------------------------------------------------------------------------|
| RSTFLE         | text         | “restart” or “norestart”                                   | instructs PEST whether to write restart data                                                                                    |
| PESTMODE       | text         | “estimation”, “prediction”, “regularization”, “pareto”     | PEST’s mode of operation                                                                                                        |
| NPAR           | integer      | greater than zero                                          | number of parameters                                                                                                            |
| NOBS           | integer      | greater than zero                                          | number of observations                                                                                                          |
| NPARGP         | integer      | greater than zero                                          | number of parameter groups                                                                                                      |
| NPRIOR         | integer      | any integer value                                          | absolute value is number of prior information equations; negative value indicates supply of prior information in indexed format |
| NOBSGP         | integer      | greater than zero                                          | number of observation groups                                                                                                    |
| MAXCOMPDIM     | integer      | zero or greater                                            | number of elements in compressed Jacobian matrix                                                                                |
| NTPLFLE        | integer      | greater than zero                                          | number of template files                                                                                                        |
| NINSFLE        | integer      | greater than zero                                          | number of instruction files                                                                                                     |
| PRECIS         | text         | “single” or “double”                                       | format for writing parameter values to model input files                                                                        |
| DPOINT         | text         | “point” or “nopoint”                                       | omit decimal point in parameter values if possible                                                                              |
| NUMCOM         | integer      | greater than zero                                          | number of command lines used to run model                                                                                       |
| JACFILE        | integer      | 0, 1 or -1                                                 | indicates whether model provides external derivatives file                                                                      |
| MESSFILE       | integer      | zero or one                                                | indicates whether PEST writes PEST-to-model message file                                                                        |
| OBSREREF       | text         | “obsreref”, “obsreref_N” or “noobsreref”                   | activates or de-activates observation re-referencing (with an optional pause after re-referencing runs)                         |
| RLAMBDA1       | real         | zero or greater                                            | initial Marquardt lambda                                                                                                        |
| RLAMFAC        | real         | positive or negative, but not zero                         | dictates Marquardt lambda adjustment process                                                                                    |
| PHIRATSUF      | real         | between zero and one                                       | fractional objective function sufficient for end of current iteration                                                           |
| PHIREDLAM      | real         | between zero and one                                       | termination criterion for Marquardt lambda search                                                                               |
| NUMLAM         | integer      | one or greater; possibly negative with Parallel or BEOPEST | maximum number of Marquardt lambdas to test                                                                                     |
| JACUPDATE      | integer      | zero or greater                                            | activation of Broyden’s Jacobian update procedure                                                                               |
| LAMFORGIVE     | text         | “lamforgive” or “nolamforgive”                             | treat model run failure during lambda search as high objective function                                                         |
| DERFORGIVE     | text         | “derforgive” or “noderforgive”                             | accommodates model failure during Jacobian runs by setting pertinent sensitivities to zero                                      |
| RELPARMAX      | real         | greater than zero                                          | parameter relative change limit                                                                                                 |
| FACPARMAX      | real         | greater than one                                           | parameter factor change limit                                                                                                   |
| FACORIG        | real         | between zero and one                                       | minimum fraction of original parameter value in evaluating relative change                                                      |
| ABSPARMAX(*N*) | real         | greater than zero                                          | parameter absolute change limit – *N’*th instance                                                                               |
| IBOUNDSTICK    | integer      | zero or greater                                            | instructs PEST not to compute derivatives for parameter at its bounds                                                           |
| UPVECBEND      | integer      | zero or one                                                | instructs PEST to bend parameter upgrade vector if parameter hits bounds                                                        |
| PHIREDSWH      | real         | between zero and one                                       | sets objective function change for introduction of central derivatives                                                          |
| NOPTSWITCH     | integer      | one or greater                                             | iteration before which PEST will not switch to central derivatives computation                                                  |
| SPLITSWH       | real         | zero or greater                                            | the factor by which the objective function rises to invoke split slope derivatives analysis until end of run                    |
| DOAUI          | text         | “aui”, “auid”, or “noaui”                                  | instructs PEST to implement automatic user intervention                                                                         |
| DOSENREUSE     | text         | “senreuse” or “nosenreuse”                                 | instructs PEST to reuse parameter sensitivities                                                                                 |
| BOUNDSCALE     | text         | “boundscale” or “noboundscale”                             | parameters are scaled by the inter-bounds interval if using singular value decomposition, LSQR or SVDA                          |
| NOPTMAX        | integer      | -2, -1, 0, or any number greater than zero                 | number of optimization iterations                                                                                               |
| PHIREDSTP      | real         | greater than zero                                          | relative objective function reduction triggering termination                                                                    |
| NPHISTP        | integer      | greater than zero                                          | number of successive iterations over which PHIREDSTP applies                                                                    |
| NPHINORED      | integer      | greater than zero                                          | number of iterations since last drop in objective function to trigger termination                                               |
| RELPARSTP      | real         | greater than zero                                          | maximum relative parameter change triggering termination                                                                        |
| NRELPAR        | integer      | greater than zero                                          | number of successive iterations over which RELPARSTP applies                                                                    |
| PHISTOPTHRESH  | real         | zero or greater                                            | objective function threshold triggering termination                                                                             |
| LASTRUN        | integer      | zero or one                                                | instructs PEST to undertake (or not) final model run with best parameters                                                       |
| PHIABANDON     | real or text | a positive number or name of a file                        | objective function value at which to abandon optimization process or filename containing abandonment schedule                   |
| ICOV           | integer      | zero or one                                                | record covariance matrix in matrix file                                                                                         |
| ICOR           | integer      | zero or one                                                | record correlation coefficient matrix in matrix file                                                                            |
| IEIG           | integer      | zero or one                                                | record eigenvectors in matrix file                                                                                              |
| IRES           | integer      | zero or one                                                | record resolution data                                                                                                          |
| JCOSAVE        | text         | “jcosave” or “nojcosave”                                   | save best Jacobian file as a JCO file - overwriting previously saved files of the same name as the inversion process progresses |
| VERBOSEREC     | text         | “verboserec” or “noverboserec”                             | if set to “noverboserec”, parameter and observation data lists are omitted from the run record file                             |
| JCOSAVEITN     | text         | “jcosaveitn” or “nojcosaveitn”                             | write current Jacobian matrix to iteration-specific JCO file at the end of every optimization iteration                         |
| REISAVEITN     | text         | “reisaveitn” or “noreisaveitn”                             | store best-fit residuals to iteration-specific residuals file at end of every optimization iteration                            |
| PARSAVEITN     | text         | “parsaveitn” or “noparsaveitn”                             | store iteration specific parameter value files                                                                                  |
| PARSAVERUN     | text         | “parsaverun” or “noparsaverun”                             | store run specific parameter value files                                                                                        |

Table A1.2 Variables in the optional “sensitivity reuse” section of the PEST control file.

| Variable  | Type | Values              | Description                                                                                                      |
|---------------|----------|-------------------------|----------------------------------------------------------------------------------------------------------------------|
| SENRELTHRESH  | real     | zero to one             | relative parameter sensitivity below which sensitivity reuse is activated for a parameter                            |
| SENMAXREUSE   | integer  | integer other than zero | maximum number of reused sensitivities per iteration                                                                 |
| SENALLCALCINT | integer  | greater than one        | iteration interval at which all sensitivities re-calculated                                                          |
| SENPREDWEIGHT | real     | any number              | weight to assign to prediction in computation of composite parameter sensitivities to determine sensitivity reuse    |
| SENPIEXCLUDE  | text     | “yes” or “no”           | include or exclude prior information when computing composite parameter sensitivities to determine sensitivity reuse |

Table A1.3 Variables in the optional “automatic user intervention” section of the PEST control file.

| Variable    | Type | Values                   | Description                                                                              |
|-----------------|----------|------------------------------|----------------------------------------------------------------------------------------------|
| MAXAUI          | integer  | zero or greater              | maximum number of AUI iterations per optimization iteration                                  |
| AUISTARTOPT     | integer  | one or greater               | optimization iteration at which to commence AUI                                              |
| NOAUIPHIRAT     | real     | between zero and one         | relative objective function reduction threshold triggering AUI                               |
| AUIRESTITN      | integer  | zero or greater, but not one | AUI rest interval expressed in optimization iterations                                       |
| AUISENSRAT      | real     | greater than one             | composite parameter sensitivity ratio triggering AUI                                         |
| AUIHOLDMAXCHG   | integer  | zero or one                  | instructs PEST to target parameters which change most when deciding which parameters to hold |
| AUINUMFREE      | integer  | greater than zero            | cease AUI when only AUINUMFREE parameters are unheld                                         |
| AUIPHIRATSUF    | real     | between zero and one         | relative objective function improvement for termination of AUI                               |
| AUIPHIRATACCEPT | real     | between zero and one         | relative objective function reduction threshold for acceptance of AUI-calculated parameters  |
| NAUINOACCEPT    | integer  | greater than zero            | number of iterations since acceptance of parameter change for termination of AUI             |

Table A1.4 Variables in the optional “singular value decomposition” section of the PEST control file.

| Variable | Type | Values                         | Description                                                                  |
|--------------|----------|------------------------------------|----------------------------------------------------------------------------------|
| SVDMODE      | integer  | zero or one                        | activates truncated singular value decomposition for solution of inverse problem |
| MAXSING      | integer  | greater than zero                  | number of singular values at which truncation occurs                             |
| EIGTHRESH    | real     | zero or greater, but less than one | eigenvalue ratio threshold for truncation                                        |
| EIGWRITE     | integer  | zero or one                        | determines content of SVD output file                                            |

Table A1.5 Variables in the optional “LSQR” section of the PEST control file.

| Variable | Type | Values        | Description                            |
|--------------|----------|-------------------|--------------------------------------------|
| LSQRMODE     | integer  | zero or one       | activates LSQR solution of inverse problem |
| LSQR_ATOL    | real     | zero or greater   | LSQR algorithm *atol* variable             |
| LSQR_BTOL    | real     | zero or greater   | LSQR algorithm *btol* variable             |
| LSQR_CONLIM  | real     | zero or greater   | LSQR algorithm *conlim* variable           |
| LSQR_ITNLIM  | integer  | greater than zero | LSQR algorithm *itnlim* variable           |
| LSQR_WRITE   | integer  | zero or one       | instructs PEST to write LSQR file          |

Table A1.6 Variables in the optional “SVD-assist” section of the PEST control file.

| Variable    | Type | Values     | Description                                                                                                                                                                                                                                                                                         |
|-----------------|----------|----------------|---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| BASEPESTFILE    | text     | a filename     | name of base PEST control file                                                                                                                                                                                                                                                                          |
| BASEJACFILE     | text     | a filename     | name of base PEST Jacobian matrix file                                                                                                                                                                                                                                                                  |
| SVDA_MULBPA     | integer  | zero or one    | instructs PEST to record multiple BPA files                                                                                                                                                                                                                                                             |
| SVDA_SCALADJ    | integer  | -4 to 4        | sets type of parameter scaling undertaken in super parameter definition                                                                                                                                                                                                                                 |
| SVDA_EXTSUPER   | integer  | 0, 1, 2, -2, 3 | sets means used to calculate super parameters                                                                                                                                                                                                                                                           |
| SVDA_SUPDERCALC | integer  | zero or one    | instructs PEST to compute super parameter sensitivities from base parameter sensitivities                                                                                                                                                                                                               |
| SVDA_PAR_EXCL   | integer  | 0, 1 or -1     | if set to 1, instructs PEST to compute super parameters on basis only of observation group in base parameter PEST control file to which pareto-adjustable weighting is assigned in super parameter PEST control file. If set to -1 all groups other than this form basis for super parameter definition |

Table A1.7 Variables required for each parameter group in the “parameter groups” section of the PEST control file.

| Variable | Type | Values                                                  | Description                                                                       |
|--------------|----------|-------------------------------------------------------------|---------------------------------------------------------------------------------------|
| PARGPNME     | text     | 12 characters or less                                       | parameter group name                                                                  |
| INCTYP       | text     | “relative”, “absolute”, “rel_to_max”                        | method by which parameter increments are calculated                                   |
| DERINC       | real     | greater than zero                                           | absolute or relative parameter increment                                              |
| DERINCLB     | real     | zero or greater                                             | absolute lower bound of relative parameter increment                                  |
| FORCEN       | text     | “switch”, “always_2”, “always_3”, “switch_5”, “always_5”    | determines whether higher order derivatives calculation is undertaken                 |
| DERINCMUL    | real     | greater than zero                                           | derivative increment multiplier when undertaking higher order derivatives calculation |
| DERMTHD      | text     | “parabolic”, “outside_pts”, “best_fit”, “minvar”, “maxprec” | method of higher order derivatives calculation                                        |
| SPLITTHRESH  | real     | greater than zero (or zero to deactivate)                   | slope threshold for split slope analysis                                              |
| SPLITRELDIFF | real     | greater than zero                                           | relative slope difference threshold for action                                        |
| SPLITACTION  | text     | text                                                        | “smaller”, “zero” or “previous”                                                       |

Table A1.8 Variables required for each parameter in the “parameter data” section of the PEST control file.

| Variable | Type | Values                             | Description                                              |
|--------------|----------|----------------------------------------|--------------------------------------------------------------|
| PARNME       | text     | 12 characters or less                  | parameter name                                               |
| PARTRANS     | text     | “log”, “none”, “fixed”, “tied”         | parameter transformation                                     |
| PARCHGLIM    | text     | “relative”, “factor”, or absolute(*N*) | type of parameter change limit                               |
| PARVAL1      | real     | any real number                        | initial parameter value                                      |
| PARLBND      | real     | less than or equal to PARVAL1          | parameter lower bound                                        |
| PARUBND      | real     | greater than or equal to PARVAL1       | parameter upper bound                                        |
| PARGP        | text     | 12 characters or less                  | parameter group name                                         |
| SCALE        | real     | any number other than zero             | multiplication factor for parameter                          |
| OFFSET       | real     | any number                             | number to add to parameter                                   |
| DERCOM       | integer  | zero or greater                        | model command line used in computing parameter increments    |
| PARTIED      | text     | 12 characters or less                  | the name of the parameter to which another parameter is tied |

Table A1.9 Variables required for each observation group in the “observation groups” section of the PEST control file.

| Variable | Type | Values            | Description                                      |
|--------------|----------|-----------------------|------------------------------------------------------|
| OBGNME       | text     | 12 characters or less | observation group name                               |
| GTARG        | real     | positive              | group-specific target measurement objective function |
| COVFILE      | text     | a filename            | covariance matrix file associated with group         |

Table A1.10 Variables required for each observation in the “observation data” section of the PEST control file.

| Variable | Type | Values            | Description                                |
|--------------|----------|-----------------------|------------------------------------------------|
| OBSNME       | text     | 20 characters or less | observation name                               |
| OBSVAL       | real     | any number            | measured value of observation                  |
| WEIGHT       | real     | zero or greater       | observation weight                             |
| OBGNME       | text     | 12 characters or less | observation group to which observation belongs |

Table A1.11 Variables in the optional “derivatives command line” section of the PEST control file.

| Variable | Type | Values     | Description                                  |
|--------------|----------|----------------|--------------------------------------------------|
| DERCOMLINE   | text     | system command | command to run model for derivatives calculation |
| EXTDERFLE    | text     | a filename     | name of external derivatives file                |

Table A1.12 Variables in the “model command line” section of the PEST control file.

| Variable | Type | Values     | Description      |
|--------------|----------|----------------|----------------------|
| COMLINE      | text     | system command | command to run model |

Table A1.13 Variables in the “model input” section of the PEST control file.

| Variable | Type | Values | Description  |
|--------------|----------|------------|------------------|
| TEMPFLE      | text     | a filename | template file    |
| INFLE        | text     | a filename | model input file |

Table A1.14 Variables in the “model output” section of the PEST control file.

| Variable | Type | Values | Description   |
|--------------|----------|------------|-------------------|
| INSFLE       | text     | a filename | instruction file  |
| OUTFLE       | text     | a filename | model output file |

Table A1.15 Variables in the optional “prior information” section of the PEST control file.

| Variable | Type | Values                  | Description                                |
|--------------|----------|-----------------------------|------------------------------------------------|
| PILBL        | text     | 20 characters or less       | name of prior information equation             |
| PIFAC        | text     | real number other than zero | parameter value factor                         |
| PARNME       | text     | 12 characters or less       | parameter name                                 |
| PIVAL        | real     | any number                  | “observed value” of prior information equation |
| WEIGHT       | real     | zero or greater             | prior information weight                       |
| OBGNME       | text     | 12 characters or less       | observation group name                         |

Table A1.16 Variables in the optional “predictive analysis” section of the PEST control file.

| Variable | Type | Values        | Description                                                                                                |
|--------------|----------|-------------------|----------------------------------------------------------------------------------------------------------------|
| NPREDMAXMIN  | integer  | -1 or 1           | maximise or minimise prediction                                                                                |
| PREDNOISE    | integer  | 0 or 1            | instructs PEST to include predictive noise in prediction                                                       |
| PD0          | real     | greater than zero | target objective function                                                                                      |
| PD1          | real     | greater than PD0  | acceptable objective function                                                                                  |
| PD2          | real     | greater than PD1  | objective function at which Marquardt lambda testing procedure is altered as prediction is maximised/minimised |
| ABSPREDLAM   | real     | zero or greater   | absolute prediction change to terminate Marquardt lambda testing                                               |
| RELPREDLAM   | real     | zero or greater   | relative prediction change to terminate Marquardt lambda testing                                               |
| INITSCHFAC   | real     | greater than zero | initial line search factor                                                                                     |
| MULSCHFAC    | real     | greater than one  | factor by which line search factors are increased along line                                                   |
| NSEARCH      | integer  | greater than zero | maximum number of model runs in line search                                                                    |
| ABSPREDSWH   | real     | zero or greater   | absolute prediction change at which to use central derivatives calculation                                     |
| RELPREDSWH   | real     | zero or greater   | relative prediction change at which to use central derivatives calculation                                     |
| NPREDNORED   | integer  | one or greater    | iterations since prediction raised/lowered at which termination is triggered                                   |
| ABSPREDSTP   | real     | zero or greater   | absolute prediction change at which to trigger termination                                                     |
| RELPREDSTP   | real     | zero or greater   | relative prediction change at which to trigger termination                                                     |
| NPREDSTP     | integer  | two or greater    | number of iterations over which ABSPREDSTP and RELPREDSTP apply                                                |

Table A1.17 Variables in the optional “regularization” section of the PEST control file.

| Variable  | Type | Values                          | Description                                                                                                                                                                   |
|---------------|----------|-------------------------------------|-----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------|
| PHIMLIM       | real     | greater than zero                   | target measurement objective function                                                                                                                                             |
| PHIMACCEPT    | real     | greater than PHIMLIM                | acceptable measurement objective function                                                                                                                                         |
| FRACPHIM      | real     | zero or greater, but less than one  | set target measurement objective function at this fraction of current measurement objective function                                                                              |
| MEMSAVE       | text     | “memsave” or “nomemsave”            | activate conservation of memory at cost of execution speed and quantity of model output                                                                                           |
| WFINIT        | real     | greater than zero                   | initial regularization weight factor                                                                                                                                              |
| WFMIN         | real     | greater than zero                   | minimum regularization weight factor                                                                                                                                              |
| WFMAX         | real     | greater than WFMAX                  | maximum regularization weight factor                                                                                                                                              |
| LINREG        | text     | “linreg” or “nonlinreg”             | informs PEST that all regularization constraints are linear                                                                                                                       |
| REGCONTINUE   | text     | “continue” or “nocontinue”          | instructs PEST to continue minimising regularization objective function even if measurement objective function less than PHIMLIM                                                  |
| WFFAC         | real     | greater than one                    | regularization weight factor adjustment factor                                                                                                                                    |
| WFTOL         | real     | greater than zero                   | convergence criterion for regularization weight factor                                                                                                                            |
| IREGADJ       | integer  | 0, 1, 2, 3, 4 or 5                  | instructs PEST to perform inter-regularization group weight factor adjustment, or to compute new relative weights for regularization observations and prior information equations |
| NOPTREGADJ    | integer  | one or greater                      | the optimization iteration interval for re-calculation of regularization weights if IREGADJ is 4 or 5                                                                             |
| REGWEIGHTRAT  | real     | absolute value of one or greater    | the ratio of highest to lowest regularization weight; spread is logarithmic with null space projection if set negative                                                            |
| REGSINGTHRESH | real     | less than one and greater than zero | singular value of J<sup>t</sup>QJ (as factor of highest singular value) at which use of higher regularization weights commences if IREGADJ is set to 5                    |

Table A1.18 Variables in the optional “pareto” section of the PEST control file.

| Variable       | Type | Values                      | Description                                                                                                                                             |
|--------------------|----------|---------------------------------|-------------------------------------------------------------------------------------------------------------------------------------------------------------|
| PARETO_OBSGROUP    | text     | 12 characters or less           | name of observation group whose weights are subject to multiplication by a variable weight factor                                                           |
| PARETO_WTFAC_START | real     | zero or greater                 | initial weight factor for user-specified observation group                                                                                                  |
| PARETO_WTFAC_FIN   | real     | greater than PARETO_WTFAC_START | final weight factor for user-specified observation group                                                                                                    |
| NUM_WTFAC_INT      | integer  | greater than zero               | number of weight factor increments to employ in traversing Pareto front                                                                                     |
| NUM_ITER_START     | integer  | zero or greater                 | number of optimization iterations to employ when using initial weight factor                                                                                |
| NUM_ITER_GEN       | integer  | greater than zero               | number of optimization iterations to employ when using any weight factor other than PARETO_WTFAC_START or PARETO_WTFAC_FIN                                  |
| NUM_ITER_FIN       | integer  | zero or greater                 | number of optimization iterations to employ when using final weight factor                                                                                  |
| ALT_TERM           | integer  | zero or one                     | set to one in order to activate PEST termination determined by value of a specified model output                                                            |
| OBS_TERM           | text     | 20 characters or less           | the name of an observation cited in the “observation data” section of the PEST control file whose value will be monitored for possible PEST run termination |
| ABOVE_OR_BELOW     | text     | “above” or “below”              | determines whether the monitored model output must be above or below the threshold to precipitate run termination                                           |
| OBS_THRESH         | real     | any number                      | value that monitored model output must exceed or undercut to precipitate model run termination                                                              |
| ITER_THRESH        | integer  | zero or greater                 | the number of optimization iterations for which the model output threshold must be exceeded or undercut to precipitate run termination                      |
| NOBS_REPORT        | integer  | zero or greater                 | number of model outputs whose values to report                                                                                                              |
| OBS_REPORT_N       | text     | 20 characters or less           | the name of the *N*’th observation whose value is reported in the POD and PPD files written by PEST when run in “pareto” mode                               |

**Appendix**
**B.1**
This appendix provides formats for two types of files that are used by a number of programs belonging to the PEST++ suite. These file types are also used by members of the PEST suite. Most of this appendix is reproduced from Part II of the PEST manual.

**B.2**
**B.2.1**
A number of programs of the PEST++ suite read and/or write a parameter covariance matrix. Optionally, this matrix can reside in a file that adopts “PEST matrix file” specifications. Programs of the PEST++ suite identify this type of file by an extension of *.cov*; however, this is not part of its specifications.

**B.2.2**
The specifications of a matrix file are illustrated by example. A PEST-compatible matrix file holding a matrix with three rows and four columns is illustrated in figure B.1.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>3 4 2<br>
3.4423 23.323 2.3232 1.3232<br>
5.4231 3.3124 4.4331 3.4442<br>
7.4233 5.4432 7.5362 8.4232<br>
* row names<br>
apar1<br>
apar2<br>
apar3<br>
* column names<br>
aobs1<br>
aobs2<br>
aobs3<br>
aobs4<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure B.1 An example of a matrix file.

The first line of a matrix file contains 3 integers. The first two integers (NROW and NCOL) indicate the number of rows and the number of columns in the following matrix. The next integer (named ICODE) is a code, the role of which is discussed shortly.

Following the header line is the matrix itself. The matrix is read row by row, with each row beginning on a new line.

If ICODE is set to 2, the string “\* row names” must follow the matrix. This string must be recorded on the line immediately after the last line of the matrix. On the following and ensuing NROW lines must be recorded NROW character strings; each of these strings is the name associated with the respective row of the matrix. Names must be 20 characters or less in length. The string “\* column names” must follow that. NCOL column names must then follow in a similar format.

For a square matrix ICODE can be set to “1”. This indicates that rows and columns are assigned the same names (as is the case for a covariance matrix). In this case the string “\* row and column names” follows the matrix. The pertinent names are listed on the NROW lines following that.

A special ICODE value is reserved for diagonal matrices. If NCOL is equal to NROW, then ICODE may be set to “-1”. In this case only the diagonal elements of the matrix need to be presented following the integer header line; these should be listed one to a line as illustrated in figure B.2. Following that should be the string “\* row and column names” (for if ICODE is set to “-1” it is assumed that these are the same), followed by the names themselves.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>5 5 -1<br>
4.5<br>
4.5<br>
2.4<br>
7.53<br>
5.32<br>
* row and column names<br>
par1<br>
par2<br>
par3<br>
par4<br>
par5<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure B.2 A matrix file containing a diagonal matrix.

**B.3**
**B.3.1**
The PEST++ *parcov* control variable can accept the name of a parameter uncertainty file as its argument. Programs of the PEST++ suite recognize this type of file by an extension of *.unc*. A parameter uncertainty file gives these programs access to a number of covariance matrices that specify prior uncertainties for subsets of parameters. Individual uncertainties can also be provided for parameters that have no statistical correlation with other parameters.

Note that specifications provided herein for a parameter uncertainty file differ slightly from those provided in section 2.5 of Part II of the PEST manual. Certain options that are not used by programs of the PEST++ suite are omitted from the following specifications.

**B.3.2**
Figure B.3 illustrates an uncertainty file.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>~ An example of an uncertainty file<br>
START STANDARD_DEVIATION<br>
std_multiplier 3.0<br>
ro9 1.0<br>
ro10 1.0<br>
ro4 1.0<br>
END STANDARD_DEVIATION<br>
START COVARIANCE_MATRIX<br>
file "mat.dat"<br>
variance_multiplier 1e-2<br>
END COVARIANCE_MATRIX<br>
START COVARIANCE_MATRIX<br>
file "cov.mat"<br>
variance_multiplier 1.0<br>
parameter_list_file “list.dat”<br>
END COVARIANCE_MATRIX<br>
START COVARIANCE_MATRIX<br>
file "cov1.mat"<br>
first_parameter kpp1<br>
last_parameter kpp129<br>
END COVARIANCE_MATRIX<br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure B.3 Example of an uncertainty file.

An uncertainty files provides two options for characterizing the uncertainties of subsets of a random vector k. These are

1.  a list of individual entity standard deviations; and

2.  a covariance matrix file.

> If desired, a single one of these options can be used to specify the entirety of the covariance matrix of k, symbolized by C(k). Alternatively, different mechanisms can be used within the same uncertainty file to characterise different parts of the total covariance matrix.

In the following discussion it is assumed that k holds a set of model parameters. However, this is not integral to its specifications.

An uncertainty file is subdivided into blocks. Each block implements one of the mechanisms of uncertainty characterisation described above. An uncertainty file can have as many blocks as desired. However, the following protocols must be observed.

1.  Parameters cited in an uncertainty file, and the files cited therein, are matched by name to those featured in a PEST control file which defines a particular inverse problem.

2.  The uncertainty of an individual element of an overall k vector can be specified only once. Thus, for example, any particular element of a k vector cannot be cited in a STANDARD_DEVIATION block of an uncertainty file if it is also cited in a matrix provided through a COVARIANCE_MATRIX block of the same uncertainty file.

3.  If a parameter is log-transformed in the current inverse or uncertainty analysis problem (as specified in the PEST control file which governs that problem), then specifications of variance, covariance or standard deviation provided in an uncertainty file must pertain to the log (to base 10) of the parameter.

Each block of an uncertainty file must begin with a START line and finish with an END line as illustrated in figure B.3; in both cases the type of block must be correctly characterised following the START and END designators. Within each block, data entry must follow the keyword protocol. Thus, each line must comprise a keyword, followed by the value (numerical or text) associated with that keyword. Filenames must be surrounded by quotes if they contain spaces. With one exception (the *std_multiplier* keyword in the STANDARD_DEVIATION block), keywords within a block can be supplied in any order; some can be omitted if desired. Keywords and block names are case insensitive.

Blank lines can appear anywhere within an uncertainty file. So too can comment lines; these are recognised through the fact that their first character is “#”.

Each of the blocks appearing in an uncertainty file is now discussed in detail.

**B.3.2.1**
In a STANDARD_DEVIATION block, entity names (i.e., individual parameters) are listed one to a line followed by their standard deviations. As stated above, if a parameter is log-transformed in a parameter estimation or uncertainty analysis process, then this standard deviation should pertain to the log (to base 10) of the parameter. Parameters can be supplied in any order. Optionally a *std_multiplier* keyword can be supplied in the STANDARD_DEVIATION block; if so, it must be the first item in the block. All standard deviations supplied on ensuing lines are multiplied by this factor (the default value of which is 1.0).

Parameters cited in a STANDARD_DEVIATION block are assumed to be uncorrelated with other parameters/observations. Thus, off-diagonal elements of the covariance matrix corresponding to these items are zero. Pertinent diagonal elements of the covariance matrix are calculated by squaring standard deviations (after multiplication by the *std_multiplier*).

If a parameter is featured in a STANDARD_DEVIATION block but is not featured in the PEST control file which defines an inverse, optimization of uncertainty analysis problem, programs of the PEST++ suite ignore it.

**B.3.2.2**
Where a parameter uncertainty file provides one or more covariance matrices, each for a subgroup of k which shows within-group parameter correlation, all of these matrices are collectively included in the larger C(k) covariance matrix, together with variances calculated from parameter standard deviations supplied in one or more STANDARD_DEVIATION blocks which may also be featured in the parameter uncertainty file. Optionally, all elements of a user-supplied covariance matrix provided through a COVARIANCE_MATRIX block can be multiplied by a factor. This factor (for which the default value is 1.0) is supplied following the *variance_multiplier* keyword.

A number of options are available for storage of the matrix housed in the covariance matrix file cited in a COVARIANCE_MATRIX block. Matrix storage may follow the PEST matrix file protocol described in section B.2. If this is the case, then the first line of this file must include 3 integers, the first two of which (specifying the number of rows and columns in the matrix) must be identical. The third integer must be “1” or “-1”. The matrix itself must follow this integer header line. Elements within this matrix must be space-delimited; rows can be wrapped onto consecutive lines, but each new matrix row must start on a new line. This matrix must be followed by a line containing the “\* row and column names” string. Following this must be the names of the parameters to which the matrix pertains. If the matrix file follows this protocol then the COVARIANCE_MATRIX block provided in the parameter uncertainty file must be identical in format to the first of the COVARIANCE_MATRIX blocks shown in figure B.3; it can only feature a *file* keyword and an optional *variance_multiplier* keyword.

The PLPROC parameterization utility supplied with PEST writes matrix files whose format is slightly different from that described in section B.2 of this manual. This format retains a three-integer header. The first two numbers in this header must specify the number of rows and number of columns in the matrix. The third number must be 1 or -1; 1 indicates that the matrix is non-diagonal while -1 specifies a diagonal matrix. The matrix itself follows this header line. However, the matrix is not followed by a list of row and column names; instead, the end of the file coincides with the end of the matrix. In this case the COVARIANCE_MATRIX block must adopt either the second or third protocols illustrated in figure B.3 for linking matrix rows and columns to the names of parameters cited in the “parameter data” section of a PEST control file. For the second option the user provides a file in which parameters are listed one to a line. There must be as many such lines are there are rows/columns in the covariance matrix. Alternatively, the third protocol can be followed. In this case the COVARIANCE_MATRIX block must contain both of the *first parameter* and *last_parameter* keywords. These refer back to the PEST control file which defines the current problem. Parameters within this PEST control file between and including the user-nominated *first parameter* and *last_parameter* parameters are then associated with rows and columns of the covariance matrix, with the ordering of parameters in the matrix file being the same as that in the PEST control file. Naturally, the number of parameters in this implied parameter list must be the same as the number of rows and columns in the covariance matrix.

In all of the above cases the *variance multiplier* keyword is optional. If omitted, it is assumed to be 1.0.

A few requirements apply to the covariance matrix.

1.  A covariance matrix must be positive definite.

2.  If the first or second of the above COVARIANCE_MATRIX block protocols is adopted, then the order of rows and columns of the covariance matrix (which corresponds to the order of parameters listed either within the matrix file itself or in a user-supplied parameter list file) is arbitrary. The PEST++ program which reads a parameter uncertainty file will re-arrange matrix rows and columns so that they correspond to the order of adjustable parameters supplied in the PEST control file on which the current inverse or uncertainty analysis problem is based.

3.  A covariance matrix that is cited in a parameter uncertainty file need not describe all of the parameters associated with the current inverse problem, for it need only pertain to a subset of these. Other parameters can be associated with other COVARIANCE_MATRIX blocks and/or can be cited in one or more STANDARD_DEVIATION blocks supplied in the same uncertainty file. However, a covariance matrix must not be associated with any parameters which do NOT pertain to the current inverse or uncertainty analysis problem.

4.  If a parameter is log-transformed in the PEST control file, the variance and covariances pertaining to that parameter as supplied in a covariance matrix file must in fact pertain to the log of that parameter.

**B.4**
**B.4.1**
A JCO file is a binary file. It is used by members of the PEST and PEST++ suites to hold a Jacobian matrix. However, it can hold any matrix in which rows and columns are labelled. When holding a Jacobian matrix, columns pertain to parameters. In accordance with the old PEST protocol, parameter names are at most 12 characters in length. Rows pertain to observations; in accordance with the old PEST protocol, observation names are at most 20 characters in length.

**B.4.2**
Specifications are shown in Figure B.4.1

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>negncol, nrow 32 bit integers<br>
ncount 32 bit integer<br>
index, value 32 bit integer, 64 bit real<br>
<em>repeat the above ncount times</em><br>
parname 12 bit character<br>
<em>repeat the above ncol times</em><br>
obsname 20 bit character<br>
<em>repeat the above nrow times</em><br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure B.4.1. Protocol of a JCO file.

Variables cited in figure B.4.1 are as follows:

| Variable name | Role                                                                                                        |
|-------------------|-----------------------------------------------------------------------------------------------------------------|
| negncol           | Negative of the number of columns in the matrix                                                                 |
| nrow              | Number of rows in the matrix                                                                                    |
| index             | Index number of matrix element. Indices starts at 1. The index of an element is computed as (icol-1)\*nrow+icol |
| value             | The value of the matrix element                                                                                 |
| parname           | The name of a matrix column                                                                                     |
| obsname           | The name of a matrix row                                                                                        |

If a value is not provided for a particular matrix element in a JCO file, its value is assumed to be zero.

**B.5**
**B.5.1**
A JCB file is a binary file. It is used by members of the PEST++ suite to hold a matrix for which rows and columns are labelled (often members of an ensemble). Row and column names can be up to 200 characters in length.

**B.5.2**
Specifications are shown in Figure B.5.2.

<div style="text-align: left"><table>
</div><colgroup>
<col style="width: 100%" />
</colgroup>
<thead>
<tr class="header">
<th>ncol, nrow 32 bit integers<br>
ncount 32 bit integer<br>
irow, icol, value 32 bit integer, 32 bit integer, 64 bit real<br>
<em>repeat the above noount times</em><br>
colname 200 bit character<br>
<em>repeat the above ncol times</em><br>
rowname 200 bit character<br>
<em>repeat the above nrow times</em><br></th>
</tr>
</thead>
<tbody>
</tbody>
</table>

Figure B.5.2. Protocol of a JCB file.

Variables cited in figure B.4.1 are as follows:

| Variable name | Role                                      |
|-------------------|-----------------------------------------------|
| ncol              | Number of columns in the matrix               |
| nrow              | Number of rows in the matrix                  |
| irow              | Row number of matrix element; starts at 0.    |
| icol              | Column number of matrix element; starts at 0. |
| value             | The value of the matrix element               |
| colname           | The name of a matrix column                   |
| rowname           | The name of a matrix row                      |

If a value is not provided for a particular matrix element in a JCB file, its value is assumed to be zero.

**B.5.3**
A PEST++ program recognizes a JCO file from integers that it reads from the first line of this file, regardless of the filename extension. If the first integer that it reads is negative then the file is a JCO file. If it is positive, then it is a JCB file.
