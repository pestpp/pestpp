# Questions to resolve

answers below each question were checked against the code on the pr459_sync branch (file:line is
for that branch). "decision" marks the ones that need a call, not just a code answer.

## Chapter 6 

- ch06 *iteration_summary*: the registry comment says the option is deprecated and "the summaries are always written", and the parser prints a message to that effect. But `OutputFileWriter.cpp` still skips `prepare_iteration_summary_files`, `write_sen_iter` and `write_jco_run_id` when the flag is false. I left the manual saying `false` suppresses ipar/iobj/isen/rid. Which is intended?
  - **answer:** your manual text is right, the registry message is wrong. the parser prints the "always written" message but still stores the value (`pest_options_registry.cpp:63`), and false still skips .ipar, .iobj, .isen and .rid (`OutputFileWriter.cpp:97-99, 156, 266, 290, 310`). .upg.csv is always written. every tool except glm and sen turns the flag off itself, so it only matters for those two. suggest adding "deprecated" to the role. fixing the misleading message is a code fix.
- ch07 *rand_seed*: `gsa/main.cpp` reads `RAND_SEED` directly from the argument map, so `random_seed` may not be recognised by PESTPP-SEN. Kept `rand_seed` in Tables 7.1 and 7.2 (chapters 6 and 13 use `random_seed`).
  - **answer:** right at the time - sen looked up the raw name "RAND_SEED" and defaulted to seed 1. fixed on pr459_sync: sen now reads the same `random_seed` option (`rand_seed` is an alias) and default (358183147) as every other tool. all the option tables now say *random_seed(358183147)*, "also accepted as *rand_seed*", including tables 7.1 and 7.2.
- ch06 *glm_normal_form*: an unrecognised value is silently ignored by the parser (default "diag" stays). Should it raise an error?
  - **answer:** confirmed, no error and no warning (`pest_options_registry.cpp:167`). valid values are diag, ident, prior, hp, jacobi. decision: make it an error. until then the manual can say other values are ignored and diag is used.
- ch06 6.2.1: equation numbers jump from 6.7 to 6.9 (no equation 6.8). Equations were not renumbered because later cross-references use the current numbers.
**need to renumber all equations and their refs once edit is done**

## Chapter 8
- using *opt_std_weights* in OPT - does this mean inverse of weights are STDS?
  - **answer:** no, the weights themselves are the standard deviations (variance = weight squared), not 1/weight (`constraints.cpp:582-595`). with this option on, fosm/stack chances are never recalculated.
- ch08 *opt_chance_schedule*: the file is indexed by SLP iteration (the code calls `should_update_chance(slp_iter-1)` in some places and `slp_iter` in others). I described it as "iteration numbers"; please confirm whether the numbering starts at 0 or 1 for users.
  - **answer:** for pestpp-opt it is zero-based: line 0 is the first SLP iteration, line N is iteration N+1 (`sequential_lp.cpp:1307, 1362, 1441`). for mou and sqp, line N is generation/iteration N, and 0 is the initial evaluation, which is always done. listed iterations override *opt_recalc_chance_every*; iterations not listed follow *opt_recalc_chance_every* (they are not skipped). so the mou table row that says "Generations not listed are not re-evaluated" is wrong. the base-jacobian path without a hotstart res file read the next iteration's entry (`slp_iter` not `slp_iter-1`); fixed on pr459_sync. decision: make opt's numbering line up with mou/sqp.

## Chapter 9
- Section 9.2.4 says prior scaling helps for very large problems (> 300,000 parameters) and "is not so effective" for fewer, yet the code default is true. Keep the advice, or change the default?
  - **answer:** the option is *ies_use_prior_scaling*, default true. in the default approximate solve the scaling cancels out (`EnsembleMethodUtils.cpp:2327-2368`), so it has no effect. it only matters in the full solution (*ies_use_approx* false). suggest rewriting 9.2.4 to say that. decision: keep the default and the 300,000 advice or not.
- *ies_weight_ensemble* role says it is "only used with *ies_multimodal_alpha*" (also section 9.1.14). The code uses the weight ensemble in phi calculations for all solvers and warns it is "highly experimental". Is the restriction still intended?
  - **answer:** the restriction is not true. a supplied weight ensemble is used in every phi calculation, so it drives phi reporting, lambda selection and bad-phi dropping. it only enters the upgrade itself with multimodal, or with a non-localized solve centred on a named realisation (*ies_center_on*). it needs *ies_obs_en*. suggest saying that, and that it is experimental.
- Section 9.2.3: confirm that a negative *ies_reg_factor* scales the prior term of equation 18 (code comment says the upgrade uses |ies_reg_factor|).
  - **answer:** a negative value removes the regularisation term from phi, and |value| weights the prior term of equation 18 in the full solution. the switch to the full solution never fired (the check was the wrong way round); fixed on pr459_sync, so a negative value now resets *ies_use_approx* to false with a warning, as the edited 9.2.3 already says.
- Section 9.1.6 does not mention that *ies_no_noise* errors with *obscov* or *ies_observation_ensemble*, nor that *ies_drop_conflicts* errors with *obscov*. Add?
  - **answer:** yes, all three stop the run (`EnsembleMethodUtils.cpp:5504-5521`). add them as errors.

## Chapter 11
- I suggest we spin this off to its own codebase/repo in the pestpp org. 
- ch11 Pareto-mode specs file (Figure 11.3): readpso reads extra lines that the figure omitted: NGRID (REPMODE 1) or LONORM (REPMODE 2) after the NREP line, then SUPREP NITEROUT, then NITEROUT lines of ITEROUT. Figure 11.4 already contains them (`0` and `2 -1`). Added to Figure 11.3 and described in a new paragraph after REPMODE.
  - **checked:** agrees with readsubs.f90:261-279. add that ITEROUT values must be ascending (the match only moves forward, writesubs.f90:1225), and that NITEROUT must not exceed NOPTMAX.
- ch11 NOBJGP in pareto mode: "should always be set to 2" contradicts the composite-objective text (PTOGPNME/PTOW) and readpso (only the number of Pareto groups is fixed at 2; NOBJGP is the number of objective groups). Reworded.
  - **checked:** agrees. NOBJGP + NCON must equal NOBSGP (readsubs.f90:207).
- ch11 external initial-swarm file: text required the number of positions to equal NPOP. The code (readpso, estimation.f90, pareto.f90) reads the count from the first line and generates the remaining particles randomly if it is smaller. Text and Figure 11.5 label (NPOP changed to NITP) updated.
  - **checked:** agrees. parameter names must match the control file or the run stops; extra sets beyond NPOP are ignored.
- ch11 `case_x.rep` files: the code writes `case_xxxx.rep` (four-digit iteration number, `I4.4`), for iteration 0 and for the iterations selected by NITEROUT, not for every iteration. Table row updated.
  - **checked:** agrees. one more fix: `case.rep` is written only at the end of the run (or with NOPTMAX 0), not "updated at the end of each iteration" (manual line ~5103).
- ch11: NFORGIVE changed to NFORG, PTGPNME to PTOGPNME, NPTOGP reference removed (not a spec-file variable). "Preto" changed to "Pareto".
- ch11: equation labels `(X.3)` and `(X.4)` changed to `(11.3)` and `(11.4)`. Two references to velocity equation given as "Equation 11.1" (C1/C2 and IINERT/FINERT/INITER) changed to equation 11.3. Table caption "Table X.1" changed to "Table 11.1." and moved below the table.
- ch11: "with the following command" removed from the sentence on starting agents. No command follows it in the text.
- ch11 REPMODE: text says only 2 (loneliness) can be used and the adaptive grid is "under development". The code fully reads and implements REPMODE 1 (NGRID, grid fitness, hypercube output). I kept the text and documented NGRID as "read only if REPMODE is 1". Should the statement be removed?
  - **answer:** REPMODE 1 is fully implemented (paretosubs.f90:350-702), no stub. suggest removing "only 2 can be entered". caveats: NGRID 1 divides by zero, and a REPMODE other than 1 or 2 is accepted silently.
- ch11 NITEROUT = 0: the code evaluates `iterout(iptout)` even when NITEROUT is 0, which looks undefined. I did not document the NITEROUT = 0 behaviour.
  - **answer:** safe in practice. `iterout` is sized NOPTMAX and zeroed, so with NITEROUT 0 no per-iteration .rep files are written: just `case_0000.rep` and the final `case.rep`. ok to document that.
- ch11 estimation mode "parunc" (PESTMODE parunc): readpso/parunc.f90 implement a third mode (spec-file line NREAL THRESH INERTHR SDIM NOPSO, optional Jacobian file, output `case.pun`). Not documented in the chapter and not added; please decide whether to document it.
  - **answer:** reachable (PESTMODE parunc in the control file, psomain.f90:116-118): a pso / null-space monte carlo hybrid that saves particles under THRESH to `case.pun`. but it looks broken: the objective section is only read for estimation and pareto (readsubs.f90:488-489), so in parunc every objective is 0 and every particle passes. suggest leaving it undocumented until that is fixed.
- ch11 VMAX: chapter says it "must range from greater than zero to one"; the code does not check this. Left unchanged.
  - **answer:** confirmed, no check (readsubs.f90:205, 408). suggest "should be greater than zero and no more than one".
- ch11 text at the start of 11.1 says "the Differential Evolution (DE) method discussed previously in this document". DE is described in chapter 13 (MOU), which comes later. Left unchanged; please confirm wording.

## Chapter 12
- ch12 section 12.2.2.1 says the batch default gives parameters cycle -1 and observations cycle 0, section 12.2.6 says everything is in cycle 0. Which is correct?
  - **answer:** neither exactly. with no cycle information, parameters, observations, template and instruction files all apply to every cycle (the same as cycle -1, `pest_data_structs.h:36-40`), and pestpp-da runs a single batch cycle, cycle 0 (`Pest.cpp:2665-2673`). the record file messages "parameters assigned cycle=-1" / "observations assigned to cycle 0" are left over from old code. also "every observation and parameter must be associated to a time cycle" (line ~5148) is too strong: unassigned ones are active in every cycle. one real rule: if the external observation section exists, every non-zero-weighted observation needs cycle info.
- ch12 *ies_include_base*: DaCycleDriver::initialize forces *ies_include_base* to false for the global ensembles (the base realisation is handled per cycle). Is "all PESTPP-IES arguments are supported" still accurate, and should *ies_include_base* be mentioned?
  - **answer:** confirmed (`DaCycleDriver.cpp:78`). "all arguments are supported" is not accurate. besides *ies_include_base*: the starting-ensemble options seed the first cycle only and are not re-read; the reinflation options (*ies_n_iter_reinflate* and friends) have no effect in da; and the /g /j /r switches are rejected. suggest "accepted, with these exceptions" plus that list.
(section 12.2.3) works only through the "da_" to "ies_" mapping to *ies_enforce_bounds*. Kept; please confirm it should be left as an unlisted DA alias.
  - **answer:** the mapping is a prefix swap: any ies_ option can be given as da_ (`pest_options_registry.cpp:1261-1283`), except the seven real da_ options. if both forms are given, the later one in the file wins. suggest one sentence saying so, instead of listing aliases.
- There are some references to figures that seem to be missing.
  - **answer:** "Figure \*\*\*" placeholders at lines ~5148, 5150 and three at 5152. Figure 12.1 (`media/image8.png`) is fine.
- Section 12.2.1 Background and Basic Equations ..... no equations in here. Rename?
  - **answer:** confirmed, no equations. retitle "Background", or point to the PESTPP-IES equations.
- End of Section 12.3.1 is this: TODO: Add use case table images here. 
I think these are the Figure references that are placeholders in the text as well.
- Appendices: We should probably make these proper sections. But....are we keeping current with base PEST, or should we just link to JDoh's manual for file formats and base PEST variable defs/file structure?

## Added on this branch (pr459 work)

pestpp_users_manual_edited.md now also has the manual changes from the pr459 / v6_rc work:
- version 6.0.0a6.
- zero-weighted prior information constraints are skipped, like obs, in opt, sqp and mou.
- stack outlier check (always on, opt/sqp/mou) in the *opt_stack_size* row and the mou chance section; new *case.N.stack_outliers.csv*.
- mou chance sharing between members (five nearest, *opt_chance_share_dv_weight*), with its option row.
- PPD: sd observations must be zero weighted; works with or without *mou_objectives*; prior information objectives (and \_risk\_) have no uncertainty; all objectives mark the front ends in crowding.
- *mou_objectives*: objectives must be non-zero weighted. the "five is the maximum accepted" text is replaced: the code does not enforce a limit.
- removed rows for *mou_hypervolume_extreme* and *mou_outer_repo_obs_file* (options removed).
- sqp files table: *case.base.par*, *case.base.rei*, obs stacks, stack outliers, iteration jacobians, *feas_ies_N_case.\**; *sqp_viol_pad* is the feasibility tolerance.
- removed a leftover copy of the old PPD paragraph that followed the rewritten one.
