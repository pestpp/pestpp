# Questions to resolve

## Chapter 6 

- ch06 *iteration_summary*: the registry comment says the option is deprecated and "the summaries are always written", and the parser prints a message to that effect. But `OutputFileWriter.cpp` still skips `prepare_iteration_summary_files`, `write_sen_iter` and `write_jco_run_id` when the flag is false. I left the manual saying `false` suppresses ipar/iobj/isen/rid. Which is intended?
- ch07 *rand_seed*: `gsa/main.cpp` reads `RAND_SEED` directly from the argument map, so `random_seed` may not be recognised by PESTPP-SEN. Kept `rand_seed` in Tables 7.1 and 7.2 (chapters 6 and 13 use `random_seed`).
- ch06 *glm_normal_form*: an unrecognised value is silently ignored by the parser (default "diag" stays). Should it raise an error?
- ch06 6.2.1: equation numbers jump from 6.7 to 6.9 (no equation 6.8). Equations were not renumbered because later cross-references use the current numbers.
**need to renumber all equations and their refs once edit is done**

## Chapter 8
- using *opt_std_weights* in OPT - does this mean inverse of weights are STDS?
- ch08 *opt_chance_schedule*: the file is indexed by SLP iteration (the code calls `should_update_chance(slp_iter-1)` in some places and `slp_iter` in others). I described it as "iteration numbers"; please confirm whether the numbering starts at 0 or 1 for users.

## Chapter 9
- Section 9.2.4 says prior scaling helps for very large problems (> 300,000 parameters) and "is not so effective" for fewer, yet the code default is true. Keep the advice, or change the default?
- *ies_weight_ensemble* role says it is "only used with *ies_multimodal_alpha*" (also section 9.1.14). The code uses the weight ensemble in phi calculations for all solvers and warns it is "highly experimental". Is the restriction still intended?
- Section 9.2.3: confirm that a negative *ies_reg_factor* scales the prior term of equation 18 (code comment says the upgrade uses |ies_reg_factor|).
- Section 9.1.6 does not mention that *ies_no_noise* errors with *obscov* or *ies_observation_ensemble*, nor that *ies_drop_conflicts* errors with *obscov*. Add?

## Chapter 11
- I suggest we spin this off to its own codebase/repo in the pestpp org. 
- ch11 Pareto-mode specs file (Figure 11.3): readpso reads extra lines that the figure omitted: NGRID (REPMODE 1) or LONORM (REPMODE 2) after the NREP line, then SUPREP NITEROUT, then NITEROUT lines of ITEROUT. Figure 11.4 already contains them (`0` and `2 -1`). Added to Figure 11.3 and described in a new paragraph after REPMODE.
- ch11 NOBJGP in pareto mode: "should always be set to 2" contradicts the composite-objective text (PTOGPNME/PTOW) and readpso (only the number of Pareto groups is fixed at 2; NOBJGP is the number of objective groups). Reworded.
- ch11 external initial-swarm file: text required the number of positions to equal NPOP. The code (readpso, estimation.f90, pareto.f90) reads the count from the first line and generates the remaining particles randomly if it is smaller. Text and Figure 11.5 label (NPOP changed to NITP) updated.
- ch11 `case_x.rep` files: the code writes `case_xxxx.rep` (four-digit iteration number, `I4.4`), for iteration 0 and for the iterations selected by NITEROUT, not for every iteration. Table row updated.
- ch11: NFORGIVE changed to NFORG, PTGPNME to PTOGPNME, NPTOGP reference removed (not a spec-file variable). "Preto" changed to "Pareto".
- ch11: equation labels `(X.3)` and `(X.4)` changed to `(11.3)` and `(11.4)`. Two references to velocity equation given as "Equation 11.1" (C1/C2 and IINERT/FINERT/INITER) changed to equation 11.3. Table caption "Table X.1" changed to "Table 11.1." and moved below the table.
- ch11: "with the following command" removed from the sentence on starting agents. No command follows it in the text.
- ch11 REPMODE: text says only 2 (loneliness) can be used and the adaptive grid is "under development". The code fully reads and implements REPMODE 1 (NGRID, grid fitness, hypercube output). I kept the text and documented NGRID as "read only if REPMODE is 1". Should the statement be removed?
- ch11 NITEROUT = 0: the code evaluates `iterout(iptout)` even when NITEROUT is 0, which looks undefined. I did not document the NITEROUT = 0 behaviour.
- ch11 estimation mode "parunc" (PESTMODE parunc): readpso/parunc.f90 implement a third mode (spec-file line NREAL THRESH INERTHR SDIM NOPSO, optional Jacobian file, output `case.pun`). Not documented in the chapter and not added; please decide whether to document it.
- ch11 VMAX: chapter says it "must range from greater than zero to one"; the code does not check this. Left unchanged.
- ch11 text at the start of 11.1 says "the Differential Evolution (DE) method discussed previously in this document". DE is described in chapter 13 (MOU), which comes later. Left unchanged; please confirm wording.

## Chapter 12
- ch12 section 12.2.2.1 says the batch default gives parameters cycle -1 and observations cycle 0, section 12.2.6 says everything is in cycle 0. Which is correct?
- ch12 *ies_include_base*: DaCycleDriver::initialize forces *ies_include_base* to false for the global ensembles (the base realisation is handled per cycle). Is "all PESTPP-IES arguments are supported" still accurate, and should *ies_include_base* be mentioned?
(section 12.2.3) works only through the "da_" to "ies_" mapping to *ies_enforce_bounds*. Kept; please confirm it should be left as an unlisted DA alias.
- There are some references to figures that seem to be missing.
- Section 12.2.1 Background and Basic Equations ..... no equations in here. Rename?
- End of Section 12.3.1 is this: TODO: Add use case table images here. 
I think these are the Figure references that are placeholders in the text as well.
- Appendices: We should probably make these proper sections. But....are we keeping current with base PEST, or should we just link to JDoh's manual for file formats and base PEST variable defs/file structure?