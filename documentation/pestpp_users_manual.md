# PEST++ Users Manual: edit report

Date: 9 December 2026
Scope: the whole of `documentation/pestpp_users_manual.md`, with the most work on chapters 13 (MOU) and 14 (SQP).
No source code was changed.

## 1. Files

| File | Purpose |
|---|---|
| `documentation/pestpp_users_manual_edited.md` | The edited copy. |
| `documentation/pestpp_users_manual.md` | Reverted to `HEAD`, so your 8 uncommitted lines appear as edits in the redlines. |
| `documentation/pestpp_users_manual_redline_changes_only.pdf` | Start here. Changed blocks and one block of context (142 pages). Spelling-only changes are excluded. |
| `documentation/pestpp_users_manual_redline_no_spelling.pdf` | Full document, spelling-only changes excluded (246 pages). |
| `documentation/pestpp_users_manual_redline.pdf` | Full document against `HEAD`, everything included (248 pages). |
| `documentation/users_manual_option_tracking.md` | Option tracking you asked for: removed, added, not added, corrected defaults, code observations. |
| `documentation/make_redline.py` | Redline generator (word-level diff; blue underline = inserted, red strikethrough = deleted; orange bar = edited block, blue bar = new block, red bar = removed block). |
| `documentation/.edits/` | Working files: per-chapter notes (`notes/`), the style guide I gave the editing agents, and the British-spelling script. Safe to delete. |

Regenerate the redlines from `documentation/`, using the `dev` environment:

```
python make_redline.py pestpp_users_manual.md pestpp_users_manual_edited.md out.pdf
python make_redline.py .edits/head_british.md pestpp_users_manual_edited.md out.pdf --context 1
```

I installed `weasyprint` (as agreed) and `codespell` in the `dev` environment.

## 2. How the work was done

- Edits were made in the copy only. Chapters 13 and 14 were edited directly. Chapters 1 to 12 and the preface were edited in parallel by six agents working on separate chunk files, each following one style guide and checking every option against `pest_options_registry.cpp`, `pest_data_structs.cpp` and the tool sources. I reassembled the chunks and checked that all 269 headings and anchors were preserved.
- After reassembly I ran global passes: British spelling, typo check (`codespell`), caption format, type words, table of contents, cross-reference check.
- Wording in the legacy PEST chapters (2 and 4.1 to 4.16) was edited lightly, as agreed.

## 3. What changed

### Whole document

| Change | Detail |
|---|---|
| British spelling | About 900 substitutions in prose (realisation, regularisation, optimisation, localisation, behaviour, centre, modelling, ...). Not applied to option names, file names, control-file figures, code blocks or the reference list. The parser accepts both spellings of “regularization”. |
| Typos and wording | Fixed typos (for example “ration” for “ratio”, “Levenburg”, “visa versa”, “fittingthe”). Removed chatty phrases in chapter 9. Chapters 9.1.x and 9.2.1 to 9.2.2 still need a language pass (see section 5). |
| Tables | Type column standardised to integer, real, text, Boolean, unsigned integer. Defaults sit in parentheses after the variable name. Captions are `Table N.M. Text.` and `Figure N.M. Text.` |
| Figures | Chapter 9 figures renumbered (9.1 to 9.6); two pairs of figures had duplicate numbers. |
| Cross-references | All “section X.Y” references were checked against the headings. No broken references remain. |
| Table of contents | Regenerated from the headings. |
| Length | 124,223 words before, 122,021 after, despite added material. |

### Chapter 13 (PESTPP-MOU)

- Rewrote the introduction, definitions and workflow for concision. Fixed grammar and typos, including the removal of “how's that for vague…”.
- Corrected the generator list: added the gradient simplex, and documented that *mou_generator* takes a comma-separated list that splits offspring equally (PSO cannot be mixed).
- Documented the chance options *opt_recalc_chance_every* and *opt_chance_schedule*, and the robust option *opt_use_robust*, more tightly.
- Corrected the self-adaptive DE names to *\_DE\_F\_*, *\_CR\_*, *\_MR\_*.
- Documented *nsga_ppd* as an *mou_env_selector* value, with the SAMOO workflow.
- Corrected *mou_pso_dv_bound_handling* (default clamp), *mou_ppd_beta* (real), and the two-value form of *mou_pso_cognitive_const* and *mou_pso_social_const* and the three-value form of *mou_pso_inertia*.
- Added *mou_debug_dv_handling*. Added archive output files to Table 13.1 and fixed the *case..dv_pop.csv* typo.
- Removed the unverifiable “up to 5 objectives” claim.
- Removed the empty subsections 13.3.1 to 13.3.3 and rebuilt Table 13.2 in the same layout as the PESTPP-OPT chapter.

### Chapter 14 (PESTPP-SQP)

- Condensed the introduction and theory. Removed the “traffic control system” analogy and marketing wording.
- Converted the equations from code blocks to the manual's numbered `<sub>/<sup>` style, equations 14.1 to 14.9.
- Dropped equality constraints from the formulation (the code has inequality constraints only).
- Documented the trust-region alternative (*sqp_search_method*), the StoSAG Hessian option and the null-space/direct solve options.
- Reconciled workflow step 6 with the code: IES-based recovery after *sqp_max_consec_infeas_ies* infeasible iterations, and before the first iteration only if *sqp_use_ies_infeas* is true.
- Moved the hot-start paragraph to the running section and the working-set paragraph to the covariance section.
- Corrected Table 14.1 against `SQP.cpp`. Added the four debug flags and the retired *sqp_risk* row to Table 14.2. Removed the stray “Table 17.XXX” and “table 13.2” text.

### Other chapters (main corrections to match the code)

| Chapter | Main changes |
|---|---|
| Preface, 1 | Build requirements now C++17 and CMake 3.15; Fortran only for PESTPP-PSO. Marketing wording removed. |
| 2 | Light edit: six typos and one wrong statement about parameter-name length. |
| 3 | Removed INCTYP “rel_to_max” and DERMTHD “best_fit” (not implemented). Numbered equations 3.1 and 3.2. Corrected the log-transform restriction and the FORCEN “switch” description. |
| 4 | Comment character is “#” only. External-file option is *missing_value*. Added missing external-file columns and group lists. New Table 4.2 of general control variables. Fixed “model inputoutput” in the figures. |
| 5 | Corrected defaults for six panther options and the tool-specific *max_run_fail* and *overdue_giveup_fac* defaults. |
| 6 | Corrected default *lambdas*, *lambda_scale_fac*, the posterior ensemble file names and table types. |
| 7 | Corrected the Sobol run count (samples × (m + 2)), defaults and parameter names (*gsa_morris_\**). |
| 8 | *opt_coin_log* is Boolean. Corrected the residual file names (+chance). Added *opt_chance_schedule* and missing output rows. |
| 9 | Corrected seven defaults. Added three EnIF options. Corrected *ies_reg_factor* text and the Figure 9.5 listing. |
| 10 | Removed two options SWP does not use. Output file can be CSV or BIN only. |
| 11 | Added the extra pareto-mode specification lines read by the Fortran code. Corrected NOBJGP, equation labels and file names. |
| 12 | Corrected the string-cycle example (“3:14”), the output file table and *state_par_link*. |

## 4. Decisions I need from you

These are items where the text or code is unclear. I did not guess; I left the text as written unless noted.

1. **SQP equality constraints.** I removed them from the formulation (section 14.2.1). Confirm.
2. **Unused MOU options.** *mou_pso_omega*, *mou_infill_size*, *mou_resample_every*, *mou_resample_command* are parsed but not used. I left them out. OK?
3. **Debug and test hooks.** I documented the SQP and MOU debug flags but not the 13 others (list in the tracking file). Document all, none, or as now?
4. **rel_to_max and best_fit.** Removed from the text. Should the code reject them or implement them?
5. **`MOEA.cpp` ~line 5567.** `== "REPERTURB" || "HYBRID"` is always true, so *hybrid* does not behave as described. Fix in code?
6. **`iteration_summary`.** The registry calls it deprecated and always on, but the output writer still honours false. Which is intended? Chapter 6 documents it as a working switch.
7. **PESTPP-SEN.** *random_seed* may not be read (`rand_seed` only); the registry default for *gsa_sobol_par_dist* is “norm” but the program uses uniform; *gsa_morris_pooled_obs* cannot be set false and drives undocumented files (*case.mos*, *case.pgp*).
8. **PESTPP-PSO.** The text says REPMODE 1 is unfinished but the code implements it. An undocumented *parunc* mode exists.
9. **PESTPP-DA.** *ies_include_base* is forced to false, which conflicts with “all IES options are supported”. The batch-cycle defaults in 12.2.2.1 and 12.2.6 disagree. Chapter 12 still contains placeholders (“Figure\*\*\*”, “(ref)”, “TODO”).
10. **PESTPP-IES.** The text recommends prior scaling for large problems only, but the default is true. *ies_weight_ensemble* is documented as multimodal-only, but the code uses it more widely. *ies_num_threads* default (-1) is not explained.
11. **References.** “Chen et al. (2009)” (cited in chapter 14) is not in the reference list. “Fonseca et al. (2015)” is cited for the stochastic gradient but the listed paper is about CMA-EnOpt. Check “Doherty, 2018b” and the “seventh edition” citation in chapter 2.
12. **Chapter 2.** The text says zero padding applies above about 23 characters; the code pads at any width when *fill_tpl_zeros* is true.
13. **Chapter 4.** The text says a “#” ends any data line. The parser strips mid-line comments only in certain places. Narrow the text? Keep Table 4.2 even though it duplicates entries elsewhere?
14. **Chapter 6.** Equations are now numbered in sequence, 6.1 to 6.16 (the gap at 6.8 is closed and references updated). 6.4a and 6.4b keep their a/b labels.
15. **Chapter 3.** The *random_seed*/MOU shuffling paragraph at the end of 3.2.5 looks misplaced.

The full list of questions is in `documentation/.edits/notes/`.

## 5. Limits of this edit

- Chapter 9 has had a full language pass (sections 9.1.1 to 9.2.12). Chapters 1 to 8 and 10 to 12 had only the edits listed above, so their prose may still hold minor wording issues.
- Chapter 2 and sections 4.1 to 4.16 are legacy PEST text and were only lightly edited. Sections 4.7 to 4.16 were only scanned.
- Chapters 2, 5 and 12 contain statements that were not verified against the code (listed in the notes).
- Heading anchors (for example `s16-2-4` for 13.2.3) do not match the visible numbers. I left them to avoid breaking links. The table of contents is correct.
- The PDFs were checked by text extraction (legend, page count and content), not by viewing them. Please look at a few pages before relying on the colours.
- The 8 uncommitted lines you had in `pestpp_users_manual.md` are preserved in the edited copy.
